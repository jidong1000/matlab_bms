%% 初始化
root_path = fileparts(fileparts(mfilename("fullpath")));
data_path = fullfile("D:\project\matlab_project\BMS\datasets\Panasonic 18650PF Data\Panasonic 18650PF Data\25degC\Drive cycles\03-18-17_02.17 25degC_Cycle_1_Pan18650PF.mat");
raw_data = load(data_path).meas;
params_table = load('params_table.mat').params_table;
ocv_soc_table = load(fullfile(root_path, 'SOC', 'OCV_SOC_25C_C20.mat'));
SOC_list = ocv_soc_table.SOC_list;
OCV_list = ocv_soc_table.OCV_list;

capacity_Ah = 2.9;
tau1_grid = params_table.R1 .* params_table.C1;
tau2_grid = params_table.R2 .* params_table.C2;

rc_grid = [params_table.R0, params_table.R1, params_table.R2, tau1_grid, tau2_grid];
soc_grid = params_table.soc;
rc_slopes = diff(rc_grid, 1, 1) ./ diff(soc_grid);
ocv_soc_slopes = diff(OCV_list) ./ diff(SOC_list);

I = -raw_data.Current;
Ut = raw_data.Voltage;
time = raw_data.Time;
dt = diff(time);
Ah = -raw_data.Ah;

P = diag([0.0584^2, 0.00122^2, 0.00177^2]);
Q = diag([2.15e-14, 2.33e-9, 6.38e-7]);
R = 0.0301^2;

% 滑动窗口长度
N = 12;
% 平滑系数
beta = 0.8;
R_min = 0.001 ^ 2;
R_max = 0.1 ^ 2;

soc_est = zeros(size(I));
Up1_est = zeros(size(I));
Up2_est = zeros(size(I));
Ut_est = zeros(size(I));
Ut_residual = zeros(size(I));

HPH_history = nan(size(I));
R_history = nan(size(I));
S_actual_history = nan(size(I));
R_raw_history = nan(size(I));

R_history(1) = R;
soc_min = SOC_list(1);
soc_max = SOC_list(end);
tolerance = 0.1;
soc_0 = 0.8;
soc_est(1) = checkSocBounds(soc_0, soc_min, soc_max, tolerance, 1, 'init');
Up1_est(1) = 0;
Up2_est(1) = 0;
OCV_0 = interp1(SOC_list, OCV_list, soc_est(1), 'linear');
R0_0 = params_interp(soc_grid, rc_grid, soc_est(1));
Ut_est(1) = OCV_0 - R0_0 * I(1) - Up1_est(1) - Up2_est(1);
Ut_residual(1) = Ut(1) - Ut_est(1);
%% 主循环
for i = 2:numel(I)
    % 获得参数，用上一拍修正后的soc预测当前拍
    [~, R1, R2, tau1, tau2] = params_interp(soc_grid, rc_grid, soc_est(i - 1));
    % 预测状态向量soc
    soc_pred = soc_est(i - 1) - I(i - 1) * dt(i - 1) / (capacity_Ah * 3600);
    soc_est(i) = checkSocBounds(soc_pred, soc_min, soc_max, tolerance, i, 'pred');
    % 更新alpha
    alpha1 = exp(-dt(i - 1) / tau1);
    alpha2 = exp(-dt(i - 1) / tau2);
    % 预测状态向量Up
    Up1_est(i) = alpha1 * Up1_est(i - 1) + (1 - alpha1) * I(i - 1) * R1;
    Up2_est(i) = alpha2 * Up2_est(i - 1) + (1 - alpha2) * I(i - 1) * R2;
    % 更新状态向量
    x = [soc_est(i); Up1_est(i); Up2_est(i)];
    % 取上一拍模型参数对soc的斜率
    rc_slopes_prev = get_slope(soc_grid, rc_slopes, soc_est(i - 1));
    dR1_dsoc = rc_slopes_prev(2);
    dR2_dsoc = rc_slopes_prev(3);
    dtau1_dsoc = rc_slopes_prev(4);
    dtau2_dsoc = rc_slopes_prev(5);
    % 更新状态转移雅可比
    dalpha1_dsoc = (dt(i - 1) / tau1 ^ 2) * dtau1_dsoc * alpha1;
    dalpha2_dsoc = (dt(i - 1) / tau2 ^ 2) * dtau2_dsoc * alpha2;
    g1 = (Up1_est(i - 1) - I(i - 1) * R1) * dalpha1_dsoc + (1 - alpha1) * I(i - 1) * dR1_dsoc;
    g2 = (Up2_est(i - 1) - I(i - 1) * R2) * dalpha2_dsoc + (1 - alpha2) * I(i - 1) * dR2_dsoc;
    F = [
        1, 0, 0;
        g1, alpha1, 0;
        g2, 0, alpha2;
    ];
    % 预测状态误差协方差
    P = F * P * F' + Q;
    % 预测ocv
    ocv_pred = interp1(SOC_list, OCV_list, soc_est(i), 'linear');
    % 计算R0
    R0 = params_interp(soc_grid, rc_grid, soc_est(i));
    % 预测端电压
    Ut_est(i) = ocv_pred - R0 * I(i) - Up1_est(i) - Up2_est(i);
    % 计算当前新息
    Ut_residual(i) = Ut(i) - Ut_est(i);
    % 计算观测雅可比
    docv_dsoc = get_slope(SOC_list, ocv_soc_slopes, soc_est(i));
    dR0_dsoc = get_slope(soc_grid, rc_slopes(:, 1), soc_est(i));
    H = [docv_dsoc - dR0_dsoc * I(i), -1, -1];
    % 记录预测状态误差对新息方差的贡献
    HPH_history(i) = H * P * H';

    if i >= N + 1
        innovation_window = Ut_residual(i - N + 1 : i);
        HPH_window = HPH_history(i - N + 1 : i);
        [R, R_raw, S_actual] = adaptive_R(innovation_window, HPH_window, R, beta, R_min, R_max);
        S_actual_history(i) = S_actual;
        R_raw_history(i) = R_raw;
    end
    % 保存当前R
    R_history(i) = R;
    % 计算卡尔曼增益
    K = P * H' / (H * P * H' + R);
    % 修正状态变量
    x = x + K * Ut_residual(i);
    x(1) = checkSocBounds(x(1), soc_min, soc_max, tolerance, i, 'correct');
    % 更新协方差
    P = (eye(size(x, 1)) - K * H) * P;
    % 更新修正后的预测值
    soc_est(i) = x(1);
    Up1_est(i) = x(2);
    Up2_est(i) = x(3);
end
%% 评估性能
soc_ref = (capacity_Ah - Ah) / capacity_Ah;
soc_err = soc_ref - soc_est;
RMSE = sqrt(mean(soc_err .^ 2)) * 100;
MAE = mean(abs(soc_err)) * 100;

fprintf('RMSE = %.4f\nMAE = %.4f\n', RMSE, MAE);

figure;
subplot(2, 1, 1);
plot(time, soc_ref * 100, 'k', time, soc_est * 100, 'r');
legend('ref', 'pred', 'Location', 'best');
xlabel('时间（s）');
ylabel('soc（%）');
grid on;

subplot(2, 1, 2);
plot(time, Ut_residual * 1000);
ylabel('新息（mV）');
grid on;
%% 自定义函数
function [R, R_raw, S_actual] = adaptive_R(innovation_window, HPH_window, R_prev, beta, R_min, R_max)
    % 计算窗口内新息平方的平均值
    S_actual = mean(innovation_window .^ 2);
    % 计算窗口内H * P * H'的平均值
    HPH_mean = mean(HPH_window);
    % 协方差匹配
    R_raw = S_actual - HPH_mean;
    % 将R限制在指定范围内
    R_r = min(R_max, max(R_raw, R_min));
    % 平滑更新
    R = (1 - beta) * R_r + beta * R_prev;
end

function [R0, R1, R2, tau1, tau2] = params_interp(soc_grid, rc_grid, soc)
    % 对超出params_table.soc数值范围的数据进行限幅
    soc_query = min(max(soc, soc_grid(1)), soc_grid(end));
    % 插值查找当前soc下符合的params
    rc = interp1(soc_grid, rc_grid, soc_query, 'linear');
    R0 = rc(:, 1);
    R1 = rc(:, 2);
    R2 = rc(:, 3);
    tau1 = rc(:, 4);
    tau2 = rc(:, 5);
end

function soc = checkSocBounds(soc, soc_min, soc_max, tolerance, k, stage)
    if ~isfinite(soc) || soc < soc_min - tolerance || soc > soc_max + tolerance
        error(['EKF:' stage 'SOCOutOfRange'], ...
            '%s SOC at sample %d is %.12g. Expected [%g, %g] with tolerance %g.', ...
            stage, k, soc, soc_min, soc_max, tolerance);
    end

    if soc < soc_min
        soc = soc_min;
    elseif soc > soc_max
        soc = soc_max;
    end
end

function slope = get_slope(soc_grid, slopes, soc)
    if soc < soc_grid(1) || soc > soc_grid(end)
        slope = zeros(1, size(slopes, 2));
        return;
    end
    idx = find(soc_grid <= soc, 1, 'last');
    idx = min(idx, size(slopes, 1)); 
    slope = slopes(idx, :);
end
