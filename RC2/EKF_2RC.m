% 状态向量x = [soc; Up1; Up2]
% 状态转移方程 soc(k + 1) = soc(k) - I(k) * delta_t(k) / (3600 * Q); Up1(k + 1) =
% alpha1 * Up1(k) + (1 - alpha1) * I(k) * R1; Up2(k + 1) =
% alpha2 * Up2(k) + (1 - alpha2) * I(k) * R2
% 观测方程 Ut(k) = ocv(soc) - I(k) * R0 - Up1(k) - Up2(k)
function soc_est = EKF_2RC(delta_t, I, Ut, capacity_Ah, SOC_list, OCV_list, soc_0)
    file_path = fileparts(mfilename("fullpath"));
    params_data = load(fullfile(file_path, 'params_table.mat'), 'params_table');
    params_table = params_data.params_table;
    tau1_grid = params_table.R1 .* params_table.C1;
    tau2_grid = params_table.R2 .* params_table.C2;
    soc_grid = params_table.soc;
    rc_grid = [params_table.R0, params_table.R1, params_table.R2, tau1_grid, tau2_grid];
    % 计算每个参数对于soc的偏导数
    rc_slopes = diff(rc_grid, 1, 1) ./ diff(soc_grid);

    soc_est = zeros(size(I));
    Up1_est = zeros(size(I));
    Up2_est = zeros(size(I));
    Ut_est = zeros(size(I));
    Ut_residual = zeros(size(I));

    soc_min = SOC_list(1);
    soc_max = SOC_list(end);
    tolerance = 0.1;
    soc_est(1) = checkSocBounds(soc_0, soc_min, soc_max, tolerance, 1, 'init');
    Up1_est(1) = 0;
    Up2_est(1) = 0;
    OCV_0 = interp1(SOC_list, OCV_list, soc_est(1), 'linear');
    R0_0 = params_interp(soc_grid, rc_grid, soc_est(1));
    Ut_est(1) = OCV_0 - R0_0 * I(1) - Up1_est(1) - Up2_est(1);
    Ut_residual(1) = Ut(1) - Ut_est(1);
    ocv_soc_slopes = diff(OCV_list(:)) ./ diff(SOC_list(:));

    % 状态估计误差协方差
    P = diag([0.0431 ^ 2, 0.000281 ^ 2, 0.000652 ^ 2]);
    % 过程噪声协方差
    Q = diag([6.96e-14, 9.93e-6, 1.31e-7]);
    % 测量噪声方差
    R = 0.00615 ^ 2;

    for i = 2:numel(I)   
        % 获得参数，用上一拍修正后的soc预测当前拍
        [~, R1, R2, tau1, tau2] = params_interp(soc_grid, rc_grid, soc_est(i - 1));
        % 预测状态向量soc
        soc_pred = soc_est(i - 1) - I(i - 1) * delta_t(i - 1) / (3600 * capacity_Ah);
        soc_est(i) = checkSocBounds(soc_pred, soc_min, soc_max, tolerance, i, 'pred');
        % 更新alpha
        alpha1 = exp(-delta_t(i - 1) / tau1);
        alpha2 = exp(-delta_t(i - 1) / tau2);
        % 预测状态向量Up
        Up1_est(i) = alpha1 * Up1_est(i - 1) + (1 - alpha1) * R1 * I(i - 1);
        Up2_est(i) = alpha2 * Up2_est(i - 1) + (1 - alpha2) * R2 * I(i - 1);
        % 更新状态向量
        x = [soc_est(i); Up1_est(i); Up2_est(i)];

        % 取上一拍soc所在区间的所有参数斜率
        rc_slopes_prev = get_slope(soc_grid, rc_slopes, soc_est(i - 1));
        dR1_dsoc = rc_slopes_prev(2);
        dR2_dsoc = rc_slopes_prev(3);
        dtau1_dsoc = rc_slopes_prev(4);
        dtau2_dsoc = rc_slopes_prev(5);
        % 计算状态转移雅可比矩阵元素
        dalpha1_dsoc = (delta_t(i - 1) / tau1 ^ 2) * dtau1_dsoc * alpha1;
        dalpha2_dsoc = (delta_t(i - 1) / tau2 ^ 2) * dtau2_dsoc * alpha2;
        g1 = (Up1_est(i - 1) - I(i - 1) * R1) * dalpha1_dsoc + (1 - alpha1) * I(i - 1) * dR1_dsoc;
        g2 = (Up2_est(i - 1) - I(i - 1) * R2) * dalpha2_dsoc + (1 - alpha2) * I(i - 1) * dR2_dsoc;
        % 计算状态转移雅可比矩阵
        F = [1, 0, 0;
            g1, alpha1, 0;
            g2, 0, alpha2];
        % 预测协方差矩阵
        P = F * P * F' + Q;
        % 根据ocv-soc关系，预测ocv
        ocv_pred = interp1(SOC_list, OCV_list, x(1), 'linear');
        % 用当前soc去插值R0，减小电流变化引入的电压预测误差
        R0 = params_interp(soc_grid, rc_grid, x(1));
        % 预测观测值端电压Ut
        Ut_pred = ocv_pred - R0 * I(i) - Up1_est(i) - Up2_est(i);
        % 计算残差
        Ut_residual(i) = Ut(i) - Ut_pred;
        % 计算观测雅可比矩阵
        docv_dsoc = get_slope(SOC_list, ocv_soc_slopes, x(1));
        dR0_dsoc = get_slope(soc_grid, rc_slopes(:, 1), x(1));
        H = [docv_dsoc - dR0_dsoc * I(i), -1, -1];
        % 计算卡尔曼增益
        K = P * H' / (H * P * H' + R);
        % 更新状态向量
        x = x + K * Ut_residual(i);
        x(1) = checkSocBounds(x(1), soc_min, soc_max, tolerance, i, 'correct');
        % 更新协方差矩阵
        P = (eye(size(x, 1)) - K * H) * P;
        % 更新修正后的soc Up1 Up2
        soc_est(i) = x(1);
        Up1_est(i) = x(2);
        Up2_est(i) = x(3);
    end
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

function slope = get_slope(soc_grid, slopes, soc)
    if soc < soc_grid(1) || soc > soc_grid(end)
        slope = zeros(1, size(slopes, 2));
        return;
    end
    idx = find(soc_grid <= soc, 1, 'last');
    idx = min(idx, size(slopes, 1)); 
    slope = slopes(idx, :);
end
