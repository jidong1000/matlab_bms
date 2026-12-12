%% 初始化
file_path = fileparts(mfilename("fullpath"));
root_path = fileparts(file_path);
data_path = fullfile("D:\project\matlab_project\BMS\datasets\Panasonic 18650PF Data\Panasonic 18650PF Data\25degC\Drive cycles\03-20-17_05.56 25degC_HWFTa_Pan18650PF.mat");
ocv_soc_path = fullfile(root_path, 'SOC', 'OCV_SOC_25C_C20.mat');
raw_data = load(data_path, "meas");
params_data = load(fullfile(file_path, 'params_table.mat'), 'params_table');
params_table = params_data.params_table;
ocv_soc_table = load(ocv_soc_path);

time = raw_data.meas.Time;
I = -raw_data.meas.Current;
Ut = raw_data.meas.Voltage;
Ah = -raw_data.meas.Ah;
capacity_Ah = 2.9;
soc_ref = (capacity_Ah - Ah) / capacity_Ah;
% 假设初始错误估计
soc_0 = 0.80;
%% 主函数
RC2_EKF_evaluate(ocv_soc_table, time, I, Ut, capacity_Ah, soc_0, soc_ref);

%% 评估2RC模型方法
function RC2_evaluate(params_table, ocv_soc_table, time, I, Ut, soc_ref)
    dt = diff(time);
    soc_grid = params_table.soc;
    % 对超出params_table.soc数值范围的数据进行限幅
    soc_query = min(max(soc_ref, soc_grid(1)), soc_grid(end));
    % 插值查找当前soc下符合的params
    tau1_grid = params_table.R1 .* params_table.C1;
    tau2_grid = params_table.R2 .* params_table.C2;
    rc = interp1(soc_grid, [params_table.R0, params_table.R1, params_table.R2, tau1_grid, tau2_grid], soc_query, 'linear');
    R0 = rc(:, 1);
    R1 = rc(:, 2);
    R2 = rc(:, 3);
    tau1 = rc(:, 4);
    tau2 = rc(:, 5);
    % 插值查找当前soc下的ocv
    ocv_grid = ocv_soc_table.SOC_list(:);
    ocv_query = min(max(soc_ref, ocv_grid(1)), ocv_grid(end));
    ocv = interp1(ocv_grid, ocv_soc_table.OCV_list(:), ocv_query, 'linear');
    % 计算极化电压
    Up1 = zeros(size(I));
    Up2 = zeros(size(I));
    
    for k = 2:numel(I)
        alpha1 = exp(-dt(k - 1) / tau1(k - 1));
        alpha2 = exp(-dt(k - 1) / tau2(k - 1));
    
        Up1(k) = alpha1 * Up1(k - 1) + (1 - alpha1) * I(k - 1) * R1(k - 1);
        Up2(k) = alpha2 * Up2(k - 1) + (1 - alpha2) * I(k - 1) * R2(k - 1);
    end
    % 预测端电压
    Ut_pred = ocv - R0 .* I - Up1 - Up2;
    % 计算性能指标
    err = Ut - Ut_pred;
    fprintf('RMSE = %.3fmV\n', 1000 * sqrt(mean(err .^ 2)));
    fprintf('MaxAE = %.3fmV\n', 1000 * max(abs(err)));

    tiledlayout(2, 1);
    nexttile;
    plot(time, Ut, 'k', time, Ut_pred, 'r')
    ylabel('端电压（V）');
    xlabel('时间（s）');
    legend('meas', 'pred', 'Location', 'best');
    grid on;
    
    nexttile;
    plot(time, err * 1000)
    ylabel('端电压残差（mV）');
    xlabel('时间（s）');
    grid on;
end
%% 评估EKF方法
function RC2_EKF_evaluate(ocv_soc_table, time, I, Ut, capacity_Ah, soc_0, soc_ref)
    soc_est = EKF_2RC(diff(time), I, Ut, capacity_Ah, ocv_soc_table.SOC_list,ocv_soc_table.OCV_list, soc_0) ;

    err_pp = 100 * (soc_est(:) - soc_ref(:));
    fprintf('2RC SOC RMSE = %.4f pp, MAE = %.4f pp\n', sqrt(mean(err_pp .^ 2)), mean(abs(err_pp)));

    figure;
    plot(time, 100 * soc_ref, 'k', time, 100 * soc_est, 'r');
    xlabel('时间（s）');
    ylabel('SOC（%）');
    legend('reference', 'pred', 'Location', 'best');
    grid on;
end
