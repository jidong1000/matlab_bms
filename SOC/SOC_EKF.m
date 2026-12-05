% EKF的任务是用能测到的电流和端电压，估计不能直接测得的SOC
raw_file = fullfile("D:\project\matlab_project\BMS\datasets\Panasonic 18650PF Data\Panasonic 18650PF Data\25degC\Drive cycles\03-21-17_00.29 25degC_UDDS_Pan18650PF.mat");
raw_data = load(raw_file, "meas");
soc_path = fileparts(mfilename('fullpath'));
data = load(fullfile(soc_path, 'OCV_SOC_25C_C20.mat'), 'SOC_list', 'OCV_list');

time = raw_data.meas.Time;
Ut = raw_data.meas.Voltage;
I = -raw_data.meas.Current;

delta_t = diff(time);
params = [0.0236, 0.017086, 59.6, 2.9];
SOC_0 = 0.95;
SOC_ref_0 = 1.0;
[SOC_est, Ut_est] = EKF(delta_t, I, Ut, params, data.SOC_list, data.OCV_list, SOC_0);

Ah = raw_data.meas.Ah;
SOC_ref = SOC_ref_0 + (Ah - Ah(1)) / params(4);

%% 画图
figure
plot(time, SOC_est * 100, 'r');
ylabel('SOC(%)')
grid on;
hold on;
plot(time, SOC_ref * 100, 'b');
legend('EKF estimate', 'Ah reference');
hold off;
%% 指标
err = (SOC_est - SOC_ref) * 100;
MSE = mean(err .^ 2);
MAE = mean(abs(err));
MaxAE = max(abs(err));
fprintf('MSE = %4f%%, MAE = %4f%%, MaxAE = %4f%%\n', MSE, MAE, MaxAE);
