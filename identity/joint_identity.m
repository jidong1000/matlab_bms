file_pwd = fullfile(fileparts(mfilename('fullpath')), 'HPPC_25C_full.csv');
T = readtable(file_pwd, 'Delimiter', ',');
T.Properties.VariableNames

I = -T.Current;
V = T.Voltage;
time = T.Time;

function U_p = polarization_voltage(I, Delta_t, R1, tau)
% 用实际采样间隔和每个区间起点的电流递推，初始极化电压为零。
    U_p = zeros(size(I));
    alpha = exp(-Delta_t / tau);
    for k = 1:numel(Delta_t)
        U_p(k + 1) = alpha(k) * U_p(k) + (1 - alpha(k)) * R1 * I(k);
    end
end
%% 由脉冲的接通和断开电流阶跃估算 R0
R0_id = [1944, 2045];
R0_TMP = zeros(size(R0_id));
for i = 1:length(R0_id) 
    R0_TMP(i) = abs(V(R0_id(i)) - V(R0_id(i) + 1)) / abs(I(R0_id(i)) - I(R0_id(i) + 1));
end
R0 = mean(R0_TMP);
fprintf("R0 = %.4f\n", R0);

%% 用断流恢复模型估算电压基线 B 和联合拟合的初值
pulse_rows = 1945:2045;
rest_rows = 2046:2345;
t_off = time(rest_rows(1));
% 定义新变量，以断流后的第一采样时刻为零时刻
s = time(rest_rows) - t_off;
rest_voltage = V(rest_rows);

% 参数 params = [B, A, log(tau)]，用 exp(params(3)) 保证 tau 为正。
voltage_model = @(params) params(1) - params(2) * exp(-s / exp(params(3)));
% 初始化阶段的目标：最小化恢复段电压残差平方和（SSE）。
loss = @(trial) sum((rest_voltage - voltage_model(trial)) .^ 2);
% 恢复段拟合的参数初值
p0 = [rest_voltage(end), rest_voltage(end) - rest_voltage(1), log(5)];
options = optimset('TolX', 1e-9, 'TolFun', 1e-12);
% 用 fminsearch 的 Nelder–Mead 单纯形法拟合 B、A 和 log(tau)。
p_fit = fminsearch(loss, p0, options);

% 恢复模型的渐近电压，作为下一阶段的固定基线 B。
B = p_fit(1);
% 断流初始极化电压
A = p_fit(2);
tau_initial = exp(p_fit(3));

Ip = mean(I(pulse_rows));
Tp = t_off - time(pulse_rows(1));
% 断流后，欧姆内阻压降消失
R1_initial = A / (Ip * (1 - exp(-Tp / tau_initial)));

%% 联合拟合放电段和恢复段，辨识 R1 和 tau 后计算 C1
replay_rows = (pulse_rows(1) - 3:rest_rows(end)).';
% 合并时间、电流和电压都相同的相邻记录，避免重复计入拟合误差。
keep = [true; diff(time(replay_rows)) ~= 0 | ...
    diff(I(replay_rows)) ~= 0 | diff(V(replay_rows)) ~= 0];
replay_rows = replay_rows(keep);
t_k = time(replay_rows);
I_k = I(replay_rows);
V_k = V(replay_rows);
Delta_t = diff(t_k);
relative_time = t_k - time(pulse_rows(1));

% 对处理后的记录进行分类，按照行号
pulse_mask = ismember(replay_rows, pulse_rows);
rest_mask = ismember(replay_rows, rest_rows);
% 每段按自身样本数归一化，两段权重各自合计为 1；脉冲前样本只用于递推。
weights = zeros(size(V_k));
weights(pulse_mask) = 1 / nnz(pulse_mask);
weights(rest_mask) = 1 / nnz(rest_mask);

% 联合拟合阶段固定 B 和 R0，按实测电流递推极化电压。
base_voltage = B - I_k * R0;
% 加权非线性最小二乘目标：放电段电压 MSE 与恢复段电压 MSE 相加。
joint_loss = @(trial) sum(weights .* (base_voltage - polarization_voltage(I_k, Delta_t, exp(trial(1)), exp(trial(2))) - V_k).^2);
% 用 fminsearch 的 Nelder–Mead 单纯形法搜索 log(R1) 和 log(tau)。
joint_fit = fminsearch(joint_loss, log([R1_initial, tau_initial]), options);
R1 = exp(joint_fit(1));
tau = exp(joint_fit(2));
C1 = tau / R1;

fprintf('B = %.6f V\n', B);
fprintf('A = %.3f, R1 = %.3f mOhm, tau = %.3f s, C1 = %.1f F\n', A, R1 * 1000, tau, C1);

%% 用实测电流计算极化电压
U_p = polarization_voltage(I_k, Delta_t, R1, tau);
figure;
plot(relative_time, U_p);
title("极化电压");
xlabel("时间 (s)");
ylabel("极化电压 (V)");

%% 画出仿真端电压和实测端电压的对比图
U_sim = base_voltage - U_p;
error_mV = (U_sim - V_k) * 1000;
fprintf('端电压 RMSE:%.2f mV\n', sqrt(mean(error_mV.^2)));
figure;
plot(relative_time, U_sim, 'blue');
hold on;
plot(relative_time, V_k, 'red');
hold off;
xlabel("时间 (s)");
ylabel("端电压 (V)");
legend("U_{sim}", "U_{real}");

%% 用另一段脉冲来验证辨识参数的性能
test_pre_rows = 99:101;
test_pulse_rows = 102:202;
test_rest_rows = 203:502;
test_rows = test_pulse_rows(1):test_rest_rows(end);

test_t = time(test_rows);
test_V = V(test_rows);
test_I = I(test_rows);

test_dt = diff(test_t);
test_B = mean(V(test_pre_rows));
test_U_p = polarization_voltage(test_I, test_dt, R1, tau);
test_U_sim = test_B - test_U_p - R0 * test_I;

test_error = (test_U_sim - test_V) * 1000;
fprintf("测试段 RMSE:%.3fmV\n", sqrt(mean(test_error .^ 2)));

test_relative_time = test_t - time(test_pulse_rows(1));
figure;
plot(test_relative_time, test_U_sim, "blue");
hold on;
plot(test_relative_time, test_V, "red");
hold off;
legend("fit", "measured", "Location","best");
ylabel("端电压(V)");

%% Export 25 C HPPC parameters for the Python 1RC model
script_dir = fileparts(mfilename('fullpath'));
output_dir = fullfile(script_dir, '..', '..', '..', 'BMS', 'transformer', 'Transformer-EKF', 'data');
params_file = fullfile(output_dir, 'ECM_1RC_25C_HPPC.mat');
save(params_file, 'R0', 'R1', 'C1', '-v7');
