%% 参数辨识
% 该文件路径
file_path = fileparts(mfilename("fullpath"));
data_path = fullfile(fileparts(file_path), 'identity', 'HPPC_25C_full.csv');
opts = detectImportOptions(data_path, 'Delimiter', ',');
raw_data = readtable(data_path, opts);

I = -raw_data.Current;
time = raw_data.Time;
Ut = raw_data.Voltage;
dt = diff(time);
Ah = -raw_data.Ah;
Q = 2.9;

[start_pulse_idx, end_pulse_idx, start_rest_idx, end_rest_idx] = find_pulse(time, I);
R0 = nan(size(start_pulse_idx));
N = numel(start_pulse_idx);
Ip_list = nan(N, 1);
fit_params = nan(N, 5);
soc = 1 - Ah(start_pulse_idx - 1) / Q;
for i = 1:N
    % fprintf('第 %d 个脉冲：start_pulse_idx = %d, end_pulse_idx = %d\n', i, start_pulse_idx(i), end_pulse_idx(i));
    % fprintf('第 %d 个静置：start_rest_idx = %d, end_rest_idx = %d\n', i, start_rest_idx(i), end_rest_idx(i));
    % 计算R0
    dt_pulse = diff(time(start_pulse_idx(i):end_pulse_idx(i)));
    dt_mean = mean(dt_pulse);
    R0_tmp1 = NaN;
    R0_tmp2 = NaN;
    % 对于采样时间大于2倍采用周期均值的数据予以排除
    if (time(start_pulse_idx(i)) - time(start_pulse_idx(i) - 1)) <= 2 * dt_mean
        R0_tmp1 = -(Ut(start_pulse_idx(i)) - Ut(start_pulse_idx(i) - 1)) / (I(start_pulse_idx(i)) - I(start_pulse_idx(i) - 1));
    end
    if (time(end_pulse_idx(i) + 1) - time(end_pulse_idx(i))) <= 2 * dt_mean
        R0_tmp2 = -(Ut(end_pulse_idx(i) + 1) - Ut(end_pulse_idx(i))) / (I(end_pulse_idx(i) + 1) - I(end_pulse_idx(i)));
    end
    if isfinite(R0_tmp1) && isfinite(R0_tmp2)
        R0(i) = mean([R0_tmp1, R0_tmp2]);
    elseif isfinite(R0_tmp1)
        R0(i) = R0_tmp1;
    elseif isfinite(R0_tmp2)
        R0(i) = R0_tmp2;
    end

    % 选取静置段的idx范围
    idx = start_rest_idx(i):end_rest_idx(i);
    % 脉冲持续时间
    Tp = time(start_rest_idx(i)) - time(start_pulse_idx(i));
    % 放电电流
    Ip = median(I(start_pulse_idx(i):end_pulse_idx(i)));
    Ip_list(i) = Ip;
    % 有采样断点的数据排除
    maxGap = 100;
    gapIdx = find(diff(time(idx)) > maxGap, 1, 'first');
    if ~isempty(gapIdx)
        idx = idx(1:gapIdx);
    end
    % 转化为相对时间
    t_relative = time(idx) - time(idx(1));
    % 取出相应的端电压
    Ut_meas = Ut(idx);
    % [B, log(A1), log(A2), log(tau1), log(tau2)]
    Ut_model = @(param) param(1) - exp(param(2) - t_relative / exp(param(4))) - exp(param(3) - t_relative / exp(param(5)));
    % 损失函数
    residual = @(p) Ut_meas - Ut_model(p);
    % 初值
    A0 = max((Ut_meas(end) - Ut_meas(1)) / 2, 1e-6);
    p0 = [Ut_meas(end), log(A0), log(A0), log(2), log(40)];
    options = optimoptions('lsqnonlin', 'Display', 'off');
    % 非线性最小二乘
    [p_fit, sse, ~, exitflag] = lsqnonlin(residual, p0, [], [], options);
    if exitflag <= 0
        fprintf('第 %d 段拟合未正常结束， exitingflag = %d\n', i, exitflag);
        continue
    end

    B = p_fit(1);
    A1 = exp(p_fit(2));
    A2 = exp(p_fit(3));
    tau1 = exp(p_fit(4));
    tau2 = exp(p_fit(5));
    R1 = A1 / (Ip * (1 - exp(-Tp / tau1)));
    R2 = A2 / (Ip * (1 - exp(-Tp / tau2)));
    C1 = tau1 / R1;
    C2 = tau2 / R2;   
    % 统一区分快支路和慢支路
    if tau1 > tau2
        [R1, R2] = deal(R2, R1);
        [C1, C2] = deal(C2, C1);
    end
    fit_params(i, :) = [R1, R2, C1, C2, B];
end
results = array2table([(1:N)', R0(:), fit_params, soc(:), Ip_list], 'VariableNames',{'Pulse', 'R0', 'R1', 'R2', 'C1', 'C2', 'B', 'soc', 'Ip'});
disp(results);
I_target = 1 * Q;
I_tol = 0.05;

param_names = {'R0', 'R1', 'R2', 'C1', 'C2'};
params = results{:, param_names};
valid = abs(results.Ip - I_target) <= I_tol & isfinite(results.soc) & all(isfinite(params) & params > 0, 2);
params_table = results(valid, [{'soc'}, param_names]);
params_table = sortrows(params_table, 'soc');
params_table_path = fullfile(file_path, 'params_table.mat');
save(params_table_path, 'params_table');
%% 画图
% 利用辨识参数重建端电压
k_fit = 6;
k_test = 7;
test_idx = start_pulse_idx(k_test):end_rest_idx(k_test);
pluse_mask = test_idx <= end_pulse_idx(k_test);
rest_mask = test_idx >= start_rest_idx(k_test);
t_test = time(test_idx) - time(test_idx(1));
I_test = I(test_idx);
Ut_test_meas = Ut(test_idx);
tau1_test = results.R1(k_fit) * results.C1(k_fit);
tau2_test = results.R2(k_fit) * results.C2(k_fit);
% 计算极化电压
Up1 = zeros(size(t_test));
Up2 = zeros(size(t_test));

for j = 2:numel(t_test)
    dt_test = t_test(j) - t_test(j - 1);
    alpha1 = exp(-dt_test / tau1_test);
    alpha2 = exp(-dt_test / tau2_test);

    Up1(j) = alpha1 * Up1(j - 1) + (1 - alpha1) * results.R1(k_fit) * I_test(j - 1);
    Up2(j) = alpha2 * Up2(j - 1) + (1 - alpha2) * results.R2(k_fit) * I_test(j - 1);
end
Ut_test = results.B(k_test) - results.R0(k_fit) * I_test - Up1 - Up2;
err = Ut_test_meas - Ut_test;
pluse_rmse = sqrt(mean(err(pluse_mask) .^ 2));
rest_rmse = sqrt(mean(err(rest_mask) .^ 2));
fprintf('pluth RMSE = %4fV\nrest RMSE = %.4f\n', pluse_rmse, rest_rmse);
figure;
plot(t_test, Ut_test_meas, 'k', t_test, Ut_test, 'r', LineWidth=1.2);
xlabel('时间（s）');
ylabel('端电压（V）');
legend('实测', '2RC重建', 'Location', 'best');
grid on;
