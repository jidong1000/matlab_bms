function [SOC_est, Ut_est] = EKF(delta_t, I, Ut, params, SOC_list, OCV_list, SOC_0)
    SOC_est = zeros(size(I));
    Up_est = zeros(size(I));
    Ut_est = zeros(size(I));
    Ut_residual = zeros(size(I));

    soc_min = SOC_list(1);
    soc_max = SOC_list(end);
    soc_tolerance = 0.1;
    SOC_est(1) = checkSocBounds(SOC_0, soc_min, soc_max, soc_tolerance, 1, 'Initial');
    Up_est(1) = 0;
    OCV_0 = interp1(SOC_list, OCV_list, SOC_est(1), 'linear');
    Ut_est(1) = OCV_0 - params(1) * I(1) - Up_est(1);
    Ut_residual(1) = Ut(1) - Ut_est(1);
    slopes = diff(OCV_list(:)) ./ diff(SOC_list(:));

    % 状态协方差
    P = [0.02 ^ 2, 0; 0, 0.02 ^ 2];
    % 过程噪声协方差
    Q = [1e-16, 0; 0, 1e-6];
    % 测量噪声方差
    R = 0.01 ^ 2;

    for i = 2:numel(I)
        % 更新alpha
        alpha = exp(-delta_t(i - 1) / (params(2) * params(3)));
        % 预测soc
        soc_pred = SOC_est(i - 1) - I(i - 1) * delta_t(i - 1) / (3600 * params(4));
        SOC_est(i) = checkSocBounds(soc_pred, soc_min, soc_max, soc_tolerance, i, 'Predicted');
        % 预测Up
        Up_est(i) = alpha * Up_est(i - 1) + (1 - alpha) * params(2) * I(i - 1);
        % 更新状态变量
        x = [SOC_est(i), Up_est(i)].';
        % 预测当前OCV
        OCV_est = interp1(SOC_list, OCV_list, x(1), 'linear');
        % 状态转移雅可比
        F = [1, 0; 0, alpha];
        % 计算状态协方差
        P = F * P * F.' + Q;
        % 预测端电压
        Ut_est(i) = OCV_est - params(1) * I(i) - Up_est(i);
        Ut_residual(i) = Ut(i) - Ut_est(i);
        % 更新H
        idx = find(SOC_list <= x(1), 1, 'last');
        idx = min(idx, numel(slopes));
        % 观测雅可比
        H = [slopes(idx), -1];
        % 计算卡尔曼增益K
        K = P * H.' / (H * P * H.' + R);
        % 更新状态向量
        x = x + K * Ut_residual(i);
        x(1) = checkSocBounds(x(1), soc_min, soc_max, soc_tolerance, i, 'Corrected');
        % 更新协方差
        P = (eye(2) - K * H) * P;
        % 用实测端电压修正后 更新SOC Up预测值
        SOC_est(i) = x(1);
        Up_est(i) = x(2);    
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
