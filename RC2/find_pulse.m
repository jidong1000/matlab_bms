function [start_pulse_idx, end_pulse_idx, start_rest_idx, end_rest_idx] = find_pulse(time, I)
    start_pulse_idx = [];
    end_pulse_idx = [];
    start_rest_idx = [];
    end_rest_idx = [];

    counts = 0;
    flag = 0;

    for i = 1:numel(time)
        if I(i) ~= 0 && flag == 0
            flag = 1;
            counts = counts + 1;
            start_pulse_idx(counts) = i;    %#ok<AGROW>
            if counts ~= 1
                end_rest_idx(counts - 1) = start_pulse_idx(counts) - 1;     %#ok<AGROW>
            end
        elseif I(i) == 0 && flag ~= 0
            flag = 0;
            end_pulse_idx(counts) = i - 1;      %#ok<AGROW>
            start_rest_idx(counts) = i;     %#ok<AGROW>
        else
            continue
        end
    end
    end_rest_idx(counts) = numel(time);
end