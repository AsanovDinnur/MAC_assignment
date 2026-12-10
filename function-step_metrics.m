function [OS, Ts, Tr, yss] = step_metrics(t, y)
%STEP_METRICS  Percent overshoot, 2% settling time, 10-90% rise time, final value.
yss = y(end);
yn  = y(:) / yss;                       % normalized response (works for +/- steps)
OS  = max(0, (max(yn) - 1) * 100);
k   = find(abs(yn - 1) > 0.02, 1, 'last');
if isempty(k), Ts = 0; else, Ts = t(min(k + 1, numel(t))); end
Tr  = t(find(yn >= 0.9, 1)) - t(find(yn >= 0.1, 1));
end
