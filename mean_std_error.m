function [mean_value, error_95, n_eff] = mean_std_error(samples)

validateattributes(samples, {'numeric'}, ...
    {'vector', 'real', 'finite', 'numel', [2 Inf]}, mfilename, 'samples');

samples = samples(:);
A = autocorr(samples);
n_eff_d = 1 + 2 * sum(A(2:end));

if n_eff_d <= 0
    error('non positive sample size');
end

n_eff = numel(samples) / n_eff_d;
mean_value = mean(samples);
error_95 = 1.96 * std(samples) / sqrt(n_eff);
end
