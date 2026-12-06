%% autocorrelation function and effective sample size calculation

function [mean_value, error_95, n_eff] = mean_std_error(samples)
samples = samples(:);
centered_samples = samples - mean(samples);
variance_sum = sum(centered_samples .^ 2);

num_lags = min(20, numel(samples) - 1);
acf_sum = 0;
for lag = 1:num_lags
    acf_sum = acf_sum + ...
        sum(centered_samples(1:end-lag) .* centered_samples(1+lag:end)) ...
        / variance_sum;
end
n_eff_d = 1 + 2 * acf_sum;

n_eff = numel(samples) / n_eff_d;
mean_value = mean(samples);
error_95 = 1.96 * std(samples) / sqrt(n_eff);
end
