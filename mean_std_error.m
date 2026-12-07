function [mean_value, error_95, n_eff] = mean_std_error(samples)
samples = samples(:);
valid_samples = samples(~isnan(samples));
num_valid = numel(valid_samples);

if num_valid == 0
    mean_value = NaN;
    error_95 = NaN;
    n_eff = NaN;
    return;
end

mean_value = mean(valid_samples);
centered_samples = samples - mean_value;
valid_mask = ~isnan(samples);
variance_sum = sum(centered_samples(valid_mask) .^ 2);

if variance_sum == 0
    n_eff = num_valid;
    error_95 = 0;
    return;
end

num_lags = min(20, numel(samples) - 1);
acf_sum = 0;
for lag = 1:num_lags
    lagged_valid = valid_mask(1:end-lag) & valid_mask(1+lag:end);
    lagged_samples = centered_samples(1:end-lag);
    lead_samples = centered_samples(1+lag:end);
    num_valid_pairs = nnz(lagged_valid);
    if num_valid_pairs > 0
        acf_sum = acf_sum + ...
            sum(lagged_samples(lagged_valid) .* lead_samples(lagged_valid)) ...
            / variance_sum * (numel(lagged_valid) / num_valid_pairs);
    end
end
n_eff_d = 1 + 2 * acf_sum;

n_eff = min(num_valid, max(1, num_valid / n_eff_d));
error_95 = 1.96 * std(valid_samples) / sqrt(n_eff);
end