function [mean_value, error_95, n_eff] = mean_std_error(samples)
samples = samples(:);
valid_mask = ~isnan(samples);
valid_samples = samples(valid_mask);
num_valid = numel(valid_samples);

if num_valid == 0
    mean_value = NaN; error_95 = NaN; n_eff = NaN;
    return;
end

mean_value = mean(valid_samples);
centered = samples - mean_value;
variance_sum = sum(centered(valid_mask).^2);

if variance_sum == 0
    n_eff = num_valid;
    error_95 = 0;
    return;
end

num_lags = min(floor(numel(samples)/4), numel(samples) - 1);
tau_sum = 0;
for lag = 1:num_lags
    pair_mask = valid_mask(1:end-lag) & valid_mask(1+lag:end);
    num_pairs = nnz(pair_mask);
    if num_pairs == 0, break; end
    a = centered(1:end-lag);
    b = centered(1+lag:end);
    r = sum(a(pair_mask) .* b(pair_mask)) / variance_sum ...
        * (numel(pair_mask) / num_pairs);
    if r <= 0, break; end       
    tau_sum = tau_sum + r;
end

tau = 1 + 2 * tau_sum;       
n_eff = min(num_valid, num_valid / tau);
error_95 = 1.96 * std(valid_samples) / sqrt(n_eff);
end