function generate_fig3_channel_baselines_v2(trial_source, result_dir)
% Plot Fig. 3 with control-variate estimates of the nonlinear DOA RMSE.
% With no arguments, reuse the saved 10,000-trial sweep. Pass a v1 MAT
% filename to use another saved sweep, or a trial count to run v1 first.
% Raw RMSE and its confidence interval remain in the original CSV columns.
arguments
    trial_source = ""
    result_dir (1, 1) string = ""
end

script_dir = fileparts(mfilename('fullpath'));
if strlength(result_dir) == 0
    result_dir = fullfile(script_dir, 'results_v2');
end
if isnumeric(trial_source)
    raw_dir = fullfile(result_dir, 'raw_v1');
    generate_fig3_channel_baselines_v1(trial_source, raw_dir);
    source_mat = fullfile(raw_dir, 'trial_results.mat');
else
    source_mat = string(trial_source);
    assert(isscalar(source_mat) && ~ismissing(source_mat), ...
        'Pass one v1 MAT filename or a trial count.');
    if strlength(source_mat) == 0
        source_mat = fullfile(script_dir, 'results_high_mc', 'trial_results.mat');
    end
end
assert(isfile(source_mat), 'Trial file not found: %s', source_mat);
data = load(source_mat);
summary = data.summary;
methods = unique(string(summary.Method), 'stable');
snr = data.cfg.snr_dB(:);
num_trials = data.num_trials;
num_methods = numel(methods);
raw_mse = data.trials.doa_mse_deg2;
assert(isequal(size(raw_mse, [1, 2, 3]), [num_trials, num_methods, numel(snr)]) ...
    && isequal(string(summary.Method), repmat(methods, numel(snr), 1)) ...
    && isequal(summary.Training_SNR_dB, repelem(snr, num_methods)), ...
    'Unexpected trial layout. Use results saved by the Fig. 3 simulation.');

[local_mse, local_mean] = replay_local_doa_errors(data);
root_bound = summary.Root_DOA_CRLB_deg(1:num_methods:end);
assert(max(abs(sqrt(local_mean(:)) - root_bound)) < 1e-10 * max(root_bound), ...
    'The linear control mean does not agree with the saved DOA CRLB.');

% GN and WF share the full intensity model with the local approximation.
% A fixed coefficient of one cancels the leading random squared error.
% The linearized baseline keeps its conventional Monte Carlo estimator.
use_control = ismember(methods, ["Projected WF", "Joint damped GN"]);
coefficient = reshape(double(use_control), 1, num_methods, 1);
cv_mse = raw_mse - coefficient .* (local_mse - local_mean);
mean_mse = reshape(mean(cv_mse, 1), [], 1);
mse_se = reshape(std(cv_mse, 0, 1), [], 1) / sqrt(num_trials);
raw_se = reshape(std(raw_mse, 0, 1), [], 1) / sqrt(num_trials);
assert(all(isfinite(mean_mse) & mean_mse > 0), ...
    'The estimated population MSE must be positive to plot an RMSE.');

summary.DOA_RMSE_CV_deg = sqrt(mean_mse);
summary.DOA_CV_CI95_Lower_deg = sqrt(max(0, mean_mse - 1.96 * mse_se));
summary.DOA_CV_CI95_Upper_deg = sqrt(mean_mse + 1.96 * mse_se);
summary.Local_Linear_RMSE_deg = repelem(sqrt(reshape(mean(local_mse, 1), [], 1)), num_methods);
summary.DOA_CV_MSE_Gap_pct = ...
    100 * (mean_mse ./ summary.Root_DOA_CRLB_deg.^2 - 1);
summary.DOA_MSE_Raw_SE_deg2 = raw_se;
summary.DOA_MSE_CV_SE_deg2 = mse_se;
summary.DOA_CV_Coefficient = repmat(double(use_control), numel(snr), 1);

if ~isfolder(result_dir)
    mkdir(result_dir);
end
writetable(summary, fullfile(result_dir, 'snr_sweep_v2.csv'));
data.summary = summary;
data.control_variate = struct('source_mat', source_mat, 'local_mse_deg2', local_mse, ...
    'local_mean_mse_deg2', local_mean, 'coefficients', coefficient);
save(fullfile(result_dir, 'trial_results_v2.mat'), '-struct', 'data');
export_panels(summary, result_dir);

gn = summary(summary.Method == "Joint damped GN", :);
fprintf('SNR (dB) | raw DOA RMSE | CV DOA RMSE | root CRLB (deg)\n');
for k = 1:height(gn)
    fprintf('%8g | %12.6f | %11.6f | %19.6f\n', gn.Training_SNR_dB(k), ...
        gn.DOA_RMSE_deg(k), gn.DOA_RMSE_CV_deg(k), gn.Root_DOA_CRLB_deg(k));
end
fprintf('Saved the %d-trial Fig. 3 v2 results to %s\n', num_trials, result_dir);
end

function [local_mse, local_mean] = replay_local_doa_errors(data)
% Replay the v1 RandStream calls in the original order and array shape.
% In the local model, J^+ w has covariance sigma_w^2 (J'J)^(-1).
num_angles = 2 * data.cfg.num_users;
[Q, R] = qr(data.J_true, 0);
assert(rank(R) == size(R, 2), 'The true-point Jacobian must have full column rank.');
parameter_map = R \ Q.';
angle_map_deg = rad2deg(parameter_map(1:num_angles, :));
num_pilots = size(data.model.pilots, 1);
num_elements = numel(data.model.reference);
noise_variance = data.noise_variance(:);
num_snr = numel(noise_variance);
local_mse = zeros(data.num_trials, 1, num_snr);
local_mean = reshape(noise_variance * mean(sum(angle_map_deg.^2, 2)), 1, 1, []);
for snr_idx = 1:num_snr
    stream = RandStream('mt19937ar', 'Seed', data.cfg.noise_seed + snr_idx);
    noise_std = sqrt(noise_variance(snr_idx));
    for k = 1:data.num_trials
        noise = noise_std * randn(stream, num_pilots, num_elements);
        local_mse(k, 1, snr_idx) = mean((angle_map_deg * noise(:)).^2);
    end
end
end

function export_panels(summary, result_dir)
snr = unique(summary.Training_SNR_dB);
methods = ["Joint damped GN", "Projected WF", "Linearized LS"];
colors = [0.00, 0.38, 0.68; 0.49, 0.18, 0.56; 0.33, 0.57, 0.22];
styles = {'o-', 's--', '^-'};
marker_indices = {1:2:numel(snr), 2:2:numel(snr), 1:numel(snr)};
panel_names = ["fig3_channel_nmse_v2", "fig3_doa_rmse_crlb_v2"];
axis_labels = ["Channel NMSE (dB)", "DOA RMSE (degree)"];
gn = summary(summary.Method == methods(1), :);
canvas = [300, 240] / 72;

for panel_idx = 1:2
    fig = figure('Color', 'w', 'Position', [100, 100, 400, 320], 'Visible', 'off', ...
        'PaperUnits', 'inches', 'PaperPositionMode', 'manual', ...
        'PaperSize', canvas, 'PaperPosition', [0, 0, canvas], 'InvertHardcopy', 'off');
    ax = axes(fig, 'Units', 'normalized', 'Position', [0.165, 0.153, 0.81, 0.806], ...
        'PositionConstraint', 'innerposition', 'FontName', 'Times New Roman', ...
        'FontSize', 11, 'XTick', snr(1:2:end));
    hold(ax, 'on');
    grid(ax, 'on');
    box(ax, 'on');
    xlim(ax, [snr(1) - 0.6, snr(end) + 0.6]);
    xlabel(ax, 'Training SNR (dB)');
    ylabel(ax, axis_labels(panel_idx));

    is_doa = panel_idx == 2;
    labels = methods;
    if is_doa
        values = summary.DOA_RMSE_CV_deg;
        labels(1:2) = ["Joint damped GN (CV, 95% CI)", "Projected WF (CV)"];
        ax.YScale = 'log';
        ax.YMinorGrid = 'on';
        errorbar(ax, snr, gn.DOA_RMSE_CV_deg, ...
            gn.DOA_RMSE_CV_deg - gn.DOA_CV_CI95_Lower_deg, ...
            gn.DOA_CV_CI95_Upper_deg - gn.DOA_RMSE_CV_deg, ...
            'LineStyle', 'none', 'Color', colors(1, :), 'LineWidth', 0.9, 'CapSize', 5, ...
            'HandleVisibility', 'off');
        positive_ci = gn.DOA_CV_CI95_Lower_deg(gn.DOA_CV_CI95_Lower_deg > 0);
        y_min = min([0.9 * min([values; gn.Root_DOA_CRLB_deg]); 0.98 * positive_ci]);
        y_max = max([1.12 * max([values; gn.Root_DOA_CRLB_deg]); 1.02 * gn.DOA_CV_CI95_Upper_deg]);
        ylim(ax, [y_min, y_max]);
    else
        values = summary.Channel_NMSE_dB;
    end
    lines = gobjects(1, numel(methods));
    for k = 1:numel(methods)
        selected = summary.Method == methods(k);
        lines(k) = plot(ax, snr, values(selected), styles{k}, ...
            'Color', colors(k, :), 'LineWidth', 1.35, 'MarkerSize', 5, ...
            'MarkerIndices', marker_indices{k}, 'DisplayName', labels(k));
    end
    if is_doa
        lines(end + 1) = plot(ax, snr, gn.Root_DOA_CRLB_deg, 'k:', ...
            'LineWidth', 1.4, 'DisplayName', 'Root CRLB');
        labels(end + 1) = "Root CRLB";
    end
    legend(ax, lines, cellstr(labels), 'Location', 'southwest', 'FontName', 'Times New Roman', ...
        'FontSize', 9, 'Interpreter', 'none');
    file_base = fullfile(result_dir, panel_names(panel_idx));
    print(fig, file_base + ".eps", '-depsc', '-painters', '-loose');
    print(fig, file_base + ".png", '-dpng', '-r300');
    savefig(fig, file_base + ".fig");
    close(fig);
end
end
