function generate_fig3_channel_baselines_v1(num_trials, result_dir)
% Compare channel estimators under fixed spatial-reference pilot measurements.
arguments
    num_trials (1, 1) double {mustBeInteger, mustBeGreaterThanOrEqual(num_trials, 2)} = 1000
    result_dir (1, 1) string = ""
end

if strlength(result_dir) == 0
    result_dir = fullfile(fileparts(mfilename('fullpath')), 'results');
end
if ~isfolder(result_dir)
    mkdir(result_dir);
end

cfg.num_users = 2;
cfg.array_size = [8, 8];
cfg.num_pilots = 32;
cfg.reference_amplitude = 1.5;
cfg.theta_limits = deg2rad([0, 60]);
cfg.phi_limits = deg2rad([-30, 30]);
cfg.gain_limit = 2;
cfg.max_iterations = 320;
cfg.step_tolerance = 1e-7;
cfg.initial_lm_damping = 1e-2;
cfg.target_condition = 5e3;
cfg.snr_dB = (0:3:24).';
cfg.pilot_seed = 20260829;
cfg.noise_seed = 20261130;

L = cfg.num_users;
[z_index, y_index] = ndgrid(1:cfg.array_size(2), 1:cfg.array_size(1));
% Half-wavelength spacing and z varying fastest as in (3)-(5).
model.y_phase = pi * (y_index(:) - (cfg.array_size(1) + 1) / 2);
model.z_phase = pi * (z_index(:) - (cfg.array_size(2) + 1) / 2);
num_elements = numel(model.y_phase);
phase_indices = mod((0:num_elements - 1).', 4);
model.reference = cfg.reference_amplitude * (1i .^ phase_indices);

% Keep the original Fig. 3 QPSK prefix. It was drawn from 48 pilot rows.
pilot_stream = RandStream('mt19937ar', 'Seed', cfg.pilot_seed);
qpsk = [1+1i; -1+1i; -1-1i; 1-1i] / sqrt(2);
pilot_sequence = qpsk(randi(pilot_stream, 4, 48, L));
model.pilots = pilot_sequence(1:cfg.num_pilots, :);
linear_design = 2 * [real(model.pilots), -imag(model.pilots)];
assert(rank(linear_design) == 2 * L, 'The real-domain pilot design must have full column rank.');
linear_operator = linear_design \ eye(cfg.num_pilots);

theta_true = deg2rad([15; 35]);
phi_true = deg2rad([8; -10]);
gains_true = [exp(1i * 0.35); 0.85 * exp(-1i * 0.55)];
eta_true = [theta_true; phi_true; real(gains_true); imag(gains_true)];
H_true = channel_from_eta(eta_true, model);
channel_power = norm(H_true, 'fro')^2;
[field_true, steering_true] = pilot_field(eta_true, model);
mu_true = abs(field_true).^2;
noise_variance = mean(mu_true.^2, 'all') ./ 10.^(cfg.snr_dB / 10);
J_true = intensity_jacobian(eta_true, model, field_true, steering_true);
assert(rank(J_true) == 4 * L, 'The DOA and gain Jacobian must have full column rank.');

jac_err = verify_jacobian_fd(eta_true, model, J_true);
fprintf('Jacobian max finite-diff error at eta_true: %.3e\n', jac_err);

crlb_deg = sqrt(noise_variance) * unit_variance_doa_bound(J_true, L);

[theta_grid, phi_grid] = ndgrid(deg2rad(0:60), deg2rad(-30:30));
grid_angles = [theta_grid(:), phi_grid(:)];
dictionary = steering_vector(model, grid_angles(:, 1).', grid_angles(:, 2).');
angle_fit_options = optimset('Display', 'off', 'TolX', 1e-7, 'TolFun', 1e-10, ...
    'MaxIter', 120, 'MaxFunEvals', 240);

methods = ["Linearized LS"; "Projected WF"; "Joint damped GN"];
result_size = [num_trials, numel(methods), numel(cfg.snr_dB)];
trials.channel_nmse = zeros(result_size);
trials.doa_mse_deg2 = zeros(result_size);
trials.doa_err_deg = zeros(num_trials, 2 * L, numel(methods), numel(cfg.snr_dB));
trials.iterations = zeros(result_size);
trials.intensity_evaluations = zeros(result_size);
trials.stop_tolerance_met = NaN(result_size);
trials.gn_max_regularized_condition = zeros(num_trials, numel(cfg.snr_dB));
trials.gn_floor_activations = zeros(num_trials, numel(cfg.snr_dB));

fprintf('Fig. 3 comparison with %d paired trials per SNR and %d pilots.\n', ...
    num_trials, cfg.num_pilots);
for snr_idx = 1:numel(cfg.snr_dB)
    noise_stream = RandStream('mt19937ar', 'Seed', cfg.noise_seed + snr_idx);
    noise_std = sqrt(noise_variance(snr_idx));
    for trial_idx = 1:num_trials
        z = mu_true + noise_std * randn(noise_stream, size(mu_true));
        rotated_weights = linear_operator * (z - abs(model.reference.').^2);
        rotated_channel = rotated_weights(1:L, :) + 1i * rotated_weights(L + (1:L), :);
        H_linear = (rotated_channel ./ conj(model.reference.')).';

        [~, peak_index] = max(abs(dictionary' * H_linear).^2, [], 1);
        coarse_angles = grid_angles(peak_index, :);
        eta_start = fit_complex_gains(H_linear, coarse_angles, model, cfg);
        eta_linear = fit_linearized_angles(H_linear, coarse_angles, model, cfg, angle_fit_options);
        [eta_wf, wf] = projected_wf(z, eta_start, model, cfg);
        [eta_gn, gn] = joint_damped_gn(z, eta_start, model, cfg);

        estimates = [eta_linear, eta_wf, eta_gn];
        for method_idx = 1:numel(methods)
            eta = estimates(:, method_idx);
            H_hat = channel_from_eta(eta, model);
            trials.channel_nmse(trial_idx, method_idx, snr_idx) = ...
                norm(H_hat - H_true, 'fro')^2 / channel_power;
            angle_errors = rad2deg(eta(1:2 * L) - eta_true(1:2 * L));
            trials.doa_err_deg(trial_idx, :, method_idx, snr_idx) = angle_errors.';
            trials.doa_mse_deg2(trial_idx, method_idx, snr_idx) = mean(angle_errors.^2);
        end
        trials.iterations(trial_idx, 2:3, snr_idx) = [wf.iterations, gn.iterations];
        trials.intensity_evaluations(trial_idx, 2:3, snr_idx) = [wf.evaluations, gn.evaluations];
        trials.stop_tolerance_met(trial_idx, 2:3, snr_idx) = [wf.converged, gn.converged];
        trials.gn_max_regularized_condition(trial_idx, snr_idx) = gn.max_condition;
        trials.gn_floor_activations(trial_idx, snr_idx) = gn.floor_activations;
    end
    nmse_dB = 10 * log10(mean(trials.channel_nmse(:, :, snr_idx), 1));
    doa_rmse = sqrt(mean(trials.doa_mse_deg2(:, :, snr_idx), 1));
    gn_mean_bias = mean(trials.doa_err_deg(:, :, 3, snr_idx), 1);
    diff_to_crlb = doa_rmse(3) - crlb_deg(snr_idx);
    fprintf(['%2d dB | NMSE %.2f / %.2f / %.2f dB | DOA %.4f / %.4f / %.4f deg ' ...
        '(CRLB %.4f, diff %+.2e, max|bias| %.2e deg)\n'], ...
        cfg.snr_dB(snr_idx), nmse_dB, doa_rmse, crlb_deg(snr_idx), ...
        diff_to_crlb, max(abs(gn_mean_bias)));
end

summary = summarize_trials(trials, cfg.snr_dB, methods, num_trials, crlb_deg);
writetable(summary, fullfile(result_dir, 'snr_sweep.csv'));
save(fullfile(result_dir, 'trial_results.mat'), 'cfg', 'model', 'num_trials', ...
    'eta_true', 'noise_variance', 'J_true', 'jac_err', 'trials', 'summary');
plot_comparison(summary, methods, result_dir);
fprintf('Results saved to %s\n', result_dir);
end

function max_err = verify_jacobian_fd(eta, model, J_analytic)
eps_fd = 1e-7;
[f0, ~] = pilot_field(eta, model);
m0 = abs(f0(:)).^2;
J_fd = zeros(size(J_analytic));
for k = 1:numel(eta)
    e_k = zeros(size(eta));
    e_k(k) = eps_fd;
    [fp, ~] = pilot_field(eta + e_k, model);
    [fm, ~] = pilot_field(eta - e_k, model);
    mp = abs(fp(:)).^2;
    mm = abs(fm(:)).^2;
    J_fd(:, k) = (mp - mm) / (2 * eps_fd);
end
max_err = max(abs(J_analytic - J_fd), [], 'all');
end

function V = steering_vector(model, theta, phi)
phase = model.y_phase * (sin(theta) .* cos(phi)) ...
    + model.z_phase * (sin(theta) .* sin(phi));
V = exp(1i * phase);
end

function [H, V] = channel_from_eta(eta, model)
L = size(model.pilots, 2);
V = steering_vector(model, eta(1:L).', eta(L + (1:L)).');
gains = eta(2 * L + (1:L)) + 1i * eta(3 * L + (1:L));
H = V .* gains.';
end

function [field, V] = pilot_field(eta, model)
[H, V] = channel_from_eta(eta, model);
field = model.pilots * H.' + model.reference.';
end

function J = intensity_jacobian(eta, model, field, V)
L = size(model.pilots, 2);
J = zeros(numel(field), 4 * L);
for user = 1:L
    theta = eta(user);
    phi = eta(L + user);
    gain = eta(2 * L + user) + 1i * eta(3 * L + user);
    phase_theta = cos(theta) * (model.y_phase * cos(phi) + model.z_phase * sin(phi));
    phase_phi = sin(theta) * (-model.y_phase * sin(phi) + model.z_phase * cos(phi));

    weighted_field = 2 * conj(field) .* (model.pilots(:, user) * V(:, user).');
    J(:, user) = reshape(real(weighted_field .* (1i * gain * phase_theta.')), [], 1);
    J(:, L + user) = reshape(real(weighted_field .* (1i * gain * phase_phi.')), [], 1);
    J(:, 2 * L + user) = real(weighted_field(:));
    J(:, 3 * L + user) = -imag(weighted_field(:));
end
end

function eta = fit_complex_gains(H_linear, angles, model, cfg)
V = steering_vector(model, angles(:, 1).', angles(:, 2).');
gains = sum(conj(V) .* H_linear, 1).' / size(V, 1);
eta = project_parameters([angles(:, 1); angles(:, 2); real(gains); imag(gains)], cfg);
end

function eta = fit_linearized_angles(H_linear, angles, model, cfg, options)
lower = [cfg.theta_limits(1), cfg.phi_limits(1)];
upper = [cfg.theta_limits(2), cfg.phi_limits(2)];
for user = 1:cfg.num_users
    h = H_linear(:, user);
    normalization = numel(h) * max(sum(abs(h).^2), eps);
    objective = @(angle) steering_fit_loss(angle, h, normalization, model, lower, upper);
    angle = fminsearch(objective, angles(user, :), options);
    angles(user, :) = min(max(angle, lower), upper);
end
eta = fit_complex_gains(H_linear, angles, model, cfg);
end

function cost = steering_fit_loss(angle, h, normalization, model, lower, upper)
feasible = min(max(angle, lower), upper);
v = steering_vector(model, feasible(1), feasible(2));
cost = -abs(v' * h)^2 / normalization + sum((angle - feasible).^2);
end

function eta = project_parameters(eta, cfg)
L = cfg.num_users;
theta_idx = 1:L;
phi_idx = L + (1:L);
gain_real_idx = 2 * L + (1:L);
gain_imag_idx = 3 * L + (1:L);
eta(theta_idx) = min(max(eta(theta_idx), cfg.theta_limits(1)), cfg.theta_limits(2));
eta(phi_idx) = min(max(eta(phi_idx), cfg.phi_limits(1)), cfg.phi_limits(2));
gain = eta(gain_real_idx) + 1i * eta(gain_imag_idx);
gain = gain ./ max(1, abs(gain) / cfg.gain_limit);
eta(gain_real_idx) = real(gain);
eta(gain_imag_idx) = imag(gain);
end

function [eta, info] = joint_damped_gn(z, eta, model, cfg)
[field, V] = pilot_field(eta, model);
residual = z - abs(field).^2;
cost = 0.5 * sum(residual.^2, 'all');
identity = eye(numel(eta));
lambda_lm = cfg.initial_lm_damping;
info = struct('iterations', 0, 'evaluations', 1, 'converged', false, ...
    'max_condition', 0, 'floor_activations', 0);

for iter = 1:cfg.max_iterations
    J = intensity_jacobian(eta, model, field, V);
    normal = J.' * J;
    eigenvalues = eig(normal);
    largest = max(eigenvalues);
    smallest = max(min(eigenvalues), 0);
    % The eigenvalues of J.'*J are the squared singular values in (43).
    lambda_stab = max(0, (largest - cfg.target_condition * smallest) ...
        / (cfg.target_condition - 1));
    damping = max(lambda_lm, lambda_stab);
    info.max_condition = max(info.max_condition, (largest + damping) / (smallest + damping));
    info.floor_activations = info.floor_activations + (lambda_stab > lambda_lm);

    increment = (normal + damping * identity) \ (J.' * residual(:));
    relative_step = norm(increment) / (norm(eta) + 1e-8);
    candidate = project_parameters(eta + increment, cfg);
    [trial_field, trial_V] = pilot_field(candidate, model);
    trial_residual = z - abs(trial_field).^2;
    trial_cost = 0.5 * sum(trial_residual.^2, 'all');
    info.evaluations = info.evaluations + 1;
    if trial_cost < cost
        eta = candidate;
        field = trial_field;
        V = trial_V;
        residual = trial_residual;
        cost = trial_cost;
        lambda_lm = max(lambda_lm / 3, eps);
    else
        lambda_lm = min(10 * lambda_lm, 1e12);
    end
    if relative_step < cfg.step_tolerance
        info.converged = true;
        break
    end
end
info.iterations = iter;
end

function [eta, info] = projected_wf(z, eta, model, cfg)
[field, V] = pilot_field(eta, model);
residual = z - abs(field).^2;
cost = 0.5 * sum(residual.^2, 'all');
J = intensity_jacobian(eta, model, field, V);

% Fix the coordinate scaling at the common initial point. Real and
% imaginary components of each gain share a scale for disk projection.
L = cfg.num_users;
scale = sum(J.^2, 1).';
gain_real_idx = 2 * L + (1:L);
gain_imag_idx = 3 * L + (1:L);
gain_scale = (scale(gain_real_idx) + scale(gain_imag_idx)) / 2;
scale(gain_real_idx) = gain_scale;
scale(gain_imag_idx) = gain_scale;
scale = max(scale, max(max(scale) * 1e-6, eps));
step = 0.5;
info = struct('iterations', 0, 'evaluations', 1, 'converged', false);

for iter = 1:cfg.max_iterations
    gradient = -J.' * residual(:);
    direction = -gradient ./ scale;
    step = min(2 * step, 4);
    accepted = false;
    for backtrack = 1:24
        candidate = project_parameters(eta + step * direction, cfg);
        displacement = candidate - eta;
        [trial_field, trial_V] = pilot_field(candidate, model);
        trial_residual = z - abs(trial_field).^2;
        trial_cost = 0.5 * sum(trial_residual.^2, 'all');
        info.evaluations = info.evaluations + 1;
        if trial_cost <= cost + 1e-4 * (gradient.' * displacement)
            accepted = true;
            break
        end
        step = step / 2;
    end
    if ~accepted
        break
    end
    relative_step = norm(displacement) / (norm(eta) + 1e-8);
    eta = candidate;
    if relative_step < cfg.step_tolerance
        info.converged = true;
        break
    end
    residual = trial_residual;
    cost = trial_cost;
    J = intensity_jacobian(eta, model, trial_field, trial_V);
end
info.iterations = iter;
end

function root_crlb_deg = unit_variance_doa_bound(J, L)
J_doa = J(:, 1:2 * L);
[gain_basis, ~] = qr(J(:, 2 * L + 1:end), 0);
J_projected = J_doa - gain_basis * (gain_basis.' * J_doa);
F_doa = J_projected.' * J_projected;
covariance_bound = F_doa \ eye(2 * L);
root_crlb_deg = rad2deg(sqrt(trace(covariance_bound) / (2 * L)));
end

function summary = summarize_trials(trials, snr_dB, methods, num_trials, crlb_deg)
num_methods = numel(methods);
channel_nmse_dB = 10 * log10(reshape(mean(trials.channel_nmse, 1), [], 1));
mse_doa = reshape(mean(trials.doa_mse_deg2, 1), [], 1);
margin = 1.96 * reshape(std(trials.doa_mse_deg2, 0, 1), [], 1) / sqrt(num_trials);
summary = table(repelem(snr_dB, num_methods), repmat(methods, numel(snr_dB), 1), ...
    repmat(num_trials, num_methods * numel(snr_dB), 1), channel_nmse_dB, ...
    sqrt(mse_doa), sqrt(max(mse_doa - margin, 0)), sqrt(mse_doa + margin), ...
    repelem(crlb_deg, num_methods), reshape(mean(trials.iterations, 1), [], 1), ...
    reshape(mean(trials.intensity_evaluations, 1), [], 1), ...
    reshape(mean(trials.stop_tolerance_met, 1), [], 1), ...
    'VariableNames', {'Training_SNR_dB', 'Method', 'Trials', 'Channel_NMSE_dB', ...
    'DOA_RMSE_deg', 'DOA_CI95_Lower_deg', 'DOA_CI95_Upper_deg', 'Root_DOA_CRLB_deg', ...
    'Mean_Nonlinear_Iterations', 'Mean_Intensity_Evaluations', 'Stop_Tolerance_Fraction'});
end

function plot_comparison(summary, methods, result_dir)
fig = figure('Color', 'w', 'Position', [100, 100, 840, 348], 'Visible', 'off');
layout = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
nmse_axes = nexttile(layout);
doa_axes = nexttile(layout);
hold(nmse_axes, 'on');
hold(doa_axes, 'on');
set(doa_axes, 'YScale', 'log');

colors = [0.33, 0.57, 0.22; 0.49, 0.18, 0.56; 0.00, 0.38, 0.68];
line_specs = {'^-', 's--', 'o-'};
snr = unique(summary.Training_SNR_dB);
marker_indices = {1:numel(snr), 2:2:numel(snr), 1:2:numel(snr)};
for method_idx = numel(methods):-1:1
    selected = summary.Method == methods(method_idx);
    style = {'Color', colors(method_idx, :), 'LineWidth', 1.35, ...
        'MarkerSize', 5, 'MarkerIndices', marker_indices{method_idx}, ...
        'DisplayName', methods(method_idx)};
    plot(nmse_axes, snr, summary.Channel_NMSE_dB(selected), line_specs{method_idx}, style{:});
    doa_rmse = summary.DOA_RMSE_deg(selected);
    doa_name = methods(method_idx);
    if doa_name == "Joint damped GN"
        lower_error = doa_rmse - summary.DOA_CI95_Lower_deg(selected);
        upper_error = summary.DOA_CI95_Upper_deg(selected) - doa_rmse;
        errorbar(doa_axes, snr, doa_rmse, lower_error, upper_error, ...
            'LineStyle', 'none', 'Color', colors(method_idx, :), ...
            'LineWidth', 0.9, 'CapSize', 5, 'HandleVisibility', 'off');
        doa_name = doa_name + " (95% CI)";
    end
    doa_line = plot(doa_axes, snr, doa_rmse, line_specs{method_idx}, style{:});
    doa_line.DisplayName = doa_name;
end
bound = summary.Root_DOA_CRLB_deg(summary.Method == methods(1));
plot(doa_axes, snr, bound, 'k:', 'LineWidth', 1.4, 'DisplayName', 'Root CRLB');
doa_values = [summary.DOA_RMSE_deg; bound];
gn_rows = summary.Method == "Joint damped GN";
lower_ci = summary.DOA_CI95_Lower_deg(gn_rows);
upper_ci = summary.DOA_CI95_Upper_deg(gn_rows);
y_low = min([0.9 * min(doa_values); 0.98 * lower_ci(lower_ci > 0)]);
y_high = max([1.12 * max(doa_values); 1.02 * upper_ci]);
ylim(doa_axes, [y_low, y_high]);

for axis_handle = [nmse_axes, doa_axes]
    grid(axis_handle, 'on');
    box(axis_handle, 'on');
    set(axis_handle, 'FontName', 'Times New Roman', 'FontSize', 11, 'XTick', snr(1:2:end));
    xlim(axis_handle, [snr(1) - 0.6, snr(end) + 0.6]);
    xlabel(axis_handle, 'Training SNR (dB)');
    legend(axis_handle, 'Location', 'southwest', 'FontSize', 9);
end
ylabel(nmse_axes, 'Channel NMSE (dB)');
ylabel(doa_axes, 'DOA RMSE (degree)');
title(nmse_axes, '(a)', 'FontWeight', 'normal');
title(doa_axes, '(b)', 'FontWeight', 'normal');

figure_name = fullfile(result_dir, 'fig3_channel_baselines');
exportgraphics(fig, figure_name + ".eps", 'ContentType', 'vector');
exportgraphics(fig, figure_name + ".png", 'Resolution', 300);
savefig(fig, figure_name + ".fig", 'compact');
close(fig);
end