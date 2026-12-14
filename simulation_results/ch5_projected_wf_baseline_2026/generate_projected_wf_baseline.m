function generate_projected_wf_baseline(mode)
    arguments
        mode (1,1) string {mustBeMember(mode, ["full", "smoke"])} = "full"
    end

    script_dir = fileparts(mfilename('fullpath'));
    result_dir = fullfile(script_dir, 'results');
    saved_path = path;
    restore_path = onCleanup(@() path(saved_path));
    addpath(fullfile(script_dir, '..', 'ch5_spatial_refined_gs_detector_comparison_2026'));

    seed = 20261011;
    stream = RandStream('mt19937ar', 'Seed', seed);
    Ny = 8;
    Nz = 8;
    num_users = 2;
    theta = [15; 35];
    phi = [8; -10];
    alpha = [exp(1j * 0.35); 0.85 * exp(-1j * 0.55)];
    channel = channel_matrix(Ny, Nz, theta, phi, alpha);
    qpsk = exp(1j * (pi / 4 + (0:3) * pi / 2)).';
    candidates = symbol_codebook(qpsk, num_users);
    num_candidates = size(candidates, 2);
    phase = (pi / 2) * mod((0:Ny * Nz - 1).', 4);
    reference = 1.5 * exp(1j * phase);
    codewords = abs(channel * candidates + reference).^2;
    distances = pairwise_distances(codewords);
    dmin = min(distances, [], 'all');
    radius_squared = (dmin / 2)^2;
    qpsk_levels = [-1, 1] / sqrt(2);
    back_projection = (channel' * channel + 1e-6 * eye(num_users)) \ channel';

    snr_dB = (-15:2:15).';
    num_trials = 30000;
    max_iterations = 25;
    lgs_updates = 4;
    lgs_levels_per_axis = 2;
    if mode == "smoke" || strcmp(getenv('CODEX_FAST_TEST'), '1')
        result_dir = fullfile(result_dir, 'smoke');
        snr_dB = [-5; 11];
        num_trials = 2000;
    end
    if ~isfolder(result_dir)
        mkdir(result_dir);
    end

    error_counts = zeros(numel(snr_dB), 4);
    online_costs = zeros(numel(snr_dB), 4);
    union_bound = zeros(size(snr_dB));
    iterations_pwf = zeros(size(snr_dB));
    line_trials_pwf = zeros(size(snr_dB));
    iterations_lgs = zeros(size(snr_dB));
    list_scores = zeros(size(snr_dB));
    spectral_norm_squared = norm(channel, 2)^2;
    num_decisions = num_trials * num_users;
    equivalent_linear_map = 0.5;
    equivalent_cached_score = 3 / (8 * num_users);

    fprintf('QPSK LGS comparison: %d paired trials per point, %d joint candidates\n', ...
        num_trials, num_candidates);
    for snr_index = 1:numel(snr_dB)
        sigma = sqrt(mean(codewords(:).^2) / 10^(snr_dB(snr_index) / 10));
        union_bound(snr_index) = symbol_union_bound(distances, candidates, sigma);

        transmitted_index = randi(stream, num_candidates, 1, num_trials);
        truth = candidates(:, transmitted_index);
        observations = codewords(:, transmitted_index) + sigma * randn(stream, Ny * Nz, num_trials);
        ml_distance = zeros(num_candidates, num_trials);
        for candidate = 1:num_candidates
            ml_distance(candidate, :) = sum((observations - codewords(:, candidate)).^2, 1);
        end
        [~, ml_indices] = min(ml_distance, [], 1);
        ml = candidates(:, ml_indices);
        [linearized, initial] = linearized_estimate_batch(observations, channel, reference, qpsk);

        [pwf, used_pwf, pwf_matrix_products, line_trials] = projected_wf_detect_batch( ...
            observations, channel, reference, qpsk, initial, max_iterations, dmin, spectral_norm_squared);
        [lgs, used_lgs, scored_lgs] = refined_gs_detect(observations, channel, reference, ...
            back_projection, initial, qpsk_levels, radius_squared, lgs_updates, lgs_levels_per_axis);
        assert(isequal(sign(real(lgs)), sign(real(ml))) && isequal(sign(imag(lgs)), sign(imag(ml))), ...
            'The full dual-user QPSK list or certified output did not reproduce joint ML.');

        error_counts(snr_index, :) = [nnz(ml ~= truth), nnz(linearized ~= truth), nnz(pwf ~= truth), ...
            nnz(sign(real(lgs)) ~= sign(real(truth)) | sign(imag(lgs)) ~= sign(imag(truth)))];
        iterations_pwf(snr_index) = mean(used_pwf);
        line_trials_pwf(snr_index) = mean(line_trials);
        iterations_lgs(snr_index) = mean(used_lgs);
        list_scores(snr_index) = mean(scored_lgs);
        online_costs(snr_index, :) = [num_candidates * equivalent_cached_score, equivalent_linear_map, ...
            equivalent_linear_map + mean(pwf_matrix_products), ...
            equivalent_linear_map + 1 + 2 * iterations_lgs(snr_index) + list_scores(snr_index)];

        fprintf(['SNR %3g dB: SER [%.5f %.5f %.5f %.5f]; avg. updates PWF %.2f / LGS %.2f; ', ...
            'LGS list %.2f; cost [%.2f %.2f %.2f %.2f]\n'], snr_dB(snr_index), ...
            error_counts(snr_index, :) / num_decisions, iterations_pwf(snr_index), ...
            iterations_lgs(snr_index), list_scores(snr_index), online_costs(snr_index, :));
    end

    summary = array2table([snr_dB, error_counts / num_decisions, union_bound, error_counts, ...
        iterations_pwf, line_trials_pwf, iterations_lgs, list_scores, online_costs], ...
        'VariableNames', {'SNR_dB', 'ML_SER', 'Linearized_SER', 'PWF_SER', 'LGS_SER', 'Union_bound', ...
        'ML_errors', 'Linearized_errors', 'PWF_errors', 'LGS_errors', 'PWF_mean_iterations', ...
        'PWF_mean_line_search_trials', 'LGS_mean_projections', 'LGS_mean_list_scores', ...
        'ML_online_cost', 'Linearized_online_cost', 'PWF_online_cost', 'LGS_online_cost'});
    writetable(summary, fullfile(result_dir, 'qpsk_lgs_detection_summary.csv'));
    save(fullfile(result_dir, 'qpsk_lgs_detection_results.mat'), 'summary', 'channel', 'reference', ...
        'candidates', 'dmin', 'seed', 'num_trials', 'max_iterations', 'lgs_updates', 'lgs_levels_per_axis');
    replot_projected_wf_detection(result_dir);
    fprintf('Saved QPSK LGS results to %s\n', result_dir);
end

function H = channel_matrix(Ny, Nz, theta_deg, phi_deg, alpha)
    [yy, zz] = meshgrid(0:Nz - 1, 0:Ny - 1);
    y = yy(:) - (Nz - 1) / 2;
    z = zz(:) - (Ny - 1) / 2;
    H = zeros(Ny * Nz, numel(theta_deg));
    for user = 1:numel(theta_deg)
        theta = theta_deg(user) * pi / 180;
        phi = phi_deg(user) * pi / 180;
        steering = exp(1j * pi * sin(theta) .* ...
            (y * cos(phi) + z * sin(phi)));
        H(:, user) = alpha(user) * steering;
    end
end

function S = symbol_codebook(alphabet, num_users)
    grids = cell(1, num_users);
    [grids{:}] = ndgrid(alphabet);
    S = zeros(num_users, numel(grids{1}));
    for user = 1:num_users
        S(user, :) = grids{user}(:).';
    end
end

function distances = pairwise_distances(codewords)
    num_candidates = size(codewords, 2);
    distances = inf(num_candidates);
    for first = 1:num_candidates
        for second = first + 1:num_candidates
            value = norm(codewords(:, first) - codewords(:, second));
            distances(first, second) = value;
            distances(second, first) = value;
        end
    end
end

function bound = symbol_union_bound(distances, symbols, sigma)
    [num_users, num_candidates] = size(symbols);
    bound = 0;
    for first = 1:num_candidates
        for second = 1:num_candidates
            if first ~= second
                symbol_fraction = ...
                    sum(symbols(:, first) ~= symbols(:, second)) / num_users;
                bound = bound + symbol_fraction * 0.5 * ...
                    erfc(distances(first, second) / (2 * sigma * sqrt(2)));
            end
        end
    end
    bound = min(bound / num_candidates, 1);
end

function [symbols, continuous] = linearized_estimate_batch(z, G, b, alphabet)
    A = 2 * [real(conj(b) .* G), -imag(conj(b) .* G)];
    operator = (A' * A + 1e-6 * eye(size(A, 2))) \ A';
    estimate = operator * (z - abs(b).^2);
    num_users = size(G, 2);
    continuous = estimate(1:num_users, :) + ...
        1j * estimate(num_users + 1:end, :);
    symbols = constellation_projection(continuous, alphabet);
end

function [symbols, used, matrix_products, line_trials] = projected_wf_detect_batch( ...
        z, G, b, alphabet, initial, max_iterations, dmin, ...
        spectral_norm_squared)
    continuous = convex_hull_projection(initial, alphabet);
    symbols = constellation_projection(continuous, alphabet);
    num_trials = size(z, 2);
    used = zeros(1, num_trials);
    matrix_products = ones(1, num_trials);
    line_trials = zeros(1, num_trials);
    certificate = sqrt(sum((z - abs(G * symbols + b).^2).^2, 1)) < dmin / 2;
    active = ~certificate;

    for iteration = 1:max_iterations
        active_index = find(active);
        if isempty(active_index)
            break;
        end
        matrix_products(active_index) = matrix_products(active_index) + 2;
        current = continuous(:, active_index);
        z_active = z(:, active_index);
        field = G * current + b;
        residual = abs(field).^2 - z_active;
        cost = 0.5 * sum(residual.^2, 1);
        gradient = 2 * G' * (residual .* field);
        scale = spectral_norm_squared * ...
            (2 * max(abs(field).^2, [], 1) + max(abs(residual), [], 1) + 1e-9);
        step = 0.5 ./ max(scale, 1e-9);

        trial = current;
        accepted = false(1, numel(active_index));
        unresolved = true(1, numel(active_index));
        for line_search = 1:12
            local_index = find(unresolved);
            if isempty(local_index)
                break;
            end
            tested = active_index(local_index);
            line_trials(tested) = line_trials(tested) + 1;
            matrix_products(tested) = matrix_products(tested) + 1;
            candidate = convex_hull_projection( ...
                current(:, local_index) - ...
                gradient(:, local_index) .* step(local_index), alphabet);
            candidate_residual = abs(G * candidate + b).^2 - ...
                z_active(:, local_index);
            local_accept = 0.5 * sum(candidate_residual.^2, 1) <= ...
                cost(local_index);
            accepted_index = local_index(local_accept);
            trial(:, accepted_index) = candidate(:, local_accept);
            accepted(accepted_index) = true;
            unresolved(accepted_index) = false;
            rejected_index = local_index(~local_accept);
            step(rejected_index) = step(rejected_index) / 2;
        end

        accepted_global = active_index(accepted);
        stalled_global = active_index(~accepted);
        if ~isempty(stalled_global)
            active(stalled_global) = false;
        end
        if isempty(accepted_global)
            continue;
        end

        relative_change = sqrt(sum(abs(trial(:, accepted) - ...
            current(:, accepted)).^2, 1)) ./ ...
            max(sqrt(sum(abs(current(:, accepted)).^2, 1)), 1e-9);
        continuous(:, accepted_global) = trial(:, accepted);
        symbols(:, accepted_global) = constellation_projection( ...
            continuous(:, accepted_global), alphabet);
        used(accepted_global) = iteration;
        matrix_products(accepted_global) = matrix_products(accepted_global) + 1;
        certificate = sqrt(sum((z(:, accepted_global) - ...
            abs(G * symbols(:, accepted_global) + b).^2).^2, 1)) < dmin / 2;
        converged = relative_change < 1e-6;
        active(accepted_global(certificate | converged)) = false;
    end
end

function projected = convex_hull_projection(values, alphabet)
    real_limit = max(abs(real(alphabet)));
    imag_limit = max(abs(imag(alphabet)));
    projected = min(max(real(values), -real_limit), real_limit) + ...
        1j * min(max(imag(values), -imag_limit), imag_limit);
end

function symbols = constellation_projection(values, alphabet)
    symbols = zeros(size(values));
    for index = 1:numel(values)
        [~, nearest] = min(abs(values(index) - alphabet));
        symbols(index) = alphabet(nearest);
    end
end

