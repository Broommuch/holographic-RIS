function generate_refined_gs_comparison(mode)
    arguments
        mode (1,1) string {mustBeMember(mode, ["full", "pilot"])} = "full"
    end

    here = fileparts(mfilename('fullpath'));
    baseline_file = fullfile(here, '..', 'ch5_spatial_high_order_detector_comparison_2026', ...
        'results', 'high_order_detector_comparison_results.mat');
    baseline = load(baseline_file, 'cfg', 'channel', 'reference', 'summary');
    cfg = baseline.cfg;
    channel = baseline.channel;
    reference = baseline.reference;
    num_users = size(channel, 2);
    result_dir = fullfile(here, 'results');
    profiles = [4, 2];
    if mode == "pilot"
        result_dir = fullfile(result_dir, 'pilot');
        cfg.seed = cfg.seed + 701;
        cfg.num_trials = 3000;
        cfg.snr_dB = [0, 3; 3, 6; 6, 9; 9, 12; 12, 15; 15, 18; 21, 24];
        profiles = [4, 1; 0, 2; 4, 2; 8, 2];
    end
    if ~isfolder(result_dir)
        mkdir(result_dir);
    end

    design = 2 * [real(conj(reference) .* channel), -imag(conj(reference) .* channel)];
    linear_operator = (design.' * design + cfg.regularization * eye(2 * num_users)) \ design.';
    back_projection = (channel' * channel + cfg.regularization * eye(num_users)) \ channel';
    num_decisions = cfg.num_trials * num_users;
    num_points = size(cfg.snr_dB, 1);
    num_profiles = size(profiles, 1);
    all_rows = cell(numel(cfg.modulation_orders) * num_points, 1);

    fprintf('Refined GS (%s): %d paired trials per SNR and modulation\n', mode, cfg.num_trials);
    for order_index = 1:numel(cfg.modulation_orders)
        order = cfg.modulation_orders(order_index);
        baseline_order = baseline.summary(baseline.summary.QAM_Order == order, :);
        levels = -(sqrt(order) - 1):2:(sqrt(order) - 1);
        levels = levels / sqrt(2 * mean(levels.^2));
        [real_grid, imag_grid] = meshgrid(levels, fliplr(levels));
        alphabet = complex(real_grid(:), imag_grid(:));
        [first_user, second_user] = ndgrid(alphabet, alphabet);
        candidates = [first_user(:).'; second_user(:).'];
        codewords = abs(channel * candidates + reference).^2;
        intensity_power = mean(codewords.^2, 'all');
        origin = codewords(:, 1);
        differences = codewords - origin;
        [vectors, values, ~] = svd(differences, 'econ');
        singular_values = diag(values);
        basis = vectors(:, singular_values > 1e-10 * singular_values(1));
        reduced = basis.' * differences;
        projection_error = norm(differences - basis * reduced, 'fro') / norm(differences, 'fro');
        assert(projection_error < 1e-9, 'Joint-ML projection is not lossless.');
        candidate_norms = sum(reduced.^2, 1).';
        radius_squared = (baseline_order.MinimumEnergyDistance(1) / 2)^2;

        stream = RandStream('mt19937ar', 'Seed', cfg.seed + order);
        transmitted_ids = randi(stream, size(candidates, 2), 1, cfg.num_trials);
        standard_noise = randn(stream, size(channel, 1), cfg.num_trials);
        for snr_index = 1:num_points
            snr = cfg.snr_dB(snr_index, order_index);
            sigma = sqrt(intensity_power / 10^(snr / 10));
            ml_errors = 0;
            linear_errors = 0;
            errors = zeros(num_profiles, 1);
            updates = zeros(num_profiles, 1);
            list_scores = zeros(num_profiles, 1);

            for first_trial = 1:cfg.batch_size:cfg.num_trials
                trial_ids = first_trial:min(first_trial + cfg.batch_size - 1, cfg.num_trials);
                true_ids = transmitted_ids(trial_ids);
                truth = candidates(:, true_ids);
                observations = codewords(:, true_ids) + sigma * standard_noise(:, trial_ids);
                reduced_observations = basis.' * (observations - origin);
                [~, ml_ids] = min(candidate_norms - 2 * (reduced.' * reduced_observations), [], 1);
                ml = candidates(:, ml_ids);
                real_estimate = linear_operator * (observations - abs(reference).^2);
                initial = complex(real_estimate(1:num_users, :), real_estimate(num_users + 1:end, :));
                [~, linear_ids] = min(abs(alphabet - reshape(initial, 1, [])), [], 1);
                linearized = reshape(alphabet(linear_ids), size(initial));
                ml_errors = ml_errors + nnz(ml ~= truth);
                linear_errors = linear_errors + nnz(linearized ~= truth);

                for profile_index = 1:num_profiles
                    [symbols, used, scored, certified] = refined_gs_detect(observations, ...
                        channel, reference, back_projection, initial, levels, radius_squared, ...
                        profiles(profile_index, 1), profiles(profile_index, 2));
                    assert(all(symbols(:, certified) == ml(:, certified), 'all'), ...
                        'A certified decision did not match exact joint ML.');
                    errors(profile_index) = errors(profile_index) + nnz(symbols ~= truth);
                    updates(profile_index) = updates(profile_index) + sum(used);
                    list_scores(profile_index) = list_scores(profile_index) + sum(scored);
                end
            end

            row_index = (order_index - 1) * num_points + snr_index;
            if mode == "full"
                row = baseline_order(baseline_order.SNR_dB == snr, :);
                assert(height(row) == 1 && row.SymbolVectorTrials == cfg.num_trials && ...
                    row.Exact_ML_Errors == ml_errors && row.Linearized_Errors == linear_errors, ...
                    'Recreated paired trials did not match the archived baselines.');
                all_rows{row_index} = [row, table(errors / num_decisions, errors, ...
                    updates / cfg.num_trials, list_scores / cfg.num_trials, ...
                    'VariableNames', {'Refined_GS_SER', 'Refined_GS_Errors', ...
                    'Refined_GS_Mean_Updates', 'Refined_GS_Mean_List_Scores'})];
                fprintf(['%d-QAM %3g dB: ML %.5g, linearized %.5g, WF %.5g, ', ...
                    'old GS %.5g, refined GS %.5g\n'], order, snr, row.Exact_ML_SER, ...
                    row.Linearized_SER, row.Projected_WF_SER, ...
                    row.Algorithm2_SER, errors / num_decisions);
            else
                constants = repmat([order, snr, num_decisions, ml_errors, linear_errors, ...
                    ml_errors / num_decisions, linear_errors / num_decisions], num_profiles, 1);
                all_rows{row_index} = array2table([constants, profiles, errors, ...
                    errors / num_decisions, updates / cfg.num_trials, list_scores / cfg.num_trials], ...
                    'VariableNames', {'QAM_Order', 'SNR_dB', 'UserSymbolDecisions', ...
                    'Exact_ML_Errors', 'Linearized_Errors', 'Exact_ML_SER', 'Linearized_SER', ...
                    'GS_Update_Cap', 'Levels_Per_Axis', 'Refined_GS_Errors', 'Refined_GS_SER', ...
                    'Refined_GS_Mean_Updates', 'Refined_GS_Mean_List_Scores'});
                fprintf('%d-QAM %3g dB: ML %.5g, profile SERs %s\n', order, snr, ...
                    ml_errors / num_decisions, mat2str((errors / num_decisions).', 5));
            end
        end
    end

    summary = vertcat(all_rows{:});
    writetable(summary, fullfile(result_dir, 'refined_gs_ser_summary.csv'));
    save(fullfile(result_dir, 'refined_gs_comparison_results.mat'), ...
        'summary', 'cfg', 'profiles', 'channel', 'reference');
    if mode == "full"
        plot_refined_gs_comparison(result_dir);
    end
    fprintf('Saved results to %s\n', result_dir);
end
