function [symbols, updates, list_scores, certified] = refined_gs_detect( ...
        observations, channel, reference, back_projection, initial, levels, ...
        radius_squared, update_cap, levels_per_axis)
    [num_users, num_trials] = size(initial);
    real_initial = [real(initial); imag(initial)];
    [~, nearest] = min(abs(levels(:) - reshape(real_initial, 1, [])), [], 1);
    initial_quantized = reshape(levels(nearest), 2 * num_users, num_trials);
    symbols = complex(initial_quantized(1:num_users, :), initial_quantized(num_users + 1:end, :));
    best_residual = sum((observations - abs(channel * symbols + reference).^2).^2, 1);
    certified = best_residual < radius_squared;
    unresolved = find(~certified);
    updates = zeros(1, num_trials);
    list_scores = zeros(1, num_trials);
    if isempty(unresolved)
        return;
    end

    limit = max(abs(levels));
    continuous = clip_to_hull(initial(:, unresolved), limit);
    magnitude = sqrt(max(observations(:, unresolved), 0));
    for iteration = 1:update_cap
        field = channel * continuous + reference;
        projected = magnitude .* exp(1j * angle(field));
        continuous = clip_to_hull(back_projection * (projected - reference), limit);
    end
    updates(unresolved) = update_cap;

    coordinates = [real(continuous); imag(continuous)];
    [~, indices] = mink(abs(levels(:) - reshape(coordinates, 1, [])), levels_per_axis, 1);
    closest_levels = reshape(levels(indices), levels_per_axis, 2 * num_users, []);
    option_grids = cell(1, 2 * num_users);
    [option_grids{:}] = ndgrid(1:levels_per_axis);
    option_indices = cellfun(@(grid) grid(:), option_grids, 'UniformOutput', false);
    options = [option_indices{:}];

    active = 1:numel(unresolved);
    for option = 1:size(options, 1)
        if isempty(active)
            break;
        end
        selected = options(option, :) + levels_per_axis * (0:2 * num_users - 1);
        indices = selected.' + (levels_per_axis * 2 * num_users) * (active - 1);
        chosen = reshape(closest_levels(indices), 2 * num_users, []);
        candidate = complex(chosen(1:num_users, :), chosen(num_users + 1:end, :));
        columns = unresolved(active);
        different = any(candidate ~= symbols(:, columns), 1);
        evaluated = columns(different);
        candidate = candidate(:, different);
        residual = sum((observations(:, evaluated) - abs(channel * candidate + reference).^2).^2, 1);
        list_scores(evaluated) = list_scores(evaluated) + 1;
        improves = residual < best_residual(evaluated);
        improved = evaluated(improves);
        symbols(:, improved) = candidate(:, improves);
        best_residual(improved) = residual(improves);
        newly_certified = best_residual(columns) < radius_squared;
        certified(columns(newly_certified)) = true;
        active = active(~newly_certified);
    end
end

function values = clip_to_hull(values, limit)
    values = complex(max(-limit, min(limit, real(values))), ...
        max(-limit, min(limit, imag(values))));
end
