function replot_projected_wf_detection(result_dir)
    if nargin == 0
        result_dir = fullfile(fileparts(mfilename('fullpath')), 'results');
    end
    data = readtable(fullfile(result_dir, 'qpsk_lgs_detection_summary.csv'));
    names = {'ML', 'Linearized', 'PWF', 'LGS'};
    colors = [0.16, 0.16, 0.17; 0.70, 0.32, 0.09; 0.53, 0.28, 0.58; 0.00, 0.42, 0.67];
    styles = {'o:', '^-', 'd-.', 's-'};
    ser = [data.ML_SER, data.Linearized_SER, data.PWF_SER, data.LGS_SER];
    ser(ser == 0) = NaN;

    [fig, ax] = make_panel(data.SNR_dB, 'SER');
    accuracy_cleanup = onCleanup(@() close(fig));
    curves = gobjects(1, numel(names) + 1);
    curves(end) = semilogy(ax, data.SNR_dB, data.Union_bound, 'k--', 'LineWidth', 1);
    for method = [2, 3, 4, 1]
        if method == 1
            mark_at = 2:2:height(data);
        else
            mark_at = 1:height(data);
        end
        curves(method) = semilogy(ax, data.SNR_dB, ser(:, method), styles{method}, ...
            'Color', colors(method, :), 'LineWidth', 1.3, 'MarkerSize', 4.5, ...
            'MarkerIndices', mark_at);
    end
    set(ax, 'YScale', 'log', 'YLim', [8e-6, 1.1], 'YTick', 10.^(-4:0), 'YMinorGrid', 'on');
    legend(ax, curves, [names, {'Union bound'}], 'Location', 'southwest', 'FontSize', 9);
    export_panel(fig, result_dir, 'fig_projected_wf_detection_accuracy');

    [cost_fig, cost_ax] = make_panel(data.SNR_dB, 'Mean online workload (normalized)');
    cost_cleanup = onCleanup(@() close(cost_fig));
    cost = [data.ML_online_cost, data.Linearized_online_cost, data.PWF_online_cost, data.LGS_online_cost];
    curves = gobjects(1, numel(names));
    for method = 1:numel(names)
        curves(method) = semilogy(cost_ax, data.SNR_dB, cost(:, method), styles{method}, ...
            'Color', colors(method, :), 'LineWidth', 1.3, 'MarkerSize', 4.5);
    end
    set(cost_ax, 'YScale', 'log', 'YLim', [0.4, 140], ...
        'YTick', [0.5, 1, 3, 10, 30, 100], 'YMinorGrid', 'off');
    legend(cost_ax, curves, names, 'Location', 'southwest', 'FontSize', 9);
    export_panel(cost_fig, result_dir, 'fig_projected_wf_detection_workload');
end

function [fig, ax] = make_panel(snr_dB, y_label)
    fig = figure('Color', 'w', 'Units', 'pixels', ...
        'Position', [100, 100, 450, 340], 'Visible', 'off');
    ax = axes(fig, 'Position', [0.15, 0.135, 0.797, 0.785], ...
        'FontName', 'Times New Roman', 'FontSize', 10, 'LineWidth', 0.5, ...
        'Box', 'on', 'TickDir', 'in', 'XGrid', 'on', 'YGrid', 'on', ...
        'GridAlpha', 0.15, 'XLim', [min(snr_dB) - 0.5, max(snr_dB) + 0.5]);
    hold(ax, 'on');
    xlabel(ax, 'SNR (dB)', 'FontSize', 11);
    ylabel(ax, y_label, 'FontSize', 11);
end

function export_panel(fig, result_dir, base_name)
    stem = fullfile(result_dir, base_name);
    exportgraphics(fig, [stem, '.eps'], 'ContentType', 'vector');
    exportgraphics(fig, [stem, '.png'], 'Resolution', 300);
    savefig(fig, [stem, '.fig']);
end
