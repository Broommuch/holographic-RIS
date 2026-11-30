function plot_refined_gs_comparison(result_dir)
    if nargin == 0
        result_dir = fullfile(fileparts(mfilename('fullpath')), 'results');
    end
    summary = readtable(fullfile(result_dir, 'refined_gs_ser_summary.csv'));
    orders = [16, 64];
    columns = {'Exact_ML_SER', 'Linearized_SER', 'Projected_WF_SER', 'Refined_GS_SER'};
    labels = {'ML', 'Linear', 'PWF', 'List GS'};
    colors = [0.16 0.16 0.17; 0.70 0.32 0.09; 0.53 0.28 0.58; 0.00 0.42 0.67];
    styles = {':', '-.'; '-', '--'; '-', '--'; '-', '--'};
    markers = {'o', '^', 'd', 's'};
    widths = [1.15, 1.25, 1.25, 1.55];
    font = 'Times New Roman';

    fig = figure('Color', 'w', 'Units', 'pixels', ...
        'Position', [100, 100, 540, 390], 'Visible', 'off');
    close_figure = onCleanup(@() close(fig));
    ax = axes(fig, 'Position', [0.130, 0.101, 0.801, 0.815], ...
        'FontName', font, 'FontSize', 10, 'LineWidth', 0.5, 'Box', 'on', ...
        'YScale', 'log', 'XLim', [-12.9, 24.9], 'YLim', [1e-5, 1.10], ...
        'XTick', -12:6:24, 'YTick', 10.^(-4:0), 'TickDir', 'in', ...
        'TickLength', [0.010, 0.025], 'XGrid', 'on', 'YGrid', 'on', ...
        'GridAlpha', 0.15, 'MinorGridAlpha', 0.25, 'MinorGridLineStyle', ':', ...
        'XMinorGrid', 'off', 'YMinorGrid', 'on', 'YMinorTick', 'on');
    hold(ax, 'on');

    curve_handles = gobjects(numel(orders), numel(columns));
    curve_labels = cell(size(curve_handles));
    for order_index = 1:numel(orders)
        rows = summary(summary.QAM_Order == orders(order_index), :);
        rows = sortrows(rows, 'SNR_dB');
        for method = [2, 3, 4, 1]
            values = rows.(columns{method});
            values(values == 0) = NaN;
            marker_indices = (1 + mod(method + order_index, 2)):2:height(rows);
            if method == 3
                marker_indices = union(marker_indices, find(isfinite(values), 1, 'last'));
            end
            curve_handles(order_index, method) = semilogy(ax, rows.SNR_dB, values, ...
                'Color', colors(method, :), ...
                'LineStyle', styles{method, order_index}, 'LineWidth', widths(method), ...
                'Marker', markers{method}, 'MarkerIndices', marker_indices, ...
                'MarkerSize', 5, 'MarkerFaceColor', 'w');
            curve_labels{order_index, method} = sprintf('%s, %d-QAM', ...
                labels{method}, orders(order_index));
        end
    end
    xlabel(ax, 'Intensity-domain SNR (dB)', 'FontSize', 11);
    ylabel(ax, 'SER', 'FontSize', 11);
    key = legend(ax, curve_handles(:), curve_labels(:), 'Location', 'southwest', ...
        'NumColumns', 1, 'FontName', font, 'FontSize', 8.5, 'Interpreter', 'none', ...
        'Color', 'w', 'EdgeColor', [0.15, 0.15, 0.15], 'LineWidth', 0.5);
    key.ItemTokenSize = [21, 8.5];
    key.Units = 'normalized';
    key_position = key.Position;
    axes_position = ax.Position;
    key.Position = [axes_position(1:2) + axes_position(3:4) .* [0.024, 0.026], ...
        key_position(3:4)];

    stem = fullfile(result_dir, 'fig7b_refined_gs_ser');
    exportgraphics(fig, [stem, '.png'], 'Resolution', 300, 'BackgroundColor', 'white');
    exportgraphics(fig, [stem, '.eps'], 'ContentType', 'vector', 'BackgroundColor', 'white');
    savefig(fig, [stem, '.fig']);
end
