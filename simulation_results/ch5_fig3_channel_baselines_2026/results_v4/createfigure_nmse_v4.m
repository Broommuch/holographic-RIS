function fig = createfigure_nmse_v4(export_dir)
% createfigure_nmse_v4 打开一张可编辑的信道 NMSE 图。
% createfigure_nmse_v4(pwd) 还会在指定目录导出 FIG、EPS 和 PNG。
% 同目录 MAT 保存从已编辑的 v3 FIG 读取的 XData、YData 和绘图区布局。
arguments
    export_dir (1, 1) string = ""
end

source_dir = fileparts(mfilename('fullpath'));
data = load(fullfile(source_dir, 'fig3_channel_nmse_data.mat'));
snr_dB = data.snr_dB;
nmse_dB = data.nmse_dB;
layout = data.layout;

% 修改以下参数可调整放大点、横纵范围和放大窗的位置。
zoom_snr = layout.inset_xtick;
zoom_x_limits = layout.inset_xlim;
zoom_y_limits = layout.inset_ylim;
zoom_position = layout.inset_position;

colors = [0, 0.38, 0.68; 0.49, 0.18, 0.56; 0.33, 0.57, 0.22];
styles = {'o-', 's--', '^-'};
marker_indices = {1:2:numel(snr_dB), 2:2:numel(snr_dB), 1:numel(snr_dB)};
assert(zoom_x_limits(1) < zoom_snr && zoom_snr < zoom_x_limits(2), ...
    'The selected zoom point must lie inside the inset X limits.');

visibility = 'on';
if strlength(export_dir) > 0
    visibility = 'off';
end
canvas = [300, 240] / 72;
fig = figure('Name', 'Channel NMSE', 'NumberTitle', 'off', 'Color', 'w', ...
    'Visible', visibility, 'Units', 'pixels', 'Position', [100, 100, 400, 320], ...
    'PaperUnits', 'inches', 'PaperSize', canvas, ...
    'PaperPositionMode', 'manual', 'PaperPosition', [0, 0, canvas], ...
    'InvertHardcopy', 'off');

main = axes(fig, 'Tag', 'nmse_main', 'Units', 'normalized', ...
    'Position', layout.main_position, 'PositionConstraint', 'innerposition', ...
    'FontName', 'Times New Roman', 'FontSize', 11, 'XTick', layout.main_xticks);
hold(main, 'on');
main_lines = gobjects(1, numel(data.methods));
for k = 1:numel(data.methods)
    main_lines(k) = plot(main, snr_dB, nmse_dB(:, k), styles{k}, ...
        'DisplayName', data.methods(k), 'Color', colors(k, :), ...
        'LineWidth', 1.35, 'MarkerSize', 5, 'MarkerIndices', marker_indices{k});
end
xlim(main, layout.main_xlim);
ylim(main, layout.main_ylim);
xlabel(main, 'Training SNR (dB)');
ylabel(main, 'Channel NMSE (dB)');
box(main, 'on');
grid(main, 'on');
lg = legend(main, main_lines, 'Location', 'northeast', 'AutoUpdate', 'off', ...
    'FontName', 'Times New Roman', 'FontSize', 9, 'Interpreter', 'none');
lg.Position = layout.legend_position;

inset = axes(fig, 'Tag', 'nmse_zoom', 'Units', 'normalized', ...
    'Position', zoom_position, 'PositionConstraint', 'innerposition', ...
    'FontName', 'Times New Roman', 'FontSize', 8, 'Color', 'w', ...
    'LineWidth', 0.7, 'Box', 'on', 'Layer', 'top', 'TickDir', 'out', ...
    'TickLength', [0.016, 0.02], 'GridAlpha', 0.16);
hold(inset, 'on');
[~, nearest_sample] = min(abs(snr_dB - zoom_snr));
for k = 1:numel(data.methods)
    plot(inset, snr_dB, nmse_dB(:, k), styles{k}, ...
        'DisplayName', data.methods(k), 'Color', colors(k, :), ...
        'MarkerSize', 3.2, 'MarkerIndices', nearest_sample, 'LineWidth', 1.1);
end
xlim(inset, zoom_x_limits);
ylim(inset, zoom_y_limits);
inset.XTick = zoom_snr;
inset.XTickLabel = {sprintf('%g dB', zoom_snr)};
inset.YGrid = 'on';

% 纵轴使用偏移刻度，曲线的 YData 仍是原始 dB 数值。
% 实际 NMSE = 参考值 + 刻度值乘以单位。
exponent = floor(log10(diff(zoom_y_limits) / 4));
unit_dB = 10^exponent;
reference_digits = max(0, -exponent - 2);
reference_dB = round(mean(zoom_y_limits), reference_digits);
offset_limits = (zoom_y_limits - reference_dB) / unit_dB;
tick_step = max(1, round(diff(offset_limits) / 3.5));
offset_ticks = ceil(offset_limits(1)):tick_step:floor(offset_limits(2));
inset.YTick = reference_dB + unit_dB * offset_ticks;
inset.YTickLabel = cellstr(compose('%g', offset_ticks(:)));
ylabel(inset, sprintf('\\Delta NMSE (10^{%d} dB)', exponent), ...
    'FontName', 'Times New Roman', 'FontSize', 8);
title(inset, sprintf('Ref. %.*f dB', reference_digits, reference_dB), ...
    'FontName', 'Times New Roman', 'FontSize', 8, 'FontWeight', 'normal');

% 从放大窗指向主图中的同一 SNR 点。
zoom_nmse = interp1(snr_dB, nmse_dB(:, 1), zoom_snr);
main_position = main.Position;
arrow_x = main_position(1) + main_position(3) * ...
    (zoom_snr - main.XLim(1)) / diff(main.XLim);
arrow_y = main_position(2) + main_position(4) * ...
    (zoom_nmse - main.YLim(1)) / diff(main.YLim);
annotation(fig, 'arrow', ...
    [zoom_position(1) + zoom_position(3) - 0.013, arrow_x], ...
    [zoom_position(2) + zoom_position(4), arrow_y - 0.012], ...
    'LineWidth', 0.7, 'Color', [0.34, 0.34, 0.34], 'HeadLength', 4, 'HeadWidth', 4);

if strlength(export_dir) > 0
    if ~isfolder(export_dir)
        mkdir(export_dir);
    end
    output = fullfile(export_dir, 'fig3_channel_nmse_v4');
    drawnow;
    savefig(fig, output + ".fig");
    print(fig, output + ".eps", '-depsc', '-painters', '-loose');
    print(fig, output + ".png", '-dpng', '-r300');
end
end
