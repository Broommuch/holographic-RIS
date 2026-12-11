clc;close all;clear

% 1. 打开已保存的 .fig 文件
fig = openfig('fig3_channel_nmse_v1.fig', 'visible');
axMain = gca;
hold(axMain, 'on');

% 2. 设定要放大的数据区间（根据你关心的 SNR 和 NMSE 范围调整）
xZoom = [14.99999995, 15.00000003];
yZoom = [-35.35169, -35.3516895];

% 在主图中画出放大区域方框
rectangle(axMain, ...
    'Position', [xZoom(1), yZoom(1), xZoom(2) - xZoom(1), yZoom(2) - yZoom(1)], ...
    'EdgeColor', [0.25 0.25 0.25], 'LineStyle', '--', 'LineWidth', 1.0);

% 3. 创建局部放大子图（Position 为 [左, 下, 宽, 高]，按需微调避免挡住图例和曲线）
axInset = axes('Parent', fig, 'Position', [0.22, 0.46, 0.30, 0.26]);
hold(axInset, 'on');

% 复制主图中的线对象到放大图
linesMain = findobj(axMain, 'Type', 'line');
copyobj(flipud(linesMain), axInset);

% 设置放大范围与样式
xlim(axInset, xZoom);
ylim(axInset, yZoom);
box(axInset, 'on');
grid(axInset, 'on');
set(axInset, 'FontSize', 9, 'LineWidth', 0.9);

% 可选：如果曲线太密，适当调小放大图里的 marker 或线宽，方便看清错位
linesInset = findobj(axInset, 'Type', 'line');
set(linesInset, 'MarkerSize', 5, 'LineWidth', 1.2);