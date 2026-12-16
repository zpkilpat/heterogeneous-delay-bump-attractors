addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'));
% FIG7AB_PLOT  Fig. 7A,B as a standalone figure (fig7_fourier.m draws the published three-panel version) from fig7ab_data.mat (history interval t<0 omitted).
load('fig7ab_data.mat');
cols = lines(7);
fig = figure('Position', [100 100 880 330]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
lab = @(ax, c) text(ax, -0.2, 1.06, c, 'Units', 'normalized', 'FontSize', 22, 'FontName', 'Times');
ax1 = nexttile; hold on;
plot(full.t, full.m(1,:), '-', 'Color', cols(1,:), 'LineWidth', 2);
plot(red.t, red.m(1,:), 'k--', 'LineWidth', 1.5);
xlabel('$t$', 'Interpreter', 'latex', 'FontSize', 17);  ylabel('$|\hat u(t,1)|$', 'Interpreter', 'latex', 'FontSize', 17);
legend({'full model', 'reduced model'}, 'Location', 'northeast', 'Box', 'off', 'FontSize', 12);
set(ax1, 'FontSize', 13, 'XLim', [0 15], 'YLim', [0.9 1.15], 'Box', 'off');  lab(ax1, 'A');
ax2 = nexttile; hold on;  hh = gobjects(1,3);
for n = 2:4
    hh(n-1) = plot(full.t, full.m(n,:), '-', 'Color', cols(n,:), 'LineWidth', 2);
    plot(red.t, red.m(n,:), 'k:', 'LineWidth', 1.5);
end
hr = plot(nan, nan, 'k:', 'LineWidth', 1.5);
xlabel('$t$', 'Interpreter', 'latex', 'FontSize', 17);  ylabel('$|\hat u(t,n)|$', 'Interpreter', 'latex', 'FontSize', 17);
legend([hh hr], {'$n=2$', '$n=3$', '$n=4$', 'reduced model'}, 'Interpreter', 'latex', 'Location', 'northeast', 'Box', 'off', 'FontSize', 12);
set(ax2, 'FontSize', 13, 'XLim', [0 10], 'Box', 'off');  lab(ax2, 'B');
exportgraphics(fig, 'fig7ab.pdf', 'ContentType', 'image', 'Resolution', 300);
exportgraphics(fig, 'fig7ab.png', 'Resolution', 130);
