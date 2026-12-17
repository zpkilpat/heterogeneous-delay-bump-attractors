% FIG7_FOURIER  Fig. 7: Fourier reduction against the full model, three panels in one figure.
%  A  modulus of the first Fourier mode          (fig7ab_data.mat, from fig7ab_run.m)
%  B  moduli of the higher modes                  (fig7ab_data.mat)
%  C  final position against the bump centre s    (fig7c_data.mat from fig7c_run.m, fig7c_modes_data.mat from fig7c_modes_combine.m)
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'));
S = load('fig7ab_data.mat');  D = load('fig7c_data.mat');  M = load('fig7c_modes_data.mat');
cols = lines(7);  bl_ = [0 0.447 0.741];  for n_ = 2:4, w_ = 0.18*(n_-2)*1.6;  cols(n_,:) = bl_*(1 - w_) + w_; end   % one hue, lighter for higher modes
fig = figure('Position', [100 100 1100 340]);
tl = tiledlayout(1, 4, 'TileSpacing', 'compact', 'Padding', 'compact');  tl.OuterPosition = [0.004 0 0.996 0.88];
lab = @(ax, c, dx) [];
T_ = @(ax, str) title(ax, str, 'FontWeight', 'bold', 'FontName', 'Helvetica', 'FontSize', 18);
lx = @(s) xlabel(s, 'Interpreter', 'latex', 'FontSize', 19);
ly = @(s) ylabel(s, 'Interpreter', 'latex', 'FontSize', 19);

ax1 = nexttile; hold on;
plot(S.full.t, S.full.m(1,:), '-', 'Color', cols(1,:), 'LineWidth', 2);
plot(S.red.t, S.red.m(1,:), 'k--', 'LineWidth', 1.5);
lx('time $t$');  ly('$|\hat u(t,1)|$');  T_(ax1, 'First mode');
lgA = legend({'full model', 'reduced model'}, 'Interpreter', 'latex', 'Location', 'southeast', 'Box', 'off', 'FontSize', 14);
lgA.ItemTokenSize = [16 8];
set(ax1, 'FontSize', 15, 'XLim', [0 15], 'YLim', [0.75 1.15], 'Box', 'off');  lab(ax1, 'A', -0.3);

ax2 = nexttile; hold on;  hh = gobjects(1,3);
for n = 2:4
    hh(n-1) = plot(S.full.t, S.full.m(n,:), '-', 'Color', cols(n,:), 'LineWidth', 2);
    plot(S.red.t, S.red.m(n,:), 'k:', 'LineWidth', 1.5);
end
hr = plot(nan, nan, 'k:', 'LineWidth', 1.5);
lx('time $t$');  ly('$|\hat u(t,n)|$');  T_(ax2, 'Higher modes');
lgB = legend([hh hr], {'$n=2$', '$n=3$', '$n=4$', 'reduced'}, 'Interpreter', 'latex', 'Location', 'northeast', 'Box', 'off', 'FontSize', 14);
lgB.ItemTokenSize = [16 8];
set(ax2, 'FontSize', 15, 'XLim', [0 14], 'Box', 'off');  lab(ax2, 'B', -0.3);

ax3 = nexttile([1 2]); hold on;
plot(D.sg, D.fd, 'r-', 'LineWidth', 2);
plot(D.sg, D.fo, 'b-', 'LineWidth', 2);
plot(D.sg, D.ex, '-', 'Color', [0.10 0.55 0.25], 'LineWidth', 2.2);
plot(D.sv, D.sim, 'ko', 'MarkerSize', 7, 'LineWidth', 1.2);
plot(M.sv, M.modes, '+', 'Color', [0.80 0.20 0.80], 'MarkerSize', 7, 'LineWidth', 1.6);
lx('$s$');  ly('$\phi_\infty(s)/\omega(0)$');  T_(ax3, 'Final position');
legend({'reduced system', 'Fourier, cosine closure', 'linear theory', 'full model', 'mode equations'}, ...
       'Interpreter', 'latex', 'Location', 'north', 'NumColumns', 2, 'Box', 'off', 'FontSize', 14);
set(ax3, 'FontSize', 15, 'XLim', [-pi pi], 'YLim', [-0.2 0.45], 'Box', 'off');  lab(ax3, 'C', -0.15);
set(findall(fig, 'Type', 'axes'), 'TickLabelInterpreter', 'latex');
scale_fonts(fig, 18, 1);
panel_letter(fig, ax1, 'A', 16, 1, 0, 0.012);  panel_letter(fig, ax2, 'B', 16, 1, 0, 0.012);  panel_letter(fig, ax3, 'C', 16, 1, 0, 0.012);
exportgraphics(fig, 'fig7_fourier.pdf', 'ContentType', 'image', 'Resolution', 300);
exportgraphics(fig, 'fig7_fourier.png', 'Resolution', 130);
