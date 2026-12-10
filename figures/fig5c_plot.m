addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'));
% FIG5C_PLOT  Fig. 7C, final bump position against the initial centre s, from fig5_data.mat (fig5c_run.m) and
% fig5c_modes_data.mat (fig5c_modes_run.m and fig5c_modes_combine.m).
load('fig5_data.mat');  m = load('fig5c_modes_data.mat');
figure('Position', [100 100 880 360]);
plot(sg, fd, 'r-', 'LineWidth', 2); hold on;
plot(sg, fo, 'b-', 'LineWidth', 2);
plot(sg, ex, '-', 'Color', [0.10 0.55 0.25], 'LineWidth', 2.2);
plot(sv, sim, 'ko', 'MarkerSize', 8, 'LineWidth', 1.2);
plot(m.sv, m.modes, '+', 'Color', [0.80 0.20 0.80], 'MarkerSize', 8, 'LineWidth', 1.6);
xlabel('$s$', 'Interpreter', 'latex', 'FontSize', 17);
ylabel('$\phi_\infty(s)/\omega(0)$', 'Interpreter', 'latex', 'FontSize', 16);
legend({'Reduced system, Eq.~(12)', 'Fourier, cosine closure, Eq.~(20)', 'Exact, Eq.~(7)', 'Full model', 'Mode equations, Eqs.~(15), (16)'}, ...
       'Interpreter', 'latex', 'Location', 'north', 'NumColumns', 2, 'Box', 'off', 'FontSize', 11);
set(gca, 'FontSize', 14, 'XLim', [-pi pi], 'YLim', [-0.2 0.34], 'Box', 'off');
exportgraphics(gcf, 'fig5_wide.pdf', 'ContentType', 'image', 'Resolution', 300);
exportgraphics(gcf, 'fig5_wide.png', 'Resolution', 110);
