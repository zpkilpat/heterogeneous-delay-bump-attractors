addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'));
% REPLOT_FIG5_WIDE  Wide version of Fig. 5 (panel C of the merged Fourier figure), from fig5_data.mat.
load('fig5_data.mat');
figure('Position', [100 100 880 330]);
plot(sg, fd, 'r-', 'LineWidth', 2); hold on;
plot(sg, fo, 'b-', 'LineWidth', 2);
plot(sg, ex, '-', 'Color', [0.10 0.55 0.25], 'LineWidth', 2.2);
plot(sv, sim, 'ko', 'MarkerSize', 8, 'LineWidth', 1.2);
xlabel('$s$', 'Interpreter', 'latex', 'FontSize', 17);
ylabel('$\phi_\infty(s)/\omega(0)$', 'Interpreter', 'latex', 'FontSize', 16);
legend({'Finite difference', 'Fourier', 'Exact', 'Full-model simulation'}, 'Location', 'north', 'NumColumns', 2, 'Box', 'off', 'FontSize', 12);
set(gca, 'FontSize', 14, 'XLim', [-pi pi], 'YLim', [-0.2 0.3], 'Box', 'off');
exportgraphics(gcf, 'fig5_wide.pdf', 'ContentType', 'image', 'Resolution', 300);
