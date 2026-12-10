addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'));
% FIG_SPACETIME  Full-model space-time picture of a width perturbation with a heterogeneous delay.
%  A  deviation of u(x,t) from the stationary bump for eps = 0.5, with the two edges (u = theta), presynaptic delay f(y) = 1 - cos(2y), bump centred at s = 1, expansion omega(0) = 0.05
%  B  edge positions z^+(t) = phi + omega, z^-(t) = phi - omega (relative to the stationary edges) for eps = 0 (control) and eps = 0.5;
%     for eps = 0.5 both edges end at the same shifted position phi_inf (dotted: Eq. (exactshift)).
par = base_par();  par.eps = 0.5;  par.tau = 0;  par.f = @(x,y) 1 - cos(2*y);  par.T = 12;  par.s0 = 1.0;
abar = pi/2 - 0.5*asin(par.theta);  om_t = 0.1;  par.A = par.theta/cos(abar + om_t);
H = sim_hetdelay_ring(par);  p0 = par;  p0.eps = 0;  C = sim_hetdelay_ring(p0);
om0 = H.om(1);  ex = exact_shift(par, par.s0)*om0;
fprintf('omega(0) = %.4f, phi_inf sim %+.5f (control %+.5f), exact %+.5f\n', om0, H.phi(end), C.phi(end), ex);
% space-time data (every 5 steps)
nt = size(H.U, 2);  ts = (0:nt-1)*par.dt;  sel = 1:5:find(ts <= 8, 1, 'last');
blue = [0 0.447 0.741];  red = [0.85 0.33 0.10];
fig = figure('Position', [100 100 1000 380]);  tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
lab = @(ax, c) text(ax, -0.14, 1.05, c, 'Units', 'normalized', 'FontSize', 22, 'FontName', 'Times');
axA = nexttile;
Dv = H.U(:, sel) - C.U(:, end);                                  % deviation from the stationary bump (the eps = 0 control settles to it)
imagesc(axA, ts(sel), H.x, Dv);  set(axA, 'YDir', 'normal');  hold on;
clim(axA, [-0.15 0.15]);
colormap(axA, [linspace(0.15,1,128)' linspace(0.35,1,128)' ones(128,1); ones(128,1) linspace(1,0.3,128)' linspace(1,0.15,128)']);
cb = colorbar(axA);  cb.Label.String = '$u(x,t)-U(x-s)$';  cb.Label.Interpreter = 'latex';  cb.Label.FontSize = 14;
contour(axA, ts(sel), H.x, H.U(:, sel), [par.theta par.theta], 'k', 'LineWidth', 1.4);  contour(axA, ts(sel), C.x, C.U(:, sel), [par.theta par.theta], 'k--', 'LineWidth', 1.4);
xlabel('$t$', 'Interpreter', 'latex', 'FontSize', 15);  ylabel('$x$', 'Interpreter', 'latex', 'FontSize', 15);
set(axA, 'FontSize', 12, 'YLim', [-1.2 3.2], 'XLim', [0 8]);  lab(axA, 'A');
axB = nexttile;  hold on;
plot(C.t, C.phi + C.om, '--', 'Color', blue, 'LineWidth', 1.4);  plot(C.t, C.phi - C.om, '--', 'Color', red, 'LineWidth', 1.4);
plot(H.t, H.phi + H.om, '-', 'Color', blue, 'LineWidth', 2);    plot(H.t, H.phi - H.om, '-', 'Color', red, 'LineWidth', 2);
yline(0, 'k-', 'LineWidth', 0.6);  yline(ex, 'k:', 'LineWidth', 1.4);
xlabel('$t$', 'Interpreter', 'latex', 'FontSize', 15);  ylabel('edge displacement $z^\pm(t)$', 'Interpreter', 'latex', 'FontSize', 15);
legend({'$z^+$, $\varepsilon=0$', '$z^-$, $\varepsilon=0$', '$z^+$, $\varepsilon=0.5$', '$z^-$, $\varepsilon=0.5$'}, 'Interpreter', 'latex', 'Location', 'northeast', 'Box', 'off', 'FontSize', 11);
set(axB, 'FontSize', 12, 'XLim', [0 12], 'Box', 'off');  lab(axB, 'B');
exportgraphics(fig, 'fig_spacetime.png', 'Resolution', 200);  exportgraphics(fig, 'fig_spacetime.pdf', 'ContentType', 'image', 'Resolution', 300);
