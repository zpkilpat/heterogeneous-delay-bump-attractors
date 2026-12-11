addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'));
% FIG_SPACETIME  Full-model space-time picture of a width perturbation with a heterogeneous delay.
%  Presynaptic delay f(y) = 1 - cos(2y), eps = 0.5, bump centred at s = 1, expansion omega(0) = 0.01. Everything is shown per unit omega(0).
%  A  deviation of u(x,t) from the stationary bump divided by omega(0), with the two edges (u = theta)
%  B  edge positions z^+(t) = phi + omega, z^-(t) = phi - omega (relative to the stationary edges, divided by omega(0)) for eps = 0 (control)
%     and eps = 0.5; for eps = 0.5 both edges end at the same shifted position phi_inf (dotted: Eq. (exactshift)).
%  The simulated shift per unit omega(0) approaches Eq. (exactshift) as omega(0) -> 0. The script also prints the ratio of the simulated
%  to the exact shift for omega(0) = 0.01, 0.05, 0.1 (about 0.98, 0.87, 0.74), which is quoted in the caption. About 3 min.
par = base_par();  par.eps = 0.5;  par.tau = 0;  par.f = @(x,y) 1 - cos(2*y);  par.T = 12;  par.s0 = 1.0;
abar = pi/2 - 0.5*asin(par.theta);  exu = exact_shift(par, par.s0);          % exact shift per unit omega(0)
for om_t = [0.05 0.1]                                          % amplitude check: ratio of simulated to exact shift
    q = par;  q.A = q.theta/cos(abar + om_t);  Hq = sim_hetdelay_ring(q);  q.eps = 0;  Cq = sim_hetdelay_ring(q);
    fprintf('omega(0) = %.4f, simulated/exact shift = %.4f\n', Hq.om(1), (Hq.phi(end) - Cq.phi(end))/Hq.om(1)/exu);
end
om_t = 0.01;  par.A = par.theta/cos(abar + om_t);                % amplitude plotted
H = sim_hetdelay_ring(par);  p0 = par;  p0.eps = 0;  C = sim_hetdelay_ring(p0);
om0 = H.om(1);  ex = exu;
fprintf('omega(0) = %.4f, phi_inf/omega(0): simulated %+.5f (control %+.5f), exact %+.5f, ratio %.4f\n', om0, H.phi(end)/om0, C.phi(end)/om0, ex, (H.phi(end) - C.phi(end))/om0/ex);
% space-time data (every 5 steps)
nt = size(H.U, 2);  ts = (0:nt-1)*par.dt;  sel = 1:5:find(ts <= 8, 1, 'last');
blue = [0 0.447 0.741];  red = [0.85 0.33 0.10];
fig = figure('Position', [100 100 1000 380]);  tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
lab = @(ax, c) text(ax, -0.14, 1.05, c, 'Units', 'normalized', 'FontSize', 22, 'FontName', 'Times');
axA = nexttile;
Dv = (H.U(:, sel) - C.U(:, end))/om0;                           % deviation from the stationary bump (the eps = 0 control settles to it), per unit omega(0)
imagesc(axA, ts(sel), H.x, Dv);  set(axA, 'YDir', 'normal');  hold on;
clim(axA, [-2 2]);
colormap(axA, [linspace(0.15,1,128)' linspace(0.35,1,128)' ones(128,1); ones(128,1) linspace(1,0.3,128)' linspace(1,0.15,128)']);
cb = colorbar(axA);  cb.Label.String = '$[u(x,t)-U(x-s)]/\omega(0)$';  cb.Label.Interpreter = 'latex';  cb.Label.FontSize = 16;  cb.FontSize = 13;
contour(axA, ts(sel), H.x, H.U(:, sel), [par.theta par.theta], 'k', 'LineWidth', 1.4); 
xlabel('$t$', 'Interpreter', 'latex', 'FontSize', 15);  ylabel('$x$', 'Interpreter', 'latex', 'FontSize', 15);
set(axA, 'FontSize', 12, 'YLim', [-1.2 3.2], 'XLim', [0 8]);  lab(axA, 'A');
axB = nexttile;  hold on;
hc1 = plot(C.t, (C.phi + C.om)/om0, '--', 'Color', blue, 'LineWidth', 1.4);  hc2 = plot(C.t, (C.phi - C.om)/om0, '--', 'Color', red, 'LineWidth', 1.4);
ph = H.phi - C.phi;                                              % subtract the eps = 0 control (numerical drift of the ring discretisation)
hh1 = plot(H.t, (ph + H.om)/om0, '-', 'Color', blue, 'LineWidth', 2);    hh2 = plot(H.t, (ph - H.om)/om0, '-', 'Color', red, 'LineWidth', 2);
yline(0, 'k-', 'LineWidth', 0.6);  hex = plot([0 12], [ex ex], 'k:', 'LineWidth', 1.6);  ylim([-1.05 1.05]);
xlabel('$t$', 'Interpreter', 'latex', 'FontSize', 15);  ylabel('edge displacement $z^\pm(t)/\omega(0)$', 'Interpreter', 'latex', 'FontSize', 15);
legend([hc1 hc2 hh1 hh2 hex], {'$z^+$, $\varepsilon=0$', '$z^-$, $\varepsilon=0$', '$z^+$, $\varepsilon=0.5$', '$z^-$, $\varepsilon=0.5$', 'Eq.~(7)'}, 'Interpreter', 'latex', 'Location', 'northeast', 'Box', 'off', 'FontSize', 11);
set(axB, 'FontSize', 12, 'XLim', [0 12], 'Box', 'off');  lab(axB, 'B');
exportgraphics(fig, 'fig_spacetime.png', 'Resolution', 200);  exportgraphics(fig, 'fig_spacetime.pdf', 'ContentType', 'image', 'Resolution', 300, 'Padding', 'tight');
