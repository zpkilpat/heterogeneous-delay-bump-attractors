% FIG4_SPACETIME  Full-model space-time picture of a width perturbation with a heterogeneous delay.
%  Presynaptic delay f(y) = 1 - cos(2y), eps = 0.5, bump centred at s = 1, expansion omega(0) = 0.01. Everything is shown per unit omega(0).
%  A  the activity u(x,t) itself, shown only near the right and left edges (the interior and the exterior of the bump are cut out), for omega(0) = 0.05;
%     the stationary edges are dashed and the edges u = theta are black
%  B  edge positions z^+(t) = phi + omega, z^-(t) = phi - omega (relative to the stationary edges, divided by omega(0)) for eps = 0 (control)
%     and eps = 0.5; for eps = 0.5 both edges end at the same shifted position phi_inf (dotted: the exact shift).
%  The simulated shift per unit omega(0) approaches Eq. (6) as omega(0) -> 0. The script also prints the ratio of the simulated
%  to the exact shift for omega(0) = 0.01, 0.05, 0.1 (about 0.98, 0.87, 0.74), which is quoted in the caption. About 3 min.
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'));
par = base_par();  par.eps = 0.5;  par.tau = 0;  par.f = @(x,y) 1 - cos(2*y);  par.T = 12;  par.s0 = 1.0;
abar = pi/2 - 0.5*asin(par.theta);  exu = exact_shift(par, par.s0);          % exact shift per unit omega(0)
for om_t = [0.05 0.1]                                          % amplitude check: ratio of simulated to exact shift
    q = par;  q.A = q.theta/cos(abar + om_t);  Hq = sim_hetdelay_ring(q);  q.eps = 0;  Cq = sim_hetdelay_ring(q);
    if om_t == 0.05, H5 = Hq;  end
    fprintf('omega(0) = %.4f, simulated/exact shift = %.4f\n', Hq.om(1), (Hq.phi(end) - Cq.phi(end))/Hq.om(1)/exu);
end
om_t = 0.01;  par.A = par.theta/cos(abar + om_t);                % amplitude plotted
H = sim_hetdelay_ring(par);  p0 = par;  p0.eps = 0;  C = sim_hetdelay_ring(p0);
om0 = H.om(1);  ex = exu;
fprintf('omega(0) = %.4f, phi_inf/omega(0): simulated %+.5f (control %+.5f), exact %+.5f, ratio %.4f\n', om0, H.phi(end)/om0, C.phi(end)/om0, ex, (H.phi(end) - C.phi(end))/om0/ex);
% space-time data (every 5 steps)
nt = size(H.U, 2);  ts = (0:nt-1)*par.dt;  sel = 1:5:find(ts <= 8, 1, 'last');
blue = [0 0.447 0.741];  red = [0.85 0.33 0.10];
% linear theory: Eq. (4) for the edge displacements, delays tau_ij = eps f(a_j) with f(y) = 1 - cos 2y, history z^+- = +-1 per unit omega(0)
w0 = 1;  w2 = cos(2*abar);  gam = 1/(w0 - w2);  ap = par.s0 + abar;  am = par.s0 - abar;
fp = par.f(0, ap);  fm = par.f(0, am);  tpp = par.eps*fp;  tpm = par.eps*fm;  tmp_ = par.eps*fp;  tmm = par.eps*fm;
dtl = 0.002;  Tl = 12;  nl = round(Tl/dtl);  tl_ = (0:nl)*dtl;  zl = zeros(2, nl+1);  zl(:, 1) = [1; -1];
hist = @(z, k, i, d) (i - round(d/dtl) >= 1) .* z(k, max(i - round(d/dtl), 1)) + (i - round(d/dtl) < 1) * (3 - 2*k);   % history +1 (k=1), -1 (k=2)
for i = 1:nl
    zl(1, i+1) = zl(1, i) + dtl*gam*((w2 - w0)*zl(1, i) + w0*hist(zl, 1, i, tpp) - w2*hist(zl, 2, i, tpm));
    zl(2, i+1) = zl(2, i) + dtl*gam*((w2 - w0)*zl(2, i) + w0*hist(zl, 2, i, tmm) - w2*hist(zl, 1, i, tmp_));
end
fprintf('linear theory final edge displacement per unit omega(0): %+.5f (exact formula %+.5f)\n', zl(1, end), exu);
fig = figure('Position', [100 100 920 386]);  tl = tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
lab = @(ax, c) [];
% ---- A: the evolving bump near its two edges (interior and exterior cut out)
ts5 = (0:size(H5.U, 2)-1)*par.dt;  sel5 = 1:5:find(ts5 <= 8, 1, 'last');
xe = [par.s0 + abar, par.s0 - abar];  wd = 0.09;  xf = linspace(-wd, wd, 241);
cm = [linspace(0.15,1,128)' linspace(0.35,1,128)' ones(128,1); ones(128,1) linspace(1,0.3,128)' linspace(1,0.15,128)'];
names = {'right edge', 'left edge'};  axA = gobjects(1, 2);  hth = gobjects(1, 2);  hsm = gobjects(1, 2);  hor = gobjects(1, 2);
tA = tiledlayout(tl, 2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');  tA.Layout.Tile = 1;  tA.Layout.TileSpan = [2 1];
for k = 1:2
    axA(k) = nexttile(tA, k);  hold on;
    xq = xe(k) + xf;
    Uw = zeros(numel(xq), numel(sel5));
    for j = 1:numel(sel5), Uw(:, j) = interp1([H5.x; H5.x(1) + 2*pi], [H5.U(:, sel5(j)); H5.U(1, sel5(j))], xq, 'spline'); end
    pcolor(axA(k), ts5(sel5), xf, Uw);  shading(axA(k), 'interp');  clim(axA(k), par.theta + [-0.18 0.18]);  colormap(axA(k), hot(256));
    contour(axA(k), ts5(sel5), xf, Uw, [par.theta par.theta], 'k', 'LineWidth', 1.8);
    hor(k) = plot(axA(k), [0 8], [0 0], 'w--', 'LineWidth', 1.4);
    hth(k) = plot(axA(k), tl_, H5.om(1)*zl(k, :), '--', 'Color', [0.1 0.65 0.1], 'LineWidth', 2.2);
    hsm(k) = plot(axA(k), NaN, NaN, 'k-', 'LineWidth', 1.8);
    ylabel(axA(k), ['$x-' sprintf('%s', iff(k == 1, '\overline{a}_+', '\overline{a}_-')) '$'], 'Interpreter', 'latex', 'FontSize', 15);
    set(axA(k), 'FontSize', 12, 'XLim', [0 8], 'YLim', [-wd wd], 'Box', 'on');
    if k == 1, set(axA(k), 'XTickLabel', []); lab(axA(k), 'A'); else, xlabel(axA(k), 'time $t$', 'Interpreter', 'latex', 'FontSize', 15); end
end
legend(axA(1), [hsm(1) hth(1) hor(1)], {'simulation', 'linear theory', 'original edge'}, 'NumColumns', 3, 'Location', 'south', 'Box', 'on', 'Color', [0.75 0.75 0.75], 'EdgeColor', 'none', 'FontSize', 9, 'TextColor', 'k');
cb = colorbar(axA(1), 'Location', 'northoutside');  cb.Label.String = '$u(x,t)$';  cb.Label.Interpreter = 'latex';  cb.Label.FontSize = 15;  cb.FontSize = 11;
cb.Layout.Tile = 'north';  
axB = nexttile(tl, 2, [2 1]);  hold on;
hc1 = plot(C.t, (C.phi + C.om)/om0, '--', 'Color', blue, 'LineWidth', 1.4);  hc2 = plot(C.t, (C.phi - C.om)/om0, '--', 'Color', red, 'LineWidth', 1.4);
ph = H.phi - C.phi;                                              % subtract the eps = 0 control (numerical drift of the ring discretisation)
hh1 = plot(H.t, (ph + H.om)/om0, '-', 'Color', blue, 'LineWidth', 2);    hh2 = plot(H.t, (ph - H.om)/om0, '-', 'Color', red, 'LineWidth', 2);
hlin = plot(tl_, zl(1, :), '-.', 'Color', [0.1 0.65 0.1], 'LineWidth', 1.6);  plot(tl_, zl(2, :), '-.', 'Color', [0.1 0.65 0.1], 'LineWidth', 1.6);
yline(0, 'k-', 'LineWidth', 0.6);  hex = plot([0 12], [ex ex], 'k:', 'LineWidth', 1.6);  ylim([-1.05 1.05]);
xlabel('time $t$', 'Interpreter', 'latex', 'FontSize', 15);  ylabel('edge displacement $z^\pm(t)/\omega(0)$', 'Interpreter', 'latex', 'FontSize', 15);
legend([hc1 hc2 hh1 hh2 hlin hex], {'$z^+$, $\varepsilon=0$', '$z^-$, $\varepsilon=0$', '$z^+$, $\varepsilon=0.5$', '$z^-$, $\varepsilon=0.5$', 'linear theory', 'final shift'}, 'Interpreter', 'latex', 'Location', 'southeast', 'NumColumns', 2, 'Box', 'off', 'FontSize', 11);
set(axB, 'FontSize', 12, 'XLim', [0 12], 'Box', 'off');  lab(axB, 'B');
title(axB, 'Edge shifts', 'FontWeight', 'bold', 'FontName', 'Helvetica', 'FontSize', 15, 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.0 1.0 0]);

% ---- inset: the delay tau(x,y) = eps f(x,y) added to a constant delay (rows x, columns y, as in Fig. 2B)
drawnow;  ip = axB.InnerPosition;  fp_ = fig.Position;
hI = 0.33*ip(4);  wI = hI*fp_(4)/fp_(3);  x0 = ip(1) + 0.32*ip(3);  y0 = ip(2) + 0.665*ip(4);
cmapO = [linspace(1, 0.80, 256)' linspace(1, 0.30, 256)' linspace(1, 0.10, 256)'];
xs = linspace(-pi, pi, 160);  [Yg, Xg] = meshgrid(xs, xs);
iname = {'homogeneous', 'heterogeneous'};
for q = 1:2
    axI = axes(fig, 'Position', [x0 + (q-1)*1.85*wI, y0, wI, hI]);
    imagesc(axI, xs, xs, (q-1)*par.eps*par.f(Xg, Yg), [0 1]);  colormap(axI, cmapO);  axis(axI, 'xy');
    set(axI, 'XTick', [], 'YTick', [], 'Box', 'on', 'LineWidth', 0.8);
    title(axI, {iname{q}, sprintf('$\\varepsilon=%g$', (q-1)*par.eps)}, 'Interpreter', 'latex', 'FontSize', 11);
end
annotation(fig, 'arrow', [x0 + 1.07*wI, x0 + 1.78*wI], (y0 + 0.42*hI)*[1 1], 'LineWidth', 1.4, 'HeadLength', 8, 'HeadWidth', 8);
annotation(fig, 'textbox', [x0 + 0.95*wI, y0 + 0.47*hI, 0.95*wI, 0.3*hI], 'String', 'increase $\varepsilon$', 'Interpreter', 'latex', 'FontSize', 9.5, 'EdgeColor', 'none', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
axK = axes(fig, 'Position', [x0 + 2.95*wI, y0, 0.12*wI, hI]);
imagesc(axK, 0, linspace(0, 1, 100), linspace(0, 1, 100)', [0 1]);  colormap(axK, cmapO);  axis(axK, 'xy');
set(axK, 'XTick', [], 'YAxisLocation', 'right', 'YTick', [0 1], 'YTickLabel', {'$\tau_0$', '$\tau_0+\varepsilon$'}, 'TickLabelInterpreter', 'latex', 'FontSize', 10, 'Box', 'on');
title(axA(1), 'Bump edge trajectories', 'FontWeight', 'bold', 'FontName', 'Helvetica', 'FontSize', 15);
set(findall(fig, 'Type', 'axes'), 'TickLabelInterpreter', 'latex');
scale_fonts(fig, 15, 1);
drawnow;  uA = axA(1).Units;  axA(1).Units = 'pixels';  tiA = axA(1).TightInset;  axA(1).Units = uA;  pA = getpixelposition(axA(1), true);
yL = min((pA(2) + pA(4) + tiA(4))/fig.Position(4), 0.995) + 0.03;
panel_letter(fig, [0.004 yL], 'A', 16, 1);  panel_letter(fig, axB, 'B', 16, 1, 0, 0.012, yL);
exportgraphics(fig, 'fig4_spacetime.png', 'Resolution', 200);  exportgraphics(fig, 'fig4_spacetime.pdf', 'ContentType', 'image', 'Resolution', 300, 'Padding', 'tight');

function r = iff(c, a, b)
if c, r = a; else, r = b; end
end
