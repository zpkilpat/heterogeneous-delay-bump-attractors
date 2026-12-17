% FIG8_ACTIVITY_DELAY  Section 5: stability of a bump with an activity-dependent delay (tau0 = 2, tau1 = 1, beta = 1).
%  A  the model: bump over the delay profile it sets.  B  the three perturbation types and the delay each edge layer carries.
%  C  shift relaxation phi(t)/phi(0) at theta = 0.5.  D  retained shift phi_inf/phi(0) against beta at theta = 0.7, tau0 = 4 (Heaviside ring, edge-layer model).
%  Simulations are of the exact Heaviside ring (src/heaviside_ring_delay.m, no smoothing of the gain, eps = 0.1). The dotted curves are
%  the edge-layer model (src/layer_model.m). The constant-delay control uses the mean delay tau2.
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'));
tau0 = 2;  beta = 1;  tau1 = tau0/(1+beta);  blue = [0 0.447 0.741];  red = [0.85 0.33 0.10];  dt = 0.01;
% ---------------- simulations and closures at theta = 0.1 and 0.5
TH = 0.5;  TW = 8;  TS = 12;
D = cell(1, 1);
for q = 1:1
    t0 = TH(q);  a = pi/2 - 0.5*asin(t0);  w2 = cos(2*a);  g = 1/(1 - w2);  tau2 = (a/pi)*tau1 + (1 - a/pi)*tau0;
    NN = 2^15;  eps0 = 0.1;  d = struct();
    d.sa = heaviside_ring_delay(t0, 'shift', tau0, beta, TS, eps0, NN, dt);
    d.sc = heaviside_ring_delay(t0, 'shift', tau0, beta, TS, eps0, NN, dt, tau2);
    d.sh_layer = layer_model(t0, 'shift', tau0, beta, TS, 2000, 0.005);
    % constant-delay control: psi' = -psi + g(w0+w2) psi(t - tau2), history zero
    n = round(TW/dt);  c = g*(1 + w2);  d2 = round(tau2/dt);  v = zeros(1, n+1);  v(1) = 1;
    for i = 1:n, f = -v(i); if i > d2, f = f + c*v(i-d2); end, v(i+1) = v(i) + dt*f; end
    d.wconst = v;  d.tw = (0:n)*dt;
    D{q} = d;
end
save('fig8_activity_delay_data.mat', 'D', 'TH');
% ---------------- figure
fig = figure('Position', [100 100 1000 560]);  tl = tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
lab = @(ax, s) [];
abar = pi/2 - 0.5*asin(TH);  Ast = 2*sin(abar);  xx = linspace(-pi, pi, 400);
grey = [0.93 0.93 0.93];  dgrey = [0.62 0.62 0.62];  pink = [0.98 0.78 0.78];
% ---- A: the model, bump over the delay it sets
tA = tiledlayout(tl, 2, 1, 'TileSpacing', 'tight');  tA.Layout.Tile = 1;
axU = nexttile(tA);  hold on;
patch([-abar abar abar -abar], [-2.1 -2.1 2.4 2.4], grey, 'EdgeColor', 'none');
plot(xx, Ast*cos(xx), 'k-', 'LineWidth', 2.2);  yline(TH, '--', 'Color', [.4 .4 .4]);
text(-pi + 0.12, TH + 0.3, '$\theta$', 'Interpreter', 'latex', 'FontSize', 16);
text(0, -1.2, 'active', 'HorizontalAlignment', 'center', 'FontSize', 13);  text(-2.35, 1.9, 'inactive', 'HorizontalAlignment', 'center', 'FontSize', 13);  text(2.35, 1.9, 'inactive', 'HorizontalAlignment', 'center', 'FontSize', 13);
set(axU, 'XLim', [-pi pi], 'YLim', [-2.1 2.4], 'XTick', [], 'YTick', [], 'FontSize', 12, 'Box', 'on');  ylabel(axU, 'activity $u(x)$', 'Interpreter', 'latex', 'FontSize', 16);
lab(axU, 'A');
axT = nexttile(tA);  hold on;
patch([-abar abar abar -abar], [0 0 1 1], grey, 'EdgeColor', 'none');
betaN = -0.4;  ttN = tau0./(1 + betaN*(abs(xx) < abar));
plot(xx, ttN, '--', 'Color', [0.85 0.33 0.10], 'LineWidth', 2.4);
tt = tau0./(1 + beta*(abs(xx) < abar));  plot(xx, tt, 'Color', blue, 'LineWidth', 2.4);
text(0, 1.45, '$\beta>0$ shortens', 'Interpreter', 'latex', 'Color', blue, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'FontSize', 12);
text(0, 2.65, '$\beta<0$ lengthens', 'Interpreter', 'latex', 'Color', [0.85 0.33 0.10], 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'FontSize', 12);
set(axT, 'XLim', [-pi pi], 'YLim', [0.6 3.8], 'YTick', [tau1 tau0], 'YTickLabel', {'\tau_1', '\tau_0'}, 'XTick', [-abar 0 abar], 'XTickLabel', {'-a', '0', 'a'}, 'FontSize', 12, 'Box', 'on');
ylabel(axT, 'delay $T(x)$', 'Interpreter', 'latex', 'FontSize', 16);  xlabel(axT, 'position $x$', 'Interpreter', 'latex', 'FontSize', 16);
% ---- B: the three perturbations and the delay each edge layer carries
tB = tiledlayout(tl, 3, 1, 'TileSpacing', 'tight');  tB.Layout.Tile = 2;
names = {'expansion', 'contraction', 'shift'};  eps_ = 0.42;
for k = 1:3
    ax = nexttile(tB);  hold on;  if k == 1, axB1 = ax; end
    switch k
        case 1, Up = (1 + eps_)*Ast*cos(xx);
        case 2, Up = (1 - eps_)*Ast*cos(xx);
        case 3, Up = Ast*cos(xx - 0.55);
    end
    edgeP = @(U, sg) fzero(@(x) interp1(xx, U, x, 'spline') - TH, sg*abar);
    ap = edgeP(Up, +1);  am = edgeP(Up, -1);
    patch([-abar abar abar -abar], [-1.3 -1.3 3.3 3.3], grey, 'EdgeColor', 'none');
    if ap > abar, patch([abar ap ap abar], [-1.3 -1.3 3.3 3.3], pink, 'EdgeColor', 'none'); else, patch([ap abar abar ap], [-1.3 -1.3 3.3 3.3], dgrey, 'EdgeColor', 'none', 'FaceAlpha', 0.7); end
    if am < -abar, patch([am -abar -abar am], [-1.3 -1.3 3.3 3.3], pink, 'EdgeColor', 'none'); else, patch([-abar am am -abar], [-1.3 -1.3 3.3 3.3], dgrey, 'EdgeColor', 'none', 'FaceAlpha', 0.7); end
    plot(xx, Ast*cos(xx), 'k-', 'LineWidth', 2);  plot(xx, Up, 'k--', 'LineWidth', 2);
    for e = [ap am]
        if abs(e) > abar, tx = '$\tau_0$'; else, tx = '$\tau_1$'; end
        text(mean([e sign(e)*abar]), 2.65, tx, 'Interpreter', 'latex', 'FontSize', 14, 'HorizontalAlignment', 'center');
    end
    set(ax, 'XLim', [-pi pi], 'YLim', [-1.3 3.3], 'XTick', [], 'YTick', [], 'Box', 'on');
    ylabel(ax, names{k}, 'FontSize', 10);
    if k == 1, lab(ax, 'B'); title(ax, 'perturbations', 'FontWeight', 'bold', 'FontName', 'Helvetica', 'FontSize', 17); end
end
% ---- E, F: simulations of the Heaviside ring at theta = 0.5 with the edge-layer model
d = D{1};
axs = nexttile(tl, 3);  hold on;
plot(d.sa.t, d.sa.shift/d.sa.shift(1), '-', 'Color', blue, 'LineWidth', 2.2);
plot(d.sc.t, d.sc.shift/d.sc.shift(1), 'k--', 'LineWidth', 1.6);
plot(d.sh_layer.t, d.sh_layer.shift/d.sh_layer.shift(1), ':', 'Color', 'k', 'LineWidth', 1.8);
xline(1, ':', 'Color', [.6 .6 .6], 'HandleVisibility', 'off');  xline(2, ':', 'Color', [.6 .6 .6], 'HandleVisibility', 'off');
xlabel('time $t$', 'Interpreter', 'latex', 'FontSize', 16);  ylabel('shift $\phi(t)/\phi(0)$', 'Interpreter', 'latex', 'FontSize', 16);
legend({'activity-dependent', 'constant delay', 'edge-layer model'}, 'Location', 'northeast', 'Box', 'off', 'FontSize', 12);
set(axs, 'FontSize', 13, 'XLim', [0 TS], 'YLim', [0.2 1.12], 'YTick', 0.2:0.2:1, 'Box', 'off');  
% ---- G: retained shift against beta (sweep, theta = 0.7, tau0 = 4)
thG = 0.7;  tG = 4;  aG = pi/2 - 0.5*asin(thG);  bG = [-0.8 -0.65 -0.5 -0.35 -0.2 0 0.5 1 2 4];
fa = zeros(size(bG));  f2 = fa;  fl = fa;
for i = 1:numel(bG)
    t1 = tG/(1 + bG(i));  t2 = (aG/pi)*t1 + (1 - aG/pi)*tG;  TT = 60 + 10*max(tG, t1);
    sa_ = heaviside_ring_delay(thG, 'shift', tG, bG(i), TT, 0.05, 2^15, 0.02);
    sc_ = heaviside_ring_delay(thG, 'shift', tG, bG(i), TT, 0.05, 2^15, 0.02, t2);
    fa(i) = sa_.shift(end)/sa_.shift(1);  f2(i) = sc_.shift(end)/sc_.shift(1);
    ll_ = layer_model(thG, 'shift', tG, bG(i), TT, 2000, 0.01);  fl(i) = ll_.shift(end)/ll_.shift(1);
end
f0 = fa(bG == 0);
axG = nexttile(tl, 4);  hold on;
yline(f0, ':', 'Color', [.5 .5 .5], 'LineWidth', 1.4);
plot(bG, f2, 'k--', 'LineWidth', 1.6);  plot(bG, fa, 'o-', 'Color', blue, 'LineWidth', 2.2, 'MarkerFaceColor', blue, 'MarkerSize', 6);
plot(bG, fl, 'k:', 'LineWidth', 2.2);
xlabel('activity dependence $\beta$', 'Interpreter', 'latex', 'FontSize', 16);  ylabel('final shift $\phi_\infty/\phi(0)$', 'Interpreter', 'latex', 'FontSize', 16);
legend({'$\beta=0$, constant delay $\tau_0$', 'constant delay $\tau_2$', 'activity-dependent', 'edge-layer model'}, 'Interpreter', 'latex', 'Location', 'northwest', 'Box', 'off', 'FontSize', 12);
set(axG, 'FontSize', 13, 'Box', 'off', 'YLim', [0 0.46], 'YTick', 0:0.1:0.4);  
% ---- panel titles
T_ = @(ax, str) title(ax, str, 'FontWeight', 'bold', 'FontName', 'Helvetica', 'FontSize', 17);
T_(axU, 'activity-dependent delay');  T_(axs, 'shift relaxation, \theta = 0.5');  T_(axG, 'retained shift, \theta = 0.7');
set([axs axG], 'TickLabelInterpreter', 'latex');
scale_fonts(fig, 17, 1);
drawnow;  uC = axs.Units;  axs.Units = 'pixels';  tiC = axs.TightInset;  pC = getpixelposition(axs, true);  axs.Units = uC;
uD = axG.Units;  axG.Units = 'pixels';  tiD = axG.TightInset;  pD = getpixelposition(axG, true);  axG.Units = uD;
Wf = fig.Position(3);  Hf = fig.Position(4);  xC = (pC(1) - tiC(1))/Wf;  xD = (pD(1) - tiD(1))/Wf;  yTopRow = 0.995;
panel_letter(fig, [xC yTopRow], 'A', 16, 1, 0, 0.012);  panel_letter(fig, [xD yTopRow], 'B', 16, 1, 0, 0.012);  panel_letter(fig, axs, 'C', 16, 1, 0, 0.012);  panel_letter(fig, axG, 'D', 16, 1, 0, 0.012);
exportgraphics(fig, 'fig8_activity_delay.png', 'Resolution', 150);  exportgraphics(fig, 'fig8_activity_delay.pdf', 'ContentType', 'image', 'Resolution', 300);

function w = wreal(x)
w = log(1 + x);  for k = 1:60, w = w - (w.*exp(w) - x)./(exp(w).*(w + 1)); end
end
function r = dominant(F)
roots = [];
for re = -4:0.5:0.5, for im = 0:0.5:10
    l = re + 1i*im;
    for k = 1:60
        h = 1e-6;  d = (F(l + h) - F(l - h))/(2*h);
        if abs(d) < 1e-12, break; end
        l = l - F(l)/d;  if abs(l) > 50, break; end
    end
    if abs(F(l)) < 1e-9 && abs(l) > 1e-4, roots(end+1) = real(l); end %#ok<AGROW>
end, end
r = max(roots);
end
