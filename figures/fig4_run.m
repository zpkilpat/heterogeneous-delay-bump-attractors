addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'));
% FIG_EXACTSHIFT  Four-panel figure validating the exact final shift (Eq. exactshift) against the full model.
%  A  trajectories phi(t)/omega(0) from six starting positions
%  B  final shift versus heterogeneity strength eps
%  C  final shift versus bump position for presynaptic, postsynaptic and asymmetric distance-dependent delays
%  D  final shift versus the size and sign of the initial width perturbation
par = base_par();
blue = [0 0.447 0.741];  grn = [0.10 0.55 0.25];
abar = pi/2 - 0.5*asin(par.theta);  Astar = 2*sin(abar);

% ---- A: trajectories ------------------------------------------------------------------------
pA = par;  pA.T = 10;
s0v = [-2.6 -1.7 -0.6 0.5 1.7 2.6];
A = struct('s', {}, 't', {}, 'phi', {}, 'ex', {});
for k = 1:numel(s0v)
    p = pA;  p.s0 = s0v(k);  r = drift_run(p);
    A(k) = struct('s', s0v(k), 't', r.t, 'phi', r.phi/r.om0, 'ex', exact_shift(p, p.s0));
end
% ---- B: eps sweep (s = 1) ------------------------------------------------------------------------
ev = [0.05 0.1 0.2 0.3 0.45 0.6 0.8 1.0];  simB = zeros(size(ev));  ctrl = [];
for k = 1:numel(ev)
    p = par;  p.eps = ev(k);  r = drift_run(p, ctrl);  ctrl = r.ctrl;  simB(k) = r.phi_per_om;
end
ef = linspace(0, 1, 101);  exB = arrayfun(@(e) exact_shift(setfield(par, 'eps', e), par.s0), ef);
slope = exact_shift(setfield(par, 'eps', 1e-4), par.s0)/1e-4;
% ---- C: delay classes versus bump position ---------------------------------------------------------
pC = par;  pC.eps = 0.4;
gfun = @(u) 1 - cos(2*u);
clsf = {@(x,y) gfun(y), @(x,y) gfun(x), @(x,y) 1 + sin(x - y)};
sv = linspace(-pi, pi, 25);  sv(end) = [];  sg = linspace(-pi, pi, 361);
ctrlC = cell(size(sv));
for k = 1:numel(sv), p = pC; p.s0 = sv(k); p.eps = 0; ctrlC{k} = sim_hetdelay_ring(p); end
C = struct('sv', {}, 'sim', {}, 'sg', {}, 'ex', {});
for c = 1:3
    p = pC;  p.f = clsf{c};  simc = zeros(size(sv));
    for k = 1:numel(sv), q = p; q.s0 = sv(k); r = drift_run(q, ctrlC{k}); simc(k) = r.phi_per_om; end
    C(c) = struct('sv', sv, 'sim', simc, 'sg', sg, 'ex', arrayfun(@(s0) exact_shift(p, s0), sg));
end
% ---- D: amplitude sweep ------------------------------------------------------------------------------
dA = [-0.6 -0.4 -0.2 -0.1 -0.05 0.05 0.1 0.2 0.4 0.8 1.2];  om0 = zeros(size(dA));  phiD = om0;
for k = 1:numel(dA)
    p = par;  p.A = Astar + dA(k);  p.T = 15;  r = drift_run(p);  om0(k) = r.om0;  phiD(k) = r.phi_inf;
end
exD = exact_shift(par, par.s0);
save('fig_exactshift_data.mat', 'A', 'ev', 'simB', 'ef', 'exB', 'slope', 'C', 'dA', 'om0', 'phiD', 'exD');

% ---- figure ------------------------------------------------------------------------------------------
fig = figure('Position', [100 100 760 600]);
tl = tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
lab = @(ax, c) text(ax, -0.2, 1.05, c, 'Units', 'normalized', 'FontSize', 20, 'FontName', 'Times');
ylab = @(s) ylabel(s, 'Interpreter', 'latex', 'FontSize', 14);

axA = nexttile; hold on;  cols = lines(numel(A));  cols = cols([5 1 4 3 2 6], :);
for k = 1:numel(A)
    plot(A(k).t, A(k).phi, '-', 'Color', cols(k,:), 'LineWidth', 2);
    plot([0 pA.T], [A(k).ex A(k).ex], ':', 'Color', cols(k,:), 'LineWidth', 1.5);
    text(pA.T + 0.2, A(k).ex, sprintf('$s=%.1f$', A(k).s), 'Interpreter', 'latex', 'Color', cols(k,:), 'FontSize', 10);
end
xlabel('$t$', 'Interpreter', 'latex', 'FontSize', 14);  ylab('$\phi(t)/\omega(0)$');
set(axA, 'FontSize', 11, 'XLim', [0 pA.T + 3.2], 'Box', 'off');  lab(axA, 'A');

axB = nexttile; hold on;
plot(ef, slope*ef, 'k--', 'LineWidth', 1.3);
plot(ef, exB, '-', 'Color', grn, 'LineWidth', 2);
plot(ev, simB, 'o', 'Color', blue, 'MarkerSize', 7, 'LineWidth', 1.5);
xlabel('$\varepsilon$', 'Interpreter', 'latex', 'FontSize', 14);  ylab('$\phi_\infty/\omega(0)$');
legend({'leading order in $\varepsilon$', 'exact', 'full model'}, 'Interpreter', 'latex', 'Location', 'northwest', 'Box', 'off', 'FontSize', 10);
set(axB, 'FontSize', 11, 'Box', 'off');  lab(axB, 'B');

axC = nexttile; hold on;
ccol = [0.85 0.33 0.10; 0.00 0.45 0.74; 0.47 0.67 0.19];
for c = 1:3
    plot(C(c).sg, C(c).ex, '-', 'Color', ccol(c,:), 'LineWidth', 2);
    plot(C(c).sv, C(c).sim, 'o', 'Color', ccol(c,:), 'MarkerSize', 5, 'LineWidth', 1.2);
end
hl = gobjects(1,3);  for c = 1:3, hl(c) = plot(nan, nan, '-', 'Color', ccol(c,:), 'LineWidth', 2); end
legend(hl, {'presynaptic $g(y)$', 'postsynaptic $g(x)$', 'distance-dependent $1+\sin(x-y)$'}, ...
       'Interpreter', 'latex', 'Location', 'south', 'Box', 'off', 'FontSize', 9);
xlabel('bump position $s$', 'Interpreter', 'latex', 'FontSize', 14);  ylab('$\phi_\infty/\omega(0)$');
set(axC, 'FontSize', 11, 'XLim', [-pi pi], 'YLim', [-0.27 0.17], 'Box', 'off');  lab(axC, 'C');

axD = nexttile; hold on;
xx = linspace(min(om0), max(om0), 100);
plot(xx, exD*xx, '-', 'Color', grn, 'LineWidth', 2);
plot(om0, phiD, 'o', 'Color', blue, 'MarkerSize', 7, 'LineWidth', 1.5);
xline(0, 'k:');  yline(0, 'k:');
xlabel('initial width perturbation $\omega(0)$', 'Interpreter', 'latex', 'FontSize', 14);  ylab('$\phi_\infty$');
legend({'exact (linear in $\omega(0)$)', 'full model'}, 'Interpreter', 'latex', 'Location', 'northwest', 'Box', 'off', 'FontSize', 10);
set(axD, 'FontSize', 11, 'Box', 'off');  lab(axD, 'D');
exportgraphics(fig, 'fig_exactshift.pdf', 'ContentType', 'image', 'Resolution', 300);
exportgraphics(fig, 'fig_exactshift.png', 'Resolution', 160);
