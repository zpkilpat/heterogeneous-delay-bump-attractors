% FIG5_EXACTSHIFT  Fig. 5: three-panel figure validating the exact final shift (Eq. 6) against the full model.
%  A  trajectories phi(t)/omega(0) from six starting positions
%  B  final shift versus heterogeneity strength eps
%  C  final shift versus bump position for presynaptic, postsynaptic and distance-dependent delays
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'));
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
clsf = {@(x,y) gfun(y), @(x,y) gfun(x), @(x,y) 1 - cos(x - y)};
sv = linspace(-pi, pi, 25);  sv(end) = [];  sg = linspace(-pi, pi, 361);
ctrlC = cell(size(sv));
for k = 1:numel(sv), p = pC; p.s0 = sv(k); p.eps = 0; ctrlC{k} = sim_hetdelay_ring(p); end
C = struct('sv', {}, 'sim', {}, 'sg', {}, 'ex', {});
for c = 1:3
    p = pC;  p.f = clsf{c};  simc = zeros(size(sv));
    for k = 1:numel(sv), q = p; q.s0 = sv(k); r = drift_run(q, ctrlC{k}); simc(k) = r.phi_per_om; end
    C(c) = struct('sv', sv, 'sim', simc, 'sg', sg, 'ex', arrayfun(@(s0) exact_shift(p, s0), sg));
end
save('fig5_exactshift_data.mat', 'A', 'ev', 'simB', 'ef', 'exB', 'slope', 'C');

% ---- figure ------------------------------------------------------------------------------------------
fig = figure('Position', [100 100 960 540]);
tl = tiledlayout(2, 12, 'TileSpacing', 'compact', 'Padding', 'compact');  tl.OuterPosition = [0.02 0 0.98 0.93];
lab = @(ax, c) [];
ylab = @(s) ylabel(s, 'Interpreter', 'latex', 'FontSize', 18);

axA = nexttile(1, [2 5]); hold on;  yline(0, '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 1, 'HandleVisibility', 'off');  exs = arrayfun(@(a_) a_.ex, A);  m_ = abs(exs)/max(abs(exs));  cols = zeros(numel(A), 3);
for k = 1:numel(A)   % two hues (orange for a positive shift, blue for a negative one), lighter for a smaller shift
    if exs(k) > 0, c_ = [0.85 0.33 0.10]; else, c_ = [0.00 0.447 0.741]; end
    w_ = 0.6*(1 - m_(k));  cols(k,:) = c_*(1 - w_) + w_;
end
for k = 1:numel(A)
    plot(A(k).t, A(k).phi, '-', 'Color', cols(k,:), 'LineWidth', 2);
    plot([0 pA.T], [A(k).ex A(k).ex], ':', 'Color', cols(k,:), 'LineWidth', 1.5);
    text(pA.T + 0.15, A(k).ex, sprintf('$s=%.1f$', A(k).s), 'Interpreter', 'latex', 'Color', cols(k,:), 'FontSize', 13, 'Clipping', 'off');
end
xlabel('time $t$', 'Interpreter', 'latex', 'FontSize', 18);  ylab('shift $\phi(t)/\omega(0)$');
set(axA, 'FontSize', 14, 'XLim', [0 pA.T], 'Box', 'off');  

axB = nexttile(8, [1 5]); hold on;
plot(ef, slope*ef, 'k--', 'LineWidth', 1.3);
plot(ef, exB, '-', 'Color', grn, 'LineWidth', 2);
plot(ev, simB, 'o', 'Color', blue, 'MarkerSize', 7, 'LineWidth', 1.5);
xlabel('strength $\varepsilon$', 'Interpreter', 'latex', 'FontSize', 18);  ylab('final shift $\phi_\infty/\omega(0)$');
legend({'leading order in $\varepsilon$', 'linear theory', 'full model'}, 'Interpreter', 'latex', 'Location', 'northwest', 'Box', 'off', 'FontSize', 12);
set(axB, 'FontSize', 14, 'Box', 'off', 'YLim', [0 0.17]);  lab(axB, 'B');  title(axB, 'Heterogeneity strength', 'FontWeight', 'bold', 'FontName', 'Helvetica', 'FontSize', 16);

axC = nexttile(20, [1 5]); hold on;
yline(0, '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 1, 'HandleVisibility', 'off');
ccol = [0.85 0.33 0.10; 0.00 0.45 0.74; 0.47 0.67 0.19];
for c = [3 2 1]   % green first so the small blue curve is drawn over it
    plot(C(c).sg, C(c).ex, '-', 'Color', ccol(c,:), 'LineWidth', 2);
    plot(C(c).sv, C(c).sim, 'o', 'Color', ccol(c,:), 'MarkerSize', 5, 'LineWidth', 1.2);
end
hl = gobjects(1,3);  for c = 1:3, hl(c) = plot(nan, nan, '-', 'Color', ccol(c,:), 'LineWidth', 2); end
legend(hl, {'presynaptic $g(y)$', 'postsynaptic $g(x)$', 'distance-dependent $1-\cos(x-y)$'}, ...
       'Interpreter', 'latex', 'Location', 'south', 'Box', 'off', 'FontSize', 12);
xlabel('bump centroid $s$', 'Interpreter', 'latex', 'FontSize', 18);  ylab('final shift $\phi_\infty/\omega(0)$');
set(axC, 'FontSize', 14, 'XLim', [-pi pi], 'YLim', [-0.46 0.2], 'Box', 'off');  lab(axC, 'C');  title(axC, 'Bump position', 'FontWeight', 'bold', 'FontName', 'Helvetica', 'FontSize', 16);

title(axA, 'Bump centroid trajectories', 'FontWeight', 'bold', 'FontName', 'Helvetica', 'FontSize', 16);
set(findall(fig, 'Type', 'axes'), 'TickLabelInterpreter', 'latex');
scale_fonts(fig, 16, 1);
panel_letter(fig, axA, 'A', 16, 1, 0, 0.012);  panel_letter(fig, axB, 'B', 16, 1, 0, 0.012);  panel_letter(fig, axC, 'C', 16, 1, 0, 0.012);
exportgraphics(fig, 'fig5_exactshift.pdf', 'ContentType', 'image', 'Resolution', 300);
exportgraphics(fig, 'fig5_exactshift.png', 'Resolution', 160);
