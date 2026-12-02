addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'));
% FIG_PLANE  (phi, omega) plane for a periodic presynaptic delay heterogeneity f(y) = 1 - cos(2y), tau = 0, eps = 1.
%  A  full-model trajectories phi(t) vs omega(t) from several bump positions s, for a contraction (omega<0) and an expansion (omega>0)
%  B  landing shift phi_inf(s, omega(0)) from Eq. (exactshift) as a heat map, with full-model landing points on top
par = base_par();  par.eps = 0.5;  par.tau = 0;  par.f = @(x,y) 1 - cos(2*y);  par.T = 12;
abar = pi/2 - 0.5*asin(par.theta);  wrap = @(z) mod(z+pi,2*pi)-pi;
Aof = @(om) par.theta./cos(abar + om);                       % initial amplitude that gives width perturbation om
cfun = @(s) arrayfun(@(ss) exact_shift(par, ss), s);        % phi_inf per unit omega(0)
oms = [-0.05 0.05];  sA = [-0.785 -0.3 0.3 0.785 1.2 1.571];
cols = [0.00 0.45 0.74; 0.30 0.75 0.93; 0.93 0.69 0.13; 0.85 0.33 0.10; 0.47 0.67 0.19; 0.49 0.18 0.56];
fig = figure('Position', [100 100 1000 420]);  tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
lab = @(ax, c) text(ax, -0.2, 1.05, c, 'Units', 'normalized', 'FontSize', 22, 'FontName', 'Times');
axA = nexttile; hold on;
for i = 1:numel(sA)
    for om = oms
        p = par;  p.s0 = sA(i);  p.A = Aof(om);  r = drift_run(p);
        plot(r.phi, r.om, '-', 'Color', cols(i,:), 'LineWidth', 1.8);
        plot(r.phi(1), r.om(1), 'o', 'Color', cols(i,:), 'MarkerFaceColor', cols(i,:), 'MarkerSize', 5);
        ex = exact_shift(par, sA(i));  plot(ex*r.om0, 0, 'k+', 'MarkerSize', 8);
    end
end
xline(0, 'k:');  yline(0, 'k-', 'LineWidth', 0.8);
xlabel('shift $\phi$', 'Interpreter', 'latex', 'FontSize', 15);  ylabel('width perturbation $\omega$', 'Interpreter', 'latex', 'FontSize', 15);
set(axA, 'FontSize', 12, 'Box', 'off');  lab(axA, 'A');
axB = nexttile; hold on;
sg = linspace(-pi, pi, 400);  og = linspace(-0.06, 0.06, 121);  c = cfun(sg);
imagesc(axB, sg, og, og'*c);  set(axB, 'YDir', 'normal');
lim = max(abs(og'*c), [], 'all');  clim(axB, [-lim lim]);
colormap(axB, [linspace(0.15,1,128)' linspace(0.35,1,128)' ones(128,1); ones(128,1) linspace(1,0.3,128)' linspace(1,0.15,128)']);
cb = colorbar(axB);  cb.Label.String = 'final shift $\phi_\infty$';  cb.Label.Interpreter = 'latex';  cb.Label.FontSize = 14;
% full-model landing points
sv = linspace(-pi, pi, 13);  sv(end) = [];  omv = [-0.05 -0.025 0.025 0.05];
ctrl = cell(size(sv));  for k = 1:numel(sv), q = par; q.s0 = sv(k); q.eps = 0; ctrl{k} = sim_hetdelay_ring(q); end
xs = []; ys = []; vs = [];
for k = 1:numel(sv)
    for om = omv
        q = par;  q.s0 = sv(k);  q.A = Aof(om);  r = drift_run(q, ctrl{k});
        xs(end+1) = sv(k);  ys(end+1) = r.om0;  vs(end+1) = r.phi_inf;
    end
end
scatter(axB, xs, ys, 70, vs, 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.8);
% zeros of the displacement coefficient, and their direction for expansions (omega>0): attract where c' < 0
zs = sg(find(c(1:end-1).*c(2:end) < 0));
for z = zs, xline(axB, z, 'k--', 'LineWidth', 0.8); end
xlabel('bump position $s$', 'Interpreter', 'latex', 'FontSize', 15);  ylabel('initial width perturbation $\omega(0)$', 'Interpreter', 'latex', 'FontSize', 15);
set(axB, 'FontSize', 12, 'XLim', [-pi pi], 'YLim', [-0.06 0.06], 'Box', 'on');  lab(axB, 'B');
exportgraphics(fig, 'fig_plane.png', 'Resolution', 260);  exportgraphics(fig, 'fig_plane.pdf', 'ContentType', 'image', 'Resolution', 300);
save('fig_plane_data.mat', 'sg', 'c', 'zs', 'xs', 'ys', 'vs');
pred = arrayfun(@(a,b) exact_shift(par,a)*b, xs, ys);
fprintf('sim/linear-theory ratio: median %.2f, range [%.2f %.2f] (|pred|>0.002)\n', median(vs(abs(pred)>0.002)./pred(abs(pred)>0.002)), min(vs(abs(pred)>0.002)./pred(abs(pred)>0.002)), max(vs(abs(pred)>0.002)./pred(abs(pred)>0.002)));
fprintf('zeros of c(s): '); fprintf('%.3f ', zs); fprintf('\n');
