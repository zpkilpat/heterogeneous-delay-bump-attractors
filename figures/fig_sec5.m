addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'));
% FIG_SEC5  Section 5: activity-dependent delay versus constant-delay control (Table 1 parameters: tau0 = 2, tau1 = 1, theta = 0.1).
%  A  width perturbations (expansion and contraction): |omega(t)|/|omega(0)|, semilog
%  B  shift perturbation: phi(t)/phi(0)
base = struct('N',256,'dt',0.01,'T',14,'theta',0.1,'kappa',40,'tau0',2,'beta',1,'eps',0.03);
a = pi/2 - 0.5*asin(base.theta);  base.tauc = (a/pi)*base.tau0/(1+base.beta) + (1-a/pi)*base.tau0;
blue = [0 0.447 0.741];  red = [0.85 0.33 0.10];
R = struct();
for kind = {'exp','con','shift'}
    for mode = {'act','const'}
        p = base;  p.kind = kind{1};  p.mode = mode{1};  R.(kind{1}).(mode{1}) = sim_evolving_delay(p);
    end
end
save('fig_sec5_data.mat', 'R', 'base');
fig = figure('Position', [100 100 900 360]);  tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
lab = @(ax, c) text(ax, -0.2, 1.05, c, 'Units', 'normalized', 'FontSize', 22, 'FontName', 'Times');
ax1 = nexttile; hold on;
e = R.exp;  c = R.con;
semilogy(e.act.t, abs(e.act.om)/abs(e.act.om(1)), '-', 'Color', blue, 'LineWidth', 2.2);  set(gca, 'YScale', 'log'); hold on;
xline(1, ':', 'Color', [.6 .6 .6]);  xline(2, ':', 'Color', [.6 .6 .6]);
xlabel('$t$', 'Interpreter', 'latex', 'FontSize', 15);  ylabel('$|\omega(t)|/|\omega(0)|$', 'Interpreter', 'latex', 'FontSize', 15);
legend({'all four cases'}, 'Location', 'northeast', 'Box', 'off', 'FontSize', 10);
set(ax1, 'FontSize', 12, 'XLim', [0 10], 'YLim', [1e-5 2], 'Box', 'off');  lab(ax1, 'A');
ax2 = nexttile; hold on;
s = R.shift;
plot(s.act.t, s.act.phi/s.act.phi(1), '-', 'Color', blue, 'LineWidth', 2.2);
plot(s.const.t, s.const.phi/s.const.phi(1), 'k--', 'LineWidth', 1.6);
xline(1, ':', 'Color', [.6 .6 .6]);  xline(2, ':', 'Color', [.6 .6 .6]);
xlabel('$t$', 'Interpreter', 'latex', 'FontSize', 15);  ylabel('$\phi(t)/\phi(0)$', 'Interpreter', 'latex', 'FontSize', 15);
legend({'activity-dependent', 'constant delay'}, 'Location', 'northeast', 'Box', 'off', 'FontSize', 10);
set(ax2, 'FontSize', 12, 'XLim', [0 14], 'Box', 'off');  lab(ax2, 'B');
exportgraphics(fig, 'fig_sec5.png', 'Resolution', 150);  exportgraphics(fig, 'fig_sec5.pdf', 'ContentType', 'image', 'Resolution', 300);
