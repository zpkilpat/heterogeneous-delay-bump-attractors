% FIG_RATES  Not in the paper. Check figure: dominant nonzero decay rates of the characteristic equations of Section 5
% (frozen-delay analysis) against the threshold theta, for tau0 = 2, tau1 = tau0/(1+beta) = 1.
%  A  width modes: lambda = -1 + cot(a)^2 exp(-lambda tau), tau = tau0 (expansion), tau1 (contraction), mean delay tau2 (constant)
%  B  shift mode: (l+1-g0 e^{-l tau0})(l+1-g0 e^{-l tau1}) = g2^2 e^{-l(tau0+tau1)} (activity dependent) versus
%     l = -1 + e^{-l tau} (constant delay); band = constant delays between tau1 and tau0
tau0 = 2;  beta = 1;  tau1 = tau0/(1+beta);
th = unique([linspace(0.03, 0.9, 60), 0.1, 0.5]);
re_w = @(c, tau) -1 + wreal(c*tau*exp(tau))/tau;      % real width-mode root via Newton on W(x) e^W = x
rate = struct('exp', zeros(size(th)), 'con', zeros(size(th)), 'wconst', zeros(size(th)), 'sact', zeros(size(th)), 'sconst', zeros(size(th)), 'slo', zeros(size(th)), 'shi', zeros(size(th)));
for i = 1:numel(th)
    a = pi/2 - 0.5*asin(th(i));  w2 = cos(2*a);  g = 1/(1 - w2);  c = g*(1 + w2);  g0 = g;  g2 = g*w2;
    tau2 = (a/pi)*tau1 + (1 - a/pi)*tau0;
    rate.exp(i) = re_w(c, tau0);  rate.con(i) = re_w(c, tau1);  rate.wconst(i) = re_w(c, tau2);
    Fa = @(l) (l + 1 - g0*exp(-l*tau0)).*(l + 1 - g0*exp(-l*tau1)) - g2^2*exp(-l*(tau0 + tau1));
    rate.sact(i) = dominant(Fa);
    tc = linspace(tau1, tau0, 9);  rc = zeros(size(tc));
    for k = 1:numel(tc), rc(k) = dominant(@(l) l + 1 - exp(-l*tc(k))); end
    rate.slo(i) = min(rc);  rate.shi(i) = max(rc);
    rate.sconst(i) = dominant(@(l) l + 1 - exp(-l*tau2));
end
for t0 = [0.1 0.5]
    [~, j] = min(abs(th - t0));
    fprintf('theta=%.2f  exp %.3f con %.3f const %.3f | shift act %.3f const %.3f\n', th(j), rate.exp(j), rate.con(j), rate.wconst(j), rate.sact(j), rate.sconst(j));
end
blue = [0 0.447 0.741];  red = [0.85 0.33 0.10];
fig = figure('Position', [100 100 900 360]);  tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
lab = @(ax, s) text(ax, -0.2, 1.05, s, 'Units', 'normalized', 'FontSize', 22, 'FontName', 'Times');
ax1 = nexttile;  hold on;
plot(th, rate.exp, '-', 'Color', blue, 'LineWidth', 2);  plot(th, rate.con, '-', 'Color', red, 'LineWidth', 2);  plot(th, rate.wconst, 'k--', 'LineWidth', 1.6);
xlabel('threshold $\theta$', 'Interpreter', 'latex', 'FontSize', 15);  ylabel('width-mode decay rate $\mathrm{Re}\,\lambda$', 'Interpreter', 'latex', 'FontSize', 15);
legend({'expansion, activity-dependent', 'contraction, activity-dependent', 'constant delay'}, 'Location', 'northeast', 'Box', 'off', 'FontSize', 10);
set(ax1, 'FontSize', 12, 'Box', 'off', 'XLim', [0 0.9]);  lab(ax1, 'A');
ax2 = nexttile;  hold on;
fill([th fliplr(th)], [rate.slo fliplr(rate.shi)], [0.85 0.85 0.85], 'EdgeColor', 'none');
plot(th, rate.sconst, 'k--', 'LineWidth', 1.6);  plot(th, rate.sact, '-', 'Color', blue, 'LineWidth', 2);
xlabel('threshold $\theta$', 'Interpreter', 'latex', 'FontSize', 15);  ylabel('shift-mode decay rate $\mathrm{Re}\,\lambda$', 'Interpreter', 'latex', 'FontSize', 15);
legend({'constant delays between $\tau_1$ and $\tau_0$', 'constant delay $\tau_2$', 'activity-dependent'}, 'Interpreter', 'latex', 'Location', 'southeast', 'Box', 'off', 'FontSize', 10);
set(ax2, 'FontSize', 12, 'Box', 'off', 'XLim', [0 0.9]);  lab(ax2, 'B');
exportgraphics(fig, 'fig_rates.png', 'Resolution', 200);  exportgraphics(fig, 'fig_rates.pdf', 'ContentType', 'vector');
save('fig_rates_data.mat', 'th', 'rate', 'tau0', 'tau1');

function w = wreal(x)   % principal branch of the Lambert W function for x >= 0
w = log(1 + x);  for k = 1:60, w = w - (w.*exp(w) - x)./(exp(w).*(w + 1)); end
end
function r = dominant(F)  % largest real part among the nonzero roots of F(l) = 0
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
