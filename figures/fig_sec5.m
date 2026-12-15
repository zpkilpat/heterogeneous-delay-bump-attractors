addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'));
% FIG_SEC5  Section 5: stability of a bump with an activity-dependent delay (tau0 = 2, tau1 = 1, beta = 1).
%  A  width-mode decay rates of the frozen-delay characteristic equations against theta
%  B  shift-mode decay rates, with the band swept by constant delays between tau1 and tau0
%  C,D  theta = 0.1:  width relaxation (|omega| e^t / |omega(0)|) and shift relaxation phi(t)/phi(0)
%  E,F  theta = 0.5:  the same
%  Simulations are of the exact Heaviside ring (src/heaviside_ring_delay.m, no smoothing of the gain, eps = 0.1). The dotted curves are
%  the edge-layer model (src/layer_model.m). The constant-delay control uses the mean delay tau2.
tau0 = 2;  beta = 1;  tau1 = tau0/(1+beta);  blue = [0 0.447 0.741];  red = [0.85 0.33 0.10];  dt = 0.01;
% ---------------- rates (frozen-delay characteristic equations)
th = unique([linspace(0.03, 0.9, 60), 0.1, 0.5]);
re_w = @(c, tau) -1 + wreal(c*tau*exp(tau))/tau;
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
% ---------------- simulations and closures at theta = 0.1 and 0.5
TH = [0.1 0.5];  TW = 8;  TS = 12;
D = cell(1, 2);
for q = 1:2
    t0 = TH(q);  a = pi/2 - 0.5*asin(t0);  w2 = cos(2*a);  g = 1/(1 - w2);  tau2 = (a/pi)*tau1 + (1 - a/pi)*tau0;
    NN = 2^15;  eps0 = 0.1;  d = struct();
    for kind = {'exp','con'}
        d.(kind{1}) = heaviside_ring_delay(t0, kind{1}, tau0, beta, TW, eps0, NN, dt);
        d.([kind{1} '_layer']) = layer_model(t0, kind{1}, tau0, beta, TW, 2000, 0.005);
    end
    d.sa = heaviside_ring_delay(t0, 'shift', tau0, beta, TS, eps0, NN, dt);
    d.sc = heaviside_ring_delay(t0, 'shift', tau0, beta, TS, eps0, NN, dt, tau2);
    d.sh_layer = layer_model(t0, 'shift', tau0, beta, TS, 2000, 0.005);
    % constant-delay control: psi' = -psi + g(w0+w2) psi(t - tau2), history zero
    n = round(TW/dt);  c = g*(1 + w2);  d2 = round(tau2/dt);  v = zeros(1, n+1);  v(1) = 1;
    for i = 1:n, f = -v(i); if i > d2, f = f + c*v(i-d2); end, v(i+1) = v(i) + dt*f; end
    d.wconst = v;  d.tw = (0:n)*dt;
    D{q} = d;
end
save('fig_sec5_data.mat', 'rate', 'th', 'D', 'TH');
% ---------------- figure
fig = figure('Position', [100 100 900 1000]);  tiledlayout(3, 2, 'TileSpacing', 'compact', 'Padding', 'loose');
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
legend({'constant delays between $\tau_1$ and $\tau_0$', 'constant delay $\tau_2$', 'activity-dependent'}, 'Interpreter', 'latex', 'Location', 'southeast', 'Box', 'on', 'Color', 'w', 'EdgeColor', 'none', 'FontSize', 10);
set(ax2, 'FontSize', 12, 'Box', 'off', 'XLim', [0 0.9]);  lab(ax2, 'B');
L = 'CDEF';
for q = 1:2
    d = D{q};
    axw = nexttile;  hold on;
    e = d.exp;  c_ = d.con;
    plot(e.t, abs(e.width)./abs(e.width(1)), '-', 'Color', blue, 'LineWidth', 2.2);
    plot(c_.t, abs(c_.width)./abs(c_.width(1)), '-', 'Color', red, 'LineWidth', 2.2);
    plot(d.tw, abs(d.wconst), 'k--', 'LineWidth', 1.6);
    plot(d.exp_layer.t, abs(d.exp_layer.width)/abs(d.exp_layer.width(1)), ':', 'Color', 'k', 'LineWidth', 1.8);
    plot(d.con_layer.t, abs(d.con_layer.width)/abs(d.con_layer.width(1)), ':', 'Color', 'k', 'LineWidth', 1.8, 'HandleVisibility', 'off');
    xline(1, ':', 'Color', [.6 .6 .6], 'HandleVisibility', 'off');  xline(2, ':', 'Color', [.6 .6 .6], 'HandleVisibility', 'off');
    xlabel('$t$', 'Interpreter', 'latex', 'FontSize', 15);  ylabel('$|\omega(t)|/|\omega(0)|$', 'Interpreter', 'latex', 'FontSize', 15);
    if q == 2, legend({'expansion', 'contraction', 'constant delay', 'edge-layer model'}, 'Location', 'southwest', 'Box', 'off', 'FontSize', 10); end
    set(axw, 'FontSize', 12, 'XLim', [0 6], 'YLim', [2e-3 1.5], 'YScale', 'log', 'Box', 'off');  lab(axw, L(2*q-1));
    axs = nexttile;  hold on;
    plot(d.sa.t, d.sa.shift/d.sa.shift(1), '-', 'Color', blue, 'LineWidth', 2.2);
    plot(d.sc.t, d.sc.shift/d.sc.shift(1), 'k--', 'LineWidth', 1.6);
    plot(d.sh_layer.t, d.sh_layer.shift/d.sh_layer.shift(1), ':', 'Color', 'k', 'LineWidth', 1.8);
    xline(1, ':', 'Color', [.6 .6 .6], 'HandleVisibility', 'off');  xline(2, ':', 'Color', [.6 .6 .6], 'HandleVisibility', 'off');
    xlabel('$t$', 'Interpreter', 'latex', 'FontSize', 15);  ylabel('$\phi(t)/\phi(0)$', 'Interpreter', 'latex', 'FontSize', 15);
    if q == 1, legend({'activity-dependent', 'constant delay', 'edge-layer model'}, 'Location', 'northeast', 'Box', 'off', 'FontSize', 10); end
    set(axs, 'FontSize', 12, 'XLim', [0 TS], 'Box', 'off');  lab(axs, L(2*q));
end
exportgraphics(fig, 'fig_sec5.png', 'Resolution', 150);  exportgraphics(fig, 'fig_sec5.pdf', 'ContentType', 'image', 'Resolution', 300);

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
