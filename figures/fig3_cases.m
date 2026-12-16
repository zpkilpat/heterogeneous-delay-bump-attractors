addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'));
% FIG3_CASES  Data for Fig. 3B-D (about 6 min). Panel A is drawn in TikZ.
%  B, C  width relaxation and position drift for a small and a large initial width perturbation: full model against the
%        reduced system, each normalised by omega(0). The reduced system and the exact shift are linear in omega(0), so one
%        reduced curve serves both cases.
%  D     final shift against the initial width perturbation: full model, Eq. (6) and the nonlinear edge flow (Section 3.3).
%  Extra, not in the paper: space-time heat map of the effect of the delay (difference from the eps = 0 control), contraction case.
% Output: fig3_cases.mat, fig3_tikz_coords.txt (curves for the TikZ panels B and C), fig3e_sweep.pdf (panel D), fig3d_heat.pdf (extra)
clear; close all;
par = base_par();                         % eps = 0.3, f = 1 - cos(xy), theta = 0.5, kappa = 40, s0 = 1
abar = pi/2 - 0.5*asin(par.theta);
wrap = @(a) mod(a + pi, 2*pi) - pi;
omt = [0.01 0.15];                        % target initial width perturbations (small, large)
R = cell(1,2);  Cn = cell(1,2);
for k = 1:2
    p = par;  p.A = p.theta/cos(abar + omt(k));
    R{k} = sim_hetdelay_ring(p);  q = p;  q.eps = 0;  Cn{k} = sim_hetdelay_ring(q);
end
t = R{1}.t;  sel = t <= 6;  ts = t(sel);
red = reduced_hetdelay(par, R{1}.om(1), t);   % per unit omega(0) below
fid = fopen('fig3_tikz_coords.txt', 'w');
for k = 1:2
    om0 = R{k}.om(1);  out.om0(k) = om0;
    ph = wrap(R{k}.phi - Cn{k}.phi);
    out.om{k} = R{k}.om(sel)/om0;  out.phi{k} = ph(sel)/om0;
    fprintf('case %d: omega(0) = %.4f, final phi/omega(0) = %+.5f\n', k, om0, ph(end)/om0);
    for nm = {'om','phi'}
        v = out.(nm{1}){k};  fprintf(fid, '%s case %d\n', nm{1}, k);
        fprintf(fid, '(%.3f,%.4f) -- ', [ts(1:2:end); v(1:2:end)]);  fprintf(fid, '\n');
    end
end
out.red_om = red.om(sel)/R{1}.om(1);  out.red_phi = red.phi(sel)/R{1}.om(1);
out.red_inf = red.phi_inf/R{1}.om(1);  out.exact_inf = red.phi_inf_exact/R{1}.om(1);
fprintf(fid, 'red_om\n');  fprintf(fid, '(%.3f,%.4f) -- ', [ts(1:2:end); out.red_om(1:2:end)]);
fprintf(fid, '\nred_phi\n'); fprintf(fid, '(%.3f,%.4f) -- ', [ts(1:2:end); out.red_phi(1:2:end)]);
fprintf(fid, '\ninf %.5f %.5f\n', out.red_inf, out.exact_inf);  fclose(fid);
fprintf('reduced phi_inf/omega(0) = %+.5f, exact = %+.5f\n', out.red_inf, out.exact_inf);

% ---- D: effect of the delay, contraction case -----------------------------------------------
% Difference between the heterogeneous run and the eps = 0 control with the same initial condition (omega(0) = -0.2), which
% removes the large decaying amplitude and isolates what the delay does.
pD = par;  pD.T = 10;  pD.A = pD.theta/cos(abar - 0.2);
HD = sim_hetdelay_ring(pD);  qD = pD;  qD.eps = 0;  CD = sim_hetdelay_ring(qD);
x = HD.x;  selD = HD.t <= 8;  Dv = HD.U(:, selD) - CD.U(:, selD);
figure('Position', [100 100 640 380]);
imagesc(HD.t(selD), x, Dv);  axis xy;  hold on;  colormap(hot);  m = max(abs(Dv(:)));  clim([-m m]);
contour(HD.t(selD), x, HD.U(:, selD), [par.theta par.theta], 'c', 'LineWidth', 2);      % edges with the delay
contour(HD.t(selD), x, CD.U(:, selD), [par.theta par.theta], 'w--', 'LineWidth', 1.5);  % edges of the control
ylim([-1.2 3.2]);  xlabel('$t$', 'Interpreter', 'latex', 'FontSize', 18);  ylabel('$x$', 'Interpreter', 'latex', 'FontSize', 18);
cb = colorbar;  cb.Label.String = '$u-u_{\varepsilon=0}$';  cb.Label.Interpreter = 'latex';  cb.Label.FontSize = 16;  cb.FontSize = 13;
set(gca, 'FontSize', 14);
exportgraphics(gcf, 'fig3d_heat.pdf', 'ContentType', 'vector');

% ---- E: final shift against initial width perturbation ---------------------------------------
sw = [-0.2 -0.15 -0.1 -0.05 -0.02 0.02 0.05 0.1 0.15 0.2];
phs = zeros(size(sw));  oms = zeros(size(sw));
for k = 1:numel(sw)
    p = par;  p.T = 12;  p.A = p.theta/cos(abar + sw(k));
    H = sim_hetdelay_ring(p);  q = p;  q.eps = 0;  C = sim_hetdelay_ring(q);
    oms(k) = H.om(1);  phs(k) = wrap(H.phi(end) - C.phi(end));
    fprintf('sweep omega(0) = %+.3f  phi_inf = %+.5f\n', oms(k), phs(k));
end
save('fig3_cases.mat', 'out', 'oms', 'phs', 'sw');
fid = fopen('fig3_tikz_coords.txt', 'a');  fprintf(fid, 'sweep\n');  fprintf(fid, '%.4f %.5f\n', [oms; phs]);  fclose(fid);
% ---- D plot: nonlinear edge flow of Section 3.3 (centre s and half-width h) -------------------------------
tauf = @(x, y) par.eps*(1 - cos(x.*y));
oo = linspace(-0.22, 0.22, 45);  phn = zeros(size(oo));
for k = 1:numel(oo)
    z = [par.s0, abar + oo(k)];  dt = 0.05;
    for n = 1:round(60/dt)
        a1 = edgeflow(z, par.theta, tauf);  b = edgeflow(z + dt/2*a1, par.theta, tauf);
        c = edgeflow(z + dt/2*b, par.theta, tauf);  d = edgeflow(z + dt*c, par.theta, tauf);
        z = z + dt/6*(a1 + 2*b + 2*c + d);
    end
    phn(k) = z(1) - par.s0;
end
figure('Position', [100 100 520 380]);  hold on;
plot(oo, out.exact_inf*oo, '-', 'Color', [0.1 0.55 0.25], 'LineWidth', 2);
plot(oo, phn, '-', 'Color', [0.5 0.5 0.5], 'LineWidth', 2.4);
plot(oms, phs, 'o', 'Color', [0 0.447 0.741], 'MarkerFaceColor', [0 0.447 0.741], 'MarkerSize', 7);
xline(0, ':');  yline(0, ':');  xlabel('$\omega(0)$', 'Interpreter', 'latex', 'FontSize', 14);
ylabel('$\phi_\infty$', 'Interpreter', 'latex', 'FontSize', 14);  set(gca, 'FontSize', 12, 'TickLabelInterpreter', 'latex');
legend({'linear theory', 'nonlinear edge flow', 'full model'}, 'Location', 'northwest', 'Box', 'off', 'FontSize', 13, 'FontName', 'Helvetica');
exportgraphics(gcf, 'fig3e_sweep.pdf', 'ContentType', 'vector');

function d = edgeflow(z, TH, tau)
% Nonlinear edge flow, Eq. (7) of Section 3.3, for z = (s, h); w = cos.
s = z(1);  h = z(2);  g = 1/(1 - cos(2*h));
M = [1 + g*tau(s+h, s+h), -g*cos(2*h)*tau(s+h, s-h); -g*cos(2*h)*tau(s-h, s+h), 1 + g*tau(s-h, s-h)];
ad = M \ (g*(sin(2*h) - TH)*[1; -1]);
d = [(ad(1) + ad(2))/2, (ad(1) - ad(2))/2];
end
