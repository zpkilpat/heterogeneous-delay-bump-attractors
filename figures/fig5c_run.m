addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'));
% RUN_FIG5  Final bump position as a function of the initial bump centre s: full model versus
% (i) the finite-difference reduction (Eq. amari_ss), (ii) the Fourier reduction (Eq. fourier_ss),
% and (iii) the exact edge-delay limit (Eq. exactshift). All curves are per unit initial width
% perturbation omega(0), so that the comparison does not depend on the size of the perturbation.
%
% Output: fig5_psicompare.pdf and fig5_data.mat. Takes a few minutes (2 simulations per value of s).
clear; close all;

par.N = 256;  par.dt = 0.01;  par.T = 12;
par.theta = 0.5;  par.kappa = 40;  par.tau = 0;  par.eps = 0.3;
par.f = @(x, y) 1 - cos(x.*y);
abar = pi/2 - 0.5*asin(par.theta);
par.A = 2*sin(abar) + 0.1;                 % small width perturbation
delta = acos(par.theta/par.A) - abar;      % initial width perturbation omega(0)
wrap  = @(z) mod(z + pi, 2*pi) - pi;
w0 = 1;  w2 = cos(2*abar);  g = 1/(w0 - w2);  e = par.eps;  tau = par.tau;

% ---- theory on a fine grid of s (arguments of f wrapped onto the ring) ---------------------
sg = linspace(-pi, pi, 721);
xq = linspace(-pi, pi, 2001);  xq(end) = [];            % quadrature nodes for the x-averages
fh0 = @(y) mean(par.f(xq, y));                          % \hat f(0, y)
fC  = @(y) mean(par.f(xq, y).*cos(2*xq));               % C(y)
fS  = @(y) -mean(par.f(xq, y).*sin(2*xq));              % S(y)
fd = zeros(size(sg)); ex = fd; fo = fd;
for k = 1:numel(sg)
    s = sg(k);  ap = wrap(s + abar);  am = wrap(s - abar);
    f1 = par.f(ap, ap);  f2 = par.f(ap, am);  f3 = par.f(am, ap);  f4 = par.f(am, am);
    B = w0*(f1 - f4) - w2*(-f2 + f3);   D = w0*(f1 + f4) - w2*(-f2 - f3);
    fd(k) = e*g*B/(2 - e*g*D);                                   % per unit omega(0)
    t1 = tau + e*f1; t2 = tau + e*f2; t3 = tau + e*f3; t4 = tau + e*f4;
    ex(k) = g*(w0*(t1 - t4) + w2*(t2 - t3)) / (2 + g*(w0*(t1 + t4) - w2*(t2 + t3)));
    br = fh0(ap) - fh0(am) - (1/sin(abar))*( fC(ap)*sin(2*s + abar) + fS(ap)*cos(2*s + abar) ...
                                              + fC(am)*sin(2*s - abar) + fS(am)*cos(2*s - abar) );
    fo(k) = e/(2*(1 + tau))*br;
end

% ---- full model ------------------------------------------------------------------------------
x = -pi + 2*pi*(0:par.N-1)'/par.N;
sv = linspace(-pi, pi, 25);  sv(end) = [];  sv = [sv, pi];
sim = zeros(size(sv));
for k = 1:numel(sv)
    ph = zeros(1, 2);  ee = [0, par.eps];
    for m = 1:2
        p = par;  p.eps = ee(m);  p.s0 = sv(k);
        o = sim_hetdelay_ring(p);
        U = o.U(:, end);
        c = atan2(sum(U.*sin(x)), sum(U.*cos(x)));
        ph(m) = wrap(c - sv(k));
    end
    sim(k) = wrap(ph(2) - ph(1))/delta;
    fprintf('s = %+.3f   drift/omega(0) = %+.5f\n', sv(k), sim(k));
end
save('fig5_data.mat', 'par', 'delta', 'sg', 'fd', 'fo', 'ex', 'sv', 'sim');

% ---- figure ------------------------------------------------------------------------------------
figure('Position', [100 100 560 420]);
plot(sg, fd, 'r-', 'LineWidth', 1.5); hold on;
plot(sg, fo, 'b-', 'LineWidth', 1.5);
plot(sg, ex, '-', 'Color', [0.10 0.55 0.25], 'LineWidth', 1.8);
plot(sv, sim, 'ko', 'MarkerSize', 7);
xlabel('$s$', 'Interpreter', 'latex', 'FontSize', 16);
ylabel('$\phi_\infty(s)/\omega(0)$', 'Interpreter', 'latex', 'FontSize', 16);
legend({'Finite difference', 'Fourier', 'Exact (four edge delays)', 'Full-model simulation'}, ...
       'Location', 'northwest', 'Box', 'off', 'FontSize', 11);
set(gca, 'FontSize', 13, 'XLim', [-pi pi]);
exportgraphics(gcf, 'fig5_psicompare.pdf', 'ContentType', 'vector');
