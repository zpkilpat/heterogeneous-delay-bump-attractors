addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'));
% FIG3_RUN  Fig. 3B,C: time courses of the width and position perturbations after a symmetric width
% perturbation of the bump: full model versus the reduced system of Section 3.4, Eq. (11).
%
% Output: fig3b_timecourses.pdf and fig3b_data.mat
%
% Notes
%  * The ring is discretised on N points. The control run with eps = 0 must keep phi = 0 up to
%    round-off (translation invariance); any residual is numerical and is subtracted below.
%  * A steep sigmoid (gain kappa) replaces the Heaviside function. For a hard threshold the bump
%    pins to the grid for drifts smaller than the grid spacing 2*pi/N.
%  * The drift is O(eps) times the initial width perturbation, so it is small; if you want a more
%    visible example increase eps or the initial amplitude A, at the cost of the reduction's accuracy.

clear; close all;

par.N = 256;   par.dt = 0.01;  par.T = 15;
par.theta = 0.5;  par.kappa = 40;
par.tau = 0;                         % zero hard delay (Section 3.4)
par.f = @(x, y) 1 - cos(x.*y);       % heterogeneity used in the Fourier comparison
abar0 = pi/2 - 0.5*asin(par.theta);  % half-width of the stationary (wide) bump
par.A = 2*sin(abar0) + 0.1;          % stationary amplitude plus a small width perturbation; the theory is
                                     % linear in omega(0), so a large perturbation (e.g. A = 2.6) leaves its range
par.s0 = 1.0;                        % initial centre of the bump
epsvals = [0, 0.3];

res = cell(1, 2);
for k = 1:2
    p = par;  p.eps = epsvals(k);
    res{k} = sim_hetdelay_ring(p);
    fprintf('eps = %.2f:  phi(T) = %+.5f,  omega(T) = %+.5f\n', p.eps, res{k}.phi(end), res{k}.om(end));
end

t     = res{2}.t;
om0   = res{2}.om(1);
phi   = res{2}.phi - res{1}.phi;     % subtract the eps = 0 control (numerical drift)
om    = res{2}.om;
pe    = par;  pe.eps = epsvals(2);
red   = reduced_hetdelay(pe, om0, t);
fprintf('omega(0) = %.4f\n', om0);
fprintf('drift per unit width perturbation phi_inf/omega(0): simulated %+.5f, reduced %+.5f, exact (Eq. exactshift) %+.5f\n', ...
        phi(end)/om0, red.phi_inf/om0, red.phi_inf_exact/om0);

% ---- figure ------------------------------------------------------------------------------
blue = [0 0.447 0.741];
figure('Position', [100 100 520 420]);
tmax = 6;  sel = t <= tmax;

subplot(2,1,1);
plot(t(sel), om(sel)/om0, '-', 'Color', blue, 'LineWidth', 2); hold on;
plot(t(sel), red.om(sel)/om0, 'k--', 'LineWidth', 1.5);
ylabel('$\omega(t)/\omega(0)$', 'Interpreter', 'latex', 'FontSize', 14);
legend({'full model', 'reduced system'}, 'Location', 'northeast', 'Box', 'off');
set(gca, 'FontSize', 12, 'XTickLabel', []);

subplot(2,1,2);
plot(t(sel), phi(sel)/om0, '-', 'Color', blue, 'LineWidth', 2); hold on;
plot(t(sel), red.phi(sel)/om0, 'k--', 'LineWidth', 1.5);
legend({'full model', 'reduced system'}, 'Location', 'southeast', 'Box', 'off');
xlabel('$t$', 'Interpreter', 'latex', 'FontSize', 14);
ylabel('$\phi(t)/\omega(0)$', 'Interpreter', 'latex', 'FontSize', 14);
set(gca, 'FontSize', 12);

exportgraphics(gcf, 'fig3b_timecourses.pdf', 'ContentType', 'vector');
save('fig3b_data.mat', 'par', 'epsvals', 't', 'phi', 'om', 'red', 'om0');
