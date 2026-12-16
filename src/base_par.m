function par = base_par()
% Default parameters of the full-model simulations on the ring (Figs. 3 to 5).
par.N = 256;  par.dt = 0.01;  par.T = 12;
par.theta = 0.5;  par.kappa = 40;  par.tau = 0;  par.eps = 0.3;
par.f = @(x, y) 1 - cos(x.*y);
abar = pi/2 - 0.5*asin(par.theta);
par.A = 2*sin(abar) + 0.1;     % small width perturbation (omega(0) about 0.013)
par.s0 = 1.0;
end
