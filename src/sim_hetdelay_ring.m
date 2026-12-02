function out = sim_hetdelay_ring(par)
% SIM_HETDELAY_RING  Full neural field on the ring with a weakly heterogeneous delay.
%
%   u_t(x,t) = -u(x,t) + int_{-pi}^{pi} w(x-y) F( u(y, t - tau - eps f(x,y)) - theta ) dy,   w(x) = cos(x)
%
% F is a steep sigmoid with gain par.kappa that approximates the Heaviside function.
% A smooth F avoids the numerical pinning of the bump to the spatial grid that a hard
% threshold produces, which otherwise swamps the O(eps) drift we want to measure.
%
% Required fields of par:
%   N, dt, T            grid points, time step, final time
%   theta, kappa        threshold and gain of the firing rate
%   tau, eps, f         hard delay, heterogeneity strength, handle f(x,y)
%   A, s0               initial amplitude and centre of the cosine bump u(x,t<=0) = A cos(x - s0)
%
% Output:
%   out.t, out.phi, out.om   time, shift phi = (a+ + a-)/2 - s0, width change omega = (a+ - a-)/2 - abar
%   out.abar                 half-width of the stationary (wide) bump, abar = pi/2 - asin(theta)/2

N = par.N;  dt = par.dt;  nsteps = round(par.T/dt);
x  = -pi + 2*pi*(0:N-1)'/N;  dx = 2*pi/N;
[X, Y] = ndgrid(x, x);                         % X(i,j) = x_i (post), Y(i,j) = y_j (pre)
K  = cos(X - Y)*dx;                            % connectivity kernel times quadrature weight
Dsteps = round((par.tau + par.eps*par.f(X, Y))/dt);   % delay, in time steps, for every (x_i, y_j)
maxd = max(Dsteps(:));

sig = @(u) 1./(1 + exp(-par.kappa*(u - par.theta)));

U = zeros(N, maxd + nsteps + 1);               % solution history, one column per time step
S = U;                                         % firing rate F(u), stored to avoid recomputing
if isfield(par, 'prof'), prof = par.prof(x); else, prof = par.A*cos(x - par.s0); end
for k = 1:maxd+1
    U(:,k) = prof;  S(:,k) = sig(prof);        % constant history for t <= 0
end
J = repmat(1:N, N, 1);                         % J(i,j) = j, so S(j, n - D(i,j)) is the delayed rate at y_j
for n = maxd+1 : maxd+nsteps
    idx = sub2ind(size(S), J, n - Dsteps);
    I   = sum(K .* S(idx), 2);                 % integral term at every x_i
    U(:,n+1) = U(:,n) + dt*(-U(:,n) + I);      % forward Euler
    S(:,n+1) = sig(U(:,n+1));
end

abar = pi/2 - 0.5*asin(par.theta);
every = 10;                                    % record the interfaces every 'every' steps
nrec = floor(nsteps/every) + 1;
out.t = zeros(1,nrec);  out.phi = zeros(1,nrec);  out.om = zeros(1,nrec);
for r = 1:nrec
    n = maxd + 1 + (r-1)*every;
    [am, ap] = interfaces(U(:,n), x, par.theta);
    out.t(r)   = (r-1)*every*dt;
    wd = mod(ap - am, 2*pi);                           % width, valid across the seam at +-pi
    out.phi(r) = mod(am + 0.5*wd - par.s0 + pi, 2*pi) - pi;   % centre shift, wrapped onto the ring
    out.om(r)  = 0.5*wd - abar;
end
out.abar = abar;
out.U = U(:, maxd+1:end);  out.x = x;          % full solution, if wanted
end

function [am, ap] = interfaces(u, x, theta)
% Threshold crossings of the bump, with linear interpolation between grid points.
N = numel(u);  dx = x(2) - x(1);
[~, k] = max(u);
j = k;  while u(mod(j, N) + 1) > theta,  j = j + 1;  end     % walk right to the crossing
jr = mod(j-1, N) + 1;  jr1 = mod(j, N) + 1;
ap = x(jr) + (u(jr) - theta)/(u(jr) - u(jr1))*dx;
j = k;  while u(mod(j-2, N) + 1) > theta,  j = j - 1;  end   % walk left to the crossing
jl = mod(j-1, N) + 1;  jl1 = mod(j-2, N) + 1;
am = x(jl) - (u(jl) - theta)/(u(jl) - u(jl1))*dx;
end
