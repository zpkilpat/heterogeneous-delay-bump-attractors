function out = sim_evolving_delay(par)
% SIM_EVOLVING_DELAY  Ring neural field with an activity-dependent delay (Section 5), or a constant-delay control.
%   u_t(x,t) = -u + int w(x-y) F(u(y, t - tau(y,t)) - theta) dy,   w = cos
%   tau_t(x,t) = tau0 - tau (1 + beta F(u(x,t) - theta))                     (par.mode = 'act')
%   tau = par.tauc constant                                                   (par.mode = 'const')
% The history for t <= 0 is the stationary bump; at t = 0 the bump is perturbed.
% par: N, dt, T, theta, kappa, tau0, beta, tauc, mode, kind ('exp','con','shift'), eps
N = par.N;  dt = par.dt;  nsteps = round(par.T/dt);
x = -pi + 2*pi*(0:N-1)'/N;  dx = 2*pi/N;
K = cos(x - x')*dx;
sig = @(v) 1./(1 + exp(-par.kappa*v));
abar0 = pi/2 - 0.5*asin(par.theta);
% stationary profile of the smooth-gain model: u = K*F(u - theta)
Ust = 2*sin(abar0)*cos(x);
for it = 1:4000, Ust = 0.5*Ust + 0.5*(K*sig(Ust - par.theta)); end
[am0, ap0] = interfaces(Ust, x, par.theta);
switch par.kind
    case 'exp',   u0 = (1 + par.eps)*Ust;
    case 'con',   u0 = (1 - par.eps)*Ust;
    case 'shift'
        k = [0:N/2-1, -N/2:-1]';  u0 = real(ifft(fft(Ust).*exp(-1i*k*par.eps)));
end
if strcmp(par.mode, 'act'), tau = par.tau0./(1 + par.beta*sig(Ust - par.theta));
else, tau = par.tauc*ones(N,1); end
maxd = ceil(par.tau0/dt) + 2;
U = zeros(N, maxd + nsteps + 1);  S = U;
for k = 1:maxd, U(:,k) = Ust;  S(:,k) = sig(Ust - par.theta); end
U(:,maxd+1) = u0;  S(:,maxd+1) = sig(u0 - par.theta);
rows = (1:N)';
for n = maxd+1 : maxd+nsteps
    idx = n - round(tau/dt);
    Sd = S(sub2ind(size(S), rows, idx));
    U(:,n+1) = U(:,n) + dt*(-U(:,n) + K*Sd);
    S(:,n+1) = sig(U(:,n+1) - par.theta);
    if strcmp(par.mode, 'act'), tau = tau + dt*(par.tau0 - tau.*(1 + par.beta*S(:,n))); end
end
every = 5;  nrec = floor(nsteps/every) + 1;
out.t = zeros(1,nrec); out.om = out.t; out.phi = out.t; out.nrm = out.t;
for r = 1:nrec
    n = maxd + 1 + (r-1)*every;
    [am, ap] = interfaces(U(:,n), x, par.theta);
    out.t(r) = (r-1)*every*dt;
    out.om(r) = 0.5*(ap - am) - 0.5*(ap0 - am0);
    out.phi(r) = 0.5*(ap + am) - 0.5*(ap0 + am0);
    out.nrm(r) = sqrt(mean((U(:,n) - Ust).^2));
end
out.a = 0.5*(ap0 - am0);
end

function [am, ap] = interfaces(u, x, theta)
N = numel(u);  dx = x(2) - x(1);
[~, k] = max(u);
j = k;  while u(mod(j, N) + 1) > theta,  j = j + 1;  end
jr = mod(j-1, N) + 1;  jr1 = mod(j, N) + 1;
ap = x(jr) + (u(jr) - theta)/(u(jr) - u(jr1))*dx;
j = k;  while u(mod(j-2, N) + 1) > theta,  j = j - 1;  end
jl = mod(j-1, N) + 1;  jl1 = mod(j-2, N) + 1;
am = x(jl) - (u(jl) - theta)/(u(jl) - u(jl1))*dx;
end
