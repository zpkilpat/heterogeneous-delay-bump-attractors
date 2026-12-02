function r = reduced_modes_shift(fdel, eps0, s0, theta, T)
% Reduced Fourier system (all modes, Eqs. fourier1-fouriern) at tau = 0: final shift per unit width perturbation.
N = 256; dt = 0.01; M = 16;  tau0 = 0;
x = -pi + 2*pi*(0:N-1)'/N;  abar = pi/2 - 0.5*asin(theta);
A = 2*sin(abar) + 0.1;  om0 = acos(theta/A) - abar;
u0 = A*cos(x - s0);
ns = (-M:M)';  Ms = numel(ns);
xq = linspace(-pi, pi, 2001);  xq(end) = [];
fhat = @(n, y) mean(fdel(xq, y).*exp(-1i*n*xq));
uh = zeros(Ms,1);  for k = 1:Ms, uh(k) = mean(u0.*exp(-1i*ns(k)*x)); end
nst = round(T/dt);
[am0, ap0] = ifaces(u0, x, theta);
ap = zeros(1, nst+2);  am = ap;  ap(1) = ap0;  am(1) = am0;
% stationary history for t <= 0: interfaces constant at the stationary edges
astat_p = s0 + abar;  astat_m = s0 - abar;
for k = 1:nst
    % tau = 0: interface equation with the *current* derivative (backward difference)
    wr = @(z) mod(z + pi, 2*pi) - pi;
    if k == 1, dap = 0; dam = 0; else, dap = wr(ap(k) - ap(k-1))/dt; dam = wr(am(k) - am(k-1))/dt; end
    apd = ap(k); amd = am(k);  qd = 0.5*mod(apd - amd, 2*pi);  pd = amd + qd;
    rhs = -uh;
    for m = 1:Ms
        n = ns(m);
        Ep = fhat(n-1, apd)*exp(-1i*apd) + fhat(n+1, apd)*exp(1i*apd);
        Em = fhat(n-1, amd)*exp(-1i*amd) + fhat(n+1, amd)*exp(1i*amd);
        rhs(m) = rhs(m) - 0.5*eps0*(Ep*dap - Em*dam);
        if n == 1,  rhs(m) = rhs(m) + sin(qd)*exp(-1i*pd); end
        if n == -1, rhs(m) = rhs(m) + sin(qd)*exp( 1i*pd); end
    end
    uh = uh + dt*rhs;
    ux = real(exp(1i*x*ns')*uh);  [amn, apn] = ifaces(ux, x, theta);  ap(k+1) = apn;  am(k+1) = amn;
end
r.shift = mod(am(nst+1) + 0.5*mod(ap(nst+1) - am(nst+1), 2*pi) - s0 + pi, 2*pi) - pi;  r.om0 = om0;  r.per = r.shift/om0;
end
function [am, ap] = ifaces(u, x, theta)
N = numel(u);  dx = x(2) - x(1);  [~, k] = max(u);
j = k;  while u(mod(j, N) + 1) > theta,  j = j + 1;  end
jr = mod(j-1, N) + 1;  jr1 = mod(j, N) + 1;  ap = x(jr) + (u(jr) - theta)/(u(jr) - u(jr1))*dx;
j = k;  while u(mod(j-2, N) + 1) > theta,  j = j - 1;  end
jl = mod(j-1, N) + 1;  jl1 = mod(j-2, N) + 1;  am = x(jl) - (u(jl) - theta)/(u(jl) - u(jl1))*dx;
end
