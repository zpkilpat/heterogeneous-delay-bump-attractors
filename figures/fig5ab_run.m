addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'));
% FIG5AB_RUN  Fourier-mode check (Fig. 5A,B): full model versus the reduced Fourier system, Eqs. (fourier1)-(fouriern).
% tau(x,y) = 5 + 0.1*(2 - cos(2(x-y))), u(x,t<=0) = 2cos(x) + cos(cosh(x)), Heaviside limit via a steep sigmoid in the full model.
tau0 = 5;  eps0 = 0.1;  theta = 0.1;  N = 256;  dt = 0.01;  T = 15;  M = 16;
fdel = @(x,y) 2 - cos(2*(x - y));
x = -pi + 2*pi*(0:N-1)'/N;
prof = @(x) 2*cos(x) + cos(cosh(x));
% ---------------- full model ----------------
par = struct('N',N,'dt',dt,'T',T,'kappa',300,'tau',tau0,'eps',eps0,'f',fdel,'s0',0,'A',1,'theta',theta,'prof',prof);
o = sim_hetdelay_ring(par);
Uf = o.U(:, 1:10:end);  tf = (0:size(Uf,2)-1)*10*dt;
Mf = abs(fft(Uf)/N);                                   % |u_hat(t,n)|, rows 1..N = n = 0..N-1
full.t = tf;  for n = 1:4, full.m(n,:) = Mf(n+1,:); end
% ---------------- reduced Fourier system ----------------
ns = (-M:M)';  Ms = numel(ns);
xq = linspace(-pi, pi, 4001);  xq(end) = [];
fhat = @(n, y) mean(fdel(xq, y).*exp(-1i*n*xq));        % (1/2pi) int f(x,y) e^{-inx} dx
u0 = prof(x);  uh = zeros(Ms,1);
for k = 1:Ms, uh(k) = mean(u0.*exp(-1i*ns(k)*x)); end
D = round(tau0/dt);  nst = round(T/dt);
[am0, ap0] = ifaces(u0, x, theta);
ap = ap0*ones(1, D+nst+1);  am = am0*ones(1, D+nst+1);  % histories of the two interfaces (index j <-> time (j-D-1)*dt)
UH = zeros(Ms, nst+1);  UH(:,1) = uh;
for k = 1:nst
    j = D + k;                                          % index of current time
    jd = j - D;                                         % index of delayed time t - tau
    apd = ap(jd);  amd = am(jd);
    dap = (ap(jd+1) - ap(max(jd-1,1)))/(2*dt);  dam = (am(jd+1) - am(max(jd-1,1)))/(2*dt);
    qd = 0.5*(apd - amd);  pd = 0.5*(apd + amd);
    rhs = -uh;
    for m = 1:Ms
        n = ns(m);
        Ep = fhat(n-1, apd)*exp(-1i*apd) + fhat(n+1, apd)*exp(1i*apd);
        Em = fhat(n-1, amd)*exp(-1i*amd) + fhat(n+1, amd)*exp(1i*amd);
        rhs(m) = rhs(m) - 0.5*eps0*(Ep*dap - Em*dam);
        if n == 1,  rhs(m) = rhs(m) + sin(qd)*exp(-1i*pd); end
        if n == -1, rhs(m) = rhs(m) + sin(qd)*exp( 1i*pd); end
    end
    uh = uh + dt*rhs;  UH(:,k+1) = uh;
    ux = real(exp(1i*x*ns')*uh);                        % reconstruct the profile and update the interfaces
    [amn, apn] = ifaces(ux, x, theta);
    ap(D+k+1) = apn;  am(D+k+1) = amn;
end
red.t = (0:nst)*dt;  for n = 1:4, red.m(n,:) = abs(UH(M+1+n,:)); end
save('fig5ab_data.mat', 'full', 'red', 'par');
fprintf('final |u1|: full %.4f reduced %.4f ; min |u1| full %.4f reduced %.4f\n', full.m(1,end), red.m(1,end), min(full.m(1,:)), min(red.m(1,:)));
for n = 2:4, fprintf('n=%d t=0: full %.4f red %.4f ; t=3: full %.4f red %.4f ; t=6: full %.4f red %.4f\n', n, full.m(n,1), red.m(n,1), full.m(n,find(full.t>=3,1)), red.m(n,find(red.t>=3,1)), full.m(n,find(full.t>=6,1)), red.m(n,find(red.t>=6,1))); end

function [am, ap] = ifaces(u, x, theta)
N = numel(u);  dx = x(2) - x(1);  [~, k] = max(u);
j = k;  while u(mod(j, N) + 1) > theta,  j = j + 1;  end
jr = mod(j-1, N) + 1;  jr1 = mod(j, N) + 1;  ap = x(jr) + (u(jr) - theta)/(u(jr) - u(jr1))*dx;
j = k;  while u(mod(j-2, N) + 1) > theta,  j = j - 1;  end
jl = mod(j-1, N) + 1;  jl1 = mod(j-2, N) + 1;  am = x(jl) - (u(jl) - theta)/(u(jl) - u(jl1))*dx;
end
