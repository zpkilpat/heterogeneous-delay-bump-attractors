addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'));
% Compare Eq. (fourier_ss) with the exact formula and the full model for presynaptic-only and postsynaptic-only delays.
par = base_par();  par.eps = 0.4;
abar = pi/2 - 0.5*asin(par.theta);  wrap = @(z) mod(z + pi, 2*pi) - pi;
xq = linspace(-pi, pi, 2001);  xq(end) = [];
g = @(u) 1 - cos(2*u);
cls = {@(x,y) g(y), @(x,y) g(x)};  names = {'presynaptic', 'postsynaptic'};
if ~isfile('p3_data.mat')
    error('check_fourier_formula:data', ['p3_data.mat is not included in this repository. It holds full-model simulations at the grid sv ', ...
        'for the presynaptic and postsynaptic delays (D{1}, D{2}, each with fields sv and sim), and this check cannot run without it.']);
end
load p3_data.mat   % D{1} pre, D{2} post, simulated at sv
for c = 1:2
    f = cls{c};  p = par;  p.f = f;
    fh0 = @(y) mean(f(xq, y));  fC = @(y) mean(f(xq, y).*cos(2*xq));  fS = @(y) -mean(f(xq, y).*sin(2*xq));
    for s = [0.5 1.0 -1.0]
        ap = wrap(s + abar); am = wrap(s - abar);
        br = fh0(ap) - fh0(am) - (1/sin(abar))*( fC(ap)*sin(2*s + abar) + fS(ap)*cos(2*s + abar) + fC(am)*sin(2*s - abar) + fS(am)*cos(2*s - abar) );
        fo = par.eps/(2*(1 + par.tau))*br;          % as plotted in Fig. 5, per unit omega(0)
        ex = exact_shift(p, s);
        [~, k] = min(abs(D{c}.sv - s));  sm = D{c}.sim(k);
        fprintf('%-12s s=%+.1f  Fourier %+.4f   exact %+.4f   full-model(near s=%.2f) %+.4f\n', names{c}, s, fo, ex, D{c}.sv(k), sm);
    end
end
