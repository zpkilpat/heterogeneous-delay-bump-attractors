addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'));
% Small-eps check of Eq. (fourier_ss): presynaptic delay, where the cosine closure should be consistent.
g = @(u) 1 - cos(2*u);  f = @(x,y) g(y);
p = base_par(); p.f = f; abar = pi/2 - 0.5*asin(p.theta);  wrap = @(z) mod(z+pi,2*pi)-pi;
xq = linspace(-pi,pi,2001); xq(end) = [];
for e = [0.05 0.1]
    p.eps = e;  s = 1.0;
    ap = wrap(s+abar); am = wrap(s-abar);
    fh0 = @(y) mean(f(xq,y));
    K = fh0(ap) - fh0(am);                 % C = S = 0 for a presynaptic delay
    fo = e*K/2;                            % Eq. (fourier_ss) per unit omega(0)
    ex = exact_shift(p, s);
    fprintf('eps=%.2f presyn s=1: Fourier %+.5f  exact %+.5f  ratio %.3f\n', e, fo, ex, fo/ex);
end
