function [phi_per_om, lam] = exact_shift(par, s)
% EXACT_SHIFT  Final shift per unit width perturbation, Eq. (exactshift), for the delay
% tau(x,y) = par.tau + par.eps*par.f(x,y) and bump centre s (arguments wrapped onto the ring).
% Also returns the leading nonzero real root lam of the Evans function (relaxation rate).
abar = pi/2 - 0.5*asin(par.theta);
wrap = @(z) mod(z + pi, 2*pi) - pi;
w0 = 1;  w2 = cos(2*abar);  g = 1/(w0 - w2);
ap = wrap(s + abar);  am = wrap(s - abar);
t1 = par.tau + par.eps*par.f(ap, ap);  t2 = par.tau + par.eps*par.f(ap, am);
t3 = par.tau + par.eps*par.f(am, ap);  t4 = par.tau + par.eps*par.f(am, am);
phi_per_om = g*(w0*(t1 - t4) + w2*(t2 - t3)) / (2 + g*(w0*(t1 + t4) - w2*(t2 + t3)));
if nargout > 1
    E = @(l) (l + 1 - g*w0*exp(-l*t1)).*(l + 1 - g*w0*exp(-l*t4)) - g^2*w2^2*exp(-l*(t2 + t3));
    ls = linspace(-3, -0.05, 600);  v = E(ls);  k = find(v(1:end-1).*v(2:end) < 0, 1, 'last');
    if isempty(k), lam = NaN; else, lam = fzero(E, [ls(k) ls(k+1)]); end
end
end
