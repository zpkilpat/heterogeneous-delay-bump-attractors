function red = reduced_hetdelay(par, om0, t)
% REDUCED_HETDELAY  Zero-hard-delay reduction (Eq. 11) for the cosine kernel.
%
%   phi' = -eps*g^2*w(2a)*[ w(0)(f1-f4) - w(2a)(-f2+f3) ] * omega
%   omega' = g*w(2a)*( 2 - eps*g*[ w(0)(f1+f4) - w(2a)(-f2-f3) ] ) * omega
%
% with g = 1/(w(0)-w(2a)) and f1..f4 the heterogeneity at the corners (s +/- a, s +/- a).
% The equation for omega closes on its own, so the system is solved in closed form:
%   omega(t) = om0*exp(lambda*t),   phi(t) = (m/lambda)*(omega(t) - om0).
%
% Inputs: par (as for sim_hetdelay_ring), om0 = initial width perturbation, t = time vector.

a  = pi/2 - 0.5*asin(par.theta);   s = par.s0;
w0 = 1;  w2 = cos(2*a);  g = 1/(w0 - w2);
f1 = par.f(s+a, s+a);  f2 = par.f(s+a, s-a);
f3 = par.f(s-a, s+a);  f4 = par.f(s-a, s-a);
B = w0*(f1 - f4) - w2*(-f2 + f3);
D = w0*(f1 + f4) - w2*(-f2 - f3);
m      = -par.eps*g^2*w2*B;
lambda = g*w2*(2 - par.eps*g*D);

red.om      = om0*exp(lambda*t);
red.phi     = (m/lambda)*(red.om - om0);
red.phi_inf = -(m/lambda)*om0;
red.lambda  = lambda;

% Exact final shift from the linearisation with the four edge delays tau_ij = tau + eps*f_ij
% (Eq. 6); f1..f4 correspond to (++, +-, -+, --). om0 is the initial width perturbation.
t1 = par.tau + par.eps*f1;  t2 = par.tau + par.eps*f2;
t3 = par.tau + par.eps*f3;  t4 = par.tau + par.eps*f4;
red.phi_inf_exact = om0*g*( w0*(t1 - t4) + w2*(t2 - t3) ) / ( 2 + g*( w0*(t1 + t4) - w2*(t2 + t3) ) );
end
