function out = heaviside_ring_delay(th, kind, tau0, beta, T, eps, N, dt, tauc)
% HEAVISIDE_RING_DELAY  Exact Heaviside ring model with an activity-dependent delay (Section 5), no smoothing of the gain.
%   u_t = -u + int cos(x-y) H(u(y,t-tau(y,t)) - th) dy,   tau_t = tau0 - tau (1 + beta H(u - th)).
%   The cosine kernel keeps u = a(t) cos x + b(t) sin x, so only a(t), b(t) and one delay per location are evolved.
%   Width and shift follow from R = sqrt(a^2+b^2):  half-width acos(th/R),  shift atan2(b,a).
%   Pass tauc (constant delay) as the ninth argument for the constant-delay control.
%   Inputs: th threshold, kind 'exp' (expansion), 'con' (contraction) or 'shift', tau0 and beta as in the delay equation,
%   T final time, eps size of the initial perturbation, N grid points, dt time step.
%   Output: out.t, out.width (half-width minus the stationary half-width), out.shift (position of the bump).
abar0 = pi/2 - 0.5*asin(th);  A0 = 2*sin(abar0);
y = -pi + 2*pi*((1:N)'-0.5)/N;  dy = 2*pi/N;  cy = cos(y);  sy = sin(y);
n = round(T/dt);  m0 = ceil(max(tau0, tau0/(1 + beta))/dt) + 2;
a = zeros(1, m0+n+1);  b = a;  a(1:m0) = A0;
switch kind
    case 'exp',   a(m0+1) = (1+eps)*A0;
    case 'con',   a(m0+1) = (1-eps)*A0;
    case 'shift', a(m0+1) = A0*cos(eps);  b(m0+1) = A0*sin(eps);
end
const = nargin >= 9;
if const, tau = tauc*ones(N,1); else, tau = tau0./(1 + beta*double(cy*A0 > th)); end
for i = m0+1:m0+n
    idx = i - round(tau/dt);
    Hd = (a(idx)'.*cy + b(idx)'.*sy) > th;
    a(i+1) = a(i) + dt*(-a(i) + dy*sum(cy.*Hd));
    b(i+1) = b(i) + dt*(-b(i) + dy*sum(sy.*Hd));
    if ~const
        act = (a(i+1)*cy + b(i+1)*sy) > th;
        tau = tau + dt*(tau0 - tau.*(1 + beta*act));
    end
end
aa = a(m0+1:end);  bb = b(m0+1:end);  R = sqrt(aa.^2 + bb.^2);
out.t = (0:n)*dt;  out.width = acos(th./R) - abar0;  out.shift = atan2(bb, aa);
end
