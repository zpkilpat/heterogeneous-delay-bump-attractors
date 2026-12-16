% CHECK_EDGEFLOW_LONG_DELAYS  Final shift of the full model, the nonlinear edge flow of Section 3.3 and the linear result
% (Eq. 6) for long delays tau = eps(1 - cos(xy)), eps = 1, 2, 3, over a range of initial width perturbations.
% Not a figure. A few minutes (36 full-model runs); the three values of eps can be run in parallel by setting eps_in first.
% For eps = 3 and omega(0) = +0.2 the edge flow breaks down (the 2x2 system becomes nearly singular); see Section 3.3.
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'));
if ~exist('eps_in', 'var'), eps_in = [1 2 3]; end
for eps_run = eps_in
par = base_par(); par.eps = eps_run; par.T = 40;
abar = pi/2 - 0.5*asin(par.theta);
tauf = @(x,y) par.eps*(1-cos(x.*y));
ex = exact_shift(par, par.s0);
sw = [-0.2 -0.1 -0.05 0.05 0.1 0.2];
for k = 1:numel(sw)
  p = par; p.A = p.theta/cos(abar+sw(k)); H = sim_hetdelay_ring(p); q = p; q.eps = 0; C = sim_hetdelay_ring(q);
  full = mod(H.phi(end)-C.phi(end)+pi,2*pi)-pi;
  z = [par.s0 abar+H.om(1)]; dt = 0.05;
  for n = 1:round(80/dt)
    a1=ef(z,par.theta,tauf); b=ef(z+dt/2*a1,par.theta,tauf); c=ef(z+dt/2*b,par.theta,tauf); d=ef(z+dt*c,par.theta,tauf); z=z+dt/6*(a1+2*b+2*c+d);
  end
  fprintf('RES eps=%.1f om0=%+.3f  full=%+.5f  edgeflow=%+.5f  linear=%+.5f\n', eps_run, H.om(1), full, z(1)-par.s0, ex*H.om(1));
end
end

function d = ef(z,TH,tau)
  s=z(1);h=z(2);g=1/(1-cos(2*h));
  M=[1+g*tau(s+h,s+h), -g*cos(2*h)*tau(s+h,s-h); -g*cos(2*h)*tau(s-h,s+h), 1+g*tau(s-h,s-h)];
  ad=M\(g*(sin(2*h)-TH)*[1;-1]); d=[(ad(1)+ad(2))/2,(ad(1)-ad(2))/2];
end
