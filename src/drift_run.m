function r = drift_run(par, ctrl)
% DRIFT_RUN  Full-model drift after a width perturbation, with the eps = 0 control subtracted.
% ctrl (optional) is a precomputed control run (same s0, tau, A, N, dt, T).
p0 = par;  p0.eps = 0;
if nargin < 2 || isempty(ctrl), ctrl = sim_hetdelay_ring(p0); end
h = sim_hetdelay_ring(par);
r.t = h.t;  r.om = h.om;  r.om0 = h.om(1);
r.phi = h.phi - ctrl.phi;
r.phi_inf = r.phi(end);
r.phi_per_om = r.phi(end)/r.om0;
r.ctrl = ctrl;
end
