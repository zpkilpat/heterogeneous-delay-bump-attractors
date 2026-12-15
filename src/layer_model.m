function out = layer_model(th, kind, tau0, beta, T, M, dt)
% Vectorised edge-layer model. Neuron e in the layer between the stationary and displaced edge has its own delay state.
a = pi/2 - 0.5*asin(th); w2 = cos(2*a); g = 1/(1-w2); tau1 = tau0/(1+beta);
n = round(T/dt);
switch kind, case 'exp', amp=[1 1]; case 'con', amp=[-1 -1]; case 'shift', amp=[1 -1]; end
psi = zeros(2,n+1); psi(:,1) = amp(:);
e = cell(1,2); tau = cell(1,2); de = zeros(1,2);
for k=1:2
  e{k} = ((1:M)-0.5)/M*amp(k); de(k) = abs(amp(k))/M;
  if amp(k)>0, tau{k} = tau0*ones(1,M); else, tau{k} = tau1*ones(1,M); end
end
zt = zeros(2,n+1);
for it=1:n
  t=(it-1)*dt;
  for k=1:2
    act = psi(k,it) > e{k};
    tau{k} = tau{k} + dt*(tau0 - tau{k}.*(1+beta*act));
    s = t - tau{k}; idx = min(max(round(s/dt)+1,1),it);
    seen = psi(k,idx) > e{k}; seen(s<0) = (e{k}(s<0) < 0);
    zt(k,it) = sum(seen - (e{k}<0))*de(k);
  end
  psi(:,it+1) = psi(:,it) + dt*(-psi(:,it) + g*[1 w2; w2 1]*zt(:,it));
end
out.t=(0:n)*dt; out.psi=psi; out.width=0.5*(psi(1,:)+psi(2,:)); out.shift=0.5*(psi(1,:)-psi(2,:));
end
