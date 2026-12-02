addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'));
base = struct('N',256,'dt',0.01,'T',8,'kappa',40,'tau0',2,'eps',0.03,'beta',1,'theta',0.1);
cfg = {struct('theta',0.1,'beta',1,'eps',0.03), struct('theta',0.5,'beta',1,'eps',0.03), struct('theta',0.5,'beta',3,'eps',0.03), struct('theta',0.5,'beta',1,'eps',0.2)};
wins = [0.3 0.9; 1.2 1.9; 2.4 4];
for c = 1:numel(cfg)
  for kind = {'exp','con'}
    for mode = {'act','const'}
      p = base; f = fieldnames(cfg{c}); for i=1:numel(f), p.(f{i}) = cfg{c}.(f{i}); end
      a = pi/2 - 0.5*asin(p.theta);
      p.tauc = (a/pi)*p.tau0/(1+p.beta) + (1-a/pi)*p.tau0;  p.kind = kind{1};  p.mode = mode{1};
      o = sim_evolving_delay(p);
      r = zeros(1,3);
      for w = 1:3
        s = o.t>=wins(w,1) & o.t<=wins(w,2) & abs(o.om)>1e-9;
        co = polyfit(o.t(s), log(abs(o.om(s))), 1); r(w) = co(1);
      end
      fprintf('theta=%.1f beta=%d eps=%.2f %s %-5s rates %.3f %.3f %.3f\n', p.theta,p.beta,p.eps,kind{1},mode{1},r);
    end
  end
end
