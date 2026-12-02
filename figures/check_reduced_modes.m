addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'));
g = @(u) 1 - cos(2*u);
cls = {@(x,y) g(y), @(x,y) g(x)};  names = {'presyn', 'postsyn'};
p = base_par();  p.eps = 0.4;
for c = 1:2
    p.f = cls{c};
    for s = [1.0]
        r0 = reduced_modes_shift(cls{c}, 0, s, 0.5, 12);          % eps=0 control (numerical drift)
        r  = reduced_modes_shift(cls{c}, 0.4, s, 0.5, 12);
        per = (r.shift - r0.shift)/r.om0;
        fprintf('%s s=%.1f: reduced all-mode system %+.4f ; exact %+.4f\n', names{c}, s, per, exact_shift(p, s));
    end
end
