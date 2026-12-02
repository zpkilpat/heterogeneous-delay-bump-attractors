addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'));
% RUN_MODES_FIG5C  All-mode reduced Fourier system, final shift per unit omega(0), for the Fig. 5C setting (chunked).
% usage: matlab -batch "chunk=3; run_modes_fig5c"   (chunk = 1..12)
load('fig5_data.mat', 'sv');  % produced by fig5c_run.m
f = @(x, y) 1 - cos(x.*y);
idx = chunk:12:numel(sv);  out = zeros(size(idx));
for i = 1:numel(idx)
    s = sv(idx(i));
    r0 = reduced_modes_shift(f, 0, s, 0.5, 12);
    r  = reduced_modes_shift(f, 0.3, s, 0.5, 12);
    out(i) = (r.shift - r0.shift)/r.om0;
    fprintf('s=%+.3f  %+.5f\n', s, out(i));
end
save(sprintf('modes_chunk_%02d.mat', chunk), 'idx', 'out');
