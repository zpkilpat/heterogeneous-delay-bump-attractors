addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'));
% FIG5C_MODES_RUN  All-mode reduced Fourier system, final shift per unit omega(0), for Fig. 7C (one chunk of 12).
% Requires fig5_data.mat from fig5c_run.m. Each chunk takes a few minutes; run the 12 chunks in parallel, then
% run fig5c_modes_combine.m to assemble them.
% usage: matlab -batch "chunk=3; fig5c_modes_run"   (chunk = 1..12)
% Output: modes_chunk_NN.mat
if ~exist('chunk', 'var') || ~isscalar(chunk) || chunk < 1 || chunk > 12 || chunk ~= round(chunk)
    error('fig5c_modes_run:chunk', 'Set the integer chunk (1..12) first, e.g. matlab -batch "chunk=3; fig5c_modes_run".');
end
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
