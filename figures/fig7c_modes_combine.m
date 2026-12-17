% FIG7C_MODES_COMBINE  Assemble the 12 chunks of fig7c_modes_run.m into fig7c_modes_data.mat for fig7_fourier.m.
% Requires fig7c_data.mat (from fig7c_run.m) and modes_chunk_01.mat ... modes_chunk_12.mat.
% Output: fig7c_modes_data.mat with sv (initial bump centres) and modes (final shift per unit omega(0)).
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'));
load('fig7c_data.mat', 'sv');
modes = nan(size(sv));
for c = 1:12
    fn = sprintf('modes_chunk_%02d.mat', c);
    if ~isfile(fn)
        error('fig7c_modes_combine:missing', 'Missing %s. Run fig7c_modes_run for chunk = 1..12 first.', fn);
    end
    d = load(fn);  modes(d.idx) = d.out;
end
if any(isnan(modes))
    error('fig7c_modes_combine:incomplete', 'Some entries of modes were not filled by the chunks.');
end
save('fig7c_modes_data.mat', 'sv', 'modes');
fprintf('Saved fig7c_modes_data.mat (%d points)\n', numel(sv));
