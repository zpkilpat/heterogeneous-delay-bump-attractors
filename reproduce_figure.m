function reproduce_figure(n)
% REPRODUCE_FIGURE  Regenerate a simulation figure of the paper with one command.
%
%   reproduce_figure(3)       Fig. 3, the final shift and the width and position time courses
%   reproduce_figure(4)       Fig. 4, space-time picture of a width perturbation
%   reproduce_figure(5)       Fig. 5, exact final shift against the full model
%   reproduce_figure(6)       Fig. 6, polar map of the net shift (strong heterogeneity)
%   reproduce_figure(7)       Fig. 7, Fourier reduction against the full model
%   reproduce_figure(8)       Fig. 8, activity-dependent delay
%   reproduce_figure('all')   Figs. 3 to 8 in turn
%
% Every figure, with the data behind it, is written to the folder output/ next to this file. The runs take a few
% minutes each (about 15 minutes for Fig. 7, whose panel C is computed in 12 chunks). Figs. 1 and 2 are schematics
% and are not produced here. See README.md for the list of scripts behind each figure.

if nargin < 1, help(mfilename); return; end
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'src'), fullfile(root, 'figures'));
outdir = fullfile(root, 'output');
if ~isfolder(outdir), mkdir(outdir); end
home = cd(outdir);  restore = onCleanup(@() cd(home));

if (ischar(n) || isstring(n)) && strcmpi(n, 'all'), n = 3:8; end
for k = n(:)'
    fprintf('--- Fig. %d ---\n', k);
    switch k
        case 3, run_script('fig3_cases');
        case 4, run_script('fig4_spacetime');
        case 5, run_script('fig5_exactshift');
        case 6, run_script('fig6_plane');
        case 7
            run_script('fig7ab_run');  run_script('fig7c_run');
            for c = 1:12, run_chunk(c); end
            run_script('fig7c_modes_combine');  run_script('fig7_fourier');
        case 8, run_script('fig8_activity_delay');
        otherwise, error('reproduce_figure:fig', 'Figures 3 to 8 are produced by this code.');
    end
end
fprintf('Done. Output is in %s\n', outdir);
end

function run_script(name)
% Run a script in this function's own workspace, so that its "clear" does not touch the caller.
run(name);
end

function run_chunk(chunk) %#ok<INUSD>
% One of the 12 chunks of Fig. 7C (the script reads the variable chunk).
run('fig7c_modes_run');
end
