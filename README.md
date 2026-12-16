# Delay heterogeneity and bump attractors: MATLAB code

MATLAB code for "Heterogeneous Delays Bias Bump Stability While Preserving a Continuous Attractor" by Noah Parks and Zachary P. Kilpatrick (Biological Cybernetics, submitted).
The code reproduces every simulation figure in the paper. It is released under the MIT License.

- Software: MATLAB R2026b, base MATLAB only (no toolboxes).
- Paper: [link to be added]

## Layout

- `src/` model code
  - `sim_hetdelay_ring.m` full neural field on the ring with a hard delay plus weak heterogeneity, `tau + eps*f(x,y)`, steep sigmoid firing rate
  - `exact_shift.m` final shift from the four edge delays (Eq. 6) and the leading nonzero Evans root
  - `reduced_hetdelay.m` closed form of the reduced system for the width and shift (Eq. 11)
  - `reduced_modes_shift.m` reduced Fourier-mode system, used as a numerical check
  - `heaviside_ring_delay.m` Heaviside ring with an activity-dependent delay (Section 5), reduced to the two cosine coefficients and one delay per location
  - `layer_model.m` edge-layer model of the same system (Section 5)
  - `sim_evolving_delay.m` smooth-gain ring with an activity-dependent delay and a constant-delay control
  - `drift_run.m`, `base_par.m` helpers (control run with eps = 0 subtracted, default parameters)
  - `panel_letter.m`, `scale_fonts.m` figure helpers (panel letters and font sizes shared across figures)
- `figures/` one script per figure; each saves its figure and a `.mat` data file in the folder it is run from

## Reproducing the figures

| figure | script | notes |
|---|---|---|
| Fig. 3 | `fig3_cases.m`, `fig3_run.m` | panels B, C (width relaxation and position drift) and D (final shift against the initial width perturbation, with the nonlinear edge flow); about 1 min; writes the curves for B and C (`fig3_tikz_coords.txt`). Panel A is drawn in TikZ. `fig3_cases.m` also writes a space-time heat map (`fig3d_heat.pdf`) that is not in the paper |
| Fig. 4 | `fig4_spacetime.m` | activity near the two edges and edge displacements after a width perturbation; under 1 min |
| Fig. 5 | `fig5_exactshift.m` | final shift against initial position, heterogeneity strength and delay type; about 3 min |
| Fig. 6 | `fig6_plane.m` | polar map of the net shift and zoomed trajectories (strong heterogeneity); about 1 min |
| Fig. 7 | `fig7ab_run.m`, `fig7c_run.m`, `fig7c_modes_run.m`, `fig7c_modes_combine.m`, then `fig7_fourier.m` | A, B: full model and reduced Fourier system (under a minute). C: the mode-system points take about 15 min in all, so run the 12 chunks in parallel (`matlab -batch "chunk=1; fig7c_modes_run"`, chunk = 1..12), then `fig7c_modes_combine`. `fig7_fourier.m` draws the three panels from the saved data. `fig7ab_plot.m` and `fig7c_plot.m` draw standalone versions of A, B and C |
| Fig. 8 | `fig8_activity_delay.m` | activity-dependent delay: bump and delay profile, the three perturbation types, shift relaxation, retained shift against beta; about 1 min |

Figs. 1 and 2 are schematics (TikZ, with a plotted delay surface in Fig. 2C) and are not produced by this code. Script and output names follow the figure numbers in the paper.

```matlab
cd figures
fig3_cases
```

Scripts add `../src` to the path themselves and write their outputs into the folder they are run from.

## Checks

`check_fourier_formula.m`, `check_fourier_small_eps.m`, `check_reduced_modes.m`, `check_edgeflow_long_delays.m`, `activity_decay_rates.m` and `fig_rates.m` compare the reduced systems and closed forms with the full model. They are not figures. `check_fourier_formula.m` needs `p3_data.mat`, full-model simulations for a presynaptic and a postsynaptic delay, which are not included, and stops with an error message without it.

## Notes

- A smooth, steep sigmoid replaces the Heaviside function in the full model. With a hard threshold the bump pins to the grid for drifts smaller than the grid spacing. The Section 5 simulations use the exact Heaviside ring with the cosine reduction, so they need no smoothing.
- Run the eps = 0 control. The bump must not drift (translation invariance), and `drift_run.m` subtracts it.
- Keep the initial width perturbation small. The theory is linear in omega(0).
- Resolution matters for the Heaviside ring. The retained shift in Fig. 8D needs at least 2^15 grid points, since coarser grids quantize the active set.

## Authors

Noah Parks and Zachary P. Kilpatrick, Department of Applied Mathematics, University of Colorado Boulder. Both are authors of the paper and of this code.

## Citation

See `CITATION.cff`. Please cite the paper.
