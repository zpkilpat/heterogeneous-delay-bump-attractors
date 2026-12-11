# Delay heterogeneity and bump attractors: MATLAB code

Code for "Heterogeneous Delays Break Translation Symmetry of Continuous Bump Attractors" (Parks and Kilpatrick). Released under the MIT License.
Written and run with MATLAB R2026b. No toolboxes are needed beyond base MATLAB.

## Layout

- `src/` model code
  - `sim_hetdelay_ring.m` full neural field on the ring with a hard delay plus weak heterogeneity, `tau + eps*f(x,y)`, steep sigmoid firing rate
  - `exact_shift.m` final shift from the four edge delays (Eq. exactshift) and the leading nonzero Evans root
  - `reduced_hetdelay.m` closed form of the reduced triangular system (Eqs. phi_omega_sys, amari_ss)
  - `reduced_modes_shift.m` reduced Fourier-mode system (Eqs. fourier1, fouriern), used as a numerical check
  - `sim_evolving_delay.m` ring with an activity-dependent delay, Section 5, with a constant-delay control
  - `drift_run.m`, `base_par.m` helpers (control run with eps = 0 subtracted, default parameters)
- `figures/` one script per figure panel; each saves its figure and a `.mat` data file in the folder it is run from

| figure | script | notes |
|---|---|---|
| Fig. 3B-E | `fig3_cases.m` | about 6 min; writes the curves for panels B and C (`fig3_tikz_coords.txt`) and the images for D and E |
| Fig. 4 | `fig4_run.m` | exact final shift, four panels; about 4 min |
| Fig. 5 | `fig_spacetime.m` | space-time simulation and edge displacements for a width perturbation; about 1 min |
| Fig. 6 | `fig_plane.m` | polar map of the net shift and zoomed trajectories (strong heterogeneity); about 1 min |
| Fig. 7A,B | `fig5ab_run.m`, `fig5ab_plot.m` | full model and reduced Fourier system, a few minutes |
| Fig. 7C | `fig5c_run.m`, `fig5c_modes_run.m`, `fig5c_modes_combine.m`, `fig5c_plot.m` | about 1 min; the mode-system points take about 30 min of computing, so run the 12 chunks in parallel (`matlab -batch "chunk=1; fig5c_modes_run"`, chunk = 1..12), then `fig5c_modes_combine`, then `fig5c_plot` |
| Fig. 8 | `fig_sec5.m` | activity-dependent versus constant delay, Section 5; about 2 min |
| checks | `check_fourier_formula.m`, `check_fourier_small_eps.m`, `check_reduced_modes.m`, `sec5_decay_rates.m` | not figures; `check_fourier_formula.m` needs `p3_data.mat`, full-model simulations for a presynaptic and a postsynaptic delay, which are not included, and stops with an error message without it |

Figs. 1 and 2 are drawn in TikZ and are not produced by this code, apart from the 3D schematic in Fig. 2C.

## Run

```matlab
cd figures
fig3_cases
```

## Notes

- A smooth, steep sigmoid replaces the Heaviside function in the full model. With a hard threshold the bump pins to the grid for drifts smaller than the grid spacing.
- Run the eps = 0 control: the bump must not drift (translation invariance). `drift_run.m` subtracts it.
- Keep the initial width perturbation small. The theory is linear in omega(0) (Fig. 4D).

File names beginning `fig5` (`fig5ab_*`, `fig5c_*`, `fig5_data.mat`, `fig5_psicompare.pdf`) belong to Fig. 7 of the paper; they kept their names from an earlier numbering.

## TODO before release

- archive a tagged release on Zenodo and put the DOI in the paper's data availability statement
