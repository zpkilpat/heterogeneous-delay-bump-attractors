# Delay heterogeneity and bump attractors: MATLAB code

Code for "Delay Heterogeneity Pins Bump Locations in Neural Fields" (Parks and Kilpatrick), working title.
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
| Fig. 3B,C | `fig3_run.m` | about 20 s; the TikZ source of Fig. 3 uses these curves |
| Fig. 4 | `fig4_run.m` | about 4 min |
| Fig. 5A,B | `fig5ab_run.m`, `fig5ab_plot.m` | full model and reduced Fourier system, a few minutes |
| Fig. 5C | `fig5c_run.m`, `fig5c_modes_run.m`, `fig5c_plot.m` | about 1 min; the mode-system points take about 30 min (run 12 chunks in parallel: `chunk=1; fig5c_modes_run`) |
| (phi, omega) plane | `fig_plane.m` | landing shift as a function of position and width perturbation; about 3 min |
| checks | `check_fourier_formula.m`, `check_reduced_modes.m`, `sec5_decay_rates.m` | not figures; `check_fourier_formula.m` needs the data from a delay-class sweep (not yet included) |

## Run

```matlab
cd figures
fig3_run
```

## Notes

- A smooth, steep sigmoid replaces the Heaviside function in the full model. With a hard threshold the bump pins to the grid for drifts smaller than the grid spacing.
- Run the eps = 0 control: the bump must not drift (translation invariance). `drift_run.m` subtracts it.
- Keep the initial width perturbation small. The theory is linear in omega(0) (Fig. 4D).

## TODO before release

- choose a license
- archive a tagged release on Zenodo and put the DOI in the paper's data availability statement
