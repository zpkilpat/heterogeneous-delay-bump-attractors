# Heterogeneous delays and bump attractors

MATLAB code for "Heterogeneous Delays Bias Bump Stability While Preserving a Continuous Attractor" by Noah Parks and Zachary P. Kilpatrick (Biological Cybernetics, submitted).

The code simulates a neural field on a ring whose coupling delay depends on the positions of both the presynaptic and the postsynaptic unit. It reproduces every simulation figure of the paper (Figs. 3 to 8).

- Requires MATLAB R2026b. It uses base MATLAB only, with no toolboxes.
- Released under the MIT License.
- Paper: link to be added.

## Quick start

From the folder that contains this file, run

```matlab
reproduce_figure(5)        % one figure, here Fig. 5
reproduce_figure('all')    % Figs. 3 to 8
```

Each figure and the data behind it are written to a new folder `output/`. Typical run times are given in the table below.

## Which script makes which figure

| figure | what it shows | scripts in `figures/` | run time |
|---|---|---|---|
| Fig. 3 | the final shift against the initial width perturbation with the nonlinear edge flow (panel B), and width relaxation and position drift after a width perturbation (panels C, D) | `fig3_cases.m` | about 1 min |
| Fig. 4 | space-time picture of a width perturbation near the two bump edges | `fig4_spacetime.m` | under 1 min |
| Fig. 5 | final shift against initial position, heterogeneity strength and delay type, from the full model and the exact formula | `fig5_exactshift.m` | about 3 min |
| Fig. 6 | polar map of the net shift, and zoomed trajectories, for strong heterogeneity | `fig6_plane.m` | about 1 min |
| Fig. 7 | Fourier reduction against the full model | `fig7ab_run.m`, `fig7c_run.m`, `fig7c_modes_run.m` (12 chunks), `fig7c_modes_combine.m`, then `fig7_fourier.m` | about 15 min |
| Fig. 8 | activity-dependent delay | `fig8_activity_delay.m` | about 1 min |

Figs. 1 and 2 are schematics and are not produced by this code. Panel A of Fig. 3 is also a drawing. `fig3_cases.m` writes the curves used for panels C and D to `fig3_tikz_coords.txt`.

To run a single script instead, change into `figures/` and call it by name. Scripts add `src/` to the path themselves and write their outputs to the folder they are run from.

```matlab
cd figures
fig4_spacetime
```

Fig. 7C is computed in 12 chunks so that it can be run in parallel. `reproduce_figure(7)` runs them one after another. To run them in parallel, start 12 MATLAB sessions with `matlab -batch "chunk=1; fig7c_modes_run"` (chunk = 1 to 12) after running `fig7c_run`, and then run `fig7c_modes_combine` and `fig7_fourier`.

## Folder layout

```
reproduce_figure.m    one-command driver for Figs. 3 to 8
src/                  model code and helpers
figures/              one set of scripts per figure of the paper
```

### `src/`

| file | purpose |
|---|---|
| `sim_hetdelay_ring.m` | full neural field on the ring with delay `tau + eps*f(x,y)` and a steep sigmoid firing rate |
| `drift_run.m` | full-model drift after a width perturbation, with the `eps = 0` control subtracted |
| `base_par.m` | default parameters of the full-model runs |
| `exact_shift.m` | final shift per unit width perturbation from the four edge delays (Eq. 6), and the leading nonzero Evans root |
| `reduced_hetdelay.m` | closed form of the reduced system for the width and shift (Eq. 11) |
| `reduced_modes_shift.m` | reduced Fourier-mode system (Eqs. 14 and 15) |
| `heaviside_ring_delay.m` | exact Heaviside ring with an activity-dependent delay (Section 5), reduced to two cosine coefficients and one delay per location |
| `layer_model.m` | edge-layer model of the same system (Section 5) |
| `panel_letter.m`, `scale_fonts.m` | figure helpers that keep panel letters and font sizes the same across figures |

## Numerical notes

- A smooth, steep sigmoid replaces the Heaviside function in the full model. With a hard threshold the bump pins to the grid for drifts smaller than the grid spacing. The Section 5 simulations use the exact Heaviside ring with the cosine reduction, so they need no smoothing.
- Every drift is measured against an `eps = 0` control run. The bump must not drift without heterogeneity (translation invariance), and `drift_run.m` subtracts that control.
- The initial width perturbation is kept small, since the theory is linear in omega(0).
- The Heaviside ring needs a fine grid. The retained shift in Fig. 8D needs at least 2^15 grid points, since coarser grids quantize the active set.

## Authors

Noah Parks and Zachary P. Kilpatrick, Department of Applied Mathematics, University of Colorado Boulder. Both are authors of the paper and of this code.

## Citation

See `CITATION.cff`. Please cite the paper.
