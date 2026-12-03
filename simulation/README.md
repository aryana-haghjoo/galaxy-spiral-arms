# Final project: spiral arms as waves and shocks in a galactic gas disk

**Backbone:** the finite-volume solver from an earlier course homework (`kh_sim.py`, copied here unchanged). `spiral_sim.py` imports its numerical routines and adds the galaxy physics.

| File | What it is |
|---|---|
| `Spiral_Arms.ipynb` | Results notebook, with the movie, all figures and the analysis. Already executed, so you can just open it |
| `spiral_sim.py` | Galaxy model: isothermal gas, spiral potential, rotating frame, sponge zones |
| `kh_sim.py` | HW2 solver (the backbone: gradients, slope limiter, face reconstruction, flux update) |
| `shock_test.py` | Verification: isothermal colliding flows vs the exact solution D = M² |
| `shock_analysis.py` | Helper for cutting profiles across arms |
| `experiments.py` | All production runs (≈30 min) → `results_spiral.pkl.gz` |
| `figures.py` | Makes every `fig_*.png` from `results_spiral.pkl.gz` |
| `results_spiral.pkl.gz` | Saved results (compressed, ~20 MB). The notebook loads this instead of rerunning |
| `spiral_movie.mp4/.gif` | Movie of the fiducial run |
| `formation_sim.py` | **Arm formation:** self-gravitating gas disk (FFT Poisson solve, isolated boundaries), no imposed spiral, set up at a chosen Toomre Q |
| `formation_experiments.py` | Q-sweep runs (Q = 1, 1.5, 2.5; ~4 min each at N = 256) → `formation_Q*.pkl.gz` (not tracked) |
| `cs_movie_runs.py` | Re-runs the sound-speed scan with movie frames → `cs_frames_*.pkl.gz` (not tracked) |
| `movies.py` | Makes `movie_formation_Q.gif`, `movie_formation_hero.gif` and `movie_cs.gif` |
| `readme_movies.py` | Makes the two matching movies shown in the top-level README |
| `fig_dispersion.py`, `fig_growth_formation.py` | Dispersion relation vs. Q, and spiral growth vs. time in the formation runs |
| `eqs/eqs.py` | Renders the equations used in the slides |
| `report/` | Project report: `main.tex` (LaTeX source, uses the `fig_*.png` here) and the compiled PDF. Covers the driven-arm runs |

## Run it
Install the packages in `../requirements.txt` (`numpy matplotlib pillow ipykernel`, plus ffmpeg if you want the mp4). Open `Spiral_Arms.ipynb` from this folder, select the kernel, and Run All. That takes about 30 s. Section 3 has a live 10-second run you can modify.

## Fiducial parameters
| Parameter | Value |
|---|---|
| Grid | N = 256² on [−1.1, 1.1]² |
| Gas | isothermal, c_s = 0.05 (≈11 km/s) |
| Rotation curve | flat (v0 = 1, core r_c = 0.05) |
| Spiral | 2-armed log spiral, pitch 20°, forcing F = 5% |
| Pattern speed | Ω_p = 0.9 (ILR at r = 0.33, corotation at r = 1.11) |
| Gas disk | 0.15 < r < 1.0 (sponge zones outside) |

Units: 10 kpc, 220 km/s, 44 Myr.

## Arm formation (self-gravity)
`formation_sim.SelfGravDisk` subclasses `spiral_sim.Galaxy`: F = 0, inertial frame, plus the disk's own gravity.
Only the non-axisymmetric part of the disk's gravity is computed (the axisymmetric part is in the fixed flat rotation
curve), so the initial disk is in exact equilibrium and anything that grows is a real instability. Seeded with 2%
random-phase noise in m = 1–12.

| Q | Result (to 660 Myr) |
|---|---|
| 1.0 | Grows 3 arms by itself (swing-amplifier estimate m ≈ 3.5); arms wind up, fade and regrow |
| 1.5 | Stays smooth |
| 2.5 | Stays smooth |

Run: `python formation_experiments.py 1.0` (and 1.5, 2.5), then `python movies.py formation` and `python fig_growth_formation.py`.
