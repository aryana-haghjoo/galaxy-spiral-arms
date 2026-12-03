<div align="center">

# spiralarms

**Gas dynamics of galactic spiral arms, from shocks in a density wave to arms grown by the disk's own gravity**

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24798735.svg)](https://doi.org/10.5281/zenodo.24798735)
[![PyPI](https://img.shields.io/pypi/v/spiralarms.svg)](https://pypi.org/project/spiralarms/)
[![Demo](https://img.shields.io/badge/demo-live-ff5d73.svg)](https://aryana-haghjoo.github.io/galaxy-spiral-arms/)
[![Python](https://img.shields.io/badge/python-3.9%2B-blue.svg)](https://www.python.org/)
[![Release](https://img.shields.io/github/v/release/aryana-haghjoo/galaxy-spiral-arms)](https://github.com/aryana-haghjoo/galaxy-spiral-arms/releases)
[![Downloads](https://static.pepy.tech/badge/spiralarms)](https://pepy.tech/project/spiralarms)
[![NumPy](https://img.shields.io/badge/NumPy-only%20dependency-013243.svg?logo=numpy&logoColor=white)](https://numpy.org/)
[![JavaScript](https://img.shields.io/badge/JavaScript-in--browser%20solver-f7df1e.svg?logo=javascript&logoColor=black)](https://github.com/aryana-haghjoo/galaxy-spiral-arms/blob/main/web/solver.js)
[![Jupyter](https://img.shields.io/badge/Jupyter-tutorials-f37626.svg?logo=jupyter&logoColor=white)](https://github.com/aryana-haghjoo/galaxy-spiral-arms/tree/main/tutorials)
[![Last commit](https://img.shields.io/github/last-commit/aryana-haghjoo/galaxy-spiral-arms)](https://github.com/aryana-haghjoo/galaxy-spiral-arms/commits/main)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://github.com/aryana-haghjoo/galaxy-spiral-arms/blob/main/LICENSE)

</div>

---

Gas in a disk galaxy, simulated with a 2D finite-volume code. Two questions:

1. **Quasi-static arms: what does a spiral arm do to the gas?** A rotating spiral potential (a density wave) drives the gas through the arms, where it piles up into thin shocks.
2. **Transient arms: where do arms come from?** A self-gravitating gas disk with Toomre Q ≈ 1 grows arms out of 2% noise on its own; they wind up, fade and regrow. At Q ≥ 1.5 the disk stays smooth.

**Live demo:** https://aryana-haghjoo.github.io/galaxy-spiral-arms/

The page runs the same solver in your browser. Move the sliders (sound speed, arm strength, pitch angle, pattern speed, Toomre Q), click the disk to drop in a lump of gas, and watch the gas parcels stream through the arms.

<table>
  <tr>
    <td align="center" width="50%"><img src="https://raw.githubusercontent.com/aryana-haghjoo/galaxy-spiral-arms/main/simulation/movie_readme_driven.gif" width="400" alt="Gas shocking in a driven two-armed spiral"></td>
    <td align="center" width="50%"><img src="https://raw.githubusercontent.com/aryana-haghjoo/galaxy-spiral-arms/main/simulation/movie_readme_formation.gif" width="400" alt="Arms growing in a self-gravitating disk at Q = 1"></td>
  </tr>
  <tr>
    <td align="center"><b>Quasi-static:</b> gas in a two-armed spiral potential, seen from the frame rotating with the pattern</td>
    <td align="center"><b>Transient:</b> a self-gravitating disk at Q = 1 growing arms from noise</td>
  </tr>
</table>

## What you can do on the page

- **Quasi-static (arms that shock the gas).** A fixed two-, three- or four-armed spiral potential, viewed in the frame rotating with the pattern, so the arms stand still and the gas streams through them. The dashed blue curves mark the bottom of the potential, and the dotted circles mark the inner Lindblad resonance and corotation. Colder gas or a stronger arm gives a sharper shock.
- **Transient (arms from nothing).** No imposed spiral. The disk is set up at a chosen Toomre Q and seeded with random noise in m = 1–12. The bar chart shows how strong each arm number m is, next to the swing-amplifier prediction.

The browser version runs on a 128 × 128 grid. The Python runs in `simulation/` use 256² (and 512² for the resolution test). To keep the transient mode fast, the browser updates the disk's own gravity every third time step; the arms grow the same way (amplitude within about 2%).

## The physics in one paragraph

Each grid cell stores the gas mass and momentum. The gas is isothermal (P = c_s²Σ), so there is no energy equation. Every step is a MUSCL–Hancock update: slope-limited gradients, a half-step predictor, piecewise-linear face states, a Rusanov flux and a conservative update. Gravity comes from a fixed flat rotation curve, plus either an imposed logarithmic spiral (driven runs, in the rotating frame, with Coriolis and centrifugal terms) or the disk's own gravity (formation runs, from a zero-padded FFT convolution with isolated boundaries). Only the non-axisymmetric part of the disk's gravity is computed, so the initial disk is in exact equilibrium and anything that grows is a real instability. Sponge zones near the centre and the box edge hold the gas at its initial circular orbit.

Units: 10 kpc, 220 km/s, 44 Myr.

## Install the Python package

```bash
pip install spiralarms                # just the solver (needs numpy)
pip install "spiralarms[notebook]"    # plus matplotlib, pillow and Jupyter for the tutorials
```

Or, from a clone of this repository, `pip install -e ".[notebook]"`.

## Tutorials

Two short notebooks in [`tutorials/`](tutorials/), each about a minute to run:

- [Quasi-static arms](tutorials/01_quasi_static_arms.ipynb): run a galaxy with a rotating spiral potential, watch the gas shock in the arms, and vary the arm strength and gas temperature.
- [Transient arms](tutorials/02_transient_arms.ipynb): let a self-gravitating disk make its own arms, compare Toomre Q = 1, 1.5 and 2.5, and test the swing-amplifier prediction for the arm number.

## Use it

```python
import spiralarms as sa

# Quasi-static arms: a 2-armed spiral potential (5% forcing) driving the gas
g = sa.Galaxy(N=256, F=0.05, cs=0.05, pitch_deg=20, Omega_p=0.9)
g.run(10.0)                       # 10 time units = 440 Myr
rho, vx, vy = g.primitives()      # surface density and velocity on the grid

# Transient arms: a self-gravitating disk at Toomre Q = 1, seeded with 2% noise
d = sa.SelfGravDisk(N=256, cs=0.1, Q=1.0)
sa.seed_modes(d)
d.run(15.0)                       # 660 Myr
print(d.mode_amps()[1:6])         # strength of the m = 1..5 arm patterns
print(d.m_predicted())            # swing-amplifier estimate of the arm number
```

Units: G = 1, flat rotation speed v0 = 1, length R0 = 1. For R0 = 10 kpc and v0 = 220 km/s, one time unit is 44 Myr.

| Module | What it is |
|---|---|
| `spiralarms.finite_volume` | The MUSCL–Hancock backbone: gradients, slope limiter, face reconstruction, flux update (plus the original Kelvin–Helmholtz test) |
| `spiralarms.galaxy` | `Galaxy`: isothermal gas in a fixed galaxy potential plus a rotating spiral, solved in the pattern frame |
| `spiralarms.selfgravity` | `SelfGravDisk`: the disk's own gravity by FFT with isolated boundaries, set up at a chosen Toomre Q |
| `spiralarms.shocktube` | Verification: isothermal colliding flows against the exact jump D = M² |
| `spiralarms.diagnostics` | Cuts across an arm shock and the measured density jump |

Run the tests with `pip install -e ".[test]"` and then `pytest tests/` (a few seconds).

## Reproduce the project results

```bash
pip install -e ".[notebook]"
cd simulation
python experiments.py                 # driven runs -> results_spiral.pkl.gz (~30 min; a copy is already included)
python figures.py                     # all fig_*.png from the saved results
python formation_experiments.py 1.0   # self-gravity run at Q = 1 (~4 min); also 1.5 and 2.5
python movies.py formation            # formation movies
python readme_movies.py               # the two movies at the top of this README
```

Or open `simulation/Spiral_Arms.ipynb` and Run All (about 30 s, since it loads the saved results).

## Files

| Path | Purpose |
|---|---|
| `spiralarms/` | The Python package (solver) |
| `tutorials/` | Two runnable notebooks to get started |
| `tests/` | Quick checks of the solver |
| `simulation/` | Run scripts, results notebook, figures, movies and report. See [`simulation/README.md`](simulation/README.md) |
| `simulation/report/Spiral_Arms_Report.pdf` | Project report (driven-arm runs) |
| `index.html` | The interactive page (generated by `build_site.sh`) |
| `web/solver.js`, `web/page.html` | JavaScript port of the solver, and the page source. Run `./build_site.sh` after editing them |

## Credit

- The finite-volume solver (`spiralarms/finite_volume.py`) is adapted from Philip Mocz, *Create Your Own Finite Volume Fluid Simulation (With Python)*, 2020, https://github.com/pmocz/finitevolume-python (GPL-3.0).
- Written as the final project for a graduate course in astrophysical fluid dynamics at the University of California, Riverside (Fall 2026). Course reading: G. I. Ogilvie, *Astrophysical fluid dynamics*, J. Plasma Phys. 82, 205820301 (2016), arXiv:1604.03835, and D. Tong's lecture notes on fluid mechanics.
- Physics background: Lin & Shu 1964 (ApJ 140, 646) on density waves, Roberts 1969 (ApJ 158, 123) on spiral shocks, Toomre 1964 (ApJ 139, 1217) on disk stability.

## Citation

If you use this code, please cite the repository (GitHub's "Cite this repository" button gives BibTeX):

> Haghjoo, A. 2026, *Spiral arms, live: gas dynamics of spiral arms in a 2D finite-volume simulation*, Zenodo, https://doi.org/10.5281/zenodo.24798735

## License

Released under the [GNU General Public License v3.0](LICENSE), the same license as the finite-volume code it builds on.
