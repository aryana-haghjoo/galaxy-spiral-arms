# Changelog

## v1.0.0 (2026-12-03)

First release.

- **`spiralarms` Python package.** An isothermal MUSCL–Hancock finite-volume solver for a 2D gas disk in a galaxy potential, installable with `pip`.
  - `Galaxy`: quasi-static arms. A rigidly rotating logarithmic spiral potential drives the gas, solved in the pattern frame with Coriolis and centrifugal terms and sponge zones.
  - `SelfGravDisk`: transient arms. The disk's own gravity by zero-padded FFT (isolated boundaries), set up at a chosen Toomre Q in exact equilibrium, plus `seed_modes` for random-phase noise.
  - `shocktube`: verification against the exact isothermal jump D = M².
  - Tests in `tests/`.
- **Interactive page** at https://aryana-haghjoo.github.io/galaxy-spiral-arms/ : a JavaScript port of the solver that matches the Python code to machine precision, with sliders for sound speed, arm strength, pitch angle, pattern speed, number of arms and Toomre Q.
- **Project results** in `simulation/`: run scripts, the executed results notebook, figures, movies and the report.
