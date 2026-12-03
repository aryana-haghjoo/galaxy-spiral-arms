# Tutorials

Short, runnable introductions to the `spiralarms` package. Each one runs in about a minute on a laptop (128 × 128 grid). They are saved with their outputs, so you can also just read them on GitHub.

| Notebook | What you'll learn |
|---|---|
| [01_quasi_static_arms.ipynb](01_quasi_static_arms.ipynb) | Run a galaxy with a rotating spiral potential, see the gas shock in the arms, and change the arm strength and gas temperature. Ends with a check of the solver against an exact shock. |
| [02_transient_arms.ipynb](02_transient_arms.ipynb) | Let a smooth, self-gravitating disk make its own arms. Compare Toomre Q = 1, 1.5 and 2.5, measure how fast the arms grow, and test the swing-amplifier prediction for the arm number. |

To run them:

```bash
pip install "spiralarms[notebook]"      # or, from a clone of the repository: pip install -e ".[notebook]"
jupyter notebook tutorials/
```

The full project analysis (256² runs, all figures in the report) is in [`simulation/Spiral_Arms.ipynb`](../simulation/Spiral_Arms.ipynb), and the interactive version is at https://aryana-haghjoo.github.io/galaxy-spiral-arms/.
