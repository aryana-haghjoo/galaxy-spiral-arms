"""spiralarms: gas dynamics of galactic spiral arms on a 2D grid.

An isothermal MUSCL-Hancock finite-volume solver for a gas disk in a galaxy potential, in two set-ups:

* ``Galaxy``: a quasi-static, rigidly rotating spiral potential (a density wave) driving the gas,
  solved in the frame that rotates with the pattern. Arms shock the gas.
* ``SelfGravDisk``: no imposed spiral; the disk's own gravity (FFT Poisson solve, isolated
  boundaries) at a chosen Toomre Q. Transient arms grow out of noise when Q is about 1.

Units: G = 1, v0 = 1 (flat rotation speed), R0 = 1. With R0 = 10 kpc and v0 = 220 km/s, one time
unit is 44 Myr.

Example::

    import spiralarms as sa
    g = sa.Galaxy(N=128, F=0.05)
    g.run(10.0)
    rho, vx, vy = g.primitives()
"""
from .galaxy import Galaxy, rusanov_isothermal
from .selfgravity import SelfGravDisk, seed_modes
from . import finite_volume, shocktube, diagnostics

__version__ = "1.0.0"
__all__ = ["Galaxy", "SelfGravDisk", "seed_modes", "rusanov_isothermal",
           "finite_volume", "shocktube", "diagnostics", "__version__"]

MYR_PER_TIME_UNIT = 44.0     # with R0 = 10 kpc, v0 = 220 km/s
KPC_PER_LENGTH_UNIT = 10.0
KMS_PER_VELOCITY_UNIT = 220.0
