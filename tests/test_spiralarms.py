"""Quick checks of the solver (about 30 s in total): run with  pytest tests/"""
import numpy as np
import spiralarms as sa
from spiralarms import shocktube


def test_isothermal_shock_jump():
    """Colliding flows: the density between the two shocks matches the exact isothermal jump D = M^2."""
    U, cs = 0.1, 0.05
    Vs, D = shocktube.exact(U, cs)
    T = 0.3 / (U + cs)
    x, rho, _ = shocktube.run(U=U, cs=cs, N=256, tEnd=T)
    between = np.abs(x) < 0.6 * Vs * T
    assert abs(rho[between].mean() / D - 1) < 0.03


def test_driven_disk_conserves_mass_away_from_sponges():
    """Mass only enters or leaves through the sponge zones, so a short run changes total mass little."""
    g = sa.Galaxy(N=64, F=0.05)
    m0 = g.Mass.sum()
    g.run(1.0)
    assert abs(g.Mass.sum() / m0 - 1) < 0.01


def test_driven_arms_form():
    """A 5% spiral forcing makes a clear two-armed density pattern."""
    g = sa.Galaxy(N=64, F=0.05)
    g.run(6.0)
    rho = g.primitives()[0]
    disk = (g.r > 0.3) & (g.r < 0.8)
    assert rho[disk].max() / rho[disk].min() > 1.5


def test_selfgravity_starts_in_equilibrium():
    """With no seed the disk stays smooth (only the non-axisymmetric gravity is computed, so the
    initial disk is an exact equilibrium); a 2% seed at Q = 1 instead keeps a clear pattern."""
    g = sa.SelfGravDisk(N=64, Q=1.0, seed_amp=0.0)
    g.run(2.0)
    quiet = g.mode_amps()[1:].max()
    h = sa.SelfGravDisk(N=64, Q=1.0)
    sa.seed_modes(h)
    h.run(2.0)
    assert quiet < 0.005 and h.mode_amps()[1:].max() > 2 * quiet
