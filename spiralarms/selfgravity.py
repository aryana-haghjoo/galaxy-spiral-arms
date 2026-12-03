"""
Spontaneous spiral-arm formation in a self-gravitating gas disk.

BACKBONE: the same MUSCL-Hancock solver (via galaxy.py / finite_volume.py).
What is new here, compared with galaxy.Galaxy:

  * NO imposed spiral (F = 0) and we work in the inertial frame (Omega_p = 0)
  * gas SELF-GRAVITY: the disk's own potential, from a zero-padded FFT
    convolution (isolated, not periodic) with a softened 1/r kernel
  * the disk is set up at a chosen Toomre Q:  Sigma(r) = cs * kappa / (pi G Q)
  * a 1% random density seed; arms must grow out of the noise on their own

Only the NON-axisymmetric part of the disk's gravity is computed from the gas
(Sigma - Sigma_0). The axisymmetric part is already inside the fixed flat
rotation curve, so the initial disk starts in exact equilibrium and anything
that grows is a genuine instability of the disk.

Units as before: G = 1, v0 = 1, R0 = 1 (10 kpc, 220 km/s, 44 Myr).
"""
import numpy as np
from .finite_volume import gradient, slope_limit, to_faces, apply_fluxes   # <- the backbone
from .galaxy import Galaxy, rusanov_isothermal


class SelfGravDisk(Galaxy):
    def __init__(self, N=256, Lbox=1.1, cs=0.1, Q=1.2, r_in=0.2, r_out=1.0,
                 soft=None, seed_amp=0.01, seed=1, **kw):
        self.Q = Q
        super().__init__(N=N, Lbox=Lbox, cs=cs, F=0.0, Omega_p=0.0,
                         r_in=r_in, r_out=r_out, **kw)
        r = np.maximum(self.r, 1e-6)
        rc = self.rc
        # epicyclic frequency of the flat-ish rotation curve vc = r / sqrt(r^2 + rc^2)
        Om = self.vc / r
        dvc_dr = rc**2 / (r**2 + rc**2)**1.5
        self.kappa = np.sqrt(2 * Om * (Om + dvc_dr))
        # surface density for constant Toomre Q inside the disk, tapered outside
        # smooth edges (~6 cells wide), well inside the sponge zones, so the disk edge is in pressure balance
        taper = 1 / (1 + np.exp(-(r - (r_in + 0.08)) / 0.04)) / (1 + np.exp((r - (r_out - 0.12)) / 0.04))
        sig_Q = cs * self.kappa / (np.pi * Q)
        self.sig0 = sig_Q * taper + 1e-3 * sig_Q.min()
        # equilibrium rotation: v^2 = vc^2 + cs^2 dlnSigma/dlnr  (pressure support)
        lnS = np.log(self.sig0)
        dlnS_dx, dlnS_dy = gradient(lnS, self.dx)
        dlnS_dlnr = self.X * dlnS_dx + self.Y * dlnS_dy
        vphi = np.sqrt(np.clip(self.vc**2 + cs**2 * dlnS_dlnr, 0.05 * self.vc**2, None))
        self.rho0 = self.sig0.copy()
        self.vx0 = -vphi * np.sin(self.phi)
        self.vy0 = vphi * np.cos(self.phi)
        # softened Green's function on the doubled grid (isolated boundaries)
        self.soft = soft if soft is not None else 2 * self.dx
        N2 = 2 * N
        d = (np.arange(N2) - N2 * (np.arange(N2) >= N)) * self.dx
        DX, DY = np.meshgrid(d, d, indexing='ij')
        self.green_k = np.fft.rfft2(-1.0 / np.sqrt(DX**2 + DY**2 + self.soft**2))
        self.reset()
        rng = np.random.default_rng(seed)
        self.Mass *= 1 + seed_amp * rng.standard_normal(self.Mass.shape) * (self.wsponge < 1)
        self.Momx = self.Mass / self.vol * self.vx0 * self.vol
        self.Momy = self.Mass / self.vol * self.vy0 * self.vol

    # ----- self-gravity ------------------------------------------------------------
    def sg_accel(self, rho):
        """Acceleration from the non-axisymmetric part of the disk (G = 1)."""
        N = self.N
        dm = (rho - self.sig0) * self.dx**2
        pad = np.zeros((2 * N, 2 * N)); pad[:N, :N] = dm
        phi = np.fft.irfft2(np.fft.rfft2(pad) * self.green_k, s=pad.shape)[:N, :N]
        gx, gy = gradient(phi, self.dx)          # periodic roll only touches the edge cells
        return -gx, -gy

    def accel_full(self, rho, vx, vy, t):
        ax, ay = self.accel(vx, vy, t)           # fixed galaxy potential (F = 0, Omega_p = 0)
        gx, gy = self.sg_accel(rho)
        return ax + gx, ay + gy

    # ----- one MUSCL-Hancock step: same as Galaxy.step, but gravity needs rho ------
    def step(self, dt_max=np.inf):
        cs, dx = self.cs, self.dx
        rho, vx, vy = self.primitives()
        dt = min(self.courant * np.min(dx / (cs + np.sqrt(vx**2 + vy**2))), dt_max)

        rho_dx, rho_dy = gradient(rho, dx)
        vx_dx, vx_dy = gradient(vx, dx)
        vy_dx, vy_dy = gradient(vy, dx)
        if self.limiter:
            rho_dx, rho_dy = slope_limit(rho, dx, rho_dx, rho_dy)
            vx_dx, vx_dy = slope_limit(vx, dx, vx_dx, vx_dy)
            vy_dx, vy_dy = slope_limit(vy, dx, vy_dx, vy_dy)

        ax, ay = self.accel_full(rho, vx, vy, self.t)
        rho_p = rho - 0.5 * dt * (vx * rho_dx + rho * vx_dx + vy * rho_dy + rho * vy_dy)
        vx_p = vx - 0.5 * dt * (vx * vx_dx + vy * vx_dy + cs**2 * rho_dx / rho - ax)
        vy_p = vy - 0.5 * dt * (vx * vy_dx + vy * vy_dy + cs**2 * rho_dy / rho - ay)

        rXL, rXR, rYL, rYR = to_faces(rho_p, rho_dx, rho_dy, dx)
        uXL, uXR, uYL, uYR = to_faces(vx_p, vx_dx, vx_dy, dx)
        wXL, wXR, wYL, wYR = to_faces(vy_p, vy_dx, vy_dy, dx)
        fMX, fMxX, fMyX = rusanov_isothermal(rXL, rXR, uXL, uXR, wXL, wXR, cs)
        fMY, fMyY, fMxY = rusanov_isothermal(rYL, rYR, wYL, wYR, uYL, uYR, cs)
        self.Mass = apply_fluxes(self.Mass, fMX, fMY, dx, dt)
        self.Momx = apply_fluxes(self.Momx, fMxX, fMxY, dx, dt)
        self.Momy = apply_fluxes(self.Momy, fMyX, fMyY, dx, dt)

        axp, ayp = self.accel_full(rho_p, vx_p, vy_p, self.t + 0.5 * dt)
        self.Momx += dt * rho_p * axp * self.vol
        self.Momy += dt * rho_p * ayp * self.vol

        f = np.clip(self.wsponge * dt / 0.05, 0, 1)
        rho, vx, vy = self.primitives()
        rho = rho + f * (self.rho0 - rho)
        vx = vx + f * (self.vx0 - vx)
        vy = vy + f * (self.vy0 - vy)
        self.Mass, self.Momx, self.Momy = rho * self.vol, rho * vx * self.vol, rho * vy * self.vol
        self.t += dt
        return dt

    # ----- diagnostics -------------------------------------------------------------
    def mode_amps(self, rho=None, r1=0.3, r2=0.8, mmax=10):
        """|A_m| = |sum dSigma e^{-i m phi}| / sum Sigma_0 over the annulus r1<r<r2."""
        rho = self.primitives()[0] if rho is None else rho
        sel = (self.r > r1) & (self.r < r2)
        d, ph = (rho - self.sig0)[sel], self.phi[sel]
        norm = self.sig0[sel].sum()
        return np.array([np.abs(np.sum(d * np.exp(-1j * m * ph))) / norm for m in range(mmax + 1)])

    def m_predicted(self, r=0.6):
        """Swing-amplifier arm number m = 2 pi r / (X lambda_crit) with X = 2."""
        k = np.sqrt(2) / r                          # flat curve, r >> rc
        sig = self.cs * k / (np.pi * self.Q)
        lam_c = 4 * np.pi**2 * sig / k**2
        return 2 * np.pi * r / (2 * lam_c)


def seed_modes(g, amp=0.02, mmax=12, seed=3):
    """Small random-phase seed in m = 1..12 (no preferred arm number)."""
    rng = np.random.default_rng(seed); p = np.zeros_like(g.r)
    for m in range(1, mmax + 1):
        p += np.cos(m * g.phi + rng.uniform(0, 2 * np.pi))
    p *= amp / np.sqrt(mmax / 2)
    rho = g.sig0 * (1 + p * (g.wsponge < 1))
    g.Mass = rho * g.vol; g.Momx = rho * g.vx0 * g.vol; g.Momy = rho * g.vy0 * g.vol
