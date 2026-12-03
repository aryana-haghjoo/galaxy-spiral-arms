// Isothermal 2D gas disk on a Cartesian grid: a JavaScript port of spiral_sim.py and formation_sim.py.
// Same MUSCL-Hancock scheme as the Python code (HW2 backbone, adapted from Philip Mocz's finitevolume-python):
// central-difference gradients, slope limiter, half-step predictor, piecewise-linear faces,
// Rusanov flux, conservative update, time-centred source terms, sponge zones.
// Arrays are flat Float64Array of length N*N, indexed [ix*N + iy] like the Python [ix, iy].

(function (root) {
'use strict';

function Disk(opts) {
  const o = Object.assign({
    mode: 'driven',      // 'driven' = imposed spiral potential, rotating frame; 'selfgrav' = Toomre-Q disk, own gravity
    N: 128, Lbox: 1.1, cs: 0.05, F: 0.05, pitch: 20, m: 2, Omega_p: 0.9, rc: 0.05,
    r_in: 0.15, r_out: 1.0, t_ramp: 3.0, courant: 0.4, limiter: true,
    Q: 1.0, soft: null, seed_amp: 0.02, seed: 3,
    gravEvery: 0,        // 0: two gravity solves per step, exactly as the Python code. n >= 1: one solve every n steps, reused in between (faster)
  }, opts || {});
  if (o.mode === 'selfgrav') {
    // formation_sim defaults: no imposed spiral, inertial frame, warmer gas, disk 0.2 < r < 1.0
    o.F = 0; o.Omega_p = 0;
    if (!opts || opts.cs === undefined) o.cs = 0.1;
    if (!opts || opts.r_in === undefined) o.r_in = 0.2;
  }
  Object.assign(this, o);
  const N = this.N, NN = N * N;
  this.dx = 2 * this.Lbox / N;
  this.vol = this.dx * this.dx;
  this.cot_i = 1 / Math.tan(this.pitch * Math.PI / 180);
  this.eps = this.m > 0 ? this.F / (this.m * this.cot_i) : 0;

  const A = () => new Float64Array(NN);
  this.X = A(); this.Y = A(); this.r = A(); this.phi = A(); this.vc = A();
  this.wsponge = A(); this.taper = A(); this.psi = A();
  this.rho0 = A(); this.vx0 = A(); this.vy0 = A();
  for (let i = 0; i < N; i++) for (let j = 0; j < N; j++) {
    const k = i * N + j;
    const x = -this.Lbox + (i + 0.5) * this.dx, y = -this.Lbox + (j + 0.5) * this.dx;
    const r = Math.hypot(x, y), ph = Math.atan2(y, x);
    this.X[k] = x; this.Y[k] = y; this.r[k] = r; this.phi[k] = ph;
    this.vc[k] = r / Math.sqrt(r * r + this.rc * this.rc);
    const w_in = Math.min(Math.max((this.r_in + 0.05 - r) / 0.05, 0), 1);
    const w_out = Math.min(Math.max((r - this.r_out) / 0.05, 0), 1);
    this.wsponge[k] = Math.max(w_in, w_out);
    this.taper[k] = 1 / (1 + Math.pow(this.r_in / Math.max(r, 1e-6), 4));
    this.psi[k] = this.m * ph + this.m * this.cot_i * Math.log(Math.max(r, 1e-6));
  }

  if (this.mode === 'selfgrav') this._initSelfGrav();
  else {
    for (let k = 0; k < NN; k++) {
      const vphi = this.vc[k] - this.Omega_p * this.r[k];
      this.rho0[k] = 1;
      this.vx0[k] = -vphi * Math.sin(this.phi[k]);
      this.vy0[k] = vphi * Math.cos(this.phi[k]);
    }
  }
  // work arrays
  this.Mass = A(); this.Momx = A(); this.Momy = A();
  this._w = {};
  for (const name of ['rho','vx','vy','rdx','rdy','udx','udy','wdx','wdy','rp','up','wp','ax','ay',
                      'rXL','rXR','rYL','rYR','uXL','uXR','uYL','uYR','wXL','wXR','wYL','wYR',
                      'fMX','fMxX','fMyX','fMY','fMyY','fMxY','gx','gy','tmp'])
    this._w[name] = A();
  this.reset();
}

Disk.prototype._initSelfGrav = function () {
  const N = this.N, NN = N * N, cs = this.cs, rc = this.rc;
  this.sig0 = new Float64Array(NN);
  const lnS = new Float64Array(NN);
  let sigmin = Infinity;
  const sigQ = new Float64Array(NN), tap = new Float64Array(NN);
  for (let k = 0; k < NN; k++) {
    const r = Math.max(this.r[k], 1e-6);
    const Om = this.vc[k] / r;
    const dvc = rc * rc / Math.pow(r * r + rc * rc, 1.5);
    const kappa = Math.sqrt(2 * Om * (Om + dvc));
    sigQ[k] = cs * kappa / (Math.PI * this.Q);
    tap[k] = 1 / (1 + Math.exp(-(r - (this.r_in + 0.08)) / 0.04)) / (1 + Math.exp((r - (this.r_out - 0.12)) / 0.04));
    if (sigQ[k] < sigmin) sigmin = sigQ[k];
  }
  for (let k = 0; k < NN; k++) { this.sig0[k] = sigQ[k] * tap[k] + 1e-3 * sigmin; lnS[k] = Math.log(this.sig0[k]); }
  const gx = new Float64Array(NN), gy = new Float64Array(NN);
  gradient(lnS, gx, gy, N, this.dx);
  for (let k = 0; k < NN; k++) {
    const dlnS = this.X[k] * gx[k] + this.Y[k] * gy[k];
    const v2 = this.vc[k] * this.vc[k];
    const vphi = Math.sqrt(Math.max(v2 + cs * cs * dlnS, 0.05 * v2));
    this.rho0[k] = this.sig0[k];
    this.vx0[k] = -vphi * Math.sin(this.phi[k]);
    this.vy0[k] = vphi * Math.cos(this.phi[k]);
  }
  // softened Green's function on the doubled grid (isolated boundaries), transformed once
  this.softening = this.soft != null ? this.soft : 0.0172;   // = 2 cells at N = 256, as in the Python runs
  const N2 = 2 * N;
  this.fft = new FFT2(N2);
  const gre = new Float64Array(N2 * N2), gim = new Float64Array(N2 * N2);
  for (let i = 0; i < N2; i++) for (let j = 0; j < N2; j++) {
    const di = (i < N ? i : i - N2) * this.dx, dj = (j < N ? j : j - N2) * this.dx;
    gre[i * N2 + j] = -1 / Math.sqrt(di * di + dj * dj + this.softening * this.softening);
  }
  this.fft.forward(gre, gim, N2);
  this.green_re = gre; this.green_im = gim;
  this.pad_re = new Float64Array(N2 * N2); this.pad_im = new Float64Array(N2 * N2);
  this.pot = new Float64Array(NN);
};

Disk.prototype.reset = function () {
  const NN = this.N * this.N;
  for (let k = 0; k < NN; k++) {
    this.Mass[k] = this.rho0[k] * this.vol;
    this.Momx[k] = this.rho0[k] * this.vx0[k] * this.vol;
    this.Momy[k] = this.rho0[k] * this.vy0[k] * this.vol;
  }
  this.t = 0; this.nstep = 0;
  if (this.mode === 'selfgrav') this.seedModes(this.seed_amp, 12, this.seed);
};

// random-phase seed in m = 1..mmax (formation_experiments.seed_modes)
Disk.prototype.seedModes = function (amp, mmax, seed) {
  const rand = mulberry32(seed);
  const phases = []; for (let m = 1; m <= mmax; m++) phases.push(rand() * 2 * Math.PI);
  const norm = amp / Math.sqrt(mmax / 2), NN = this.N * this.N;
  for (let k = 0; k < NN; k++) {
    let p = 0;
    for (let m = 1; m <= mmax; m++) p += Math.cos(m * this.phi[k] + phases[m - 1]);
    const rho = this.sig0[k] * (1 + p * norm * (this.wsponge[k] < 1 ? 1 : 0));
    this.Mass[k] = rho * this.vol; this.Momx[k] = rho * this.vx0[k] * this.vol; this.Momy[k] = rho * this.vy0[k] * this.vol;
  }
};

// add a Gaussian lump of gas at (x, y), moving with the local flow
Disk.prototype.poke = function (x, y, amp, width) {
  const NN = this.N * this.N;
  for (let k = 0; k < NN; k++) {
    if (this.wsponge[k] >= 1) continue;
    const d2 = (this.X[k] - x) ** 2 + (this.Y[k] - y) ** 2;
    const f = 1 + amp * Math.exp(-d2 / (2 * width * width));
    this.Mass[k] *= f; this.Momx[k] *= f; this.Momy[k] *= f;
  }
};

Disk.prototype.primitives = function (rho, vx, vy) {
  const NN = this.N * this.N, vol = this.vol;
  for (let k = 0; k < NN; k++) {
    rho[k] = this.Mass[k] / vol;
    vx[k] = this.Momx[k] / this.Mass[k];
    vy[k] = this.Momy[k] / this.Mass[k];
  }
};

Disk.prototype.density = function (out) {
  out = out || new Float64Array(this.N * this.N);
  for (let k = 0; k < out.length; k++) out[k] = this.Mass[k] / this.vol;
  return out;
};

// external acceleration: fixed galaxy potential + imposed spiral + rotating-frame terms
Disk.prototype.accel = function (vx, vy, t, ax, ay) {
  const NN = this.N * this.N, rc2 = this.rc * this.rc, Op = this.Omega_p;
  const amp = this.eps * Math.min(t / this.t_ramp, 1);
  for (let k = 0; k < NN; k++) {
    const X = this.X[k], Y = this.Y[k], r = Math.max(this.r[k], 1e-6);
    const g0 = -r / (r * r + rc2);
    let gx = g0 * X / r, gy = g0 * Y / r;
    if (amp !== 0) {
      const s = amp * Math.sin(this.psi[k]) * this.taper[k];
      const gr = s * this.m * this.cot_i / r, gp = s * this.m / r;
      const c = X / r, sn = Y / r;
      gx += gr * c - gp * sn; gy += gr * sn + gp * c;
    }
    if (Op !== 0) { gx += 2 * Op * vy[k] + Op * Op * X; gy += -2 * Op * vx[k] + Op * Op * Y; }
    ax[k] = gx; ay[k] = gy;
  }
};

// gravity of the non-axisymmetric part of the disk (G = 1), zero-padded FFT convolution
Disk.prototype.sgAccel = function (rho, gx, gy) {
  const N = this.N, N2 = 2 * N, h = N, re = this.pad_re, im = this.pad_im, vol = this.vol;
  for (let i = 0; i < N; i++) {
    const o = i * N2, q = i * N;
    for (let j = 0; j < N; j++) re[o + j] = (rho[q + j] - this.sig0[q + j]) * vol;
    for (let j = N; j < N2; j++) re[o + j] = 0;
  }
  this.fft.forwardReal(re, im, N);
  const Gr = this.green_re, Gi = this.green_im;
  for (let i = 0; i < N2; i++) for (let k = 0; k <= h; k++) {
    const p = i * N2 + k, a = re[p], b = im[p];
    re[p] = a * Gr[p] - b * Gi[p]; im[p] = a * Gi[p] + b * Gr[p];
  }
  this.fft.inverseReal(re, im, N);
  const pot = this.pot;
  for (let i = 0; i < N; i++) for (let j = 0; j < N; j++) pot[i * N + j] = re[i * N2 + j];
  gradient(pot, gx, gy, N, this.dx);
  for (let k = 0; k < N * N; k++) { gx[k] = -gx[k]; gy[k] = -gy[k]; }
};

Disk.prototype.accelFull = function (rho, vx, vy, t, ax, ay, reuse) {
  this.accel(vx, vy, t, ax, ay);
  if (this.mode === 'selfgrav') {
    const w = this._w;
    if (!reuse) this.sgAccel(rho, w.gx, w.gy);
    for (let k = 0; k < ax.length; k++) { ax[k] += w.gx[k]; ay[k] += w.gy[k]; }
  }
};

Disk.prototype.step = function (dt_max) {
  const N = this.N, NN = N * N, cs = this.cs, cs2 = cs * cs, dx = this.dx, w = this._w;
  const rho = w.rho, vx = w.vx, vy = w.vy;
  this.primitives(rho, vx, vy);
  let dtmin = Infinity;
  for (let k = 0; k < NN; k++) {
    const d = dx / (cs + Math.sqrt(vx[k] * vx[k] + vy[k] * vy[k]));
    if (d < dtmin) dtmin = d;
  }
  const dt = Math.min(this.courant * dtmin, dt_max === undefined ? Infinity : dt_max);

  gradient(rho, w.rdx, w.rdy, N, dx);
  gradient(vx, w.udx, w.udy, N, dx);
  gradient(vy, w.wdx, w.wdy, N, dx);
  if (this.limiter) {
    slopeLimit(rho, w.rdx, w.rdy, N, dx);
    slopeLimit(vx, w.udx, w.udy, N, dx);
    slopeLimit(vy, w.wdx, w.wdy, N, dx);
  }
  this.accelFull(rho, vx, vy, this.t, w.ax, w.ay, this.gravEvery > 0 && this.nstep % this.gravEvery !== 0);
  for (let k = 0; k < NN; k++) {
    const r = rho[k], u = vx[k], v = vy[k];
    w.rp[k] = r - 0.5 * dt * (u * w.rdx[k] + r * w.udx[k] + v * w.rdy[k] + r * w.wdy[k]);
    w.up[k] = u - 0.5 * dt * (u * w.udx[k] + v * w.udy[k] + cs2 * w.rdx[k] / r - w.ax[k]);
    w.wp[k] = v - 0.5 * dt * (u * w.wdx[k] + v * w.wdy[k] + cs2 * w.rdy[k] / r - w.ay[k]);
  }
  toFaces(w.rp, w.rdx, w.rdy, N, dx, w.rXL, w.rXR, w.rYL, w.rYR);
  toFaces(w.up, w.udx, w.udy, N, dx, w.uXL, w.uXR, w.uYL, w.uYR);
  toFaces(w.wp, w.wdx, w.wdy, N, dx, w.wXL, w.wXR, w.wYL, w.wYR);
  rusanov(w.rXL, w.rXR, w.uXL, w.uXR, w.wXL, w.wXR, cs, w.fMX, w.fMxX, w.fMyX);
  rusanov(w.rYL, w.rYR, w.wYL, w.wYR, w.uYL, w.uYR, cs, w.fMY, w.fMyY, w.fMxY);
  applyFluxes(this.Mass, w.fMX, w.fMY, N, dx, dt);
  applyFluxes(this.Momx, w.fMxX, w.fMxY, N, dx, dt);
  applyFluxes(this.Momy, w.fMyX, w.fMyY, N, dx, dt);

  this.accelFull(w.rp, w.up, w.wp, this.t + 0.5 * dt, w.ax, w.ay, this.gravEvery > 0);
  const vol = this.vol;
  for (let k = 0; k < NN; k++) {
    this.Momx[k] += dt * w.rp[k] * w.ax[k] * vol;
    this.Momy[k] += dt * w.rp[k] * w.ay[k] * vol;
  }
  // sponge zones
  for (let k = 0; k < NN; k++) {
    const f = Math.min(Math.max(this.wsponge[k] * dt / 0.05, 0), 1);
    if (f === 0) continue;
    let r = this.Mass[k] / vol, u = this.Momx[k] / this.Mass[k], v = this.Momy[k] / this.Mass[k];
    r += f * (this.rho0[k] - r); u += f * (this.vx0[k] - u); v += f * (this.vy0[k] - v);
    this.Mass[k] = r * vol; this.Momx[k] = r * u * vol; this.Momy[k] = r * v * vol;
  }
  this.t += dt; this.nstep++;
  return dt;
};

Disk.prototype.run = function (tEnd) { while (this.t < tEnd - 1e-12) this.step(tEnd - this.t); };

// |A_m| = |sum dSigma e^{-i m phi}| / sum Sigma_0 over r1 < r < r2  (formation_sim.mode_amps)
Disk.prototype.modeAmps = function (r1, r2, mmax) {
  r1 = r1 || 0.3; r2 = r2 || 0.8; mmax = mmax || 10;
  const key = r1 + ',' + r2 + ',' + mmax;
  if (!this._ma || this._ma.key !== key) {          // cache the annulus cells and their cos/sin(m phi)
    const cells = []; for (let k = 0; k < this.N * this.N; k++) if (this.r[k] > r1 && this.r[k] < r2) cells.push(k);
    const nc = cells.length, cs = new Float64Array(nc * (mmax + 1)), sn = new Float64Array(nc * (mmax + 1));
    cells.forEach((k, c) => { for (let m = 0; m <= mmax; m++) { cs[c * (mmax + 1) + m] = Math.cos(m * this.phi[k]); sn[c * (mmax + 1) + m] = Math.sin(m * this.phi[k]); } });
    this._ma = { key, cells: Int32Array.from(cells), cs, sn };
  }
  const { cells, cs, sn } = this._ma, base = this.mode === 'selfgrav' ? this.sig0 : this.rho0, M1 = mmax + 1;
  const re = new Float64Array(M1), im = new Float64Array(M1);
  let norm = 0;
  for (let c = 0; c < cells.length; c++) {
    const k = cells[c], d = this.Mass[k] / this.vol - base[k], o = c * M1;
    norm += base[k];
    for (let m = 0; m <= mmax; m++) { re[m] += d * cs[o + m]; im[m] -= d * sn[o + m]; }
  }
  const out = new Float64Array(M1);
  for (let m = 0; m <= mmax; m++) out[m] = Math.hypot(re[m], im[m]) / norm;
  return out;
};

// swing-amplifier arm number, m = 2 pi r / (2 lambda_crit), flat rotation curve
Disk.prototype.mPredicted = function (r) {
  r = r || 0.6;
  const k = Math.SQRT2 / r, sig = this.cs * k / (Math.PI * this.Q), lam = 4 * Math.PI * Math.PI * sig / (k * k);
  return 2 * Math.PI * r / (2 * lam);
};

// resonance radii for the driven mode, from Omega(r) and kappa(r) of the model rotation curve
Disk.prototype.resonances = function () {
  const rc = this.rc, Op = this.Omega_p, m = this.m;
  const Om = r => 1 / Math.sqrt(r * r + rc * rc);
  const kap = r => { const om = Om(r), dv = rc * rc / Math.pow(r * r + rc * rc, 1.5); return Math.sqrt(2 * om * (om + dv)); };
  // outermost sign change of f on (0, rmax], refined by bisection. A scan is needed because with a
  // solid-body core Omega - kappa/m rises from below zero, peaks, then falls again.
  const root = (f, a, b) => {
    let hit = null; const n = 4000;
    for (let i = 0; i < n; i++) {
      const r0 = a + (b - a) * i / n, r1 = a + (b - a) * (i + 1) / n;
      if (f(r0) > 0 && f(r1) <= 0) hit = [r0, r1];
    }
    if (!hit) return null;
    let [lo, hi] = hit;
    for (let i = 0; i < 60; i++) { const c = 0.5 * (lo + hi); if (f(c) > 0) lo = c; else hi = c; }
    return 0.5 * (lo + hi);
  };
  return {
    ilr: root(r => Om(r) - kap(r) / m - Op, 1e-3, 5),
    cr: root(r => Om(r) - Op, 1e-3, 50),
    olr: root(r => Om(r) + kap(r) / m - Op, 1e-3, 50),
  };
};

// ---- HW2 numerical routines (kh_sim.py), periodic in both directions --------------
// Index tables replace np.roll: P[i] = i+1, M[i] = i-1 (wrapping), cached per grid size.
const NB = {};
function nb(N) {
  if (!NB[N]) { const P = new Int32Array(N), M = new Int32Array(N); for (let i = 0; i < N; i++) { P[i] = (i + 1) % N; M[i] = (i - 1 + N) % N; } NB[N] = { P, M }; }
  return NB[N];
}

function gradient(f, fdx, fdy, N, dx) {
  const h = 1 / (2 * dx), { P, M } = nb(N);
  for (let i = 0; i < N; i++) {
    const oP = P[i] * N, oM = M[i] * N, o = i * N;
    for (let j = 0; j < N; j++) {
      fdx[o + j] = (f[oP + j] - f[oM + j]) * h;
      fdy[o + j] = (f[o + P[j]] - f[o + M[j]]) * h;
    }
  }
}

// minmod-like limiter, identical arithmetic to kh_sim.slope_limit
function slopeLimit(f, fdx, fdy, N, dx) {
  const { P, M } = nb(N), idx = 1 / dx;
  for (let i = 0; i < N; i++) {
    const oP = P[i] * N, oM = M[i] * N, o = i * N;
    for (let j = 0; j < N; j++) {
      const k = o + j, fk = f[k];
      let g = fdx[k], e, v;
      e = g === 0 ? 1e-8 : g; v = ((fk - f[oM + j]) * idx) / e; g = (v < 0 ? 0 : v > 1 ? 1 : v) * g;
      e = g === 0 ? 1e-8 : g; v = (-(fk - f[oP + j]) * idx) / e; g = (v < 0 ? 0 : v > 1 ? 1 : v) * g;
      fdx[k] = g;
      g = fdy[k];
      e = g === 0 ? 1e-8 : g; v = ((fk - f[o + M[j]]) * idx) / e; g = (v < 0 ? 0 : v > 1 ? 1 : v) * g;
      e = g === 0 ? 1e-8 : g; v = (-(fk - f[o + P[j]]) * idx) / e; g = (v < 0 ? 0 : v > 1 ? 1 : v) * g;
      fdy[k] = g;
    }
  }
}

// XL = state on the +x side of the face (from cell i+1), XR = state on the -x side (from cell i)
function toFaces(f, fdx, fdy, N, dx, XL, XR, YL, YR) {
  const h = 0.5 * dx, { P } = nb(N);
  for (let i = 0; i < N; i++) {
    const oP = P[i] * N, o = i * N;
    for (let j = 0; j < N; j++) {
      const k = o + j, kx = oP + j, ky = o + P[j];
      XL[k] = f[kx] - fdx[kx] * h;
      XR[k] = f[k] + fdx[k] * h;
      YL[k] = f[ky] - fdy[ky] * h;
      YR[k] = f[k] + fdy[k] * h;
    }
  }
}

function rusanov(rL, rR, uL, uR, wL, wR, cs, fM, fMu, fMw) {
  const cs2 = cs * cs;
  for (let k = 0; k < rL.length; k++) {
    const a = rL[k], b = rR[k], ua = uL[k], ub = uR[k], wa = wL[k], wb = wR[k];
    const C = cs + Math.max(Math.abs(ua), Math.abs(ub));
    fM[k] = 0.5 * (a * ua + b * ub) - 0.5 * C * (a - b);
    fMu[k] = 0.5 * (a * ua * ua + cs2 * a + b * ub * ub + cs2 * b) - 0.5 * C * (a * ua - b * ub);
    fMw[k] = 0.5 * (a * ua * wa + b * ub * wb) - 0.5 * C * (a * wa - b * wb);
  }
}

function applyFluxes(F, fX, fY, N, dx, dt) {
  const c = dt * dx, { M } = nb(N);
  for (let i = 0; i < N; i++) {
    const oM = M[i] * N, o = i * N;
    for (let j = 0; j < N; j++) {
      const k = o + j;
      F[k] -= c * (fX[k] - fX[oM + j]) + c * (fY[k] - fY[o + M[j]]);
    }
  }
}

// ---- radix-2 complex FFT on an n x n grid ------------------------------------------
function FFT2(n) {
  this.n = n;
  this.levels = Math.round(Math.log2(n));
  this.cos = new Float64Array(n / 2); this.sin = new Float64Array(n / 2);
  for (let i = 0; i < n / 2; i++) { this.cos[i] = Math.cos(2 * Math.PI * i / n); this.sin[i] = Math.sin(2 * Math.PI * i / n); }
  this.rev = new Uint32Array(n);
  for (let i = 0; i < n; i++) { let r = 0; for (let b = 0; b < this.levels; b++) r |= ((i >>> b) & 1) << (this.levels - 1 - b); this.rev[i] = r; }
  this.br = new Float64Array(n); this.bi = new Float64Array(n);
}
// in-place 1D transform of n values at re[off + s*i]
FFT2.prototype._1d = function (re, im, off, s, inv) {
  const n = this.n, br = this.br, bi = this.bi, rev = this.rev, C = this.cos, S = this.sin;
  for (let i = 0; i < n; i++) { const r = rev[i]; br[r] = re[off + s * i]; bi[r] = im[off + s * i]; }
  const sg = inv ? 1 : -1;
  for (let size = 2; size <= n; size <<= 1) {
    const half = size >>> 1, step = n / size;
    for (let i = 0; i < n; i += size) for (let j = 0, t = 0; j < half; j++, t += step) {
      const a = i + j, b = a + half;
      const wr = C[t], wi = sg * S[t];
      const xr = br[b] * wr - bi[b] * wi, xi = br[b] * wi + bi[b] * wr;
      br[b] = br[a] - xr; bi[b] = bi[a] - xi; br[a] += xr; bi[a] += xi;
    }
  }
  const sc = inv ? 1 / n : 1;
  for (let i = 0; i < n; i++) { re[off + s * i] = br[i] * sc; im[off + s * i] = bi[i] * sc; }
};
// forward 2D. Only rows [0, nRows) are non-zero on input, so only those need the first (along-row) pass.
FFT2.prototype.forward = function (re, im, nRows) {
  const n = this.n; nRows = nRows || n;
  for (let i = 0; i < nRows; i++) this._1d(re, im, i * n, 1, false);
  for (let j = 0; j < n; j++) this._1d(re, im, j, n, false);
};
// inverse 2D. Only rows [0, nRows) are needed on output, so only those get the last (along-row) pass.
FFT2.prototype.inverse = function (re, im, nRows) {
  const n = this.n; nRows = nRows || n;
  for (let j = 0; j < n; j++) this._1d(re, im, j, n, true);
  for (let i = 0; i < nRows; i++) this._1d(re, im, i * n, 1, true);
};

// Real-input 2D transform for the gravity solve. Input: rows [0, nRows) of re are real data (rest zero).
// Two real rows are packed into one complex FFT, and only columns 0..n/2 are kept (the rest follow by
// Hermitian symmetry), so this costs about half of forward() + inverse().
FFT2.prototype.forwardReal = function (re, im, nRows) {
  const n = this.n, h = n / 2, zr = this.zr || (this.zr = new Float64Array(n)), zi = this.zi || (this.zi = new Float64Array(n));
  for (let a = 0; a < nRows; a += 2) {
    const oa = a * n, ob = oa + n;
    for (let j = 0; j < n; j++) { zr[j] = re[oa + j]; zi[j] = re[ob + j]; }
    this._1d(zr, zi, 0, 1, false);
    for (let k = 0; k <= h; k++) {
      const nk = (n - k) % n, Zr = zr[k], Zi = zi[k], Nr = zr[nk], Ni = zi[nk];
      re[oa + k] = 0.5 * (Zr + Nr); im[oa + k] = 0.5 * (Zi - Ni);
      re[ob + k] = 0.5 * (Zi + Ni); im[ob + k] = -0.5 * (Zr - Nr);
    }
  }
  for (let i = nRows; i < n; i++) for (let k = 0; k <= h; k++) { re[i * n + k] = 0; im[i * n + k] = 0; }
  for (let k = 0; k <= h; k++) this._1d(re, im, k, n, false);
};
// Inverse of forwardReal: needs columns 0..n/2, returns real rows [0, nRows) in re.
FFT2.prototype.inverseReal = function (re, im, nRows) {
  const n = this.n, h = n / 2, zr = this.zr || (this.zr = new Float64Array(n)), zi = this.zi || (this.zi = new Float64Array(n));
  for (let k = 0; k <= h; k++) this._1d(re, im, k, n, true);
  for (let a = 0; a < nRows; a += 2) {
    const oa = a * n, ob = oa + n;
    for (let k = 0; k < n; k++) {
      let ar, ai, br, bi;
      if (k <= h) { ar = re[oa + k]; ai = im[oa + k]; br = re[ob + k]; bi = im[ob + k]; }
      else { const q = n - k; ar = re[oa + q]; ai = -im[oa + q]; br = re[ob + q]; bi = -im[ob + q]; }
      zr[k] = ar - bi; zi[k] = ai + br;          // Z = A + i B
    }
    this._1d(zr, zi, 0, 1, true);
    for (let j = 0; j < n; j++) { re[oa + j] = zr[j]; re[ob + j] = zi[j]; }
  }
};

function mulberry32(a) {
  return function () { a |= 0; a = a + 0x6D2B79F5 | 0; let t = Math.imul(a ^ a >>> 15, 1 | a); t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; };
}

root.Disk = Disk; root.FFT2 = FFT2; root.mulberry32 = mulberry32;
})(typeof module !== 'undefined' ? module.exports : window);
