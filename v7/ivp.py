"""Independent Q2 initial-value calculation for a smooth-SOL V7 cylinder.

The velocity is continuous, with real coefficients (a, eta, w) representing
(a, i eta, w) exp(i n phi). The three magnetic components and pressure live
at Gauss points, half a time step behind v. Only the mass matrix is solved.
Inputs can be a loaded SOLTube or its V7 equilibrium adapter.
"""
from dataclasses import dataclass
from time import perf_counter

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from .pressure import DP, MP, MU0, NP, RS

STEPS = (1 / 320, 1 / 640)
WINDOW_LIMIT = .005


def basis(ne, length, order=6):
    """Nodal one-dimensional Q2 values and physical derivatives."""
    t, weights = np.polynomial.legendre.leggauss(order)
    h = length / ne
    cells = np.arange(ne)[:, None]
    x = h * (cells + (1 + t) / 2)
    nodes = (2 * cells + np.arange(3)).ravel()
    gather = sp.eye(2 * ne + 1, format="csr")[nodes]

    def interpolate(columns):
        blocks = sp.kron(sp.eye(ne), np.column_stack(columns), format="csr")
        return blocks @ gather

    value = interpolate((t * (t - 1) / 2, 1 - t*t, t * (t + 1) / 2))
    deriv = interpolate((t - .5, -2*t, t + .5)) * (2 / h)
    return x.ravel(), np.tile(weights * h / 2, ne), value, deriv


def _constraints(nr, nz, n, parity, wall_bc):
    if n not in (1, 2, 3, 4) or parity not in ("even", "odd"):
        raise ValueError("Expected n=1..4 and even or odd symmetry")
    if wall_bc not in ("tied", "slip"):
        raise ValueError("Unknown wall condition")
    free = np.ones((2*nr + 1, 2*nz + 1, 3), bool)
    free[:, [0, -1], 2 if parity == "even" else slice(2)] = False
    free[-1, :, :3 if wall_bc == "tied" else 1] = False
    free[0, :, 1 if n == 1 else 0:] = False
    ids = np.full(free.shape, -1, dtype=int)
    ids[free] = np.arange(free.sum())
    if n == 1:
        ids[0, :, 1] = ids[0, :, 0]  # includes the odd endpoints
    rows = np.flatnonzero(ids >= 0)
    lift = sp.csr_matrix((np.ones(rows.size), (rows, ids.ravel()[rows])),
                         shape=(ids.size, free.sum()))
    return free, lift


def _fields(g, r, z, bc):
    """Evaluate the spline jet directly. Coordinates in m, derivatives in r_s."""
    x, y = r / RS, z / RS
    f, fx, fy, fxx, fxy, fyy = (
        -g.K / bc * g.spl.ev(x, y, dx=i, dy=j)
        for i, j in ((0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)))
    scale = g.rs / RS
    br, bz = -x*fy, 2*f + x*fx
    brr, brz = -scale*(fy + x*fxy), -scale*x*fyy
    bzr, bzz = scale*(3*fx + x*fxx), scale*(2*fy + x*fxy)
    psi0 = g.K * RS**2 * g.M
    u = -r*r * f * bc / psi0
    # Use the same smooth law on both sides of the separatrix.
    rho = g.law.density(u) / NP
    p = g.law.pressure(u) * MU0 / bc**2
    jp = -r * DP * g.law.slope(u) / psi0 * (MU0 * g.rs / bc)
    return br, bz, brr, brz, bzr, bzz, jp, rho, p


def analytical_seed(g, r, z, n, parity):
    """Divergence-free continuum seed sampled on the Q2 velocity nodes."""
    x, y = r / RS, z / RS
    if parity == "even":
        f = g.spl.ev(x, y)
        # The positive-part cutoff belongs to the seed alone (design 1.2).
        up = np.maximum(x*x * f / g.M, 0.)
        ru_r = x*x * (2*f + x*g.spl.ev(x, y, dx=1)) / g.M
        a = x**(n-1) * up**3
        eta = a + (3/n) * x**(n-1) * up**2 * ru_r
        w = np.zeros_like(a)
    else:
        # Design 1.3 with a regular extension to n > 1.
        length = RS * g.L
        h = np.pi * z / length
        q = np.clip((r - g.rw + .04) / .02, 0., 1.)
        chi = 1 - q**3 * (10 - 15*q + 6*q*q)
        dchi = -30*q*q * (1 - q)**2 / .02
        env = x**(n-1) * np.exp(-x*x)
        a = .1 * env * chi * np.sin(h)
        ra_r = (n-1 - 2*x*x)*a + .1 * env * r*dchi * np.sin(h)
        w = -x * env * chi * np.cos(h/2)**2
        w_z = x * env * chi * np.sin(h) * np.pi / (2*length)
        eta = (a + ra_r + r*w_z) / n
    return np.stack((a, eta, w), axis=-1)


@dataclass
class IVPSystem:
    derivative: sp.csr_matrix
    momentum: sp.csr_matrix
    mass: sp.csc_matrix
    solve_mass: object
    lift: sp.csr_matrix
    free: np.ndarray
    v0: np.ndarray
    tau_s: float

    def nodal(self, velocity):
        return (self.lift @ velocity).reshape(self.free.shape)

    def norm(self, v):
        return float(np.sqrt(v @ (self.mass @ v)))


def setup(eq, n=4, parity="even", wall_bc="tied", nr=10, nz=16, order=6, gamma=5/3):
    """Assemble the two first-order maps without forming a stiffness matrix."""
    g = eq if hasattr(eq, "law") else eq.m
    if not g.periodic or g.law.b <= 0:
        raise ValueError("Expected a periodic smooth-SOL equilibrium")
    free, lift = _constraints(nr, nz, n, parity, wall_bc)
    length = RS * g.L
    bc = 2*g.K*g.F[0, 0]
    tau = g.rs * np.sqrt(MU0 * MP * NP) / bc
    r1, wr, R, dR = basis(nr, g.rw, order)
    z1, wz, Z, dZ = basis(nz, length, order)
    r, z = np.repeat(r1, z1.size), np.tile(z1, r1.size)
    # Leave the common volume factor in m^3. Gradients use r_s, time uses tau_A.
    vol = np.kron(wr, wz) * r
    inv_r = g.rs / r
    br, bz, brr, brz, bzr, bzz, jp, rho, p = _fields(g, r, z, bc)
    V = sp.kron(R, Z, format="csr")
    Vr = sp.kron(g.rs*dR, Z, format="csr")
    Vz = sp.kron(R, g.rs*dZ, format="csr")
    U, E, W = (lift[i::3] for i in range(3))
    a, e, w = V @ U, V @ E, V @ W
    ar, az, er, ez = Vr @ U, Vz @ U, Vr @ E, Vz @ E
    wr, wz = Vr @ W, Vz @ W
    d = sp.diags
    div = ar + wz + d(inv_r) @ (a - n*e)
    A = d(bz) @ a - d(br) @ w
    qr = d(bzz) @ a + d(bz) @ az - d(brz) @ w - d(br) @ wz + d(n*br*inv_r) @ e
    qt = d(br) @ er + d(bz) @ ez + d(brr+bzz) @ e
    qz = (-d(bzr) @ a - d(bz) @ ar + d(brr) @ w + d(br) @ wr
          + d(inv_r) @ (d(n*bz) @ e - A))
    dp = -d(gamma*p) @ div - d(jp) @ A
    derivative = sp.vstack((qr, qt, qz, dp), format="csr")
    # -curl(test x B).b + test.(J x b) + div(test) p1. No symmetrization.
    weak = sp.vstack((-qr - d(jp) @ w, -qt, -qz + d(jp) @ a, div), format="csr")
    momentum = (weak.T @ d(np.tile(vol, 4))).tocsr()
    mass = sum(m.T @ d(vol*rho) @ m for m in (a, e, w)).tocsc()
    rr, zz = np.meshgrid(np.linspace(0, g.rw, 2*nr+1),
                         np.linspace(0, length, 2*nz+1), indexing="ij")
    v = analytical_seed(g, rr, zz, n, parity)[free]
    v /= np.sqrt(v @ (mass @ v))
    return IVPSystem(derivative, momentum, mass, splu(mass).solve, lift, free, v, tau)


@dataclass(frozen=True)
class Fit:
    start_tau: float
    stop_tau: float
    gamma_tau: float
    max_abs_log_residual: float


@dataclass(frozen=True)
class Result:
    dt_tau: float
    steps: int
    fits: tuple[Fit, Fit]
    velocity: np.ndarray  # free DOFs at the final integer step

    @property
    def gamma_tau(self):
        return self.fits[-1].gamma_tau

    @property
    def window_rel(self):
        return abs(self.fits[0].gamma_tau / self.gamma_tau - 1) if self.gamma_tau else np.inf


class Leapfrog:
    """Carry the staggered fields forward, including across a possible extension."""

    def __init__(self, system, dt):
        if dt <= 0:
            raise ValueError("dt must be positive")
        self.system, self.dt = system, dt
        self.velocity = system.v0.copy()
        self.bp = np.zeros(system.derivative.shape[0])
        self.steps = 0
        self.samples = [(0., system.norm(self.velocity))]

    def advance(self, steps):
        s, dt = self.system, self.dt
        every = max(1, round(.05 / dt))
        last = self.steps + steps
        for k in range(self.steps + 1, last + 1):
            self.bp += (.5*dt if k == 1 else dt) * (s.derivative @ self.velocity)
            self.velocity += dt * s.solve_mass(s.momentum @ self.bp)
            if k % every == 0 or k == last:
                amp = s.norm(self.velocity)
                if not 0 < amp < 1e100:
                    raise FloatingPointError(f"IVP unstable at {k*dt:g} tau_A")
                self.samples.append((k*dt, amp))
        self.steps = last

    def run_to(self, end):
        last = round(end / self.dt)
        if last < self.steps or abs(last*self.dt - end) > 1e-10:
            raise ValueError("end must be a future integer step")
        self.advance(last - self.steps)
        t, amp = np.asarray(self.samples).T
        fits = []
        for lo, hi in ((end/2, 3*end/4), (3*end/4, end)):
            use = (t >= lo) & (t <= hi)
            if use.sum() < 2:
                raise ValueError("Need two or more samples per growth window")
            y = np.log(amp[use])
            slope, offset = np.polyfit(t[use], y, 1)
            error = np.max(np.abs(y - slope*t[use] - offset))
            fits.append(Fit(lo, hi, float(slope), float(error)))
        return Result(self.dt, self.steps, tuple(fits), self.velocity.copy())


def integrate(system, step=STEPS[0], end=18.):
    return Leapfrog(system, step).run_to(end)


def run_ivp(system, end=18., auto_extend=True):
    """Return pairs of runs, retaining both windows at 18 and (if needed) 36."""
    steppers = [Leapfrog(system, dt) for dt in STEPS]
    first = tuple(s.run_to(end) for s in steppers)
    history = [first]
    if auto_extend and any(r.window_rel > WINDOW_LIMIT for r in first):
        history.append(tuple(s.run_to(2*end) for s in steppers))
    return history


def pilot_ivp(eq, n=4, parity="even", steps=200):
    if steps <= 0:
        raise ValueError("Expected positive pilot steps")
    start = perf_counter()
    system = setup(eq, n, parity)
    run = Leapfrog(system, STEPS[0])
    ready = perf_counter()
    run.advance(steps)
    elapsed = perf_counter() - ready
    return dict(n=n, parity=parity, steps=steps, dt_tau=run.dt, setup_s=ready-start,
                elapsed_s=elapsed, seconds_per_step=elapsed/steps,
                velocity_norm=run.samples[-1][1],
                estimated_four_sectors_s=4*sum(round(18/dt) for dt in STEPS)*elapsed/steps)
