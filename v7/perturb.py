"""Solenoidal V7-SW seeds. Coordinates are in metres, drift in m/s.

(A, i D, W) multiplies exp(i n (phi-alpha)). Only the analytical
transverse perturbation uses positive flux. All mass integrals include
the signed-flux SOL through the supplied equilibrium or site weights.
"""
from __future__ import annotations

from dataclasses import replace
import json
from pathlib import Path

import numpy as np
from numpy.polynomial import chebyshev

from .baselines import DEFAULT, load_baseline
from .campaign_types import ModeData, SeedSpec
from .legacy import module
from .pressure import RS
from .storage import guard_3d

C = 299792458.0
DX = .01


def _tube(eq):
    """Accept a SOLTube, its linear adapter, or the verified default table."""
    if eq is None:
        return load_baseline(DEFAULT)
    return getattr(eq, "m", eq)


def _taper(r, rw, dx):
    if not 0 < 4*dx < rw:
        raise ValueError("invalid wall layer")
    q = np.clip((r-(rw-4*dx))/(2*dx), 0., 1.)
    return 1-q**3*(10-15*q+6*q*q), -30*q*q*(1-q)**2/(2*dx)


def wall_taper(r, rw, dx=DX):
    """C2 cutoff, flat from Rw-2 dx through the exterior."""
    return _taper(np.asarray(r), rw, dx)[0]


def solenoidal_amplitudes(n, r, rw, A, W, Ar, Wz, dx=DX):
    """Apply the wall envelope to *untapered* profiles and their SI derivatives.

    Return A, D, W. Regular input profiles have factors r**(n-1) and r**n
    respectively, with the remaining radial dependence smooth in r**2.
    """
    if n < 1:
        raise ValueError("positive azimuthal mode required")
    r = np.asarray(r)
    chi, dchi = _taper(r, rw, dx)
    return chi*A, (chi*A+r*(dchi*A+chi*(Ar+Wz)))/n, chi*W


def _basis(g, n, parity, r, z, nr, nz, dx):
    """Radial factors R_A, r dR_A/dr, R_W and axial Z_A, Z_W, dZ_W/dz."""
    if parity not in ("even", "odd") or n < 1 or min(nr, nz) < 1:
        raise ValueError("invalid seed sector or basis")
    chi, dchi = _taper(r, g.rw, dx)
    t = 2*(r/g.rw)**2-1
    # T_j(t), with r dt/dr = 4 (r/Rw)^2. Keep scalar coordinate shapes.
    T = chebyshev.chebvander(t.ravel(), nr-1).reshape(t.shape+(nr,))
    deriv = chebyshev.chebder(np.eye(nr), axis=0)
    rT = (T[..., :len(deriv)] @ deriv) * (4*(r/g.rw)**2)[..., None]
    x = (r/RS)[..., None]
    P = x**(n-1)
    R = P*chi[..., None]*T
    rR = (n-1)*R + P*((r*dchi)[..., None]*T+chi[..., None]*rT)
    k = np.arange(nz)*np.pi/(g.L*RS)
    kz = k + np.pi/(g.L*RS)
    arg = z[..., None]
    if parity == "even":
        Z, H, Hz = np.cos(arg*k), np.sin(arg*kz), kz*np.cos(arg*kz)
    else:
        Z, H, Hz = np.sin(arg*kz), np.cos(arg*k), -k*np.sin(arg*k)
    return R, rR, R*x, Z, H, Hz


def _mode_samples(g, mode):
    """Replay Exp 23 Q2 integration, including axis/wall elimination for raw DOFs."""
    from .linear import V7Equilibrium

    fem = module("fem")
    nr, nz = mode.nr, mode.nz
    if (mode.wall_bc not in ("tied", "slip")
            or not np.allclose([mode.rw_m, mode.lz_m], [g.rw, g.L*RS],
                               rtol=0., atol=1.e-12)):
        raise ValueError("mode geometry or wall mismatch")
    shape = (2*nr+1, 2*nz+1, 3)
    x = np.asarray(mode.x)
    if np.iscomplexobj(x) or not np.isfinite(x).all():
        raise ValueError("expected finite real Q2 (xi_r, eta, xi_z)")
    if x.shape == shape or (x.ndim == 1 and x.size == np.prod(shape)):
        nodal = x.reshape(shape)
    else:
        k = fem.constraints(mode.n, mode.parity, nr, nz, g.periodic)
        if mode.wall_bc == "tied":
            k[-1] = -1
            k = np.unique(k, return_inverse=True)[1].reshape(shape)-1
        if x.shape != (k.max()+1,):
            raise ValueError("Q2 displacement size mismatch")
        nodal = np.append(x, 0.)[k]
    grid = fem.Grid(V7Equilibrium(g), nr, nz, q=6)
    target = (grid.N @ nodal[grid.el]).reshape(-1, 3)
    return grid.r.ravel(), grid.z.ravel(), (grid.w*grid.b["rho"]).ravel(), target


def _fitted(g, r, z, table):
    n = table["n"]
    nr, nz = table["n_r_basis"], table["n_z_harmonics"]
    ca, cw = np.asarray(table["coefficients"], dtype=float)
    if ca.shape != (nr, nz) or cw.shape != ca.shape or not np.isfinite([ca, cw]).all():
        raise ValueError("invalid seed coefficients")
    R, rR, S, Z, H, Hz = _basis(g, n, table["parity"], r, z, nr, nz, table["dx_m"])

    def contract(radial, axial):
        # For site grids use one separable matrix product, never a 3D basis stack.
        if r.ndim == z.ndim == 2 and r.shape[1] == z.shape[0] == 1:
            return radial[:, 0] @ axial[0].T
        return np.sum(radial*axial, axis=-1)

    sw = S @ cw
    A = contract(R @ ca, Z)
    D = (A+contract(rR @ ca, Z)+r*contract(sw, Hz))/n
    return A, D, contract(sw, H)


def _divergence_check(g, table):
    """Independent fourth-order differentiation, including points inside the taper."""
    r = np.r_[np.linspace(.01, g.rw-4.1*DX, 27),
              g.rw-np.linspace(2.1, 3.9, 7)*DX][:, None]
    z = np.linspace(-.94, .94, 23)[None, :]*g.L*RS
    h = 1.e-5
    def diff(dr, dz, component):
        def at(j):
            return _fitted(g, r+j*dr, z+j*dz, table)[component]
        return (at(-2)-8*at(-1)+8*at(1)-at(2))/(12*h)
    A, D, _ = _fitted(g, r, z, table)
    div = diff(h, 0., 0)+(A-table["n"]*D)/r+diff(0., h, 2)
    return float(np.max(abs(div)))


def fit_constrained_seed(eq, mode_data: ModeData, n_r_basis=8, n_z_harmonics=6):
    """Project a real Q2 mode onto exactly solenoidal Chebyshev × Fourier fields.

    The two coefficient matrices are ordered [A, W][radial][harmonic].
    Cosines include the constant mode, sines start at one. The fit keeps
    the signed displacement amplitude. Particle normalization comes later.
    """
    g = _tube(eq)
    n, parity = mode_data.n, mode_data.parity
    r, z, mass, target = _mode_samples(g, mode_data)
    R, rR, S, Z, H, Hz = _basis(g, n, parity, r, z, n_r_basis, n_z_harmonics, DX)
    m = n_r_basis*n_z_harmonics
    design = np.zeros((len(r), 3, 2*m))
    def tensor(a, b):
        return (a[:, :, None]*b[:, None, :]).reshape(len(r), m)
    design[:, 0, :m] = tensor(R, Z)
    design[:, 1, :m] = tensor((R+rR)/n, Z)
    design[:, 1, m:] = tensor(r[:, None]*S/n, Hz)
    design[:, 2, m:] = tensor(S, H)
    w = np.sqrt(mass)[:, None]
    design *= w[:, :, None]
    ref = target*w
    coeff = np.linalg.lstsq(design.reshape(-1, 2*m), ref.ravel(), rcond=None)[0]
    table = dict(n=int(n), parity=parity, baseline_sha=mode_data.baseline_sha,
                 rw_m=float(g.rw), lz_m=float(g.L*RS), dx_m=DX,
                 n_r_basis=int(n_r_basis), n_z_harmonics=int(n_z_harmonics),
                 coefficients=coeff.reshape(2, n_r_basis, n_z_harmonics).tolist())
    fit = np.column_stack(_fitted(g, r, z, table))*w
    a, b = np.sum(ref**2), np.sum(fit**2)
    if not (a > 0 and b > 0):
        raise ValueError("empty displacement or solenoidal projection")
    kz, kz_ref = np.sum(fit[:, 2]**2)/b, np.sum(ref[:, 2]**2)/a
    table.update(mass_overlap=float(np.sum(ref*fit)/np.sqrt(a*b)),
                 kin_z=float(kz), kin_z_target=float(kz_ref),
                 kin_z_error=float(abs(kz-kz_ref)),
                 divergence_max=_divergence_check(g, table))
    return table


def read_fit(path):
    """Read frozen numeric tables without pickle."""
    path = Path(path)
    if path.suffix.lower() == ".npz":
        with np.load(path, allow_pickle=False) as data:
            return {k: data[k].tolist() for k in data.files}
    return json.loads(path.read_text(encoding="utf-8-sig"))


def resolve_fit(spec, table=None):
    """Accept either one fit or verify25.freeze_seeds' combined M1/M2 JSON."""
    if table is None:
        if not spec.fit_path:
            raise ValueError("mode_informed requires a frozen seed fit")
        table = read_fit(spec.fit_path)
    if "coefficients" not in table:
        key = f"M{spec.n}"
        if key not in table:
            raise ValueError(f"missing {key} in frozen seed fits")
        table = table[key]
    return table


def _fit_for(g, spec, table):
    if spec.kind == "zero":
        if spec.n or spec.epsilon or spec.polarity:
            raise ValueError("zero seed requires n=epsilon=polarity=0")
        return None
    if (spec.n not in (1, 2, 3, 4) or spec.parity not in ("even", "odd")
            or not np.isfinite(spec.alpha_deg)):
        raise ValueError("invalid seed sector or orientation")
    if spec.kind == "analytical":
        if (spec.n == 1) != (spec.parity == "odd"):
            raise ValueError("analytical seeds cover 1o, 2e, 3e and 4e")
        return None
    if spec.kind != "mode_informed":
        raise ValueError("unknown seed kind")
    table = resolve_fit(spec, table)
    if (table["n"] != spec.n or table["parity"] != spec.parity or
            not np.allclose([table["rw_m"], table["lz_m"], table["dx_m"]],
                            [g.rw, g.L*RS, DX], rtol=0., atol=1.e-12)):
        raise ValueError("frozen seed geometry or sector mismatch")
    return table


def _flux(g, r, z):
    x = np.minimum(r, g.rw)/RS
    return x*x*g.spl.ev(x, abs(z)/RS)/g.M


def _amplitudes(g, spec, r, z, table):
    """Cylindrical A,D,W on broadcast-compatible coordinates."""
    if table is not None:
        return _fitted(g, r, z, table)
    x = r/RS
    if spec.n == 1:
        bell = np.exp(-x*x)
        k = np.pi/(g.L*RS)
        A = .1*bell*np.sin(k*z)
        W = -x*bell*np.cos(.5*k*z)**2
        Ar = -2*x*A/RS
        Wz = .5*k*x*bell*np.sin(k*z)
        return solenoidal_amplitudes(1, r, g.rw, A, W, Ar, Wz)
    u = _flux(g, r, z)
    up = np.where(r < g.rw, np.maximum(u, 0.), 0.)
    rur = 2*u + x**3*g.spl.ev(np.minimum(r, g.rw)/RS, abs(z)/RS, dx=1)/g.M
    base = x**(spec.n-1)*up**2
    return base*up, base*(up+3*rur/spec.n), np.zeros_like(up)


def _cartesian(spec, phi, axis, A, D, W):
    alpha = np.deg2rad(spec.alpha_deg)
    theta = spec.n*(phi-alpha)
    vr, vt = A*np.cos(theta), -D*np.sin(theta)
    vx = vr*np.cos(phi)-vt*np.sin(phi)
    vy = vr*np.sin(phi)+vt*np.cos(phi)
    # A-D = O(r^2) for n=1. The constant Cartesian term survives on axis.
    if spec.n == 1:
        vx = np.where(axis, A*np.cos(alpha), vx)
        vy = np.where(axis, A*np.sin(alpha), vy)
    return vx, vy, W*np.cos(theta)


def eval_seed(eq, seed_spec: SeedSpec, x, y, z, fit_table=None):
    """Dimensionless Cartesian seed, before polarity, amplitude and normalization."""
    g = _tube(eq)
    table = _fit_for(g, seed_spec, fit_table)
    r, phi = np.hypot(x, y), np.arctan2(y, x)
    z = np.asarray(z, dtype=float)
    if seed_spec.kind == "zero":
        return tuple(np.zeros(np.broadcast(r, z).shape) for _ in range(3))
    return _cartesian(seed_spec, phi, r == 0, *_amplitudes(g, seed_spec, r, z, table))


def shift_proper_velocity(u, dv):
    """Shift a signed thermal proper velocity by a physical velocity (last axis)."""
    u, dv = np.broadcast_arrays(np.asarray(u, dtype=float), np.asarray(dv, dtype=float))
    if not u.ndim or u.shape[-1] != 3 or not np.isfinite(u).all() or not np.isfinite(dv).all():
        raise ValueError("expected finite three-component velocities")
    result = u.copy()
    moving = np.any(dv != 0., axis=-1)
    if np.any(moving):
        thermal = u[moving]
        with np.errstate(over="ignore", invalid="ignore"):
            gamma = np.sqrt(1.+np.sum(thermal**2, axis=-1)/C**2)
            v = thermal/gamma[:, None]+dv[moving]
            v2 = np.sum(v*v, axis=-1)
        if not np.isfinite(gamma).all() or not np.all(v2 < C**2):
            raise ValueError("nonfinite or superluminal velocity")
        result[moving] = v / np.sqrt(1.-v2[:, None]/C**2)
    return result


def _site_grid(axes, weights, allow_large):
    guard_3d(weights.shape, allow_large=allow_large)
    if (tuple(len(a) for a in axes) != weights.shape or not np.isfinite(weights).all()
            or np.min(weights) < 0):
        raise ValueError("invalid particle axes or weights")
    x, y, z = map(np.asarray, axes)
    r, index = np.unique(np.hypot(x[:, None], y), return_inverse=True)
    return r[:, None], z[None, :], index.reshape(len(x), len(y)), np.arctan2(y, x[:, None])


def _site_seed(spec, sites, amplitudes, weights):
    """Gather by unique radius in bounded slabs, in the original site ordering."""
    r, _, index, phi = sites
    velocity = np.empty(weights.shape+(3,))
    for i in range(0, len(index), 8):
        sl = slice(i, i+8)
        idx = index[sl]
        xyz = _cartesian(spec, phi[sl, :, None], r[idx] == 0,
                         *(a[idx] for a in amplitudes))
        for d, v in enumerate(xyz):
            velocity[sl, ..., d] = v
    velocity[weights == 0] = 0.
    return velocity


def _energies(weights, velocity, closed, index):
    """All active drift energy is normalized by closed-region mass."""
    energy = weights*np.einsum("...i,...i->...", velocity, velocity)
    mask = closed[index]
    return float(weights[mask].sum()), float(energy.sum()), float(energy[mask].sum())


def particle_drift(eq, seed_spec: SeedSpec, axes, weights, fit_table=None, *, allow_large=False):
    """Corrected TSC site weights may omit a common cell-volume or pairing factor."""
    from .linear import V7Equilibrium

    g = _tube(eq)
    spec = seed_spec
    table = _fit_for(g, spec, fit_table)
    sites = _site_grid(axes, weights, allow_large)
    va = float(RS/V7Equilibrium(g).tau)
    if spec.kind == "zero":
        return np.zeros(weights.shape+(3,)), dict(C_F=0., va_m_s=va, rms_m_s=0.,
                                                closed_rms_m_s=0., sol_energy_fraction=0.)
    if spec.polarity not in (-1, 1) or not (0 < spec.epsilon < np.inf):
        raise ValueError("invalid drift polarity or amplitude")
    r, z, index, _ = sites
    velocity = _site_seed(spec, sites, _amplitudes(g, spec, r, z, table), weights)
    mass, energy, core = _energies(weights, velocity, _flux(g, r, z) > 0., index)
    if not (mass > 0 and 0 < energy < np.inf):
        raise ValueError("zero closed mass or invalid seed energy")
    cf = float(np.sqrt(mass/energy))
    scale = spec.polarity*spec.epsilon*va*cf
    velocity *= scale
    return velocity, dict(C_F=cf, va_m_s=va, rms_m_s=float(abs(scale)*np.sqrt(energy/mass)),
                          closed_rms_m_s=float(abs(scale)*np.sqrt(core/mass)),
                          sol_energy_fraction=float(max(0., 1.-core/energy)))


def tsc_velocity_moment(weights, velocity, *, allow_large=False):
    """Independently deposit the three first moments (momentum, before division)."""
    from .loading import _independent_deposit

    guard_3d(weights.shape, allow_large=allow_large)
    if (velocity.shape != weights.shape+(3,) or any(n % 2 for n in weights.shape)
            or not np.isfinite(velocity).all()):
        raise ValueError("invalid TSC velocity sample")
    return np.stack([_independent_deposit(weights*velocity[..., k]) for k in range(3)])


def angular_phase_error(eq, seed_spec, axes, weights, recovered, fit_table=None, *,
                        allow_large=False):
    """Signed physical angle error in degrees, modulo 360/n.

    Project the measured TSC momentum onto the deposited in-phase and
    quadrature vector fields. The full Gram matrix accounts for mesh
    anisotropy. In particular, odd transverse components multiply odd
    templates before integrating over z, and the axial signal is retained.
    """
    g = _tube(eq)
    table = _fit_for(g, seed_spec, fit_table)
    if seed_spec.kind == "zero":
        return 0.
    sites = _site_grid(axes, weights, allow_large)
    amplitudes = _amplitudes(g, seed_spec, *sites[:2], table)
    def deposit(v):
        return tsc_velocity_moment(weights, v, allow_large=allow_large).ravel()
    def template(phase):
        spec = replace(seed_spec, alpha_deg=seed_spec.alpha_deg+phase/seed_spec.n)
        return deposit(_site_seed(spec, sites, amplitudes, weights))
    obs = deposit(recovered)
    a, b = template(0.), template(90.)
    cross = a @ b
    gram = np.array([[a @ a, cross], [cross, b @ b]])
    if np.linalg.cond(gram) > 1.e12:
        raise ValueError("unresolved angular templates")
    cs = seed_spec.polarity*np.linalg.solve(gram, [a @ obs, b @ obs])
    if not np.isfinite(cs).all() or not np.any(cs):
        raise ValueError("missing drift projection")
    return float(np.degrees(np.arctan2(cs[1], cs[0]))/seed_spec.n)


def audit_velocity(eq, seed_spec, axes, weights, recovered, fit_table=None, *, allow_large=False):
    """Compare measured physical site means to an independently normalized seed."""
    g = _tube(eq)
    expected, stats = particle_drift(g, seed_spec, axes, weights, fit_table,
                                     allow_large=allow_large)
    if recovered.shape != expected.shape or not np.isfinite(recovered).all():
        raise ValueError("invalid recovered velocities")
    expected -= recovered
    error = float(np.sqrt(np.max(np.einsum("...i,...i->...", expected, expected))))
    del expected
    r, z, index, _ = _site_grid(axes, weights, allow_large)
    mass, energy, _ = _energies(weights, recovered, _flux(g, r, z) > 0., index)
    if not mass > 0:
        raise ValueError("vanishing closed mass")
    rms = float(np.sqrt(energy/mass))
    target = seed_spec.epsilon*stats["va_m_s"]
    # C0's fractional error is undefined. Its exact opposite pairs must cancel.
    rel = abs(rms/target-1.) if target else float(rms != 0.)
    phase = angular_phase_error(g, seed_spec, axes, weights, recovered, fit_table,
                                allow_large=allow_large)
    return dict(velocity_error_m_s=error, rms_m_s=rms, rms_rel=rel,
                phase_error_deg=phase, energy=float(energy))
