"""V7 observation operator. Arrays are (component, meridional point[, n]).
Points in reverse order are exact z reflections, including on the masked grid.
Fourier coefficients use exp(-in phi) and weights omit the common 2 pi.
"""
from __future__ import annotations

from dataclasses import dataclass, fields
from functools import cached_property

import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.optimize import minimize_scalar

from .campaign_types import ModeData

SIGMAS = (0, 25, 50)
SIGNS = {"B": (-1, -1, 1), "N": (1,), "E": (1, 1, -1), "V": (1, 1, -1)}
TOL = 1e-11


@dataclass
class Quadrature:
    shape: tuple[int, int, int]
    dx: float
    r: np.ndarray
    z: np.ndarray
    w: np.ndarray
    nphi: int = 128

    @classmethod
    def mirrored(cls, shape, dx, r, z, w):
        def pair(a, sign=1):
            a = np.ravel(a)
            return np.r_[sign * a[::-1], a]

        if not np.size(w) or np.any(w <= 0):
            raise ValueError("empty or nonpositive quadrature")
        return cls(shape, dx, pair(r), pair(z, -1), pair(w))

    @classmethod
    def cylinder(cls, eq, shape, dx=.01):
        """Fixed u>0 domain only. Never re-mask using the evolving PIC field."""
        if (min(shape[:2]) * dx / 2 < eq.rc or shape[2] % 2
                or not np.isclose(shape[2] * dx / 2, eq.L)):
            raise ValueError("inconsistent equilibrium and cell-centred grid")
        r, z = np.meshgrid(np.arange(dx / 2, eq.rc, dx),
                           (np.arange(shape[2] // 2) + .5) * dx)
        inside = eq.flux(r, z) > 0
        return cls.mirrored(shape, dx, r[inside], z[inside], r[inside] * dx**2)

    @classmethod
    def core(cls, shape, dx=.01):
        """Exp 24 sphere, 64 axial rows and 32 variable-width radial bins."""
        z = (np.arange(32) + .5) * (.8 / 64)
        dr = np.sqrt(.4**2 - z[:, None]**2) / 32
        r = dr * (np.arange(32) + .5)
        return cls.mirrored(shape, dx, r, np.broadcast_to(z[:, None], r.shape),
                            r * dr * (.8 / 64))

    @cached_property
    def trig(self):
        phi = np.arange(self.nphi) * (2 * np.pi / self.nphi)
        return np.cos(phi), np.sin(phi)

    @cached_property
    def indices(self):
        c, s = self.trig
        pos = np.array(np.broadcast_arrays(self.r[:, None] * c, self.r[:, None] * s,
                                            self.z[:, None]))
        return pos / self.dx + (np.array(self.shape)[:, None, None] - 1) / 2

    def samples(self, cartesian):
        """Cubic interpolation of already filtered Cartesian components."""
        v = np.stack([map_coordinates(a, self.indices, order=3, cval=np.nan)
                      for a in cartesian])
        if len(v) >= 3:
            c, s = self.trig
            x, y = v[:2]
            v[0], v[1] = x*c + y*s, y*c - x*s
        if not np.isfinite(v).all():
            raise ValueError("nonfinite quadrature sample")
        return v


def smooth(cartesian, active, sigma_mm, dx=.01):
    """Exp 24 EB normalization. Native active mask is invariant along z."""
    mask = np.asarray(active, dtype=bool)
    if mask.shape != cartesian.shape[1:3] or sigma_mm < 0:
        raise ValueError("invalid EB mask or smoothing width")
    a = np.where(mask[None, :, :, None], cartesian, 0.).astype(float, copy=False)
    if sigma_mm:
        sigma = .001 * sigma_mm / dx
        den = gaussian_filter(mask.astype(float), sigma, mode="constant")
        gaussian_filter(a, (0, sigma, sigma, sigma), mode="nearest", output=a)
        a /= np.maximum(den[:, :, None], 1e-12)
    return a


def observe(cartesian, active, grids, widths=SIGMAS):
    """Share the Cartesian convolution across domains at each width."""
    for mm in widths:
        filtered = smooth(cartesian, active, mm, next(iter(grids.values())).dx)
        for name, q in grids.items():
            if filtered.shape[1:] != q.shape:
                raise ValueError("mismatched observation geometry")
            yield name, mm, q.samples(filtered)
        del filtered


def parity(a, field):
    """Even and odd projectors on a single field or a stack of orders."""
    s = np.array(SIGNS[field])
    if len(a) != len(s):
        raise ValueError("wrong number of components")
    reflected = s.reshape((-1,) + (1,) * (a.ndim - 1)) * a[:, ::-1]
    return (a + reflected) * .5, (a - reflected) * .5


def inner(a, b, w):
    """Conjugate-linear in a. Remaining axes (if present) label orders."""
    return np.einsum("cp...,cp...,p->...", np.conj(a), b, w)


def power(a, w):
    return inner(a, a, w).real


def _closure(total, parts):
    total, parts = np.broadcast_arrays(total, parts)
    if (not np.isfinite(parts).all() or not np.isfinite(total).all()
            or np.any(abs(total - parts) > TOL * total)):
        raise ArithmeticError("Parseval or reflection parity closure failed")


def coefficients(samples, w):
    """Real samples to all positive frequencies, including DC and Nyquist."""
    if samples.shape[-1] % 2:
        raise ValueError("an even azimuthal sample count is required")
    a = np.fft.rfft(samples, axis=-1, norm="forward")
    p = power(a, w)
    direct = np.dot(w, np.mean(np.sum(samples**2, axis=0), axis=-1))
    _closure(direct, p[0] + 2*p[1:-1].sum() + p[-1])
    return a


def parity_power(a, field, w):
    total = power(a, w)
    e, o = (power(x, w) for x in parity(a, field))
    _closure(total, e + o)
    return dict(total=total, even=e, odd=o)


def spectrum(samples, field, w):
    powers = parity_power(coefficients(samples, w), field, w)
    for p in powers.values():
        p[1:-1] *= 2
    return powers


def response(plus, minus, epsilon):
    """Time is the leading axis. Remove each run's own initial field."""
    if epsilon <= 0 or plus.shape != minus.shape:
        raise ValueError("invalid polarity pair")
    return ((plus - plus[0]) - (minus - minus[0])) / (2 * epsilon)


def overlap(template, signal, w):
    scale = np.sqrt(power(template, w) * power(signal, w))
    return inner(template, signal, w).item() / scale if scale else None


def magnetic_overlap(template, signal, w, target):
    if target not in ("even", "odd"):
        raise ValueError(target)
    p = parity_power(signal, "B", w)
    c = overlap(template, signal, w)
    if not power(template, w):
        raise ValueError("empty MHD template")
    return overlap_metrics(c, p["total"], p[target])


def overlap_metrics(c, total, target_power):
    share = target_power / total if total else None
    if c is not None and abs(c)**2 > share + 1e-9:
        raise ArithmeticError("full-field overlap exceeds target-parity bound")
    return dict(C_real=None if c is None else c.real, C_imag=None if c is None else c.imag,
                C_abs=None if c is None else abs(c), parity_fraction=share,
                projected=0. if c is None else abs(c)*np.sqrt(total),
                restricted=abs(c)/np.sqrt(share) if share else None)


def load_mode(path):
    with np.load(path, allow_pickle=False) as f:
        return ModeData(**{k.name: f[k.name] if k.name == "x" else f[k.name].item()
                           for k in fields(ModeData)})


def magnetic_cartesian(mode, eq, shape, dx):
    """Evaluate curl(xi cross B0) via Exp 22's analytic Q2 derivatives."""
    from .legacy import module
    from .linear import _Mode

    if not np.allclose([mode.rw_m, mode.lz_m], [eq.rc, eq.L], rtol=1e-10, atol=0):
        raise ValueError("MHD mode geometry differs from equilibrium")
    nr, nz = mode.nr, mode.nz
    x = mode.x
    nodal = (2*nr+1, 2*nz+1, 3)
    if x.size == np.prod(nodal):
        x = x.reshape(nodal)
    else:
        # Independent DOFs, in the order retained by linear._apply_wall.
        k = module("fem").constraints(mode.n, mode.parity, nr, nz, eq.periodic)
        if mode.wall_bc == "tied":
            k[-1] = -1
            k = np.unique(k, return_inverse=True)[1].reshape(nodal) - 1
        if x.size != k.max() + 1:
            raise ValueError("invalid Q2 displacement vector")
        x = np.append(x, 0.)[k]
    m = _Mode(eq=eq, n=mode.n, parity=mode.parity, nr=nr, nz=nz, rc=eq.rc,
              L=eq.L, conformal=False, x=x)
    i, j, k = (2*np.arange(d) + 1 - d for d in shape)
    r2, inv = np.unique(i[:, None]**2 + j**2, return_inverse=True)
    inv = inv.reshape(shape[:2])
    phi = np.arctan2(j, i[:, None])[..., None]
    c, s = np.cos(phi), np.sin(phi)
    # Exp 22 returns Q_phi / i. Restore i before taking 2 Re(Q exp(in phi)).
    qr, qt, qz = m.eval(np.sqrt(r2[:, None]) * dx/2, k * dx/2)[3:6]
    real = 2*np.cos(mode.n * phi)
    br = qr[inv] * real
    bt = qt[inv] * (-2*np.sin(mode.n * phi))
    return np.stack([br*c - bt*s, br*s + bt*c, qz[inv] * real])


def templates(mode, eq, active, grids):
    q = next(iter(grids.values()))
    cart = magnetic_cartesian(mode, eq, q.shape, q.dx)
    out = {}
    for name, mm, v in observe(cart, active, grids):
        w = grids[name].w
        a = coefficients(v, w)[..., mode.n].copy()
        p = parity_power(a, "B", w)
        _closure(p["total"], p[mode.parity])
        out[name, mm] = a
    return out


def log_fit(t, amplitude, start=.4, end=2.4):
    t, a = np.asarray(t), np.asarray(amplitude)
    use = (t >= start - 1e-12) & (t <= end + 1e-12)
    if use.sum() < 2 or not np.all(a[use] > 0):
        return dict(slope=None, r2=None, efolds=None, historical=False)
    t, y = t[use], np.log(a[use])
    u, v = t - t.mean(), y - y.mean()
    g = np.sum(u*v)/np.sum(u*u)
    ss = np.sum(v*v)
    r2 = 1 - np.sum((v-g*u)**2)/ss if ss else 0.
    gain = y[-1] - y[0]
    return dict(slope=g, r2=r2, efolds=gain, historical=bool(gain >= 2 and r2 >= .98))


def sinh_curve(t, gamma):
    t = np.asarray(t, float)
    return np.sinh(gamma*t)/gamma if gamma else t


def _fit_window(t, a, start):
    use = (t >= start - 1e-12) & (t <= 2.4 + 1e-12)
    t, y = t[use], a[use]
    norm = np.linalg.norm(y)
    if len(t) < 3 or not np.isfinite(norm) or norm == 0:
        return None
    y = y / norm

    def solve(g):
        # Eliminate the linear amplitude analytically at each trial gamma.
        x = sinh_curve(t, g)
        scale = (x @ y) / (x @ x)
        return np.sum((scale*x - y)**2), scale * norm

    linear, linear_scale = solve(0.)
    result = minimize_scalar(lambda g: solve(g)[0], method="bounded",
                             bounds=(0., 50./t.max()), options={"xatol": 1e-11})
    if not result.success:
        raise ArithmeticError(result.message)
    g = result.x if result.fun < linear and linear > 1e-26 else 0.
    err, scale = solve(g)
    return dict(gamma=g, scale=scale, residual=np.sqrt(err),
                linear_scale=linear_scale, linear_residual=np.sqrt(linear),
                reduction=1 - err/linear if linear else 0.)


def fit_sinh(t, amplitude):
    """Fit the projected magnetic magnitude, with t measured from the kick in us."""
    t, a = np.asarray(t), np.asarray(amplitude)
    fit, shifted = (_fit_window(t, a, start) for start in (.4, .8))
    if fit is None:
        fit = dict.fromkeys(("gamma", "scale", "residual", "linear_scale",
                             "linear_residual", "reduction"))
    change = abs(shifted["gamma"]/fit["gamma"] - 1) if fit["gamma"] and shifted else None
    resolved = (change is not None and change <= .2 and fit["residual"] <= .1
                and fit["reduction"] >= .5)
    return dict(**fit, gamma_08=shifted and shifted["gamma"], variation=change,
                resolved=bool(resolved))
