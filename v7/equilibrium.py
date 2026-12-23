"""Axisymmetric periodic cylinder. Reuse E13's elliptic solve and E16/E18 drivers."""
from functools import lru_cache
from io import BytesIO

import numpy as np
from scipy.interpolate import CubicSpline, RectBivariateSpline
from scipy.optimize import brentq, minimize_scalar

from .legacy import module, bind
from .pressure import RS, DP, MU0, HillLaw, law_for

Tube = module('design').Tube
MODES = ('natural', 'fixed_unshaped', 'fixed_shaped')


class EquilibriumError(RuntimeError):
    pass


class SOLTube(Tube):
    """Hook the source callback shared by both historical nonlinear iterations."""
    def __init__(self, rw, N, E, law, nr=None):
        # Doubling both dimensions on every level. Same near-wall mesh as E17/18.
        # Cap radial points per Rs in the far cylinder to keep F below 2.5 MB.
        nr = nr or round((1.3 if rw <= .56 else 1.4375)*N)
        super().__init__(rw, N=N, E=E, L=2., periodic=True, nr0=nr)
        self.law = law
        self.j = self.x[:, None]**2
        self.converged = False
        self.mode = 'fixed_shaped'

    def peak(self, F):
        # Continuous midplane O point; reject additional extrema in diagnostics.
        y = self.x**2 * F[:, 0]
        i = int(np.argmax(y))
        if i == 0 or i == len(y)-1 or not np.isfinite(y[i]):
            raise EquilibriumError('lost the interior O point')
        curve = CubicSpline(self.x, F[:, 0])
        opt = minimize_scalar(lambda x: -x*x*curve(x),
                              bounds=(self.x[i-1], self.x[i+1]), method='bounded',
                              options={'xatol': 1.e-12})
        if not opt.success or not -opt.fun > 0:
            raise EquilibriumError('invalid O-point flux')
        return float(opt.x), float(-opt.fun)

    def fraction(self, F):
        if isinstance(self.law, HillLaw):
            return super().fraction(F)
        self.xo, self.M = self.peak(F)
        return self.law.slope(self.j*F/self.M)

    def finish(self, mode):
        self.mode = mode
        if not np.isfinite(self.F).all() or not 0 <= self.err < 3.e-12:
            raise EquilibriumError(f'fixed-point residual {self.err:.3g}')
        self.spl = RectBivariateSpline(self.x, self.z, self.F)
        self.xo, self.M = self.peak(self.F)
        self.K = np.sqrt(MU0*DP/self.M)
        self.S = self.fraction(self.F)
        self.rs = RS * brentq(CubicSpline(self.x, self.F[:, 0]), self.xo, self.x[-1])
        self.zs = RS * brentq(CubicSpline(self.z, self.F[0]), 0., self.L)
        self.converged = True
        return self

    def solve(self):
        super().solve()
        # E13 stops after 180 attempts even if the last update was not accepted.
        return self.finish('fixed_shaped')


def _shaped(rw, E, N, law, nr=None):
    g = SOLTube(rw, N, E, law, nr)
    # E17/E18 solve a discrete homogeneous Bessel harmonic at L=2, normalized to
    # one at the wall. Only the Tube constructor varies with E, radius and law.
    driver = bind(module('solve17' if E==1. else 'solve18').equilibrium,
                  Tube=lambda *args, **kw: g)
    return driver(N)


def _plain(rw, E, N, law, nr=None):
    if E != 1.5:
        raise ValueError('E16 fixed axial null is at E=1.5')
    g = SOLTube(rw, N, E, law, nr)
    g.H.fill(0.)
    driver = bind(module('solve16').natural, Tube=lambda *args, **kw: g)
    driver(rw, N, 160)
    if not g.err < 1.e-12:
        raise EquilibriumError('unshaped iteration limit reached')
    return g.finish('fixed_unshaped')


@lru_cache(maxsize=32)
def matched_radius(N, b):
    """Only scalars are cached. Continue the same branch between levels."""
    law = law_for(b)

    def mismatch(r):
        # A=0 has the same fixed point as an unshaped cylinder.
        return float(_shaped(r, 1.5, N, law, round(1.3*N)).A)

    center = matched_radius(N//2, b) if N > 80 and N % 2 == 0 else .522
    samples = {}
    for d in (.002 if N > 80 else .04, .02, .06, .11, .17, .24, .31):
        for r in (max(.405, center-d), center+d):
            if r not in samples:
                try:
                    samples[r] = mismatch(r)
                except (ValueError, ArithmeticError, EquilibriumError, np.linalg.LinAlgError):
                    continue
        for lo, hi in zip(sorted(samples), sorted(samples)[1:]):
            if samples[lo]*samples[hi] <= 0:
                return brentq(mismatch, lo, hi, xtol=1.e-11)
    raise EquilibriumError('no natural-wall bracket on the continued branch')


def solve(rw, E, law, N=80, mode='fixed_shaped'):
    if mode not in MODES or E not in (1., 1.5) or not RS < rw < 1.5:
        raise ValueError((rw, E, mode))
    if not isinstance(N, int) or N < 16 or N % 2:
        raise ValueError('even integer N >= 16 required')
    if mode == 'fixed_shaped':
        return _shaped(rw, E, N, law)
    if mode == 'natural':
        if E != 1.5:
            raise ValueError('natural scan uses the E16 E=1.5 branch')
        rw = matched_radius(N, law.b)
    nr = round(N*rw/RS) if mode == 'fixed_unshaped' else round(1.3*N)
    g = _plain(rw, E, N, law, nr)
    g.mode = mode
    if mode == 'natural' and abs(g.rs-RS) > 1.e-6:
        raise EquilibriumError('natural wall failed unshaped replay')
    return g


def encode_npz(g):
    if not g.converged:
        raise EquilibriumError('refusing unverified equilibrium')
    buf = BytesIO()
    np.savez_compressed(buf, F=g.F, rw=g.rw, N=g.N, E=g.E, b=g.law.b,
                        A=g.A, C=g.C, mode=g.mode, err=g.err, it=g.it, version=1)
    if buf.tell() >= 2_500_000:
        raise ValueError('compact table exceeds storage limit')
    return buf.getvalue()


def load_npz(path):
    with np.load(path, allow_pickle=False) as data:
        if data['version'].item() != 1:
            raise ValueError('unknown V7 format')
        args = {k: data[k].item() for k in ('rw','N','E','b','A','C','mode','err','it')}
        F = data['F']
    g = SOLTube(args['rw'], args['N'], args['E'], law_for(args['b']), F.shape[0]-1)
    if F.shape != (len(g.x), len(g.z)) or F.dtype != np.float64 or args['mode'] not in MODES:
        raise ValueError('invalid equilibrium grid')
    g.F = F
    g.A, g.C, g.err, g.it = (args[k] for k in ('A','C','err','it'))
    g.H.fill(0.)
    if args['mode'] == 'fixed_shaped':
        # Reproduce the homogeneous field with E13's inverse, no nonlinear solve.
        c = np.broadcast_to(np.cos(np.pi*g.z/g.L), F.shape)
        lam = (2*g.N*np.sin(np.pi/(2*g.L*g.N)))**2
        g.H = c - g.poisson(lam*c)
    if not np.allclose(F[-1], g.C+g.A*g.H[-1], rtol=0, atol=1.e-9):
        raise ValueError('inconsistent wall flux')
    return g.finish(args['mode'])
