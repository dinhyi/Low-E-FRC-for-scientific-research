"""In-memory Exp 22 Q2 modes on a v7 conducting cylinder (SI units).

Only the wall constraint and the equilibrium adapter differ from the reference
weak form. No archival drivers, mode files or three-dimensional fields are used.
"""
from types import SimpleNamespace

import numpy as np

from .legacy import module
from .pressure import DP, MP, MU0, NB, NP, PB, RS


class V7Equilibrium(module("equilibria").Equilibrium):
    """Use the Exp 22 Tube spline, flux, derivatives and current decomposition."""

    # 'Tube' selects the cylindrical spline and zero volume screening current.
    # Do not call the archived constructor: it chooses a fixed Hill equilibrium.
    name = "Tube"
    a = RS
    rho_peak = MP * NP
    dp, pb, bg = DP, PB, NB / NP

    def __init__(self, g):
        self.m = g
        self.rc, self.L = g.rw, RS * g.L
        self.periodic = g.periodic
        self.zs, self.ro = g.zs, RS * g.xo
        self.bc = 2 * g.K * g.F[0, 0]
        self.psi0 = g.K * RS**2 * g.M
        if self.bc <= 0 or self.psi0 <= 0:
            raise ValueError("Expected a reversed central field and positive flux scale")
        self.tau = g.rs * np.sqrt(MU0 * self.rho_peak) / self.bc

    def _profile(self, u):
        # Exp 22 constructs p = pb + dp*f and Jp = -r*dp*f'/psi0.
        return self.m.law.both(u)

    def fields(self, r, z):
        b = super().fields(r, z)
        # The archived adapter explicitly freezes rho outside the separatrix.
        b["rho"] = MP * self.m.law.density(b["u"])
        return b


def _apply_wall(grid, wall_bc):
    """Restrict the assembled forms and the reconstruction map together."""
    if wall_bc == "slip":
        return
    if wall_bc != "tied":
        raise ValueError("wall_bc must be slip or tied")
    wall = grid.k[-1]
    keep = np.ones(grid.K.shape[0], dtype=bool)
    keep[wall[wall >= 0]] = False
    ids = np.flatnonzero(keep)
    grid.W = grid.W[ids][:, ids]
    grid.K = grid.K[ids][:, ids]
    # Exp 22 vector(x) appends one zero. Index -1 still denotes fixed DOFs,
    # including all wall components and the original parity/axis constraints.
    remap = np.full(keep.size + 1, -1, dtype=int)
    remap[ids] = np.arange(len(ids))
    grid.k = remap[grid.k]


class _Mode(SimpleNamespace):
    """Exp 22 interpolation with an existing equilibrium and nodal vector."""

    eval = module("fem").Mode.eval


def _principal(grid, wall_bc):
    """Take the lowest root of the assembled sector and audit its full vector."""
    _apply_wall(grid, wall_bc)
    row = grid.solve(count=1)
    module("validate").check(row)
    mode = _Mode(eq=grid.eq, n=grid.n, parity=grid.parity, G=grid.G, rc=grid.rc,
                 L=grid.eq.L, nr=grid.nr, nz=grid.nz, conformal=False,
                 gamma=grid.gamma, ev=grid.ev, x=grid.vector(grid.x))
    row.update(module("energy").decompose(mode, grid))
    # Use the same Gauss nodes and mass as the eigenproblem. This definition
    # includes the background plasma anywhere on u < 0, even beyond the tail.
    v = grid.N @ mode.x[grid.el]
    inertia = grid.w * grid.b["rho"] * np.sum(v * v, axis=-1)
    row["sol_inertia_share"] = inertia[grid.b["u"] < 0].sum() / inertia.sum()
    return row, mode


def _secondary(grid, row):
    """Exp 22 secondary.py has only a file-based main(). Use its sparse
    routines and threshold in memory, including the inertia and vector checks.
    """
    sec = module("secondary")
    W, K = grid.W, grid.K
    lu = sec.splu((W + .01 * K).tocsc(), permc_spec="MMD_AT_PLUS_A",
                  diag_pivot_thresh=0., options={"SymmetricMode": True, "Equil": False})
    pivots = lu.U.diagonal()
    if not np.array_equal(lu.perm_r, lu.perm_c) or not np.min(abs(pivots)) > 1e-12:
        raise ArithmeticError("Unreliable inertia at lambda = -0.01")
    del lu
    count = int(np.count_nonzero(pivots < 0))
    row.update(roots_below_minus_001=count, has_second=count >= 2)
    if count < 2:
        return
    ev, vec = sec.eigsh(W, k=2, M=K, sigma=row["shift"], which="LM", tol=1e-10,
                        v0=np.random.default_rng(23).normal(size=W.shape[0]))
    np.testing.assert_allclose(ev[0], row["lambda0"], rtol=1e-8, atol=1e-10)
    mx = K @ vec[:, 1]
    residual = np.linalg.norm(W @ vec[:, 1] - ev[1] * mx) / np.linalg.norm(mx)
    orth = abs(vec[:, 0] @ mx)
    if not (ev[1] < -.01 and residual < 1e-7 and orth < 1e-10):
        raise ArithmeticError("Unverified second root")
    row.update(lambda1=ev[1], gamma_tau_second=np.sqrt(-ev[1]),
               second_residual=residual, second_mass_overlap=orth)


def iter_modes(g, wall_bc, n_fem, closure, *, secondary=False, modes=(1, 2, 3, 4)):
    """Yield one scalar record per (n, parity). n_fem is elements per 0.8 m.

    Each record is the lowest root. Optional second-root data are reported
    only when two roots below -0.01 are certified, as in Exp 22.
    """
    if not __debug__:
        raise RuntimeError("Exp 22 checks require Python assertions")
    fem, compare = module("fem"), module("compare")
    eq = V7Equilibrium(g)
    if not eq.periodic:
        raise ValueError("Only axially periodic cylinders are calibrated")
    if wall_bc not in ("slip", "tied") or closure not in fem.CLOSURES:
        raise ValueError("Expected wall_bc=slip/tied and closure=std/eff")
    nr, nz = round(n_fem * eq.rc / .8), round(n_fem * eq.L / .8)
    if nz < 2 or not 1 <= int(eq.ro * nr / eq.rc) < nr - 1:
        raise ValueError("Mesh too coarse for the Exp 22 O-point quadrature patch")
    grid = fem.Grid(eq, nr, nz, q=6)
    # Only the 2-D closed-region templates. Cartesian/PIC routines stay idle.
    geometry = compare.geometry(eq)
    for n in modes:
        if n not in (1, 2, 3, 4):
            raise ValueError("The benchmark covers n=1,2,3,4")
        for parity in ("even", "odd"):
            grid.assemble(n, parity, fem.CLOSURES[closure])
            data, mode = _principal(grid, wall_bc)
            stats = compare.summarize(compare.direct(mode), geometry, odd=parity == "odd")[0]
            row = dict(n=n, parity=parity, closure=closure, n_fem=n_fem,
                       wall_bc=wall_bc, nr=nr, nz=nz, q=grid.q, Bc=eq.bc,
                       tau_s=eq.tau, Zs=eq.zs, **data)
            # a scales the spline, while the Alfven time uses the measured radius.
            row["gamma_Z"] = row["gamma_tau"] * eq.zs / g.rs
            for key in ("fpsi", "fpar", "fphi", "X_constant", "X_radial", "X_axial"):
                row[key] = stats[key]
            check_second = secondary if isinstance(secondary, bool) else n in secondary
            row.update(second_checked=check_second, roots_below_minus_001="",
                       has_second="", lambda1="", gamma_tau_second="",
                       second_residual="", second_mass_overlap="")
            if check_second:
                _secondary(grid, row)
            del mode, grid.K, grid.W, grid.x, grid.ev
            yield {k: v.item() if isinstance(v, np.generic) else v for k, v in row.items()}
