"""Map a solved PEC equilibrium to staggered fields and quiet-start sites.

The small-box entry point samples a local patch for tests only. The full
builder, binary writer and WarpX reader all check storage policy first.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

from .legacy import module
from .pressure import RS, NP, NB, TI, TE, QE, MU0
from .storage import guard_3d, require_hpc


@dataclass(frozen=True)
class Grid:
    shape: tuple[int, int, int]
    dx: float
    patch: bool = False

    def check(self, allow_large):
        if (len(self.shape) != 3 or any(type(n) is not int or n < 4 or n % 2
                                        for n in self.shape)
                or not np.isfinite(self.dx) or self.dx <= 0):
            raise ValueError("Expected three even dimensions >=4 and positive spacing")
        guard_3d(self.shape, allow_large=allow_large)
        guard_3d(self.site_shape, allow_large=allow_large)

    @property
    def site_shape(self):
        return tuple(2*n for n in self.shape)

    def axes(self, sites=False):
        origin = (RS if self.patch else 0., 0., 0.)
        return tuple(c + self.dx*((np.arange(n) + (.5 if sites else 0.))
                                   / (2 if sites else 1) - m/2)
                     for n, m, c in zip(self.site_shape if sites else self.shape,
                                        self.shape, origin))


@dataclass
class Initial:
    grid: Grid
    n_gs: np.ndarray          # analytic nodal target, with background extension
    n_sites_raw: np.ndarray   # prior to inverse TSC or conductor masking
    sites: np.ndarray        # corrected density on the eight subcell sites
    n_tsc: np.ndarray        # actual nodal deposit including cut cells
    B: tuple
    E: tuple
    J_ext: tuple
    errors: dict | None = None


def _sample(g, axes, magnetic=False):
    """Evaluate F at unique (r, |z|) in physical units. Never clip u to zero."""
    x, y, z = axes
    r, ir = np.unique(np.hypot(x[:, None], y), return_inverse=True)
    s, iz = np.unique(abs(z), return_inverse=True)
    if s[-1] > g.L*RS + 1e-12:
        raise ValueError("axial coordinates outside the solved half-period")
    w = g.rw/RS
    f = g.spl.ev(np.minimum(r/RS, w)[:, None], s[None, :]/RS)
    if magnetic:
        # E18 load14.make: continue over the exterior Yee stencil only.
        dr = np.maximum(0., r/RS-w)[:, None]
        f += dr*(g.spl.ev(w, s/RS, dx=1) + .5*dr*g.spl.ev(w, s/RS, dx=2))
    else:
        u = (r[:, None]/RS)**2*f/g.M
        f = np.where(r[:, None] < g.rw, g.law.density(u), NB)
    return f[ir.ravel()].reshape(len(x), len(y), -1)[:, :, iz.ravel()]


def _fields(g, grid, n_gs):
    x, y, z = grid.axes()
    h = grid.dx
    guide = -2*g.K*float(np.mean(g.F[-1]))
    stop = min(grid.shape[:2])*h/2 - 1.5*h
    start = g.rw + 4.5*h
    if not grid.patch and stop <= start:
        raise ValueError("insufficient exterior halo for periodic A continuation")

    def potential(xe, ye, component):
        # Remove the affine guide potential before periodic differencing.
        a = g.K*_sample(g, (xe, ye, z), magnetic=True) + .5*guide
        if not grid.patch:
            q = np.clip((np.hypot(xe[:, None], ye)-start)/(stop-start), 0., 1.)
            a *= (1 - q**3*(10 - 15*q + 6*q*q))[:, :, None]
        return component*a

    ax = potential(x+h/2, y, y[None, :, None])
    ay = potential(x, y+h/2, -x[:, None, None])
    roll = module("load14").roll
    def diff(v, k):
        return (roll(v, k)-v)/h

    B = (-diff(ay, 2), diff(ax, 2), diff(ay, 0)-diff(ax, 1)+guide)
    E = tuple(TI*np.log(roll(n_gs, k)/n_gs)/h for k in range(3))
    if not all(np.isfinite(v).all() for v in B+E):
        raise ValueError("nonfinite initial fields")
    # WarpX obtains J_plasma = curl(B)/mu0 - J_ext, including the SOL.
    return B, E, (np.broadcast_to(0., grid.shape),)*3


def _wall(grid, rw):
    """E18 wall minimum-norm TSC correction, with a rectangular E03 operator."""
    x, y, _ = grid.axes()
    X, Y, _ = grid.axes(True)
    keep = np.hypot(X[:, None], Y) < rw-.03*grid.dx
    inside = np.hypot(x[:, None], y) <= rw-.6*grid.dx
    D = module("tsc").independent
    A = sparse.kron(D(len(x)), D(len(y)), format="csr")[inside.ravel()][:, keep.ravel()]
    G = A @ A.T
    unit = np.ones(A.shape[1])
    au = A @ unit
    lift, proj = spsolve(G, np.column_stack((1-au, au))).T
    null = unit - A.T @ proj
    w = unit + A.T @ lift
    mass = np.pi*(2*rw/grid.dx)**2
    w -= null*((w.sum()-mass)/null.sum())
    if not (np.min(w)>0 and np.max(abs(A@w-1))<1e-11 and abs(w.sum()/mass-1)<1e-12):
        raise ValueError("wall mass, positivity or deposition failed")
    weights = np.zeros_like(keep, dtype=float)
    weights[keep] = w
    return keep, weights


def _assemble(g, grid, allow_large):
    grid.check(allow_large)
    if grid.patch:
        x, y, _ = grid.axes()
        if np.hypot(max(abs(x))+grid.dx, max(abs(y))+grid.dx) >= g.rw:
            raise ValueError("test patch must stay inside the wall")
    else:
        if not g.periodic or abs(grid.shape[2]*grid.dx/2-g.L*RS) > 1e-12:
            raise ValueError("grid must cover one solved periodic cell")
        if min(grid.shape[:2])*grid.dx/2 <= g.rw + 6*grid.dx:
            raise ValueError("insufficient exterior halo for periodic A continuation")
    tsc = module("load14")
    n_gs = _sample(g, grid.axes())
    raw = _sample(g, grid.axes(True))
    sites = raw + tsc.correction(n_gs-tsc.deposit(raw))
    for _ in range(10):
        if sites.min() > .01*NB:
            break
        lift = np.maximum(.05*NB-sites, 0.)
        sites += lift-tsc.correction(tsc.deposit(lift))
    if sites.min() <= 0 or np.max(abs(tsc.deposit(sites)-n_gs)) > 1e-11*NB:
        raise ValueError("TSC inversion failed before wall masking")
    if not grid.patch:
        keep, w = _wall(grid, g.rw)
        sites += NB*(w-1)[:, :, None]
        sites[~keep] = 0.
        if not np.all(sites[keep] > 0):
            raise ValueError("nonpositive interior particle weight")
    state = Initial(grid, n_gs, raw, sites, tsc.deposit(sites), *_fields(g, grid, n_gs))
    state.errors = verify_density(g, state, allow_large=allow_large)
    return state


def build_small_box(g, shape=(8, 8, 8), dx=.002):
    """Periodic test patch at r=Rs, z=0. Its seams and B are not a full FRC."""
    return _assemble(g, Grid(tuple(shape), dx, patch=True), False)


def build(g, shape, dx, *, allow_large=False):
    """Full PEC box. Dimensions and spacing are independent of the C++ ABI."""
    grid = Grid(tuple(shape), dx)
    grid.check(allow_large)
    require_hpc(allow_large)
    return _assemble(g, grid, allow_large)


def check_external_current(J_ext, shape):
    if (len(J_ext) != 3 or any(np.shape(j) != shape or np.any(j) for j in J_ext)):
        raise ValueError("PEC J_ext must vanish; SOL current belongs to curl(B)/mu0")


def _reference_error(g, axes, observed):
    # Independent direct pointwise evaluation, no unique-radius gather or
    # law.density() path. Bound the temporary arrays to a few XY slices.
    x, y, z = axes
    r = np.hypot(x[:, None], y)[:, :, None]
    error = 0.
    for i in range(0, len(z), 8):
        sl = slice(i, i+8)
        f = g.spl.ev(np.minimum(r, g.rw)/RS, abs(z[sl])/RS)
        u = (r/RS)**2*f/g.M
        ref = NB+(NP-NB)*np.where(r < g.rw, g.law.value(u), 0.)
        diff = float(np.max(abs(observed[:, :, sl]-ref))/NB)
        if not np.isfinite(diff):
            raise ValueError("nonfinite reference density")
        error = max(error, diff)
    return error


def _independent_deposit(sites):
    op = module("tsc").independent
    a = sites
    for axis in range(3):
        b = np.moveaxis(a, axis, 0)
        D = op(len(b)//2)
        a = np.moveaxis((D @ b.reshape(len(b), -1)).reshape(-1, *b.shape[1:]), 0, axis)
    return a


def verify_warpx(n_tsc, n_warpx, *, allow_large=False):
    """Compare a cell-centered plotfile rho/qe with the averaged nodal TSC."""
    guard_3d(n_tsc.shape, allow_large=allow_large)
    if n_tsc.ndim != 3 or n_warpx.shape != n_tsc.shape:
        raise ValueError("WarpX density shape mismatch")
    ref = n_tsc
    for k in range(3):
        ref = .5*(ref+np.roll(ref, -1, k))
    err = float(np.max(abs(ref-n_warpx))/NB)
    if not err < 1e-10:
        raise ValueError(f"TSC to WarpX density error/background {err}")
    return err


def verify_density(g, state, n_warpx=None, *, allow_large=False):
    """Audit raw nodes AND sites before correction, then deposit and plotfile."""
    grid = state.grid
    grid.check(allow_large)
    check_external_current(state.J_ext, grid.shape)
    if (state.n_gs.shape != grid.shape or state.n_tsc.shape != grid.shape
            or state.sites.shape != grid.site_shape or state.n_sites_raw.shape != grid.site_shape):
        raise ValueError("inconsistent node or site shapes")
    errors = {}
    for key, axes, a in (("gs_nodes", grid.axes(), state.n_gs),
                         ("gs_sites", grid.axes(True), state.n_sites_raw)):
        errors[key] = _reference_error(g, axes, a)
        if errors[key] > 1e-11:
            raise ValueError(f"{key} disagrees with signed GS law: {errors[key]}")
    ref = _independent_deposit(state.sites)
    errors["tsc_operator"] = float(np.max(abs(ref-state.n_tsc))/NB)
    x, y, _ = grid.axes()
    interior = np.hypot(x[:, None], y) < g.rw-2*grid.dx
    if grid.patch:
        interior[:] = True
    errors["gs_to_tsc"] = float(np.max(abs((ref-state.n_gs)[interior]))/NB)
    if not (errors["tsc_operator"] < 1e-11 and errors["gs_to_tsc"] < 1e-9):
        raise ValueError(f"GS to TSC density failed: {errors}")
    errors["tsc_to_warpx"] = (None if n_warpx is None else
                              verify_warpx(ref, n_warpx, allow_large=allow_large))
    return errors


# Only this adapter knows pec14's immutable geometry, velocity draw and ABI.
PEC14 = Grid((128, 128, 160), .01)
PEC14_RADIUS = .521894377364455


def _draw(slab, rng, dx):
    """Moment-matched quiet-start 3D Maxwellian draw on arbitrary (2*m, 2*ny, 2*nz)."""
    from .pressure import MP
    m, ny, nz = slab.shape[0] // 2, slab.shape[1] // 2, slab.shape[2] // 2
    w = slab.reshape(m, 2, ny, 2, nz, 2).transpose(0, 2, 4, 1, 3, 5).reshape(-1, 8)
    p = np.repeat(w, 4, axis=1)
    p[p.sum(axis=1) == 0] = 1
    p /= p.sum(axis=1, keepdims=True)
    u = rng.standard_normal((len(w), 32, 3))
    v = (u * u).sum(axis=2)
    u *= (1 + .01327319 * (v - 5) + .00085672 * (v**2 - 14 * v + 35))[..., None]
    val, vec = np.linalg.eigh(u.swapaxes(1, 2) @ (p[..., None] * u))
    if not val.min() > 1e-12:
        raise ValueError("singular velocity covariance in quiet-start draw")
    u = u @ ((vec / np.sqrt(val[:, None, :])) @ vec.swapaxes(1, 2))
    rec = np.empty((len(w), 8, 13))
    rec[..., 0] = w * dx**3 / 64
    rec[..., 1:] = u.reshape(-1, 8, 12) * np.sqrt(TI * QE / MP)
    return rec.reshape(m, ny, nz, 8, 13)


def _write_blocks(state, target, *, loader="pec14", allow_large=False):
    state.grid.check(allow_large)
    if loader == "pec14" and (state.grid != PEC14 or TI != 750.):
        raise ValueError("incompatible pec14 geometry or ion temperature")
    shape = state.grid.shape
    check_external_current(state.J_ext, shape)
    half = tuple(n // 2 for n in shape)
    paths = {i: target / ("block_%d%d%d.bin" % i) for i in product(range(2), repeat=3)}
    for idx, path in paths.items():
        sl = tuple(slice(i * n, (i + 1) * n) for i, n in zip(idx, half))
        with path.open("xb") as f:
            for a in state.B + state.E + state.J_ext:
                np.ascontiguousarray(a[sl], dtype="<f8").tofile(f)
    rng = np.random.default_rng(17)
    nx, ny, nz = half
    step = 4 if shape[0] % 4 == 0 else 2
    for k in range(0, shape[0], step):
        rec = _draw(state.sites[2 * k:2 * (k + step)], rng, state.grid.dx)
        if not np.isfinite(rec).all():
            raise ValueError("nonfinite particle data")
        for j, l in product(range(2), repeat=2):
            slab = rec[:, j * ny:(j + 1) * ny, l * nz:(l + 1) * nz]
            with paths[k // nx, j, l].open("ab") as f:
                np.ascontiguousarray(slab, dtype="<f8").tofile(f)
    blocks = {}
    for path in paths.values():
        if path.stat().st_size != nx * ny * nz * 113 * 8:
            raise ValueError("truncated block")
        digest = sha256()
        with path.open("rb") as stream:
            for buf in iter(lambda: stream.read(1 << 20), b""):
                digest.update(buf)
        blocks[path.name] = digest.hexdigest()
    return blocks


def _write_pec14(state, target, *, allow_large=False):
    return _write_blocks(state, target, loader="pec14", allow_large=allow_large)


def _render_inputs(grid, rw, stage):
    template = (Path(__file__).with_name("hpc") / "inputs.template").read_text()
    nx, ny, nz = grid.shape
    hx, hy, hz = 0.5 * nx * grid.dx, 0.5 * ny * grid.dx, 0.5 * nz * grid.dx
    mg = max(nx // 2, ny // 2, nz // 2)
    lines = []
    for line in template.splitlines():
        if line.startswith("geometry.prob_lo ="):
            line = f"geometry.prob_lo = {-hx:g} {-hy:g} {-hz:g}"
        elif line.startswith("geometry.prob_hi ="):
            line = f"geometry.prob_hi = {hx:g} {hy:g} {hz:g}"
        elif line.startswith("amr.n_cell ="):
            line = f"amr.n_cell = {nx} {ny} {nz}"
        elif line.startswith("amr.max_grid_size ="):
            line = f"amr.max_grid_size = {mg}"
        elif line.startswith("eb2.cylinder_radius ="):
            line = f"eb2.cylinder_radius = {rw}"
        elif stage == "gate" and line.startswith("max_step ="):
            line = "max_step = 800"
        elif stage == "gate" and line.startswith("snapshots.intervals ="):
            line = "snapshots.intervals = 0:800:20"
        elif stage == "gate" and line.startswith("snapshots.fields_to_plot ="):
            line = "snapshots.fields_to_plot = rho Ex Ey Ez Bx By Bz"
        elif stage == "gate" and line.startswith("diagnostics.diags_names ="):
            line = "diagnostics.diags_names = snapshots density_mon"
        elif stage == "long" and line.startswith("max_step ="):
            line = "max_step = 8000"
        elif stage == "long" and line.startswith("snapshots.intervals ="):
            line = "snapshots.intervals = 0:0:1,3200:8000:1600"
        elif stage == "long" and line.startswith("snapshots.fields_to_plot ="):
            line = "snapshots.fields_to_plot = rho Ex Ey Ez Bx By Bz T_proton divB"
        elif stage == "long" and line.startswith("diagnostics.diags_names ="):
            line = "diagnostics.diags_names = snapshots monitor"
        lines.append(line)
    if stage == "gate":
        lines.extend([
            "density_mon.diag_type = Full",
            "density_mon.format = plotfile",
            "density_mon.file_prefix = density/step",
            "density_mon.intervals = 1",
            "density_mon.write_species = 0",
            "density_mon.fields_to_plot = rho",
        ])
    elif stage == "long":
        lines.extend([
            "monitor.diag_type = Full",
            "monitor.format = plotfile",
            "monitor.file_prefix = monitor/step",
            "monitor.intervals = 0:8000:100",
            "monitor.write_species = 0",
            "monitor.fields_to_plot = rho Ex Ey Ez",
        ])
    return "\n".join(lines) + "\n"


def _prepare(g, work, *, grid=PEC14, loader="pec14", stage="zero", allow_large=False):
    grid.check(allow_large)
    if loader == "pec14" and not 0 < g.rw <= PEC14_RADIUS:
        raise ValueError("pec14 active particle radius exceeded")
    if loader not in ("pec14", "pec7") or stage not in ("zero", "gate", "long"):
        raise ValueError("invalid loader or stage")
    from .cases import load
    from .diagnostics import gs_residual, wall_guard

    criteria = load()[1]["gs"]
    residual = float(abs(gs_residual(g)).max())
    wall_u = wall_guard(g, max(2 * grid.dx, criteria["guard_mm"] * .001))
    if (not residual < criteria["residual"] or not wall_u <= -g.law.b or
            not abs(g.rs - RS) * 1000 < criteria["rs_error_mm"]):
        raise ValueError("GS residual, radius or current-free guard failed")
    state = build(g, grid.shape, grid.dx, allow_large=allow_large)
    target = work / "init"
    target.mkdir()
    blocks = _write_blocks(state, target, loader=loader, allow_large=allow_large)
    np.save(target / "target.npy", state.n_tsc)
    count = int(np.count_nonzero(state.sites) * 8)
    metadata = dict(count=count, weight=float(state.sites.sum() * grid.dx**3 / 8),
                    loader=loader, stage=stage, grid=list(grid.shape), dx=grid.dx,
                    gs_max=residual, guard_max_u=wall_u,
                    blocks=blocks, errors_bg=state.errors, rw_m=float(g.rw),
                    phi_mWb=float(2e3 * np.pi * RS**2 * g.K * g.M))
    (work / "stats.json").write_text(json.dumps(metadata, indent=2, allow_nan=False))
    (work / "inputs").write_text(_render_inputs(grid, g.rw, stage))
    if loader == "pec14":
        (target / "ready.txt").write_text(f"{grid.shape[0]} {count}\n")
    else:
        nx, ny, nz = grid.shape
        (target / "ready.txt").write_text(f"{nx} {ny} {nz} {grid.dx:.17g} {g.rw:.17g} {count}\n")


def _force_error(B, density, rw, grid):
    """Exp 14 force balance over interior nodes, including the SOL."""
    # v1/balance_scan.py:58-65,89-95, using the actual PEC snapshot.
    op = module("tsc").balance
    h = grid.dx
    current = op.curl(B, h, -1)
    bn = []
    for i in range(3):
        current[i] = op.average(current[i], i, -1) / MU0
        bn.append(op.average(op.average(B[i], (i + 1) % 3, -1), (i + 2) % 3, -1))
    x, y, _ = grid.axes()
    valid = np.hypot(x[:, None], y) < rw - 2 * h
    err = norm = 0.
    for i in range(3):
        j, k = (i + 1) % 3, (i + 2) % 3
        f = op.average(current[j] * bn[k] - current[k] * bn[j], i, 1)
        grad = (TI + TE) * QE * (np.roll(density, -1, i) - density) / h
        norm += np.sum(grad[valid]**2)
        err += np.sum((f - grad)[valid]**2)
    if not norm > 0:
        raise ValueError("vanishing pressure gradient")
    return float(np.sqrt(err / norm))


def _native_checks(work, density, rw, grid=PEC14, *, allow_large=False):
    """Evaluate Et on the actual EB staircase (Exp 18 native.py)."""
    grid.check(allow_large)
    shape = grid.shape
    fields = np.empty((6, *shape))
    flags = np.empty_like(fields, dtype=np.int32)
    covered = np.zeros(shape, dtype=bool)
    for path in work.glob("native_0_*.bin"):
        with path.open("rb") as f:
            head = np.fromfile(f, "<i4", 6).astype(int)
            if len(head) != 6 or np.any(head < 0) or np.any(head[3:] == 0) or np.any(head[:3] + head[3:] > shape):
                raise ValueError("bad native patch")
            sl = tuple(slice(i, i + n) for i, n in zip(head[:3], head[3:]))
            if covered[sl].any():
                raise ValueError("overlapping native patches")
            covered[sl] = True
            i, j, k = head[3:]
            for arr in fields, flags:
                arr[(slice(None),) + sl] = np.fromfile(f, arr.dtype, 6 * i * j * k).reshape(6, k, j, i).transpose(0, 3, 2, 1)
    if not covered.all() or not np.isfinite(fields).all():
        raise ValueError("missing or nonfinite native snapshot")
    active = flags[2, :, :, 0].astype(bool)
    et = []
    for axis in (0, 1):
        face = active ^ np.roll(active, 1, axis)
        for j, mask in [(1 - axis, face), (2, face | np.roll(face, 1, 1 - axis))]:
            if not mask.any() or flags[3 + j][mask].any():
                raise ValueError("unexpected EB electric update mask")
            et.append(float(abs(fields[3 + j][mask]).max()))
    return max(et), _force_error(fields[:3], density, rw, grid)


def _check(g, work, *, grid=PEC14, allow_large=False):
    grid.check(allow_large)
    from scipy.integrate import cumulative_trapezoid
    from scipy.ndimage import map_coordinates
    from v1.plotfile import read_plot
    from .cases import load

    criteria = load()[1]["warpx"]
    stats = json.loads((work / "stats.json").read_text())
    step, _, xyz, data = read_plot(work / "fields/step000000", ["rho", "Bz"])
    if step != 0 or data["rho"].shape != grid.shape or stats["rw_m"] != g.rw:
        raise ValueError("zero-step output geometry mismatch")
    ref = np.load(work / "init/target.npy", mmap_mode="r", allow_pickle=False)
    stats["errors_bg"]["tsc_to_warpx"] = verify_warpx(ref, data["rho"] / QE, allow_large=allow_large)
    count = np.loadtxt(work / "diags/reducedfiles/count.txt", ndmin=2)[0]
    rr = np.linspace(0., g.rw, 241)
    th = np.arange(128) * np.pi / 64
    x, y = rr[:, None] * np.cos(th), rr[:, None] * np.sin(th)
    coords = [(v - axis[0]) / grid.dx for v, axis in zip((x, y, np.zeros_like(x)), xyz)]
    bz = map_coordinates(data["Bz"], coords, order=1)
    phi = -2e3 * np.pi * cumulative_trapezoid(bz.mean(1) * rr, rr, initial=0.).min()
    et, force = _native_checks(work, ref, g.rw, grid, allow_large=allow_large)
    stats.update(Et=et, force_rel=force,
                 weight_error=float(abs(count[4] / stats["weight"] - 1)),
                 phi_error=float(abs(phi / stats["phi_mWb"] - 1)))
    stats["passed"] = bool(count[2] == stats["count"] and stats["Et"] == 0
                           and force < criteria["force_rel"]
                           and stats["weight_error"] < criteria["weight_rel"]
                           and stats["errors_bg"]["tsc_to_warpx"] < criteria["charge_bg"]
                           and stats["phi_error"] < criteria["flux_rel"])
    (work / "zero.json").write_text(json.dumps(stats, indent=2, allow_nan=False))
    if not stats["passed"]:
        raise ValueError("zero-step gate failed")


def main():
    from .equilibrium import load_npz

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("prepare", "check"))
    parser.add_argument("table", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("--allow-large", action="store_true")
    parser.add_argument("--loader", choices=("pec14", "pec7"), default="pec14")
    parser.add_argument("--grid", type=int, nargs=3, default=[128, 128, 160])
    parser.add_argument("--stage", choices=("zero", "gate", "long"), default="zero")
    args = parser.parse_args()
    grid = Grid(tuple(args.grid), .01)
    grid.check(args.allow_large)
    if args.work.resolve().parent != Path("/dev/shm"):
        parser.error("work must be a new job directory in /dev/shm")
    g = load_npz(args.table)
    if args.mode == "prepare":
        _prepare(g, args.work, grid=grid, loader=args.loader, stage=args.stage, allow_large=args.allow_large)
    else:
        _check(g, args.work, grid=grid, allow_large=args.allow_large)


if __name__ == "__main__":
    main()
