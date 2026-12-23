"""Independent numerical checks on one solved, axially periodic Tube.

Coordinates x,z in the solver are in units of RS. The half period includes
both symmetry planes. All dimensional quantities below are SI unless named.
There is no file I/O and no call to the historical writers.
"""
import numpy as np
from scipy.ndimage import binary_dilation
from scipy.optimize import brentq, minimize_scalar, root

from .legacy import module
from .pressure import RS, NP, MU0, MP, QE


def discrete_operator(g, F=None):
    """Reconstruct L5 F on PDE rows, including the axis and symmetry planes.

    Radial faces carry x**3 flux. Integrating x**3 across a dual cell gives
    i**3+i/4 in mesh units, with the special half-cell at the origin.
    This does not use Tube's tridiagonal coefficients or its Poisson inverse.
    """
    field = np.asarray(g.F if F is None else F)
    i = np.arange(1, field.shape[0] - 1, dtype=float)[:, None]
    jumps = np.diff(field, axis=0)
    radial = np.empty_like(jumps, dtype=float)
    radial[0] = 8 * jumps[0]
    radial[1:] = ((i + .5)**3 * jumps[1:] - (i - .5)**3 * jumps[:-1]) / (i**3 + .25*i)
    axial = np.diff(np.pad(field[:-1], ((0, 0), (1, 1)), mode="reflect"), n=2, axis=1)
    return radial / g.x[1]**2 + axial / g.z[1]**2


def gs_residual(g):
    """Dimensionless signed residual. Hill uses its cut-cell source."""
    return discrete_operator(g) + g.S[:-1]


def exchange(g, u=None, *, N=256, h=.002, gamma=5/3):
    """Return columns u, -V' [m³], geometry, pressure term, D.

    Exp08's five-point derivative calls the solved tube's own volume method.
    The thermodynamic term uses TOTAL pressure, with f measured from p_bg.
    """
    u = np.linspace(.02, .98, 97) if u is None else np.atleast_1d(np.asarray(u, float))
    if h <= 0 or gamma <= 0 or not np.all((u > 2*h) & (u < 1-2*h)):
        raise ValueError("D needs a positive gamma and a stencil strictly inside (0, 1)")
    geometry, volume = module("gs").GS.geometry(g, u, N=N, h=h)
    pressure = g.law.slope(u) / ((1/9 + g.law.value(u)) * gamma)
    return np.column_stack((u, volume, geometry, pressure, geometry-pressure))


def exchange_tables(g):
    """Keep the historical 97-point minimum separate from the near-edge scan."""
    return exchange(g), exchange(g, np.arange(2, 20)/1000, h=.00025)


def wall_guard(g, guard_m=.020):
    """Maximum signed u throughout the wall strip, across the entire half period.

    Include the exact inner boundary, wall, symmetry planes, mesh lines and
    their midpoints. This sampled bound is to be checked under refinement.
    """
    if not 0 <= guard_m < g.rw:
        raise ValueError("guard_m must lie in [0, Rw)")
    lo = (g.rw-guard_m)/RS
    x = np.r_[lo, g.x[g.x > lo]]
    x = np.sort(np.r_[x, .5*(x[1:]+x[:-1])])
    z = np.sort(np.r_[g.z, .5*(g.z[1:]+g.z[:-1])])
    return float(np.max(x[:, None]**2 * g.spl(x, z) / g.M))


def _widths(g):
    """Falling outer branch. J is proportional to r*f', not just f'."""
    b = g.law.b
    if b == 0:
        return dict(j_width_mm=0., slope_width_mm=0., sol_edge_m=g.rs,
                    wall_gap_mm=1000*(g.rw-g.rs))

    def flux(x):
        return x*x*float(g.spl.ev(x, 0))/g.M

    def slope(x):
        return float(g.law.slope(flux(x)))

    def current(x):
        return x*slope(x)

    if flux(g.x[-1]) > -b:
        # No outer cutoff inside the simulation. Do not substitute the wall.
        return dict(j_width_mm=None, slope_width_mm=None, sol_edge_m=None,
                    wall_gap_mm=None)
    edge = brentq(lambda x: flux(x)+b, g.rs/RS, g.x[-1])
    peak = minimize_scalar(lambda x: -current(x), bounds=(g.xo, edge), method="bounded",
                           options={"xatol": 1e-11}).x

    def width(fun, x0):
        def crossing(fraction):
            return brentq(lambda x: fun(x)-fraction*fun(x0), x0, edge)
        return 1000*RS*(crossing(.1)-crossing(.9))

    return dict(j_width_mm=width(current, peak), slope_width_mm=width(slope, g.xo),
                sol_edge_m=RS*edge, wall_gap_mm=1000*(g.rw-RS*edge))


def _force(g, br, bz, u):
    """Curl from sampled B and gradient from p, both in SI, not GS sources.

    epsilon_F = ||J x B - grad p|| / ||J x B|| in each named region.
    The full-domain quadrature is trapezoidal in r and z with Jacobian r.
    The separate interior value matches Exp16's two-cell boundary exclusion.
    """
    r, z = RS*g.x, RS*g.z
    p = g.law.pressure(u)
    j = (np.gradient(br, z, axis=1, edge_order=2)
         - np.gradient(bz, r, axis=0, edge_order=2))/MU0
    pr, pz = np.gradient(p, r, z, edge_order=2)
    pz[:, [0, -1]] = 0.  # even pressure at the two reflection planes
    err2 = (j*bz-pr)**2 + (-j*br-pz)**2
    ref2 = j*j*(br*br+bz*bz)
    w = np.broadcast_to(r[:, None], u.shape).copy()
    w[-1] *= .5
    w[:, [0, -1]] *= .5

    def relative(mask):
        denom = np.sum(w[mask]*ref2[mask])
        if denom == 0:
            return None
        return float(np.sqrt(np.sum(w[mask]*err2[mask])/denom))

    # F=0 selects the actual separatrix, unlike u=0 on the whole symmetry axis.
    closed = g.F > 0
    sep = binary_dilation(closed, iterations=2) & binary_dilation(~closed, iterations=2)
    sol = (u < 0) & (u > -g.law.b)
    return dict(force_l2=relative(np.s_[:, :]), force_sep=relative(sep),
                force_sol=relative(sol), force_interior=relative(np.s_[2:-2, 2:-2]),
                force_peak_n_m3=float(np.sqrt(err2.max())))


def _o_points(g, q, fz):
    """Find elliptic stationary points of x²F off axis in one full period.

    Divide out the axis factors before bracketing. At symmetry planes the
    normal derivative is zero by parity; do not use a spline endpoint slope.
    """
    x, z, ev = g.x, g.z, g.spl.ev
    points = []

    def add(r, t, boundary):
        if not 0 < r < x[-1]:
            return
        # Hessian of x²F divided by x, evaluated at a stationary point.
        rr = 3*ev(r, t, dx=1) + r*ev(r, t, dx=2)
        zz = r*ev(r, t, dy=2)
        rz = 0. if boundary else r*ev(r, t, dx=1, dy=1)
        if rr*zz <= rz**2:
            return
        if any(abs(r-a) < .1*x[1] and abs(t-b) < .1*z[1] for a, b, _ in points):
            return
        points.append((r, t, 1 if boundary else 2))

    def radial(r, t):
        return 2*ev(r, t) + r*ev(r, t, dx=1)

    for k in (0, -1):
        for i in np.flatnonzero(q[:-1, k]*q[1:, k] <= 0):
            r = brentq(radial, x[i], x[i+1], args=(z[k],))
            add(r, z[k], True)

    def bracket(v):
        corners = (v[:-1, :-1], v[1:, :-1], v[:-1, 1:], v[1:, 1:])
        return (np.minimum.reduce(corners) <= 0) & (np.maximum.reduce(corners) >= 0)

    def critical(pair):
        r, t = pair
        return np.array([radial(r, t), ev(r, t, dy=1)])

    for i, k in np.argwhere(bracket(q) & bracket(fz)):
        sol = root(critical, [.5*(x[i]+x[i+1]), .5*(z[k]+z[k+1])])
        r, t = sol.x
        if (sol.success and 0 < t < z[-1] and np.max(np.abs(sol.fun)) < 1e-8
                and x[i]-1e-9 <= r <= x[i+1]+1e-9 and z[k]-1e-9 <= t <= z[k+1]+1e-9):
            add(r, t, False)

    return sum(multiplicity for _, _, multiplicity in points)


def _topology(g, q, fz):
    x, z = g.x[:, None], g.z[None, :]
    count = _o_points(g, q, fz)
    # Every closed contour should decrease along rays from the magnetic axis.
    # Positive radial derivative diagnoses a fold without relying on a few u levels.
    du = (x*(x-g.xo)*q + x*x*z*fz) / g.M
    inside = g.F > 1e-10
    folded = bool(np.any(du[inside] > 1e-7))
    lobes = any(np.any(np.diff(inside.astype(int), axis=k) > 0) for k in (0, 1))
    x_null = g.zs/RS
    x_slope = float(g.spl.ev(0., x_null, dy=1))
    x_ok = (0 < x_null < g.L and x_slope < 0 and abs(g.spl.ev(0., x_null)) < 1e-8)
    closed = (inside[0, 0] and g.F[-1, :].max() < 0 and g.F[:, -1].max() < 0)
    # At an X point |grad psi| vanishes. Measure the actual outer support in
    # its transverse plane instead of dividing a flux interval by zero.
    x_radius = None
    if g.law.b and g.x[-1]**2*g.spl.ev(g.x[-1], x_null)/g.M <= -g.law.b:
        x_radius = brentq(lambda r: r*r*g.spl.ev(r, x_null)/g.M + g.law.b, 0., g.x[-1])
    return dict(o_count=count, extra_o=max(0, count-1), folded=folded,
                topology_ok=bool(count == 1 and closed and not lobes and not folded and x_ok),
                x_end_cells=(g.L-x_null)/g.z[1], x_end_mm=1000*(RS*g.L-g.zs),
                x_sol_r_mm=None if x_radius is None else 1000*RS*x_radius,
                x_sol_cells=None if x_radius is None else x_radius/g.x[1])


def diagnose(g, guard_m=.020):
    """Flat scalar record, without applying engineering acceptance thresholds."""
    x = g.x[:, None]
    u = x*x*g.F/g.M
    q = 2*g.F + x*g.spl(g.x, g.z, dx=1)
    fz = g.spl(g.x, g.z, dy=1)
    fz[:, [0, -1]] = 0.
    br, bz = g.K*x*fz, -g.K*q
    peak = float(np.hypot(br, bz).max())
    bc = float(abs(bz[0, 0]))
    residual = gs_residual(g)
    record = dict(
        gs_max=float(np.max(np.abs(residual))),
        gs_rms=float(np.sqrt(np.mean(residual**2))),
        source_error=None if not g.law.b else float(np.max(np.abs(g.S - g.law.slope(u)))),
        shape_residual=float(np.max(np.abs(discrete_operator(g, g.H)))),
        phi_mwb=2e3*np.pi*RS**2*g.K*g.M,
        bc_t=bc, bmax_t=peak, bn_max_t=float(np.max(np.abs(br[-1]))),
        tau_us=1e6*g.rs*np.sqrt(MU0*NP*MP)/bc,
        # Exp18 reference: 10 mm, 0.5 ns / 10 magnetic substeps, floor 1e20.
        hall=3*1.65*peak*5e-11/(MU0*QE*1.e20*.01**2),
        guard_max_u=wall_guard(g, guard_m))
    record.update(_force(g, br, bz, u))
    record.update(_widths(g))
    record.update(_topology(g, q, fz))
    record.update(d_min=None, d_min_u=None, d_edge_min=None, d_edge_min_u=None)
    if record["topology_ok"]:
        main, edge = exchange_tables(g)
        for table, name in ((main, "d_min"), (edge, "d_edge_min")):
            row = table[np.argmin(table[:, -1])]
            record[name] = float(row[-1])
            record[name+"_u"] = float(row[0])
    return {k: v.item() if isinstance(v, np.generic) else v for k, v in record.items()}
