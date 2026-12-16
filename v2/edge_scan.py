"""Static Cartesian sampling of the spherical FRC separatrix, in SI units.

No WarpX time integration or adaptive refinement is performed here. On each
shell normal we construct a small 3-D patch of the uniform Yee lattice at
exactly the same origin as a full-box mesh with N cells per axis. We use
the existing discrete curl, force and linear CIC operators. Two positions
per direction give eight spatial positions per cell, regardless of how
many velocity replicas share each position. The unadjusted case uses the
Hill density at these positions. The Poisson case, limited to N <= 112,
redeposits the globally corrected particle weights and samples that field.

For |s| <= L, R = a+s and L = a*n_bg/[8*(n_peak-n_bg)], integrate
R^2 dR d(cos theta) dphi, with separate quadrature on either side of the
jump in pressure gradient. Cartesian reflection and x-y exchange allow
0 <= cos theta <= 1, 0 <= phi <= pi/4. The grid data are linearly
interpolated from their native locations to common physical points.

B and pressure errors divide the L2 difference by the L2 norm of the
exact field or total pressure. The three force columns compare magnetic
force with the exact pressure gradient, discrete pressure gradient with
its exact value, and the two discrete forces with one another. All three
divide by the exact pressure-gradient norm. Errors therefore include
interpolation. The last column is a consistency check, not the full-box
discrete residual in balance_scan.py. There is no particle noise or
finite-time response in this calculation. A sharp derivative jump can
converge slowly even while the continuous field profiles converge well.
"""
import argparse
import csv
from pathlib import Path
import sys

import numpy as np
from scipy.ndimage import map_coordinates

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "v1"))
from balance_scan import HALO, _deposit, cic_density, corrected_density, magnetic_force
from hill import Hill, Q


ERROR_COLUMNS = (
    "B_error_pct", "pressure_error_pct", "magnetic_force_error_pct",
    "pressure_gradient_error_pct", "force_imbalance_pct",
)


def exact(model, xyz):
    """Continuous Hill solution near the separatrix, in the unscreened region."""
    x, y, z = xyz
    r2 = x*x + y*y
    radius = np.sqrt(r2 + z*z)
    a = model.radius
    if (radius >= model.screen_start).any():
        raise ValueError("These formulas require unscreened points.")
    inside = radius < a
    # A = (-y F, x F, 0). G = (dF/dR)/R.
    factor = model.bc * np.where(inside, ((radius/a)**2-1)/2, (1-(a/radius)**3)/3)
    g = model.bc * np.where(inside, 1/a**2, a**3/radius**5)
    magnetic = np.array([-x*z*g, -y*z*g, 2*factor + r2*g])
    pressure_unit = Q * (model.ti + model.te)
    pressure = pressure_unit * model.density(np.sqrt(r2), z)
    radial_factor = 1 - (radius**2 + r2)/a**2
    grad = np.array([x*radial_factor, y*radial_factor, -z*r2/a**2])
    grad *= inside * 8*pressure_unit*(model.peak-model.bg)/a**2
    return magnetic, pressure, grad


def sample(model, cells, xyz, corrected):
    """Compute the local stencil, dropping the periodic wrap of the patch."""
    dx = 2*model.half_box/cells
    first = np.floor(xyz.min(axis=1)/dx).astype(int) - HALO - 1
    last = np.ceil(xyz.max(axis=1)/dx).astype(int) + HALO + 1
    indices = [np.arange(i, j+1) for i, j in zip(first, last)]
    nodes = np.ix_(*[p*dx for p in indices])
    faces, force = magnetic_force(model, nodes, dx)
    if corrected is None:
        density = cic_density(model, nodes, dx, side=2)
    else:
        density = corrected[np.ix_(*[p+cells//2 for p in indices])]
    pressure = Q*(model.ti+model.te)*density
    coords = xyz/dx - first[:, None]

    def interpolate(values, offset=0.0):
        return map_coordinates(values, coords-offset, order=1, mode="constant", cval=np.nan)

    field_samples, force_samples, grad_samples = [], [], []
    for axis in range(3):
        edge = np.zeros((3, 1))
        edge[axis] = 0.5
        field_samples.append(interpolate(faces[axis], 0.5-edge))
        force_samples.append(interpolate(force[axis], edge))
        grad = (np.roll(pressure, -1, axis=axis)-pressure)/dx
        grad_samples.append(interpolate(grad, edge))
    return (np.array(field_samples), interpolate(pressure),
            np.array(force_samples), np.array(grad_samples))


def integrate_ray(model, cells, corrected, polar_cosine, azimuth, radii, weights):
    sine = np.sqrt(1-polar_cosine**2)
    normal = np.array([sine*np.cos(azimuth), sine*np.sin(azimuth), polar_cosine])
    xyz = normal[:, None] * radii
    magnetic, pressure, grad = exact(model, xyz)
    field, p, f, dp = sample(model, cells, xyz, corrected)

    def integral(value):
        return np.sum(value**2 * weights)

    return np.array([integral(field-magnetic), integral(p-pressure),
                     integral(f-grad), integral(dp-grad), integral(f-dp),
                     integral(magnetic), integral(pressure), integral(grad)])


def percentages(terms):
    denominator = terms[[5, 6, 7, 7, 7]]
    if not np.all(np.isfinite(terms)) or np.any(denominator <= 0):
        raise ArithmeticError("Invalid shell integral")
    return dict(zip(ERROR_COLUMNS, 100*np.sqrt(terms[:5]/denominator)))


def quadrature(model, angular_order):
    # Gauss-Legendre nodes avoid taking a derivative exactly at the jump.
    halfwidth = model.report()["edge_scale_m"]
    u, w = np.polynomial.legendre.leggauss(angular_order*4)
    s = np.concatenate([u-1, u+1]) * (halfwidth/2)
    radii = model.radius+s
    weights = np.tile(w, 2) * (halfwidth/2) * radii**2
    volume = ((model.radius+halfwidth)**3 - (model.radius-halfwidth)**3)/3
    if abs(weights.sum()/volume-1) > 1e-12:
        raise ArithmeticError("Shell weights failed volume check")
    v, wt = np.polynomial.legendre.leggauss(angular_order)
    angles = [(mu, phi, wi*wj/4)
              for mu, wi in zip((v+1)/2, wt)
              for phi, wj in zip((v+1)*np.pi/8, wt)]
    return radii, weights, angles


def calculate(model, cells, corrected, order):
    dx = 2*model.half_box/cells
    layer = model.report()["edge_scale_m"]
    base = dict(equivalent_cells_per_axis=cells, dx_mm=1000*dx,
                cells_per_edge_scale=layer/dx,
                density="Hill" if corrected is None else "Poisson")
    rows, directions = [], []
    for n in (order//2, order):
        radii, weights, angles = quadrature(model, n)
        total = np.zeros(8)
        for mu, phi, angular_weight in angles:
            total += angular_weight * integrate_ray(
                model, cells, corrected, mu, phi, radii, weights)
        rows.append(dict(base, angular_order=n, **percentages(total)))
    for polar in (30, 60, 90):
        for azimuth in (0, 45):
            terms = integrate_ray(model, cells, corrected, np.cos(np.radians(polar)),
                                  np.radians(azimuth), radii, weights)
            directions.append(dict(base, angle_from_z_deg=polar, azimuth_deg=azimuth,
                                   **percentages(terms)))
    comparison = dict(base, **{key + "_difference_pp": abs(rows[1][key]-rows[0][key])
                               for key in ERROR_COLUMNS})
    return rows[1], directions, comparison


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", type=int, nargs="+",
                        default=[40, 48, 64, 80, 96, 112, 160, 320, 640, 1280, 2560])
    parser.add_argument("--order", type=int, default=24,
                        help="Gauss order in each angle, checked against half order.")
    parser.add_argument("--raw-only", action="store_true")
    parser.add_argument("--out", type=Path, default=HERE/"analysis")
    args = parser.parse_args()
    if any(cells < 40 or cells % 8 or cells > 2560 for cells in args.cells):
        parser.error("Equivalent uniform meshes require multiples of 8 from 40 to 2560.")
    if not 4 <= args.order <= 64 or args.order % 2:
        parser.error("Order must be even, between 4 and 64.")
    model = Hill()
    summary, orientations, checks = [], [], []
    for cells in args.cells:
        for apply_correction in (False, True):
            if apply_correction and (args.raw_only or cells > 112):
                continue
            corrected = None
            if apply_correction:
                corrected = _deposit(corrected_density(model, cells), side=2)
            row, directions, comparison = calculate(model, cells, corrected, args.order)
            summary.append(row)
            orientations.extend(directions)
            checks.append(comparison)
            print(f"{cells:4d} {row['density']:7s} B {row['B_error_pct']:7.3f}%"
                  f"  p {row['pressure_error_pct']:7.3f}%"
                  f"  imbalance {row['force_imbalance_pct']:7.3f}%", flush=True)
    args.out.mkdir(parents=True, exist_ok=True)
    write_csv(args.out/"edge_scan.csv", summary)
    write_csv(args.out/"edge_directions.csv", orientations)
    write_csv(args.out/"edge_quadrature.csv", checks)


if __name__ == "__main__":
    main()

