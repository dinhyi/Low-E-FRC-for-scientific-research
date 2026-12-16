"""Independent, continuous equilibrium checks for the static axisymmetric FRC.

Only density(r,z) and potential_factor(r,z) are sampled. No currents, pressure
derivatives, field arrays or separatrix data from the equilibrium solver are
imported. Assumes a single star-shaped region with F = psi/r^2 negative inside,
constant Ti, Te, B_phi = 0, and no imposed currents below screen_start.

All volume integrals use dV = 2*pi*R^2*dR*d(cos theta), including both ends.
A finite-difference stencil that crosses the Hill current-density jump can smear the
jump in dp/dR. Results both including and excluding the interface are given.
The tests concern continuous profiles, not finite-size particles or Yee fields.
"""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.constants import elementary_charge, mu_0
from scipy.optimize import minimize_scalar


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "v1"))
from hill import Hill

# Fixed physical band for comparisons, inherited from the 5.56 mm Hill scale.
BAND = 0.4 / 72
INNER_BUFFER = 0.05
# A common external cutoff keeps all 4th-order stencils below the screening radius.
CUTOFF_BUFFER = 0.006


def values(func, r, z):
    """Allow callables that expect 1-D paired coordinates only."""
    r, z = np.broadcast_arrays(r, z)
    result = np.asarray(func(np.abs(r.ravel()), z.ravel()), dtype=float).reshape(r.shape)
    if not np.isfinite(result).all():
        raise ValueError("Non-finite profile samples")
    return result


def surface(model, cosine):
    """Follow the nontrivial psi=0 surface by locating the sign change of F."""
    cosine = np.asarray(cosine, dtype=float)
    sine = np.sqrt(1 - cosine**2)
    outer = model.screen_start - CUTOFF_BUFFER
    radii = np.linspace(0, outer, 161)
    samples = values(model.potential_factor, sine[:, None]*radii, cosine[:, None]*radii)
    count = np.count_nonzero(np.diff(samples < 0, axis=1), axis=1)
    if np.any(count != 1) or np.any(samples[:, 0] >= 0) or np.any(samples[:, -1] <= 0):
        raise ValueError("Expected one closed region, separated from the screen on every ray")
    last = np.argmax(samples >= 0, axis=1)
    low, high = radii[last-1], radii[last]
    for _ in range(38):
        mid = (low + high) / 2
        inside = values(model.potential_factor, mid*sine, mid*cosine) < 0
        low, high = np.where(inside, mid, low), np.where(inside, high, mid)
    radius = (low + high)/2
    if (radius.min() <= INNER_BUFFER or radius.max()+BAND >= outer):
        raise ValueError("Insufficient distance between the separatrix and screening layer")
    return radius


def continuous_sample(model, r, z, h):
    """Compute J and B independently of the equilibrium solver using a 5-point stencil."""
    energy = (model.ti + model.te) * elementary_charge

    def pair(x, y):
        return (values(model.potential_factor, x, y),
                energy*values(model.density, x, y))

    F, p = pair(r, z)

    def derivatives(dr, dz):
        (fmm, pmm), (fm, pm), (fp, pp), (fpp, ppp) = [
            pair(r + j*dr, z + j*dz) for j in (-2, -1, 1, 2)
        ]
        dF = (8*(fp-fm) - (fpp-fmm))/(12*h)
        ddF = (16*((fp-F)+(fm-F)) - ((fpp-F)+(fmm-F)))/(12*h*h)
        dp = (8*(pp-pm) - (ppp-pmm))/(12*h)
        return dF, ddF, dp

    Fr, Frr, pr = derivatives(h, 0.)
    Fz, Fzz, pz = derivatives(0., h)
    # A_phi = r F. At r=0 these expressions remain finite.
    Br = -r*Fz
    Bz = 2*F + r*Fr
    J = -(3*Fr + r*(Frr+Fzz))/mu_0
    return Br, Bz, J, pr, pz, p


def integral(model, h, order):
    """Gauss-Legendre integration split at the actual separatrix on each ray."""
    outer = model.screen_start - CUTOFF_BUFFER
    if not 0 < 2*h < min(CUTOFF_BUFFER, BAND):
        raise ValueError("Difference stencil overlaps the screen or the whole edge band")
    mu, wm = leggauss(order)
    sine = np.sqrt(1-mu**2)
    sep = surface(model, mu)
    # Split the thin band again so that even the smallest h has integration points
    # on stencils crossing the boundary. Avoid masking unresolved peaks at the jump.
    breaks = np.stack([np.zeros_like(sep), sep-INNER_BUFFER, sep-BAND, sep-2*h,
                       sep, sep+2*h, sep+BAND, np.full_like(sep, outer)], axis=1)
    left, right = breaks[:, :-1, None], breaks[:, 1:, None]
    nodes, weights = leggauss(order)
    R = (left+right)/2 + (right-left)*nodes/2
    volume = 2*np.pi*R**2 * wm[:, None, None] * weights * (right-left)/2
    r, z = R*sine[:, None, None], R*mu[:, None, None]
    Br, Bz, J, pr, pz, pressure = continuous_sample(model, r, z, h)
    delta = R - sep[:, None, None]
    plasma = delta < 0
    edge = abs(delta) < BAND
    vacuum = delta > BAND
    mismatch2 = (J*Bz-pr)**2 + (-J*Br-pz)**2
    gradient2 = pr**2 + pz**2

    def total(y, mask):
        return float(np.sum((volume*y)[mask]))

    def rms(y, mask):
        return np.sqrt(total(y**2, mask)/total(1, mask))

    def force_error(mask):
        return 100*np.sqrt(total(mismatch2, mask) / total(gradient2, mask))

    bdotp = Br*pr + Bz*pz
    b2grad2 = (Br**2+Bz**2) * gradient2
    density = pressure / ((model.ti+model.te)*elementary_charge)
    if np.any(density <= 0):
        raise ValueError("Non-positive density")
    plasma_volume = total(1, plasma)
    result = dict(
        h_mm=1000*h,
        Gauss_order=order,
        volume_m3=plasma_volume,
        mean_inside_m3=total(density, plasma)/plasma_volume,
        excess_protons_inside=total(density-model.bg, plasma),
        force_unscreened_pct=force_error(np.ones_like(R, dtype=bool)),
        force_closed_pct=force_error(plasma),
        force_core_pct=force_error(delta < -INNER_BUFFER),
        force_edge_pct=force_error(edge),
        force_edge_rms_Nm3=np.sqrt(total(mismatch2,edge)/total(1,edge)),
        pressure_gradient_edge_rms_Nm3=np.sqrt(total(gradient2,edge)/total(1,edge)),
        force_edge_over_all_gradient_pct=100*np.sqrt(total(mismatch2,edge)/total(gradient2,plasma)),
        force_inside_excluding_edge_pct=force_error(delta < -BAND),
        pressure_along_B_pct=100*np.sqrt(total(bdotp**2, plasma)/total(b2grad2, plasma)),
        J_plasma_rms_Am2=rms(J, plasma),
        J_vacuum_rms_Am2=rms(J, vacuum),
        J_vacuum_over_plasma_rms_pct=100*rms(J,vacuum)/rms(J,plasma),
        J_vacuum_max_Am2=np.max(abs(J[vacuum])),
        max_vacuum_density_departure_over_peak=np.max(abs(density[vacuum]-model.bg))/model.peak,
        sampled_peak_m3=np.max(density[plasma]),
    )
    if not all(np.isfinite(value) for value in result.values()):
        raise ArithmeticError("Nonfinite equilibrium diagnostic")
    return result


def geometry(model):
    """Locate the equatorial O point from psi, independently find the density maximum."""
    cosine = np.linspace(-1, 1, 201)
    sep = surface(model, cosine)
    mid = len(sep)//2
    radius = sep[mid]

    def minimize(func):
        opt = minimize_scalar(func, method="bounded", bounds=(0.,radius),
                              options={"xatol": 1.e-12})
        if not opt.success:
            raise ArithmeticError(opt.message)
        return opt

    flux = minimize(lambda r: r*r*float(values(model.potential_factor, r, 0.)))
    peak = minimize(lambda r: -float(values(model.density, r, 0.)))
    Br, Bz, *_ = continuous_sample(model, flux.x, 0., 0.00025)
    pressure = (model.ti+model.te)*elementary_charge*values(
        model.density, sep*np.sqrt(1-cosine**2), sep*cosine)
    bg_pressure = (model.ti+model.te)*elementary_charge*model.bg
    edge = edge_slopes(model, radius, .00025)
    return dict(
        equatorial_radius_m=radius, z_minus_m=-sep[0], z_plus_m=sep[-1],
        elongation=(sep[0]+sep[-1])/(2*radius),
        min_surface_radius_m=sep.min(), max_surface_radius_m=sep.max(),
        z_symmetry_error_m=np.max(abs(sep-sep[::-1])),
        equatorial_O_radius_m=flux.x,
        equatorial_O_abs_B_T=np.hypot(Br,Bz),
        reversed_flux_mWb=-2000*np.pi*flux.fun,
        equatorial_peak_radius_m=peak.x, equatorial_peak_m3=-peak.fun,
        density_peak_over_target=-peak.fun/model.peak,
        center_Bz_T=2*float(values(model.potential_factor, 0., 0.)),
        equatorial_Bz_at_surface_T=(edge["inner_Bz_T"]+edge["outer_Bz_T"])/2,
        pressure_background_Pa=bg_pressure,
        pressure_surface_max_error_Pa=np.max(abs(pressure-bg_pressure)),
    )


def edge_slopes(model, radius, h):
    """One-sided radial derivatives at z=0. Avoid stencils straddling either branch."""
    def one_side(sign):
        x = radius + sign*h*np.arange(6)
        p = elementary_charge*(model.ti+model.te)*values(model.density,x,0.)
        F = values(model.potential_factor,x,0.)
        coeff = np.array([48,-36,16,-3])/(sign*12*h)
        dF = np.dot(coeff,F[1:5]-F[0])
        dp = np.dot(coeff,p[1:5]-p[0])
        ddp = np.dot([-154,214,-156,61,-10],p[1:]-p[0])/(12*h*h)
        return dp, ddp, 2*F[0]+radius*dF

    (inside, d2in, bin_), (outside, d2out, bout) = one_side(-1), one_side(1)
    return dict(h_mm=h*1000, inner_Pa_per_m=inside, outer_Pa_per_m=outside,
                abs_jump_Pa_per_m=abs(inside-outside),
                inner_second_Pa_per_m2=d2in, outer_second_Pa_per_m2=d2out,
                abs_jump_second_Pa_per_m2=abs(d2in-d2out),
                inner_Bz_T=bin_, outer_Bz_T=bout)


def equatorial_profile(model, radius, h):
    """Interior peak gradients and current. Include the one-sided surface limit.

    On the equator F_zz at a smooth separatrix equals its common tangential
    derivative. For Hill the normal current-density jump requires an interior
    second radial derivative in the last sample, too.
    """
    r = np.linspace(0.,radius-2.1*h,8192)
    _, _, current, gradient, _, pressure = continuous_sample(model, r, np.zeros_like(r), h)
    slopes = edge_slopes(model, radius, h)
    fr = values(model.potential_factor, radius-h*np.arange(6), 0.)
    fz = values(model.potential_factor, radius, h*np.arange(-2,3))
    dfr = np.dot([-48,36,-16,3],fr[1:5]-fr[0])/(12*h)
    ddfr = np.dot([-154,214,-156,61,-10],fr[1:]-fr[0])/(12*h*h)
    ddfz = np.dot([-1,16,-30,16,-1],fz-fz[2])/(12*h*h)
    current = np.append(current, -(3*dfr + radius*(ddfr+ddfz))/mu_0)
    pressure = np.append(pressure, elementary_charge*(model.ti+model.te)*
                         values(model.density, radius, 0.))
    gradient = np.append(gradient,slopes["inner_Pa_per_m"])
    r = np.append(r,radius)
    ip = np.argmax(abs(gradient))
    ij = np.argmax(abs(current))
    il = np.argmax(abs(gradient)/pressure)
    return dict(h_mm=h*1000,
                peak_abs_dpdr_Pa_per_m=abs(gradient[ip]), dpdr_peak_r_m=r[ip],
                peak_abs_Jphi_Am2=abs(current[ij]), Jphi_peak_r_m=r[ij],
                shortest_pressure_scale_mm=1000*pressure[il]/abs(gradient[il]),
                shortest_pressure_scale_r_m=r[il])


def vacuum_check(model):
    """Check the separate exterior scalar potential against curl(A) in vacuum."""
    mu, wm = leggauss(64)
    sine = np.sqrt(1-mu**2)
    left = (model.radius+model.screen_start)/2
    right = model.screen_start-CUTOFF_BUFFER
    if surface(model,mu).max() >= left:
        raise ValueError("Exterior scalar continuation starts inside plasma")
    t,w = leggauss(48)
    radius = ((t+1)*(right-left)/2+left)[None,:]
    r, z = radius*sine[:,None], radius*mu[:,None]
    weights = wm[:,None]*w[None,:]*radius**2
    h = .00025
    Br,Bz,*_ = continuous_sample(model,r,z,h)

    def scalar_derivative(dr,dz):
        mm, m, p, pp = [values(model.vacuum_scalar, r+j*dr, z+j*dz)
                        for j in (-2,-1,1,2)]
        return (8*(p-m)-(pp-mm))/(12*h)

    diff = np.hypot(Br-scalar_derivative(h,0.),Bz-scalar_derivative(0.,h))
    rel = np.sqrt(np.sum(weights*diff**2)/np.sum(weights*(Br**2+Bz**2)))
    return dict(R_min_m=left, R_max_m=right, relative_B_pct=100*rel,
                max_B_difference_T=diff.max())


def audit(model, order=40):
    if order < 12 or order % 2:
        raise ValueError("Use an even Gauss order >=12")
    g = geometry(model)
    steps = (0.002, 0.001, 0.0005, 0.00025)
    checks = [integral(model,h,order) for h in steps]
    dense = integral(model,steps[-1],order*2)
    result = dict(geometry=g,
                  radial_slopes=[edge_slopes(model,g["equatorial_radius_m"],h)
                                 for h in steps + (.000125,.0000625)],
                  equatorial=[equatorial_profile(model,g["equatorial_radius_m"],h)
                              for h in (.0001,.00005,.000025)],
                  differences=checks, doubled_quadrature=dense)
    if hasattr(model,"vacuum_scalar"):
        result["vacuum_continuation"] = vacuum_check(model)
    return result


def check_hill():
    """Closed-form controls catch sign, axis, normalization and weighting errors."""
    model = Hill()
    results = audit(model)
    g, q = results["geometry"], results["doubled_quadrature"]
    slope = -8*elementary_charge*(model.ti+model.te)*(model.peak-model.bg)/model.radius
    for actual, expected in (
        (g["equatorial_radius_m"],model.radius),
        (g["elongation"],1.0),
        (g["equatorial_O_radius_m"],model.radius/np.sqrt(2)),
        (g["reversed_flux_mWb"],1000*model.flux),
        (g["equatorial_peak_m3"],model.peak),
        (q["volume_m3"],4*np.pi*model.radius**3/3),
        (q["mean_inside_m3"],model.bg+(model.peak-model.bg)*16/35),
        (results["equatorial"][-1]["shortest_pressure_scale_mm"],
         1000*model.radius*model.bg/(8*(model.peak-model.bg))),
        (results["equatorial"][-1]["peak_abs_Jphi_Am2"],-slope/model.bc),
        (results["radial_slopes"][-1]["inner_Pa_per_m"],slope),
    ):
        if not np.isclose(actual,expected,rtol=1.e-7,atol=0.):
            raise ValueError(f"Hill mismatch: {actual} versus {expected}")
    if q["force_inside_excluding_edge_pct"] > 1.e-5 or q["J_vacuum_rms_Am2"] > .1:
        raise ValueError("Analytic Hill residual unexpectedly large")
    return results


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--hill-only",action="store_true",help="Validate the analytic control only")
    cli.add_argument("--out",type=Path,help="Default v3/analysis/independent.json, stdout for --hill-only")
    args = cli.parse_args()
    output = dict(
        domain="R < screen_start - 6 mm. Distances from the separatrix are measured along rays.",
        edge_half_width_mm=BAND*1000,
        core_buffer_mm=INNER_BUFFER*1000,
        force_definition="100 * L2(J x B - grad p) / L2(grad p), axisymmetric volume integral",
        pressure_along_B_definition="100 * L2(B dot grad p) / L2(|B| |grad p|)",
        hill=check_hill(),
    )
    if not args.hill_only:
        from equilibrium import Smooth
        model = Smooth()
        output["smooth"] = audit(model)
        output["smooth"]["dense_integration"] = integral(model,.00025,160)
        output["solver_refinement"] = []
        options = model.options
        for resolution,count in ((240,16),(320,24),(options["resolution"],options["count"])):
            trial = Smooth(**{**options,"resolution":resolution,"count":count})
            diagnostic = integral(trial,.00025,100)
            output["solver_refinement"].append(dict(resolution=resolution, count=count,
                                                   flux_mWb=geometry(trial)["reversed_flux_mWb"],
                                                   **diagnostic))
    text = json.dumps(output,indent=2,allow_nan=False)
    if args.hill_only and not args.out:
        print(text)
    else:
        target = args.out or HERE/"analysis"/"independent.json"
        target.parent.mkdir(exist_ok=True, parents=True)
        target.write_text(text+"\n",encoding="utf8")
        print(target)


if __name__ == "__main__":
    main()
