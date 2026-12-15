"""Velocity-space moments of identical input draws and the initial electric-field mismatch."""
import argparse
import csv
from dataclasses import replace
import numpy as np
from scipy.optimize import root
from scipy.stats import chi2

from cases import HERE, plan, control
from experiment import make_density
from velocity import sample, match, to_cells, RADIAL
from balance_scan import _deposit, electric_edges
from lattice import lattice
from hill import Hill

OUT = HERE / "analysis"
OUT.mkdir(exist_ok=True)


def write(name, rows):
    with (OUT / name).open("w", newline="", encoding="utf8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def radial_moments(raw, density):
    s = np.sum(raw**2, axis=-1)
    weights = np.broadcast_to(density[...,None], s.shape)
    def mean(a):
        return np.average(a, weights=weights)
    return dict(m2=mean(s), m4=mean(s**2), m6=mean(s**3),
                speed_over_3sigma_pct=100*mean(s>9), speed_over_4sigma_pct=100*mean(s>16))


def pressure_errors(raw, density):
    # p/(e Ti) equals the density times the dimensionless velocity moment.
    # Each sign pair has zero mean at its common position.
    n = density.shape[0]//2
    ones = np.eye(3)
    nodal = _deposit(density, 2)
    cell = to_cells(density[...,None]).mean(1)
    sum_cell = sum_nodes = 0.
    for i in range(3):
        for j in range(i+1):
            e = density*(np.mean(raw[...,i]*raw[...,j], axis=3) - ones[i,j])
            factor = 1 if i == j else 2
            sum_cell += factor*np.sum(to_cells(e[...,None]).mean(1)**2)
            sum_nodes += factor*np.sum(_deposit(e, 2)**2)
    return dict(cell_pressure_error_pct=100*np.sqrt(sum_cell/(3*np.sum(cell**2))),
                nodal_pressure_error_pct=100*np.sqrt(sum_nodes/(3*np.sum(nodal**2))))


def calibrate():
    # An independent seed determines the two constants by the fourth and sixth speed moments.
    case = replace(plan()["grid40_p64_s17"][0], seed=271828)
    raw, density = sample(case), make_density(case)
    def residual(params):
        stats = radial_moments(match(raw, density, params), density)
        return [stats["m4"] - 15, stats["m6"] - 105]
    result = root(residual, [.012, .0007], options={"eps": 1.e-11})
    if not result.success or np.max(np.abs(result.x-RADIAL)) > 1.e-7:
        raise ValueError(result)
    return result.x


def velocity_scan():
    rows = []
    for seed in (17, 53):
        case = plan()[f"grid40_p64_s{seed}"][0]
        raw, density = sample(case), make_density(case)
        for name, params in [("paired", None), ("covariance_only", None), ("matched", RADIAL)]:
            u = raw if name == "paired" else match(raw, density, params)
            result = dict(seed=seed, method=name, **radial_moments(u,density), **pressure_errors(u,density))
            rows.append(result)
            if name != "paired" and result["cell_pressure_error_pct"] > 1.e-9:
                raise ValueError(result)
            if name == "matched" and (abs(result["m4"]/15-1)>.01 or abs(result["m6"]/105-1)>.02):
                raise ValueError(result)
            del u
    rows.append(dict(seed="",method="Maxwell", m2=3, m4=15, m6=105,
                     speed_over_3sigma_pct=100*chi2.sf(9,3),speed_over_4sigma_pct=100*chi2.sf(16,3),
                     cell_pressure_error_pct=0,nodal_pressure_error_pct=0))
    write("velocity.csv", rows)


def compare_fields(n):
    m = Hill()
    case = control("static", n, 16, 120, 4)
    density = make_density(case)
    nd = _deposit(density, 2)
    _, ohm, _ = lattice(m, case, density)
    kinetic = electric_edges(m, nd)
    dx = 2*m.half_box/n
    axis = np.arange(-n//2, n//2)*dx
    rows = []
    for region in ("core", "edge", "box"):
        diff = norm = count = 0
        for i in range(3):
            grid = np.ix_(*[axis+dx/2 if i==j else axis for j in range(3)])
            r = np.sqrt(sum(x*x for x in grid))
            mask = {"core":r<.35,"edge":abs(r-.4)<=.05,"box":r>=0}[region]
            diff += np.sum((ohm[i][mask]-kinetic[i][mask])**2)
            norm += np.sum(kinetic[i][mask]**2)
            count += mask.sum()
        rows.append(dict(cells=n,region=region,dx_mm=dx*1000,edge_components=count,
                         E_error_pct=100*np.sqrt(diff/norm),E_component_rms_error_Vm=np.sqrt(diff/count)))
    return rows


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--calibrate",action="store_true")
    if cli.parse_args().calibrate:
        print("Independent radial constants", calibrate())
    velocity_scan()
    write("electric.csv", [r for n in (40,48,64,80,96,112) for r in compare_fields(n)])
