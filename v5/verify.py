"""Verify the eight-block HIP replay of Hill 112³ over 0–120 ns.

python v5/verify.py --run RUN --out REPORT [--linux-run CPU_RUN]
The portable V4 reference is always checked. With --linux-run the same limits
also apply directly between the two Linux programs at all seven times.
"""
import argparse
import json
from itertools import product
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from linux_v4 import check_diagnostics as diagnostics
from linux_v4 import compare as v4
from balance_scan import _deposit, average
from experiment import make_density
from lattice import cell_fields, lattice
from plotfile import read_plot, vismf_meta

# Same acceptance limits as v4/run.py startup(), for the matched velocity case.
STARTUP_LIMITS = dict(max_B_error_T=1.e-10, max_E_error_Vm=1.e-6, max_relative_n_error=1.e-10,
                      max_Ti_error_eV=0.05, bulk_proper_ms=1.e-7, kinetic_error_eV=1.e-7)


def check_blocks(run):
    """Verify physical subdomains, independent of how MPI grouped the output files."""
    half = v4.TRIAL.cells // 2
    origins = set(product((0, half), repeat=3))
    for ns in v4.TIMES:
        path = run / "fields" / f"step{ns:06d}" / "Level_0" / "Cell"
        boxes = [entry[3] for entry in vismf_meta(path)]
        if (len(boxes) != 8 or {box[0] for box in boxes} != origins
                or any(tuple(a+half-1 for a in lo) != hi for lo, hi, _ in boxes)):
            raise ValueError(f"Expected eight {half}³ blocks at {path}")


def startup(run, loading, failures):
    """Check the entire reconstructed first frame against the discrete V4 solution."""
    step, t, _, data = read_plot(run / "fields/step000000",
                                 "rho Bx By Bz Ex Ey Ez T_proton divB".split())
    if step != 0 or t != 0:
        raise ValueError("First frame does not start at t = 0")
    model, case = v4.Hill(), v4.TRIAL.case()
    density = make_density(case)
    target = cell_fields(lattice(model, case, density))
    rho = _deposit(density, 2)
    for axis in range(3):
        rho = average(rho, axis, 1)
    errors = dict(
        max_B_error_T=max(np.max(np.abs(data[k]-target[k])) for k in ("Bx", "By", "Bz")),
        max_E_error_Vm=max(np.max(np.abs(data[k]-target[k])) for k in ("Ex", "Ey", "Ez")),
        max_relative_n_error=np.max(np.abs(data["rho"]/(v4.Q*rho)-1)),
        max_Ti_error_eV=np.max(np.abs(data["T_proton"]-model.ti)),
        bulk_proper_ms=np.linalg.norm(loading["bulk_proper_ms"]),
        kinetic_error_eV=abs(loading["kinetic_eV"]-model.ti),
    )
    for key, limit in STARTUP_LIMITS.items():
        if not np.isfinite(errors[key]) or errors[key] > limit:
            failures.append(f"startup {key}: {errors[key]:.8g} > {limit:g}")
    if loading["particles"] != case.cells**3 * 64:
        failures.append("startup macro particle count")
    return dict(errors=errors, limits=STARTUP_LIMITS, max_divB_Tpm=np.max(np.abs(data["divB"])))


def histories(run, linux_run, failures):
    """Use actual WarpX counts, not just the statistics from the input generator."""
    folder = run / "diags/reducedfiles"
    reference = (linux_run / "diags/reducedfiles" if linux_run else diagnostics.REFERENCE)
    expected = v4.read(v4.REF / "hill112.json")["loading"]
    count = np.loadtxt(folder / "count.txt", ndmin=2)
    if not np.all(count[:, 2:4] == expected["particles"]):
        failures.append("WarpX total or proton count")
    if count.shape[1] < 6 or not np.allclose(count[:, 4:6], expected["weight"], rtol=1.e-10, atol=0):
        failures.append("WarpX total or proton weight")
    compare_history = bool(linux_run) or reference.is_dir()
    checks = {}
    for key, (name, stride, column, atol, rtol) in diagnostics.CHECKS.items():
        series = diagnostics.series(folder, name, stride, column, False)
        if not np.isfinite(series).all():
            raise ValueError(f"Non-finite {key}")
        result = dict(samples=len(series), final=series[-1])
        if compare_history:
            ref = diagnostics.series(reference, name, stride, column, linux_run is None)
            delta = np.abs(series - ref)
            result.update(max_abs_difference=delta.max(), step_at_max=int(delta.argmax())*stride,
                          reference_final=ref[-1], atol=atol, rtol=rtol)
            if not np.allclose(series, ref, rtol=rtol, atol=atol):
                failures.append(f"reduced diagnostics {key}")
        checks[key] = result
    return dict(reference=str(reference) if compare_history else None, checks=checks)


def linux_differences(run, linux_run, failures):
    """Compare 13 diagnostics, block means and the complex n=4 magnetic coefficient."""
    with np.load(v4.REF / "hill112.npz", allow_pickle=False) as f:
        weights, norm = f["weights"], float(f["norm_B"])
    limits = {**v4.LIMITS, **v4.FIELD_LIMITS}
    rows = []
    for hip, cpu in zip(v4.frames(run), v4.frames(linux_run), strict=True):
        row, blocks, c4 = hip
        ref, blocks0, c40 = cpu
        error = {key: row[key]-ref[key] for key in v4.LIMITS}
        for field, idx in (("B", slice(3)), ("N", 3)):
            error[f"block_{field}_error_pct"] = (
                100*np.linalg.norm(blocks[idx]-blocks0[idx])/np.linalg.norm(blocks0[idx]))
        error["complex_B4_error_pct"] = 100*np.sqrt(2*v4.squared(c4-c40, weights)/norm)
        for key, value in error.items():
            if not np.isfinite(value) or abs(value) > limits[key]:
                failures.append(f"Linux {row['time_ns']} ns {key}: {abs(value):.8g} > {limits[key]:g}")
        rows.append(dict(time_ns=row["time_ns"], **error))
    return rows


def verify(run, out, linux_run=None):
    if linux_run is not None and linux_run.resolve() == run.resolve():
        raise ValueError("CPU and HIP results must be independent runs")
    check_blocks(run)
    summary, records = v4.compare(run)
    failures = summary["failures"]
    summary["startup"] = startup(run, summary["loading"], failures)
    summary["diagnostics"] = histories(run, linux_run, failures)
    summary["linux_reference"] = str(linux_run) if linux_run else None
    out.mkdir(parents=True, exist_ok=True)
    if linux_run:
        rows = linux_differences(run, linux_run, failures)
        v4.write_csv(out / "linux_differences.csv", rows)
        summary["linux_max_abs_delta"] = {
            key: max(abs(row[key]) for row in rows) for key in summary["limits"]}
    summary.update(passed=not failures, blocks_per_frame=8)
    v4.write_csv(out / "metrics.csv", records)
    v4.write_report(out / "summary.json", summary)
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--linux-run", type=Path)
    args = parser.parse_args()
    result = verify(args.run, args.out, args.linux_run)
    print(json.dumps(result, indent=2, allow_nan=False))
    if not result["passed"]:
        raise SystemExit(1)
