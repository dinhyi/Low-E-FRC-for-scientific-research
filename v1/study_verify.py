"""Audit the saved WarpX runs without launching a new simulation."""
import csv
from dataclasses import asdict
import json

import numpy as np

from plotfile import read_plot
from series import cases
from study_analysis import info, OUT, RUNS, table

FIELDS = ("rho", "Bx", "By", "Bz", "Ex", "Ey", "Ez", "T_proton", "divB")


def verify_case(case):
    path = RUNS / case.name
    cfg, metrics, checks, _ = info(case.name)
    log = (path / "warpx.log").read_text(encoding="utf8", errors="replace")
    if not any(line.split() == ["have_gpu", "=", "False"] for line in log.splitlines()):
        raise ValueError(f"{case.name}: expected a CPU run")
    if cfg["case"] != asdict(case):
        raise ValueError(f"{case.name}: parameter mismatch")
    loading = json.loads((path / "loading.json").read_text())
    if loading["particles"] != cfg["particles"]:
        raise ValueError(f"{case.name}: particle count")
    if case.loading == "paired" and np.linalg.norm(loading["bulk_proper_ms"]) > 1e-8:
        raise ValueError(f"{case.name}: initial bulk motion")
    if not all(np.isfinite(metrics[key]).all() for key in metrics.dtype.names):
        raise ValueError(f"{case.name}: nonfinite diagnostics")
    if checks["max_B_yee_error_T"] > 1e-10 or checks["max_E_yee_error_Vm"] > 1e-6:
        raise ValueError(f"{case.name}: initial field mismatch")
    steps = metrics["step"].astype(int)
    expected = {f"step{step:06d}" for step in steps}
    if expected != {p.name for p in (path / "fields").glob("step*")}:
        raise ValueError(f"{case.name}: field output list mismatch")
    for step in steps:
        frame = path / "fields" / f"step{step:06d}"
        index, t, xyz, data = read_plot(frame, FIELDS)
        if index != step or abs(t - step * cfg["dt_s"]) > 1e-16:
            raise ValueError(f"{frame}: step or time mismatch")
        if any(len(x) != case.cells for x in xyz) or data["rho"].min() <= 0:
            raise ValueError(f"{frame}: grid or density")
    record = dict(asdict(case), ppc=cfg["ppc"], frames=len(steps),
                  inputs_sha256=cfg["inputs_sha256"])
    record.update({key: value for key, value in checks.items() if key.startswith("max_")})
    return record


def read_rows(filename):
    with (OUT / filename).open(newline="") as stream:
        return list(csv.DictReader(stream))


def main():
    manifest = [verify_case(case) for case in cases().values()]
    pairs = read_rows("responses.csv")
    if len(pairs) != 10 or len({row["pair"] for row in pairs}) != 10:
        raise ValueError("Incomplete perturbation pairs")
    for row in pairs:
        data = read_rows(row["pair"] + ".csv")
        if len(data) != int(row["end_ns"]) // 20 + 1:
            raise ValueError(row["pair"])
        if not np.isclose(float(data[-1]["amplitude_ratio"]), float(row["ratio_end"])):
            raise ValueError(row["pair"])
    fractions = {(row["pair"], row["time_ns"]): float(row["fraction_pct"])
                 for row in read_rows("harmonics.csv")}
    fine = read_rows("harmonics_finer_quadrature.csv")
    changes = [abs(float(row["fraction_pct"]) - fractions[row["pair"], row["time_ns"]])
               for row in fine if row["time_ns"] in ("600", "1600")]
    if len(changes) != 8:
        raise ValueError("Missing 3D harmonic comparisons")
    summary = dict(cases=len(manifest), frames=sum(r["frames"] for r in manifest),
                   fields_per_frame=len(FIELDS), pairs=len(pairs),
                   max_quadrature_change_pp_at_600_and_1600_ns=max(changes))
    for key in manifest[0]:
        if key.startswith("max_"):
            summary[key] = max(row[key] for row in manifest)
    table(OUT / "manifest.csv", manifest)
    result = json.dumps(summary, indent=2)
    (OUT / "verification.json").write_text(result + "\n", encoding="utf8")
    print(result)


if __name__ == "__main__":
    main()

