"""Compare seven Hill 112³ snapshots against V4. Run from the project root.

python linux_v4/compare.py --run RUN --out OUT
python linux_v4/compare.py --self-test          # requires local V4 data
python linux_v4/compare.py --make-reference     # rebuild the portable tables locally

Each run is differenced against its own initial state for the V4 diagnostics.
Independent absolute field comparisons use the common central 88³ cells, in
11³ blocks of 8³ cells. They cannot detect all grid-scale differences.
"""
import argparse
import csv
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "v4"))
from cases4 import OUT, plan
from data import WAVES, coordinates, cube, directory, read, region, write_csv
from measure import FieldSpace, Hill, Q, geometry, shape, smooth, squared
from plotfile import read_plot

TRIAL = plan()["hill112"]
TIMES = tuple(range(0, 121, 20))
REF = HERE / "reference"
# Engineering tolerances for replaying the SAME realization on different
# hardware. All values are absolute, including percentage-point differences.
# A failure requests inspection and does not establish a physical instability.
LIMITS = {
    "B_raw_pct": 1e-4, "N_raw_pct": 1e-4, "B50_pct": 1e-5, "N50_pct": 1e-5,
    "B1_pct": 1e-5, "B2_pct": 1e-5, "B4_pct": 1e-5, "N4_pct": 1e-5,
    "flux_mWb": 1e-5, "elongation": 1e-6, "tilt_deg": 1e-5, "ellipse_pct": 1e-5,
    "peak_ni_1e21_m3": 1e-5,
}
FIELD_LIMITS = {"block_B_error_pct": 1e-4, "block_N_error_pct": 1e-4,
                "complex_B4_error_pct": 1e-5}


def write_report(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def read_frame(run, ns):
    if run is None:  # Local test only. Never substitute V4 data for a missing plot.
        return cube(TRIAL, ns)
    path = run / "fields" / f"step{ns:06d}"
    step, t, xyz, fields = read_plot(path, WAVES)
    axis = coordinates(TRIAL)
    if (step != ns or not np.isclose(t, ns*1e-9, rtol=0, atol=1e-16)
            or any(a.shape != axis.shape or not np.allclose(a, axis, rtol=1e-12, atol=1e-14)
                   for a in xyz)):
        raise ValueError(f"Unexpected step, time or grid at {path}")
    sl = region(TRIAL.cells)
    return xyz[0][sl], np.stack([fields[key][sl, sl, sl] for key in WAVES])


def frames(run):
    model = Hill()
    for ns in TIMES:
        axis, data = read_frame(run, ns)
        if ns == 0:
            space = FieldSpace(axis)
            mask = space.sphere
            initial = data
            raw_B = np.linalg.norm(initial[:3, mask])
            raw_N = np.linalg.norm(initial[3, mask])
        filtered = smooth(data, space.d, 50)
        B = space.magnetic(filtered[:3])
        N = space.scalar(filtered[3])[None, ...]
        if ns == 0:
            B0, N0 = B, N
            norm_B = space.samples.integral(B0)
            norm_N = space.samples.integral(N0)
        c4, B_modes, B_total = space.transform(B - B0, norm_B)
        _, N_modes, N_total = space.transform(N - N0, norm_N)
        geo = geometry(data[2], axis, model.radius)
        sh = shape(data[3] / Q, [axis]*3, model)
        delta = data - initial
        row = dict(
            time_ns=ns, B_raw_pct=100*np.linalg.norm(delta[:3, mask])/raw_B,
            N_raw_pct=100*np.linalg.norm(delta[3, mask])/raw_N,
            B50_pct=B_total, N50_pct=N_total, B1_pct=B_modes[1], B2_pct=B_modes[2],
            B4_pct=B_modes[4], N4_pct=N_modes[4], flux_mWb=geo["midplane_reversed_flux_mWb"],
            elongation=geo["apparent_elongation"], tilt_deg=sh["density_tilt_deg"],
            ellipse_pct=100*sh["n2_abs"], peak_ni_1e21_m3=data[3, mask].max()/Q/1e21,
        )
        if not all(v is not None and np.isfinite(v) for v in row.values()):
            raise ValueError(f"Invalid diagnostics at {ns} ns: {row}")
        blocks = data.reshape(4, 11, 8, 11, 8, 11, 8).mean(axis=(2, 4, 6))
        yield row, blocks, c4


def make_reference():
    """Use the published V4 series and verify each extracted value before writing."""
    history = OUT / TRIAL.name
    with (history / "history.csv").open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f))[:len(TIMES)]
    with np.load(history / "modes.npz", allow_pickle=False) as modes:
        np.testing.assert_array_equal(modes["t_ns"][:len(TIMES)], TIMES)
        reference_c4 = modes["delta_B4_T"][:len(TIMES)]
        weights = modes["weights"]
        norm_B = modes["norm_B0_T2m3"]
    averages, metrics = [], []
    for i, (row, blocks, c4) in enumerate(frames(None)):
        if rows[i]["case"] != TRIAL.name or int(rows[i]["time_ns"]) != row["time_ns"]:
            raise ValueError("V4 reference timeline mismatch")
        source = {k: float(rows[i][k]) for k in LIMITS if k != "peak_ni_1e21_m3"}
        for k, value in source.items():
            np.testing.assert_allclose(row[k], value, rtol=1e-10, atol=1e-11, err_msg=k)
        np.testing.assert_allclose(c4, reference_c4[i], rtol=2e-7, atol=1e-15)
        averages.append(blocks)
        metrics.append(dict(time_ns=row["time_ns"], **source, peak_ni_1e21_m3=row["peak_ni_1e21_m3"]))
    REF.mkdir(exist_ok=True)
    write_report(REF / "hill112.json", dict(loading=read(directory(TRIAL) / "loading.json"),
                                            metrics=metrics))
    np.savez_compressed(REF / "hill112.npz", blocks=averages, delta_B4_T=reference_c4,
                        weights=weights, norm_B=norm_B)


def compare(run):
    expected = read(REF / "hill112.json")
    loading = read((directory(TRIAL) if run is None else run) / "loading.json")
    failures = []
    for key in ("particles", "weight", "kinetic_eV", "bulk_proper_ms"):
        a, b = np.asarray(loading[key]), np.asarray(expected["loading"][key])
        if a.shape != b.shape or not np.allclose(a, b, rtol=1e-10, atol=1e-6):
            failures.append(f"loading.{key}")
    with np.load(REF / "hill112.npz", allow_pickle=False) as f:
        blocks0, c40 = f["blocks"], f["delta_B4_T"]
        weights, norm_B = f["weights"], float(f["norm_B"])
    if (tuple(r["time_ns"] for r in expected["metrics"]) != TIMES or
            blocks0.shape != (7, 4, 11, 11, 11) or c40.shape != (7, 3, 64, 32)):
        raise ValueError("Invalid V4 reference")
    records = []
    for i, (row, blocks, c4) in enumerate(frames(run)):
        reference = expected["metrics"][i]
        record = dict(row)
        for key in LIMITS:
            record["v4_" + key] = reference[key]
            record["delta_" + key] = row[key] - reference[key]
        for label, index in (("B", slice(3)), ("N", 3)):
            ref = blocks0[i, index]
            record[f"block_{label}_error_pct"] = 100*np.linalg.norm(blocks[index]-ref)/np.linalg.norm(ref)
        record["complex_B4_error_pct"] = 100*np.sqrt(2*squared(c4-c40[i], weights)/norm_B)
        for key, limit in {**LIMITS, **FIELD_LIMITS}.items():
            error = abs(record["delta_" + key] if key in LIMITS else record[key])
            if not np.isfinite(error) or error > limit:
                failures.append(f"{row['time_ns']} ns {key}: {error:.8g} > {limit:g}")
        records.append(record)
    maxima = {k: max(abs(r["delta_" + k]) for r in records) for k in LIMITS}
    maxima.update({k: max(r[k] for r in records) for k in FIELD_LIMITS})
    summary = dict(passed=not failures, failures=failures, reference="v4/hill112",
                   time_ns=TIMES, loading=loading, reference_loading=expected["loading"],
                   limits={**LIMITS, **FIELD_LIMITS}, max_abs_delta=maxima,
                   last=row, reference_last=reference)
    return summary, records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--run", type=Path)
    action.add_argument("--self-test", action="store_true")
    action.add_argument("--make-reference", action="store_true")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    if args.run is not None and args.out is None:
        parser.error("--run requires --out")
    if args.make_reference:
        make_reference()
        return
    summary, records = compare(args.run)
    summary["self_test"] = args.self_test
    if args.out is not None:
        args.out.mkdir(parents=True, exist_ok=True)
        write_csv(args.out / "metrics.csv", records)
        write_report(args.out / "summary.json", summary)
    print(json.dumps(summary, indent=2, allow_nan=False))
    if not summary["passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
