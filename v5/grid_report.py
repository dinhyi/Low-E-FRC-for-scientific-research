"""Measure a 160³ run at common times with the 112³ V4 reference."""
import argparse
import csv
from dataclasses import replace
from pathlib import Path

import numpy as np

from verify import v4
from data import cube
from v5.prepare import prepare


def measure(trial, times, source):
    model = v4.Hill()
    for ns in times:
        axis, data = cube(trial, ns, source=source)
        if ns == 0:
            space = v4.FieldSpace(axis)
            initial = data
        filtered = v4.smooth(data, space.d, 50)
        B = space.magnetic(filtered[:3])
        N = space.scalar(filtered[3])[None, ...]
        if ns == 0:
            B0, N0 = B, N
            norm_B = space.samples.integral(B0)
            norm_N = space.samples.integral(N0)
        _, b, total_B = space.transform(B - B0, norm_B)
        _, n, total_N = space.transform(N - N0, norm_N)
        geo = v4.geometry(data[2], axis, model.radius)
        shape = v4.shape(data[3] / v4.Q, [axis]*3, model)
        sphere = space.sphere
        flux = geo["midplane_reversed_flux_mWb"]
        if ns == 0:
            flux0 = flux
        row = dict(time_ns=ns, B50_pct=total_B, N50_pct=total_N, B1_pct=b[1],
                   B2_pct=b[2], B4_pct=b[4], N4_pct=n[4], flux_mWb=flux,
                   flux_change_pct=100*(flux/flux0-1), elongation=geo["apparent_elongation"],
                   tilt_deg=shape["density_tilt_deg"], ellipse_pct=100*shape["n2_abs"],
                   B_raw_pct=100*np.linalg.norm((data[:3]-initial[:3])[:, sphere])
                             / np.linalg.norm(initial[:3, sphere]),
                   N_raw_pct=100*np.linalg.norm((data[3]-initial[3])[sphere])
                             / np.linalg.norm(initial[3, sphere]))
        if any(value is None or not np.isfinite(value) for value in row.values()):
            raise ValueError(f"Invalid measurement at {ns} ns")
        yield row


def sampling(cfg):
    """Check the recorded run and convert WarpX step indices to physical ns."""
    dt_ns = cfg["dt_s"] * 1.e9
    expected, _ = prepare(cfg["cells"], cfg["steps"], dt_ns)
    if (cfg["cells"] != 160 or cfg["substeps"] != expected["substeps"]
            or cfg["snapshot_steps"] != expected["snapshot_steps"]):
        raise ValueError("Unexpected 160³ run or snapshot schedule")
    times = [int(step * dt_ns) for step in cfg["snapshot_steps"]]
    trial = replace(v4.TRIAL, name="hill160", cells=160, sub=8, dt_ns=dt_ns,
                    duration_ns=times[-1])
    return trial, times


def write_comparison(out, cfg, times, measurements):
    """Compare either new field measurements or previously archived grid.csv rows."""
    with (Path(__file__).parent / "reference112.csv").open(encoding="utf-8") as f:
        reference = {int(line["time_ns"]): line for line in csv.DictReader(f)}
    rows = []
    for row in measurements:
        ns = int(row["time_ns"])
        if row.keys() != reference[ns].keys():
            raise ValueError(f"Unexpected grid diagnostics at {ns} ns")
        record = dict(time_ns=ns)
        for key, value in row.items():
            if key != "time_ns":
                ref = float(reference[ns][key])
                value = float(value)
                if not np.isfinite(value):
                    raise ValueError(f"Invalid {key} at {ns} ns")
                record[key] = value
                record["v4_" + key] = ref
                record["delta_" + key] = value - ref
        rows.append(record)
    if [row["time_ns"] for row in rows] != times:
        raise ValueError("Missing or misordered measurements")
    out.mkdir(exist_ok=True)
    v4.write_csv(out / "grid_comparison.csv", rows)
    v4.write_report(out / "grid_summary.json", dict(cells=160, steps=cfg["steps"],
                    dt_s=cfg["dt_s"], reference="Windows v4/hill112", times_ns=times, last=rows[-1]))


def report(folder):
    cfg = v4.read(folder / "parameters.json")
    trial, times = sampling(cfg)
    write_comparison(folder / "results", cfg, times, measure(trial, times, folder))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, required=True)
    report(parser.parse_args().run)
