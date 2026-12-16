"""Locate late field peaks in saved Hill snapshots. Run from the project root."""
import argparse
import csv
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path.cwd() / "v1"))
from hill import Hill, Q
from plotfile import read_plot


def measure(folder, step, model):
    path = folder / "fields" / f"step{step:06d}"
    fields = ("Ex", "Ey", "Ez", "Bx", "By", "Bz", "rho", "T_proton")
    index, t, xyz, data = read_plot(path, fields)
    # Historical V4 outputs without run metadata were taken at 1 ns.
    metadata = folder / "parameters.json"
    cfg = json.loads(metadata.read_text()) if metadata.is_file() else {}
    dt = cfg.get("dt_s", 1.e-9)
    if dt not in (5.e-10, 1.e-9) or index != step or not np.isfinite(t) or abs(t - step * dt) > 1.e-16:
        raise ValueError(f"Unexpected step or physical time in {path}")
    x, y, z = np.ix_(*xyz)
    radius = np.sqrt(x*x + y*y + z*z)
    sphere = radius < model.radius
    ni = data["rho"] / Q
    dx = xyz[0][1] - xyz[0][0]
    inside = ni[sphere]
    ns = step * (dt * 1.e9)
    row = dict(time_ns=int(ns) if ns.is_integer() else ns, cells=len(xyz[0]), sphere_ions=inside.sum()*dx**3,
               sphere_Ti_eV=np.average(data["T_proton"][sphere], weights=inside),
               sphere_peak_ni_m3=inside.max(), min_ni_m3=ni.min(),
               below_floor_cells=np.count_nonzero(ni < .5*model.bg))
    for key in ("E", "B"):
        magnitude = np.sqrt(sum(data[key+c]**2 for c in "xyz"))
        if key == "E":
            hot = magnitude > 5.e5
        point = np.unravel_index(magnitude.argmax(), magnitude.shape)
        row[key+"_max"] = magnitude[point]
        for c, axis, i in zip("xyz", xyz, point):
            row[key+"_"+c+"_m"] = axis[i]
        row[key+"_distance_m"] = radius[point]
        row[key+"_ni_m3"] = ni[point]
        row[key+"_inside_max"] = magnitude[sphere].max()
        row[key+"_inside_rms"] = np.sqrt(np.mean(magnitude[sphere]**2))

    row["E_over_500k_Vm_cells"] = np.count_nonzero(hot)
    row["E_over_500k_inside"] = np.count_nonzero(hot & sphere)
    row["E_over_500k_screen"] = np.count_nonzero(
        hot & (radius >= model.screen_start) & (radius < model.screen_end))
    row["E_over_500k_far"] = np.count_nonzero(hot & (radius >= model.screen_end))
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("steps", type=int, nargs="+")
    args = parser.parse_args()
    for i, step in enumerate(args.steps):
        row = measure(args.folder, step, Hill())
        if i == 0:
            writer = csv.DictWriter(sys.stdout, fieldnames=list(row), lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
