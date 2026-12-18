"""Read the five 160^3 field snapshots of 03 and 07 from the deployed V5 root.

python -Bu <this file> RUN03 RUN07 OUT
To split the work, run with --case ref, --case low, then --case merge.
The unused run argument in a single-case invocation can be a dash.

Harmonics use each run's own zero-frame norm over the same 0.4 m sphere.
In coefficients.npz the first sample is the initial field, later samples
are changes since t=0. Components are (Br, Bphi, Bz) in T, or ni in m^-3.
Each complex coefficient is the forward Fourier transform divided by Nphi.
"""
import argparse
import csv
import json
import os
from pathlib import Path
import sys

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
import numpy as np

EXPERIMENTS = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(EXPERIMENTS / "04_v6a_body_diagonal_tsc_4us/scripts"))
from analysis import Cubic, TRIAL, NAMES, basis, flux, raw_frame, region, returns, smooth, v4
from axial_spectrum import spectrum

TIMES = (0, 1600, 2400, 3200, 4000)
PEAK = {"ref": 2e21, "low": 5e20}
ROTATION = basis("z")


def check_run(folder, case):
    """Check density scales and reject an accidental grid or TSC mismatch."""
    cfg = json.loads((folder / "parameters.json").read_text())
    verified = json.loads((folder / "verified.json").read_text())
    done = json.loads((folder / "execution.json").read_text())
    deck = dict(line.split(" = ", 1) for line in (folder / "inputs").read_text().splitlines()
                if " = " in line and not line.startswith("#"))
    model = v4.Hill(peak=PEAK[case])
    if not (verified["passed"] and done["returncode"] == 0 and done["frames"] == len(TIMES)
            and done["job"] == verified["job"] == cfg["job"] and done["steps"] == 8000
            and (case != "ref" or cfg["job"] == "1449658")
            and cfg["cells"] == 160 and cfg["ppc"] == 64 and cfg["seed"] == 17
            and cfg["model"]["peak"] == model.peak and cfg["model"]["n_bg_m3"] == model.bg
            and float(deck["hybrid_pic_model.n0_ref"]) == model.peak
            and float(deck["hybrid_pic_model.n_floor"]) == model.bg / 2
            and int(deck["algo.particle_shape"]) == 2 and float(deck["warpx.const_dt"]) == 5e-10):
        raise ValueError(f"Inconsistent {case} run: {folder}")
    return model, cfg["job"]


def modes(space, field, start, case, job, ns, label):
    """Keep absolute harmonics and those of the change separate."""
    norm = space.samples.integral(start)
    _, amplitude, total = space.transform(field - start, norm)
    _, absolute, _ = space.transform(field, norm)
    if not (norm > 0 and np.isfinite(amplitude).all() and np.isfinite(absolute).all()):
        raise ArithmeticError("Invalid spectrum")
    rms0 = np.sqrt(norm / space.weights.sum())
    row = dict(case=case, job=job, time_ns=ns, field=label, total_pct=total,
               high3_pct=np.linalg.norm(amplitude[3:]), above12_pct=np.linalg.norm(amplitude[13:]),
               absolute_high3_pct=np.linalg.norm(absolute[3:]),
               initial_rms=rms0, n4_rms=rms0*amplitude[4]/100,
               absolute4_rms=rms0*absolute[4]/100,
               **{f"n{i}": amplitude[i] for i in range(13)},
               **{f"absolute{i}": absolute[i] for i in range(1, 13)})
    sample = field if ns == 0 else field - start
    coeff = np.fft.rfft(sample, axis=-1, norm="forward")[..., 1:13].copy()
    return row, coeff


def ring(axis, f):
    r2 = axis[:, None]**2 + axis[None, :]**2
    mask = (r2 >= .60**2) & (r2 < .64**2)
    return np.stack([f[key][mask][:, abs(axis) < .24] for key in ("Bx", "By")])


def snapshot(case, job, ns, axis, f, model, initial_flux, initial_ring):
    """Reproduce 04's Hill launch radii and 4/2 mm integration checks."""
    geom = v4.geometry(f["Bz"], axis, model.radius)
    phi = flux(axis, [f[k] for k in NAMES[:3]], ROTATION)
    np.testing.assert_allclose(phi, geom["midplane_reversed_flux_mWb"], rtol=0, atol=1e-10)
    density = f["rho"] / v4.Q
    shape = v4.shape(density, [axis]*3, model)
    e = np.sqrt(sum(f["E"+i]**2 for i in "xyz"))
    short = spectrum(ring(axis, f) - initial_ring)[1] if ns else 0.
    rec, lines = returns(ns, axis, f, ROTATION)
    row = dict(case=case, job=job, **rec, flux_mWb=phi, loss_pct=100*(1-phi/initial_flux),
               rs_m=geom["midplane_zero_radius_m"], elongation=geom["apparent_elongation"],
               center_Bz_T=geom["center_Bz_T"], tilt_deg=shape["density_tilt_deg"],
               ellipse_pct=100*shape["n2_abs"], gap_m2=shape["axis_gap_m2"],
               peak_m3=model.peak, bg_m3=model.bg, floor_m3=model.bg/2,
               nmin_m3=density.min(), nmax_m3=density.max(), below=int((density < model.bg/2).sum()),
               Emax_Vm=e.max(), hot=int((e > 5e5).sum()), short_mT=1000*short,
               short_over_Bcenter_pct=100*short/model.bc,
               both_10mm_pct=100*rec["both_10mm"]/rec["seeds"],
               both_20mm_pct=100*rec["both_20mm"]/rec["seeds"])
    return row, [dict(case=case, job=job, **line) for line in lines]


def coordinates(weights):
    nz, nr = weights.shape
    z = ((np.arange(nz)+.5)*2/nz-1)[:, None] * .4
    r = np.sqrt(.4**2-z*z) * (np.arange(nr)+.5)[None, :] / nr
    return dict(weights=weights, r_m=r, z_m=np.broadcast_to(z, r.shape), time_ns=np.array(TIMES))


def analyze(folder, case):
    model, job = check_run(folder, case)
    rows = {"history": [], "lines": [], "modes": []}
    start = {}
    coeff = {"B": [], "N": []}
    part = region(TRIAL.cells)
    for ns in TIMES:
        axis, f = raw_frame(TRIAL, ns, folder, NAMES[:7])
        if ns == 0:
            space = Cubic(axis[part], rotation=ROTATION)
            initial_ring = ring(axis, f)
            initial_flux = flux(axis, [f[k] for k in NAMES[:3]], ROTATION)
            if not initial_flux > 0:
                raise ArithmeticError("Expected reversed flux at t=0")
        data = np.stack([f[k][(part,)*3] for k in NAMES[:4]])
        filtered = smooth(data, space.d, 50)
        for label, field in (("B", space.magnetic(filtered[:3])),
                             ("N", space.scalar(filtered[3])[None, ...] / v4.Q)):
            if ns == 0:
                start[label] = field
            row, c = modes(space, field, start[label], case, job, ns, label)
            rows["modes"].append(row)
            coeff[label].append(c)
        del data, filtered
        row, lines = snapshot(case, job, ns, axis, f, model, initial_flux, initial_ring)
        rows["history"].append(row)
        rows["lines"].extend(lines)
        print(case, job, ns, "ns", "B4 (%)", rows["modes"][-2]["n4"],
              "both_10mm", row["both_10mm"], flush=True)
        del f
    return dict(**coordinates(space.weights), B=np.stack(coeff["B"]), N=np.stack(coeff["N"]),
                tables=np.array(json.dumps(rows, allow_nan=False, default=lambda x: x.item())))


def overlaps(parts):
    """The modulus permits one global phase shift. The real part does not."""
    w = parts["ref"]["weights"][None, ..., None]
    for label in ("B", "N"):
        for i, ns in enumerate(TIMES):
            a, b = (parts[case][label][i] for case in PEAK)
            denom = np.sqrt(np.sum(w*abs(a)**2, axis=(0,1,2))*np.sum(w*abs(b)**2, axis=(0,1,2)))
            cross = np.sum(w*a.conj()*b, axis=(0,1,2))
            for m in range(1, 13):
                # Suppress phases of round-off harmonics, especially at t=0.
                key = ("absolute" if not ns else "n") + str(m)
                amplitudes = [parts[c]["rows"]["modes"][2*i + int(label == "N")][key] for c in PEAK]
                valid = min(amplitudes) >= 1e-10 and denom[m-1] > 0
                p = cross[m-1]/denom[m-1] if valid else None
                if valid and abs(p) > 1:
                    if abs(p) > 1 + 1e-12:
                        raise ArithmeticError("Unphysical overlap")
                    p /= abs(p)
                yield dict(time_ns=ns, field=label, n=m, signal="delta" if ns else "initial",
                           ref_pct=amplitudes[0], low_pct=amplitudes[1],
                           overlap=abs(p) if valid else None, real_overlap=p.real if valid else None,
                           imag_overlap=p.imag if valid else None,
                           phase_shift_deg=-np.angle(p, deg=True)/m if valid and abs(p)>1e-12 else None)


def growth(rows):
    for case in PEAK:
        for label in ("B", "N"):
            t = {r["time_ns"]: r for r in rows if r["case"] == case and r["field"] == label}
            for n in range(1, 13):
                for lo, hi in ((1600,2400), (2400,3200), (3200,4000), (2400,4000)):
                    a, b = (t[k][f"n{n}"] for k in (lo,hi))
                    yield dict(case=case, field=label, n=n, start_ns=lo, end_ns=hi,
                               start_pct=a, end_pct=b,
                               gamma_per_us=1000*np.log(b/a)/(hi-lo) if min(a,b)>0 else None)


def save_npz(path, values):
    tmp = path.with_suffix(".staging")
    with tmp.open("wb") as stream:
        np.savez_compressed(stream, **values)
    tmp.replace(path)


def merge(parts, out):
    grid = coordinates(parts["ref"]["weights"])
    arrays = dict(grid)
    for case, part in parts.items():
        for key, val in grid.items():
            np.testing.assert_array_equal(part[key], val)
        part["rows"] = json.loads(part["tables"].item())
        for label in ("B", "N"):
            arrays[f"{case}_{label}4"] = part[label][..., 3]
    tables = {key: [row for c in PEAK for row in parts[c]["rows"][key]]
              for key in ("modes", "lines", "history")}
    tables["overlap"] = list(overlaps(parts))
    tables["growth"] = list(growth(tables["modes"]))
    for name, rows in tables.items():
        tmp = out / (name+".staging")
        with tmp.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        tmp.replace(out / (name+".csv"))
    save_npz(out / "coefficients.npz", arrays)
    for row in tables["growth"]:
        if row["n"] == 4 and row["start_ns"] == 2400 and row["end_ns"] == 4000:
            print(row, flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("ref", type=Path)
    p.add_argument("low", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--case", choices=("ref","low","merge","all"), default="all")
    args = p.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    parts = {}
    for case in PEAK:
        folder = getattr(args, case)
        path = args.out / "parts" / (case+".npz")
        if args.case in (case, "all"):
            parts[case] = analyze(folder, case)
            if args.case == case:
                path.parent.mkdir(exist_ok=True)
                save_npz(path, parts[case])
                return
        elif args.case == "merge":
            _, job = check_run(folder, case)
            with np.load(path, allow_pickle=False) as archive:
                parts[case] = dict(archive)
            first = json.loads(parts[case]["tables"].item())["history"][0]
            if first["case"] != case or first["job"] != job:
                raise ValueError(f"Stale intermediate {path}")
    merge(parts, args.out)


if __name__ == "__main__":
    main()
