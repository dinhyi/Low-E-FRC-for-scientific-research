"""Prepare one eight-rank Hill run, or audit its WarpX output after mpirun."""
import argparse
import json
import math
import mmap
import os
from pathlib import Path
import re
import shutil
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from v5.initial import BLOCKS, BYTES_PER_CELL
from hill import Hill, MP, MU, Q
from plotfile import vismf_meta


def write_json(path, data):
    with path.open("x", encoding="utf-8") as stream:
        json.dump(data, stream, indent=2, allow_nan=False)
        stream.write("\n")


def check_build(build):
    build = build.resolve(strict=True)
    cache = {}
    for line in (build / "CMakeCache.txt").read_text().splitlines():
        if line and not line.startswith(("#", "//")) and ":" in line and "=" in line:
            key, val = line.split("=", 1)
            cache[key.split(":", 1)[0]] = val
    expected = dict(WarpX_DIMS="3", WarpX_COMPUTE="HIP", WarpX_MPI="ON", WarpX_PYTHON="OFF",
                    WarpX_PRECISION="DOUBLE", WarpX_PARTICLE_PRECISION="DOUBLE")
    for key, value in expected.items():
        if cache.get(key) != value:
            raise ValueError(f"Expected {key}={value}, found {cache.get(key)}")
    src = Path(cache["CMAKE_HOME_DIRECTORY"])
    versions = json.loads((src / "dependencies.json").read_text())
    if versions["version_warpx"] != "26.11" or versions["version_amrex"] != "26.11":
        raise ValueError("Expected WarpX and AMReX 26.11")
    binary = (build / "bin/warpx.3d").resolve(strict=True)
    if not binary.is_relative_to(build) or not os.access(binary, os.X_OK):
        raise ValueError("Expected an executable from the independent V5 build")
    with binary.open("rb") as stream, mmap.mmap(stream.fileno(), 0, access=mmap.ACCESS_READ) as data:
        if data.find(b"Low-E FRC initialized: cells=") < 0:
            raise ValueError("The executable has no V5 initializer")
    return dict(binary=str(binary), version="26.11", settings=expected)


def prepare(cells, steps):
    if (cells, steps) not in ((112, 120), (160, 120), (160, 1600)):
        raise ValueError("Supported (cells, steps): (112,120), (160,120), (160,1600)")
    model = Hill()
    dt = 1.e-9
    dx = 2 * model.half_box / cells
    substeps = 4 if cells == 112 else 8
    bound = 1.65 * model.bc
    hall = dt * 3 * bound / (MU * Q * .5 * model.bg * dx**2 * substeps)
    gyro = dt * Q * bound / MP
    crossing = dt * 6 * math.sqrt(model.ti * Q / MP) / dx
    if hall > .25 or gyro > .15 or crossing > .25 or substeps % 2:
        raise ArithmeticError("Outside the V4 time-step estimates")
    snapshots = list(range(0, 121, 20)) + list(range(200, steps + 1, 200))
    lines = (ROOT / "linux_v4/inputs").read_text(encoding="ascii").splitlines()
    base = dict(line.split(" = ", 1) for line in lines if line and not line.startswith("#"))
    if (float(base["warpx.const_dt"]) != dt or int(base["warpx.random_seed"]) != 17
            or float(base["hybrid_pic_model.n_floor"]) != .5 * model.bg
            or float(base["hybrid_pic_model.elec_temp"]) != model.te
            or float(base["hybrid_pic_model.n0_ref"]) != model.peak
            or base["proton.injection_style"] != "none" or base["energy.intervals"] != "20"):
        raise ValueError("Linux V4 inputs no longer match the expected Hill reference")
    lines[0] = "# Requires the WarpX 26.11 V5 initializer and LOW_E_FRC_INIT."
    replacements = {
        "amr.n_cell": f"{cells} {cells} {cells}",
        "amr.max_grid_size": cells // 2,
        "max_step": steps,
        "hybrid_pic_model.substeps": substeps,
        "snapshots.intervals": "20" if steps == 120 else "0:120:20,200:1600:200",
    }
    for key, value in replacements.items():
        index, = [i for i, line in enumerate(lines) if line.startswith(key + " = ")]
        lines[index] = f"{key} = {value}"
    # Keep the site MPI configuration used by the formation and transport runs.
    lines.append("amrex.use_gpu_aware_mpi = 0")
    deck = "\n".join(lines) + "\n"
    initial_bytes = cells**3 * BYTES_PER_CELL
    fields_bytes = cells**3 * 9 * 8 * len(snapshots)
    budget = math.ceil(1.15 * (initial_bytes + fields_bytes)) + 250_000_000
    cfg = dict(model=model.report(), cells=cells, block_cells=cells//2, ranks=8,
               dx_m=dx, dt_s=dt, steps=steps, every=20, snapshot_steps=snapshots,
               seed=17, ppc=64, particles=cells**3 * 64, substeps=substeps,
               hall_estimate=hall, gyro_estimate=gyro, particle_crossing_estimate=crossing,
               initial_bytes=initial_bytes, fields_bytes_estimate=fields_bytes,
               budget_bytes=budget, budget_inodes=160 + 24 * len(snapshots))
    return cfg, deck


def use_existing_initial(cfg, job, runs):
    """Share an already checked 160³ initial state. Always start at step zero."""
    if not re.fullmatch(r"[1-9][0-9]*", job) or (cfg["cells"], cfg["steps"]) != (160, 1600):
        raise ValueError("Initial data reuse requires a 160³ short-run job ID and 1600 target steps")
    folder = runs.resolve(strict=True) / f"job-{job}"
    initial = folder / "initial"
    if folder.is_symlink() or initial.is_symlink():
        raise ValueError("Expected an original job directory and original initial data")
    previous = json.loads((folder / "parameters.json").read_text())
    done = json.loads((folder / "execution.json").read_text())
    summary = json.loads((folder / "results/grid_summary.json").read_text())
    keys = ("cells", "block_cells", "ranks", "model", "seed", "ppc", "particles", "dt_s", "substeps")
    if (any(previous[k] != cfg[k] for k in keys)
            or previous["job"] != job or previous["steps"] != 120
            or done["job"] != job or done["returncode"] != 0 or done["steps"] != 120
            or summary["cells"] != 160 or summary["times_ns"] != list(range(0, 121, 20))):
        raise ValueError("Prior job does not match the required short-run setup")
    load = json.loads((initial / "loading.json").read_text())
    if ((initial / "ready.txt").read_text().strip() != "160"
            or load != json.loads((folder / "loading.json").read_text())
            or load["particles"] != cfg["particles"] or abs(load["kinetic_eV"] - cfg["model"]["ti"]) > 1.e-7):
        raise ValueError("The stored loading statistics are inconsistent")
    for block in BLOCKS:
        path = initial / "block_{}{}{}.bin".format(*block)
        if path.is_symlink() or not path.is_file() or path.stat().st_size != cfg["initial_bytes"] // 8:
            raise ValueError(f"Missing or incomplete block {path}")
    cfg.update(initial_from_job=job, initial_directory=str(initial),
               budget_bytes=math.ceil(1.15 * cfg["fields_bytes_estimate"]) + 250_000_000)
    return initial


def check_space(folder, cfg):
    available = shutil.disk_usage(folder).free
    if "FRC_QUOTA_FREE_BYTES" in os.environ:
        available = min(available, int(os.environ["FRC_QUOTA_FREE_BYTES"]))
    if available < cfg["budget_bytes"]:
        raise OSError(f"Need {cfg['budget_bytes']} bytes, available {available}")
    if hasattr(os, "statvfs"):
        stat = os.statvfs(folder)
        if stat.f_files and stat.f_favail < cfg["budget_inodes"]:
            raise OSError("Insufficient free inodes")


def finish(folder):
    cfg = json.loads((folder / "parameters.json").read_text())
    n, steps, substeps = cfg["cells"], cfg["steps"], cfg["substeps"]
    log = (folder / "warpx.log").read_text(errors="replace")
    markers = ("MPI initialized with 8 MPI processes", "HIP initialized with 8 devices.",
               f"Low-E FRC initialized: cells={n} particles={cfg['particles']}",
               f"STEP {steps} ends.", "finalized")
    for marker in markers:
        if marker not in log:
            raise ValueError("Missing WarpX log entry: " + marker)
    for message in ("amrex::Abort", "Unused ParmParse Variables:", "Restarting this step using RKF45"):
        if message in log:
            raise ValueError(message)
    devices = [(folder / f"device.{i}.txt").read_text().strip() for i in range(8)]
    if len(set(devices)) != 8 or not all(devices):
        raise RuntimeError(f"Expected eight distinct DCUs: {devices}")
    halves = re.findall(r"B-field update (1st|2nd) half: (\d+) accepted, (\d+) rejected substeps "
                        r"\(dt_sub_final/dt_half = ([\d.eE+-]+), m_substeps = (\d+)\)", log)
    if len(halves) != 2 * steps:
        raise ArithmeticError("Incomplete magnetic step history")
    for index, (half, accepted, rejected, ratio, controller) in enumerate(halves):
        if (half != ("1st", "2nd")[index % 2] or int(accepted) != substeps // 2
                or int(rejected) or float(ratio) != 2 / substeps or int(controller) != substeps):
            raise ArithmeticError(f"Unexpected magnetic substeps at step {index // 2 + 1}")
    weights = json.loads((folder / "loading.json").read_text())["weight"]
    for name in ("count", "extrema", "energy"):
        values = np.loadtxt(folder / "diags/reducedfiles" / f"{name}.txt", ndmin=2)
        timeline = np.arange(0, steps + 1, cfg["every"] if name == "energy" else 1)
        if (not np.isfinite(values).all() or not np.array_equal(values[:, 0], timeline)
                or not np.allclose(values[:, 1], timeline * cfg["dt_s"], rtol=1.e-10, atol=1.e-18)):
            raise ValueError(f"Incomplete or invalid {name} data")
        if name == "count" and (not np.all(values[:, 2] == cfg["particles"])
                                or not np.allclose(values[:, 4], weights, rtol=1.e-9, atol=0)):
            raise ArithmeticError("Particle count or weight drift")
    frames = [folder / "fields" / f"step{i:06d}" for i in cfg["snapshot_steps"]]
    if sorted((folder / "fields").glob("step*")) != frames:
        raise ValueError("Unexpected snapshot schedule")
    for frame in frames:
        blocks = vismf_meta(frame / "Level_0/Cell")
        if (not (frame / "Header").is_file() or len(blocks) != 8
                or any(record[-1] != 9 for record in blocks)):
            raise ValueError(f"Incomplete eight-block snapshot {frame}")
    write_json(folder / "execution.json", dict(returncode=0, job=cfg["job"], devices=devices,
               steps=steps, substeps=substeps, frames=len(frames),
               seconds_including_initialization=time.time() - cfg["start_unix"]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", type=int, choices=(112, 160), default=112)
    parser.add_argument("--steps", type=int, choices=(120, 1600), default=120)
    parser.add_argument("--build", type=Path, help="check the isolated HIP executable before loading")
    parser.add_argument("--initial-job", help="reuse the initial files from a successful 160³, 120 ns job")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--out", type=Path, help="new run directory, omit for a dry run")
    mode.add_argument("--finish", type=Path, help="audit a completed WarpX run")
    args = parser.parse_args()
    if args.finish:
        finish(args.finish)
        return
    cfg, deck = prepare(args.cells, args.steps)
    if args.build:
        cfg["build"] = check_build(args.build)
    if args.initial_job:
        runs = args.out.parent if args.out else ROOT / "runs"
        use_existing_initial(cfg, args.initial_job, runs)
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        check_space(args.out.parent, cfg)
        args.out.mkdir(parents=True, exist_ok=False)
        cfg.update(job=os.getenv("SLURM_JOB_ID"), start_unix=time.time())
        (args.out / "inputs").write_text(deck, encoding="ascii", newline="\n")
        write_json(args.out / "parameters.json", cfg)
    print(json.dumps(cfg, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
