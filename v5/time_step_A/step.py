"""A: halve the main and magnetic step sizes. Keep the validated 160³ start and solver."""
import argparse
import json
import math
import os
from pathlib import Path
import shutil
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from v5 import prepare as v5

SOURCE = "1438721"
RUNS = ROOT / "runs"
STEPS = [0, 2800, 3200]


def settings(on_cluster=False):
    # Validate the binary initial data against the original 1 ns run first.
    cfg, original = v5.prepare(160, 1600)
    if on_cluster:
        cfg["build"] = v5.check_build(ROOT / "build")
        initial = v5.use_existing_initial(cfg, SOURCE, RUNS)
        cfg["initial_directory"] = str(initial)
        previous = RUNS / "job-1438778"
        if (previous / "inputs").read_text() != original:
            raise ValueError("The proposed parent inputs differ from 1438778")
        for name in ("parameters.json", "execution.json"):
            parent = json.loads((previous / name).read_text())
            if parent["job"] != "1438778" or parent["steps"] != 1600:
                raise ValueError(name)
    updates = {
        "warpx.const_dt": "5.e-10",
        "max_step": "3200",
        "energy.intervals": "40",
        "snapshots.intervals": "0:0:1,2800:3200:400",
        "warpx.reduced_diags_names": "extrema count energy rho_bounds",
    }
    lines = original.splitlines()
    for key, value in updates.items():
        index, = [i for i, line in enumerate(lines) if line.startswith(key+" = ")]
        lines[index] = key + " = " + value
    lines += ["rho_bounds.type = RhoMaximum", "rho_bounds.intervals = 20"]
    field_bytes = 160**3 * 9 * 8 * len(STEPS)
    cfg.update(dt_s=5.e-10, steps=3200, every=40, snapshot_steps=STEPS, initial_from_job=SOURCE,
               reference_job="1438778", fields_bytes_estimate=field_bytes,
               budget_bytes=math.ceil(1.15 * field_bytes) + 250_000_000,
               budget_inodes=160 + 24 * len(STEPS), rho_interval=20)
    for name in ("hall_estimate", "gyro_estimate", "particle_crossing_estimate"):
        cfg[name] *= .5
    if on_cluster:
        v5.check_space(RUNS, cfg)
    return cfg, "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("preview", "preflight", "start", "finish"))
    args = parser.parse_args()
    if args.action in ("preview", "preflight"):
        cfg, deck = settings(args.action == "preflight")
        print(json.dumps(cfg, indent=2))
        print(deck)
        return
    job = os.environ["SLURM_JOB_ID"]
    if not job.isdecimal() or job in (SOURCE, "1438778", "1438683"):
        raise ValueError("Expected a fresh job")
    out = RUNS / ("job-" + job)
    if args.action == "start":
        cfg, deck = settings(True)
        out.mkdir(mode=0o700)
        cfg.update(job=job, start_unix=time.time())
        v5.write_json(out / "parameters.json", cfg)
        (out / "inputs").write_text(deck)
        shutil.copyfile(Path(cfg["initial_directory"]) / "loading.json", out / "loading.json")
    else:
        cfg = json.loads((out / "parameters.json").read_text())
        if cfg["job"] != job or (cfg["steps"], cfg["dt_s"]) != (3200, 5.e-10):
            raise ValueError("Unexpected A run")
        rho = np.loadtxt(out / "diags/reducedfiles/rho_bounds.txt")
        np.testing.assert_array_equal(rho[:,0], np.arange(0, 3201, 20))
        np.testing.assert_allclose(rho[:,1], rho[:,0]*cfg["dt_s"], atol=1.e-18, rtol=1.e-10)
        if not np.isfinite(rho).all():
            raise ValueError("Nonfinite density diagnostic")
        v5.finish(out)
        print("Checked 3200 steps, 3 full snapshots and 161 density samples.")


if __name__ == "__main__":
    main()
