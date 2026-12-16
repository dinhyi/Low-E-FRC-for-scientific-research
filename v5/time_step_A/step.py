"""A: halve the main and magnetic step sizes. Keep the validated 160³ start and solver."""
import argparse
import json
import math
import os
from pathlib import Path
import shutil
import sys
import time

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from v5 import prepare as v5

SOURCE = "1438721"
RUNS = ROOT / "runs"


def settings(on_cluster=False):
    cfg, deck = v5.prepare(160, duration_ns=1600, dt_ns=.5)
    cfg.update(initial_from_job=SOURCE, reference_job="1438778",
               budget_bytes=math.ceil(1.15 * cfg["fields_bytes_estimate"]) + 250_000_000)
    if on_cluster:
        cfg["build"] = v5.check_build(ROOT / "build")
        initial = v5.use_existing_initial(cfg, SOURCE, RUNS)
        cfg["initial_directory"] = str(initial)
        _, original = v5.prepare(160, duration_ns=1600, dt_ns=1.)
        previous = RUNS / "job-1438778"
        if (previous / "inputs").read_text() != original:
            raise ValueError("The proposed parent inputs differ from 1438778")
        for name in ("parameters.json", "execution.json"):
            parent = json.loads((previous / name).read_text())
            if parent["job"] != "1438778" or parent["steps"] != 1600:
                raise ValueError(name)
        v5.check_space(RUNS, cfg)
    return cfg, deck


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
        v5.finish(out)
        print("Checked 3200 steps, 3 full snapshots and 161 density samples.")


if __name__ == "__main__":
    main()
