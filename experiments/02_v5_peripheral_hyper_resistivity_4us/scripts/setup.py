"""Run from the deployed V5 project root. No writes on check."""
import argparse
import json
import math
import os
from pathlib import Path
import shutil
import sys
import time

import numpy as np

ROOT = Path.cwd()
sys.path.insert(0, str(ROOT))
from v5 import prepare as v5

BASE = Path(__file__).resolve().parents[1]
SOURCE = "1438721"
STEPS = [0, 3200, 4800, 6400, 8000]


ETA = {"eta3e-10": "3.e-10", "eta1e-9": "1.e-9"}


def extend(cfg, inputs, group):
    assert (cfg["job"], cfg["cells"], cfg["ppc"], cfg["seed"], cfg["dt_s"], cfg["substeps"],
            cfg["steps"], cfg["every"], cfg["rho_interval"]) == ("1438969", 160, 64, 17, 5e-10, 8, 3200, 40, 20)
    for old, new in [("max_step = 3200", "max_step = 8000"),
                     ("snapshots.intervals = 0:0:1,2800:3200:400",
                      "snapshots.intervals = 0:0:1,3200:8000:1600")]:
        if inputs.count(old) != 1:
            raise ValueError(old)
        inputs = inputs.replace(old, new)
    assert "warpx.use_filter = 0" in inputs and "plasma_hyper_resistivity" not in inputs
    inputs += f"\nhybrid_pic_model.plasma_hyper_resistivity(rho,B) = {ETA[group]}\n"
    cfg.update(group=group, eta_H_ohm_m3=float(ETA[group]), profile_m=[0.50,0.56],
               control_job="1447582", use_filter=False, eta_ohm_m=0.0)
    size = 160**3 * 72 * len(STEPS)
    cfg.update(steps=8000, snapshot_steps=STEPS, reference_job="1438969",
               baseline_commit="b43481f", fields_bytes_estimate=size,
               budget_bytes=math.ceil(1.15*size)+250_000_000, budget_inodes=160+24*len(STEPS))
    return inputs


def main(action, group):
    if action == "finish":
        folder = BASE/"runs"/("job-"+os.environ["SLURM_JOB_ID"])
        rho = np.loadtxt(folder/"diags/reducedfiles/rho_bounds.txt")
        np.testing.assert_array_equal(rho[:, 0], np.arange(0, 8001, 20))
        np.testing.assert_allclose(rho[:, 1], rho[:, 0]*5.e-10, atol=1.e-18, rtol=1.e-10)
        assert np.isfinite(rho).all()
        v5.finish(folder)
        return
    ref = ROOT/"runs/job-1438969"
    inputs = (ref/"inputs").read_text()
    if inputs != (BASE/"scripts/inputs_1438969").read_text():
        raise ValueError("Remote input differs from b43481f")
    cfg = json.loads((ref/"parameters.json").read_text())
    deck = extend(cfg, inputs, group)
    if cfg["build"] != v5.check_build(ROOT/"build"):
        raise ValueError("Unexpected build")
    binary = BASE/"build/bin/warpx.3d"
    assert (BASE/"build/READY").is_file() and binary.is_file() and not binary.is_symlink()
    cfg["build"]["binary"] = str(binary)
    cfg["build"]["patch"] = "peripheral.patch"
    # The original cluster helper validates the source against the 1 ns long control.
    prior, _ = v5.prepare(160, 1600)
    initial = v5.use_existing_initial(prior, SOURCE, ROOT/"runs")
    for key in ("model", "ppc", "seed", "ranks", "cells", "block_cells", "particles", "substeps"):
        if prior[key] != cfg[key]:
            raise ValueError(key)
    if cfg["initial_from_job"] != SOURCE or initial.resolve() != Path(cfg["initial_directory"]).resolve():
        raise ValueError("Initial state mismatch")
    v5.check_space(BASE, cfg)
    print("free", shutil.disk_usage(BASE).free, "budget", cfg["budget_bytes"], "initial", initial)
    if action == "start":
        job = os.environ["SLURM_JOB_ID"]
        assert job.isdecimal()
        folder = BASE/"runs"/("job-"+job)
        folder.mkdir(parents=True, exist_ok=False)
        cfg.update(job=job, start_unix=time.time())
        v5.write_json(folder/"parameters.json", cfg)
        (folder/"inputs").write_text(deck, encoding="ascii")
        shutil.copyfile(initial/"loading.json", folder/"loading.json")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["check", "start", "finish"])
    parser.add_argument("group", choices=list(ETA))
    args = parser.parse_args()
    main(args.action, args.group)
