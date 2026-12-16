"""Replay the first 120 ns of v4/hill112 on one CPU process."""
import argparse
from dataclasses import asdict, replace
from importlib.metadata import version
import json
import os
from pathlib import Path
import platform
import shutil
import sys
import time

import numpy as np
import scipy

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "v4"))
from run import Hill, inject_particles, install, lattice, make_density, plan, startup, write_json


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--check", action="store_true", help="check environment and inputs only")
    action.add_argument("--run", type=Path, help="new run directory")
    args = parser.parse_args()
    trial = replace(plan()["hill112"], duration_ns=120)
    model = Hill()
    for key in ("SLURM_NTASKS", "OMPI_COMM_WORLD_SIZE", "PMI_SIZE"):
        if int(os.environ.get(key, "1")) != 1:
            raise RuntimeError("This initializer requires exactly one process.")
    from pywarpx import callbacks, geometry, libwarpx, warpx
    geometry.dims = 3
    config = libwarpx.libwarpx_so.Config
    versions = dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                    warpx=version("pywarpx"))
    print(versions, config, flush=True)
    if (config.have_gpu or config.have_mpi or not config.have_omp
            or config.precision != "DOUBLE" or config.precision_particles != "DOUBLE"
            or versions["warpx"] != "26.10"):
        raise RuntimeError("Expected the CPU build of WarpX 26.10")
    deck = HERE / "inputs"
    values = dict(line.split(" = ", 1) for line in deck.read_text().splitlines()
                  if line and not line.startswith("#"))
    if (trial.cells != 112 or trial.method != "matched" or trial.seed != 17
            or values["amr.n_cell"] != "112 112 112" or values["amr.max_grid_size"] != "112"
            or float(values["warpx.const_dt"]) != trial.dt_ns*1e-9
            or int(values["warpx.random_seed"]) != trial.seed
            or int(values["hybrid_pic_model.substeps"]) != trial.sub
            or int(values["max_step"])*trial.dt_ns != trial.duration_ns
            or int(values["snapshots.intervals"])*trial.dt_ns != trial.sample_ns
            or float(values["hybrid_pic_model.elec_temp"]) != model.te
            or float(values["hybrid_pic_model.n0_ref"]) != model.peak):
        raise ValueError("Input deck disagrees with the reference trial")
    if args.check:
        print("Hill 112, 120 ns, single process, input checks passed")
        return
    start = time.monotonic()
    work = args.run.resolve()
    work.mkdir(parents=True, exist_ok=False)
    os.chdir(work)
    if shutil.disk_usage(work).free < 1_500_000_000:
        raise OSError("Insufficient space for seven full snapshots and logs")
    shutil.copyfile(deck, "inputs")
    write_json(Path("parameters.json"), dict(reference="v4/hill112", trial=asdict(trial),
               model=asdict(model), ppc=64, steps=120, versions=versions,
               threads=os.getenv("OMP_NUM_THREADS"), job=os.getenv("SLURM_JOB_ID")))
    density = make_density(trial.case())
    fields = lattice(model, trial.case(), density)

    def initialize():
        install(warpx, libwarpx, fields)
        inject_particles(warpx.particles.get("proton"), trial, density)

    callbacks.installbeforeInitEsolve(initialize)
    libwarpx.initialize([sys.executable, "inputs"])
    startup(trial, density, fields)
    del density, fields
    ready = time.monotonic()
    warpx.step(-1)
    libwarpx.finalize()
    end = time.monotonic()
    if sorted(p.name for p in Path("fields").glob("step*")) != [
            f"step{i:06d}" for i in range(0, 121, 20)]:
        raise RuntimeError("Did not produce the expected seven snapshots")
    write_json(Path("execution.json"), dict(startup_seconds=ready-start,
               evolution_and_finalize_seconds=end-ready, seconds=end-start, steps=120))


if __name__ == "__main__":
    main()
