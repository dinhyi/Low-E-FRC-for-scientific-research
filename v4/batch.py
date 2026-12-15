"""Serial local production with validated, per-run temporary space under v4/tmp."""
import argparse
from pathlib import Path
import os
import shutil
import sys
import subprocess
import time
import uuid
import numpy as np
import psutil

from cases4 import HERE, ROOT, RUNS
from extensions import Direction, plan, rotation
from rotated import arrays
from equilibrium import Smooth, Hill
from lattice import install
from loading import inject_particles
import run
from data import write_json, read, region


def config(trial):
    cfg,deck = run.config(trial)
    cfg["sources"].update({f"v4/{s}.py":run.digest(HERE/(s+".py")) for s in ("batch","extensions","rotated")})
    if isinstance(trial,Direction):
        cfg["model"]["local_to_lab"] = rotation(trial).tolist()
    return cfg,deck


def worker(trial):
    from pywarpx import geometry, callbacks, libwarpx, warpx
    if config(trial)[0]!=read(Path("parameters.json")):
        raise ValueError("Unverified run")
    geometry.dims = 3
    if libwarpx.libwarpx_so.Config.have_gpu:
        raise ValueError("Use the validated CPU build")
    print(libwarpx.libwarpx_so.Config,flush=True)
    if isinstance(trial,Direction):
        model = Smooth() if trial.profile=="smooth" else Hill()
        density,fields,checks = arrays(model,trial.cells,trial.orientation)
        write_json(Path("staggered.json"),checks)
    elif trial.profile=="hill":
        density = run.make_density(trial.case())
        fields = run.lattice(Hill(),trial.case(),density)
    else:
        density,fields,checks = run.load_arrays(Smooth(),trial.cells)
        write_json(Path("staggered.json"),checks)

    def initialize():
        install(warpx,libwarpx,fields)
        inject_particles(warpx.particles.get("proton"),trial,density)

    callbacks.installbeforeInitEsolve(initialize)
    libwarpx.initialize([sys.executable,"inputs"])
    run.startup(trial,density,fields)
    del density,fields
    warpx.step(-1)
    libwarpx.finalize()


def launch(trial):
    cfg,deck = config(trial)
    dest = RUNS/trial.name
    tmp = HERE/"tmp"
    tmp.mkdir(exist_ok=True)
    scratch = tmp/("frc_v4_"+trial.name+"_"+uuid.uuid4().hex[:12])
    sl = region(trial.cells)
    final_bytes = 5*9*8*trial.cells**3+76*4*8*(sl.stop-sl.start)**3
    budget = cfg["fields_bytes_estimate"] + final_bytes + 6.e9
    if shutil.disk_usage(tmp).free<budget:
        raise OSError(f"Free space needed {budget/1.e9:.2f} GB")
    # Peak particle allocation is larger than the steady-state resident size.
    if psutil.virtual_memory().available < 1.1e9 + cfg["particles"]*62:
        raise OSError("Insufficient available memory before loading")
    command = ["git","rev-parse","HEAD"]
    stamp = subprocess.check_output(command,cwd=ROOT,text=True).strip()
    for filename,sha in cfg["sources"].items():
        import hashlib
        if hashlib.sha256(subprocess.check_output(["git","show",stamp+":"+filename],cwd=ROOT)).hexdigest()!=sha:
            raise ValueError("Uncommitted simulation source: "+filename)
    dest.mkdir(parents=True,exist_ok=False)
    scratch.mkdir(exist_ok=False)
    write_json(dest/"scratch.json",dict(path=str(scratch)))
    for folder in (scratch,dest):
        (folder/"inputs").write_bytes(deck)
        write_json(folder/"parameters.json",cfg)
    print("WarpX",trial.name,stamp,flush=True)
    start_time = time.monotonic()
    with (dest/"warpx.log").open("xb") as stream:
        proc = subprocess.run([sys.executable,"-u",str(HERE/"batch.py"),"--worker",trial.name],
                              cwd=scratch,stdout=stream,stderr=subprocess.STDOUT)
    result = dict(seconds=time.monotonic()-start_time,threads=os.getenv("OMP_NUM_THREADS"),
                  python=sys.executable,returncode=proc.returncode,revision=stamp)
    write_json(dest/"execution.json",result)
    proc.check_returncode()
    for file in ("loading.json","startup.json","staggered.json","warpx_used_inputs"):
        if (scratch/file).exists():
            shutil.copy2(scratch/file,dest/file)
    shutil.copytree(scratch/"diags",dest/"diags")
    print("WarpX complete",trial.name,round(result["seconds"],2),flush=True)
    return scratch


def reduce(trial,work):
    from preserve import pack,verify
    from measure import analyze
    pack(trial,work)
    verify(trial)
    analyze(trial)
    # Only discard the scratch created by this invocation. Never touch any
    # pre-existing run, including an unfinished one.
    target = work.resolve(strict=True)
    trusted_root = (HERE/"tmp").resolve(strict=True)
    if (target.parent!=trusted_root or target!=work.absolute() or
            not target.name.startswith("frc_v4_"+trial.name+"_") or
            read(target/"parameters.json")!=read(RUNS/trial.name/"parameters.json")):
        raise ValueError("Unrecognized scratch directory")
    if any(p.is_symlink() for p in target.rglob("*")):
        raise ValueError("Unexpected symlink")
    shutil.rmtree(target)


if __name__=="__main__":
    if sys.argv[1:2]==["--worker"]:
        worker(plan()[sys.argv[2]])
    else:
        for name in sys.argv[1:]:
            trial = plan()[name]
            work = launch(trial)
            reduce(trial,work)
            print("Validated",name,flush=True)
