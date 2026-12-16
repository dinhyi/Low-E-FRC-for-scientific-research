"""Serial local production with validated, per-run temporary space under v4/tmp."""
import hashlib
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
from wide import Wide, extend, inject_wide
from response import Perturbation, seed
from fixed_particles import FixedParticles, inject_fixed, check_start
from rotated import arrays
from equilibrium import Smooth, Hill
from lattice import install
from loading import inject_particles
import run
from data import write_json, read, region


def config(trial):
    cfg,deck = run.config(trial)
    files = ("batch","extensions","rotated","wide","response","fixed_particles","data")
    cfg["sources"].update({f"v4/{s}.py":run.digest(HERE/(s+".py")) for s in files})
    if rotation(trial) is not None:
        cfg["model"]["local_to_lab"] = rotation(trial).tolist()
    if isinstance(trial,FixedParticles):
        cfg["ppc"] = trial.ppc
        cfg["particles"] = trial.cells**3*trial.ppc
    if isinstance(trial,Wide):
        previous = cfg["model"]["half_box"]
        for label,sign in (("lo",-1),("hi",1)):
            def line(half):
                return (f"geometry.prob_{label} =" + f" {sign*half:.1f}"*3).encode("ascii")
            if deck.count(line(previous))!=1:
                raise ValueError("Missing box boundary")
            deck = deck.replace(line(previous),line(trial.half_box))
        cfg["model"]["half_box"] = trial.half_box
        cfg["hall_estimate"] *= (previous/trial.half_box)**2
        cfg["dx_m"] = 2*trial.half_box/trial.cells
        cfg["inputs_sha256"] = hashlib.sha256(deck).hexdigest()
    return cfg,deck


def worker(trial):
    from pywarpx import geometry, callbacks, libwarpx, warpx
    expected,deck = config(trial)
    if expected!=read(Path("parameters.json")) or deck!=Path("inputs").read_bytes():
        raise ValueError("Unverified run")
    geometry.dims = 3
    if libwarpx.libwarpx_so.Config.have_gpu:
        raise ValueError("Use the validated CPU build")
    print(libwarpx.libwarpx_so.Config,flush=True)
    if isinstance(trial,Wide):
        density,fields,checks = extend(trial)
        write_json(Path("staggered.json"),checks)
    elif isinstance(trial,Direction):
        model = Smooth() if trial.profile=="smooth" else Hill()
        density,fields,checks = arrays(model,trial.cells,trial.orientation)
        write_json(Path("staggered.json"),checks)
    elif trial.profile=="hill":
        density = run.make_density(trial.case())
        fields = run.lattice(Hill(),trial.case(),density)
    else:
        density,fields,checks = run.load_arrays(Smooth(),trial.cells)
        write_json(Path("staggered.json"),checks)

    if isinstance(trial,Perturbation):
        model = Smooth() if trial.profile=="smooth" else Hill()
        density,fields,checks = seed(trial,model,density,fields)
        write_json(Path("probe.json"),checks)

    def initialize():
        install(warpx,libwarpx,fields)
        loader = {Wide:inject_wide,FixedParticles:inject_fixed}.get(type(trial),inject_particles)
        loader(warpx.particles.get("proton"),trial,density)

    callbacks.installbeforeInitEsolve(initialize)
    libwarpx.initialize([sys.executable,"inputs"])
    check = check_start if isinstance(trial,FixedParticles) else run.startup
    check(trial,density,fields)
    del density,fields
    warpx.step(-1)
    libwarpx.finalize()


def launch(trial):
    if hasattr(trial,"threads") and os.getenv("OMP_NUM_THREADS")!=str(trial.threads):
        raise ValueError(f"{trial.name} requires OMP_NUM_THREADS={trial.threads}")
    cfg,deck = config(trial)
    dest = RUNS/trial.name
    tmp = HERE/"tmp"
    tmp.mkdir(exist_ok=True)
    scratch = tmp/("frc_v4_"+trial.name+"_"+uuid.uuid4().hex[:12])
    sl = region(trial.cells,getattr(trial,"half_box",.8))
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
    for file in ("loading.json","startup.json","staggered.json","probe.json","warpx_used_inputs"):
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


def run_series(names):
    trials = plan()
    for name in names:
        trial = trials[name]
        work = launch(trial)
        reduce(trial,work)
        print("Validated",name,flush=True)
        # A marker applies to this case only. Another concurrent queue
        # with different trial names can still finish normally.
        if (HERE/"tmp"/("stop_after_"+name)).is_file():
            print("Stopped after",name,"as requested. No further trials launched.",flush=True)
            break


if __name__=="__main__":
    if sys.argv[1:2]==["--worker"]:
        worker(plan()[sys.argv[2]])
    else:
        run_series(sys.argv[1:])
