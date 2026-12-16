"""One v4 trial. Inputs, logs and results are kept locally, transient frames use OS scratch."""
from dataclasses import asdict
from pathlib import Path
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time

import numpy as np
from cases4 import HERE, ROOT, RUNS, plan
from equilibrium import Hill, Smooth
from mesh import load_arrays
from experiment import make_density, write_json
from lattice import lattice, install, cell_fields
from balance_scan import _deposit, average
from plotfile import read_plot
from hill import MP, Q
from loading import inject_particles
from source_paths import verified_sources


def read(file):
    return json.loads(file.read_text(encoding="utf8"))


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sources():
    paths = ["v4/cases4.py","v4/loading.py","v4/run.py",
             "v3/equilibrium.py","v3/mesh.py","v3/solver.py","v2/velocity.py","v2/cases.py",
             "v2/source_paths.py","v1/experiment.py","v1/balance_scan.py","v1/lattice.py",
             "v1/hill.py","v1/plotfile.py","v1/prepare.py","v1/trace.py","v1/diagnose.py"]
    return {path:digest(ROOT/path) for path in paths}


def config(trial):
    base = trial.parent()
    cfg = read(base/"parameters.json")
    if digest(base/"inputs") != cfg["inputs_sha256"]:
        raise ValueError("Original inputs changed")
    verified_sources(cfg["sources"])
    if trial.factor=="v3":
        raise ValueError("Use the existing reference")
    n, dt = trial.cells, trial.dt_ns*1e-9
    every = round(trial.sample_ns/trial.dt_ns)
    steps = round(trial.duration_ns/trial.dt_ns)
    model = cfg["model"]
    dx = 2*model["half_box"]/n
    hall = cfg["hall_estimate"]*(n/96)**2*trial.dt_ns*4/trial.sub
    maxb = 1.65*abs(model["center_Bz_T"])
    if (n not in (64,80,96,112) or not 0<hall<=0.25 or not 0<trial.dt_ns<=1 or
            dt*Q*maxb/MP>0.15 or dt*6*np.sqrt(model["ti"]*Q/MP)>0.25*dx or
            steps%every or every*trial.dt_ns!=trial.sample_ns or steps*trial.dt_ns!=trial.duration_ns):
        raise ValueError(trial)
    changes = {"amr.n_cell":f"{n} {n} {n}", "amr.max_grid_size":n, "warpx.const_dt":f"{dt:.17g}",
               "warpx.random_seed":trial.seed,"max_step":steps,"hybrid_pic_model.substeps":trial.sub,
               "energy.intervals":every,"snapshots.intervals":every}
    lines = (base/"inputs").read_text().splitlines()
    lines[0] = "# Requires v4/run.py for particle and field loading."
    lines[1] = "# Static FRC | WarpX hybrid | "+trial.profile
    for key, value in changes.items():
        ids = [i for i,line in enumerate(lines) if line.startswith(key+" = ")]
        if len(ids)!=1:
            raise ValueError(key)
        lines[ids[0]] = f"{key} = {value}"
    deck = ("\n".join(lines)+"\n").encode("ascii")
    cfg = dict(series="v4", trial=asdict(trial),case=asdict(trial.case()),model=model, cells=n,dx_m=dx,
               ppc=64,seed=trial.seed,steps=steps,every=every,dt_s=dt,substeps=trial.sub,
               hall_estimate=hall,particles=n**3*64,fields_bytes_estimate=n**3*9*8*(1+steps//every),
               sources=sources(),parent_inputs_sha256=cfg["inputs_sha256"],
               inputs_sha256=hashlib.sha256(deck).hexdigest())
    return cfg, deck


def startup(trial,density,fields):
    i,t,axes,data = read_plot(Path("fields/step000000"),"rho Bx By Bz Ex Ey Ez T_proton divB".split())
    target = cell_fields(fields)
    rho = _deposit(density,2)
    for axis in range(3):
        rho = average(rho,axis,1)
    berr = max(abs(data["B"+k]-target["B"+k]).max() for k in "xyz")
    eerr = max(abs(data["E"+k]-target["E"+k]).max() for k in "xyz")
    nerr = abs(data["rho"]/(Q*rho)-1).max()
    terr = abs(data["T_proton"]-750.).max()
    load = read(Path("loading.json"))
    if (i!=0 or t!=0 or berr>1.e-10 or eerr>1.e-6 or nerr>1.e-10 or
            np.linalg.norm(load["bulk_proper_ms"])>1.e-7 or
            load["particles"]!=trial.cells**3*64 or
            abs(load["kinetic_eV"]-750)>(2 if trial.method=="paired" else 1.e-7) or
            (trial.method!="paired" and terr>0.05)):
        raise ValueError((berr,eerr,nerr,terr,load))
    write_json(Path("startup.json"), dict(max_B_error_T=berr,max_E_error_Vm=eerr,max_relative_n_error=nerr,
               max_Ti_error_eV=terr, rms_Ti_error_eV=np.std(data["T_proton"]-750),
               max_divB_Tpm=abs(data["divB"]).max()))


def worker(name):
    from pywarpx import callbacks, geometry, libwarpx, warpx
    trial = plan()[name]
    cfg = read(Path("parameters.json"))
    if cfg!=config(trial)[0] or digest(Path("inputs"))!=cfg["inputs_sha256"]:
        raise ValueError("Input or source mismatch")
    geometry.dims = 3
    if libwarpx.libwarpx_so.Config.have_gpu:
        raise ValueError("Use the same CPU configuration as v3")
    print(libwarpx.libwarpx_so.Config,flush=True)
    if trial.profile=="hill":
        density = make_density(trial.case())
        fields = lattice(Hill(),trial.case(),density)
    else:
        density,fields,checks = load_arrays(Smooth(),trial.cells)
        write_json(Path("staggered.json"),checks)

    def initialize():
        install(warpx,libwarpx,fields)
        inject_particles(warpx.particles.get("proton"),trial,density)

    callbacks.installbeforeInitEsolve(initialize)
    libwarpx.initialize([sys.executable,"inputs"])
    startup(trial,density,fields)
    del density,fields
    warpx.step(-1)
    libwarpx.finalize()


def start(name):
    trial = plan()[name]
    cfg,deck = config(trial)
    work = RUNS/name
    if work.exists():
        raise FileExistsError(work)
    temp = Path(tempfile.gettempdir())
    if shutil.disk_usage(temp).free<cfg["fields_bytes_estimate"]*1.10+10e9:
        raise OSError("Not enough temporary space")
    if shutil.disk_usage(HERE).free<cfg["fields_bytes_estimate"]*5/81+3.e9:
        raise OSError("Not enough space for extracted data")
    work.mkdir(exist_ok=False,parents=True)
    scratch = Path(tempfile.mkdtemp(prefix="frc_v4_"+name+"_"))
    write_json(work/"scratch.json",dict(path=str(scratch)))
    (work/"inputs").write_bytes(deck)
    write_json(work/"parameters.json",cfg)
    for file in ("inputs","parameters.json"):
        shutil.copy2(work/file, scratch/file)
    stamp = subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip()
    print("Starting",name,stamp,flush=True)
    start_time = time.monotonic()
    with (work/"warpx.log").open("xb") as stream:
        proc = subprocess.run([sys.executable,"-u",str(HERE/"run.py"),"--worker",name],cwd=scratch,
                              stdout=stream,stderr=subprocess.STDOUT)
    result = dict(seconds=time.monotonic()-start_time,threads=os.getenv("OMP_NUM_THREADS"),
                  python=sys.executable,returncode=proc.returncode,revision=stamp)
    write_json(work/"execution.json",result)
    proc.check_returncode()
    for file in ("loading.json","startup.json","staggered.json","warpx_used_inputs"):
        if (scratch/file).exists():
            shutil.copy2(scratch/file,work/file)
    shutil.copytree(scratch/"diags",work/"diags")
    log = (work/"warpx.log").read_text(errors="replace")
    if ("finalized" not in log or f"STEP {cfg['steps']} ends." not in log or
            "amrex::Abort" in log or "Unused ParmParse Variables:" in log or
            len(list((scratch/"fields").glob("step*"))) != 1+cfg["steps"]//cfg["every"]):
        raise ArithmeticError(name)
    print("WarpX finished",name,result,flush=True)


if __name__=="__main__":
    if sys.argv[1:2]==["--worker"]:
        worker(sys.argv[2])
    else:
        for target in sys.argv[1:]:
            start(target)
