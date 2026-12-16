"""Launch the 1.60 microsecond smooth reference. Takes no input deck from the user."""
from pathlib import Path
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
import numpy as np

from equilibrium import ROOT, HERE, Smooth
from mesh import load_arrays
from reference import extended_plan, NAME as HILL, FOLDER as CONTROL
from dataclasses import replace
from experiment import write_json
from lattice import install, cell_fields
from plotfile import read_plot
from balance_scan import _deposit, average
from velocity import matched_protons

NAME = "smooth96_1600"
DEST = HERE/"runs"/NAME
CASE = replace(extended_plan()[HILL][0],name=NAME)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sources():
    files = ["v3/evolve.py","v3/reference.py","v3/solver.py","v3/equilibrium.py","v3/mesh.py",
             "v2/velocity.py","v2/cases.py","v2/start.py","v2/source_paths.py",
             "v1/experiment.py","v1/prepare.py","v1/hill.py","v1/lattice.py",
             "v1/balance_scan.py","v1/plotfile.py"]
    return {key:sha(ROOT/key) for key in files}


def check_initial(model, density, fields):
    step,t,xyz,data = read_plot(Path("fields/step000000"),"rho Bx By Bz Ex Ey Ez T_proton divB".split())
    expect = cell_fields(fields)
    rho = _deposit(density,2)
    for axis in range(3):
        rho = average(rho,axis,1)
    from hill import Q
    Berr = max(abs(data["B"+k]-expect["B"+k]).max() for k in "xyz")
    Eerr = max(abs(data["E"+k]-expect["E"+k]).max() for k in "xyz")
    nerr = abs(data["rho"]/(Q*rho)-1).max()
    Terr = abs(data["T_proton"]-model.ti).max()
    if step!=0 or t!=0 or Berr>1e-10 or Eerr>1.e-6 or nerr>1e-10 or Terr>0.05:
        raise ValueError((step,t,Berr,Eerr,nerr,Terr))
    write_json(Path("startup.json"),dict(max_B_error_T=Berr,max_E_error_Vm=Eerr,
               max_relative_n_error=nerr,max_Ti_error_eV=Terr, max_divB_Tpm=abs(data["divB"]).max()))


def worker():
    from pywarpx import callbacks, geometry, libwarpx, warpx
    cfg = json.loads(Path("parameters.json").read_text())
    if sources()!=cfg["sources"] or sha(Path("inputs"))!=cfg["inputs_sha256"]:
        raise ValueError("Wrong revision or inputs")
    geometry.dims = 3
    if libwarpx.libwarpx_so.Config.have_gpu:
        raise RuntimeError("Use the CPU build validated for this geometry")
    m = Smooth()
    print(libwarpx.libwarpx_so.Config,flush=True)
    density,fields,errors = load_arrays(m,CASE.cells)
    write_json(Path("staggered.json"),errors)

    def inject():
        install(warpx,libwarpx,fields)
        matched_protons(warpx.particles.get("proton"),CASE,density)

    callbacks.installbeforeInitEsolve(inject)
    libwarpx.initialize([sys.executable,"inputs"])
    check_initial(m,density,fields)
    del density,fields
    warpx.step(-1)
    libwarpx.finalize()


def main():
    cfg = json.loads((CONTROL/"parameters.json").read_text())
    if sha(CONTROL/"inputs") != cfg["inputs_sha256"]:
        raise ValueError("Changed Hill reference")
    remaining = 2*cfg["fields_bytes_estimate"] + 2_000_000_000
    if shutil.disk_usage(HERE).free < remaining:
        raise OSError("Not enough room for both sets of fields")
    m = Smooth()
    CASE.setup(DEST)
    settings = json.loads((DEST/"parameters.json").read_text())
    deck = (CONTROL/"inputs").read_bytes().replace(b"Requires v2/start.py", b"Requires v3/evolve.py")
    (DEST/"inputs").write_bytes(deck)
    settings.update(series="v3",velocity_method="matched",sources=sources(),model=m.report(),
                    balance_profile="C2 smooth pressure", inputs_sha256=sha(DEST/"inputs"),
                    hall_estimate=cfg["hall_estimate"]*m.bc/abs(cfg["model"]["center_Bz_T"]))
    write_json(DEST/"parameters.json",settings)
    begin = time.monotonic()
    with (DEST/"warpx.log").open("xb") as stream:
        result = subprocess.run([sys.executable,"-u",str(HERE/"evolve.py"),"--worker"],
                                cwd=DEST,stdout=stream,stderr=subprocess.STDOUT)
    write_json(DEST/"execution.json",dict(seconds=time.monotonic()-begin,python=sys.executable,
               threads=os.getenv("OMP_NUM_THREADS"),returncode=result.returncode))
    result.check_returncode()
    from reduce_run import finalize
    finalize(DEST)


if __name__=="__main__":
    if sys.argv[1:] == ["--worker"]:
        worker()
    elif not sys.argv[1:]:
        main()
    else:
        raise SystemExit("Run python v3/evolve.py without arguments")

