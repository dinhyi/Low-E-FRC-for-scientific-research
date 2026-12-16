"""Run one or more v2 cases in fresh processes. Never reuse a name."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time
import numpy as np

from cases import HERE, BASE, V1, RUNS, plan
from experiment import write_json
from hill import Hill
from diagnose import diagnose
from trace import analyze


def source_hashes(method):
    sources = [V1 / (v + ".py") for v in
               ("hill", "balance_scan", "prepare", "lattice", "experiment", "diagnose", "plotfile", "trace")]
    sources += [HERE / "start.py", HERE / "cases.py"]
    if method == "matched":
        sources.append(HERE / "velocity.py")
    return {p.relative_to(BASE).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest() for p in sources}


def worker(name):
    from pywarpx import callbacks, geometry, libwarpx, warpx
    from experiment import add_protons, make_density
    from lattice import install, lattice

    case, method = plan()[name]
    cfg = json.loads(Path("parameters.json").read_text())
    if (source_hashes(method) != cfg["sources"] or
            hashlib.sha256(Path("inputs").read_bytes()).hexdigest() != cfg["inputs_sha256"]):
        raise RuntimeError("Source or input changed")
    if method == "matched":
        from velocity import matched_protons as add_protons
    geometry.dims = 3
    if libwarpx.libwarpx_so.Config.have_gpu:
        raise RuntimeError("Use the validated CPU build")

    def load():
        density = make_density(case)
        install(warpx, libwarpx, lattice(Hill(), case, density))
        add_protons(warpx.particles.get("proton"), case, density)

    callbacks.installbeforeInitEsolve(load)
    print(libwarpx.libwarpx_so.Config, flush=True)
    libwarpx.initialize([sys.executable, "inputs"])
    extrema = np.loadtxt("diags/reducedfiles/extrema.txt", ndmin=2)
    if not (.70 < extrema[0,-1] < 1.05 and 1.e4 < extrema[0,5] < 2.e5):
        raise RuntimeError("Startup fields out of range")
    warpx.step(-1)
    libwarpx.finalize()


def check_run(folder):
    cfg = json.loads((folder / "parameters.json").read_text())
    log = (folder / "warpx.log").read_text(errors="replace")
    init = json.loads((folder / "loading.json").read_text())
    counts = np.loadtxt(folder / "diags/reducedfiles/count.txt", ndmin=2)
    peak = np.loadtxt(folder / "diags/reducedfiles/extrema.txt", ndmin=2)
    if (f"STEP {cfg['steps']} ends." not in log or "Unused ParmParse Variables:" in log
            or "amrex::Abort" in log or not np.isfinite(peak).all()
            or peak[:,5].max() > 1e6 or peak[:,-1].max() > 1.65*Hill().bc
            or np.ptp(peak[:,-1]) < 1e-8 or not np.all(counts[:,2] == cfg["particles"])
            or not np.allclose(counts[:,4], init["weight"], rtol=2e-10)):
        raise RuntimeError(f"Invalid evolution in {folder}")
    diagnose(folder)
    analyze(folder)
    checks = json.loads((folder / "checks.json").read_text())
    if (checks["max_divB_Tpm"] > 1e-8 or checks["max_weight_relative_drift"] > 1e-9
            or checks["max_B_yee_error_T"] > 1e-10 or checks["max_E_yee_error_Vm"] > 1e-6):
        raise RuntimeError(f"Validation failure in {folder}")


def start(name):
    case, method = plan()[name]
    folder = RUNS / name
    sources = source_hashes(method)
    case.setup(folder)
    path = folder / "inputs"
    deck = path.read_bytes().replace(b"Requires experiment.py", b"Requires v2/start.py")
    path.write_bytes(deck)
    params = folder / "parameters.json"
    cfg = json.loads(params.read_text())
    cfg.update(velocity_method=method, sources=sources, series="v2", inputs_sha256=hashlib.sha256(deck).hexdigest())
    write_json(params, cfg)
    print("Starting", name, flush=True)
    start_time = time.monotonic()
    with (folder / "warpx.log").open("xb") as stream:
        proc = subprocess.run([sys.executable, "-u", str(HERE / "start.py"), "--worker", name],
                              cwd=folder, stdout=stream, stderr=subprocess.STDOUT)
    write_json(folder / "execution.json", dict(seconds=time.monotonic()-start_time,
               threads=os.getenv("OMP_NUM_THREADS"), python=sys.executable, returncode=proc.returncode))
    proc.check_returncode()
    check_run(folder)
    write_json(folder / "complete.json", dict(name=name, frames=cfg["steps"]//cfg["every"]+1,
               inputs_sha256=cfg["inputs_sha256"]))
    print("Validated", name, flush=True)


if __name__ == "__main__":
    if sys.argv[1:2] == ["--worker"]:
        worker(sys.argv[2])
    elif len(sys.argv) == 1:
        for name, (case, method) in plan().items():
            print(name, method, case, "validated" if (RUNS/name/"complete.json").exists() else "pending")
    else:
        for name in sys.argv[1:]:
            start(name)

