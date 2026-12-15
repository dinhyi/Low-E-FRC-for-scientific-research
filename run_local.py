"""Run an existing generated input in its own directory, without overwriting results."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time


def executable():
    explicit = os.environ.get("WARPX_EXE")
    if explicit:
        return Path(explicit).resolve(strict=True)
    bindir = Path(sys.prefix)/"Library"/"bin"
    local = list(bindir.glob("warpx.3d.NOMPI.OMP.DP*.exe"))
    if len(local) == 1:
        return local[0]
    binary = shutil.which("warpx.3d")
    if binary:
        return Path(binary)
    raise FileNotFoundError("Set WARPX_EXE to the absolute path of the WarpX 3D executable.")


def run(path, threads):
    path = Path(path).resolve()
    meta = json.loads((path/"parameters.json").read_text())
    if hashlib.sha256((path/"inputs").read_bytes()).hexdigest() != meta["inputs_sha256"]:
        raise ValueError("inputs changed after preparation")
    if threads < 1 or any((path/p).exists() for p in ("warpx.log", "fields", "diags")):
        raise ValueError("use a fresh case and a positive thread count")
    if shutil.disk_usage(path).free < meta["fields_bytes_estimate"]*1.15 + 100_000_000:
        raise OSError("insufficient space for field output")
    exe = executable()
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(threads)
    env["PATH"] = str(exe.parent)+os.pathsep+env["PATH"]
    start = time.monotonic()
    with (path/"warpx.log").open("xb") as log:
        proc = subprocess.run([str(exe), "inputs"], cwd=path, env=env,
                              stdout=log, stderr=subprocess.STDOUT)
    record = dict(executable=str(exe), sha256=hashlib.sha256(exe.read_bytes()).hexdigest(),
                  threads=threads, seconds=time.monotonic()-start, returncode=proc.returncode)
    (path/"execution.json").write_text(json.dumps(record, indent=2)+"\n")
    contents = (path/"warpx.log").read_text(errors="replace")
    if (proc.returncode or f"STEP {meta['steps']} ends." not in contents or
            "Unused ParmParse Variables:" in contents or "amrex::Abort" in contents):
        raise RuntimeError(f"Check {path/'warpx.log'} for failed/unused settings or missing last step")
    print(path, record)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    run(args.folder, args.threads)

