"""Run the unmodified v2 field and particle loaders for 1600 ns on the same mesh."""
from dataclasses import asdict, replace
from pathlib import Path
import hashlib
import json
import os
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "v2"))
import start as v2
from cases import plan
from source_paths import verified_sources
from experiment import write_json

ORIGINAL = "grid96_p64_s17_matched"
NAME = "hill96_1600"
FOLDER = HERE / "runs" / NAME


def extended_plan():
    base, method = plan()[ORIGINAL]
    return {NAME: (replace(base, name=NAME, duration_ns=1600), method)}


def main():
    case, method = extended_plan()[NAME]
    base = ROOT / "v2" / "runs" / ORIGINAL
    original = json.loads((base / "parameters.json").read_text())
    sources = v2.source_hashes(method)
    if sources != verified_sources(original["sources"]):
        raise RuntimeError("The v2 computation sources have changed")
    case.setup(FOLDER)
    # Preserve all of v2's diagnostic frequencies including the single-step extrema.
    deck = (base / "inputs").read_bytes()
    if hashlib.sha256(deck).hexdigest() != original["inputs_sha256"]:
        raise RuntimeError("Original deck mismatch")
    if deck.count(b"max_step = 120\n") != 1:
        raise RuntimeError("Unexpected step count")
    deck = deck.replace(b"max_step = 120\n",b"max_step = 1600\n")
    (FOLDER / "inputs").write_bytes(deck)
    cfg = json.loads((FOLDER / "parameters.json").read_text())
    cfg.update(velocity_method=method, series="v3", sources=sources, derived_from=ORIGINAL,
               driver_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
               inputs_sha256=hashlib.sha256(deck).hexdigest())
    write_json(FOLDER / "parameters.json", cfg)
    begin = time.monotonic()
    with (FOLDER / "warpx.log").open("xb") as stream:
        result = subprocess.run([sys.executable, "-u", str(HERE / "reference.py"), "--worker"],
                                cwd=FOLDER, stdout=stream, stderr=subprocess.STDOUT)
    write_json(FOLDER/"execution.json",dict(seconds=time.monotonic()-begin,threads=os.getenv("OMP_NUM_THREADS"),
               python=sys.executable,returncode=result.returncode))
    result.check_returncode()
    v2.check_run(FOLDER)
    write_json(FOLDER/"complete.json",dict(name=NAME,frames=cfg["steps"]//cfg["every"]+1,
               inputs_sha256=cfg["inputs_sha256"]))


if __name__ == "__main__":
    if sys.argv[1:] == ["--worker"]:
        cfg = json.loads(Path("parameters.json").read_text())
        if cfg["case"] != asdict(extended_plan()[NAME][0]):
            raise ValueError("Unexpected reference parameters")
        # Override only the process-local selection of the case, never change the v2 files.
        v2.plan = extended_plan
        v2.worker(NAME)
    elif not sys.argv[1:]:
        main()
    else:
        raise SystemExit("Run python v3/reference.py without arguments")

