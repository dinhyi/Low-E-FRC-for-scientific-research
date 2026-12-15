"""Read-only progress of local v4 WarpX runs; pending input plans are not treated as runs."""
import re
from pathlib import Path
from cases4 import RUNS,OUT
import json
import shutil
from datetime import timedelta


def report(p):
    def read(name):
        return json.loads((p/name).read_text())
    if (p/"complete.json").exists():
        return "validated" if (OUT/p.name/"modes.npz").exists() else "stored"
    if (p/"execution.json").exists():
        code = read("execution.json")["returncode"]
        return "solver ended" if code==0 else f"return code {code}"
    if not (p/"warpx.log").exists():
        return "inputs"
    with (p/"warpx.log").open("rb") as f:
        f.seek(max(0,f.seek(0,2)-8000))
        tail = f.read().decode(errors="replace")
    steps = re.findall(r"STEP (\d+) ends",tail)
    if not steps:
        return "loading"
    step = int(steps[-1])
    cfg = read("parameters.json")
    rates = re.findall(r"This step = ([\d.]+) s",tail)
    speed = sum(float(r) for r in rates)/max(len(rates),1)
    estimate = str(timedelta(seconds=round((cfg["steps"]-step)*speed)))
    return f'{step}/{cfg["steps"]}   {step*cfg["dt_s"]*1.e6:.4f} us   recent {speed:.2f} s/step   remaining ~{estimate}'


if __name__=="__main__":
    finished = []
    for p in sorted(RUNS.iterdir()):
        if not p.is_dir():
            continue
        state = report(p)
        if state=="validated":
            finished.append(p.name)
        else:
            print(p.name,state)
    print(len(finished),"validated",", ".join(finished))
    print("Free GB",round(shutil.disk_usage(RUNS).free/1.e9,2))
