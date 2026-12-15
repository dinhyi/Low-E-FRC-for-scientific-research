"""Read-only progress and basic I/O checks for both jobs; usable while WarpX runs."""
import json
import re
import shutil
from pathlib import Path

HERE = Path(__file__).resolve().parent
NAMES = ("hill96_1600","smooth96_1600")


def last_steps(path):
    with path.open("rb") as stream:
        stream.seek(max(0,path.stat().st_size-40000))
        return [int(x) for x in re.findall(rb"STEP (\d+) ends\.",stream.read())]


def status(folder):
    result = dict(case=folder.name)
    if not (folder/"parameters.json").exists():
        return dict(result,state="no input")
    params = json.loads((folder/"parameters.json").read_text())
    steps = last_steps(folder/"warpx.log") if (folder/"warpx.log").exists() else []
    step = steps[-1] if steps else 0
    state = "last recorded step"
    if (folder/"execution.json").exists():
        code = json.loads((folder/"execution.json").read_text())["returncode"]
        state = "solver exited" if code==0 else f"exit code {code}"
    if (folder/"complete.json").exists():
        state = "validated"
    expected = params["cells"]**3 * 9 * 8
    frames = list((folder/"fields").glob("step*/Level_0/Cell_D_00000"))
    full = sum(p.stat().st_size>=expected for p in frames)
    result.update(status=state,step=step,ns=round(step*params["dt_s"]*1.e9,4),
                  target=params["steps"],field_files=full,
                  expected_field_files=params["steps"]//params["every"]+1)
    return result


if __name__=="__main__":
    jobs = [status(HERE/"runs"/name) for name in NAMES]
    print(json.dumps(dict(runs=jobs,free_GB=round(shutil.disk_usage(HERE).free/1.e9,2)),indent=2))
