"""Smoke tests for nonstandard particle, domain and electric-field initializations."""
from dataclasses import replace
from pathlib import Path
import sys
import subprocess
import uuid
import shutil
import numpy as np
from cases4 import HERE,OUT
from data import read,write_json,raw_frame
from batch import plan,config,worker


def trial_for(name):
    return replace(plan()[name],sample_ns=1,duration_ns=2)


def check(t):
    cfg,deck = config(t)
    root = HERE/"tmp"
    root.mkdir(exist_ok=True)
    d = root/("loading_"+t.name+"_"+uuid.uuid4().hex)
    d.mkdir(exist_ok=False)
    try:
        (d/"inputs").write_bytes(deck)
        write_json(d/"parameters.json",cfg)
        with (d/"warpx.log").open("xb") as stream:
            result = subprocess.run([sys.executable,"-u",str(HERE/"check_loading.py"),"worker",t.name],
                      cwd=d,stdout=stream,stderr=subprocess.STDOUT)
        log = (d/"warpx.log").read_text(errors="replace")
        if result.returncode!=0 or "finalized" not in log or "Unused ParmParse Variables:" in log:
            raise RuntimeError(t.name+" "+log[-2400:])
        x,f0 = raw_frame(t,0,d)
        _,f = raw_frame(t,2,d)
        change = np.max(abs(f["Bz"]-f0["Bz"]))
        if not 1.e-12<change<.2:
            raise ValueError("Unexpected two-step magnetic change")
        record = dict(trial=cfg["trial"],inputs_sha256=cfg["inputs_sha256"],
                      startup=read(d/"startup.json"),loading=read(d/"loading.json"),
                      maximum_change_Bz_T=change)
        if (d/"probe.json").is_file():
            record["probe"] = read(d/"probe.json")
        print(t.name,record["startup"],"load Ti",record["loading"]["kinetic_eV"],flush=True)
        return record
    finally:
        target = d.resolve(strict=True)
        if (target.parent!=root.resolve() or target!=d.absolute() or
                not target.name.startswith("loading_"+t.name+"_") or
                any(p.is_symlink() for p in target.rglob("*"))):
            raise ValueError("Refusing to touch unexpected path")
        shutil.rmtree(target)


if __name__=="__main__":
    if sys.argv[1:2]==["worker"]:
        worker(trial_for(sys.argv[2]))
    else:
        names = sys.argv[1:] or ["smooth64_sin_plus","smooth64_cos_minus","smooth64_wide",
                            "smooth64_body_wide","smooth64_same_particles","hill64_same_particles"]
        for name in names:
            t = trial_for(name)
            result = check(t)
            target = OUT/"loading_checks"
            target.mkdir(exist_ok=True)
            write_json(target/(name+".json"),result)
