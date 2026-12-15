"""Short WarpX trials to check the first-step source and the branch-specific loaders."""
from dataclasses import replace
from pathlib import Path
import os
import sys
import tempfile
import subprocess
import numpy as np
import run
from cases4 import HERE, OUT, plan
from data import raw_frame, write_json, write_csv, read
from measure import FieldSpace, smooth, squared

PROBES = {
    "default":dict(),
    "short":dict(dt_ns=.5),
    "seed53":dict(seed=53),
    "paired":dict(method="paired"),
    "jitter":dict(method="jitter"),
}
def spec(profile, label):
    ns = .5 if label=="short" else 1.
    return replace(plan()[profile+"64"],name=profile+"_"+label,factor="first_step",
                   sample_ns=ns, duration_ns=2, **PROBES[label])


def compute(t, work):
    cfg,deck = run.config(t)
    write_json(work/"parameters.json",cfg)
    (work/"inputs").write_bytes(deck)
    with (work/"warpx.log").open("xb") as log:
        subprocess.run([sys.executable,"-u",str(HERE/"early.py"),"worker",t.name],cwd=work,
                       stdout=log,stderr=subprocess.STDOUT,check=True)
    if "finalized" not in (work/"warpx.log").read_text(errors="replace"):
        raise RuntimeError(work)
    a,start = raw_frame(t,0,work)
    space = FieldSpace(a)
    baseline = smooth(np.stack([start[k] for k in ("Bx","By","Bz")]),space.d,50)
    b0 = space.magnetic(baseline)
    normB = space.samples.integral(b0)
    w = space.weights
    with np.load(OUT/"induction.npz") as pred:
        derivative = pred[t.profile+"_64_z"]
    rows = []
    files = read(work/"loading.json"),read(work/"startup.json")
    for i in range(1,cfg["steps"]+1):
        ns = i*t.dt_ns
        axis,f = raw_frame(t,ns,work)
        b = smooth(np.stack([f[k] for k in ("Bx","By","Bz")]),space.d,50)
        c4,amp,total = space.transform(space.magnetic(b)-b0,normB)
        prediction = derivative*ns*.001
        similarity = np.sum(w*c4*np.conj(prediction))/np.sqrt(squared(prediction,w)*squared(c4,w))
        rows.append(dict(case=t.name,ns=ns,B4_pct=amp[4],
                        ratio=np.sqrt(squared(c4,w)/squared(prediction,w)),cosine=similarity.real,
                        angle_deg=-np.angle(similarity,deg=True)/4,overlap=abs(similarity),
                        initial_Ti_rms_eV=files[1]["rms_Ti_error_eV"],kinetic_eV=files[0]["kinetic_eV"],
                        initial_n_error=files[1]["max_relative_n_error"]))
    return rows,dict(cfg=cfg,loading=files[0],startup=files[1])


def main():
    rows,versions = [],{}
    for profile in ("smooth","hill"):
        for label in PROBES:
            t = spec(profile,label)
            with tempfile.TemporaryDirectory(prefix="probe_",dir=HERE/"tmp") as d:
                work = Path(d)
                results,metadata = compute(t,work)
                rows.extend(results)
                versions[t.name] = metadata
                print(t.name,*(round(results[0][k],6) for k in ("B4_pct","ratio","cosine","initial_Ti_rms_eV")),flush=True)
    write_csv(OUT/"first_steps.csv",rows)
    write_json(OUT/"first_steps.json",versions)


if __name__=="__main__":
    if sys.argv[1:2]==["worker"]:
        t = spec(*sys.argv[2].split("_"))
        run.plan = lambda:{t.name:t}
        run.worker(t.name)
    else:
        main()
