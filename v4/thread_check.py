"""Short reproducibility test of WarpX runs with different OpenMP thread counts."""
import os
import subprocess
import argparse
from dataclasses import replace
import uuid
import shutil
import sys
import numpy as np

from batch import worker,config
from cases4 import HERE,OUT,plan
from data import write_json, cube, read


def trial_for(name):
    return replace(plan()[name],duration_ns=40,factor="threads")


def compute(ref,threads):
    t = trial_for(ref.name)
    cfg,deck = config(t)
    root = (HERE/"tmp").resolve(strict=True)
    d = root/("omp_"+ref.name+"_"+uuid.uuid4().hex)
    d.mkdir(exist_ok=False)
    (d/"inputs").write_bytes(deck)
    write_json(d/"parameters.json",cfg)
    with (d/"warpx.log").open("xb") as out:
        result = subprocess.run([sys.executable,"-u",str(HERE/"thread_check.py"),"worker",ref.name],
                    cwd=d,stdout=out,stderr=subprocess.STDOUT,
                    env={**os.environ,"OMP_NUM_THREADS":str(threads)})
    log = (d/"warpx.log").read_text(errors="replace")
    if (result.returncode or "finalized" not in log or f"OMP initialized with {threads} OMP threads" not in log):
        raise ValueError(log[-1200:])
    reference = t.parent() if ref.factor=="v3" else HERE/"runs"/ref.name
    execution = read(reference/"execution.json")
    records = []
    for ns in (0,20,40):
        axis,existing = cube(ref,ns)
        u,measured = cube(t,ns,d)
        np.testing.assert_allclose(axis,u,atol=1.e-14,rtol=0)
        delta = existing-measured
        records.append(dict(time_ns=ns,identical=np.array_equal(measured,existing),
                max_B_change_T=abs(delta[:3]).max(),max_fractional_density_change=abs(delta[3]/existing[3]).max(),
                B_relative_norm=np.linalg.norm(delta[:3])/np.linalg.norm(existing[:3])))
    report = dict(case=ref.name,reference_threads=int(execution["threads"]),new_threads=threads,
            checks=records,inputs_sha256=cfg["inputs_sha256"])
    print(report,flush=True)
    target = OUT/"loading_checks"
    target.mkdir(exist_ok=True)
    write_json(target/(ref.name+f"_omp{threads}.json"),report)
    if (d.resolve()!=d or d.parent!=root or not d.name.startswith("omp_"+ref.name+"_")
            or any(p.is_symlink() for p in d.rglob("*"))):
        raise ValueError("Unexpected scratch location")
    shutil.rmtree(d)


if __name__=="__main__":
    if sys.argv[1:2]==["worker"]:
        worker(trial_for(sys.argv[2]))
    else:
        parser = argparse.ArgumentParser()
        parser.add_argument("name")
        parser.add_argument("--threads",type=int,required=True)
        args = parser.parse_args()
        compute(plan()[args.name],args.threads)
