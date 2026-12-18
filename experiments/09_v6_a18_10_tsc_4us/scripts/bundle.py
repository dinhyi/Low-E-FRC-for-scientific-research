"""Collect selected text files from a completed job. No field data in the transfer."""
import csv
from io import BytesIO, StringIO
import json
from pathlib import Path
import re
import subprocess
import sys
import tarfile
import numpy as np

job, run, report, dest = sys.argv[1:]
assert job.isdecimal()
run, report = Path(run),Path(report)
execution = json.loads((run/"execution.json").read_text())
assert execution["returncode"]==0 and execution["job"]==job and execution["frames"]==5
fmt = "JobID,Submit,Start,End,Elapsed,Timelimit,State,ExitCode,AllocTRES"
receipt = subprocess.check_output(["sacct","-nPX","-j",job,"--format="+fmt],text=True)
values, = [x.split("|") for x in receipt.splitlines() if x.startswith(job+"|")]
assert values[6:8]==["COMPLETED","0:0"]
jobs = StringIO()
writer = csv.writer(jobs,lineterminator="\n")
writer.writerow(fmt.split(",")+["fields_bytes"])
writer.writerow(values+[sum(f.stat().st_size for f in (run/"fields").rglob("*") if f.is_file())])
log = (run/"warpx.log").read_text(errors="replace")
halves = re.findall(r"B-field update (1st|2nd) half: (\d+) accepted, (\d+) rejected substeps "
                    r"\(dt_sub_final/dt_half = ([\d.eE+-]+), m_substeps = (\d+)\)", log)
assert len(halves)==16000
assert all((v[0]==("1st","2nd")[i%2] and v[1:3]==("4","0") and float(v[3])==.25 and v[4]=="8")
           for i,v in enumerate(halves))
t = np.asarray(re.findall(r"Evolve time = ([-+.0-9eE]+) s; This step = ([-+.0-9eE]+) s; Avg. per step = ([-+.0-9eE]+) s",log),dtype=float)
assert len(t)==8000
stats = dict(job=job,steps=8000,magnetic_half_steps=len(halves),accepted_substeps=len(halves)*4,
             rejected_substeps=0,elapsed_warpx_s=t[-1,0],mean_step_s=t[-1,2],
             median_step_s=np.median(t[:,1]),no_warning_markers=log.count("No recorded warnings."))
cfg=json.loads((run/"parameters.json").read_text())
used=(run/"warpx_used_inputs").read_text()
actual,=[s for s in used.splitlines() if "plasma_hyper_resistivity(rho,B)" in s]
assert float(actual.split("=")[1].split()[0])==cfg["eta_H_ohm_m3"]
assert "global plasma_resistivity(rho,J,t) = 0.0" in log
parts = {"eta_used.txt":actual+"\n","jobs.csv":jobs.getvalue(), "timing.json":json.dumps(stats,indent=2)+"\n",
         "sacct.txt":receipt, "warpx_excerpt.txt":"\n".join(log.splitlines()[:12]+log.splitlines()[-18:])+"\n"}
for k in ("verified","validation"):
    parts[k+".json"]=(run/(k+".json")).read_text()
    parts["zero_"+k+".json"]=(run.parents[1]/"zero"/("job-"+cfg["zero_job"])/(k+".json")).read_text()
for name in ("count","energy","extrema","rho_bounds"):
    parts[name+".txt"] = (run/"diags/reducedfiles"/(name+".txt")).read_text()
for name in ("execution.json","loading.json","inputs","parameters.json"):
    parts[name] = (run/name).read_text()
for key in ('initial_check.json',):
    parts[key]=(run/key).read_text()
    parts['zero_'+key]=(run.parents[1]/"zero"/("job-"+cfg["zero_job"])/key).read_text()
for tag in ('Hill','Smooth','A18'):
    for key in ('modes','steps','history','lines'):
        name=tag+'_'+key+'.csv'
        parts[name]=(report/name).read_text()
with tarfile.open(dest,"x:gz") as tar:
    for name, text in parts.items():
        data = text.encode()
        entry = tarfile.TarInfo(name)
        entry.size = len(data)
        tar.addfile(entry,BytesIO(data))
print(jobs.getvalue(),stats,Path(dest).stat().st_size)
