"""Validate 81 outputs, retain five complete frames and reproduce the other magnetic and density cubes."""
import argparse
import shutil
import numpy as np
from cases4 import RUNS, ROOT
from extensions import plan
from data import (KEY_NS,WAVES,VARIABLES,inspect_log,raw_frame,region,records,read,
                  write_csv,write_json,cube,file_hash)
from pathlib import Path
from hill import Q


def pack(trial,source=None):
    if trial.factor=="v3":
        raise ValueError("Baseline saved by v3")
    dest = RUNS/trial.name
    cfg = read(dest/"parameters.json")
    if (dest/"complete.json").exists():
        raise FileExistsError("Already archived")
    scratch = Path(read(dest/"scratch.json")["path"])
    source = scratch if source is None else Path(source)
    if not source.is_dir() or source.name != scratch.name or not source.name.startswith("frc_v4_"+trial.name+"_"):
        raise ValueError(source)
    if (cfg != read(source/"parameters.json") or file_hash(source/"inputs")!=cfg["inputs_sha256"]
            or read(dest/"execution.json")["returncode"]!=0):
        raise ValueError("Simulation identity changed")
    diags = inspect_log(dest,cfg)
    if not np.allclose(diags["count"][:,4],read(dest/"loading.json")["weight"],rtol=2e-10):
        raise ArithmeticError("Wrong deposited population")
    n = trial.cells
    part = region(n,getattr(trial,"half_box",.8))
    size = part.stop-part.start
    required = 5*9*8*n**3+76*4*8*size**3
    if shutil.disk_usage(dest).free < required+4.e9:
        raise OSError("Check disk space before packing")
    # Re-running after interruption compares files and resumes. Never replace existing data.
    (dest/"fields").mkdir(exist_ok=True)
    (dest/"cubes").mkdir(exist_ok=True)
    checks = []
    for j,ns in enumerate(range(0,trial.duration_ns+1,trial.sample_ns)):
        step = round(ns/trial.dt_ns)
        axis,f = raw_frame(trial,ns,source,VARIABLES)
        b = np.stack([f[k] for k in WAVES[:3]])
        ni = f["rho"]/Q
        weight = diags["count"][step,4]
        error = abs(ni.sum()*cfg["dx_m"]**3/weight-1.)
        row = dict(ns=ns,step=step,min_ni_m3=ni.min(),max_B_T=np.sqrt((b*b).sum(axis=0)).max(),
                   max_divB_Tpm=abs(f["divB"]).max(),rho_integral_error=error,
                   kinetic_eV=diags["energy"][j,2]*2/(3*Q*weight),min_Ti_eV=f["T_proton"].min(),
                   mean_Ti_eV=np.average(f["T_proton"],weights=ni))
        if (error>1.e-9 or row["min_ni_m3"]<=0 or row["max_divB_Tpm"]>1.e-8 or
                row["max_B_T"]>1.65*abs(cfg["model"]["center_Bz_T"]) or row["min_Ti_eV"]<0):
            raise ArithmeticError(row)
        checks.append(row)
        cropped = np.stack([f[k][part,part,part] for k in WAVES])
        if ns in KEY_NS:
            rel = Path("fields")/f"step{step:06d}"
            shutil.copytree(source/rel,dest/rel,dirs_exist_ok=True,
                            copy_function=copy_identical_or_create)
            if records(source/rel)!=records(dest/rel):
                raise ArithmeticError("Raw frame not reproduced")
        else:
            path = dest/"cubes"/f"{ns:04d}.npy"
            if not path.exists():
                with path.open("xb") as o:
                    np.save(o,cropped,allow_pickle=False)
        retained_axis, retained = cube(trial,ns)
        if not np.array_equal(retained,cropped) or not np.allclose(retained_axis,axis[part],rtol=1.e-13,atol=1.e-14):
            raise ArithmeticError(f"Nonidentical archived data at {ns}")
    if len(checks)!=81 or len(list((source/"fields").glob("step*")))!=81:
        raise ArithmeticError("Unexpected output count")
    write_csv(dest/"checks.csv",checks)
    receipt = records(dest)
    write_json(dest/"complete.json",dict(name=trial.name,verified_frames=len(checks),full_ns=KEY_NS,
        side=size,order=WAVES,files=receipt,bytes=sum(v[0] for v in receipt.values()),
        peak_B_T=diags["extrema"][:,-1].max(),max_weight_drift=abs(diags["count"][:,4]/diags["count"][0,4]-1).max(),
        max_divB_Tpm=max(r["max_divB_Tpm"] for r in checks),min_ni_m3=min(r["min_ni_m3"] for r in checks)))
    print("Saved",trial.name,len(checks),"frames",sum(v[0] for v in receipt.values()),"bytes",flush=True)


def copy_identical_or_create(src,dst):
    s,d = Path(src),Path(dst)
    if not d.exists():
        shutil.copy2(s,d)
    elif file_hash(s)!=file_hash(d):
        raise FileExistsError(d)
    return dst


def verify(trial):
    dest = RUNS/trial.name
    expected = read(dest/"complete.json")
    files = records(dest)
    files.pop("complete.json")
    if expected["name"]!=trial.name or files!=expected["files"]:
        raise ValueError("Archive mismatch: "+trial.name)
    print("Verified",trial.name,len(files),"files",flush=True)


if __name__=="__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("names",nargs="+")
    cli.add_argument("--verify",action="store_true")
    cli.add_argument("--source",type=Path)
    args = cli.parse_args()
    for name in args.names:
        if args.verify:
            verify(plan()[name])
        else:
            pack(plan()[name],args.source)
