"""Reproduce local tables from the transferred diagnostics; use the project Python."""
import csv
import io
import json
from pathlib import Path
import sys
import tarfile
import numpy as np

EXP = Path(__file__).resolve().parents[1]
ROOT = EXP.parents[1]
OUT = EXP/"results"
REF = EXP.parent/"02_v5_peripheral_hyper_resistivity_4us/results/eta1e-9"
sys.path.insert(0,str(ROOT/"v1"))
from hill import Q


def write(name,rows):
    with (OUT/name).open("w",encoding="utf8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def records(text):
    return list(csv.DictReader(io.StringIO(text)))


def main(bundle):
    global OUT
    with tarfile.open(bundle) as tar:
        files = {m.name:tar.extractfile(m).read().decode() for m in tar
                 if m.isfile() and m.size < 3_000_000 and "/" not in m.name}
    cfg=json.loads(files['parameters.json'])
    assert cfg["job"]==records(files["jobs.csv"])[0]["JobID"]
    assert cfg["steps"]==8000 and cfg["dt_s"]==5e-10 and cfg["substeps"]==8
    assert cfg["cells"]==160 and cfg["particles"]==262144000 and cfg["particle_shape"]==2 and cfg["control_job"]=="1448411"
    group=cfg["group"]
    assert group=="tsc"
    amp="1.e-9"
    assert float(amp)==cfg["eta_H_ohm_m3"]
    assert float(files["eta_used.txt"].split("=")[1].split()[0])==float(amp)
    assert cfg["seed"]==17 and cfg["ppc"]==64 and cfg["profile_m"]==[.50,.56]
    OUT=EXP/"results"/group
    OUT.mkdir(exist_ok=True)
    log=EXP/"logs"/group
    log.mkdir(exist_ok=True)
    inputs=(REF/"inputs").read_text().replace("algo.particle_shape = 1","algo.particle_shape = 2")
    assert json.loads(files["verified.json"])["blocks"]==json.loads(files["zero_verified.json"])["blocks"]
    assert files["inputs"]==inputs
    for name in ("inputs","parameters.json","execution.json","timing.json","loading.json",
                 "jobs.csv","grid.csv","shell.csv","returns.csv","lines.csv","field_comparison.csv",
                 "radial.csv","verified.json","zero_verified.json","validation.json","zero_validation.json","regions.csv","sacct.txt","warpx_excerpt.txt","eta_used.txt"):
        path=(log if name.endswith(".txt") else OUT)/name
        value=files[name].replace("/public/home/qiuruiustc/","$HOME/")
        path.write_text(value,encoding="utf8",newline="\n")
    reduced={}
    checks=[]
    names={"count":["macro_total","macro_proton","weight","proton_weight"],
           "extrema":["Ex","Ey","Ez","E","Bx","By","Bz","B"],
           "energy":["kinetic_J","proton_J","mean_J","proton_mean_J"],
           "rho_bounds":["rho_max","rho_min","proton_abs_max"]}
    for name,stride in [("extrema",1),("count",1),("energy",40),("rho_bounds",20)]:
        data=np.loadtxt(io.StringIO(files[name+".txt"]))
        assert data.shape==(8000//stride+1,len(names[name])+2)
        assert np.isfinite(data).all()
        np.testing.assert_array_equal(data[:,0],np.arange(0,8001,stride))
        np.testing.assert_allclose(data[:,1],data[:,0]*cfg["dt_s"],rtol=1.e-10,atol=1.e-18)
        reduced[name]=data
        parts=[f"{name}_{j}.csv" for j in (0,4001)] if stride==1 else [name+".csv"]
        ref=np.vstack([np.loadtxt(REF/f,delimiter=",",skiprows=1) for f in parts])
        ref=ref[ref[:,0]<=3200]
        assert int(ref[-1,0])==3200
        np.testing.assert_array_equal(data[:len(ref),0],ref[:,0])
        np.testing.assert_allclose(data[:len(ref),1],ref[:,1],rtol=1.e-10,atol=1.e-18)
        for j,label in enumerate(names[name],2):
            diff=abs(data[:len(ref),j]-ref[:,j])
            scale=np.max(abs(ref[:,j]))
            checks.append(dict(series=name,quantity=label,records=len(ref),max_abs=diff.max(),
                               peak_normalized_error=diff.max()/scale,at_ns=ref[diff.argmax(),0]/2))
        # Preserve every recorded value with the original precision, in small tables.
        for start in range(0,len(data),4001):
            rows=data[start:start+4001]
            suffix=("_"+str(start)) if stride==1 else ""
            with (OUT/(name+suffix+".csv")).open("w", newline="\n", encoding="ascii") as f:
                np.savetxt(f,rows,fmt=["%d"]+["%.14e"]*(rows.shape[1]-1),
                           delimiter=",",header=",".join(["step","time_s",*names[name]]),comments="")
    write("early_vs_02.csv",checks)
    grid=records(files["grid.csv"])
    shell=records(files["shell.csv"])
    returns=records(files["returns.csv"])
    lines=records(files["lines.csv"])
    times=[s//2 for s in cfg["snapshot_steps"]]
    assert times==[0,1600,2400,3200,4000]
    for table in [grid,shell,returns]:
        assert [int(row["time_ns"]) for row in table]==times
    assert len(lines)==5*128
    counts,fields,energy,density=[reduced[key] for key in ("count","extrema","energy","rho_bounds")]
    assert np.all(counts[:,2:4]==262144000)
    weight=json.loads(files["loading.json"])["weight"]
    drift=np.max(abs(counts[:,4:6]/weight-1))
    assert drift<1.e-9
    for ns,s in zip(times,shell):
        # Reduced fields and cell-centered plots can differ; compare like with like.
        assert int(s["hot"])>=int(s["hot_shell"]) and int(s["below"])>=int(s["below_shell"])
    fields3d=records(files["field_comparison.csv"])
    assert len(fields3d)==90
    assert all(float(row["relative_l2"])<1e-10 for row in fields3d if int(row["time_ns"])==0 and row["component"] in ("rho","Bx","By","Bz","Ex","Ey","Ez"))
    relative=[float(a["relative_l2"]) for a in fields3d if a["component"]!="divB"]
    stats=dict(job=cfg["job"],max_weight_relative=float(drift),
               E_max_Vm=fields[:,5].max(),E_peak_ns=fields[fields[:,5].argmax(),0]/2,
               B_max_T=fields[:,9].max(),B_peak_ns=fields[fields[:,9].argmax(),0]/2,
               min_n_m3=density[:,3].min()/Q,min_n_ns=density[density[:,3].argmin(),0]/2,
               count_over_500k=int((fields[:,5]>5.e5).sum()),density_samples_below_floor=int((density[:,3]<1e20*Q).sum()),
               max_energy_growth_pct=100*(energy[:,2].max()/energy[0,2]-1),
               energy_growth_pct=100*(energy[-1,2]/energy[0,2]-1),
               max_abs_flux_change_pct=max(abs(float(g["flux_change_pct"])) for g in grid),
               max_early_normalized_difference=max(row["peak_normalized_error"] for row in checks),
               max_field_relative_l2_excluding_divB=max(relative))
    if stats["count_over_500k"]:
        stats["first_over_500k_ns"]=fields[fields[:,5]>5.e5,0][0]/2
    if stats["density_samples_below_floor"]:
        stats["first_low_ns"]=density[density[:,3]<1e20*Q,0][0]/2
    (OUT/"summary.json").write_text(json.dumps(stats,indent=2,allow_nan=False)+"\n",encoding="utf8",newline="\n")
    print(stats)


if __name__=="__main__":
    main(sys.argv[1])
