"""Pairwise comparisons with the v3 reference and the first-step induction calculation."""
import csv
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from cases4 import HERE, ROOT, OUT
from extensions import plan
from data import write_csv,write_json,read,directory
from measure import squared


def rows(path):
    with path.open(encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f))


def series(table,key):
    return np.asarray([float(r[key]) if r.get(key) else np.nan for r in table])


def load(trial):
    p = OUT/trial.name
    table = rows(p/"history.csv")
    checks = rows(p/"checks.csv")
    with np.load(p/"modes.npz") as f:
        t = f["t_ns"]
        weights = f["weights"]
        b4 = f["delta_B4_T"].astype(complex)
        n4 = f["delta_rho4_C_m3"].astype(complex)
        normB = float(f["norm_B0_T2m3"])
        normN = float(f["norm_rho0"])
    if (not np.array_equal(t,np.arange(0,1601,20)) or
        not np.array_equal(series(table,"time_ns"),t) or len(checks)!=10 or
        not all(r["case"]==trial.name for r in table)):
        raise ValueError("Inconsistent timelines: "+trial.name)
    for array,norm,key in [(b4,normB,"B4_pct"),(n4,normN,"N4_pct")]:
        relative = [100*np.sqrt(2*squared(a,weights)/norm) for a in array]
        np.testing.assert_allclose(relative,series(table,key),rtol=1.e-6,atol=1.e-13)
    return SimpleNamespace(trial=trial,table=table,checks=checks,t=t,w=weights,b=b4,n=n4,
                           normB=normB,normN=normN)


def overlap(ref,case,w):
    base = squared(ref,w)
    test = squared(case,w)
    if test<=0 or base<=0:
        raise ValueError("No angular component")
    inner = np.sum(np.conj(ref)*case*w)/np.sqrt(base*test)
    return dict(cosine=inner.real,overlap=abs(inner),shift_deg=-np.angle(inner,deg=True)/4,
                relative_difference_pct=100*np.sqrt(squared(case-ref,w)/base))


def legacy_checks(data):
    t = data.trial
    original = ROOT/"v3"/"analysis"
    legacy = [r for r in rows(original/"history.csv") if r["case"]==t.name]
    old = [r for r in rows(original/"azimuth.csv") if r["case"]==t.name and r["nz"]=="96"
           and r["sigma_mm"] in ("25","50")]
    if len(legacy)!=81 or len(old)!=6:
        raise ArithmeticError("Missing validation points")
    diff = {}
    for key,prev in [("B_raw_pct","B_sphere_pct"),("B_cart50_pct","B_5cm_pct"),
                     ("N_raw_pct","n_sphere_pct"),("flux_change_pct","flux_change_pct")]:
        diff[key] = max(abs(series(data.table,key)-series(legacy,prev)))
    diff["B4_share_pct"] = max(abs(float(r["B4_share_pct"])-float(v["n4_share_pct"]))
                            for r in data.checks for v in old if v["time_ns"]==r["time_ns"]
                            and v["sigma_mm"]==r["sigma_mm"])
    if max(diff.values())>1.e-8:
        raise ArithmeticError(diff)
    return diff


def summarize(data,ref,induction):
    t = data.trial
    tag = getattr(t,"orientation","z")
    n = getattr(t,"reference_cells",t.cells)
    initial = induction[f"{t.profile}_{n}_{tag}"] if tag=="z" and t.factor!="controlled_n4" else None
    amp = series(data.table,"B4_pct")
    checks = [r for r in data.checks if r["sigma_mm"]=="50"]
    check_diff = max(abs(float(r["B4_pct"])-amp[int(r["time_ns"])//20]) for r in checks)
    narrow = [r for r in data.checks if r["sigma_mm"]=="25"]
    denom = series(ref.table,"B4_pct")
    cross = []
    for j,ns in enumerate(data.t[1:],1):
        # All samples use the same physical cylindrical volume elements.
        pair = overlap(ref.b[j],data.b[j],data.w)
        dion = overlap(ref.n[j],data.n[j],data.w)
        early = overlap(initial,data.b[j],data.w) if initial is not None else {}
        cross.append(dict(case=t.name,time_ns=int(ns),amp_ratio=amp[j]/denom[j],**pair,
                          density_cosine=dion["cosine"],density_shift_deg=dion["shift_deg"],
                          initial_derivative_cosine=early.get("cosine"),
                          initial_derivative_overlap=early.get("overlap")))
    result = dict(case=t.name,profile=t.profile,factor=t.factor,grid=t.cells,dt_ns=t.dt_ns,
                  ppc=getattr(t,"ppc",64),particles=t.cells**3*getattr(t,"ppc",64),
                  substeps=t.sub,seed=t.seed,method=t.method,orientation=tag,
                  dx_mm=2000*getattr(t,"half_box",.8)/t.cells,
                  half_box_m=getattr(t,"half_box",.8),reference=ref.trial.name,
                  B4_initial_pct=float(data.table[0]["init4_pct"]),
                  B4_20ns_pct=amp[1],B4_400ns_pct=amp[20],B4_800ns_pct=amp[40],
                  B4_1200ns_pct=amp[60],B4_end_pct=amp[-1],B4_end25_pct=float(narrow[-1]["B4_pct"]),
                  B4_quadrature_max_change_pp=check_diff,
                  early_cosine=cross[0]["initial_derivative_cosine"],
                  final_cosine=cross[-1]["cosine"],final_overlap=cross[-1]["overlap"],
                  shift_deg=cross[-1]["shift_deg"],ratio=cross[-1]["amp_ratio"],
                  relative_difference_pct=cross[-1]["relative_difference_pct"],
                  late_cosine=overlap(ref.b[40:],data.b[40:],data.w)["cosine"],
                  late_ratio=np.linalg.norm(amp[40:])/np.linalg.norm(denom[40:]))
    for k in ("B4_absolute_pct","B4_share_pct","N4_pct","B0_pct","B1_pct","B2_pct","B3_pct",
              "B5_pct","B6_pct","B8_pct","B50_pct","N50_pct","B_raw_pct","N_raw_pct",
              "ring4_mT","ring4_deg","mirror_pct","midplane_pct","rms_radius_m","rms_z_m",
              "flux_change_pct","elongation"):
        result[k] = float(data.table[-1][k]) if data.table[-1].get(k) else None
    for k in ("tilt_deg","ellipse_pct","odd1_pct"):
        result["max_"+k] = np.max(series(data.table,k)) if k in data.table[-1] else None
    # Finite window log slopes for comparison only. Do not assume a single exponential.
    for i in range(1,4):
        result[f"log_slope_{i*400}_{(i+1)*400}_per_us"] = np.log(amp[20*(i+1)]/amp[20*i])/.4
    return result,cross


def comparison():
    profiles = {}
    quality = {}
    for trial in plan().values():
        if trial.factor=="v3":
            profiles[trial.profile] = load(trial)
            quality[trial.profile] = legacy_checks(profiles[trial.profile])
    with np.load(OUT/"induction.npz") as induction:
        table,pairs = [],[]
        for trial in plan().values():
            if not (OUT/trial.name/"modes.npz").is_file():
                continue
            score,values = summarize(load(trial),profiles[trial.profile],induction)
            table.append(score)
            pairs += values
            print(trial.name,"A4",round(score["B4_end_pct"],4),"relative",round(score["ratio"],4),
                  "overlap",round(score["final_cosine"],4),"deg",round(score["shift_deg"],2))
    write_csv(OUT/"comparison.csv",table)
    write_csv(OUT/"pairs.csv",pairs)
    write_json(OUT/"replay.json",quality)


if __name__=="__main__":
    comparison()
