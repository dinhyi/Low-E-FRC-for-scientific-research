"""Re-read the selected 3-D outputs. No simulation or writes to v1."""
import csv
from dataclasses import asdict
from functools import lru_cache
import hashlib
import json
import subprocess

import numpy as np
from scipy.ndimage import gaussian_filter

from cases import BASE, V1, RUNS, plan
from check_velocity import OUT, write
from hill import Hill, Q
from plotfile import read_plot

# The second revision adds the 128-particle control, the third streams the 96^3 load.
REVISIONS = ("7fe9ed2", "3625abf", "3e75433")
VARIABLES = "rho Bx By Bz Ex Ey Ez T_proton divB".split()
OLD = V1 / "study" / "runs"


@lru_cache(maxsize=None)
def file_digest(rev, filename):
    data = subprocess.check_output(["git", "show", rev+":"+filename], cwd=BASE)
    return hashlib.sha256(data).hexdigest()


def identify(cfg):
    revisions = REVISIONS
    if "v1/hill.py" in cfg["sources"]:
        # Only the reorganized tree has these versioned paths.
        revisions = (subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=BASE, text=True).strip(),)
    for rev in revisions:
        if all(file_digest(rev, p) == h for p, h in cfg["sources"].items()):
            return rev
    raise ValueError("Cannot match all source files to an archived revision")


def load(path):
    return json.loads(path.read_text(encoding="utf8"))


def read_case(path):
    cfg = load(path/"parameters.json")
    name = path.name
    expected = hashlib.sha256((path/"inputs").read_bytes()).hexdigest()
    if cfg["inputs_sha256"] != expected or load(path/"execution.json")["returncode"]:
        raise ValueError(name+": inputs or exit code")
    checks = load(path/"checks.json")
    if checks["max_divB_Tpm"] > 1e-8 or checks["max_weight_relative_drift"] > 1e-9:
        raise ValueError(name+": conservation")
    if cfg["model"] != Hill().report() or cfg["case"]["mode"] or cfg["case"]["balance"] != "poisson":
        raise ValueError(name+": unexpected physics")
    if path.parent == RUNS:
        case, method = plan()[name]
        receipt = load(path/"complete.json")
        if (cfg["case"] != asdict(case) or cfg["velocity_method"] != method
                or receipt["inputs_sha256"] != expected or receipt["name"] != name):
            raise ValueError(name+": mismatched plan or completion record")
        rev = identify(cfg)
    else:
        method, rev = "paired", "v1.0.0"
        if file_digest(rev, "study/analysis/manifest.csv") != hashlib.sha256(
                (V1/"study"/"analysis"/"manifest.csv").read_bytes()).hexdigest():
            raise ValueError("The v1 study manifest differs from the tagged version")
        with (V1/"study"/"analysis"/"manifest.csv").open(newline="") as src:
            known = {r["name"]:r["inputs_sha256"] for r in csv.DictReader(src)}
        if known[name] != expected:
            raise ValueError(name+": changed reference")
    steps = np.arange(0,cfg["steps"]+1,cfg["every"])
    metrics = np.genfromtxt(path/"metrics.csv", delimiter=",", names=True)
    if not np.array_equal(steps,metrics["step"]) or len(list((path/"fields").glob("step*"))) != len(steps):
        raise ValueError(name+": missing frames")
    if not all(np.isfinite(metrics[k]).all() for k in metrics.dtype.names):
        raise ValueError(name+": invalid metrics")
    header = dict(case=name, grid=cfg["cells"], ppc=cfg["ppc"], velocity=method,
                  seed=cfg["seed"], substeps=cfg["substeps"])
    rows = []
    dx = cfg["dx_m"]
    for step,row in zip(steps,metrics):
        frame = path/"fields"/f"step{step:06d}"
        i,t,xyz,f = read_plot(frame,VARIABLES)
        if (i != step or abs(t-step*cfg["dt_s"]) > 1e-15 or f["rho"].min() <= 0
                or f["rho"].shape != (cfg["cells"],)*3):
            raise ValueError(str(frame))
        time_ns = round(t*1e9)
        n = f["rho"]/Q
        b = np.stack([f["B"+s] for s in "xyz"])
        if not step:
            R = np.sqrt(sum(a*a for a in np.ix_(*xyz)))
            inside, edge = R < .40, np.abs(R-.40) <= .05
            n0, b0 = n, b
            def smooth(field):
                return gaussian_filter(field,(0,)+3*(.05/dx,),mode="wrap")[:,inside]
            smooth0 = smooth(b0)
        dB = np.sum((b-b0)**2,axis=0)
        Bsq = np.sum(b0**2,axis=0)
        rel_b = np.sqrt(dB[inside].sum()/Bsq[inside].sum())
        rel_n = np.linalg.norm((n-n0)[inside])/np.linalg.norm(n0[inside])
        if (abs(rel_b-row["B_relative_RMS_change"]) > 1e-10 or
                abs(rel_n-row["n_relative_RMS_change"]) > 1e-10):
            raise ValueError(str(frame)+": metrics do not match the field data")
        at_edge = np.sqrt(dB[edge].sum()/Bsq[edge].sum())
        filtered = 100*np.linalg.norm(smooth(b)-smooth0)/np.linalg.norm(smooth0)
        flux = row["midplane_reversed_flux_mWb"]
        rows.append(dict(**header, time_ns=time_ns, flux_mWb=flux,
                     flux_change_pct=100*(flux/metrics[0]["midplane_reversed_flux_mWb"]-1),
                     elongation=row["apparent_elongation"],B_change_pct=100*rel_b,
                     B_edge_change_pct=100*at_edge,B_filtered_change_pct=filtered,
                     density_change_pct=100*rel_n,Ti_cell_std_eV=np.std(f["T_proton"][inside]),
                     Ti_cell_mean_eV=np.mean(f["T_proton"][inside]),
                     tilt_deg=row["density_tilt_deg"],ellipse_pct=100*row["n2_abs"]))
    trace = load(path/"lines.json")[-1]
    if trace["step"] != steps[-1]:
        raise ValueError(name+": missing field-line check")
    manifest = dict(**header, source=rev, frames=len(rows), end_ns=time_ns,
                    particles=cfg["particles"],max_divB_Tpm=checks["max_divB_Tpm"],
                    max_weight_error=checks["max_weight_relative_drift"],
                    return_median_mm=trace["median_worse_direction_mm"],
                    inputs_sha256=expected,path=path.relative_to(BASE).as_posix())
    return rows, manifest


def compare():
    runs = [OLD / name for name in ("free","free_s53","correct40","correct48","correct64","correct80")]
    runs.extend(RUNS / name for name in plan())
    history, manifest = [], []
    for path in runs:
        print("Checking",path.name,flush=True)
        rows, record = read_case(path)
        history.extend(rows)
        manifest.append(record)
    for name, partner in (("grid40_p64_s17","grid40_p64_s17_matched"),
                          ("grid40_p64_s53","grid40_p64_s53_matched"),
                          ("grid96_p16_s17","grid96_p64_s17_matched")):
        def initial(case):
            return read_plot(RUNS/case/"fields"/"step000000",VARIABLES)[-1]
        a, b = initial(name), initial(partner)
        for key in ("rho","Bx","By","Bz","Ex","Ey","Ez"):
            if not np.allclose(a[key],b[key],rtol=1e-12,atol=1e-12):
                raise ValueError(name+": initial mismatch in "+key)
    totals = dict(cases=len(runs),new_cases=len(plan()),frames=sum(r["frames"] for r in manifest),
                  new_frames=sum(r["frames"] for r in manifest if r["source"]!="v1.0.0"),
                  variables=VARIABLES, paired_initial_fields_match=True,
                  max_divB_Tpm=max(r["max_divB_Tpm"] for r in manifest),
                  max_weight_error=max(r["max_weight_error"] for r in manifest))
    write("cases.csv",manifest)
    write("history.csv",history)
    write("comparison.csv",[row for row in history if row["time_ns"] in (0,20,120,600,1600)])
    (OUT/"verification.json").write_text(json.dumps(totals,indent=2)+"\n")
    print(totals)


if __name__ == "__main__":
    compare()
