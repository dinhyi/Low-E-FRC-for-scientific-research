"""One-pass reduction of the smooth simulation. No writes to earlier cases."""
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from equilibrium import HERE, ROOT, Smooth, Q
from experiment import write_json
from plotfile import read_plot
from diagnose import geometry, shape
from trace import analyze

VARIABLES = "rho Bx By Bz Ex Ey Ez T_proton divB".split()


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def write_csv(path,rows):
    with path.open("w",newline="",encoding="utf-8") as stream:
        writer = csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def inspect_log(folder, cfg):
    if read(folder/"execution.json")["returncode"] != 0:
        raise RuntimeError("Unsuccessful WarpX process")
    if hashlib.sha256((folder/"inputs").read_bytes()).hexdigest()!=cfg["inputs_sha256"]:
        raise ValueError("Deck differs from run record")
    log = (folder/"warpx.log").read_text(errors="replace")
    if (f"STEP {cfg['steps']} ends." not in log or "Unused ParmParse Variables:" in log or
            "amrex::Abort" in log or "finalized" not in log):
        raise ValueError("Startup, step count or finalization error")
    output = {}
    for name in ("count","energy","extrema"):
        values = np.loadtxt(folder/"diags"/"reducedfiles"/(name+".txt"),ndmin=2)
        stride = cfg["every"] if name=="energy" else 1
        steps = np.arange(0,cfg["steps"]+1,stride)
        if (not np.array_equal(steps,values[:,0]) or not np.isfinite(values).all()
                or not np.allclose(values[:,1],steps*cfg["dt_s"],rtol=1.e-10,atol=1.e-18)):
            raise ValueError(f"Bad {name} timeline")
        output[name] = values
    count = output["count"]
    if not np.all(count[:,2]==cfg["particles"]) or np.max(abs(count[:,4]/count[0,4]-1))>1.e-9:
        raise ArithmeticError("Particle counts or weights have changed")
    if np.ptp(output["extrema"][:,-1]) < 1e-8:
        raise ValueError("Magnetic field appears frozen")
    return output


def finalize(folder):
    cfg = read(folder/"parameters.json")
    m = Smooth(**cfg["model"]["options"])
    data = inspect_log(folder,cfg)
    start = read(folder/"startup.json")
    rows = []
    d = cfg["dx_m"]
    for j,step in enumerate(range(0,cfg["steps"]+1,cfg["every"])):
        frame = folder/"fields"/f"step{step:06d}"
        actual,t,xyz,f = read_plot(frame,VARIABLES)
        expected = (np.arange(cfg["cells"])+.5)*d-m.half_box
        if (actual!=step or abs(t-step*cfg["dt_s"])>1e-16 or
                any(not np.allclose(a,expected,rtol=1e-12,atol=1e-14) for a in xyz)):
            raise ValueError(frame)
        n = f["rho"]/Q
        b = [f[k] for k in ("Bx","By","Bz")]
        if step==0:
            inside = sum(a*a for a in np.ix_(*xyz))<m.radius**2
            b0,n0 = b,n
            base = sum((v[inside]**2).sum() for v in b)
        if n.min()<=0:
            raise ArithmeticError("Nonpositive density")
        weight = data["count"][step,4]
        delta = sum(((v-w)[inside]**2).sum() for v,w in zip(b,b0))
        rows.append(dict(step=step,time_ns=t*1e9,**geometry(b[2],xyz[0],m.radius),
                 **shape(n,xyz,m),peak_in_initial_sphere_m3=n[inside].max(),
                 mean_in_initial_sphere_m3=n[inside].mean(),
                 ion_T_cell_weighted_eV=np.average(f["T_proton"][inside],weights=n[inside]),
                 global_kinetic_equivalent_eV=data["energy"][j,2]*2/(3*Q*weight),
                 total_proton_weight=weight,min_density_m3=n.min(),max_divB_Tpm=abs(f["divB"]).max(),
                 B_relative_RMS_change=np.sqrt(delta/base),
                 n_relative_RMS_change=np.linalg.norm((n-n0)[inside])/np.linalg.norm(n0[inside])))
    def change(key):
        return 100*(rows[-1][key]/rows[0][key]-1)
    checks = dict(max_B_yee_error_T=start["max_B_error_T"],max_E_yee_error_Vm=start["max_E_error_Vm"],
             flux_change_pct=change("midplane_reversed_flux_mWb"),
             kinetic_change_pct=change("global_kinetic_equivalent_eV"),
             peak_mag_T=data["extrema"][:,-1].max(),max_divB_Tpm=max(r["max_divB_Tpm"] for r in rows),
             max_weight_relative_drift=abs(data["count"][:,4]/data["count"][0,4]-1).max(),
             min_density_m3=min(r["min_density_m3"] for r in rows),
             peak_tilt_deg=max(r["density_tilt_deg"] for r in rows),
             peak_abs_n2=max(r["n2_abs"] for r in rows))
    write_json(folder/"checks.json",checks)
    write_csv(folder/"metrics.csv",rows)
    if checks["max_divB_Tpm"]>1e-8 or checks["peak_mag_T"]>1.65*m.bc:
        raise ArithmeticError(checks)
    analyze(folder)
    write_json(folder/"complete.json",dict(name=folder.name,frames=len(rows),inputs_sha256=cfg["inputs_sha256"]))


if __name__=="__main__":
    finalize(HERE/"runs"/"smooth96_1600")
