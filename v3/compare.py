"""Analyze the same times and spatial masks for the two 96^3 calculations."""
import argparse
from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter
from equilibrium import HERE, Hill, Smooth, Q
from independent import surface
from plotfile import read_plot
from trace import trace
from reduce_run import VARIABLES, read, write_csv, write_json, inspect_log
from diagnose import shape, geometry

MODELS = {"hill96_1600":Hill, "smooth96_1600":Smooth}
OUT = HERE/"analysis"


def regions(m,xyz):
    r = np.sqrt(sum(a*a for a in np.ix_(*xyz)))
    mu = np.divide(np.abs(xyz[2][None,None,:]),r)
    samples = np.linspace(0.,1.,801)
    surface_radius = np.interp(mu,samples,surface(m,samples))
    return dict(sphere=r<.4,original=r<surface_radius,edge=abs(r-surface_radius)<=.05,
                interior=r<.35)


def field_lines(b, axis, radius):
    # Compare identical starting points in the laboratory frame. The radii
    # are labeled by the original Hill flux fractions in both geometries.
    a = trace(axis,b,radius,.004)
    fine = trace(axis,b,radius,.002)
    valid = [max(u["distance_mm"],v["distance_mm"]) for u,v in zip(fine[::2],fine[1::2])
             if u["distance_mm"] is not None and v["distance_mm"] is not None]
    diffs = [abs(u["distance_mm"]-v["distance_mm"]) for u,v in zip(a,fine)
             if u["distance_mm"] is not None and v["distance_mm"] is not None]
    return dict(starts=len(fine)//2,both=len(valid),
                median_mm=np.median(valid) if valid else None,
                p90_mm=np.percentile(valid,90) if valid else None,
                changed_status=sum(u["status"]!=v["status"] for u,v in zip(a,fine)),
                max_shift_mm=max(diffs,default=None))


def calculate(name,stop,final):
    m = MODELS[name]()
    path = HERE/"runs"/name
    cfg = read(path/"parameters.json")
    loading = read(path/"loading.json")
    if not (cfg["cells"]==96 and cfg["ppc"]==64 and cfg["substeps"]==4 and cfg["seed"]==17
            and cfg["every"]==20 and cfg["steps"]==1600 and cfg["dt_s"]==1.e-9
            and loading["particles"]==56623104 and loading["bulk_proper_ms"]==[0.,0.,0.]
            and abs(loading["kinetic_eV"]-750.)<1.e-8):
        raise ValueError(name+": incorrect case")
    if final:
        if read(path/"complete.json")["frames"] != 81 or len(list((path/"fields").glob("step*"))) != 81:
            raise ValueError("Missing or extra output")
        data = inspect_log(path,cfg)
        old = np.genfromtxt(path/"metrics.csv",delimiter=",",names=True)
        if not np.array_equal(old["step"],np.arange(0,1601,20)):
            raise ValueError("Wrong metrics sample times")
    rows,lines,planes = [],[],{}
    def filtered(field):
        return gaussian_filter(field,(0,3,3,3),mode="wrap")[:,masks["sphere"]]
    for j,step in enumerate(range(0,stop+1,20)):
        level = path/"fields"/f"step{step:06d}"
        i,t,xyz,f = read_plot(level,VARIABLES)
        if (i!=step or abs(t-step*1e-9)>1e-16 or np.min(f["rho"])<=0 or
                any(not np.allclose(x,(np.arange(96)+.5)/60-.8,rtol=1e-12,atol=1e-14) for x in xyz)):
            raise ArithmeticError(level)
        b = np.stack([f["B"+k] for k in "xyz"])
        n = f["rho"]/Q
        g = geometry(b[2],xyz[0],m.radius)
        sh = shape(n,xyz,m)
        bf = None
        if step==0:
            b0,n0 = b,n
            masks = regions(m,xyz)
            g0 = g
            b0f = filtered(b)
            bbase = np.sum(b0**2,axis=0)
        diff = np.sum((b-b0)**2,axis=0)
        row = dict(case=name,time_ns=step,flux_mWb=g["midplane_reversed_flux_mWb"],
                   flux_change_pct=100*(g["midplane_reversed_flux_mWb"]/g0["midplane_reversed_flux_mWb"]-1),
                   elongation=g["apparent_elongation"],radius_m=g["midplane_zero_radius_m"],
                   center_Bz_T=g["center_Bz_T"],tilt_deg=sh["density_tilt_deg"],ellipse_pct=100*sh["n2_abs"],
                   odd_n1_pct=100*sh["odd_n1_abs"],divB_Tpm=abs(f["divB"]).max(),
                   peak_B_T=np.sqrt((b*b).sum(axis=0).max()),min_density_m3=n.min())
        for region,mask in masks.items():
            row["B_"+region+"_pct"]=100*np.sqrt(diff[mask].sum()/bbase[mask].sum())
            row["n_"+region+"_pct"]=100*np.linalg.norm((n-n0)[mask])/np.linalg.norm(n0[mask])
        row["B_5cm_pct"] = 100*np.linalg.norm(filtered(b)-b0f)/np.linalg.norm(b0f)
        inside = masks["original"]
        row["particles_in_initial_surface_pct"] = 100*n[inside].sum()/n0[inside].sum()
        row["mean_Ti_eV"] = np.average(f["T_proton"][inside],weights=n[inside])
        row["std_Ti_eV"] = f["T_proton"][inside].std()
        if step in (0,120,400,800,1200,1600):
            for label,array in (("n",n),("Bz",b[2])):
                planes[f"{name}_{step}_{label}"] = array[:,47:49,:].mean(axis=1)
        if final:
            row["kinetic_eV"] = data["energy"][j,2]*2/(3*Q*data["count"][step,4])
            row["particle_drift"] = data["count"][step,4]/data["count"][0,4]-1
            comparisons={"B_sphere_pct":100*old[j]["B_relative_RMS_change"],
                         "n_sphere_pct":100*old[j]["n_relative_RMS_change"],
                         "flux_mWb":old[j]["midplane_reversed_flux_mWb"]}
            if not all(np.isclose(row[k],v,rtol=1e-11,atol=1e-11) for k,v in comparisons.items()):
                raise ArithmeticError(level)
        if step%200==0 or step==120:
            lines.append(dict(case=name,time_ns=step,**field_lines(b,xyz[0],m.radius)))
        if not all(np.isfinite(v) for k,v in row.items() if k!="case"):
            raise ArithmeticError(row)
        rows.append(row)
    return rows,lines,planes


def compare(stop=1600):
    if stop%20 or not 20<=stop<=1600:
        raise ValueError("Use the recorded times")
    final = stop==1600
    out = OUT if final else HERE/"tmp"/f"preview_{stop}"
    out.mkdir(parents=True,exist_ok=True)
    rows,lines,planes = [],[],{}
    for name in MODELS:
        history,returns,cuts = calculate(name,stop,final)
        rows += history
        lines += returns
        planes.update(cuts)
        print(name,history[-1],flush=True)
    write_csv(out/"history.csv",rows)
    write_csv(out/"field_lines.csv",lines)
    np.savez_compressed(out/"slices.npz",**planes)
    write_csv(out/"milestones.csv",[r for r in rows if r["time_ns"] in (0,120,400,800,1200,1600)])
    if final:
        write_json(out/"verification.json",dict(frames=len(rows),fields_per_frame=len(VARIABLES),
                   latest_ns=stop,tracking_frames=len(lines),max_divB_Tpm=max(r["divB_Tpm"] for r in rows),
                   max_particle_weight_drift=max(abs(r["particle_drift"]) for r in rows),
                   minimum_ni_m3=min(r["min_density_m3"] for r in rows),
                   trace_changes_on_halving=sum(r["changed_status"] for r in lines)))
    return rows


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--through",type=int,default=1600,help="Use a shorter, preview-only interval in ns")
    compare(parser.parse_args().through)
