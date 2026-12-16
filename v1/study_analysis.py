"""Reproduce the comparison tables. Use only completed, accepted CPU cases."""
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter

from plotfile import read_plot
from hill import Q
from experiment import ROOT, RUNS, write_json

OUT=ROOT/"study"/"analysis"
OUT.mkdir(exist_ok=True, parents=True)


def table(path, rows):
    with path.open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def info(name):
    path=RUNS/name
    cfg=json.loads((path/"parameters.json").read_text())
    status=json.loads((path/"execution.json").read_text())
    checks=json.loads((path/"checks.json").read_text())
    lines=json.loads((path/"lines.json").read_text())
    if (status["returncode"] or cfg["inputs_sha256"]!=hashlib.sha256((path/"inputs").read_bytes()).hexdigest()
            or checks["max_divB_Tpm"]>1e-8 or not .7<checks["peak_mag_T"]<1.19
            or checks["max_weight_relative_drift"]>1e-9 or lines[-1]["step"]!=cfg["steps"]):
        raise RuntimeError("Unverified data: "+name)
    arr=np.genfromtxt(path/"metrics.csv",delimiter=",",names=True)
    if not np.array_equal(arr["step"],np.arange(0,cfg["steps"]+1,cfg["every"])):
        raise ValueError("Missing outputs")
    return cfg,arr,checks,lines


def field(path,step):
    _,_,xyz,f=read_plot(path/"fields"/f"step{int(step):06d}",["rho","Bx","By","Bz"])
    n=f["rho"]/Q
    b=np.stack([f["B"+v] for v in "xyz"])
    x,y,z=np.ix_(*xyz)
    return np.sqrt(x*x+y*y+z*z),n,b


def norm(array):
    return np.linalg.norm(array.ravel())


def compare_fields(name1,name2):
    results=[]
    for name in [name1,name2]:
        cfg,r,*_=info(name)
        R,n,b=field(RUNS/name,r[-1]["step"])
        results.append((n[R<.4],b[:,R<.4]))
    (n,b),(nn,bb)=results
    return {"first":name1,"second":name2,"rel_delta_B":norm(bb-b)/norm(b),
            "rel_delta_n":norm(nn-n)/norm(n)}


def baseline():
    rows=[]
    for name in ("unadjusted48","random48","correct40","correct48","correct64","correct80",
                 "double48","quad48","sub2","sub8","halfdt","quarterdt","free","free_fine","free_s31","free_s53"):
        if not (RUNS/name/"lines.json").exists():
            continue
        cfg,r,ch,lines=info(name)
        dx=cfg["dx_m"]
        R,n0,b0=field(RUNS/name,0)
        _,n,b=field(RUNS/name,cfg["steps"])
        mask=R<.4
        # Same physical smoothing radius across grids, full box before masking.
        smooth=lambda a: gaussian_filter(a,(0,)+3*(.05/dx,),mode="wrap")[:,mask]
        rows.append(dict(case=name,grid=cfg["cells"],ppc=cfg["ppc"],dt_ns=cfg["dt_s"]*1e9,
                 substeps=cfg["substeps"],duration_ns=round(r[-1]["time_ns"]),
                 flux0_mWb=r["midplane_reversed_flux_mWb"][0],
                 flux_end_mWb=r["midplane_reversed_flux_mWb"][-1],
                 flux_change_pct=ch["flux_change_pct"],elongation=r[-1]["apparent_elongation"],
                 B_RMS_pct=100*norm((b-b0)[:,mask])/norm(b0[:,mask]),
                 B_smoothed_RMS_pct=100*norm(smooth(b-b0))/norm(smooth(b0)),
                 n_RMS_pct=100*norm((n-n0)[mask])/norm(n0[mask]),
                 tilt_deg=r[-1]["density_tilt_deg"],n2_pct=100*r[-1]["n2_abs"],
                 max_div_B=ch["max_divB_Tpm"],weight_error=ch["max_weight_relative_drift"],
                 return_mm=lines[-1]["median_worse_direction_mm"]))
    table(OUT/"baseline.csv",rows)
    table(OUT/"time_steps.csv",[compare_fields(a,b) for a,b in [
        ("sub2","correct48"),("correct48","sub8"),("correct48","halfdt"),
        ("sub2","halfdt"),("halfdt","quarterdt")] if (RUNS/b/"lines.json").exists()])


def projections(name, mode):
    # Projection on the real and imaginary orthonormalized shapes of Bz.
    # The two components have RMS magnetic units, not angles or flux.
    cfg,r,*_=info(name)
    path=RUNS/name
    n=cfg["cells"]
    v=(np.arange(n)+.5)*cfg["dx_m"]-.8
    x,y,z=np.ix_(v,v,v)
    inside=(x*x+y*y+z*z)<.35**2
    u=(x+1j*y)*z if mode==1 else (x+1j*y)**2
    u=np.broadcast_to(u,inside.shape)[inside]
    weight=(u.real/norm(u.real)+1j*u.imag/norm(u.imag))/np.sqrt(u.size)
    magnetic=[]
    for step in r["step"]:
        _,_,_,f=read_plot(path/"fields"/f"step{int(step):06d}",["Bz"])
        magnetic.append(1000*np.dot(f["Bz"][inside],weight))
    key="odd_n1" if mode==1 else "n2"
    return r["time_ns"],r[key+"_real"]+1j*r[key+"_imag"],np.array(magnetic)


def response(mode,suffix):
    tag="tilt" if mode==1 else "ellipse"
    zero="free"+("" if suffix=="_half" else suffix)
    names=(tag+"_p"+suffix,tag+"_m"+suffix,zero)
    if any(not (RUNS/n/"lines.json").exists() for n in names):
        return None
    p,m,z=[info(n)[0]["case"] for n in names]
    for key in ("cells","pairs","seed","sample_ns","dt_ns","sub","balance","loading"):
        if len({cfg[key] for cfg in (p,m,z)})!=1:
            raise ValueError(key)
    if p["amplitude"]!=-m["amplitude"] or p["mode"]!=m["mode"] or z["mode"]:
        raise ValueError("Mismatched perturbation")
    t,up,bp=projections(names[0],mode)
    tm,um,bm=projections(names[1],mode)
    tz,uz,bz=projections(zero,mode)
    if not (np.allclose(t,tm) and np.allclose(t,tz[:len(t)])):
        raise ValueError("Different sample times")
    uz,bz=uz[:len(t)],bz[:len(t)]
    d=(up-um)/2
    db=(bp-bm)/2
    sym=(up+um)/2-uz
    transfer=d/d[0]
    phi=np.angle(transfer)
    increments=np.angle(transfer[1:]*transfer[:-1].conj())
    # This is a descriptive angle track. No frequency is inferred by unwrapping a zero crossing.
    angle=np.degrees(np.unwrap(phi))/mode
    row_arrays=dict(time_ns=t,D_re=d.real,D_im=d.imag,D_abs=abs(d),
                    relative_re=transfer.real,relative_im=transfer.imag,
                    amplitude_ratio=abs(transfer),raw_axis_shift_deg=angle,
                    unforced_re=uz.real,unforced_im=uz.imag,unforced_abs=abs(uz),
                    even_residual_abs=abs(sym),magnetic_re_mT=db.real,
                    magnetic_im_mT=db.imag,magnetic_abs_mT=abs(db),
                    magnetic_free_abs_mT=abs(bz))
    table(OUT/(tag+suffix+".csv"),[{k:v[j] for k,v in row_arrays.items()} for j in range(len(t))])
    report=dict(pair=tag+suffix,grid=p["cells"],seed=p["seed"],amplitude=p["amplitude"],
                end_ns=round(t[-1]),initial_abs=abs(d[0]),end_abs=abs(d[-1]),
                ratio_end=abs(transfer[-1]),peak_ratio=max(abs(transfer)),
                min_ratio=min(abs(transfer)),unforced_end=abs(uz[-1]),even_end=abs(sym[-1]),
                angle_end_deg=angle[-1],max_abs_angle_deg=max(abs(angle)),
                max_increment_deg=max(abs(np.degrees(increments)))/mode,
                magnetic_end_mT=abs(db[-1]),magnetic_peak_mT=max(abs(db)),
                magnetic_unforced_end_mT=abs(bz[-1]))
    return report,row_arrays


def analyze_modes():
    rows=[]
    compare=[]
    for mode in [1,2]:
        full=response(mode,"")
        if not full:
            continue
        rows.append(full[0])
        for suffix in ["_half","_fine","_s31","_s53"]:
            test=response(mode,suffix)
            if not test:
                continue
            rows.append(test[0])
            a,b=full[1],test[1]
            n=len(b["time_ns"])
            if not np.allclose(a["time_ns"][:n],b["time_ns"]):
                raise ValueError("time grid mismatch")
            base=a["relative_re"][:n]+1j*a["relative_im"][:n]
            other=b["relative_re"]+1j*b["relative_im"]
            angle_diff=np.angle(other*base.conj())/mode
            compare.append(dict(pair=test[0]["pair"],stop_ns=round(b["time_ns"][-1]),
                         relative_complex_L2=norm(other-base)/norm(base),
                         peak_response_difference=max(abs(other-base)),
                         largest_axis_difference_deg=max(abs(np.degrees(angle_diff))),
                         ratio_ref_end=abs(base[-1]),ratio_test_end=abs(other[-1])))
    if rows:
        table(OUT/"responses.csv",rows)
    if compare:
        table(OUT/"comparison.csv",compare)


if __name__=="__main__":
    baseline()
    analyze_modes()

