"""Azimuthal power of the signed three-dimensional density response (no image filtering)."""
from pathlib import Path
import numpy as np
from scipy.ndimage import map_coordinates
from hill import Q
from plotfile import read_plot
from study_analysis import OUT, RUNS, table, info


def fractions(tag, suffix, per_cell=2, angles=96):
    mode = 1 if tag=="tilt" else 2
    names=[tag+s+suffix for s in ("_p","_m")]
    if not all((RUNS/name/"lines.json").exists() for name in names):
        return []
    cfg,arr,*_=info(names[0])
    dx=cfg["dx_m"]
    h=dx/per_cell
    nr=round(.44/h)
    r=(np.arange(nr)+.5)*h
    z=(np.arange(2*nr)+.5-nr)*h
    rr,zz=np.meshgrid(r,z)
    phi=np.arange(angles)*2*np.pi/angles
    xyz=np.array(np.broadcast_arrays(rr[:,:,None]*np.cos(phi),rr[:,:,None]*np.sin(phi),zz[:,:,None]))
    coords=(xyz+cfg["model"]["half_box"])/dx-.5
    weight=np.where(np.hypot(rr,zz)<.44,rr,0)
    rows=[]
    for row in arr:
        if round(row["time_ns"])%200:
            continue
        diff=[]
        for name in names:
            _,_,_,a=read_plot(RUNS/name/"fields"/f"step{int(row['step']):06d}",["rho"])
            diff.append(a["rho"])
        values=map_coordinates((diff[0]-diff[1])/(2*Q),coords,order=1)
        power=np.mean(values**2,axis=-1)
        total=(power*weight).sum()
        a=np.mean(values*np.exp(1j*mode*phi),axis=2)
        wanted=(a+(-1)**mode*a[::-1])/2
        coherent=np.sum(2*np.abs(wanted)**2*weight)
        other_parity=np.sum(2*np.abs(a-wanted)**2*weight)
        if not 0<=coherent<=total*(1+1e-10):
            raise ValueError("Invalid Fourier normalization")
        rows.append(dict(pair=tag+suffix,time_ns=round(row["time_ns"]),
                         signed_density_RMS_m3=np.sqrt(total/weight.sum()),
                         harmonic_RMS_m3=np.sqrt(coherent/weight.sum()),
                         fraction_pct=100*coherent/total,opposite_parity_pct=100*other_parity/total))
    return rows


if __name__=="__main__":
    rows=[]
    fine=[]
    for tag in ["tilt","ellipse"]:
        for s in ["","_fine","_half","_s31","_s53"]:
            rows.extend(fractions(tag,s))
            if s in ("","_s53"):
                fine.extend(fractions(tag,s,per_cell=4,angles=192))
    table(OUT/"harmonics.csv",rows)
    table(OUT/"harmonics_finer_quadrature.csv",fine)

