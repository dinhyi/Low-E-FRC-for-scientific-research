"""Unforced Hill baseline. Read actual WarpX outputs; all shape measures are proxies."""
import argparse
import csv
import json
import hashlib
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.ndimage import map_coordinates

from hill import Hill, Q, MU
from plotfile import read_plot


def crossing(x, f, expected):
    # Require an outward sign change near the original separatrix.
    indices = np.flatnonzero((f[:-1] < 0) & (f[1:] >= 0))
    indices = [j for j in indices if abs(x[j] - expected) < expected*0.4]
    if len(indices) != 1:
        return None
    j = indices[0]
    return float(x[j] - f[j]*(x[j+1]-x[j])/(f[j+1]-f[j]))


def geometry(bz, axis, radius):
    # Integrate the azimuthal mean at z=0; trace neither a field line nor a moving 3D surface.
    step = axis[1]-axis[0]
    s = np.linspace(0, 1.45*radius, 241)
    theta = 2*np.pi*np.arange(128)/128
    x, y = s[:,None]*np.cos(theta), s[:,None]*np.sin(theta)
    def sample(x, y, z):
        points = (np.array(np.broadcast_arrays(x,y,z))-axis[0])/step
        return map_coordinates(bz, points, order=1, mode="nearest")
    bmid = sample(x, y, 0).mean(axis=1)
    flux = 2*np.pi*cumulative_trapezoid(s*bmid, s, initial=0)
    rs = crossing(s, flux, radius)
    zp = crossing(s, sample(0,0,s), radius)
    zm = crossing(s, sample(0,0,-s), radius)
    length = zp+zm if zp and zm else None
    return dict(midplane_reversed_flux_mWb=float(-1000*flux.min()),
                midplane_zero_radius_m=rs, axis_null_distance_m=length,
                apparent_elongation=length/(2*rs) if length and rs else None,
                center_Bz_T=float(bmid[0]))


def shape(n, xyz, m):
    # Retain signed deviations from the background to avoid rectifying noise.
    x,y,z = np.ix_(*xyz)
    mask = x*x+y*y+z*z < (1.1*m.radius)**2
    w = (n[mask]-m.bg)
    pos = np.stack([v[mask] for v in np.broadcast_arrays(x,y,z)])
    center = (pos @ w)/w.sum()
    pos -= center[:,None]
    cov = (pos*w) @ pos.T / w.sum()
    vals, vecs = np.linalg.eigh(cov)
    nx,ny,nz = vecs[:,0]
    tilt = np.degrees(np.arctan2(np.hypot(nx,ny),abs(nz)))
    # Odd in z, first azimuthal harmonic. A pure translation cancels via recentering.
    odd1 = 2*(cov[0,2]+1j*cov[1,2])/np.trace(cov)
    q2 = (cov[0,0]-cov[1,1]+2j*cov[0,1])/(cov[0,0]+cov[1,1])
    return dict(centroid_x_mm=1000*center[0],centroid_y_mm=1000*center[1],
                centroid_z_mm=1000*center[2], axis_gap_m2=vals[1]-vals[0],
                density_tilt_deg=tilt, odd_n1_real=odd1.real, odd_n1_imag=odd1.imag,
                odd_n1_abs=abs(odd1), n2_real=q2.real, n2_imag=q2.imag, n2_abs=abs(q2))


def initial_balance(f, xyz, m, expected=None):
    # Independent check of all 6 cell-averaged Yee fields via A and electrostatic potential.
    d = xyz[0][1]-xyz[0][0]
    h = d/2
    coords = np.ix_(*xyz)
    def offset(point, i, delta):
        return tuple(v+delta if j==i else v for j,v in enumerate(point))
    def A(point, j):
        x,y,z = point
        if j == 2:
            return 0.
        return (-y,x)[j]*m.potential_factor(np.hypot(x,y),z)
    def phi(point):
        x,y,z = point
        return -m.ti*np.log(m.density(np.hypot(x,y),z)/m.bg)
    def analytic_b(point,i):
        j,k = (i+1)%3,(i+2)%3
        return (A(offset(point,j,h),k)-A(offset(point,j,-h),k)
                -A(offset(point,k,h),j)+A(offset(point,k,-h),j))/d
    err_b, err_e = [], []
    for i,v in enumerate("xyz"):
        b = sum(analytic_b(offset(coords,i,s*h),i) for s in (-1,1))/2
        e = 0.
        for t in (-h,h):
            for u in (-h,h):
                p = offset(offset(coords,(i+1)%3,t),(i+2)%3,u)
                e += (phi(offset(p,i,-h))-phi(offset(p,i,h)))/(4*d)
        if expected is not None:
            e=expected["E"+v]
        err_b.append(float(abs(b-f["B"+v]).max()))
        err_e.append(float(abs(e-f["E"+v]).max()))
    if max(err_b)>1e-9 or max(err_e)>1e-4:
        raise ValueError(f"Startup fields disagree with Yee average: {err_b}, {err_e}")
    # L2 diagnostic from exported cell data, not the solver's native staggered residual.
    B = [f[k] for k in ("Bx","By","Bz")]
    p = (m.ti+m.te)*f["rho"]
    gp = np.stack(np.gradient(p,d),axis=-1)
    J = []
    for i in range(3):
        j,k = (i+1)%3,(i+2)%3
        J.append((np.gradient(B[k],d,axis=j)-np.gradient(B[j],d,axis=k))/MU)
    residual = np.cross(np.stack(J,axis=-1),np.stack(B,axis=-1))-gp
    R = np.sqrt(sum(v*v for v in coords))
    def relative(mask):
        return float(np.linalg.norm(residual[mask])/np.linalg.norm(gp[mask]))
    return dict(max_B_yee_error_T=max(err_b), max_E_yee_error_Vm=max(err_e),
                relative_force_L2_inner=relative(R<m.radius-2*d),
                relative_force_L2_interface=relative(abs(R-m.radius)<=2*d),
                relative_force_L2_sphere=relative(R<m.radius))


def diagnose(path):
    path = Path(path)
    cfg = json.loads((path/"parameters.json").read_text())
    if cfg["inputs_sha256"] != hashlib.sha256((path/"inputs").read_bytes()).hexdigest():
        raise ValueError("input hash mismatch")
    m = Hill(**{key:cfg["model"][key] for key in Hill.__dataclass_fields__})
    data = {}
    for name in ["energy","count","extrema"]:
        arr = np.loadtxt(path/"diags"/"reducedfiles"/(name+".txt"), ndmin=2)
        stride=cfg["every"] if len(arr)<cfg["steps"]+1 else 1
        if not (np.isfinite(arr).all() and np.array_equal(arr[:,0],np.arange(0,cfg["steps"]+1,stride))):
            raise ValueError(f"Missing or non-finite steps in {name}")
        data[name]={int(r[0]):r for r in arr} if name=="energy" else arr
    rows = []
    for frame in sorted((path/"fields").glob("step*")):
        step,t,xyz,f = read_plot(frame,"rho Bx By Bz Ex Ey Ez divB T_proton".split())
        if (not np.isclose(t,step*cfg["dt_s"],rtol=1e-9,atol=1e-18) or
                not all(np.allclose(x,xyz[0]) for x in xyz) or len(xyz[0])!=cfg["cells"]):
            raise ValueError(f"Wrong grid or time: {frame}")
        x,y,z = np.ix_(*xyz)
        inside = x*x+y*y+z*z < m.radius**2
        n = f["rho"]/Q
        if step == 0:
            expected=None
            if "case" in cfg:
                from experiment import Case,make_density
                from lattice import lattice,cell_fields
                from balance_scan import average,_deposit
                c=Case(**cfg["case"])
                profile=make_density(c)
                expected=cell_fields(lattice(m,c,profile))
                ref=_deposit(profile,2)
                for dim in range(3):
                    ref=average(ref,dim,1)
                if not np.allclose(n,ref,rtol=1e-10):
                    raise ValueError("Deposited charge disagrees with independent reconstruction")
            checks = initial_balance(f,xyz,m,expected)
            n_init = n.copy()
            B_init = [f[k] for k in ("Bx","By","Bz")]
        weight = data["count"][np.searchsorted(data["count"][:,0],step),4]
        diff = sum(((f[k]-b)[inside]**2).sum() for k,b in zip(("Bx","By","Bz"), B_init))
        rows.append(dict(step=step,time_ns=1e9*t,**geometry(f["Bz"],xyz[0],m.radius),
                    **shape(n,xyz,m), peak_in_initial_sphere_m3=float(n[inside].max()),
                    mean_in_initial_sphere_m3=float(n[inside].mean()),
                    ion_T_cell_weighted_eV=float(np.average(f["T_proton"][inside],weights=n[inside])),
                    global_kinetic_equivalent_eV=data["energy"][step][2]*2/(3*Q*weight),
                    total_proton_weight=weight, min_density_m3=n.min(),
                    max_divB_Tpm=abs(f["divB"]).max(),
                    B_relative_RMS_change=np.sqrt(diff/sum((b[inside]**2).sum() for b in B_init)),
                    n_relative_RMS_change=np.linalg.norm((n-n_init)[inside])/np.linalg.norm(n_init[inside])))
    if [r["step"] for r in rows] != list(range(0,cfg["steps"]+1,cfg["every"])):
        raise ValueError("Wrong output cadence or incomplete run")
    def drift(field):
        return 100*(rows[-1][field]/rows[0][field]-1)
    checks.update(flux_change_pct=drift("midplane_reversed_flux_mWb"),
                  kinetic_change_pct=drift("global_kinetic_equivalent_eV"),
                  peak_mag_T=data["extrema"][:,-1].max(),
                  max_weight_relative_drift=abs(data["count"][:,4]/data["count"][0,4]-1).max(),
                  max_divB_Tpm=max(r["max_divB_Tpm"] for r in rows),
                  min_density_m3=min(r["min_density_m3"] for r in rows),
                  peak_tilt_deg=max(r["density_tilt_deg"] for r in rows),
                  peak_abs_n2=max(r["n2_abs"] for r in rows))
    with (path/"metrics.csv").open("w", newline="") as file:
        writer=csv.DictWriter(file,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    (path/"checks.json").write_text(json.dumps(checks,indent=2,allow_nan=False)+"\n")
    print(path.name, json.dumps(checks,indent=2))
    return rows


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs",nargs="+",type=Path)
    for path in parser.parse_args().runs:
        diagnose(path)

