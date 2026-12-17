"""Single-thread postprocessing from the deployed V5 root. No writes into fields."""
import argparse
import csv
from dataclasses import replace
from pathlib import Path
import json
import sys
import time
import numpy as np

ROOT = Path.cwd()
sys.path[:0] = [str(ROOT/"v5"), str(ROOT/"v1"), str(ROOT/"v5/time_step_A"), str(ROOT)]
from grid_report import v4
from data import region, raw_frame
from trace import trace
from axial_spectrum import spectrum

NAMES = ("Bx","By","Bz","rho","Ex","Ey","Ez","T_proton","divB")
TRIAL = replace(v4.TRIAL, name="hill160", cells=160, dt_ns=.5, sub=8, duration_ns=4000)


def write(out, name, rows):
    with (out/name).open("x", newline="") as f:
        writer = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


class Modes:
    """Same V5 grid_report.measure convention, with density n=1 and n=2 added."""
    def __init__(self, axis):
        self.part = region(160)
        self.axis = axis[self.part]
        self.space = v4.FieldSpace(self.axis)

    def sample(self, ns, fields):
        space = self.space
        values = np.stack([fields[k][(self.part,)*3] for k in NAMES[:4]])
        filt = v4.smooth(values, space.d, 50)
        b = space.magnetic(filt[:3])
        n = space.scalar(filt[3])[None,...]
        geo = v4.geometry(values[2], self.axis, .4)
        flux = geo["midplane_reversed_flux_mWb"]
        shape = v4.shape(values[3]/v4.Q, [self.axis]*3, v4.Hill())
        if ns == 0:
            self.b0, self.n0, self.start, self.flux0 = b, n, values, flux
            self.norm_b = space.samples.integral(b)
            self.norm_n = space.samples.integral(n)
        _, bm, bt = space.transform(b-self.b0, self.norm_b)
        _, nm, nt = space.transform(n-self.n0, self.norm_n)
        sphere = space.sphere
        diff = values-self.start
        row = dict(time_ns=ns, B50_pct=bt, N50_pct=nt,
                   B1_pct=bm[1], B2_pct=bm[2], B4_pct=bm[4],
                   N1_pct=nm[1], N2_pct=nm[2], N4_pct=nm[4],
                   flux_mWb=flux, flux_change_pct=100*(flux/self.flux0-1),
                   elongation=geo["apparent_elongation"], tilt_deg=shape["density_tilt_deg"],
                   ellipse_pct=100*shape["n2_abs"],
                   B_raw_pct=100*np.linalg.norm(diff[:3,sphere])/np.linalg.norm(self.start[:3,sphere]),
                   N_raw_pct=100*np.linalg.norm(diff[3,sphere])/np.linalg.norm(self.start[3,sphere]))
        if not np.all(np.isfinite(list(row.values()))):
            raise ValueError(row)
        return row


def shell(ns, axis, fields, b0):
    x,y,z = np.ix_(axis,axis,axis)
    radius = np.sqrt(x*x+y*y+z*z)
    layer = (radius >= .52) & (radius < .76)
    e = np.sqrt(sum(fields["E"+k]**2 for k in "xyz"))
    b = np.sqrt(sum(fields["B"+k]**2 for k in "xyz"))
    n = fields["rho"]/v4.Q
    low, hot = n < 1.e20, e > 5.e5
    r2 = axis[:,None]**2 + axis[None,:]**2
    ring = (r2 >= .60**2) & (r2 < .64**2)
    slab = abs(axis) < .24
    transverse = np.stack([fields[k][ring][:,slab] for k in ("Bx","By")])
    assert transverse.shape == (2,1588,48)
    full, high, share, peak = spectrum(transverse-b0) if ns else (0.,0.,None,None)
    record = dict(time_ns=ns, min_n=n.min(), R_nmin=radius.flat[n.argmin()],
                  R_Emax=radius.flat[e.argmax()], R_Bmax=radius.flat[b.argmax()],
                  E_max=e.max(), B_max=b.max(), E_core_max=e[radius<.4].max(),
                  E_shell_rms=np.sqrt(np.mean(e[layer]**2)),
                  below=low.sum(), below_shell=(low & layer).sum(),
                  hot=hot.sum(), hot_shell=(hot & layer).sum(), B_rms=full,
                  B_short_rms=high, B_short_pct=share, B_peak_cells=peak)
    return record, transverse


def returns(ns, axis, fields):
    b = [fields[k] for k in NAMES[:3]]
    coarse = trace(axis,b,.40,.004)
    fine = trace(axis,b,.40,.002)
    assert len(fine)==len(coarse)==128
    pairs, deltas = [], []
    changes = 0
    # Pair on flux surface and launch angle; never assume a meshgrid sign order.
    def key(row):
        return row["flux_level"], row["azimuth_deg"], -row["direction"]
    for table in (fine, coarse):
        table.sort(key=key)
        assert len(set(map(key, table))) == 128
    assert list(map(key, fine)) == list(map(key, coarse))
    for index in range(0,128,2):
        f, r = fine[index:index+2]
        assert f["direction"]==1 and r["direction"]==-1
        assert f["azimuth_deg"]==r["azimuth_deg"] and f["flux_level"]==r["flux_level"]
        for a,c in zip(fine[index:index+2],coarse[index:index+2]):
            changes += int(a["status"] != c["status"])
            if None not in (a["distance_mm"],c["distance_mm"]):
                deltas.append(abs(a["distance_mm"]-c["distance_mm"]))
        if None not in (f["distance_mm"],r["distance_mm"]):
            pairs.append(max(f["distance_mm"],r["distance_mm"]))
    rec = dict(time_ns=ns, seeds=64, both_crossed=len(pairs),
               both_10mm=sum(d<=10 for d in pairs), both_20mm=sum(d<=20 for d in pairs),
               median_mm=np.median(pairs) if pairs else None,
               p90_mm=np.percentile(pairs,90) if pairs else None,
               max_delta_mm=max(deltas,default=None), classification_changes=changes)
    for sign,key in [(1,"forward"),(-1,"reverse")]:
        dist = [v["distance_mm"] for v in fine if v["direction"]==sign and v["distance_mm"] is not None]
        rec[key+"_crossed"] = len(dist)
        rec[key+"_10mm"] = sum(d<=10 for d in dist)
        rec[key+"_median_mm"] = np.median(dist) if dist else None
        rec[key+"_p90_mm"] = np.percentile(dist,90) if dist else None
    return rec,[dict(time_ns=ns,**f,coarse_mm=c["distance_mm"],coarse_status=c["status"]) for f,c in zip(fine,coarse)]


def regional(ns,axis,data,ref,label):
    """Unsmoothed vector-field differences at the exact same cells."""
    x,y,z=np.ix_(axis,axis,axis)
    R2=x*x+y*y+z*z
    for region_name,mask in [('core',R2<.4**2),('buffer',(R2>=.4**2)&(R2<=.5**2)),
                             ('outer_shell',(R2>=.52**2)&(R2<.76**2))]:
        for fields in [('Bx','By','Bz'),('rho',),('Ex','Ey','Ez')]:
            ss=den=0.
            for k in fields:
                v=ref[k][mask]
                ss+=np.sum((data[k][mask]-v)**2)
                den+=np.sum(v*v)
            yield dict(time_ns=ns,reference=label,region=region_name,
                       field=fields[0] if len(fields)==1 else fields[0][0],
                       rms_difference=np.sqrt(ss/mask.sum()),
                       relative_l2=np.sqrt(ss/den) if den else None)


def main(folder, out, through):
    cfg = json.loads((folder/"parameters.json").read_text())
    assert cfg["snapshot_steps"] == [0,3200,4800,6400,8000]
    assert cfg["dt_s"]==5.e-10 and cfg["reference_job"]=="1438969"
    start = time.monotonic()
    out.mkdir(exist_ok=False)
    grid, layer, circuits, lines, comparisons = [], [], [], [], []
    regions = []
    b0 = None
    for step in cfg["snapshot_steps"]:
        ns = step//2
        if ns>through:
            break
        axis, data = raw_frame(TRIAL, ns, folder, NAMES)
        if ns==0:
            modes = Modes(axis)
        grid.append(modes.sample(ns,data))
        stats, bxby = shell(ns,axis,data,b0)
        if ns==0:
            b0 = bxby
        layer.append(stats)
        r, detail = returns(ns,axis,data)
        circuits.append(r)
        lines.extend(detail)
        parent = ROOT/"experiments/01_v5_baseline_4us/runs/job-1447582"
        if (parent/"fields"/f"step{step:06d}"/"Header").exists():
            _, ref = raw_frame(TRIAL, ns, parent, NAMES)
            for name in NAMES:
                diff = data[name]-ref[name]
                comparisons.append(dict(time_ns=ns,component=name,
                    max_abs=np.max(abs(diff)),relative_l2=np.linalg.norm(diff)/max(1.e-30,np.linalg.norm(ref[name]))))
            regions.extend(regional(ns,axis,data,ref,"1447582"))
            del ref
        else:
            raise FileNotFoundError(parent)
        if cfg["group"]=="eta1e-9":
            job=(folder.parents[1]/"eta3e-10.id").read_text().split(";")[0].strip()
            other=folder.parent/("job-"+job)
            assert (other/"execution.json").exists()
            _, ref=raw_frame(TRIAL,ns,other,NAMES)
            regions.extend(regional(ns,axis,data,ref,job))
            del ref
        del data
        print(ns, round(time.monotonic()-start,2), "s", "both",r["both_crossed"],"p90",r["p90_mm"], flush=True)
    for name, rows in [("regions",regions),("grid",grid),("shell",layer),("returns",circuits),("lines",lines),("field_comparison",comparisons)]:
        if rows:
            write(out,name+".csv",rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder",type=Path)
    parser.add_argument("out",type=Path)
    parser.add_argument("--through",type=int,default=4000,help="last physical time in ns")
    args=parser.parse_args()
    main(args.folder,args.out,args.through)
