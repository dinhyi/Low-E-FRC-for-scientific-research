"""Compare reduced diagnostics by physical time. Read only, CSV on stdout."""
from pathlib import Path
import csv
import json
import sys
import numpy as np

sys.path.insert(0, str(Path.cwd() / "v1"))
from hill import Q, MU


def read(folder, name):
    f = folder / (name + ".txt")
    return np.loadtxt(f if f.is_file() else folder/"diags/reducedfiles"/f.name, ndmin=2)


def summarize(path):
    cfg = json.loads((path/"parameters.json").read_text())
    steps = cfg["steps"]
    dt = cfg["dt_s"]
    if cfg["cells"] != 160 or cfg["substeps"] != 8 or not np.isclose(dt*steps,1.6e-6,atol=1.e-16):
        raise ValueError("Expected the 1.60 us V5 pair")
    extrema = read(path, "extrema")
    ke = read(path, "energy")
    count = read(path, "count")
    for series, stride in ((extrema,1), (ke,cfg["every"]), (count,1)):
        np.testing.assert_array_equal(series[:,0],np.arange(0,steps+1,stride))
        np.testing.assert_allclose(series[:,1],series[:,0]*dt,atol=1.e-17,rtol=1.e-10)
        if not np.isfinite(series).all():
            raise ValueError("Nonfinite diagnostic")
    np.testing.assert_array_equal(count[:,2],np.full(steps+1,262144000))
    np.testing.assert_allclose(ke[:,1]*1.e9,np.arange(0,1601,20),atol=1.e-6)
    time = np.round(extrema[:,1]*1.e9, 5)
    emax = extrema[:,5]
    bmax = extrema[:,9]
    h = 3*(dt/8)*bmax/(MU*Q*1.e20*cfg["dx_m"]**2)
    def first(events):
        return time[events][0] if np.any(events) else ""
    record = dict(job=cfg["job"],dt_ns=dt*1.e9,E_max_Vm=emax.max(),E_peak_ns=time[emax.argmax()],
                  E_over_500k_ns=first(emax>5.e5), E_over_1M_ns=first(emax>1.e6),
                  B_max_T=bmax.max(), B_peak_ns=time[bmax.argmax()],
                  H_floor_max=h.max(),H_floor_over_025_ns=first(h>.25),
                  H_floor_over_025_count=int((h>.25).sum()),
                  KE_min_ns=round(ke[ke[:,2].argmin(),1]*1.e9,5),
                  KE_pct=100*(ke[-1,2]/ke[0,2]-1),
                  first_sample_below_floor_ns="", min_ni_m3="")
    if "rho_interval" in cfg:
        samples = read(path,"rho_bounds")
        np.testing.assert_array_equal(samples[:,0],np.arange(0,steps+1,cfg["rho_interval"]))
        low = samples[samples[:,3]/Q < 1.e20]
        record["min_ni_m3"] = samples[:,3].min()/Q
        if len(low):
            record["first_sample_below_floor_ns"] = round(low[0,1]*1.e9,5)
    for ns in (1200,1400,1600):
        idx, = np.flatnonzero(time == ns)
        record[f"E_{ns}_Vm"] = emax[idx]
        record[f"B_{ns}_T"] = bmax[idx]
        record[f"H_floor_{ns}"] = h[idx]
        record[f"KE_{ns}_pct"] = 100*(ke[ns//20,2]/ke[0,2]-1)
    return record


if __name__ == "__main__":
    for i, name in enumerate(sys.argv[1:]):
        row = summarize(Path(name))
        if i == 0:
            writer = csv.DictWriter(sys.stdout, list(row),lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
