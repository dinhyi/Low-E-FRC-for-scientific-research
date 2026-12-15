"""Log incidental n=1 and n=2 density moments without applying either mode."""
import numpy as np
from cases4 import OUT,plan
from data import KEY_NS,read,raw_frame,directory,coordinates,region,write_csv
from compare4 import rows
from diagnose import shape
from hill import Hill,Q


def density(t,ns):
    if t.factor=="v3" or ns in KEY_NS:
        a,fields = raw_frame(t,ns,directory(t),["rho"])
        part = region(t.cells)
        return a[part],fields["rho"][part,part,part]/Q
    path = directory(t)/"cubes"/f"{ns:04d}.npy"
    f = np.load(path,allow_pickle=False,mmap_mode="r")
    return coordinates(t)[region(t.cells)],f[3]/Q


def moments(t):
    # shape() needs only the common background density and 0.4 m reference radius.
    model = Hill()
    history = rows(OUT/t.name/"history.csv")
    data = []
    for record in history:
        ns = int(record["time_ns"])
        axis,n = density(t,ns)
        s = shape(n,[axis]*3,model)
        np.testing.assert_allclose([s["density_tilt_deg"],100*s["odd_n1_abs"],100*s["n2_abs"]],
            [float(record[k]) for k in ("tilt_deg","odd1_pct","ellipse_pct")],atol=2.e-10,rtol=1.e-8)
        # Store the oriented quadrupole itself, without unwrapping its noisy phase.
        data.append(dict(case=t.name,time_ns=ns,**s,
            B1_pct=float(record["B1_pct"]),B2_pct=float(record["B2_pct"])))
    return data


def main():
    data = []
    for t in plan().values():
        # Limit the auxiliary record to unforced grid and random-seed controls.
        if t.factor not in ("v3","grid","seed") or not (OUT/t.name/"modes.npz").exists():
            continue
        local = moments(t)
        if len(local)!=81 or min(r["axis_gap_m2"] for r in local)<=0:
            raise ArithmeticError(t)
        data.extend(local)
        print(t.name,"max tilt (deg), n2 moment (%)",round(max(r["density_tilt_deg"] for r in local),5),
                         round(100*max(r["n2_abs"] for r in local),5),flush=True)
    write_csv(OUT/"natural_moments.csv",data)


if __name__=="__main__":
    main()
