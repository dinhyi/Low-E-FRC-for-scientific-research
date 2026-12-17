"""Offline cross-checks using just the committed files, from any working directory."""
from compare import EXP, OUT, PATHS, TIMES, rows, load
import json
import re
import numpy as np
from scipy.constants import elementary_charge

def check():
    p=PATHS[-1]
    def doc(name):
        return json.loads((p/name).read_text(encoding="utf8"))
    a,b=[(q/"inputs").read_text() for q in PATHS[1:]]
    assert a.replace("algo.particle_shape = 1","algo.particle_shape = 2")==b and a!=b
    assert doc("parameters.json")["control_job"]=="1448411"
    checks=[doc(f+"verified.json") for f in ("zero_","")]
    assert [a["job"] for a in checks]==["1449640","1449658"]
    for obj in checks:
        assert obj["passed"] and len(obj["blocks"])==8
        assert obj["vs_target"]["points"]==160**3 and obj["vs_target"]["max_relative"]<2e-13
        assert obj["vs_target"]["relative_l2"]<1e-14
    assert checks[0]["blocks"]==checks[1]["blocks"]==doc("validation.json")["blocks"]
    assert doc("timing.json")["accepted_substeps"]==64000 and doc("timing.json")["rejected_substeps"]==0
    assert len(rows(p/"field_comparison.csv"))==90 and len(rows(p/"regions.csv"))==90
    assert len(rows(OUT/"checkpoints.csv"))==15
    for path,summary in zip(PATHS,rows(OUT/"comparison.csv"),strict=True):
        table=load(path)
        def read(key):
            files=[f"{key}_{s}.csv" for s in [0,4001]] if key in ["extrema","count"] else [key+".csv"]
            a=np.vstack([np.loadtxt(path/f,skiprows=1,delimiter=",") for f in files])
            assert np.isfinite(a).all()
            np.testing.assert_array_equal(a[:,0],np.arange(0,8001,dict(energy=40,rho_bounds=20).get(key,1)))
            return a
        extrema=read("extrema")
        assert (read("count")[:,2:4]==262144000).all()
        rho=read("rho_bounds")[:,3]/elementary_charge
        ke=read("energy")[:,2]
        np.testing.assert_allclose([rho.min(),extrema[:,5].max(),100*max(abs(ke/ke[0]-1))],
                                   [float(summary[k]) for k in ["n_min","E_peak","max_abs_kinetic_pct"]])
        for ns in TIMES:
            t=table[ns]
            np.testing.assert_allclose([t["E_max"],t["min_n"]],[extrema[2*ns,5],rho[ns//10]])
            lines=[r for r in rows(path/"lines.csv") if int(r["time_ns"])==ns]
            pairs={}
            for r in lines:
                pairs.setdefault((r["flux_level"],r["azimuth_deg"]),{})[r["direction"]]=float(r["distance_mm"] or "inf")
            assert len(pairs)==64 and all(set(v)=={"-1","1"} for v in pairs.values())
            worst=np.array([max(v.values()) for v in pairs.values()])
            assert sum(worst<=10)==t["both_10mm"] and sum(np.isfinite(worst))==t["both_crossed"]
            np.testing.assert_allclose(np.percentile(worst[np.isfinite(worst)],[50,90]),[t["median_mm"],t["p90_mm"]])
    for link in re.findall(r"\]\(([^)]+)\)",(EXP/"README.md").read_text(encoding="utf8")):
        assert (EXP/link).exists(),link
    print("PASS: input, 8 blocks, both charge checks, 24003 steps, common frames, radial counts and 1920 traces.")


if __name__=="__main__":
    check()
