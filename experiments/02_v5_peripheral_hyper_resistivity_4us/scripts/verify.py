"""Offline consistency checks. This script only reads the archived tables."""
import json
import re
from compare import EXP, OUT, PATHS, TIMES, METRICS, rows, load, np

radial = rows(OUT/"radial.csv")
assert len(radial)==90
jobs = rows(OUT/"jobs.csv")
assert [r['JobID'] for r in jobs]==['1447582','1448410','1448411']
sensitivity=rows(OUT/"sensitivity.csv")
assert len(sensitivity)==len(METRICS)*4
tables = [load(path) for path in PATHS]
for r in sensitivity:
    a,b=[d[int(r["time_ns"])][r["quantity"]] for d in tables[1:]]
    np.testing.assert_allclose(float(r["relative_pct"]),100*abs(a-b)/np.mean([abs(a),abs(b)]))
assert sum(float(r["relative_pct"])>=10 for r in sensitivity)==16
for job,path,tab,summary in zip(jobs,PATHS,tables,rows(OUT/"comparison.csv"),strict=True):
    assert job["State"]=="COMPLETED" and job["ExitCode"]=="0:0"
    c=json.loads((path/"parameters.json").read_text())
    assert c["job"]==job["JobID"]==summary["job"]
    assert (c["particles"], c["initial_from_job"], c["dt_s"], c["substeps"])==(262144000,"1438721",5e-10,8)
    full=[row for i in (0,4001) for row in rows(path/f"extrema_{i}.csv")]
    assert [int(a["step"]) for a in full]==list(range(8001))
    assert sum(float(a["E"])>5e5 for a in full)==int(summary["over_steps"])
    np.testing.assert_allclose(max(float(a["E"]) for a in full)/1e6,float(summary["max_E_MVm"]))
    assert len(rows(path/"lines.csv"))==128*len(tab)
    for t in TIMES:
        rs=[r for r in radial if r["job"]==job["JobID"] and int(r["time_ns"])==t]
        assert len(rs)==6 and sum(int(a["cells"]) for a in rs)==160**3
        for name,key in [("hot","hot"),("low","below")]:
            assert sum(int(a[name]) for a in rs)==tab[t][key]
        np.testing.assert_allclose(max(float(a["Emax_Vm"]) for a in rs),tab[t]["E_max"])
        np.testing.assert_allclose(min(float(a["nmin_m3"]) for a in rs),tab[t]["min_n"])
        layers=[a for a in rows(path/"layers.csv") if int(a["time_ns"])==t]
        assert len(layers)==4 and sum(int(a["both_10mm"]) for a in layers)==tab[t]["both_10mm"]
    assert int(summary["ready"])==0
for link in re.findall(r"\]\(([^)]+)\)", (EXP/"README.md").read_text(encoding="utf8")):
    assert (EXP/link).exists(),link
assert len(list((EXP/"fig").glob("*.png")))==7
print("PASS: three jobs, 24003 step records, 90 radial bins, 36 sensitivity checks, four layers, report links and figures.")
