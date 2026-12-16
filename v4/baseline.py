"""Report a reusable static FRC reference directly from existing snapshots, without starting WarpX."""
import argparse
import numpy as np

from cases4 import OUT
from extensions import plan
from data import read, raw_frame, KEY_NS, directory, write_csv
from compare4 import rows
from compare import field_lines
from diagnose import geometry
from hill import Q

BASELINES = ("hill80","hill96_1600","hill112","smooth112")


def measure(name):
    trial = plan()[name]
    folder = directory(trial)
    elapsed = read(folder/"execution.json")
    params = read(folder/"parameters.json")
    n = trial.cells
    dx = params["dx_m"]
    reference = params["model"]
    if (trial.method!="matched" or trial.seed!=17 or params["ppc"]!=64 or
            trial.dt_ns!=1. or trial.sub!=4 or elapsed["returncode"]):
        raise ValueError("Mismatched reference setup")
    history = rows(OUT/name/"history.csv")
    weight0 = read(folder/"loading.json")["weight"]
    axis = (np.arange(n)+.5)*dx-.8
    sphere = sum(v*v for v in np.ix_(axis,axis,axis))<reference["radius"]**2
    details = []
    for ns in KEY_NS:
        s,f = raw_frame(trial,ns,folder,["Bx","By","Bz","rho","T_proton"])
        n_i = f["rho"]/Q
        if abs(n_i.sum()*dx**3/weight0-1)>1.e-9:
            raise ValueError("Ion weight mismatch")
        values = geometry(f["Bz"],s,reference["radius"])
        lines = field_lines([f[k] for k in ("Bx","By","Bz")],s,reference["radius"])
        row = history[ns//20]
        np.testing.assert_allclose(values["midplane_reversed_flux_mWb"],float(row["flux_mWb"]),
                                   rtol=1.e-9,atol=1.e-10)
        inside = n_i[sphere]
        if ns==0:
            initial = inside.sum()
        numbers = {k:float(row[k]) for k in ("flux_mWb","flux_change_pct","elongation","B50_pct",
                    "N50_pct","B_raw_pct","N_raw_pct","B1_pct","B2_pct","B3_pct","B4_pct",
                    "N4_pct","tilt_deg","ellipse_pct")}
        details.append(dict(case=name,time_ns=ns,cells=n,ppc=64,particles=n**3*64,
            dx_mm=dx*1.e3,threads=int(elapsed["threads"]),solver_minutes=elapsed["seconds"]/60.,
            **numbers,rs_m=values["midplane_zero_radius_m"],length_m=values["axis_null_distance_m"],
            Bz_center_T=values["center_Bz_T"],peak_n_m3=inside.max(),
            reference_sphere_ion_change_pct=100*(inside.sum()/initial-1),
            reference_sphere_mean_Ti_eV=np.average(f["T_proton"][sphere],weights=inside),**lines))
    return details


def table():
    results = []
    for name in BASELINES:
        entries = measure(name)
        end = entries[-1]
        print(name,"B4 (%) / B (%) / N (%) / returned / median (mm) / p90 (mm)",
              *(round(end[k],5) for k in ("B4_pct","B50_pct","N50_pct","both","median_mm","p90_mm")),flush=True)
        results.extend(entries)
    write_csv(OUT/"baselines.csv",results)


def show(name):
    # Summaries are versioned. No solver or raw field files needed for this lookup.
    selected = [r for r in rows(OUT/"baselines.csv") if r["case"]==name]
    if len(selected)!=len(KEY_NS):
        raise ValueError(name)
    row = selected[0]
    print(f'{name}  {row["cells"]}³ 网格  每格 {row["ppc"]} 个宏粒子  共 {int(row["particles"]):,} 个')
    print(f'读取原有结果，本次不运行模拟。原计算用 {row["threads"]} 个 CPU 线程，耗时 {float(row["solver_minutes"]):.1f} 分钟。')
    print("时间(µs)  磁场(%)  密度(%)   磁场n=4(%)   磁通(mWb)  倾角(°)   双向绕行   中位偏移(mm)")
    for r in selected:
        print(f'{int(r["time_ns"])/1000:7.2f}  {float(r["B50_pct"]):6.3f}  {float(r["N50_pct"]):6.3f}  '
              f'{float(r["B4_pct"]):9.3f}   {float(r["flux_mWb"]):9.4f}  {float(r["tilt_deg"]):10.4f}   '
              f'{r["both"]}/{r["starts"]}     {float(r["median_mm"]):7.3f}')
    print("磁场与密度变化均按 5 cm 平滑，以本组初态为参照。磁通取中平面反向磁通。")
    print("磁力线使用原始三维场，沿两个方向各绕行一圈，取较大偏移。")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("name",nargs="?",choices=BASELINES,default="hill80")
    cli.add_argument("--refresh",action="store_true",help="Read the 5 saved full-domain frames per case")
    args = cli.parse_args()
    if args.refresh:
        table()
    show(args.name)
