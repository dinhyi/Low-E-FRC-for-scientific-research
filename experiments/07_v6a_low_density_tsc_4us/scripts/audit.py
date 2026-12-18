"""Cross-check the two runs and derive growth, integrated amplitudes and return counts."""
from pathlib import Path
import json
import numpy as np
import pandas as pd

E=Path(__file__).resolve().parents[1]
D=E/"results"
A=E.parent/"03_v5_tsc_4us/results/tsc"
H=E.parent/"04_v6a_body_diagonal_tsc_4us/results"
ts=[0,1600,2400,3200,4000]
Q=1.602176634e-19
def get(f):return json.loads(f.read_text())
def close(a,b,rtol=2e-10,atol=2e-12):np.testing.assert_allclose(a,b,rtol=rtol,atol=atol)
def save(key,rows):
    pd.DataFrame(rows).to_csv(D/(key+'.csv'),index=False,lineterminator="\n")

def gauge(root,tag):
    def cat(k):
        return pd.concat([pd.read_csv(root/(k+suffix+'.csv')) for suffix in ('_0','_4001')],ignore_index=True)
    f=cat("extrema")
    counts=cat("count")
    ke=pd.read_csv(root/"energy.csv")
    rho=pd.read_csv(root/"rho_bounds.csv")
    for df,stride in [(f,1),(counts,1),(ke,40),(rho,20)]:
        close(df.step,np.arange(0,8001,stride),0,0)
        close(df.time_s,df.step*5e-10,1.e-9,1.e-18)
        assert np.isfinite(df.to_numpy()).all()
    assert (counts.macro_total==262144000).all()
    close(counts.weight,counts.weight[0],1.e-9)
    cfg=get(root/"parameters.json")
    model=cfg["model"]
    floor=model["n_bg_m3"]/2
    nmin=rho.rho_min/Q
    e=f.E.to_numpy()
    return dict(case=tag,job=cfg["job"],S_star=model["radius"]/model["ion_skin_depth_peak_m"],
         di_mm=1e3*model["ion_skin_depth_peak_m"],rho_i_mm=1e3*model["thermal_gyroradius_at_center_m"],
         hall=cfg["hall_estimate"],gyro=cfg["gyro_estimate"],
         E_MVm=e.max()/1e6,E_peak_ns=f.time_s.iloc[e.argmax()]*1e9,hot_steps=int((e>5e5).sum()),
         max_B_T=f.B.max(),nmin_m3=nmin.min(),below_samples=int((nmin<floor).sum()),
         KE_pct=100*(ke.kinetic_J.iloc[-1]/ke.kinetic_J[0]-1),weight_error=abs(counts.weight/counts.weight[0]-1).max(),
         weight0=counts.weight[0],B0=f.B[0],E0=e[0],KE0=ke.kinetic_J[0],nmin0=nmin[0])

def check():
    before=(A/"inputs").read_text()
    expected=before.replace("n0_ref = 2e+21","n0_ref = 5e+20").replace("n_floor = 1e+20","n_floor = 2.5e+19")
    assert expected==(D/"inputs").read_text() and expected!=before
    verify=get(D/"verified.json")
    zero=get(D/"zero_verified.json")
    assert zero["passed"] and verify["passed"] and verify["blocks"]==zero["blocks"] and len(verify["blocks"])==8
    assert zero["binary_stat"]==verify["binary_stat"]==get(A/"verified.json")["binary_stat"]
    assert get(D/"execution.json")["frames"]==5 and get(D/"timing.json")["rejected_substeps"]==0
    for key in ("particles","kinetic_eV","m4","m6","speed_over_3sigma_pct","speed_over_4sigma_pct"):
        close(get(D/"loading.json")[key],get(A/"loading.json")[key])
    g=[gauge(A,"ref"),gauge(D,"low")]
    for k,r in dict(B0=.5,E0=1,weight0=.25,KE0=.25,nmin0=.25,S_star=.5,hall=2,gyro=.5).items():
        close(g[1][k]/g[0][k],r)
    save("stability",g)
    h=pd.read_csv(D/"history.csv")
    m=pd.read_csv(D/"modes.csv")
    l=pd.read_csv(D/"lines.csv")
    ov=pd.read_csv(D/"overlap.csv")
    growth=pd.read_csv(D/"growth.csv")
    ref=pd.read_csv(H/"z_modes.csv").query("method=='Cubic'")
    old=pd.read_csv(H/"z_returns.csv")
    close(h[h.case=="ref"].both_10mm,old.both_10mm)
    assert len(h)==10 and len(m)==20 and len(l)==1280
    layer=[]; details=[]; evolution=[]; slopes=[]
    sens=pd.concat([pd.read_csv(D/(x+"_spectrum_4000.csv")) for x in ["ref","low"]],ignore_index=True)
    assert len(sens)==60
    with np.load(D/"coefficients.npz",allow_pickle=False) as cf:
        w=cf["weights"]
        assert w.shape==(64,32)
        close(w.sum(),4*np.pi*.4**3/3,rtol=.001)
        for label in ["B","N"]:
            rows=m[m.field==label]
            hi=rows[rows.case=="ref"]; lo=rows[rows.case=="low"]
            for key in ["n1","n2","n3","n4","n8","absolute4","total_pct"]:
                close(hi[key],ref[ref.field==label][key],atol=1e-10)
            close(hi.absolute4.iloc[0],lo.absolute4.iloc[0],atol=1.e-10)
            close(lo.absolute4_rms.iloc[0]/hi.absolute4_rms.iloc[0],.5 if label=="B" else .25,1e-7)
            for case,tbl in [("ref",hi),("low",lo)]:
                assert list(tbl.time_ns)==ts
                a=cf[case+"_"+label+"4"]
                mag=np.sqrt(2*(w*np.abs(a)**2).sum(axis=(1,2,3))/w.sum())
                close(mag,np.r_[tbl.absolute4_rms.iloc[0],tbl.n4_rms.iloc[1:]],atol=1e-14)
                for metric in ["n4","high3_pct"]:
                    vals=tbl[metric].to_numpy()
                    for i,j in [(1,2),(2,3),(3,4),(2,4)]:
                        slope=np.log(vals[j]/vals[i])*1000/(ts[j]-ts[i])
                        if metric=="n4":
                            v=growth[(growth.field==label)&(growth.case==case)&(growth.n==4)&(growth.start_ns==ts[i])&(growth.end_ns==ts[j])]
                            close(slope,v.gamma_per_us.iloc[0])
                        slopes.append(dict(case=case,field=label,metric=metric,from_ns=ts[i],to_ns=ts[j],gamma_per_us=slope))
                for i,ns in enumerate(ts):
                    q=w*np.sum(abs(a[i])**2,axis=0)
                    radial=np.sqrt(np.sum(q*cf["r_m"]**2)/q.sum())
                    axial=np.sqrt(np.sum(q*cf["z_m"]**2)/q.sum())
                    details.append(dict(case=case,field=label,time_ns=ns,r_rms_m=radial,z_rms_m=axial))
                sub=sens[(sens.field==label)&(sens.case==case)&(sens.sigma_mm==50)]
                close(sub.n4_pct,tbl.n4)
                close(sub.high_pct,tbl.high3_pct)
            for i,ns in enumerate(ts):
                a,b=[cf[c+"_"+label+"4"][i] for c in ("ref","low")]
                z=np.vdot(a,b*w)/np.sqrt(np.sum(w*abs(a)**2)*np.sum(w*abs(b)**2))
                r=ov[(ov.field==label)&(ov.n==4)&(ov.time_ns==ns)].iloc[0]
                close(r.overlap,abs(z));close(r.real_overlap,z.real)
                if ns==0:close(z,1,atol=1e-8)
                for k in ("n4","high3_pct","n1","n2"):
                    if not ns:continue
                    x,y=hi[k].iloc[i],lo[k].iloc[i]
                    evolution.append(dict(field=label,time_ns=ns,metric=k,ref_pct=x,low_pct=y,low_over_ref=y/x,
                                          reduction_pct=100*(1-y/x)))
    for (case,ns),f in l.groupby(["case","time_ns"]):
        a=f.pivot(index=["flux_level","azimuth_deg"],columns="direction",values="distance_mm")
        assert a.shape==(64,2)
        assert ((f.status=="crossed_inner_plane_again")==f.distance_mm.notna()).all()
        worst=a.max(axis=1,skipna=False)
        p=h[(h.case==case)&(h.time_ns==ns)].iloc[0]
        assert [worst.count(),(worst<=10).sum(),(worst<=20).sum()]==[p.both_crossed,p.both_10mm,p.both_20mm]
        for level,v in worst.groupby(level=0):
            assert len(v)==16
            layer.append(dict(case=case,time_ns=ns,flux_level=level,both_crossed=v.count(),
                              both_10mm=(v<=10).sum(),both_20mm=(v<=20).sum()))
    save("layers",layer);save("amplitudes",evolution);save("spatial",details);save("slopes",slopes)
    widths=[]
    for (tag,field,sigma),part in sens.groupby(["case","field","sigma_mm"]):
        r=part.set_index("time_ns")
        assert sorted(r.index)==ts
        for key in ("n4_pct","high_pct"):
            x,y=r.loc[2400,key],r.loc[4000,key]
            widths.append(dict(case=tag,field=field,sigma_mm=sigma,metric=key,amplitude_4us_pct=y,
                               gamma_per_us=np.log(y/x)/1.6))
    save("widths",widths)
    check=pd.read_csv(D/"refinement.csv")
    for tag in ("ref","low"):
        end=h[(h.case==tag)&(h.time_ns==4000)].iloc[0]
        last=check[check.case==tag]
        close(sorted(last.step_mm),[.5,1,2,4])
        for dist in (10,20):close(last[f"within_{dist}mm"],end[f"both_{dist}mm"])
    print("PASS: deck, particle loading, time series, seed scaling, baseline, spectra, growth rates, complex inner products, all 1280 traces.")
if __name__=="__main__": check()
