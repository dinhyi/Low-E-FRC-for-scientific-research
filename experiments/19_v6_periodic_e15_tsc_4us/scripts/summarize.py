"""Recompute paired 2x2 contrasts from four experiment-specific diagnostics."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from model import Hill

base=Path(__file__).resolve().parents[1]
out=base/'results'
def src(i):return next(base.parent.glob('%02d_*'%i))/'results'
tau={'Hill':Hill(1).tau,'Long':Hill(1.5).tau,'Sphere':1.133599268120781,
     'PEC':float(pd.read_csv(src(13)/'equilibria.csv').query('case=="periodic" and N==320').tau_A_us.iloc[0])}
exp={'Hill':3,'Long':19,'Sphere':17,'PEC':15}
paths={'Hill':src(15),'Long':out,'Sphere':src(17),'PEC':src(15)}
def save(df,key):df.to_csv(out/(key+'.csv'),index=False,float_format='%.13g')
def combined(key):
    rows=[]
    for c in tau:
        f=pd.read_csv(paths[c]/(c+'_'+key+'.csv'))
        assert set(f.case)=={c}
        rows.append(f)
    return pd.concat(rows,ignore_index=True)

def rates(m):
    lo,hi=2.4/min(tau.values()),4/max(tau.values())
    rows=[]
    for (c,sig,field),g in m.query("ns>=2400").groupby(['case','sigma','field']):
        x=g.ns.values/1000
        assert np.allclose(x,[2.4,3.2,4.])
        t=tau[c]
        for cm in ('n1','n2','n3','n4','n5','n6','high'):
            y=g[cm].values
            assert min(y)>0
            for window,l,h in [('physical',2.4,4),('normalized',t*lo,t*hi),('first',2.4,3.2),('last',3.2,4)]:
                a,b=np.interp([l,h],x,np.log(y))
                gamma=(b-a)/(h-l)
                rows.append(dict(case=c,sigma=sig,field=field,component=cm,window=window,tau_us=t,
                       start_us=l,end_us=h,start_A=l/t,end_A=h/t,A0_pct=np.exp(a),A1_pct=np.exp(b),
                       gamma_per_us=gamma,gamma_tau=gamma*t))
    return pd.DataFrame(rows)

def contrasts(g):
    rows=[]
    for key,f in g.groupby(['sigma','field','component','window']):
        for metric in ['gamma_tau','gamma_per_us','A0_pct','A1_pct']:
            v=f.set_index('case')[metric].to_dict()
            dp=v['Long']-v['Hill'];dw=v['PEC']-v['Sphere']
            rows.append(dict(sigma=key[0],field=key[1],component=key[2],window=key[3],metric=metric,**v,
                 delta_periodic=dp,delta_PEC=dw,interaction=dw-dp,wall_E1=v['Sphere']-v['Hill'],wall_E15=v['PEC']-v['Long'],
                 periodic_pct=100*dp/v['Hill'] if v['Hill']>0 else np.nan,PEC_pct=100*dw/v['Sphere'] if v['Sphere']>0 else np.nan))
    return pd.DataFrame(rows)

def lengths(lines):
    a=lines.copy()
    a['per_m']=a.distance_mm/a.length_m
    rows=[]
    for (c,t),s in a.groupby(['case','ns']):
        b=s.pivot(index=['flux_level','azimuth_deg'],columns='direction',values=['distance_mm','per_m','length_m'])
        assert b.shape==(64,6)
        for u in ['all',.2,.4,.6,.8]:
            g=b if u=='all' else b.loc[u]
            finite=g.distance_mm.notna().all(axis=1)
            v=g.distance_mm.fillna(np.inf).max(axis=1)
            w=g.per_m[finite].max(axis=1)
            rows.append(dict(case=c,ns=t,u=u,total=len(g),complete=finite.sum(),both10=(v<=10).sum(),both15=(v<=15).sum(),
                   both20=(v<=20).sum(),median_mm=v[finite].median(),p90_mm=v[finite].quantile(.9),
                   length_med_m=g.length_m[finite].stack().median(),median_mm_per_m=w.median(),p90_mm_per_m=w.quantile(.9)))
    return pd.DataFrame(rows)

def physical():
    rows=[]
    for c,i in exp.items():
        if i==3:
            t=src(3)/'tsc'
            ex=pd.concat([pd.read_csv(t/('extrema_'+k+'.csv')) for k in ['0','4001']])
            ke=pd.read_csv(t/'energy.csv').kinetic_J
            job=1449658;e=ex.E.max();energy=100*(ke.iloc[-1]/ke.iloc[0]-1)
        else:
            v=json.loads((src(i)/'long/verdict.json').read_text())
            job=v['job']; e=v.get('E_peak',v.get('Emax'));energy=v.get('energy_final_pct',v.get('energy_pct'))
        rows.append(dict(case=c,exp=i,job=int(job),tau_us=tau[c],Emax_kVm=e/1e3,energy_pct=energy))
    return pd.DataFrame(rows)

def main():
    rows={}
    for key in ['count','extrema','energy','rho_bounds']:
        a,v=[np.loadtxt(out/st/(key+'.txt')) for st in ['gate','long']]
        v=v[np.searchsorted(v[:,0],a[:,0])]
        assert np.array_equal(a[:,0],v[:,0])
        rows[key]=dict(samples=len(a),max_abs_difference=np.max(abs(v-a),axis=0).tolist(),
                       relative_to_column_max=(np.max(abs(v-a),axis=0)/np.maximum(1e-200,np.max(abs(a),axis=0))).tolist())
    (out/'replication.json').write_text(json.dumps(rows,indent=2))
    m,h,l,b=[combined(k) for k in ['modes','hist','lines','refine']]
    g=rates(m);p=lengths(l)
    for a,k in [(m,'all_modes'),(h,'all_history'),(b,'all_stepsizes'),(p,'returns'),(g,'rates'),(contrasts(g),'contrasts')]:
        save(a,k)
    s=physical().merge(h.query('ns==4000')[['case','flux','retain','median','p90']]).merge(
          p.query('ns==4000 and u=="all"').drop(columns=['ns','u','total']))
    for ns in [2400,4000]:
        a=m.query('ns==@ns and sigma==25 and field=="B"')[['case','n4']]
        s=s.merge(a.rename(columns={'n4':'B4_'+str(ns)}))
    for window in ['physical','normalized']:
        a=g.query('window==@window and component=="n4" and field=="B" and sigma==25')[['case','gamma_per_us','gamma_tau']]
        s=s.merge(a.rename(columns={k:k+'_'+window for k in ('gamma_per_us','gamma_tau')}))
    save(s,'overview')
    print(s.to_string(index=False))
if __name__=='__main__':main()
