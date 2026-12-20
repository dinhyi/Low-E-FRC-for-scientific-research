"""Local diagnostics. Retain censored intervals and unmatched field lines."""
from pathlib import Path
import numpy as np,pandas as pd,json
base=Path(__file__).resolve().parents[1]
r=base/'results';ref=next(base.parent.glob('19_*'))/'results'
order=[0,1600,2400,3200,4000,5000,6000,7000,8000]
def read(k):return pd.read_csv(r/(k+'.csv'))
def save(d,k):d.to_csv(r/(k+'.csv'),index=False,float_format='%.14g')
def load(k):return np.loadtxt(r/(k+'.txt'))
def obj(k):return json.loads((r/(k+'.json')).read_text())
def overlap():
    rows=[]
    def rec(metric,x,y):
        d=abs(x-y)
        rows.append(dict(quantity=metric,N=len(x),max_abs=max(d),relative_to_max=max(d)/max(1e-30,max(abs(x)))))
    for k in ('count','energy','rho_bounds','extrema'):
        o=np.loadtxt(ref/'long'/(k+'.txt'));a=load(k)[:len(o)]
        assert np.array_equal(o[:,0],a[:,0])
        for j in range(1,a.shape[1]):rec(k+'_'+str(j),o[:,j],a[:,j])
    for k,idx in [('hist',[]),('modes',['field','sigma']),('refine',['ds']),('lines',['flux_level','azimuth_deg','direction'])]:
        old=pd.read_csv(ref/('Long_'+k+'.csv')).query('ns==4000').sort_values(['ns']+idx)
        new=read('Life_'+k).query('ns==4000').sort_values(['ns']+idx)
        assert len(old)==len(new)
        if 'status' in old:assert (old.status.values==new.status.values).all()
        for c in old.select_dtypes('number'):
            rec(k+'_'+c,old[c].to_numpy(),new[c].to_numpy())
    return pd.DataFrame(rows)
def lines():
    l=read('Life_lines')
    rows=[]
    for ns,a in l.groupby('ns'):
        for u in ['all',.2,.4,.6,.8]:
            b=a if u=='all' else a[a.flux_level==u]
            t=b.pivot(index=['flux_level','azimuth_deg'],columns='direction',values=['distance_mm','length_m'])
            v=t.distance_mm.fillna(np.inf).max(axis=1)
            ok=np.isfinite(v)
            w=(t.distance_mm/t.length_m)[ok].max(axis=1)
            row=dict(ns=ns,u=u,total=len(t),complete=ok.sum(),missing=(~ok).sum(),both10=(v<=10).sum(),both15=(v<=15).sum(),both20=(v<=20).sum(),
                     med_mm=v[ok].median(),p90_mm=v[ok].quantile(.9),length_m=t.length_m[ok].stack().median(),
                     med_mm_m=w.median(),p90_mm_m=w.quantile(.9))
            for reason in ('radius_limit','magnetic_null','length_limit'):
                bad=b[b.status==reason]
                row[reason+'_dirs']=len(bad)
                row[reason+'_starts']=len(bad.drop_duplicates(['flux_level','azimuth_deg']))
            rows.append(row)
    return pd.DataFrame(rows)
def cross(x,y,key,val,method):
    ids=np.flatnonzero(y>=val)
    row=dict(signal=key,threshold_pct=val,method=method,hits=len(ids))
    if len(ids):
        j=ids[0];lo,hi=x[j-1:j+1];a,b=y[j-1:j+1]
        f=(val-a)/(b-a)
        log=np.log(val/a)/np.log(b/a) if a>0 else np.nan
        row.update(last_below_us=lo,first_observed_us=hi,left_pct=a,right_pct=b,
            estimate_us=lo+(hi-lo)*(log if method=='log' else f),linear_us=lo+(hi-lo)*f)
    return row
def main():
    save(overlap(),'reproduce')
    l=lines();save(l,'returns')
    m,h=read('Life_modes'),read('Life_hist')
    t=h.ns.to_numpy()/1000
    rows=[cross(t,100-h.retain.to_numpy(),'flux_loss',v,'linear') for v in [1,5,10]]
    rates=[]
    for (field,sigma),a in m.groupby(['field','sigma']):
        if field=='B':
            rows.extend(cross(t,a.n4.to_numpy(),'B4_'+str(sigma),v,'log') for v in (10,20))
        for k in ['n1','n2','n3','n4','high']:
            y=a[k].to_numpy()
            for j in range(2,len(t)):
                g=np.log(y[j]/y[j-1])/(t[j]-t[j-1])
                rates.append(dict(field=field,sigma=sigma,component=k,start_us=t[j-1],end_us=t[j],gamma_per_us=g,gamma_tau=g*1.0703478110635094))
    save(pd.DataFrame(rows),'crossings');save(pd.DataFrame(rates),'rates')
    v=h[['ns','flux','retain','major_tilt_deg','major_gap','odd_n1']].merge(read('shape')).merge(l[l.u=='all'])
    for (field,sigma),a in m.groupby(['field','sigma']):
        assert list(a.ns)==order
        for k in ('n1','n2','n3','n4','high'):
            v[f'{field}{sigma}_{k}']=a[k].values
    save(v,'history')
    a=load('extrema');b=load('rho_bounds');c=load('count');k=load('energy')
    out=[]
    for i in range(8):
        sl=slice(i*2000,(i+1)*2000+1)
        en=k[50*i:50*(i+1)+1,2]
        out.append(dict(end_us=i+1,Emax=a[sl,5].max(),Bmax=a[sl,9].max(),nmin=b[sl,3].min()/1.602176634e-19,
            kinetic_change_pct=(en[-1]/k[0,2]-1)*100))
    save(pd.DataFrame(out),'intervals')
    print(v[['ns','B25_n4','B50_n4','retain','both10','both20','E_25','major_tilt_deg']].round(4).to_string(index=False))
if __name__=='__main__':main()
