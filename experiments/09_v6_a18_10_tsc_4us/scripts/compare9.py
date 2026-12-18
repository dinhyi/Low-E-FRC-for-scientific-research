"""From deployed V5 root, recompute each run with the same field, line and shape estimators."""
import sys,json,csv
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
E=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(E.parent/'05_v6b_smooth_tsc_4us/scripts'))
import analysis as old
from analysis import Cubic, TRIAL, NAMES, basis, flux, raw_frame, region, smooth, v4
from a18 import A18
from equilibrium import Smooth
R=basis('z')
out=E/'analysis'
def write(name,rows):
    tmp=out/(name+'.part')
    with tmp.open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    tmp.replace(out/(name+'.csv'))
def spectrum(tag,ns,sp,data,start):
    for sigma in [50,25,0]:
        g=smooth(data,sp.d,sigma) if sigma else data
        for label,v in [('B',sp.magnetic(g[:3])),('N',sp.scalar(g[3])[None,...]/v4.Q)]:
            key=(label,sigma)
            if not ns:start[key]=(v,sp.samples.integral(v))
            z,norm=start[key]
            c,a,t=sp.transform(v-z,norm)
            c0,ab,_=sp.transform(v,norm)
            if not ns:c=c0
            assert np.isfinite(a).all()
            row=dict(case=tag,time_ns=ns,sigma_mm=sigma,field=label,total_pct=t,
                high_pct=np.linalg.norm(a[3:]),above12_pct=np.linalg.norm(a[13:]),
                absolute_high_pct=np.linalg.norm(ab[3:]),dominant=int(np.argmax(a[1:])+1) if ns else 0,
                **{f'n{i}':x for i,x in enumerate(a)},**{f'abs{i}':x for i,x in enumerate(ab)})
            if label=='B':
                assert sp.weights.shape==(64,32)
                W=sp.weights
                power=abs(c)**2*W
                row.update(sp.symmetry(c))
                row['bz4_full_pct']=100*power[2].sum()/power.sum()
                row['bz4_mid_pct']=100*power[2,31:33].sum()/power[:,31:33].sum()
                for j,s in [(31,'minus'),(32,'plus')]:
                    row['bz4_'+s+'_pct']=100*power[2,j].sum()/power[:,j].sum()
                odd=np.array([-1,-1,1])[:,None,None]
                cm=c[:,31:33]
                row['parity_mid_pct']=100*np.sum(abs(.5*(cm+odd*cm[:,::-1]))**2*W[31:33])/power[:,31:33].sum()
            yield row
def analyze(tag,folder):
    model={'Hill':v4.Hill,'Smooth':Smooth,'A18':A18}[tag]()
    cfg=json.loads((folder/'parameters.json').read_text())
    assert (folder/'inputs').read_text()==(E/'scripts/inputs_1449658').read_text()
    assert cfg['model']['peak']==2e21 and cfg['model']['n_bg_m3']==2e20
    assert abs(cfg['model']['center_Bz_T']+model.bc)<1e-7
    radii={f:brentq(lambda r:float(model.normalized_flux(r,0))-f,0.,model.ro) if tag!='Hill' else .4*np.sqrt((1-np.sqrt(1-f))/2) for f in [.2,.4,.6,.8]}
    old.seeds=lambda:radii
    crop=region(160)
    modes=[];lines=[];hist=[];steps=[];start={}
    for ns in (0,1600,2400,3200,4000):
        axis,f=raw_frame(TRIAL,ns,folder,NAMES[:7])
        data=np.stack([f[k][(crop,)*3] for k in NAMES[:4]])
        B=[f[k] for k in NAMES[:3]]
        phi=flux(axis,B,R)
        if not ns:
            sp=Cubic(axis[crop],rotation=R)
            phi0=phi
        modes+=list(spectrum(tag,ns,sp,data,start))
        geom=v4.geometry(f['Bz'],axis,.4)
        density=f['rho']/v4.Q
        shape=v4.shape(density,[axis]*3,model)
        em=np.sqrt(sum(f['E'+k]**2 for k in 'xyz'))
        rec,pairs=old.returns(ns,axis,f,R,True)
        for ds in ([4.,2.,1.,.5] if ns==4000 else [4.,2.]):
            if ds in [4.,2.]:
                values=[p['coarse_mm' if ds==4 else 'distance_mm'] for p in pairs]
            else:
                values=[x['distance_mm'] for x in old.trace(axis,B,.4,ds*.001,R,smooth_flux=True)]
            vals=np.array([v if v is not None else np.inf for v in values]).reshape(64,2).max(axis=1)
            ok=vals[np.isfinite(vals)]
            steps.append(dict(case=tag,time_ns=ns,ds_mm=ds,completed=len(ok),**{f'both_{k}mm':int((vals<=k).sum()) for k in [10,15,20]},median_mm=np.median(ok),p90_mm=np.percentile(ok,90)))
            if ds==2:
                rec['both_15mm']=steps[-1]['both_15mm']
                assert rec['both_10mm']==steps[-1]['both_10mm']
        lines.extend(dict(case=tag,start_m=radii[x['flux_level']],**x) for x in pairs)
        hist.append(dict(case=tag,job=cfg['job'],tau_us=1e6*cfg['model']['alfven_time_reference_s'],**rec,
            flux_mWb=phi,loss_pct=100*(1-phi/phi0),tilt_deg=shape['density_tilt_deg'],gap_m2=shape['axis_gap_m2'],
            ellipse_pct=100*shape['n2_abs'],elongation=geom['apparent_elongation'],below=int((density<1e20).sum()),
            nmin_m3=density.min(),hot=int((em>5e5).sum()),Emax_Vm=em.max()))
        print(tag,ns,phi,rec['both_10mm'],flush=True)
        del f,B,data
    for key,rows in [('modes',modes),('lines',lines),('steps',steps),('history',hist)]:write(tag+'_'+key,rows)
if __name__=='__main__':
    analyze(sys.argv[1],Path(sys.argv[2]))
