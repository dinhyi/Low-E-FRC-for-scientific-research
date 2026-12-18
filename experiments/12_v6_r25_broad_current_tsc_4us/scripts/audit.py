"""Audit completed snapshots and native online diagnostics. No change to historical results."""
from pathlib import Path
import pandas as pd
import numpy as np
import json
D=Path(__file__).resolve().parents[1]/'results'
P=D.parents[1]
dirs={'Hill':P/'03_v5_tsc_4us/results/tsc','Smooth':P/'05_v6b_smooth_tsc_4us/results','A18':next(P.glob('09_*'))/'results','R25':D}
def read(name):
    return pd.concat([pd.read_csv((D if case=='R25' else dirs['A18'])/(case+'_'+name+'.csv')) for case in dirs],ignore_index=True)
def save(rows,name):
    pd.DataFrame(rows).to_csv(D/(name+'.csv'),index=False,float_format='%.12g')
if __name__=='__main__':
    h=read('history');m=read('modes');s=read('steps')
    assert len(h)==20 and len(m)==120 and len(s)==48
    assert len(read('lines'))==2560
    old=pd.read_csv(dirs['Smooth']/'spectrum.csv')
    ref=pd.read_csv(dirs['Smooth']/'history.csv')
    load=lambda d,k:json.loads((d/(k+'.json')).read_text())
    assert load(D,'zero_verified')['blocks']==load(D,'verified')['blocks'] and len(load(D,'verified')['blocks'])==8
    assert load(D,'zero_verified')['binary_stat']==load(D,'verified')['binary_stat']
    assert load(D,'timing')['accepted_substeps']==64000
    rates=[];summ=[];matched=[]
    for tag,d in dirs.items():
        assert (d/'inputs').read_text()==(D/'inputs').read_text()
        cfg=load(d,'parameters')
        tau=cfg['model']['alfven_time_reference_s']*1e6
        data=h[h.case==tag].set_index('time_ns')
        assert list(data.index)==[0,1600,2400,3200,4000] and np.allclose(data.tau_us,tau)
        end=data.loc[4000]
        assert end.job==int(cfg['job'])
        logs=pd.concat([pd.read_csv(d/f'extrema_{i}.csv') for i in (0,4001)])
        np.testing.assert_array_equal(logs.step,np.arange(8001))
        rho=pd.read_csv(d/'rho_bounds.csv')
        energy=pd.read_csv(d/'energy.csv')
        drift=100*(energy.kinetic_J/energy.kinetic_J.iloc[0]-1)
        counts=pd.concat([pd.read_csv(d/f'count_{i}.csv') for i in (0,4001)])
        assert len(counts)==8001 and (counts.iloc[:,2]==262144000).all()
        summ.append(dict(case=tag,tau_us=tau,elapsed_tau=4/tau,flux0=data.loc[0,'flux_mWb'],flux4=end.flux_mWb,
            loss_pct=end.loss_pct,retained_pct=100-end.loss_pct,tilt_deg=end.tilt_deg,ellipse_pct=end.ellipse_pct,
            max_E_kVm=logs.E.max()/1000,peak_step=logs.loc[logs.E==logs.E.max(),'step'].iloc[0],
            max_B_T=logs.B.max(),min_n=rho.rho_min.min()/1.602176634e-19,
            below_max=data.below.max(),below_last=end.below,energy_pct=drift.iloc[-1],max_abs_energy_pct=abs(drift).max(),
            **{x:end[x] for x in ('both_crossed','both_10mm','both_15mm','both_20mm','median_mm','p90_mm','max_delta_mm','classification_changes')}))
        if tag in ['Hill','Smooth']:
            label='z' if tag=='Hill' else 'smooth'
            for key in ('flux_mWb','both_10mm','both_20mm','tilt_deg'):
                np.testing.assert_allclose(data[key],ref[ref.axis==label][key],atol=1e-7)
        for (width,field),group in m[m.case==tag].groupby(['sigma_mm','field']):
            g=group.set_index('time_ns')
            assert len(g)==5
            if width==50 and tag in ['Hill','Smooth']:
                for key in ['n1','n2','n3','n4']:
                    np.testing.assert_allclose(g[key],old[(old.axis==label)&(old.field==field)&(old.method=='Cubic')][key],atol=1e-7)
            np.testing.assert_allclose(np.linalg.norm(g[[f'n{i}' for i in range(3,65)]],axis=1),g.high_pct,atol=1e-9)
            for metric in ('n1','n2','n3','n4','high_pct'):
                v=g[metric]
                for begin,finish in [(1600,2400),(2400,3200),(3200,4000),(2400,4000)]:
                    rate=np.log(v.loc[finish]/v.loc[begin])*1000/(finish-begin)
                    rates.append(dict(case=tag,sigma_mm=width,field=field,metric=metric,from_ns=begin,to_ns=finish,
                                      gamma_us=rate,gamma_tau=rate*tau))
                # Only interpolate inside measured positive intervals; these are not new frames.
                times=np.array([1.6,2.4,3.2,4])/tau
                assert times[0]<=1.6 and times[-1]>=2.5
                vals=np.interp([1.6,2.5],times,np.log(v.values[1:]))
                matched.append(dict(case=tag,sigma_mm=width,field=field,metric=metric,
                    pct_1p6tau=np.exp(vals[0]),pct_2p5tau=np.exp(vals[1]),gamma_tau=(vals[1]-vals[0])/.9))
    save(h,'history');save(s,'steps');save(m,'modes')
    save(summ,'summary');save(rates,'growth');save(matched,'equal_tau')
    print(pd.DataFrame(summ).round(5).to_string(index=False))
    print('Audit passed')
