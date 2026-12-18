from pathlib import Path
import numpy as np, sys, json
def audit(d,tmp,a,f):
    sys.path.insert(0,str(d.parents[2]/'04_v6a_body_diagonal_tsc_4us/scripts'))
    from analysis import Cubic, basis, smooth, region, flux
    p=region(160)
    sp=Cubic(a[p],rotation=basis('z'))
    B=[f['B'+c] for c in 'xyz']
    phi=flux(a,B,basis('z'))
    err={}
    with np.load(tmp/'predicted.npz') as raw:
        for key in raw.files:
            err[key]=float(np.max(abs(f[key]-raw[key]))/np.max(abs(raw[key])))
    stats=json.loads((d/'validation.json').read_text())['rotation']
    records=dict(phi_mWb=phi,field_max_relative_to_peak=err,Emax_Vm=np.max(np.sqrt(sum(f['E'+c]**2 for c in 'xyz'))),rotation=stats)
    for w in (0,25,50):
        v=np.stack([f[k][(p,)*3] for k in ('Bx','By','Bz','rho')])
        if w:v=smooth(v,sp.d,w)
        for name,data in [('B',sp.magnetic(v[:3])),('N',sp.scalar(v[3])[None,...])]:
            records[name+str(w)+'_abs4_pct']=sp.transform(data,sp.samples.integral(data))[1][4]
    print(json.dumps(records),flush=True)
    (d/'initial_check.json').write_text(json.dumps(records,indent=2)+'\n')
    assert len(err)==6 and max(err.values())<1e-10
    assert abs(phi/104.81340911215449-1)<.01 and records['Emax_Vm']<2.e5
    assert stats['pressure_error_pct']<3 and stats['E_kinetic_error_pct']<8
    assert max(stats['balance'][k]['residual_pct'] for k in ('edge','ramp','current','null_ring'))<10
    assert records['B50_abs4_pct']<.2 and records['N50_abs4_pct']<.2
    assert abs(stats['balance']['Jpeak_MAm2']/8.6077587-1)<.05
    assert abs(stats['balance']['ramp_mm']-10.55695)<.01
