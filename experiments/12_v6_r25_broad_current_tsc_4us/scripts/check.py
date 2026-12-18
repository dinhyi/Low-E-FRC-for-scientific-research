"""Four-way comparison with a cross-check against the prior three-case analyses."""
from pathlib import Path
import json,numpy as np,pandas as pd
from PIL import Image
E=Path(__file__).resolve().parents[1]
D=E/'results'
ten=next(E.parent.glob('10_*'))/'results'
old=next(E.parent.glob('09_*'))/'results'
def load(name):return pd.read_csv(D/(name+'.csv'))
def check():
    assert len(load('jobs'))==1 and load('jobs').State.iloc[0]=='COMPLETED'
    for name in ['verified','zero_verified']:
        report=json.loads((D/(name+'.json')).read_text())
        assert report['passed'] and report['vs_target']['points']==4096000 and report['vs_target']['max_relative']<2e-13
    a=json.loads((D/'initial_check.json').read_text())
    b=json.loads((D/'zero_initial_check.json').read_text())
    for key in ['phi_mWb','B50_abs4_pct','N50_abs4_pct']:
        np.testing.assert_allclose(a[key],b[key],atol=1e-8)
    for name in ['ramp','edge','current','null_ring']:
        assert b['rotation']['balance'][name]['residual_pct']<10
    for name in ['summary','equal_tau','growth','modes','steps']:
        t=load(name)
        ref=pd.read_csv(old/(name+'.csv'))
        keys=list(ref.select_dtypes('number'))
        np.testing.assert_allclose(t[t.case!='R25'][keys],ref[keys],rtol=1e-7,atol=1e-8,equal_nan=True)
    cross=load('crosscheck')
    assert len(cross)==9
    # Replace the raw 5 mm interpolation audit by an independent 1.25 mm extraction.
    fine=load('fine_crosscheck')
    assert len(fine)==3 and set(fine.ns)=={2400,3200,4000} and (fine.sigma==0).all()
    cross=pd.concat([cross[cross.sigma>0],fine])
    assert len(cross)==9
    for k,cols,tol in [('peaks',['fpsi','fpar','fphi'],1e-6),('surfaces',['X_constant'],.001)]:
        a=load(k).query('n==4 and sigma==0')
        b=load('fine_'+k)
        if k=='surfaces':
            a=a[a.surface.str.startswith('u')]
            b=b[b.surface.str.startswith('u')]
        np.testing.assert_array_equal(a.ns,b.ns)
        np.testing.assert_allclose(a[cols],b[cols],atol=tol,rtol=0)
    assert (cross.rms_r_m-cross.reference_r_m).abs().max()<.0001
    assert (cross.parity-cross.reference_parity).abs().max()<.05
    for name in ['peaks','legs','fits','fit_means','surfaces']:
        new=load(name)
        mix=pd.concat([pd.read_csv(ten/(name+'.csv')),new],ignore_index=True)
        m=mix[mix.n==4]
        assert len(m)==36*dict(peaks=1,legs=63,fits=7,fit_means=1,surfaces=7)[name]
        if name in ['peaks','surfaces']:np.testing.assert_allclose(m.fpsi+m.fpar+m.fphi,1,atol=1e-8)
        if name=='legs':
            m=m[m.surface.str.startswith('u') & m.field.isin(['X','vpsi','dn','Bpar'])]
            assert len(m)==576
            np.testing.assert_allclose(m[m.field=='X'].phase_deg,m[m.field=='vpsi'].phase_deg,atol=1e-5)
        if name=='fit_means':
            assert m.X_radial.between(0,1).all() and m.X_constant.between(0,1).all()
        m.to_csv(D/('four_'+name+'.csv'),index=False,float_format='%.10g')
    steps=load('steps')
    assert (steps.both_10mm<=steps.both_15mm).all() and (steps.both_15mm<=steps.both_20mm).all()
    fine=steps[steps.time_ns==4000]
    assert all(set(g.ds_mm)=={4,2,1,.5} for _,g in fine.groupby('case'))
    a=load('modes').query("sigma_mm==50 and field=='B' and time_ns==4000")
    for k in ['growth','equal_tau']:
        g=load(k).query("sigma_mm==50 and field=='B' and metric=='n4'")
        if k=='growth':g=g.query('from_ns==2400 and to_ns==4000')
        cols=['case','gamma_tau']+(['gamma_us'] if k=='growth' else [])
        a=a.merge(g[cols].rename(columns={'gamma_tau':k+'_tau'}),on='case')
    for k in ['four_peaks','four_fit_means']:
        a=a.merge(load(k).query('ns==4000 and sigma==50'),on='case',suffixes=('','_more'))
    a=a.merge(load('summary'),on='case')
    cols='case n1 n2 n3 n4 high_pct gamma_us growth_tau equal_tau_tau fpsi fpar X_constant X_radial ion_radial'.split()
    a[cols].rename(columns={'growth_tau':'gamma_tau_fixed_time','equal_tau_tau':'gamma_tau_equal_time'}).to_csv(D/'decision.csv',index=False,float_format='%.10g')
    print(a[cols].round(4).to_string(index=False))
    for f in ['four_cases','poloidal','evolution']:
        with Image.open(E/'fig'/(f+'.png')) as im:
            assert im.width>=1600
            im.verify()
    print('PASS  4 cases, 3 filters, 5 frames, 4 surfaces, 64 bidirectional traces')
if __name__=='__main__':check()
