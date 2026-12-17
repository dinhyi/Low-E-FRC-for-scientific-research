"""Independent numerical checks on the published values."""
from reduce import *
from math import log
f=pd.read_csv(D/'fine.csv')
assert len(f)==512
rows=[]
for (ns,step),v in f.groupby(['ns','step_mm']):
    lengths=v.pivot(index=['flux_level','azimuth_deg'],columns='direction',values='distance_mm')
    assert lengths.shape==(64,2)
    z=lengths.max(axis=1,skipna=False)
    rows.append(dict(time_ns=ns,step_mm=step,both=z.count(),within10=(z<=10).sum(),within20=(z<=20).sum(),
        median=z.median(),p90=z.quantile(.9)))
q=pd.DataFrame(rows)
q.to_csv(D/'convergence.csv',index=False,lineterminator='\n')
print(q.to_string(index=False))
spectra=pd.read_csv(D/'spectrum.csv')
for k in pd.read_csv(D/'growth.csv').query("method=='Cubic'").itertuples():
    sel=spectra[(spectra.axis==k.axis)&(spectra.field==k.field)].set_index("time_ns")
    col=sel['n'+str(k.n)]
    assert abs((log(col[k.end_ns])-log(col[k.start_ns]))/((k.end_ns-k.start_ns)/1000)-k.gamma_per_us)<1e-10
a=pd.read_csv(D/'history.csv')
assert len(a)==15
for r in a.itertuples():
    init=a[(a.axis==r.axis)&(a.time_ns==0)].flux_mWb.iloc[0]
    assert abs((init-r.flux_mWb)*100/init-r.loss_pct)<1e-9
    assert 0<=r.both_10mm<=r.both_20mm<=r.both_crossed<=64
    lay=pd.read_csv(D/'layers.csv')
    pair=lay[(lay.axis==r.axis)&(lay.time_ns==r.time_ns)]
    assert pair.distance_mm_20.sum()==r.both_20mm
u=json.loads((D/'parameters.json').read_bytes())
ref=json.loads((A/'parameters.json').read_bytes())
for k in ['cells','ranks','dt_s','dx_m','seed','ppc','substeps','particles','steps','eta_H_ohm_m3','use_filter','snapshot_steps']:
    assert ref[k]==u[k],k
assert u['model']['model']=='smooth' and u['model']['options']['width']==.60
assert (pd.read_csv(D/'calibration.csv').query("method=='Cubic'").leakage_pct<.02).all()
s=spectra[(spectra.field=='B')&(spectra.time_ns>0)].pivot(index='time_ns',columns='axis',values='n4')
print('Smooth/Hill',s.smooth/s.z)
print('PASS')
