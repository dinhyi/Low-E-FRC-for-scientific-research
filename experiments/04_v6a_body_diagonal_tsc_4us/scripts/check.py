"""Recheck the comparisons from CSV, including the half-spacing test."""
from reduce import *
check=merged("modes")
table=merged("returns")
df=pd.read_csv(D/"endpoints.csv")
out=[]
for (axis,phase),g in df.groupby(["axis","offset_deg"]):
    order=['flux_level','azimuth_deg','direction']
    assert len(g)==128 and g.distance_mm.notna().all()
    if phase==0:
        v=pd.read_csv(D/(axis+"_lines.csv"))
        np.testing.assert_allclose(g.sort_values(order).distance_mm,
            v[v.time_ns==4000].sort_values(order).distance_mm,atol=1e-8)
    dist=g.groupby(order[:2]).distance_mm.max()
    assert len(dist)==64
    rms=lambda x:np.sqrt(np.mean(x**2))
    out.append(dict(axis=axis,phase_deg=phase,both10=int((dist<=10).sum()),
        median_mm=dist.median(),p90_mm=dist.quantile(.9),
        rms_dr_mm=rms(g.dr_mm),rms_chord_mm=rms(g.azimuthal_chord_mm)))
pd.DataFrame(out).to_csv(D/'offset_check.csv',index=False,lineterminator='\n')
for x in ('zero_verified','verified'):
    v=json.loads((D/(x+'.json')).read_text())
    assert v['passed'] and v['vs_target']['points']==4096000 and v['vs_target']['max_relative']<2e-13
assert (table.both_crossed==64).all()
assert table.classification_changes.max()==0
m=check.query("time_ns==4000 and field=='B'")
def value(tag,k):return m[(m.axis==tag)&(m.method=='Cubic')][k].iloc[0]
print("Reduction B4 (%)",100*(1-value('body','n4')/value('z','n4')))
print("Reduction total (%)",100*(1-value('body','total_pct')/value('z','total_pct')))
print("Largest 4 vs 2 mm distance difference (mm)",table.max_delta_mm.max())
print(pd.DataFrame(out).round(4))
print("Largest amplitude discrepancy, n1..6, percent points",
      max(check.groupby(['axis','field','time_ns'])[f'n{i}'].apply(lambda s:s.max()-s.min()).max() for i in range(1,7)))
print("PASSED")
