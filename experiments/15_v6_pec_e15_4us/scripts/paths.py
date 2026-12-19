"""Supplement the absolute return tolerances with distance per metre of arc."""
from process import *
a=combine('lines')
rows=[]
for (case,t),g in a.groupby(['case','ns']):
    assert g.status.eq('crossed_inner_plane_again').all()
    for level in ['all',.2,.4,.6,.8]:
        r=g if level=='all' else g[g.flux_level==level]
        v=(r.distance_mm/r.length_m).groupby([r.flux_level,r.azimuth_deg]).max()
        rows.append(dict(case=case,ns=t,u=level,length_median_m=r.length_m.median(),
                  median_mm_per_m=v.median(),p90_mm_per_m=v.quantile(.9)))
b=pd.DataFrame(rows)
save(b,'path_lengths')
print(b[b.ns==4000].round(4).to_string(index=False))
print(combine('disk').query("ns==4000").round(5).to_string(index=False))
