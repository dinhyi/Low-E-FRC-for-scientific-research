"""Distinguish the cut-off interval from the actual local current ramp."""
from table import *
def main():
    t=pd.read_csv(OUT/'broad_screening.csv').set_index('case_id')
    midplane=pd.read_csv(OUT/'midplane.csv')
    rows=[]
    for k in CHECK:
        row=t.loc[k]
        x=midplane[midplane.case_id==k]
        spline=CubicSpline(x.r_m,x.J_MAm2)
        r=np.linspace(a,a-row.edge_width_mm*.001,4001)
        j=spline(r)
        def first(f):
            i=np.flatnonzero(j>=f*j[-1])[0]
            return a-r[i] if i==0 else a-np.interp(f*j[-1],j[i-1:i+1],r[i-1:i+1])
        rows.append(dict(case_id=k,edge_mm=row.edge_width_mm,J_at_cutoff_MAm2=j[-1],edge_overshoot_ratio=j.max()/j[-1],
               ramp_10_90_mm=1000*(first(.9)-first(.1)),edge_slope_length_mm=1000*j[-1]/max(abs(spline(r,1))) if r[-1]<a else 0))
    data=pd.DataFrame(rows)
    data.to_csv(OUT/'edge.csv',index=False,float_format='%.10g')
    print(data.head(6).round(4).to_string(index=False))
if __name__=='__main__':main()
