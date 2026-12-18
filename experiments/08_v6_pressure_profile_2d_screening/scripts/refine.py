from scan import *
from critical import Critical
import pandas as pd
def law(row):
    p=json.loads(row.params)
    return Critical(*p[:2],p[2:]) if row.law=='B' else Law(row.law,p)
def ext(g):
    # Extend the vacuum solution beyond the last radial node. Evaluate the
    # axial potential coefficient with the same smooth cutoff as v3.
    s=np.arange(.001,1.902,.001)
    H=CubicSpline(g.s,g.hax)(s)
    far=s>g.s[-1]
    H[far]=((g.s[-1]/s[far,None])**(3+g.ell))@(g.A[-1]*basis(1.,g.ell))-g.F-g.D*s[far]**2
    t=np.clip((s-1.30)/.60,0.,1.)
    h=(H+g.F)*(1-t**3*(10-15*t+6*t*t))-g.F
    mask=s>g.E+.001
    vals=s[mask&(h>0)]
    return float(a*vals.min()) if vals.size else None,float(h[mask].max())
def refined(args):
    row,n,k=args
    g=GS(law(row),row.E,n,k,tol=2.e-11)
    re,h=ext(g)
    r=[]
    for N,hstep,num in [(128,.002,241),(256,.001,481)]:
        u=np.linspace(.02,.98,num)
        G,_=g.geometry(u,N,hstep)
        out=evaluate(g,row.case_id,row.p_s,u,G)
        out['family']=row.family
        out.update(theta=N,du=hstep,window_reentry=re,max_axis_h=h)
        r.append(out)
    return r

if __name__=='__main__':
    df=pd.concat([pd.read_csv(OUT/f) for f in ('primary.csv','critical.csv','extra.csv','boundary.csv')])
    ids='Hill000_10 Smooth001_10 A003_10 A004_10 A006_10 A009_10 A023_10 A024_10 A028_10 A043_10 P082_10 P104_10 A030_10 A010_10 B001_25 B003_25 Ax04_15 Ax03_20 Ax09_20 Ax18_20 Ax01_15 Ax00_20 Ax12_20 CB1_p170_20 CB0_p150_20 CB0_p130_20 B0_p130 B0_p080 B0_p070 B0_p120'.split()
    tasks=[(row,n,k) for row in df[df.case_id.isin(ids)].itertuples(index=False,name=None) for n,k in [(320,40),(480,56)]]
    from types import SimpleNamespace
    tasks=[(SimpleNamespace(**dict(zip(df.columns,row))),n,k) for row,n,k in tasks]
    records=[]
    with ProcessPoolExecutor(max_workers=4) as pool:
        for r in pool.map(refined,tasks):
            records+=r
            a0=r[-1]
            print(a0['case_id'],a0['n_radial'],*[round(a0[z] or -1,6) for z in ('phi_p_mWb','D_min','ps_critical','window_reentry')],flush=True)
            write('refinement.csv',records)
