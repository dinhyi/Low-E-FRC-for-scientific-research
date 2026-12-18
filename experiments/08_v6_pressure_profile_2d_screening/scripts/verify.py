"""Independent differential residual, vacuum extension, and dense D checks."""
from refine import *
from scipy.optimize import brentq

def audit(job):
    row=job
    g=GS(law(row),1,576,64,tol=1e-11)
    u=np.linspace(.02,.98,961)
    G,T=g.geometry(u,384,.0005)
    ps=row.p_s
    stamp=evaluate(g,row.case_id,ps,u,G)
    phi,bc,be,sh=g.scales(ps)
    v,d=g.law.both(u)
    P=ps+(1-ps)*v
    Q=(1-ps)*d/(gamma*P)
    du=np.r_[np.geomspace(.0005,.0199,35),np.linspace(.9801,.9995,34)]
    G2,_=g.geometry(du,480,.0001)
    v2,d2=g.law.both(du)
    D2=G2-d2/(gamma*(v2+ps/(1-ps)))
    tag=row.case_id
    # Independent fourth-order finite differences of the physical GS equation
    # on a meridional mesh, omitting the discontinuity for Hill.
    r,z=np.meshgrid(np.arange(1,248)/240,np.arange(0,247)/240)
    h=.001
    psi=g.flux(r,z)
    src=r*r*g.law.both(psi)[1]/g.M
    def step(dr,dz):
        b,c,t,f=[g.flux(r+i*dr,z+i*dz) for i in (-2,-1,1,2)]
        op=(-b+16*c-30*psi+16*t-f)/(12*h*h)
        if dr:op-=(b-8*c+8*t-f)/(12*h*r)
        return op
    mask=(np.hypot(r,z)<1.18)&(psi>.001)
    if row.law=='Hill':mask&=np.hypot(r,z)<.995
    eq=step(h,0)+step(0,h)+src
    pde=np.linalg.norm(eq[mask])/np.linalg.norm(src[mask])
    # A grid-independent vacuum continuation through the V3 screening shell.
    rr=np.linspace(0,1.9,1901)
    m=np.linspace(0,1,101)
    A=CubicSpline(g.s,g.A,axis=0)(rr)
    tail=rr>g.s[-1]
    A[tail]=g.A[-1]*(g.s[-1]/rr[tail,None])**(3+g.ell)
    y=np.clip((rr-1.30)/.6,0,1)
    F=(A@basis(m,g.ell).T-g.D*rr[:,None]**2*(1.25*m**2-.25))*(1-y**3*(10-15*y+6*y*y))[:,None]-g.F
    switches=np.diff((F>0).astype(int),axis=0)
    radial=np.sum(switches==1,axis=0)
    reentry=ext(g)[0]
    rlim=rr[np.argmax(F<=0,axis=0)]*a
    hax=CubicSpline(g.s,g.hax)
    xpt=brentq(hax,.97,1.003)
    xp=brentq(lambda x:g.flux(x,0.),.97,1.03)
    # Thickness of edge transition in the midplane, outer side of the O-ring.
    w=0 if row.law=='Hill' else .6 if row.law=='Smooth' else g.law.pars[0]
    width=a*1000*(1-brentq(lambda x:g.flux(x,0.)-w,g.xo,1.001))
    stamp.update(extended_D_min=D2.min(),extended_min_u=du[D2.argmin()],pde_relative=pde,
        X_m=xpt*a,sep_m=xp*a,window_reentry=reentry,extra_rays=int(np.sum(radial>0)),
        max_sep_R_m=max(rlim),edge_width_mm=width,du=.0005,theta=384)
    prof=pd.DataFrame(dict(case_id=tag,u=u,p=P,dpdu=(1-ps)*d,T=T,geometry=G,pressure=-Q,D=G-Q))
    x=np.linspace(0,1.20,1201)
    mid=g.flux(x,0.)
    dv=(g.flux(x-2*h,0.)-8*g.flux(x-h,0.)+8*g.flux(x+h,0.)-g.flux(x+2*h,0.))/(12*h)
    psi0=phi*.001/(2*np.pi)
    bz=-psi0/a**2*dv/np.maximum(x,1e-8);bz[0]=bc
    v,d=g.law.both(mid)
    j=-a*x*pmax*(1-ps)*d/psi0
    midplane=pd.DataFrame(dict(case_id=tag,r_m=x*a,u=mid,Bz_T=bz,n_m3=2e21*(ps+(1-ps)*v),Jphi_Am2=j))
    stamp['family']=row.family
    return stamp,prof,midplane

if __name__=='__main__':
    from types import SimpleNamespace
    df=pd.concat([pd.read_csv(OUT/f) for f in ('primary.csv','critical.csv','extra.csv','boundary.csv')])
    ids='Hill000_10 Smooth001_10 A003_10 A004_10 A006_10 A009_10 A023_10 A024_10 A043_10 P082_10 B001_25 B003_25 Ax04_15 Ax03_20 Ax09_20 Ax18_20 Ax01_15 Ax00_20 Ax12_20 CB1_p170_20 CB0_p150_20 CB0_p130_20 B0_p130 B0_p080 B0_p070 B0_p120'.split()
    tasks=[SimpleNamespace(**v) for v in df[df.case_id.isin(ids)].to_dict('records')]
    stats=[];profiles=[];fields=[]
    with ProcessPoolExecutor(max_workers=4) as pool:
        for a0,b,c in pool.map(audit,tasks):
            stats.append(a0);profiles.append(b);fields.append(c)
            print(a0['case_id'],a0['pde_relative'],a0['extended_D_min'],a0['extra_rays'],a0['edge_width_mm'],flush=True)
    write('verification.csv',stats)
    for name,l in [('profiles',profiles),('midplane',fields)]:
        pd.concat(l).to_csv(OUT/(name+'.csv'),index=False,float_format='%.11g')
