"""Geometry, density moments and axial high-frequency RMS in each equilibrium frame."""
from analysis import *
from diagnose import crossing
from axial_spectrum import spectrum

def geometry(a,B,R):
    s=np.linspace(0,.58,241)
    th=np.arange(128)*2*np.pi/128
    def bz(x,y,z):
        idx=(np.einsum('ij,j...->i...',R,np.array(np.broadcast_arrays(x,y,z)))-a[0])/(a[1]-a[0])
        return sum(c*map_coordinates(v,idx,order=1) for c,v in zip(R[:,2],B))
    data=bz(s[:,None]*np.cos(th),s[:,None]*np.sin(th),0).mean(1)
    rs=crossing(s,cumulative_trapezoid(data*s,s,initial=0),.4)
    zp,zm=[crossing(s,bz(0,0,t*s),.4) for t in [1,-1]]
    return dict(rs_m=rs,z_plus_m=zp,z_minus_m=zm,elongation=(zp+zm)/(2*rs) if zp and zm and rs else None)

def shape(a,rho,R):
    p=np.ix_(a,a,a)
    mask=sum(t*t for t in p)<.44**2
    w=rho[mask]/v4.Q-2.e20
    xyz=R.T@np.stack([t[mask] for t in np.broadcast_arrays(*p)])
    xyz-=(xyz@w/w.sum())[:,None]
    m=(xyz*w)@xyz.T/w.sum()
    values,V=np.linalg.eigh(m)
    x,y,z=V[:,0]
    return dict(tilt_deg=np.degrees(np.arctan2(np.hypot(x,y),abs(z))),
        ellipse_pct=100*np.hypot(m[0,0]-m[1,1],2*m[0,1])/(m[0,0]+m[1,1]),
        gap_m2=values[1]-values[0])

def ring(a,B,R):
    x,y=np.meshgrid(a,a,indexing='ij')
    r=np.hypot(x,y)
    m=(r>=.60)&(r<.64)
    z=a[abs(a)<.24]
    pts=np.stack(np.broadcast_arrays(x[m,None],y[m,None],z))
    idx=(np.einsum('ij,j...->i...',R,pts)-a[0])/(a[1]-a[0])
    if np.array_equal(R,np.eye(3)):
        return np.stack([b[m][:,abs(a)<.24] for b in B[:2]])
    return np.einsum("ji,j...->i...",R[:,:2],np.stack([map_coordinates(b,idx,order=3) for b in B]))

def extra(tag,path,out):
    rows=[]
    R=basis("body" if tag=="body" else "z")
    for ns in [0,1600,2400,3200,4000]:
        a,f=raw_frame(TRIAL,ns,path,NAMES[:4])
        B=[f[k] for k in NAMES[:3]]
        ring_b=ring(a,B,R)
        if not ns:ref=ring_b
        row=dict(axis=tag,time_ns=ns,**geometry(a,B,R),**shape(a,f["rho"],R))
        row["short_mT"]=1000*spectrum(ring_b-ref)[1] if ns else 0.
        rows.append(row)
    write(out,tag+'_shape.csv',rows)
    print(rows[-1])

if __name__=="__main__":
    out=EXP/'analysis'
    out.mkdir(exist_ok=True)
    extra(sys.argv[1],Path(sys.argv[2]),out)
