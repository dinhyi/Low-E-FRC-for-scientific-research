from model import *
from scipy.optimize import minimize_scalar

def field(m,L,dx,B,**kw):
    r=np.arange(round(.8/dx)+1)*dx;z=np.arange(round(L/dx)+1)*dx
    R,Z=np.ix_(r,z)
    f=m.F(R,Z,L,B,**kw)
    # even in r,z
    def diff(g,i,odd=False):
        out=np.gradient(g,dx,axis=i,edge_order=2)
        if not odd:out[(slice(None),)*i+(0,)]=0.
        return out
    bz=2*f+R*diff(f,0)
    br=-R*diff(f,1)
    # centered second difference of F (not two successive first differences)
    d2=sum((np.roll(f,1,i)+np.roll(f,-1,i)-2*f)/dx**2 for i in range(2))
    d2[:,0]+=(f[:,1]-f[:,-1])/dx**2
    j=-(R*d2+3*diff(f,0))/mu/1e6
    j[-1,:]=0.;j[:,-1]=0.
    q=m.rho(R,Z)
    je=np.where(q>1.15,j,0.)
    g=np.hypot(diff(je,0),diff(je,1))
    mag=np.hypot(br,bz)
    return r,z,f,bz,br,j,je,g,mag,q

def optimize(m,L,dx=.0025,**kw):
    A=field(m,L,dx,0,**kw);C=field(m,L,dx,1,**kw)
    sel=(A[-1]>1.18)&(A[-1]<2.)
    def values(U):
        j=U[6]
        return np.array([j[sel]]+[c[sel] for c in np.gradient(j,dx)])
    u=values(A);v=values(C)-u
    def loss(B):
        j,g,h=u+B*v
        return max(abs(j).max()/REF[0],np.hypot(g,h).max()/REF[1])
    b=minimize_scalar(loss,bounds=(.1,.75),method='bounded',options=dict(xatol=1e-7))
    return b.x,b.fun
def metric(m,L,B,dx=.0025,**kw):
    r,z,f,bz,br,j,je,g,mag,q=field(m,L,dx,B,**kw)
    return np.array([abs(je).max(),g.max(),mag.max(),f[q>1.05].min()])
ref=Hill(1)
REF=metric(ref,.8,2*ref.f0)
if __name__=='__main__':
    print('ref',REF)
    m=Hill(1.5)
    for L in (1,1.12,1.2):
        b,loss=optimize(m,L)
        for B in [2*m.f0,b]:
            print(L,B,metric(m,L,B))

