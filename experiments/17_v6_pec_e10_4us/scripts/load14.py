"""Periodic axial solution and TSC wall with exact particle mass at fixed sites."""
import numpy as np
from pathlib import Path
from scipy.interpolate import RectBivariateSpline
from scipy.constants import elementary_charge as qe, m_p, mu_0
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
import sys,json,itertools
here=Path(__file__).resolve().parent
rw=.521894377364455
dx=.01
N=(128,128,160)
x,y,z=[(np.arange(n)-n/2)*dx for n in N]
bg=2.e20
T=((( -1,1),(0,22),(1,9)),((0,9),(1,22),(2,1)))
def deposit(u):
    for axis in range(3):
        a=np.moveaxis(u,axis,0)
        u=np.zeros((len(a)//2,*a.shape[1:]))
        for g,pattern in enumerate(T):
            for off,w in pattern:u+=np.roll(a[g::2],off,axis=0)*(w/64.)
        u=np.moveaxis(u,0,axis)
    return u
def correction(res):
    eig=[]
    for n in res.shape:
        k=2j*np.pi*np.arange(n)/n
        eig.append(sum(abs(sum((w/64.)*np.exp(-k*d) for d,w in pat))**2 for pat in T))
    a,b,c=np.ix_(*eig)
    u=np.fft.ifftn(np.fft.fftn(res)/(a*b*c)).real
    for axis in range(3):
        a=np.moveaxis(u,axis,0)
        b=np.zeros((2*len(a),*a.shape[1:]))
        for g,pat in enumerate(T):
            for off,w in pat:b[g::2]+=np.roll(a,-off,axis=0)*(w/64.)
        u=np.moveaxis(b,0,axis)
    return u
def wall():
    xp=(np.arange(256)-127.5)*dx/2
    # AMReX interpolates its nodal EB distance on insertion, even for reflecting walls.
    # Exclude sites inside a 0.30 mm uncertainty band; keep the true cylinder mass.
    part=np.hypot(xp[:,None],xp[None,:])<rw-.00030
    i,j=np.nonzero(part)
    def mat(v):
        return [((v+1)//2+h,np.where(v%2==0,l,r)/64.) for h,l,r in ((-1,1,9),(0,22,22),(1,9,1))]
    rows=[];vals=[]
    for a,w in mat(i):
        for b,t in mat(j):
            rows.append(a*128+b);vals.append(w*t)
    D=coo_matrix((np.concatenate(vals),(np.concatenate(rows),np.tile(np.arange(len(i)),9))),shape=(128**2,len(i))).tocsr()
    # Require exact uniform density at nodes at least 0.6 dx inside. Conserve mass.
    r=np.hypot(x[:,None],y[None,:])
    A=D[(r<=rw-.006).ravel()]
    G=A@A.T
    lam=spsolve(G,1-A@np.ones(len(i)))
    dw=A.T@lam
    null=np.ones(len(i))-A.T@spsolve(G,A@np.ones(len(i)))
    mass=np.pi*(rw/(dx/2))**2
    w=1+dw-null*((dw.sum()+len(i)-mass)/null.sum())
    assert w.min()>0 and np.max(abs(A@w-1))<1e-11 and abs(w.sum()/mass-1)<1e-13
    raw=part.astype(float);mod=raw.copy();mod[part]=w
    print('wall',len(i),w.min(),w.max(),w.mean())
    return raw,mod
def roll(a,i):return np.roll(a,-1,axis=i)
def make():
    geo=np.load(here/'periodic.npz')
    K,M=float(geo['K_T']),float(geo['M'])
    field=RectBivariateSpline(geo['r_m'],geo['z_m'],geo['F'])
    def sample(X,Y,Z):
        r=np.hypot(X[:,None],Y[None,:])
        rr,ix=np.unique(r,return_inverse=True)
        zz,jx=np.unique(abs(Z),return_inverse=True)
        f=field(np.minimum(rr,rw),zz) if np.all(rr<=rw) else field.ev(np.minimum(rr[:,None],rw),zz[None,:])
        # Smooth extrapolation of the vacuum potential over the exterior stencil.
        dr=np.maximum(0,rr-rw)[:,None]
        f+=dr*(field(rw,zz,dx=1)+.5*dr*field(rw,zz,dx=2))
        return f[ix.ravel()].reshape(*r.shape,-1)[:,:,jx],r[:,:,None]
    f,r=sample(x,y,z)
    target=bg*(1+9*np.maximum(0,(r/.4)**2*f/M)*(r<rw))
    X=(np.arange(256)-127.5)*dx/2;Z=(np.arange(320)-159.5)*dx/2
    fp,rp=sample(X,X,Z)
    sites=bg*(1+9*np.maximum(0,(rp/.4)**2*fp/M)*(rp<rw))
    del fp
    sites+=correction(target-deposit(sites))
    # Redistribute in the exact TSC deposition null space, without changing density.
    print('before',sites.min()/bg,np.sum(sites<=0))
    for iteration in range(10):
        if sites.min()>.01*bg:break
        lift=np.maximum(.05*bg-sites,0.)
        sites+=lift-correction(deposit(lift))
        del lift
    print('after',sites.min()/bg,iteration,np.max(abs(deposit(sites)-target))/bg)
    assert sites.min()>0 and np.max(abs(deposit(sites)-target))<1e-11*bg
    raw,w=wall()

    sites+=bg*(w-1)[:,:,None]
    sites[raw==0]=0
    assert sites.min()>=0
    assert np.max(abs((deposit(sites)-target)[r[:,:,0]<rw-.02]))<1e-9*bg
    ax=K*y[None,:,None]*sample(x+.005,y,z)[0]
    # Exterior-only continuation. Keep interior, staircase and all stencil halos bit-identical.
    # A constant Bguide has a nonperiodic affine A. Correct its two seam differences below.
    guide=2*float(geo['psi_Wb_per_rad'][-1].mean())/rw**2
    rr=np.hypot(x[:,None]+.005,y[None,:])[:,:,None]
    q=np.clip((rr-rw-.045)/(.625-rw-.045),0,1)
    taper=q**3*(10-15*q+6*q*q)
    ax=ax*(1-taper)-.5*guide*y[None,:,None]*taper
    ay=-ax.transpose(1,0,2)
    B=[-(roll(ay,2)-ay)/dx,(roll(ax,2)-ax)/dx,(roll(ay,0)-ay-roll(ax,1)+ax)/dx]
    B[2][-1,:,:]+=64*guide
    B[2][:,-1,:]+=64*guide
    print("B peak",max(abs(t).max() for t in B));assert max(abs(t).max() for t in B)<1.1
    # All edge electric fields near the staircase start at zero.
    E=[750*np.log(roll(target,i)/target)/dx for i in range(3)]
    return B,E,sites,raw,w
def draw(slab,rng):
    m=slab.shape[0]//2
    w=slab.reshape(m,2,128,2,160,2).transpose(0,2,4,1,3,5).reshape(-1,8)
    p=np.repeat(w,4,axis=1);p[p.sum(axis=1)==0]=1
    p/=p.sum(axis=1,keepdims=True)
    u=rng.standard_normal((len(w),32,3))
    v=(u*u).sum(axis=2)
    u*=(1+.01327319*(v-5)+.00085672*(v**2-14*v+35))[...,None]
    val,vec=np.linalg.eigh(u.swapaxes(1,2)@(p[...,None]*u))
    assert val.min()>1e-12
    u=u@((vec/np.sqrt(val[:,None,:]))@vec.swapaxes(1,2))
    rec=np.empty((len(w),8,13))
    rec[...,0]=w*dx**3/64
    rec[...,1:]=u.reshape(-1,8,12)*np.sqrt(750*qe/m_p)
    return rec.reshape(m,128,160,8,13)
def generate(out):
    out.mkdir()
    B,E,sites,raw,w=make()
    den=deposit(sites)
    np.save(out/'target.npy',den)
    np.save(out/'raw.npy',deposit(np.broadcast_to(bg*raw[:,:,None],sites.shape))[:,:,0])
    rng=np.random.default_rng(17)
    zero=np.zeros(N)
    for i in itertools.product(range(2),repeat=3):
        sl=tuple(slice(j*n//2,(j+1)*n//2) for j,n in zip(i,N))
        path=out/('block_%d%d%d.bin'%i)
        with path.open('xb') as stream:
            for f in B+E+[zero]*3:f[sl].copy().tofile(stream)
    for k in range(0,128,4):
        rec=draw(sites[2*k:2*k+8],rng)
        for i,j in itertools.product(range(2),repeat=2):
            with (out/('block_%d%d%d.bin'%(k//64,i,j))).open('ab') as stream:
                rec[:,i*64:i*64+64,j*80:j*80+80].copy().tofile(stream)
    count=int(np.count_nonzero(sites)*8)
    stats=dict(count=count,weight=float(sites.sum()*dx**3/8),wall_min=float(w[raw>0].min()),wall_max=float(w.max()))
    (out/'stats.json').write_text(json.dumps(stats))
    (out/'ready.txt').write_text('128 '+str(count))
    print(stats)
if __name__=='__main__':generate(Path(sys.argv[1]))
