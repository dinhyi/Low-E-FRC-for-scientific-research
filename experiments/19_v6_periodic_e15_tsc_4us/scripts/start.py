"""160x160x240 projected force, periodic TSC and matched velocity cells."""
from pathlib import Path
import numpy as np, sys, json, hashlib,itertools
from contextlib import ExitStack
from model import Hill,mu,e,mp
from scipy.sparse import csr_matrix
N=(160,160,240);h=.01
M=Hill(1.5)
Bfar=2*Hill(1).f0
def curl(b,d):
    diff=lambda t,i:(np.roll(t,-d,i)-t)/(d*h)
    return [diff(b[k],j)-diff(b[j],k) for j,k in [(1,2),(2,0),(0,1)]]
def avg(t,i,d):return (t+np.roll(t,-d,i))*.5
def fields():
    x,y,z=X=np.ix_(*[np.arange(-n//2-4,n//2+4)*h for n in N])
    C=[u+h/2 for u in X]
    sl=(slice(4,-4),)*3
    b=curl([-y*M.F(np.hypot(x+h/2,y),z,1.2,Bfar),x*M.F(np.hypot(x,y+h/2),z,1.2,Bfar),0*z],1)
    V=M.V(np.hypot(*C[:2]),C[2])
    H=[]
    for i in range(3):
        P=C.copy();P[i]=X[i]
        H.append(np.where(M.rho(np.hypot(*P[:2]),P[2])>1.15,(b[i]-(V-np.roll(V,1,i))/h)/mu,0))
    ext=curl(H,-1)
    jp=curl([u-mu*v for u,v in zip(b,H)],-1)
    J=[avg(u,i,-1)/mu for i,u in enumerate(jp)]
    B=[avg(avg(u,(i+1)%3,-1),(i+2)%3,-1) for i,u in enumerate(b)]
    F=[avg(J[j]*B[k]-J[k]*B[j],i,1)[sl].copy() for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]]
    raw=M.density(np.hypot(x,y),z)[sl]
    E=[750*np.log(np.roll(raw,-1,i)/raw)/h for i in range(3)]
    return [u[sl].copy() for u in b]+E+[u[sl].copy() for u in ext],F

def mat(n):
    r=abs((np.arange(n)[:,None]-(np.arange(2*n)+.5)/2+n/2)%n-n/2)
    return csr_matrix(.5*np.where(r<=.5,.75-r*r,.5*np.maximum(1.5-r,0)**2))
def op(arr,transpose=False):
    for i,n in enumerate(N):
        u=np.moveaxis(arr,i,0)
        d=mat(n)
        if transpose:d=d.T
        arr=np.moveaxis((d@u.reshape(len(u),-1)).reshape(-1,*u.shape[1:]),0,i)
    return arr
def solve(F):
    div=sum((f-np.roll(f,1,i))/h for i,f in enumerate(F))
    denom=sum(np.ix_(*[-4*np.sin(np.pi*np.arange(n)/n)**2/h**2 for n in N]))
    denom[0,0,0]=1.
    T=np.fft.ifftn(np.fft.fftn(div)/denom).real/(900*e)
    x,y,z=np.ix_(*[(np.arange(2*n)+.5-n)*.005 for n in N])
    den=M.density(np.hypot(x,y),z)
    T+=den.mean()-T.mean()
    eig=[]
    for n in N:
        d=mat(n);eig.append(np.fft.fft((d@d.T).toarray()[0]).real)
    l,m,r=np.ix_(*eig)
    den+=op(np.fft.ifftn(np.fft.fftn(T-op(den))/(l*m*r)).real,True)
    err=float(np.max(abs(op(den)-T)/T))
    assert den.min()>1e20 and T.min()>1e20 and err<2e-14
    residual=sum(np.sum((f-900*e*(np.roll(T,-1,i)-T)/h)**2) for i,f in enumerate(F))
    return den,T,dict(force_L2=float(np.sqrt(residual/sum(np.sum(f*f) for f in F))),TSC_max_rel=err,min_target=float(T.min()))
def generate(out):
    out.mkdir()
    fields9,F=fields()
    den,T,stats=solve(F)
    np.save(out/'target.npy',T*e)
    print(stats,flush=True)
    del F
    rng=np.random.default_rng(17);ends=np.random.default_rng([17,19])
    total=ke=0.
    paths={i:out/('block_%d%d%d.bin'%i) for i in itertools.product(range(2),repeat=3)}
    def write(f,u,shape):
        assert u.shape==shape,(f.name,u.shape,shape)
        a=np.ascontiguousarray(u,dtype='<f8')
        assert f.write(memoryview(a).cast('B'))==a.nbytes
    with ExitStack() as st:
        streams={idx:st.enter_context(f.open('xb')) for idx,f in paths.items()}
        for idx,f in streams.items():
            sl=tuple(slice(k*n//2,(k+1)*n//2) for k,n in zip(idx,N))
            for u in fields9:write(f,u[sl],(80,80,120))
            assert f.tell()==9*80*80*120*8,f.tell()
        for i in range(160):
            # Same 2-site x slab per RNG draw as V4/V5, independent sequence for the ends.
            raw=np.empty((2,320,480,4,3))
            for j in range(3):
                raw[:,:,80:400,:,j]=rng.standard_normal((2,320,320,4))
                raw[:,:,:80,:,j]=ends.standard_normal((2,320,80,4))
                raw[:,:,400:,:,j]=ends.standard_normal((2,320,80,4))
            def cells(v):
                return v.reshape(2,160,2,240,2,-1).transpose(1,3,0,2,4,5).reshape(160,240,8,-1)
            u=cells(raw).reshape(-1,32,3)
            w=cells(den[2*i:2*i+2])*(h/2)**3/8
            ww=np.repeat(w.reshape(-1,8),4,1)
            v2=(u*u).sum(axis=2)
            u*=(1+.01327319*(v2-5)+.00085672*(v2**2-14*v2+35))[...,None]
            val,vec=np.linalg.eigh(u.swapaxes(1,2)@((ww/ww.sum(axis=1,keepdims=True))[...,None]*u))
            assert val.min()>1e-8
            v=(u@((vec/np.sqrt(val[:,None,:]))@vec.swapaxes(1,2)))*np.sqrt(750*e/mp)
            total+=8*w.sum();ke+=2*np.sum((v*v).sum(2)*ww)
            block=np.concatenate([w,v.reshape(160,240,8,12)],axis=3)
            for j,k in itertools.product(range(2),repeat=2):
                f=streams[i//80,j,k]
                write(f,block[80*j:80*(j+1),120*k:120*(k+1)],(80,120,8,13))
                assert f.tell()==(9*80+(i%80+1)*104)*80*120*8,(i,j,k,f.tell())
    stats.update(weight=float(total),kinetic_eV=float(ke*mp/(3*e*total)),blocks={})
    assert abs(total/T.sum()/h**3-1)<1e-12 and abs(stats['kinetic_eV']-750)<1e-7
    for f in paths.values():
        assert f.stat().st_size==80*80*120*(9+8*13)*8,(f,f.stat().st_size)
        with f.open('rb') as s: stats['blocks'][f.name]=hashlib.file_digest(s,'sha256').hexdigest()
    (out/'loading.json').write_text(json.dumps(stats,indent=2))
    (out/'ready.txt').write_text('FRC19 160 160 240\n')
if __name__=='__main__':generate(Path(sys.argv[1]))
