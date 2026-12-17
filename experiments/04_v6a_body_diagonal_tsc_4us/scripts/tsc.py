"""V6-a. Periodic 160^3 nodal TSC weights. Preserve V5's exact nodal target."""
from pathlib import Path
import sys, json, hashlib
from contextlib import chdir, ExitStack
from dataclasses import replace
import numpy as np

EXP=Path(__file__).resolve().parents[1]
ROOT=EXP.parents[1]
sys.path.insert(0,str(ROOT))
from v5 import initial as old
import rotated
R=rotated.basis("body")
from balance_scan import _deposit
from hill import Hill, Q
from plotfile import read_plot, vismf_meta

N=160
DX=.01
# Node offsets relative to the left cell edge. 1/2 is the 1-D sampling weight.
STENCIL = (((-1,1),(0,22),(1,9)), ((0,9),(1,22),(2,1)))


def deposit(u):
    for axis in range(3):
        a=np.moveaxis(u,axis,0)
        u=np.zeros((len(a)//2,*a.shape[1:]))
        for g,pattern in enumerate(STENCIL):
            for off,w in pattern:
                u+=np.roll(a[g::2],off,axis=0)*(w/64.)
        u=np.moveaxis(u,0,axis)
    return u


def correction(residual):
    n=len(residual)
    # Eigenvalues of the periodic one-dimensional D D^T.
    k=2j*np.pi*np.arange(n)/n
    eig=sum(abs(sum((w/64.)*np.exp(-k*d) for d,w in pattern))**2 for pattern in STENCIL)
    assert eig.min()>0
    x,y,z=np.ix_(eig,eig,eig)
    u=np.fft.ifftn(np.fft.fftn(residual)/(x*y*z)).real
    for axis in range(3):
        a=np.moveaxis(u,axis,0)
        b=np.zeros((2*n,*a.shape[1:]))
        for g,pattern in enumerate(STENCIL):
            for off,w in pattern:
                b[g::2]+=np.roll(a,-off,axis=0)*(w/64.)
        u=np.moveaxis(b,0,axis)
    return u


def independent(n):
    # Direct evaluation of the piecewise quadratic at each physical particle site.
    from scipy.sparse import csr_matrix
    q=(np.arange(2*n)+.5)/2
    r=abs((np.arange(n)[:,None]-q+n/2)%n-n/2)
    return csr_matrix(.5*np.where(r<=.5,.75-r*r,.5*np.maximum(1.5-r,0)**2))


def reference(sites):
    mat=independent(len(sites)//2)
    a=sites
    for i in range(3):
        b=np.moveaxis(a,i,0)
        a=np.moveaxis((mat@b.reshape(len(b),-1)).reshape(-1,*b.shape[1:]),0,i)
    return a


def errors(u,v):
    assert u.shape==v.shape and np.isfinite(u).all() and np.all(v>0)
    diff=np.abs(u-v)
    return dict(points=u.size,absolute_max=float(diff.max()),max_relative=float((diff/v).max()),
                relative_l2=float(np.linalg.norm(diff)/np.linalg.norm(v)))


def solve():
    # Keep the same Poisson correction, density normalization and native edge fields.
    model=Hill()
    cic,fields,checks=rotated.arrays(model,N,"body")
    mean_B=np.array([u.mean() for u in fields[0]])
    np.testing.assert_allclose(mean_B,R[:,2]*model.report()["uniform_Bz_T"],atol=1e-12,rtol=0)
    checks.update(mean_B_T=mean_B.tolist(),basis=R.tolist())
    target=_deposit(cic,2)
    q=(np.arange(2*N)+.5)*DX/2-model.half_box
    x,y,z=np.ix_(q,q,q)
    tsc=model.density(*rotated.cylinder((x,y,z),R[:,2]))
    tsc+=correction(target-deposit(tsc))
    test=errors(reference(tsc),target)
    assert test['max_relative']<2e-14 and tsc.min()>.5*model.bg
    wrong=errors(deposit(cic),target)
    assert wrong['max_relative']>1e-4
    np.testing.assert_allclose(tsc,tsc.transpose(2,0,1),rtol=1e-11)
    return tsc,fields,target,dict(rotation=checks,nodal=test,min_m3=float(tsc.min()),max_m3=float(tsc.max()),
                               uncorrected_CIC_weights=wrong,total_ratio=float(tsc.sum()/cic.sum()))


def selftest():
    n=8
    a=independent(n).toarray()
    rng=np.random.default_rng(17)
    v=rng.standard_normal((n,)*3)
    pinv=a.T@np.linalg.inv(a@a.T)
    expected=np.einsum("ai,bj,ck,ijk->abc",pinv,pinv,pinv,v,optimize=True)
    np.testing.assert_allclose(correction(v),expected,atol=1.e-11,rtol=1.e-12)
    np.testing.assert_allclose(deposit(correction(v)),v,atol=1.e-13)
    # Check corner wrap and both subcell positions independently of the symmetric Hill model.
    probe=rng.random((2*n,)*3)
    np.testing.assert_allclose(deposit(probe),reference(probe),atol=2.e-15,rtol=0)
    tsc,fields,target,stats=solve()
    stats.update(small_inverse_max_abs=float(abs(expected-correction(v)).max()),
                 coulomb_m3=errors(deposit(tsc)*Q,target*Q))
    return stats


class BodyWriter(old.ParticleWriter):
    """Translate the local velocity samples to lab axes at each TSC quadrature site."""
    def add_particles(self, *, ux,uy,uz,**kw):
        u=R@np.stack((ux,uy,uz))
        np.testing.assert_allclose((u*u).sum(0),ux**2+uy**2+uz**2,rtol=3e-15)
        super().add_particles(ux=u[0],uy=u[1],uz=u[2],**kw)


def generate(out):
    tsc,fields,target,stats=solve()
    trial=replace(old.plan()["hill112"],cells=N,name="hill160",dt_ns=.5,sub=8,duration_ns=4000)
    out.mkdir()
    np.save(out/"target.npy",target*Q)
    files={idx: out/"block_{}{}{}.bin".format(*idx) for idx in old.BLOCKS}
    with chdir(out), ExitStack() as stack:
        streams={idx:stack.enter_context(f.open("xb")) for idx,f in files.items()}
        old.write_fields(streams,fields,N)
        del fields
        writer=BodyWriter(streams,N,Hill())
        old.inject_particles(writer,trial,tsc)
        assert writer.next_x==N
    loading=json.loads((out/"loading.json").read_text())
    assert loading["particles"]==N**3*64 and abs(loading["kinetic_eV"]-750)<1e-7
    assert max(map(abs,loading["bulk_proper_ms"]))<1e-7
    assert abs(loading["weight"]/target.sum()/DX**3-1)<1e-12
    stats["blocks"]={}
    for idx,path in files.items():
        assert path.stat().st_size==462848000
        h=hashlib.sha256()
        with path.open("rb") as stream:
            for buf in iter(lambda:stream.read(2**22),b""): h.update(buf)
        stats["blocks"][path.name]=h.hexdigest()
        block=np.memmap(path,mode="r",dtype="<f8",offset=9*80**3*8,shape=(80,80,80,8,13))
        w=block[...,0].reshape(80,80,80,2,2,2).transpose(0,3,1,4,2,5).reshape(160,160,160)
        sel=tuple(slice(160*i,160*(i+1)) for i in idx)
        np.testing.assert_allclose(w,tsc[sel]*(DX/2)**3/8,rtol=2e-15,atol=0)
        del w,block
    (out/"validation.json").write_text(json.dumps(stats,indent=2)+"\n")
    (out/"ready.txt").write_text("160\n")


if __name__=="__main__":
    if sys.argv[1]=="selftest":
        print(json.dumps(selftest(),indent=2))
    elif sys.argv[1]=="generate":
        generate(Path(sys.argv[2]).resolve())
    else:
        raise ValueError(sys.argv)
