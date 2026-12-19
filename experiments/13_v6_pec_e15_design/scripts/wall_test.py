"""Local proxy, not an EB simulation. Bare node TSC without cut-cell weights or image charges."""
from pathlib import Path
import numpy as np
import csv
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import cg
out=Path(__file__).resolve().parents[1]/'results'
rw=float(list(csv.DictReader((out/'equilibria.csv').open()))[-1]['rw_m'])
def test(dx):
    m=round(.64/dx)
    x=np.arange(-m,m+1)*dx; xp=(np.arange(-2*m,2*m)+.5)*dx/2
    rr=np.hypot(x[:,None],x[None,:])
    inside=rr<rw
    part=np.hypot(xp[:,None],xp[None,:])<rw
    ci,cj=np.nonzero(part)
    q=np.arange(len(ci))
    # TSC weights, nodes at integer positions. Uniform z cancels.
    rows=[];cols=[];vals=[]
    for i in (-1,0,1):
        for j in (-1,0,1):
            ix=(ci+1)//2+i;iy=(cj+1)//2+j
            h=lambda t:np.where(abs(t)<.5,.75-t*t,.5*(1.5-abs(t))**2)
            rows.append(ix*len(x)+iy);cols.append(q)
            vals.append(.25*h(ix-(ci+.5)*.5)*h(iy-(cj+.5)*.5))
    mat=coo_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),
                   shape=(rr.size,len(q))).tocsr()
    assert np.max(abs(np.asarray(mat.sum(axis=0))-.25))<1.e-14
    raw=(mat@np.ones(len(q))).reshape(rr.shape)
    assert abs(raw[rr<rw-3*dx]-1).max()<1e-13
    # Attempt the old minimum-norm inverse restricted to interior nodes.
    D=mat[inside.ravel(),:]
    import inspect
    opts={'rtol' if 'rtol' in inspect.signature(cg).parameters else 'tol':1e-13}
    lam,info=cg(D@D.T,1.-raw[inside],maxiter=500,**opts)
    assert info==0
    weight=1.+D.T@lam
    after=(mat@weight).reshape(rr.shape)
    strip=inside&(rr>=rw-dx)
    return dict(dx_mm=dx*1000,strip_nodes=int(strip.sum()),raw_min=raw[strip].min(),
                raw_mean=raw[strip].mean(),below_floor=int((raw[strip]<.5).sum()),
                raw_outside_pct=100*raw[~inside].sum()/raw.sum(),
                weight_min=weight.min(),weight_max=weight.max(),
                correction_mass_change_pct=100*(weight.mean()-1),
                corrected_max_inside_error=abs(after[inside]-1).max(),
                corrected_outside_pct=100*after[~inside].sum()/after.sum())
records=[test(h) for h in [.01,.005]]
with (out/'wall_test.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,list(records[0]));w.writeheader();w.writerows(records)
print((out/'wall_test.csv').read_text())
