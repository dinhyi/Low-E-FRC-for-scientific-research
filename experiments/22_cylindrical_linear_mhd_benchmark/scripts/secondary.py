"""Exploratory comparison. Uniformly test second roots in the eight matched sectors."""
import csv
import numpy as np
from scipy.sparse.linalg import splu, eigsh
from fem import Grid, Mode, table, OUT
from compare import compare, geometry, summarize, direct
from energy import decompose

def main():
    with (OUT/'spectrum.csv').open() as f:
        sectors = [r for r in csv.DictReader(f) if r['closure']=='std' and
                   ((r['name'] in ('A18','Smooth','Hill') and r['n']=='4')
                    or (r['name']=='A18' and r['n']=='2'))]
    counts,answers,overlaps = [],[],[]
    for row in sectors:
        mode = Mode(OUT/row['file'])
        name,n,p = mode.name,mode.n,mode.parity
        g = Grid(mode.eq,mode.nr,mode.nz,mode.q,mode.rc).assemble(n,p,mode.G)
        W,K = g.W,g.K
        lu = splu((W+.01*K).tocsc(),permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0.,
                  options={'SymmetricMode':True,'Equil':False})
        assert np.array_equal(lu.perm_r,lu.perm_c)
        pivots = lu.U.diagonal()
        neg = int((pivots<0).sum())
        assert min(abs(pivots)) > 1e-12 and neg>0
        counts.append(dict(name=name,n=n,parity=p,roots_below_minus_001=neg,
                           min_abs_pivot=min(abs(pivots)),has_second=int(neg>1)))
        if neg<2:
            continue
        ev,V = eigsh(W,k=2,M=K,sigma=float(row['shift']),which='LM',tol=1e-10,
                     v0=np.random.default_rng(23).normal(size=W.shape[0]))
        np.testing.assert_allclose(ev[0],mode.ev[0],rtol=1e-8)
        assert ev[1]<-.01
        x = V[:,1]
        residual = np.linalg.norm(W@x-ev[1]*(K@x))/np.linalg.norm(K@x)
        assert residual<1e-7 and abs(V[:,0]@(K@x))<1e-10
        g.ev,g.x = ev[1:],x
        g.gamma = np.sqrt(-ev[1])/mode.eq.tau
        file = f'second/{name}_{n}_{p}_second.npz'
        g.save(OUT/file,name,.1)
        model = Mode(OUT/file)
        geom = geometry(model.eq)
        st = summarize(direct(model),geom,odd=p=='odd')[0]
        rec = dict(name=name,n=n,parity=p,file=file,rank=2,lambda_second=ev[1],
                   gamma=g.gamma,gamma_tau=np.sqrt(-ev[1]),gamma_Z=np.sqrt(-ev[1]),
                   residual=residual,**g.energies(x),**decompose(model,g),**st)
        answers.append(rec)
        overlaps.extend(compare(rec,model,geom))
        print(file,g.gamma,flush=True)
    assert len(counts)==8
    table('inertia.csv',counts)
    table('secondary.csv',answers)
    table('overlap_second.csv',overlaps)

if __name__=='__main__':
    main()
