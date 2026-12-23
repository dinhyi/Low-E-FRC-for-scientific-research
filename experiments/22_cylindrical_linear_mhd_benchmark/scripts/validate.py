"""M1 gates. Run this script before the project spectra."""
import json
import subprocess
import sys
import numpy as np
from scipy.linalg import eigh
from scipy.special import jv,jvp,jnp_zeros
from scipy.sparse.linalg import eigsh
from fem import Grid, Mode, table, OUT, mu, equilibria, wall

class Guide:
    rc = L = tau = rho_peak = 1.
    periodic = True
    def fields(self,r,z):
        zero = 0*r
        return dict(br=zero,bz=zero+np.sqrt(mu),brr=zero,brz=zero,bzr=zero,bzz=zero,
                    jp=zero,p=zero+.36/(5/3),rho=zero+1,u=zero)

def dispersion():
    rows = []
    for n in (1,2):
        for parity in ('even','odd'):
            g = Grid(Guide(),7,8,5).assemble(n,parity,5/3)
            W,K = g.W,g.K
            lam,V = eigh(W.toarray(),K.toarray())
            neg = np.sum(lam < -1e-9)
            assert not neg and lam.min()>-1e-9
            r,z = np.meshgrid(np.linspace(0,1,15),np.linspace(0,1,17),indexing='ij')
            k,h = np.pi,jnp_zeros(n,1)[0]
            co,si = np.cos(k*z),np.sin(k*z)
            if parity=='odd':
                co,si = si,-co
            roots = np.roots([1,-1.36*(k*k+h*h),.36*k*k*(k*k+h*h)])
            for label,ref in zip(('fast','slow','Alfven'),[*roots,k*k]):
                if label=='Alfven':
                    a = n*r**(n-1)*(1-r*r)*co
                    t,c = a-2*r**(n+1)*co,0*r
                else:
                    a = h*jvp(n,h*r)*co
                    t = n*jv(n,h*r)/np.maximum(r,1e-20)*co
                    t[0] = a[0]
                    c = .36*k*h*h/(.36*k*k-ref)*jv(n,h*r)*si
                target = np.zeros(len(lam)+1)
                target[g.k] = np.stack([a,t,c],-1)
                target = target[:-1]
                weight = (V.T@(K@target))**2/(target@(K@target))
                idx = weight.argmax()
                measured = lam[idx]
                # Verify the same branch using production sparse shift-invert.
                candidates = eigsh(W,k=6,M=K,sigma=measured*(1+1e-6),which='LM',
                                   v0=np.random.default_rng(22).normal(size=len(lam)),return_eigenvectors=False)
                value = min(candidates,key=lambda x:abs(x-measured))
                error = abs(np.sqrt(value/ref)-1)
                cluster = weight[abs(lam/ref-1)<.005].sum()
                assert error<.01 and cluster>.95
                rows.append(dict(n=n,parity=parity,branch=label,analytic=np.sqrt(ref),computed=np.sqrt(value),
                                 rel_error=error,projected_power=cluster,lambda_min=lam.min(),negatives=neg,
                                 ndof=len(lam)))
    table('guide.csv',rows)
    print('Guide max relative error',max(x['rel_error'] for x in rows))

def check(row):
    assert max(row['w_asym'],row['k_asym']) < 1e-12
    assert abs(row['rayleigh']-row['lambda0']) < 1e-8
    assert abs(row['sum_energy']-row['lambda0']) < 1e-8
    assert row['residual'] < 1e-7

def frc():
    rows = []
    def add(name,m,h,q,n,rc,conformal,path,parity='odd'):
        g = Grid(equilibria.get(name),m,h,q,rc,conformal).assemble(n,parity,5/3)
        row = dict(name=name,nr=m,nz=h,q=q,n=n,parity=parity,rc=rc,file=path,
                   **g.solve(1.2 if n==1 else 2.5,count=2))
        check(row)
        g.save(OUT/path,name,.1)
        row['normal_error'] = 0.
        if conformal:
            z = np.linspace(0,g.eq.L,251)
            R,dR = wall(g.eq,z,rc,True)
            a,t,c,*_ = Mode(OUT/path).eval(R,z)
            row['normal_error'] = np.max(abs(a-c*dR))/np.max(abs(g.x))
            assert row['normal_error'] < 1e-11
        rows.append(row)
        print(name,m,h,q,n,rc,round(row['gamma_Z'],6),flush=True)
        return row['gamma_Z']
    for q in (4,8):
        add('Hill',12,12,q,1,.8,False,'m1_ivp'+('_q8' if q==8 else '')+'.npz')
    rates = [add('Hill',m,m,6,1,.8,False,f'm1/grid_{m}.npz') for m in (12,20,32)]
    assert abs(rates[-1]/rates[-2]-1)<.03 and .7<rates[-1]<1.3
    for m in (12,20):
        for n,p in [(1,'odd'),(3,'odd'),(4,'odd'),(3,'even'),(4,'even')]:
            suffix = '' if p=='odd' else '_even'
            seq = [add('Sphere',m,2*m,6,n,r,True,f'm1/wall_{m}_{n}_{r}{suffix}.npz',p)
                   for r in (.8,.44,.424,.412,.404)]
            if n==1:
                assert .7 < seq[0] < 1.3 and seq[-1]/seq[0]<.60
            else:
                assert max(abs(np.array(seq)/seq[0]-1))<.10
    table('m1.csv',rows)

if __name__=='__main__':
    dispersion()
    frc()
    subprocess.run([sys.executable,'-B',str(OUT.parent/'scripts/ivp.py')],check=True)
    d = json.loads((OUT/'ivp.json').read_text())
    for run in (d,d['q8']):
        assert run['rel_error'] < .02 and run['velocity_overlap']>.99
        assert max(run['dt_rel'],run['window_rel'])<.001
    print('M1 PASS')
