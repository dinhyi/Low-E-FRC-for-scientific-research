"""Continuous Q2 displacement energy in the exp(+i*n*phi) convention. SI fields."""
from pathlib import Path
from dataclasses import dataclass
import csv
import numpy as np
from scipy.constants import mu_0 as mu
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import LinearOperator, eigsh, splu, norm
import equilibria

OUT = Path(__file__).resolve().parents[1] / 'results'
CLOSURES = dict(std=5/3, eff=14/9)

def table(file, rows):
    with (OUT/file).open('w', newline='', encoding='utf8') as f:
        w = csv.DictWriter(f, fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)

def basis(x):
    return (np.stack([x*(x-1)/2,1-x*x,x*(x+1)/2],-1),
            np.stack([x-.5,-2*x,x+.5],-1))

def shape(x, y):
    u,du = basis(x)
    v,dv = basis(y)
    def tensor(a,b):
        return (a[..., :,None]*b[..., None,:]).reshape((*x.shape,9))
    return tensor(u,v),tensor(du,v),tensor(u,dv)

def wall(eq, z, rc, conformal):
    if not conformal:
        return np.full_like(z, rc), np.zeros_like(z)
    # Vacuum dipole surface r²(1-a³/R³) = constant. dRwall/dz = Br/Bz.
    a = eq.a
    c = rc**2 - a**3/rc
    lo,hi = np.zeros_like(z),np.full_like(z,rc)
    for _ in range(48):
        r = (lo+hi)/2
        gt = r*r*(1-(a/np.hypot(r,z))**3) > c
        hi,lo = np.where(gt,r,hi),np.where(gt,lo,r)
    R = np.hypot(r,z)
    return r, -3*a**3*r*z/(2*R**5 + a**3*(r*r-2*z*z))

def mapped(geo,x,dr,dz):
    if geo is None:
        return x,dr,dz
    d,e,f = geo
    return ((x[0]+d*x[2],x[1],x[2]),
            (dr[0]+d*dr[2]+e*x[2],dr[1],dr[2]),
            (dz[0]+d*dz[2]+f*x[2],dz[1],dz[2]))

def geometry(eq,r,z,R,dR):
    b = {k:v.reshape(r.shape) for k,v in eq.fields(R.ravel(),z.ravel()).items()}
    d2 = (b['brz']+dR*(b['brr']-b['bzz']-dR*b['bzr']))/b['bz']
    return (r/R*dR,dR/R,r/R*(d2-dR**2/R))

def constraints(n,parity,nr,nz,periodic):
    # Mapping from independent unknowns. No trace penalties or large diagonal entries.
    k = np.arange((2*nr+1)*(2*nz+1)*3).reshape(2*nr+1,2*nz+1,3)
    k[-1,:,0] = -1
    if n == 1:
        k[0,:,1] = k[0,:,0]
        k[0,:,2] = -1
    else:
        k[0] = -1
    sym = slice(2) if parity=='odd' else 2
    k[:,0,sym] = -1
    k[:,-1,sym if periodic else slice(None)] = -1
    _,ix = np.unique(k,return_inverse=True)
    return ix.reshape(k.shape)-1

def magnetic(r,n,b,x,dr,dz):
    # Poloidal Q from curl(xi cross B); toroidal column divided by i.
    a,t,c = x
    ar,tr,cr = dr
    az,tz,cz = dz
    h,g = b['br'],b['bz']
    div = ar+cz+(a-n*t)/r
    qr = h*ar+g*az-a*b['brr']-c*b['brz']-h*div
    qt = h*(tr-t/r)+g*tz
    qz = h*cr+g*cz-a*b['bzr']-c*b['bzz']-g*div
    return qr,qt,qz,div

@dataclass
class Grid:
    eq: object
    nr: int
    nz: int
    q: int = 4
    rc: float = 0
    conformal: bool = False

    def __post_init__(self):
        if not self.rc:
            self.rc = self.eq.rc
        i,j = np.indices((self.nr,self.nz)).reshape(2,-1)
        self.el = (2*i[:,None]+np.repeat(np.arange(3),3),
                   2*j[:,None]+np.tile(np.arange(3),3))
        l,w = np.polynomial.legendre.leggauss(self.q)
        y,x = np.tile(l,self.q),np.repeat(l,self.q)
        v,vr,vz = shape(x,y)
        s = (i[:,None]+(1+x)/2)/self.nr
        z = self.eq.L*(j[:,None]+(1+y)/2)/self.nz
        R,dR = wall(self.eq,z,self.rc,self.conformal)
        r = s*R
        self.r,self.z = r,z
        self.geo = geometry(self.eq,r,z,R,dR) if self.conformal else None
        self.w = r*R*(self.eq.L/(4*self.nr*self.nz))*np.kron(w,w)
        self.N = np.broadcast_to(v,(*r.shape,9))
        self.Nr = vr*(2*self.nr/R[...,None])
        self.Nz = vz*(2*self.nz/self.eq.L)-(s*dR)[...,None]*self.Nr
        self.b = {k:v.reshape(r.shape) for k,v in self.eq.fields(r.ravel(),z.ravel()).items()}
        self.scale = self.eq.tau**2/self.eq.rho_peak

    def assemble(self,n,parity,G):
        assert n >= 1 and parity in ('even','odd')
        self.n,self.parity,self.G = n,parity,G
        k = self.k = constraints(n,parity,self.nr,self.nz,self.eq.periodic)
        ids = k[self.el].reshape(-1,27)
        def pack(M):
            row,col = np.broadcast_arrays(ids[:,:,None],ids[:,None,:])
            ok = (row>=0)&(col>=0)&(M!=0)
            return coo_matrix((M[ok],(row[ok],col[ok])),shape=(k.max()+1,)*2).tocsr()
        rho = self.b['rho']/self.eq.rho_peak
        K = (self.N.swapaxes(-1,-2)@(self.N*(rho*self.w)[...,None]))
        mass = np.kron(K,np.eye(3))
        if self.conformal:
            d = self.geo[0]
            cross = self.N.swapaxes(-1,-2)@(self.N*(rho*self.w*d)[...,None])
            mass[:,0::3,2::3] = cross
            mass[:,2::3,0::3] = cross
            mass[:,2::3,2::3] += self.N.swapaxes(-1,-2)@(self.N*(rho*self.w*d*d)[...,None])
        self.K = pack(mass)
        # The Hessian is a sum of signed Gram matrices from completing the
        # squares of Q and div. No transpose averaging of an assembled force.
        def comp(V):
            return tuple((V[...,None]*ei).reshape(*V.shape[:2],27) for ei in np.eye(3))
        def gram(A,w):
            return A.swapaxes(-1,-2)@(w*A)
        mats = []
        for start in range(0,len(ids),160):
            sl = slice(start,start+160)
            b = {key:v[sl,...,None] for key,v in self.b.items()}
            w = self.w[sl,...,None]*self.scale
            geo = tuple(v[sl,...,None] for v in self.geo) if self.conformal else None
            x,xr,xz = mapped(geo,comp(self.N[sl]),comp(self.Nr[sl]),comp(self.Nz[sl]))
            qr,qt,qz,D = magnetic(self.r[sl,...,None],n,b,x,xr,xz)
            J,p = b['jp'],G*b['p']
            A,C = -J*x[2],J*x[0]
            P = C*b['bz']+A*b['br']
            M = gram(qr-.5*mu*A,w/mu)+gram(qz-.5*mu*C,w/mu)+gram(qt,w/mu)
            M += gram(D+P/(2*p),w*p)-gram(P,w/(4*p))
            M -= gram(A,w*mu/4)+gram(C,w*mu/4)
            mats.append(M)
        self.W = pack(np.concatenate(mats))
        return self

    def vector(self,x):
        return np.append(x,0.)[self.k]

    def energies(self,x):
        # Independent uncompleted terms and polarizations on the quadrature grid.
        xe = self.vector(x)[self.el]
        v,xr,xz = mapped(self.geo,*[(N@xe).transpose(2,0,1) for N in (self.N,self.Nr,self.Nz)])
        a,t,c = v
        b,w = self.b,self.w
        qr,qt,qz,D = magnetic(self.r,self.n,b,v,xr,xz)
        br,bz,J = b['br'],b['bz'],b['jp']
        B = np.hypot(br,bz)
        para = np.divide(qr*br+qz*bz,B,out=np.zeros_like(B),where=B!=0)
        mass = np.sum(w*b['rho']*(a*a+c*c+t*t))
        def integral(f):
            return np.sum(w*f)*self.eq.tau**2/mass
        terms = dict(bend=integral((qr**2+qt**2+qz**2-para**2)/mu),
                     bcomp=integral(para**2/mu),pcomp=integral(self.G*b['p']*D*D),
                     gradp=integral(J*(a*bz-c*br)*D),current=integral(J*(c*qr-a*qz)))
        terms['sum_energy'] = sum(terms.values())
        for tag,f in zip(('r','phi','z'),v):
            terms['kin_'+tag] = np.sum(w*b['rho']*f*f)/mass
        terms['external_mass_share'] = np.sum(w*b['rho']*(a*a+c*c+t*t)*(b['u']<=0))/mass
        return terms

    def solve(self,seed=1.,count=3):
        # Certify a left shift via positive pivots of a symmetric-permutation
        # factorization; no numerical row interchanges allowed.
        W,K = self.W,self.K
        sigma = -seed
        for i in range(20):
            lu = splu((W-sigma*K).tocsc(),permc_spec='MMD_AT_PLUS_A',
                      diag_pivot_thresh=0.,options={'SymmetricMode':True,'Equil':False})
            if np.array_equal(lu.perm_r,lu.perm_c) and lu.U.diagonal().min()>0:
                break
            sigma *= 2
        else:
            raise ArithmeticError('No verified shift left of spectrum')
        inv = LinearOperator(K.shape,matvec=lu.solve,dtype=float)
        ev,V = eigsh(W,k=count,M=K,sigma=sigma,which='LM',OPinv=inv,
                     tol=2e-10,v0=np.random.default_rng(22).normal(size=K.shape[0]))
        x = V[:,0]
        y,m = W@x,K@x
        ray = x@y/(x@m)
        self.ev,self.x = ev,x
        self.gamma = np.sqrt(max(0,-ev[0]))/self.eq.tau
        return dict(dof=len(x),shift=sigma,w_asym=norm(W-W.T)/norm(W),k_asym=norm(K-K.T)/norm(K),
                    lambda0=ev[0],lambda1=ev[1] if count>1 else None,rayleigh=ray,
                    residual=np.linalg.norm(y-ev[0]*m)/np.linalg.norm(m),
                    gamma=self.gamma,gamma_tau=self.gamma*self.eq.tau,
                    gamma_Z=self.gamma*self.eq.tau*self.eq.zs/self.eq.a,**self.energies(x))

    def save(self,path,name,bg):
        path.parent.mkdir(parents=True,exist_ok=True)
        np.savez_compressed(path,name=name,n=self.n,parity=self.parity,G=self.G,bg=bg,
            rc=self.rc,L=self.eq.L,conformal=self.conformal,q=self.q,
            gamma=self.gamma,ev=self.ev,x=self.vector(self.x))

class Mode:
    def __init__(self,path):
        with np.load(path) as f:
            self.__dict__.update({k:(v.item() if v.ndim==0 else v) for k,v in f.items()})
        self.eq = equilibria.get(self.name,self.bg)
        self.nr,self.nz = np.array(self.x.shape[:2])//2

    def eval(self,r,z):
        r,z = np.broadcast_arrays(r,z)
        flat = r.shape
        r,z = r.ravel(),z.ravel()
        R,dR = wall(self.eq,abs(z),self.rc,self.conformal)
        ok = (r>=0)&(r<=R)&(abs(z)<=self.L)
        out = np.zeros((8,len(r)))
        r = np.maximum(r[ok],1.e-10)
        R,dR,z = R[ok],dR[ok],z[ok]
        s,h = r/R,abs(z)/self.L
        i,j = np.minimum((s*self.nr).astype(int),self.nr-1),np.minimum((h*self.nz).astype(int),self.nz-1)
        V,Vr,Vz = shape(2*(s*self.nr-i)-1,2*(h*self.nz-j)-1)
        Vr *= (2*self.nr/R)[:,None]
        Vz = Vz*(2*self.nz/self.L)-(s*dR)[:,None]*Vr
        xe = self.x[2*i[:,None]+np.repeat(np.arange(3),3),2*j[:,None]+np.tile(np.arange(3),3)]
        geo = geometry(self.eq,r,abs(z),R,dR) if self.conformal else None
        x,xr,xz = mapped(geo,*[np.einsum('ij,ijk->ki',N,xe) for N in (V,Vr,Vz)])
        a,t,c = x
        b = self.eq.fields(r,abs(z))
        qr,qt,qz,_ = magnetic(r,self.n,b,x,xr,xz)
        sign = np.where(z<0,-1.,1.)
        p = sign if self.parity=='odd' else 1.
        out[:,ok] = [a*p,t*p,c*p*sign,qr*p*sign,qt*p*sign,qz*p,b['br']*sign,b['bz']]
        return tuple(out.reshape((8,*flat)))
