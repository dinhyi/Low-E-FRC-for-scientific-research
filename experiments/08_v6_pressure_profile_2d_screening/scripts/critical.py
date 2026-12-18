from gs import *
from scipy.optimize import root
from numpy.polynomial import Chebyshev
from scipy.interpolate import BPoly

class Critical:
    family='B'
    def __init__(self,w,ps,coef):
        self.w,self.ps=w,ps
        self.pars=[w,ps,*map(float,coef)]
        H=Chebyshev([0,*coef],domain=[w,1])
        self.l=H-H(1.)
        self.d=H.deriv()
        v=np.exp(self.l(w))
        self.bridge=BPoly.from_derivatives([0,w],[[ps,0.,0.],[v,v*self.d(w),v*(self.d(w)**2+self.d.deriv()(w))]])
        self.dbridge=self.bridge.derivative()
        x=np.linspace(0,1,401)
        a,b=self.sample(x)
        self.tbl=CubicSpline(x,a,bc_type=((1,0.),(1,b[-1])))
    def sample(self,u):
        k=np.clip(u,0,self.w)
        x=np.maximum(u,self.w)
        v=np.exp(self.l(x))
        return np.where(u<self.w,self.bridge(k),v),np.where(u<self.w,self.dbridge(k),v*self.d(x))
    def both(self,u):
        x=np.maximum(0.,u)
        return (self.tbl(x)-self.ps)/(1-self.ps),self.tbl(x,1)/(1-self.ps)

def critical(w,ps,m=6,n=88,k=14,init=None,verbose=False):
    # Collocate log p = const - gamma log |V'|. A zero constant is
    # determined by normalization at u=1. Iterate with a Powell hybrid root solve.
    x=w+(1-w)*(.5+.5*np.cos(np.pi*(np.arange(m+1)+.5)/(m+1)))
    def fit(z):return Chebyshev.fit(x,z,m,domain=[w,1]).coef[1:]
    if init is None:init=fit(np.log(ps+(1-ps)*np.expm1(1.5*x)/np.expm1(1.5)))
    def fun(coef):
        law=Critical(w,ps,coef)
        g=GS(law,1,n,k,tol=1e-10)
        G,T=g.geometry(x,96,.0008)
        return coef-fit(-gamma*np.log(T))
    sol=root(fun,init,options={'eps':1e-11,'xtol':1e-8,'maxfev':100})
    if verbose:print(sol.nfev,abs(sol.fun).max(),sol.x)
    if abs(sol.fun).max()>1e-6:raise ValueError(f'coupled residual {abs(sol.fun).max():.4g}')
    law=Critical(w,ps,sol.x)
    return GS(law,1,n,k),abs(sol.fun).max()
