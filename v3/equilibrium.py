"""Smooth free-boundary Grad-Shafranov solution and periodic continuation."""
from functools import lru_cache
from pathlib import Path
import sys
import numpy as np
from scipy.interpolate import RectBivariateSpline
from scipy.special import eval_legendre

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0,str(ROOT / "v1"))
from hill import Hill, MU, Q
from solver import solve, basis, profile, slope

DEFAULTS = dict(width=.60, shaped=True, resolution=480, count=32)


@lru_cache(maxsize=1)
def tables(width, shaped, resolution, count):
    sol = solve(width, shaped, resolution, count)
    s, ell, A = sol["s"], sol["ell"], sol["A"]
    # Extend decaying multipoles through the screening region. Even extension
    # at s=0 suppresses first derivative interpolation errors at the origin.
    ss = np.arange(-3, 2*resolution+1)/resolution
    q = np.abs(ss)
    full = A[np.minimum(np.abs(np.arange(-3,2*resolution+1)),len(s)-1)].copy()
    full[q>s[-1]] = A[-1]*(s[-1]/q[q>s[-1],None])**(ell+3)
    mu = -np.cos(np.linspace(0,np.pi,16*count+1))
    potential = RectBivariateSpline(ss,mu,full@basis(mu,ell).T,kx=3,ky=3)
    # Unscreened, source-free continuation for the applied current. All grid
    # faces using this continuation lie outside the equilibrium current.
    rv = np.arange(resolution,4*resolution+1)/resolution
    tail = A[-1]*(s[-1]/rv[:,None])**(ell+3)
    scalar = (tail*(ell+1)*rv[:,None])@eval_legendre(ell+1,mu[:,None]).T
    vacuum = RectBivariateSpline(rv,mu,scalar)
    return sol,potential,vacuum


class Smooth(Hill):
    """Radii in m, psi = r^2 * potential_factor in Wb/(2 pi)."""
    def __init__(self, **options):
        super().__init__()
        self.options = {**DEFAULTS, **options}
        self.sol,self.interp,self.exterior = tables(**self.options)
        self.width = self.sol["width"]
        self.scale = np.sqrt(MU*Q*(self.ti+self.te)*(self.peak-self.bg)/self.sol["M"])
        self.constant = self.scale*self.sol["uniform"]
        self.shaping = self.scale*self.sol["D"]
        self.psi0 = self.scale*self.sol["M"]*self.radius**2
        self.ro = self.sol["x_o"]*self.radius

    @property
    def bc(self):
        return float(-2*self.potential_factor(0.,0.))

    @property
    def flux(self):
        return 2*np.pi*self.psi0

    def potential_factor(self, r, z):
        r,z = np.broadcast_arrays(np.asarray(r,dtype=float),np.asarray(z,dtype=float))
        R = np.hypot(r,z)
        keep = R < self.screen_end
        ans = np.full(R.shape, self.constant)
        rv,zv = r[keep],z[keep]
        radii = R[keep]
        mu = np.divide(zv,radii,out=np.zeros_like(radii),where=radii>0)
        t = np.clip((radii-self.screen_start)/(self.screen_end-self.screen_start),0,1)
        cutoff = 1-t**3*(10-15*t+6*t*t)
        ans[keep] += cutoff*(self.shaping*(zv*zv-rv*rv/4)/self.radius**2 -
                             self.scale*self.interp.ev(radii/self.radius,mu))
        return ans

    def normalized_flux(self,r,z):
        return -np.asarray(r)**2*self.potential_factor(r,z)/self.psi0

    def density(self,r,z):
        u = self.normalized_flux(r,z)
        return self.bg+(self.peak-self.bg)*profile(u,self.width)

    def vacuum_scalar(self,r,z):
        """B = +grad V. Use only where the field is continued through vacuum."""
        R = np.hypot(r,z)
        mu = np.divide(z,R,out=np.zeros_like(R),where=R>0)
        return (2*self.constant*z+self.shaping*(2*z**3/3-z*r**2)/self.radius**2
                +self.scale*self.radius*self.exterior.ev(np.maximum(1.,R/self.radius),mu))

    def report(self):
        p = super().report()
        for key in ("mean_inside_m3","edge_scale_m"):
            del p[key]  # These expressions apply to Hill alone.
        p.update(uniform_Bz_T=2*self.constant, radius_O_m=self.ro,
                 shaping_F_T=self.shaping, model="smooth", options=self.options,
                 fixed_point_error=self.sol["error"],iterations=self.sol["iterations"])
        return p

