"""Poloidal equilibrium in a coil-free central region, with vacuum exterior.

x = r/a, y = z/a, s = hypot(x,y), mu = y/s.  For psi = r^2 F the
Grad-Shafranov operator divided by r^2 is the 5-D axial Laplacian of F.
We invert -L5 with a decaying Green function and add vacuum harmonics.
"""
from functools import lru_cache
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import eval_gegenbauer, roots_gegenbauer


def profile(u, width):
    """C² join from constant background to linear core at u=width."""
    t = np.clip(u/width, 0., 1.)
    return np.where(u >= width, u, width*t**3*(6 - 8*t + 3*t*t))


def slope(u, width):
    t = np.clip(u/width, 0., 1.)
    return t*t*(18 - 32*t + 15*t*t)


def basis(mu, modes):
    return eval_gegenbauer(modes, 1.5, np.asarray(mu)[..., None])


@lru_cache(maxsize=2)
def operators(resolution, count):
    # Source must vanish at s=1.25. Sample each radial interval with Gauss nodes.
    s = np.linspace(0,1.25,resolution*5//4 + 1)
    ds = s[1]
    q, w = np.polynomial.legendre.leggauss(4)
    sq = (s[:-1,None]+(q+1)*ds/2).ravel()
    wq = np.tile(w*ds/2, len(s)-1)
    ell = np.arange(0,2*count,2)
    mu, weights = roots_gegenbauer(4*count, 1.5)
    # Symmetric about z=0. Half of an even integral is sufficient for projection.
    mu, weights = mu[2*count:], weights[2*count:]
    angular = basis(mu,ell)
    coeff = angular * weights[:,None]
    coeff /= (coeff*angular).sum(axis=0)
    # At order 2*(count-1) below the power limit, s_q is always positive.
    if -np.log(sq.min())*max(ell)>680:
        raise ValueError("Increase quadrature precision before raising the order")
    inner = (wq*sq)[:,None]*sq[:,None]**(ell+3)
    outer = (wq*sq)[:,None]*sq[:,None]**(-ell)
    a = np.zeros((len(s),count))
    a[1:,:] = s[1:,None]**(-ell-3)/(2*ell+3)
    b = s[:,None]**ell/(2*ell+3)
    return s,sq,ell,mu,angular,coeff,inner,outer,a,b


def solve(width=.4, shaped=True, resolution=320, count=24, tol=3.e-11):
    if resolution%4 or not .04<=width<=.8 or count<4:
        raise ValueError("Invalid solver settings")
    s,sq,ell,mu,angular,coeff,inner,outer,a,b = operators(resolution,count)
    xe = basis(0.,ell)
    ze = basis(1.,ell)
    radial2 = sq[:,None]**2*(1-mu[None,:]**2)
    harmonic = sq[:,None]**2 - 1.25*radial2
    u = 4*radial2*(1-sq[:,None]**2)
    for it in range(400):
        source = slope(u,width)
        if source[-4:].max()>1.e-13:
            raise ArithmeticError("Plasma touches exterior of solver")
        projection = source @ coeff
        # Interior and exterior integrals at interval edges. No differentiation
        # of the nonlinear source, and no artificial wall at the outer radius.
        left = (inner*projection).reshape(-1,4,count).sum(axis=1)
        right = (outer*projection).reshape(-1,4,count).sum(axis=1)
        A = np.zeros_like(a)
        A[1:] = np.cumsum(left,axis=0)*a[1:]
        A[:-1] += np.cumsum(right[::-1],axis=0)[::-1]*b[:-1]
        edge = A[resolution]
        D = float(edge@(ze-xe)/1.25) if shaped else 0.
        uniform = float(edge@xe + D/4)
        # Maximize x^2(A-A_bg) on the equator. The full-plane check is independent.
        h = A@xe - uniform + .25*D*s*s
        psi = CubicSpline(s,s*s*h)
        roots = psi.derivative().roots(extrapolate=False)
        x_o = roots[np.argmax(psi(roots))]
        M = float(psi(x_o))
        if M<=0 or uniform<=0 or not 0<x_o<1:
            raise ArithmeticError("No confined solution")
        values = CubicSpline(s,A,axis=0,bc_type=("clamped","not-a-knot"))(sq)
        new = radial2*(values @ angular.T - uniform - D*harmonic)/M
        err = float(np.max(np.abs(new-u)))
        if err < tol:
            break
        u += .65*(new-u)
    else:
        raise ArithmeticError(f"Equilibrium did not converge: {err:.4g}")
    if np.max(new)>1.0001 or np.any(source[sq>1.19]>1.e-8):
        raise ArithmeticError("Check magnetic axis and vacuum extent")
    return dict(s=s,ell=ell,A=A,D=D,uniform=uniform,M=M,x_o=float(x_o),width=width,
                resolution=resolution,count=count,shaped=shaped,iterations=it+1,error=err)


if __name__=="__main__":
    for shape in (False,True):
        for w in (.20,.30,.40,.50,.60):
            sol = solve(w,shape,160,16)
            print(w,shape,*[f"{k}={v:.6g}" for k,v in sol.items() if k in
                            ("D","uniform","M","x_o","iterations","error")])

