"""Resolve pressure and its derivative separately at the actual zero flux surface."""
import numpy as np
from scipy.ndimage import map_coordinates
from scipy.optimize import brentq

from equilibrium import HERE, Smooth, Hill, Q, slope, DEFAULTS
from mesh import load_arrays, _deposit, average
from independent import surface, continuous_sample
from reduce_run import write_csv, write_json

OUT = HERE/"analysis"
OUT.mkdir(exist_ok=True)


def reference(m,halfwidth,order=24):
    # Same physical band about each model's surface. Radius along a ray is
    # distinct from r, which is measured from the symmetry axis.
    t,w = np.polynomial.legendre.leggauss(order)
    mu,phi = (t+1)/2,(t+1)*np.pi/8
    radius = surface(m,mu)
    # Split at the surface to avoid stepping over the old pressure derivative jump.
    q,weight = np.polynomial.legendre.leggauss(32)
    offsets = halfwidth*np.r_[q-1,q+1]/2
    R = radius[:,None]+offsets
    r,z = R*np.sqrt(1-mu[:,None]**2), R*mu[:,None]
    if isinstance(m,Smooth):
        _,_,_,pr,pz,p = continuous_sample(m,r,z,.0001)
    else:
        scale = 4*(m.peak-m.bg)*Q*(m.ti+m.te)/m.radius**2
        pr = np.where(R<m.radius,2*scale*r*(1-(2*r*r+z*z)/m.radius**2),0.)
        pz = np.where(R<m.radius,-2*scale*z*r*r/m.radius**2,0.)
        p = m.density(r,z)*Q*(m.ti+m.te)
    radial_weight = R**2*w[:,None]*np.tile(weight,2)
    W = radial_weight[:,:,None]*w
    W /= W.sum()
    c,s = np.cos(phi),np.sin(phi)
    xyz = np.stack(np.broadcast_arrays(r[...,None]*c,r[...,None]*s,z[...,None]))
    grad = np.stack(np.broadcast_arrays(pr[...,None]*c,pr[...,None]*s,pz[...,None]))
    return xyz,W,p[...,None],grad


def measure(m,n,raw,fields,points):
    xyz,W,p,grad = points
    d = 2*m.half_box/n
    coords = (xyz+m.half_box)/d
    def interpolate(a):
        return map_coordinates(a,coords,order=1)
    def rms(v):
        return np.sqrt((W*v*v).sum())
    nd = _deposit(raw,2)
    pressure = nd*Q*(m.ti+m.te)
    numeric = interpolate(pressure)
    result = dict(p_error_pct=100*rms(numeric-p)/rms(p))
    gradient,magnetic = [],[]
    for i in range(3):
        coords[i] -= .5
        g = (np.roll(nd,-1,axis=i)-nd)/d
        # Invert the initial discrete Ohm law, evaluated at zero bulk velocity.
        force = Q*(average(nd,i,1)*fields[1][i]+m.te*g)
        gradient.append(interpolate(g*Q*(m.ti+m.te)))
        magnetic.append(interpolate(force))
        coords[i] += .5
    dp = np.array(gradient)
    f = np.array(magnetic)
    result.update(exact_gradient_rms_Pam=rms(grad),
                  gradient_error_rms_Pam=rms(dp-grad),gradient_error_pct=100*rms(dp-grad)/rms(grad),
                  force_error_rms_Pam=rms(f-grad),imbalance_rms_Pam=rms(f-dp),
                  imbalance_pct=100*rms(f-dp)/rms(grad))
    return result


def compare_grids():
    output = []
    for m in [Hill(),Smooth()]:
        points = [(w,reference(m,w)) for w in (.4/72,.05)]
        for n in (40,64,80,96,112):
            raw,fields,checks = load_arrays(m,n)
            for w,table in points:
                v = measure(m,n,raw,fields,table)
                output.append(dict(model=type(m).__name__,half_band_mm=w*1000,**checks,**v))
            print(type(m).__name__,n,output[-1]["gradient_error_pct"],flush=True)
            del raw,fields
    write_csv(OUT/"grid.csv",output)


def choose():
    rows = []
    for w in (.30,.45,.60,.75):
        for shaping in (False,True):
            m = Smooth(width=w,shaped=shaping,resolution=240,count=20)
            pole = brentq(lambda z:m.potential_factor(0.,z),.15,.47)
            def at(t):
                return brentq(lambda r:m.normalized_flux(r,0.)-t*w,m.ro,m.radius)
            def crossing(fraction):
                return at(brentq(lambda t:slope(np.asarray(t),1.)-1.512*fraction,0,.60))
            rows.append(dict(width=w,shaping=shaping,elongation=pole/m.radius,
                         center_field_T=-m.bc,uniform_field_T=2*m.constant,D_T=m.shaping,
                         flux_mWb=m.flux*1e3,transition_mm=1000*(m.radius-at(1)),
                         rise_10_to_90_mm=1000*(crossing(.1)-crossing(.9))))
    write_csv(OUT/"profiles.csv",rows)


def surface_checks():
    m = Smooth(**DEFAULTS)
    angle = np.linspace(0,np.pi/2,401)
    R = np.linspace(m.screen_start-.06,m.screen_end+.01,501)
    r,z = np.sin(angle[:,None])*R,np.cos(angle[:,None])*R
    h = 1.e-5
    factor = m.potential_factor(r,z)
    br = -r*(m.potential_factor(r,z+h)-m.potential_factor(r,z-h))/(2*h)
    bz = 2*factor+r*(m.potential_factor(r+h,z)-m.potential_factor(r-h,z))/(2*h)
    if np.min(bz)<=0 or np.min(factor)<=0:
        raise ValueError("Possible field reversal outside the plasma")
    write_json(OUT/"screen.json",dict(min_Bz_T=bz.min(),peak_B_T=np.hypot(bz,br).max(),
           min_F_T=factor.min(),starts_m=R[0],ends_m=R[-1],angles=len(angle),radii=len(R)))
    rows = []
    r = np.arange(0, .5000001, .0001)
    for model in (Hill(),m):
        _,Bz,J,pr,pz,p = continuous_sample(model,r,0*r,.000025)
        for i in range(len(r)):
            rows.append(dict(model=type(model).__name__,r_m=r[i],pressure_Pa=p[i],
                        dp_dr_Pam=pr[i],Jphi_Am2=J[i],Bz_T=Bz[i],
                        disk_flux_mWb=2000*np.pi*r[i]**2*float(model.potential_factor(r[i],0.))))
    write_csv(OUT/"midplane.csv",rows)


if __name__ == "__main__":
    choose()
    surface_checks()
    compare_grids()
