"""Direct deposition at a static separatrix, not a WarpX time integration.

Both Hill and Smooth use raw continuum density weights at 2^3 subcell sites.
There is NO Poisson pressure correction or re-fit of the field. The operator
is exactly the centered regular loading, linear CIC deposition, forward edge
difference and trilinear interpolation at a common physical position. Work
is bounded by the requested points, not the volume of the equivalent mesh.

refine.csv integrates |grad p_num - grad p|^2 with dV=R^2 dR dmu dphi, where
s=R-R_sep(mu), mu=z/R. For each model the two bands are |s| <= 5.56 or 50 mm
on its own F=0 surface. Reflection and x-y permutation symmetry allow sampling
0<=mu<=1 and 0<=phi<=pi/4. Only the unshifted physical lattice is used here.
The second integration order assesses angular and radial quadrature errors.

refine_peaks.csv samples equatorial -dp/dr along several azimuths and lattice
offsets. Fractional offset = node position in grid units at index (0,0,0).
Only the zero offset is a production grid. The others test placement sensitivity.
An apparent pressure inflection is located by the maximum descending slope.
Rise width uses 10 and 90 percent of the CONTINUOUS maximum and is left blank
if the discrete slope does not reach both levels. For Hill the peak is the
one-sided limit of a jump, not a smooth inflection.
"""
import os
for name in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"

import csv
from itertools import product

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.ndimage import map_coordinates
from scipy.optimize import brentq, minimize_scalar

from equilibrium import Smooth, Hill, Q, HERE
from independent import BAND, surface, continuous_sample
from balance_scan import _deposit

OUT = HERE / "analysis"
WIDE = .05
GRIDS = (96,112,160,192,256,320,400,480,640,800,960,1280,1600,2560)
OFFSETS = ((0,0,0),(.5,.5,.5),(.25,.375,.125))
ANGLES = (0.,22.5,45.)
CORNERS = np.array(list(product([0,1],repeat=3)))
SUBS = np.array(list(product([-3,-1,1,3],repeat=3)))
CIC = np.prod(np.where(abs(SUBS)==1,3.,1.)/8,axis=1)
assert CIC.sum()==1.


def write(name, rows):
    with (OUT/name).open("w",encoding="utf8",newline="") as out:
        table = csv.DictWriter(out,fieldnames=list(rows[0]),lineterminator="\n")
        table.writeheader()
        table.writerows(rows)


def deposited(model, indices, dx, phase):
    """Evaluate only the requested nodes. Merge shared subcell positions in r,z."""
    values = np.empty(len(indices))
    # Each CIC node sees four adjacent quarter-cell offsets on each axis.
    # Integer eighths make the phase shifts and symmetry grouping exact.
    units = np.rint(8*np.array(phase)).astype(np.int64)
    if not np.array_equal(units/8,phase):
        raise ValueError("The optional shifts must be multiples of one eighth of a cell")
    for start in range(0,len(indices),4096):
        sample = indices[start:start+4096]*8 + units
        qx,qy,qz = [sample[:,None,i]+2*SUBS[:,i] for i in range(3)]
        stride = abs(qz).max()+1
        ids = (qx**2+qy**2)*stride + abs(qz)
        keys, index = np.unique(ids.ravel(),return_inverse=True)
        radius, height = np.divmod(keys,stride)
        raw = model.density(np.sqrt(radius)*dx/8,height*dx/8)
        values[start:start+len(sample)] = raw[index].reshape(ids.shape) @ CIC
    return values * Q*(model.ti+model.te)


def block(model,n,points,phase):
    """Trilinearly interpolate nodal p and each edge component of grad p."""
    dx = 2*model.half_box/n
    xyz = points/dx - np.asarray(phase)
    # Signed node indices have a fixed origin at (0,0,0); pack x,y,z in one key.
    radix = 2*n+1
    strides = np.array([radix*radix,radix,1],dtype=np.int64)
    keys, weights = [],[]
    for component in (None,0,1,2):
        offsets = xyz.copy()
        if component is not None:
            offsets[:,component] -= .5
        lo = np.floor(offsets).astype(np.int64)
        fraction = offsets-lo
        weights.append(np.prod(np.where(CORNERS[None,:,:],fraction[:,None,:],
                                        1-fraction[:,None,:]),axis=2))
        base = ((lo+n)@strides)[:,None] + (CORNERS@strides)[None,:]
        keys.append(base)
        if component is not None:
            keys.append(base+strides[component])
    # Initial deposit footprint is local even on a 2560-per-axis lattice.
    ids,inverse = np.unique(np.stack(keys).ravel(),return_inverse=True)
    indices = (ids[:,None]//strides)%radix-n
    p = deposited(model,indices,dx,phase)
    data = p[inverse].reshape(len(keys),len(xyz),8)
    pressure = np.sum(weights[0]*data[0],axis=1)
    gradient = np.stack([np.sum(weights[k+1]*(data[2*k+2]-data[2*k+1]),axis=1)/dx
                         for k in range(3)],axis=1)
    return pressure,gradient


def sample(model,n,points,phase=(0,0,0)):
    if np.any(abs(points) > .6):
        raise ValueError("Do not include the edge of the computation box")
    batches = [block(model,n,points[i:i+4096],phase) for i in range(0,len(points),4096)]
    return tuple(np.concatenate(part,axis=0) for part in zip(*batches))


def verify_operator(model):
    """Compare sparse sampling with a small direct deposition on a full 40^3 mesh."""
    n = 40
    dx = 2*model.half_box/n
    rng = np.random.default_rng(7)
    points = rng.uniform(-.345,.345,size=(407,3))
    for phase in (OFFSETS[0],OFFSETS[-1]):
        positions = [(np.arange(2*n)/2+.25+shift-n/2)*dx for shift in phase]
        x,y,z = np.ix_(*positions)
        p = _deposit(model.density(np.hypot(x,y),z),2)*Q*(model.ti+model.te)
        positions = (points/dx + n/2 - phase).T
        want = map_coordinates(p,positions,order=1)
        got,grad = sample(model,n,points,phase)
        np.testing.assert_allclose(got,want,rtol=1.e-12)
        for k in range(3):
            coords = positions.copy()
            coords[k] -= .5
            want = map_coordinates((np.roll(p,-1,k)-p)/dx,coords,order=1)
            np.testing.assert_allclose(grad[:,k],want,rtol=1.e-11,atol=1.e-6)


def pressure_gradient(model,r,z):
    if isinstance(model,Smooth):
        _,_,_,pr,pz,p = continuous_sample(model,r,z,.000025)
    else:
        a = model.radius
        scale = 8*(model.peak-model.bg)*Q*(model.ti+model.te)/a**2
        inside = np.hypot(r,z)<=a
        pr = np.where(inside,scale*r*(1-(2*r*r+z*z)/a**2),0.)
        pz = np.where(inside,-scale*z*r*r/a**2,0.)
        p = model.density(r,z)*Q*(model.ti+model.te)
    return p,pr,pz


def quadrature(model,order):
    t,w = leggauss(order)
    mu,phi = (1+t)/2, (1+t)*np.pi/8
    c,s = np.cos(phi),np.sin(phi)
    sep = surface(model,mu)
    # Split both sides at the nominal surface and both physical half-widths.
    # Keeping the thin region in the wide integral resolves the Hill jump.
    boundaries = np.array([-WIDE,-BAND,0,BAND,WIDE])
    offsets,weights = [],[]
    for a,b in zip(boundaries,boundaries[1:]):
        offsets.extend((a+b)/2+(b-a)*t/2)
        weights.extend(w*(b-a)/2)
    offsets = np.array(offsets)
    R = sep[:,None]+offsets
    r,z = R*np.sqrt(1-mu[:,None]**2), R*mu[:,None]
    p,pr,pz = pressure_gradient(model,r,z)
    def cart(radial,axial):
        return np.stack(np.broadcast_arrays(radial[:,None,:]*c[None,:,None],
                         radial[:,None,:]*s[None,:,None],axial[:,None,:]),axis=-1).reshape(-1,3)
    weight = w[:,None,None]*w[None,:,None]*(R[:,None,:]**2*np.array(weights))
    def full(a):
        return np.broadcast_to(a,weight.shape).ravel()
    return (cart(r,z), weight.ravel(), full(offsets), full(p[:,None,:]), cart(pr,pz))


def shell(model,n,order,reference):
    xyz,w,distance,p,grad = reference
    numeric,g = sample(model,n,xyz)
    for width in (BAND,WIDE):
        mask = abs(distance)<=width
        weight = np.where(mask,w,0.)
        weight /= weight.sum()
        def rms(values):
            return np.sqrt(weight @ np.sum(values.reshape(len(w),-1)**2,axis=1))
        error = rms(g-grad)
        exact = rms(grad)
        yield dict(model=type(model).__name__,grid=n,dx_mm=2000*model.half_box/n,
                   half_band_mm=1000*width,order=order,weights="direct_CIC",
                   exact_gradient_rms_Pam=exact,gradient_error_rms_Pam=error,
                   gradient_error_pct=100*error/exact,pressure_error_pct=100*rms(numeric-p)/rms(p))


def exact_peak(model):
    def slope(r):
        return -float(pressure_gradient(model,np.asarray(r),np.asarray(0.))[1])
    if isinstance(model,Smooth):
        opt = minimize_scalar(lambda x:-slope(x),bounds=(model.radius-WIDE,model.radius),
                              method="bounded",options={"xatol":1.e-12})
        peak = slope(opt.x)
        def crossing(fraction):
            return brentq(lambda r:slope(r)-fraction*peak,opt.x,model.radius)
        return opt.x, peak, 1000*(crossing(.1)-crossing(.9))
    return model.radius, slope(model.radius), 0.


def peaks(model,n,exact):
    radius = model.radius
    target_r, target, width = exact
    # Independent physical spacing of 0.025 mm on the equatorial line.
    r = radius + np.linspace(WIDE,-WIDE,4001)
    for angle in ANGLES:
        direction = np.array([np.cos(np.deg2rad(angle)),np.sin(np.deg2rad(angle)),0.])
        for phase in OFFSETS:
            _,g = sample(model,n,r[:,None]*direction,phase)
            y = -g@direction
            index = y.argmax()
            def first_cross(level):
                above = np.flatnonzero(y>=level)
                if not len(above) or above[0]==0:
                    return None
                i = above[0]
                return np.interp(level,y[i-1:i+1],r[i-1:i+1])
            low,high = first_cross(.1*target),first_cross(.9*target)
            rise = 1000*(low-high) if low is not None and high is not None else None
            yield dict(model=type(model).__name__,grid=n,dx_mm=2000*model.half_box/n,
                        weights="direct_CIC",angle_deg=angle,
                        phase_x=phase[0],phase_y=phase[1],phase_z=phase[2],
                        reference_peak_Pam=target,reference_peak_r_m=target_r,
                        peak_Pam=y[index],peak_fraction_pct=100*y[index]/target,
                        peak_r_m=r[index],peak_shift_mm=1000*(r[index]-target_r),
                        reference_rise_mm=width,rise_mm=rise,
                        abs_slope_at_separatrix_Pam=abs(y[len(y)//2]))


def main():
    OUT.mkdir(exist_ok=True)
    rows,peak_rows = [],[]
    for model in (Hill(),Smooth()):
        verify_operator(model)
        expected = exact_peak(model)
        tables = [(order,quadrature(model,order)) for order in (12,24)]
        for n in GRIDS:
            for order,ref in tables:
                rows.extend(shell(model,n,order,ref))
            peak_rows.extend(peaks(model,n,expected))
            print(type(model).__name__,n,round(rows[-2]["gradient_error_pct"],3),
                  round(rows[-1]["gradient_error_pct"],3),flush=True)
    write("refine.csv",rows)
    write("refine_peaks.csv",peak_rows)


if __name__ == "__main__":
    main()
