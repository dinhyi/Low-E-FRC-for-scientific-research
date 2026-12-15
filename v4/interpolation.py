"""Reconstruct the n=4 vector with another interpolation order and a different angle grid."""
import argparse
import numpy as np
from scipy.ndimage import map_coordinates
from cases4 import OUT
from extensions import plan, rotation
from rotated import basis
from data import cube,write_csv
from measure import FieldSpace, smooth, squared
from compare4 import load,overlap


def project(space,field,order,dphi):
    # Rebuild the sampling coordinates independently from physical distances.
    nz,nr = space.weights.shape
    phi = 2*np.pi*np.arange(2*nz)/(2*nz)+dphi
    co,si = np.cos(phi),np.sin(phi)
    z = .4*((np.arange(nz)+.5)*2/nz-1)[:,None,None]
    r = np.sqrt(.4**2-z*z)*((np.arange(nr)+.5)/nr)[None,:,None]
    coordinates = np.stack(np.broadcast_arrays(r*co,r*si,z))
    q = space.rotation if space.rotation is not None else np.eye(3)
    xyz = np.einsum("ij,j...->i...",q,coordinates)
    indices = (xyz-space.axis[0])/space.d
    values = np.stack([map_coordinates(f,indices,order=order,mode="nearest") for f in field])
    x,y,u = np.einsum("ji,j...->i...",q,values)
    v = np.stack((x*co+y*si,y*co-x*si,u))
    c = (v*np.exp(-4j*phi)).mean(axis=-1)
    return c,space.samples.integral(v)


def manufactured():
    """A divergence-free axial field with a known mode, amplitude and phase."""
    n = 64
    axis = (np.arange(n)+.5)*(1.6/n)-.8
    x = np.stack(np.broadcast_arrays(*np.ix_(axis,axis,axis)))
    angle = np.deg2rad(13.)
    report = []
    for tag in ("z","body"):
        matrix = basis(tag)
        local = np.einsum("ji,j...->i...",matrix,x)
        space = FieldSpace(axis,rotation=matrix if tag!="z" else None)
        nz,nr = space.weights.shape
        z = .4*((np.arange(nz)+.5)*2/nz-1)[:,None]
        r = np.sqrt(.4**2-z*z)*((np.arange(nr)+.5)/nr)[None,:]
        for m in (3,4):
            q = (local[0]+1j*local[1])/.4
            axial = np.real((q*np.exp(-1j*angle))**m)
            field = matrix[:,2,None,None,None]*axial
            target = .5*(r/.4)**m*np.exp(-1j*m*angle)
            b = space.magnetic(smooth(field,space.d,50))
            coeff = np.fft.rfft(b,axis=-1,norm="forward")
            error = np.sqrt(squared(coeff[2,...,m]-target,space.weights)/squared(target,space.weights))
            wrong = np.sqrt(squared(coeff[...,7-m],space.weights)/squared(target,space.weights))
            inner = np.sum(target.conj()*coeff[2,...,m]*space.weights)
            shift = -np.angle(inner,deg=True)/m
            if error>.02 or wrong>.01 or abs(shift)>.05:
                raise ArithmeticError((tag,m,error,wrong,shift))
            report.append(dict(axis=tag,actual_n=m,input_angle_deg=13,angle_error_deg=shift,
                               relative_coefficient_error=error,other_mode=7-m,other_relative_amplitude=wrong))
    return report


def evaluate(t):
    record = load(t)
    axis,initial = cube(t,0)
    space = FieldSpace(axis,rotation=rotation(t))
    b0 = smooth(initial[:3],space.d,50)
    old = record.b[-1]
    _,b = cube(t,1600)
    delta = smooth(b[:3],space.d,50)-b0
    checks = []
    for order,shift in [(1,0.),(1,.5),(3,.5)]:
        offset = shift*2*np.pi/128
        init,norm = project(space,b0,order,offset)
        component,_ = project(space,delta,order,offset)
        amp = 100*np.sqrt(2*squared(component,record.w)/norm)
        start = 100*np.sqrt(2*squared(init,record.w)/norm)
        original = float(record.table[-1]["B4_pct"])
        similarity = overlap(old,component,record.w)
        if order==1 and shift==0 and (abs(amp-original)>1.e-10 or similarity["relative_difference_pct"]>1.e-4):
            raise ArithmeticError(f"Independent angular projection mismatch for {t.name}")
        checks.append(dict(case=t.name,interpolation_order=order,shift_in_bins=shift,
                          initial_n4_pct=start,B4_end_pct=amp,change_pp=amp-original,**similarity))
    print(t.name,"cubic - linear (pp)",round(checks[-1]["change_pp"],6),
               "cosine",round(checks[-1]["cosine"],7),flush=True)
    return checks


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("names",nargs="*")
    args = parser.parse_args()
    table = []
    for t in plan().values():
        if args.names and t.name not in args.names:
            continue
        if (OUT/t.name/"modes.npz").exists():
            table.extend(evaluate(t))
    if not args.names:
        write_csv(OUT/"synthetic_fields.csv",manufactured())
        write_csv(OUT/"interpolation.csv",table)
