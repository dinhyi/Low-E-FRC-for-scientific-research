"""Small, signed n=4 density changes to separate response from common numerical forcing."""
from dataclasses import dataclass
import numpy as np
from cases4 import Trial, OUT
from mesh import load_arrays
from equilibrium import Smooth, Hill
from balance_scan import _deposit, average


@dataclass(frozen=True)
class Perturbation(Trial):
    wave: str = "sin"
    sign: int = 1
    amplitude: float = .01


def response_tests():
    cases = {}
    for p in ("smooth","hill"):
        for n in (64,80,96):
            for wave in ("sin","cos"):
                for sign,label in ((1,"plus"),(-1,"minus")):
                    name = f"{p}{n}_{wave}_{label}"
                    cases[name] = Perturbation(name,p,"controlled_n4",cells=n,wave=wave,sign=sign)
    # Scale the same 64³ density perturbation without changing its support or phase.
    for amp,tag in ((.005,"half"),(.02,"double")):
        for wave in ("sin","cos"):
            for sign,label in ((1,"plus"),(-1,"minus")):
                name = f"smooth64_{wave}_{tag}_{label}"
                cases[name] = Perturbation(name,"smooth","controlled_n4",cells=64,wave=wave,
                                           sign=sign,amplitude=amp)
    return cases


def seed(t,model,density,fields):
    # A localized fourth harmonic, regular on axis, centered on the outer
    # side of the FRC in the midplane. Suppress its tiny discrete monopole
    # within the same envelope, conserving ion weight in each z slice.
    n = t.cells
    dx = 1.6/n
    x = (np.arange(2*n)+.5)*dx/2-.8
    x,y,z = np.ix_(x,x,x)
    diagonal = getattr(t,"orientation","z")=="body"
    if diagonal:
        from rotated import basis
        # Keep precisely the same azimuthal zero as the magnetic diagnostic.
        local = basis("body").T
        x,y,z = [a*x+b*y+c*z for a,b,c in local]
    q = (x+1j*y)/model.radius
    r2 = np.abs(q)**2
    carrier = q**4
    wave = carrier.imag if t.wave=="sin" else carrier.real
    envelope = np.exp(-.5*((r2-.50)/.225)**2 - .5*(z/.15)**2)
    envelope *= np.maximum(0.,1.-(r2+(z/model.radius)**2)**4)**3
    if diagonal:
        # Planes perpendicular to (1,1,1) have constant i+j+k. The equilibrium
        # is invariant under the cyclic permutation, so this correction
        # should be at roundoff for the n=4 seed.
        sites = np.arange(2*n,dtype=np.int32)
        plane = sum(np.ix_(sites,sites,sites))
        weights = density*envelope
        wsum = np.bincount(plane.ravel(),weights.ravel())
        monopole = np.bincount(plane.ravel(),(weights*wave).ravel())
    else:
        wsum = (density*envelope).sum(axis=(0,1))
        monopole = (density*envelope*wave).sum(axis=(0,1))
    correction = np.divide(monopole,wsum,out=np.zeros_like(wsum),where=wsum>wsum.max()*1.e-15)
    if diagonal:
        if np.max(np.abs(correction))>1.e-10:
            raise ArithmeticError("Initial field does not have cyclic symmetry")
        correction = correction[plane]
    pattern = envelope*(wave-correction)
    # Same normalization in both phases, calculated on the continuous midplane.
    s = np.linspace(0,1,10001)
    scale = np.max(np.exp(-.5*((s-.5)/.225)**2)*(1-s**4)**3*s**2)
    fraction = t.amplitude*t.sign*pattern/scale
    shifted = density*(1.+fraction)
    if (shifted.min()<=0 or abs(shifted.sum()/density.sum()-1)>1.e-12 or
            np.max(np.abs(fraction))>t.amplitude*1.001):
        raise ArithmeticError("Controlled density perturbation")
    # Same magnetic field and zero mean ion flow. Use the changed electron
    # pressure and charge in the generalized Ohm law for the new electric field.
    b,old_e,j = fields
    old_n = _deposit(density,2)
    nd = _deposit(shifted,2)
    e = []
    for i in range(3):
        delta = nd-old_n
        gradient = (np.roll(delta,-1,i)-delta)/dx
        e.append((old_e[i]*average(old_n,i,1)-model.te*gradient)/average(nd,i,1))
    metrics = dict(max_fraction=float(abs(fraction).max()),relative_weight_change=shifted.sum()/density.sum()-1.,
                   max_density_change_m3=abs(nd-old_n).max(),max_E_Vm=max(np.max(abs(u)) for u in e))
    if diagonal:
        change = np.bincount(plane.ravel(),(density*fraction).ravel())
        plane_mass = np.bincount(plane.ravel(),density.ravel())
        metrics["max_plane_fraction_change"] = np.max(abs(change/plane_mass))
        if metrics["max_plane_fraction_change"]>1.e-12:
            raise ArithmeticError("Particle number on a constant-axis-coordinate plane changed")
    return shifted,(b,e,j),metrics


def check():
    from measure import FieldSpace, smooth
    for n in (64,80):
        for p,model in [("smooth",Smooth()),("hill",Hill())]:
            density,fields,checks = load_arrays(model,n)
            dx = 1.6/n
            space = FieldSpace((np.arange(n)+.5)*dx-.8)
            for wave in ("sin","cos"):
                plus = response_tests()[f"{p}{n}_{wave}_plus"]
                minus = response_tests()[f"{p}{n}_{wave}_minus"]
                pos,fp,mp = seed(plus,model,density,fields)
                neg,fm,mm = seed(minus,model,density,fields)
                np.testing.assert_allclose(.5*(pos+neg),density,rtol=1.e-14)
                for a,b in zip(fp[0],fm[0]):
                    if not np.array_equal(a,b):
                        raise ArithmeticError("Magnetic field changed")
                def cells(density):
                    nd = _deposit(density,2)
                    for k in range(3):
                        nd=average(nd,k,1)
                    return space.scalar(smooth(nd[None,...],dx,50)[0])[None,...]
                measured = cells(pos)-cells(density)
                c,amp,total = space.transform(measured,space.samples.integral(cells(density)))
                share = (amp[4]/total)**2
                if share<.999 or max(mp["max_E_Vm"],mm["max_E_Vm"])>1.e5:
                    raise ArithmeticError((p,n,wave,amp,mp))
                print(p,n,wave,"input %",round(total,6),"n4 fraction",round(share,7),flush=True)


if __name__=="__main__":
    check()
