"""Move periodic faces from ±0.80 m to ±1.00 m, at the same spacing and inner particles.

Only the exterior is filled with additional background particles. Re-evaluating
the full periodic pressure correction would change weights in the original
volume, so this test instead continues the actual 64³ weights smoothly.
"""
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from cases4 import Trial, plan
from equilibrium import Q, Smooth, Hill
from hill import MP
from rotated import arrays,components,basis
from experiment import make_density,write_json
from lattice import lattice
from balance_scan import _deposit, average
from mesh import load_arrays,fields_and_force
from loading import inject_particles
from velocity import match,RADIAL
from reduce_run import read


@dataclass(frozen=True)
class Wide(Trial):
    orientation: str = "z"
    half_box: float = 1.
    reference_cells: int = 64
    exterior_seed: int = 70001


def wide_trials():
    tests = {}
    for p in ("smooth","hill"):
        for tag in ("z","body"):
            name = p+"64"+("_body" if tag=="body" else "")+"_wide"
            tests[name] = Wide(name,p,"boundary",cells=80,orientation=tag)
    return tests


def extend(t):
    model = Smooth() if t.profile=="smooth" else Hill()
    ref = plan()[t.profile+"64"]
    n = t.cells
    dx = 2*t.half_box/n
    if dx!=1.6/t.reference_cells or t.reference_cells!=64:
        raise ValueError("The extension requires identical grid spacing")
    pad = (n-t.reference_cells)//2
    if t.orientation=="body":
        density,fields,_ = arrays(model,t.reference_cells,"body")
    elif t.profile=="hill":
        density = make_density(ref.case())
        fields = lattice(model,ref.case(),density)
    else:
        density,fields,_ = load_arrays(model,t.reference_cells)

    # Extend by periodic continuation of the ambient density for two cells
    # then taper the small deviations from n_bg out to zero at the new faces.
    x = (np.arange(2*n)+.5)*dx/2-t.half_box
    a = np.clip((np.abs(x)-.825)/.15,0.,1.)
    tap = 1-a**3*(10-15*a+6*a*a)
    envelope = tap[:,None,None]*tap[None,:,None]*tap[None,None,:]
    wide = np.pad(density,2*pad,mode="wrap")
    coat = envelope < 1.
    wide[coat] = model.bg+(wide[coat]-model.bg)*envelope[coat]
    zoom = (slice(2*pad,-2*pad),)*3
    assert np.array_equal(wide[zoom],density)
    del envelope,coat
    # Neither the FRC nor its external compensating currents are stretched.
    object.__setattr__(model,"half_box",t.half_box)
    if t.orientation=="body":
        b,f,j = components(model,n,"body")
    else:
        b,f,j = fields_and_force(model,n)
    nd = _deposit(wide,2)
    grad = [(np.roll(nd,-1,i)-nd)/dx for i in range(3)]
    e = [(f[i]/Q-model.te*grad[i])/average(nd,i,1) for i in range(3)]
    crop = (slice(pad,-pad),)*3
    changes = [max(abs(u[crop]-v).max() for u,v in zip(col,old))
               for col,old in zip((b,e,j),fields)]
    if any(a>limit for a,limit in zip(changes,(1.e-10,1.e-6,1.e-5))):
        raise ArithmeticError(changes)
    return wide,(b,e,j),dict(half_box_m=t.half_box,original_half_box_m=.8,
          direction=basis(t.orientation)[:,2].tolist(),dx_m=dx,max_inner_changes_B_E_J=changes,
          min_density_m3=nd.min(),max_initial_E_Vm=max(abs(u).max() for u in e))


def inject_wide(pc,t,density):
    n = t.cells
    edge = n-t.reference_cells
    core = (slice(edge,-edge),)*3
    # The reference RNG stream, coordinates and injection order are kept byte for byte.
    reference = plan()[t.profile+"64"]
    inject_particles(pc,reference,density[core].copy())
    initial = read(Path("loading.json"))
    rng = np.random.default_rng(t.exterior_seed)
    dx = 2*t.half_box/n
    axis = (np.arange(2*n)+.5)*(dx/2)-t.half_box
    sigma = np.sqrt(750.*Q/MP)
    outer = np.ones_like(density,dtype=bool)
    outer[core] = False
    weight,energy,number = 0.,0.,0
    bulk = np.zeros(3)
    for i in range(0,2*n,8):
        slab = density[i:i+8]
        mask = outer[i:i+8]
        raw = rng.standard_normal(slab.shape+(4,3))
        velocity = match(raw,slab,RADIAL)[mask]
        x,y,z = [np.repeat(a[mask],8) for a in np.meshgrid(axis[i:i+8],axis,axis,indexing="ij")]
        w = np.repeat(slab[mask]*(dx/2)**3/8,8)
        v = np.empty((3,len(w)))
        v[:,0::2] = sigma*velocity.reshape(-1,3).T
        v[:,1::2] = -v[:,0::2]
        pc.add_particles(x=x,y=y,z=z,ux=v[0],uy=v[1],uz=v[2],w=w)
        weight += w.sum()
        energy += (v*v*w).sum()
        number += len(w)
        bulk += (v*w).sum(axis=1)
    total = initial["weight"]+weight
    thermal = (energy*MP/(3*Q)+initial["kinetic_eV"]*initial["weight"])/total
    mean = (bulk+np.array(initial["bulk_proper_ms"])*initial["weight"])/total
    write_json(Path("loading.json"),dict(weight=total,particles=number+initial["particles"],
               bulk_proper_ms=mean.tolist(),kinetic_eV=thermal,original=initial,
               added_particles=number,exterior_seed=t.exterior_seed))


if __name__=="__main__":
    for trial in wide_trials().values():
        print(trial.name,extend(trial)[2],flush=True)
