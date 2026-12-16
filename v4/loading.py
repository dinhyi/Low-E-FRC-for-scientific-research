"""Extend v2's 32 velocity pairs per cell to the grid sweep and to variable positions."""
from pathlib import Path
import numpy as np

from experiment import add_protons, write_json
from velocity import RADIAL, match, matched_protons
from hill import MP, Q, Hill


def change_sites(slab, spatial_rng, fixed_low=None):
    """Two independent sites per coordinate, one on either side of 1/4 and 3/4.

    Preserve all eight trilinear nodal weights cell by cell. The inward/outward
    split is a convex combination, so all particle weights stay positive.
    """
    shape = tuple(n//2 for n in slab.shape)
    weights = slab.reshape(shape[0],2,shape[1],2,shape[2],2)
    positions = []
    for i in range(3):
        # Widths differ between cells and between axes, independent of velocities.
        if fixed_low is None:
            low = spatial_rng.uniform(0.02, 0.25, shape)
            high = spatial_rng.uniform(0.75, 0.98, shape)
        else:
            if not 0.<fixed_low<=.25:
                raise ValueError("Site must bracket the reference positions")
            low = np.full(shape,fixed_low)
            high = np.full(shape,1.-fixed_low)
        left = (high-0.25)/(high-low)
        right = (high-0.75)/(high-low)
        axis = 2*i+1
        def expand(a):
            return np.broadcast_to(a[:,None,:,None,:,None],weights.shape)
        sign = (np.arange(2)==0).reshape([2 if k==axis else 1 for k in range(6)])
        locations = np.where(sign,expand(low),expand(high))
        fraction = np.where(sign,expand(left),expand(right))
        to_low = (weights*fraction).sum(axis=axis,keepdims=True)
        to_high = (weights*(1-fraction)).sum(axis=axis,keepdims=True)
        weights = np.where(sign,to_low,to_high)
        positions.append(locations.reshape(slab.shape))
    if weights.min()<=0:
        raise ArithmeticError("Nonpositive redistributed particle weights")
    return weights.reshape(slab.shape),positions


def inject_particles(pc, trial, density):
    case = trial.case()
    if trial.method == "paired":
        # Same Gaussian draw at the same positions. Do not enforce the second moment.
        return add_protons(pc,case,density)
    if trial.method == "matched" and case.cells == 96:
        return matched_protons(pc,case,density)
    if case.pairs != 4 or trial.method not in ("matched","jitter","spread"):
        raise ValueError(trial)
    n = case.cells
    model = Hill()
    dx = 2*model.half_box/n
    sigma = np.sqrt(model.ti*Q/MP)
    axis = -model.half_box+(np.arange(2*n)+.5)*(dx/2)
    rng = np.random.default_rng(case.seed)
    position_seed = getattr(trial,"position_seed",32452843)
    spatial_rng = np.random.default_rng(position_seed)
    # Complete cells in every block. At 96 this gives exactly v2's six planes.
    chunk = 2*max(1, 1_800_000//(4*case.pairs*(2*n)**2))
    totals = np.zeros(7)
    bulk = np.zeros(3)
    for i in range(0,2*n,chunk):
        slab = density[i:i+chunk]
        raw = np.empty(slab.shape+(case.pairs,3))
        for k in range(3):
            raw[...,k] = rng.standard_normal(raw.shape[:-1])
        if trial.method in ("jitter","spread"):
            slab,sites = change_sites(slab,spatial_rng,getattr(trial,"fixed_low",None))
            indices = np.ix_(np.arange(i,i+len(slab))//2, np.arange(2*n)//2, np.arange(2*n)//2)
            grids = [(index+site)*dx-model.half_box for index,site in zip(indices,sites)]
        else:
            grids = np.meshgrid(axis[i:i+chunk],axis,axis,indexing="ij")
        block = match(raw,slab,RADIAL)
        reps = 2*case.pairs
        x,y,z = [np.repeat(a.ravel(),reps) for a in grids]
        w = np.repeat(slab.ravel()*(dx/2)**3/reps,reps)
        velocity = np.empty((3,w.size))
        velocity[:,0::2] = sigma*block.reshape(-1,3).T
        velocity[:,1::2] = -velocity[:,0::2]
        speed2 = (block.reshape(-1,3)**2).sum(axis=1)
        totals[:3] += w.sum(),(velocity**2*w).sum(),len(w)
        totals[3:] += [np.dot(2*w[::2],v) for v in (speed2**2,speed2**3,speed2>9,speed2>16)]
        bulk += (velocity*w).sum(axis=1)
        pc.add_particles(x=x,y=y,z=z,ux=velocity[0],uy=velocity[1],uz=velocity[2],w=w)
    weight = totals[0]
    moments = totals[3:]/weight
    write_json(Path("loading.json"),dict(weight=weight,bulk_proper_ms=(bulk/weight).tolist(),
               kinetic_eV=totals[1]/weight*MP/(3*Q),particles=int(totals[2]),radial=list(RADIAL),
               m4=moments[0],m6=moments[1],speed_over_3sigma_pct=100*moments[2],
               speed_over_4sigma_pct=100*moments[3],position_seed=position_seed if trial.method=="jitter" else None))
