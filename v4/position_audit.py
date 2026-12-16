"""How much did the weights, particle positions and corrected velocities change?"""
import numpy as np
from cases4 import OUT
from extensions import plan
from equilibrium import Smooth
from hill import Q,MP
from mesh import load_arrays
from experiment import make_density
from loading import change_sites
from velocity import to_cells, match, RADIAL
from data import write_csv


def corners(slab,sites):
    # Sum the trilinear shape weights from one cell's eight subcell sites.
    sites = [to_cells(a) for a in sites]
    weights = to_cells(slab)
    return np.stack([np.sum(weights*np.prod([(s if j&(1<<k) else 1.-s) for k,s in enumerate(sites)],axis=0),axis=1)
                         for j in range(8)],axis=1)


def evaluate(profile):
    trials = plan()
    model = Smooth()
    trial = trials[profile+"_spread"]
    n = trial.cells
    original = load_arrays(model,n)[0] if profile=="smooth" else make_density(trial.case())
    velocity_rng = np.random.default_rng(trial.seed)
    spatial_rng = np.random.default_rng(32452843)
    second_rng = np.random.default_rng(trials[profile+"_jitter2"].position_seed)
    chunks = 6
    sites = np.indices((2,2,2))*.5+.25
    positions = [np.tile(a,(chunks//2,n,n)) for a in sites]
    total = original.sum()
    sums = {mode:np.zeros(9) for mode in ("matched","jitter","jitter2","spread")}
    for i in range(0,2*n,chunks):
        base = original[i:i+chunks]
        raw = np.empty(base.shape+(4,3))
        for k in range(3):
            raw[...,k] = velocity_rng.standard_normal(raw.shape[:-1])
        v0 = match(raw,base,RADIAL)
        nodes = corners(base,positions)
        for method,data in sums.items():
            if method=="matched":
                w,x,v = base,positions,v0
            else:
                fixed = trial.fixed_low if method=="spread" else None
                rng = second_rng if method=="jitter2" else spatial_rng
                w,x = change_sites(base,rng,fixed)
                v = match(raw,w,RADIAL)
            data[0] += w.sum()
            data[1] += np.sum(abs(w-base))
            data[2] += np.sum(w*w)
            for j,col in enumerate(x):
                data[3+j] += np.sum(w*(col-.5)**2)
            data[6] = max(data[6],np.max(abs(corners(w,x)/nodes-1)))
            data[7] += np.sum(base[...,None,None]*(v-v0)**2)
            data[8] += np.sum(base[...,None,None]*v0**2)
    for method,a in sums.items():
        if a[6]>1.e-12 or abs(a[0]/total-1)>1.e-12:
            raise ValueError("Incorrect corner deposition")
        value = dict(profile=profile,method=method,total_weight=a[0]*(1.6/(2*n))**3,
            weight_L1_fraction=a[1]/total,effective_particles_fraction=total**2/(original.size*a[2]),
            moment_x=a[3]/total,moment_y=a[4]/total,moment_z=a[5]/total,max_corner_error=a[6],
            velocity_relative_L2_change=np.sqrt(a[7]/a[8]),velocity_vector_rms_difference_ms=np.sqrt(a[7]/(4*total)*model.ti*Q/MP))
        print(profile,method,*(round(float(value[k]),6) for k in
                ("weight_L1_fraction","effective_particles_fraction","moment_x","velocity_relative_L2_change")),flush=True)
        yield value


if __name__=="__main__":
    data = [r for profile in ("hill","smooth") for r in evaluate(profile)]
    write_csv(OUT/"position_check.csv",data)
