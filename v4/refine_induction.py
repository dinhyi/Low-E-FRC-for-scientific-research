"""High-resolution static control. No particles are advanced.

Only the mean of the original subcell samples is needed after v3's Poisson
projection. An even nodal scalar has a periodic Fourier transform equivalent
to a type-I cosine transform on one octant, including both endpoints.
"""
import argparse
import numpy as np
from scipy.fft import dctn,idctn
from scipy.ndimage import map_coordinates,gaussian_filter1d
import psutil

from cases4 import OUT
from equilibrium import Smooth,Hill,MU,Q
from mesh import vacuum
from balance_scan import curl,average
from azimuth import CylindricalSamples
from measure import squared
from data import write_csv
from compare4 import rows


def fields_slab(m,n,first,last):
    dx = 1.6/n
    halo = 4
    iy = np.arange(-halo,n//2+1+halo)*dx
    ix = np.arange(first-halo,last+halo)*dx
    grid = np.ix_(ix,iy,iy)
    x,y,z = grid
    center = [p+dx/2 for p in grid]
    vector = [-y*m.potential_factor(np.hypot(x+dx/2,y),z),
               x*m.potential_factor(np.hypot(x,y+dx/2),z),
               np.zeros((len(ix),len(iy),len(iy)))]
    b = curl(vector,dx,1)
    del vector
    phi = vacuum(m,np.hypot(center[0],center[1]),center[2])
    cut = .5*(m.radius+m.screen_start)
    plasma = []
    for i in range(3):
        radius2 = grid[i]**2+center[(i+1)%3]**2+center[(i+2)%3]**2
        plasma.append(np.where(radius2>cut*cut,(phi-np.roll(phi,1,i))/dx,b[i]))
    del phi,radius2
    current = [average(v,i,-1)/MU for i,v in enumerate(curl(plasma,dx,-1))]
    del plasma
    at_nodes = [average(average(v,(i+1)%3,-1),(i+2)%3,-1) for i,v in enumerate(b)]
    cutout = (slice(halo,-halo),)*3
    force = [average(current[j]*at_nodes[k]-current[k]*at_nodes[j],i,1)[cutout].copy()
             for i,j,k in ((0,1,2),(1,2,0),(2,0,1))]
    centered = [average(v,i,1)[cutout].copy() for i,v in enumerate(b)]
    return force,centered


def sample_mean(m,n):
    # Positive subcell-center coordinates in each direction. By symmetry this
    # is the full 2n x 2n x 2n mean, with all sample points weighted equally.
    u = (np.arange(n)+.5)*(.8/n)
    result = 0.
    for start in range(0,n,6):
        x,y,z = np.ix_(u[start:start+6],u,u)
        result += m.density(np.hypot(x,y),z).sum()
    return result/n**3


def shorter(x,i,side):
    return x[(slice(None),)*i+(slice(None,-1) if side==0 else slice(1,None),)]


def projection(m,force,n):
    h = n//2
    dx = 1.6/n
    div = np.zeros((h+1,)*3)
    for i,component in enumerate(force):
        # The normal force is odd in its own coordinate. At either end
        # the missing neighbor is the negative of the adjacent edge.
        edges = np.moveaxis(component,i,0)
        d = np.moveaxis(div,i,0)
        d[0] += 2*edges[0]/dx
        d[-1] -= 2*edges[-2]/dx
        d[1:-1] += np.diff(edges[:-1],axis=0)/dx
    values = -4*np.sin(np.pi*np.arange(h+1)/n)**2/dx**2
    x,y,z = np.ix_(values,values,values)
    rhs = dctn(div,type=1,overwrite_x=True,workers=1)
    # DCT-I with norm='backward' is the unnormalized DFT of the even extension.
    rhs[0,0,0] = 0.
    laplace = x+y+z
    laplace[0,0,0] = 1.
    rhs /= laplace*(Q*(m.ti+m.te))
    del laplace
    nd = idctn(rhs,type=1,overwrite_x=True,workers=1)
    nd += sample_mean(m,n)
    if not np.isfinite(nd).all() or nd.min()<=m.bg*.5:
        raise ArithmeticError("Floor affects magnetic substeps")
    return nd


def induction(m,n):
    h = n//2
    size = (h+1,)*3
    edges = np.empty((3,)+size)
    b = np.empty((3,h,h,h))
    for i in range(0,h+1,12):
        j = min(i+12,h+1)
        f,cell = fields_slab(m,n,i,j)
        edges[:,i:j] = f
        if i<h:
            for k in range(3):
                b[k,i:min(j,h)] = cell[k][:min(j,h)-i,:h,:h]
    del cell,f
    nd = projection(m,edges,n)
    minimum = nd.min()
    for i in range(3):
        shorter(edges[i],i,0)[:] /= Q*.5*(shorter(nd,i,0)+shorter(nd,i,1))
    del nd
    rate = np.empty_like(b)
    for i,j,k in ((0,1,2),(1,2,0),(2,0,1)):
        v = np.diff(shorter(edges[k],k,0),axis=j)-np.diff(shorter(edges[j],j,0),axis=k)
        rate[i] = (-.5e-6*n/1.6)*(shorter(v,i,0)+shorter(v,i,1))
    return b,rate,minimum


def symmetric_sample(v,odd,samples,n,sigma):
    # Replicate the whole plane by parity about zero before each 1D filter.
    # Keep one negative cell for interpolation across the origin.
    h = n//2
    for i in range(3):
        paired = np.concatenate([(-1 if i in odd else 1)*np.flip(v,axis=i),v],axis=i)
        paired = gaussian_filter1d(paired,sigma*n/1.6,axis=i,mode="nearest")
        v = paired[(slice(None),)*i+(slice(h-1,None),)].copy()
        del paired
    relative = samples.index-(h-.5)
    out = map_coordinates(v,abs(relative)+.5,order=1,mode="nearest")
    for i in odd:
        out[relative[i]<0] *= -1
    return out


def angular(field,parity,samples,n,sigma):
    x,y,z = [symmetric_sample(a,odd,samples,n,sigma) for a,odd in zip(field,parity)]
    return np.stack([x*samples.cos+y*samples.sin,y*samples.cos-x*samples.sin,z])


def evaluate(m,n):
    if n<64 or n%2 or n>640:
        raise ValueError(n)
    if psutil.virtual_memory().available<3.5e9+135*(n//2+1)**3:
        raise MemoryError(f"Insufficient memory for {n}")
    tag = type(m).__name__.lower()
    b,rate,minimum = induction(m,n)
    grid = (np.arange(n)+.5)*(1.6/n)-.8
    results = []
    for resolution,sigma in ((64,.05),(96,.05),(96,.025)):
        space = CylindricalSamples(grid,resolution)
        base = angular(b,((0,2),(1,2),()),space,n,sigma)
        # E is a polar vector, curl(E) is an axial vector under reflections.
        change = angular(rate,((1,2),(0,2),(0,1)),space,n,sigma)
        coeff = np.fft.rfft(change,axis=-1,norm="forward")[...,4]
        amp = 100*np.sqrt(2*squared(coeff,space.weights[...,0])/space.integral(base))
        check = None
        if resolution==64 and n in (64,80,96,112):
            with np.load(OUT/"induction.npz") as full:
                reference = full[f"{tag}_{n}_z"]
                check = np.linalg.norm(coeff-reference)/np.linalg.norm(reference)
                if check>1.e-8:
                    raise ArithmeticError((n,tag,amp,check))
            original = next(r for r in rows(OUT/"induction.csv")
                        if r["tag"]=="z" and r["profile"]==tag and int(r["cells"])==n)
            np.testing.assert_allclose(amp,float(original["dB4_pct_us"]),rtol=1.e-8)
        results.append(dict(profile=tag,cells=n,dx_mm=1600/n,sigma_mm=1000*sigma,nz=resolution,
                            n4_pct_per_us=amp,min_node_density_m3=minimum,full_grid_relative_error=check))
    print(tag,n,*[round(r["n4_pct_per_us"],7) for r in results],
          "relative error",results[0]["full_grid_relative_error"],flush=True)
    return results


if __name__=="__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("grids",nargs="*",type=int)
    args = cli.parse_args()
    records = []
    models = Hill(),Smooth()
    for n in args.grids or (64,80,96,112,160,224,320,448,512):
        for model in models:
            records.extend(evaluate(model,n))
    if not args.grids:
        write_csv(OUT/"refine_induction.csv",records)
