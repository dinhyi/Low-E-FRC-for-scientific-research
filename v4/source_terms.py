"""Disentangle two discrete terms in the initial Faraday derivative.

E_F = (Ti+Te) grad(log n) + [J x B - grad p]/(e <n>)
                     + (Ti+Te) [grad n/<n> - grad(log n)].
All gradients here are nearest-neighbor edge differences, and <n> is the
arithmetic mean of the two node densities. Temperatures are in eV.
"""
import numpy as np
from cases4 import OUT
from equilibrium import Smooth, Hill, Q
from mesh import fields_and_force,load_arrays
from balance_scan import curl, average, electric_edges, _deposit
from data import write_csv
from measure import FieldSpace,smooth,squared


def contribution(total,part,weights):
    return float(np.sum(np.conj(total)*part*weights).real/squared(total,weights))


def separate(model,n):
    dx = 1.6/n
    density,(b,e,j),_ = load_arrays(model,n)
    nd = _deposit(density,2)
    del density,j
    grad = [(np.roll(nd,-1,i)-nd)/dx for i in range(3)]
    mean = [average(nd,i,1) for i in range(3)]
    temp = model.ti+model.te
    electrostatic = [v*(temp/model.ti) for v in electric_edges(model,nd)]
    force = fields_and_force(model,n)[1]
    residual = [(v/Q - (model.ti+model.te)*grad[i])/mean[i] for i,v in enumerate(force)]
    ratio = [temp*grad[i]/mean[i]-electrostatic[i] for i in range(3)]
    faraday_e = [v/(Q*mean[i]) for i,v in enumerate(force)]
    for i in range(3):
        np.testing.assert_allclose(electrostatic[i]+residual[i]+ratio[i],faraday_e[i],rtol=1.e-10,atol=1.e-7)
        np.testing.assert_allclose(e[i]+model.te*grad[i]/mean[i],faraday_e[i],rtol=1.e-10,atol=1.e-7)
    space = FieldSpace((np.arange(n)+.5)*dx-.8)
    b0 = np.stack([average(v,i,1) for i,v in enumerate(b)])
    normB = space.samples.integral(space.magnetic(smooth(b0,dx,50)))

    def faraday(field):
        rate = np.stack([-average(v,i,1)*1.e-6 for i,v in enumerate(curl(field,dx,1))])
        fitted = space.magnetic(smooth(rate,dx,50))
        component,amp,_ = space.transform(fitted,normB)
        return component,amp[4]

    total,amplitude = faraday(faraday_e)
    f,famplitude = faraday(residual)
    g,gamplitude = faraday(ratio)
    if np.sqrt(squared(total-f-g,space.weights)/squared(total,space.weights))>1.e-9:
        raise ArithmeticError("Faraday derivative not reconstructed")
    with np.load(OUT/"induction.npz") as ref:
        np.testing.assert_allclose(total,ref[f"{type(model).__name__.lower()}_{n}_z"],
                                   rtol=1.e-8,atol=1.e-12)
    # Region defined using distance to the axisymmetric separatrix per polar angle.
    from independent import surface
    nz,nr = space.weights.shape
    z = ((np.arange(nz)+.5)*2/nz-1)[:,None]*.4
    r = np.sqrt(.4**2-z*z)*(np.arange(nr)+.5)[None,:]/nr
    d = np.hypot(r,z)
    mus = np.linspace(0.,1.,801)
    distance = np.interp(np.abs(z)/d,mus,surface(model,mus))-d
    layer = np.abs(distance)<=.05
    return dict(profile=type(model).__name__.lower(),grid=n,dx_mm=dx*1000,total_rate_pct_us=amplitude,
                force_rate_pct_us=famplitude,log_rate_pct_us=gamplitude,
                force_projection_pct=100*contribution(total,f,space.weights),
                log_projection_pct=100*contribution(total,g,space.weights),
                last_50mm_power_pct=100*squared(total,space.weights*layer)/squared(total,space.weights))


if __name__=="__main__":
    rows = []
    for model in (Smooth(),Hill()):
        for n in (64,80,96,112):
            result = separate(model,n)
            print(result,flush=True)
            rows.append(result)
    write_csv(OUT/"source_terms.csv",rows)
