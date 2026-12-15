"""Periodic Yee loading. Use exactly the same discrete operators for Hill and Smooth."""
import numpy as np

from equilibrium import Hill, Smooth, Q, MU
from balance_scan import average, curl, _deposit, _correction, electric_edges
from lattice import cell_fields


def vacuum(model,r,z):
    if isinstance(model,Smooth):
        return model.vacuum_scalar(r,z)
    distance = np.maximum(model.radius,np.hypot(r,z))
    return model.bc*z*(2+(model.radius/distance)**3)/3


def fields_and_force(m,n):
    dx = 2*m.half_box/n
    halo = 3
    grid = np.arange(-n//2-halo,n//2+halo)*dx
    nodes = np.ix_(grid,grid,grid)
    x,y,z = nodes
    centers = [v+dx/2 for v in nodes]
    a = [-y*m.potential_factor(np.hypot(x+dx/2,y),z),
         x*m.potential_factor(np.hypot(x,y+dx/2),z),
         np.zeros((len(grid),)*3)]
    b = curl(a,dx,1)
    del a
    # The vacuum gradient must be computed before cropping the non-periodic
    # scalar potential. Only the screened magnetic field and currents are periodic.
    scalar = vacuum(m,np.hypot(centers[0],centers[1]),centers[2])
    cut = .5*(m.radius+m.screen_start)
    h = []
    plasma = []
    for i in range(3):
        radius2 = nodes[i]**2 + centers[(i+1)%3]**2 + centers[(i+2)%3]**2
        grad = (scalar-np.roll(scalar,1,i))/dx
        plasma.append(np.where(radius2>cut*cut,grad,b[i]))
        h.append((b[i]-plasma[i])/MU)
    crop = (slice(halo,-halo),)*3
    applied = [v[crop].copy() for v in curl(h,dx,-1)]
    current = [average(v,i,-1)/MU for i,v in enumerate(curl(plasma,dx,-1))]
    del h,plasma,scalar
    bn = [average(average(b[i],(i+1)%3,-1),(i+2)%3,-1) for i in range(3)]
    force = [average(current[j]*bn[k]-current[k]*bn[j],i,1)[crop].copy()
             for i,(j,k) in enumerate(((1,2),(2,0),(0,1)))]
    return [v[crop].copy() for v in b], force, applied


def norm(vectors):
    return float(np.sqrt(sum(np.sum(v*v) for v in vectors)))


def load_arrays(m,n):
    if n not in (40,48,64,80,96,112):
        raise ValueError("Use a validated grid size")
    d = 2*m.half_box/n
    b,f,jext = fields_and_force(m,n)
    x,y,z = np.ix_(*[(np.arange(2*n)+.5)*(d/2)-m.half_box]*3)
    raw = m.density(np.hypot(x,y),z)
    deposited = _deposit(raw,2)
    div = sum((v-np.roll(v,1,i))/d for i,v in enumerate(f))
    ev = -4*np.sin(np.pi*np.arange(n)/n)**2/d**2
    eig = sum(np.ix_(ev,ev,ev))
    eig[0,0,0] = 1
    unit = Q*(m.ti+m.te)
    target = np.fft.ifftn(np.fft.fftn(div)/eig).real/unit
    target += deposited.mean()-target.mean()
    density = raw + _correction(target-deposited,2)
    nd = _deposit(density,2)
    if (not np.isfinite(density).all() or density.min()<.6*m.bg or
            abs(nd.mean()/raw.mean()-1)>1e-12 or np.max(np.abs(nd-target))>m.peak*1e-11):
        raise ValueError("Failed deposition or positivity check")
    grad = [(np.roll(nd,-1,i)-nd)/d for i in range(3)]
    e = [(f[i]/Q-m.te*grad[i])/average(nd,i,1) for i in range(3)]
    ideal = electric_edges(m,nd)
    dev = [f[i]-unit*grad[i] for i in range(3)]
    divB = sum((np.roll(v,-1,i)-v)/d for i,v in enumerate(b))
    divJ = sum((v-np.roll(v,1,i))/d for i,v in enumerate(jext))
    checks = dict(grid=n,dx_mm=d*1000,mean_density=nd.mean(),min_weight_over_bg=density.min()/m.bg,
                  peak_node_over_target=nd.max()/m.peak,
                  pressure_error_pct=100*norm(dev)/(unit*norm(grad)),
                  E_kinetic_error_pct=100*norm([u-v for u,v in zip(e,ideal)])/norm(ideal),
                  density_correction_pct=100*norm([density-raw])/norm([raw]),
                  max_abs_divB=float(abs(divB).max()),max_abs_divJext=float(abs(divJ).max()),
                  peak_B_T=float(np.max(np.sqrt(sum(v*v for v in b)))),
                  peak_E_Vm=float(np.max(np.sqrt(sum(v*v for v in e)))))
    if checks["max_abs_divB"]>1.e-9 or checks["max_abs_divJext"]>1.e-4:
        raise ArithmeticError(checks)
    return density,(b,e,jext),checks


if __name__=="__main__":
    import sys
    from equilibrium import ROOT
    sys.path.insert(0,str(ROOT / "v2"))
    from cases import control
    from experiment import make_density
    from lattice import lattice
    # A strict equivalence test on the analytic Hill input, then a smooth trial.
    c = control("regression",40,64,120,2)
    reference = make_density(c)
    original = lattice(Hill(),c,reference)
    density,fields,checks = load_arrays(Hill(),40)
    np.testing.assert_allclose(density,reference,rtol=2.e-12)
    for before,after in zip(original,fields):
        for old,new in zip(before,after):
            np.testing.assert_allclose(new,old,rtol=1.e-10,atol=2.e-7)
    print("Hill equivalence passed",checks)
    print("Smooth",load_arrays(Smooth(),96)[2])

