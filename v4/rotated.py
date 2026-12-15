"""Rotate the WHOLE equilibrium, not the plasma relative to its field.

Rotations are proper orthogonal matrices taking local cylinder components
to the laboratory frame. The periodic Cartesian mesh stays fixed.
"""
import numpy as np
from cases4 import ROOT
from equilibrium import Hill, Smooth, MU, Q
from mesh import vacuum, norm
from balance_scan import average, curl, _deposit, _correction, electric_edges

AXES = {"z":(0,0,1),"body":(1,1,1),"face":(1,1,0)}


def basis(tag):
    if tag=="z":
        return np.eye(3)
    z = np.array(AXES[tag],float)
    z /= np.linalg.norm(z)
    x = np.array([1.,-1.,0.])/np.sqrt(2)
    result = np.column_stack([x,np.cross(z,x),z])
    if not np.isclose(np.linalg.det(result),1.) or not np.allclose(result.T@result,np.eye(3)):
        raise ArithmeticError("Bad orientation")
    return result


def cylinder(points, axis):
    z = sum(a*v for a,v in zip(axis,points))
    radius2 = sum(v*v for v in points)-z*z
    return np.sqrt(np.maximum(radius2,0.)), z


def components(m,n,tag):
    """Generalization of v3/mesh.py to an arbitrary direction of the full applied field."""
    direction = basis(tag)[:,2]
    dx = 2*m.half_box/n
    halo = 3
    q = np.arange(-n//2-halo,n//2+halo)*dx
    nodes = np.ix_(q,q,q)
    centers = [v+dx/2 for v in nodes]
    # A = F * (e_axis cross position). Evaluate each component on its own edge.
    potential = []
    for i in range(3):
        j,k = (i+1)%3, (i+2)%3
        factor = direction[j]*nodes[k]-direction[k]*nodes[j]
        points = list(nodes)
        points[i] = centers[i]
        r,z = cylinder(points,direction)
        potential.append(factor*m.potential_factor(r,z))
    b = curl(potential,dx,1)
    del potential,r,z
    scalar = vacuum(m,*cylinder(centers,direction))
    h, plasma = [], []
    cut = 0.5*(m.radius+m.screen_start)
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


def arrays(m,n,tag):
    b,f,jext = components(m,n,tag)
    dx = 2*m.half_box/n
    x = (np.arange(2*n)+.5)*(dx/2)-m.half_box
    raw = m.density(*cylinder(np.ix_(x,x,x),basis(tag)[:,2]))
    deposited = _deposit(raw,2)
    div = sum((v-np.roll(v,1,i))/dx for i,v in enumerate(f))
    ev = -4*np.sin(np.pi*np.arange(n)/n)**2/dx**2
    eig = sum(np.ix_(ev,ev,ev))
    eig[0,0,0] = 1
    unit = Q*(m.ti+m.te)
    target = np.fft.ifftn(np.fft.fftn(div)/eig).real/unit
    target += deposited.mean()-target.mean()
    density = raw + _correction(target-deposited,2)
    nd = _deposit(density,2)
    if (not np.isfinite(density).all() or density.min()<.6*m.bg or
        abs(nd.mean()/raw.mean()-1)>1.e-12 or np.max(np.abs(nd-target))>m.peak*1.e-11):
        raise ValueError("Failed deposition or positivity check")
    grad = [(np.roll(nd,-1,i)-nd)/dx for i in range(3)]
    e = [(f[i]/Q-m.te*grad[i])/average(nd,i,1) for i in range(3)]
    ideal = electric_edges(m,nd)
    dev = [f[i]-unit*grad[i] for i in range(3)]
    divB = sum((np.roll(v,-1,i)-v)/dx for i,v in enumerate(b))
    divJ = sum((v-np.roll(v,1,i))/dx for i,v in enumerate(jext))
    checks = dict(grid=n,dx_mm=dx*1000,orientation=tag,direction=basis(tag)[:,2].tolist(),
                  mean_density=nd.mean(),min_weight_over_bg=density.min()/m.bg,
                  peak_node_over_target=nd.max()/m.peak,
                  pressure_error_pct=100*norm(dev)/(unit*norm(grad)),
                  E_kinetic_error_pct=100*norm([u-v for u,v in zip(e,ideal)])/norm(ideal),
                  max_abs_divB=float(abs(divB).max()),max_abs_divJext=float(abs(divJ).max()),
                  peak_B_T=float(np.max(np.sqrt(sum(v*v for v in b)))),
                  peak_E_Vm=float(np.max(np.sqrt(sum(v*v for v in e)))))
    if checks["max_abs_divB"]>1.e-9 or checks["max_abs_divJext"]>1.e-4:
        raise ArithmeticError(checks)
    return density,(b,e,jext),checks


def check():
    from mesh import load_arrays
    for m in (Hill(), Smooth()):
        d0,f0,ref = load_arrays(m,64)
        for tag in AXES:
            density,fields,checks = arrays(m,64,tag)
            if tag=="z":
                np.testing.assert_allclose(density,d0,rtol=1.e-11)
                for cols,baseline in zip(fields,f0):
                    for calc,expected in zip(cols,baseline):
                        np.testing.assert_allclose(calc,expected,rtol=5.e-10,atol=1.e-6)
            # The full 3-D average must equal the far-field vector, including its direction.
            avg = np.array([v.mean() for v in fields[0]])
            np.testing.assert_allclose(avg,basis(tag)[:,2]*m.report()["uniform_Bz_T"],atol=1.e-12)
            if tag=="body":
                # 120 degree rotation about (1,1,1) permutes Cartesian axes.
                np.testing.assert_allclose(density,density.transpose(2,0,1),rtol=1.e-11)
            print(type(m).__name__,tag,checks["max_abs_divB"],checks["pressure_error_pct"],
                  checks["min_weight_over_bg"],checks["peak_B_T"],flush=True)


if __name__=="__main__":
    check()
