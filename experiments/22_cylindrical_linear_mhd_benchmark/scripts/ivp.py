"""M1 independent Hill IVP. Run with python -B.

v is continuous Q2. b and p1 live at independent Gauss points, staggered
one half step from v. Integrate linear induction, adiabatic pressure and
momentum explicitly, solving only the constant velocity mass matrix.
No eigenvalue/eigenvector enters the evolution or growth fit.
"""
import os
import sys
from pathlib import Path
import json

for _key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_key] = "1"
sys.dont_write_bytecode = True

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu
from scipy.constants import mu_0, proton_mass, elementary_charge

HERE = Path(__file__).resolve().parents[1]
OUT = HERE / 'results'
sys.path.insert(0, str(HERE.parents[1] / 'v1'))
from hill import Hill


def basis(n, upper, order):
    """1D nodal Q2 to Gauss point interpolant and derivative."""
    t, w = np.polynomial.legendre.leggauss(order)
    h = upper/n
    x = h*(np.arange(n)[:, None] + (1+t)*.5)
    def assemble(local):
        op = sp.kron(sp.eye(n), np.array(local).T, format='csr')
        idx = (2*np.arange(n)[:, None] + np.arange(3)).ravel()
        return op @ sp.eye(2*n+1, format='csr')[idx]
    val = assemble([t*(t-1)*.5, 1-t*t, t*(t+1)*.5])
    der = assemble([t-.5, -2*t, t+.5]) * (2/h)
    return x.ravel(), np.tile(w*h/2, n), val, der


def hill_field(eq, r, z):
    """Dimensionless analytic derivatives of v1 potential, lengths in a.

    psi = r^2 F(R), g = F'/R, h = g'/R.  The screen changes induction
    but supplies no mobile current.  Jp is in units Bc/(mu_0 a).
    """
    R = np.hypot(r, z)
    inside = R < 1
    s = np.maximum(R, 1)
    width = (eq.screen_end-eq.screen_start)/eq.radius
    t = np.clip((R-eq.screen_start/eq.radius)/width, 0, 1)
    w = 1 - t**3*(10-15*t+6*t*t)
    dw = -30*t**2*(1-t)**2/width
    ddw = -60*t*(1-t)*(1-2*t)/width**2
    f = eq.potential_factor(eq.radius*r, eq.radius*z)/eq.bc
    g = np.where(inside, 1., w/s**5-dw/(3*s**4))
    h = np.where(inside, 0., (-15*w/s**7+7*dw/s**6-ddw/s**5)/3)
    br, bz = -r*z*g, 2*f+r*r*g
    brr, brz = -z*(g+r*r*h), -r*(g+z*z*h)
    bzr, bzz = r*(4*g+r*r*h), z*(2*g+r*r*h)
    rho = eq.density(r*eq.radius, z*eq.radius)/eq.peak
    p = rho*eq.peak*(eq.ti+eq.te)*elementary_charge*mu_0/eq.bc**2
    jp = np.where(inside, -5*r, 0.)
    assert np.max(np.abs(brr+br/r+bzz)) < 1e-12
    assert np.max(np.abs((brz-bzr-jp)[inside])) < 1e-12
    return br, bz, brr, brz, bzr, bzz, jp, rho, p


def setup(nr=12, nz=12, order=4):
    """Return the two first-order linear maps, mass inverse and smooth seed."""
    eq = Hill()
    upper = eq.half_box/eq.radius
    r1, wr, R, dR = basis(nr, upper, order)
    z1, wz, Z, dZ = basis(nz, upper, order)
    r, z = [m.ravel() for m in np.meshgrid(r1, z1, indexing='ij')]
    vol = np.kron(wr, wz)*r
    br, bz, brr, brz, bzr, bzz, jp, rho, p = hill_field(eq, r, z)
    # Odd reflection at z = 0 and periodic half-box. At the outer radial
    # wall v_r vanishes. On axis the n=1 conditions are v_r=eta and v_z=0.
    ri, zi = np.mgrid[:2*nr+1, :2*nz+1]
    free = np.ones(ri.shape+(3,), bool)
    free[:, [0,-1], :2] = False
    free[-1, :, 0] = False
    free[0, :, 1:] = False
    ids = np.full(free.shape, -1, int)
    ids[free] = np.arange(free.sum())
    ids[0, :, 1] = ids[0, :, 0]
    nz_idx = np.flatnonzero(ids >= 0)
    lift = sp.csr_matrix((np.ones(len(nz_idx)), (nz_idx, ids.ravel()[nz_idx])),
                         shape=(ids.size, free.sum()))
    V = sp.kron(R, Z, format='csr')
    Vr = sp.kron(dR, Z, format='csr')
    Vz = sp.kron(R, dZ, format='csr')
    U, E, W = (lift[i::3] for i in range(3))
    u, e, w = V@U, V@E, V@W
    ur, uz, er, ez, wr, wz = Vr@U, Vz@U, Vr@E, Vz@E, Vr@W, Vz@W
    div = ur + wz + sp.diags(1/r)@(u-e)
    # Curl(v x B), with i*eta the toroidal component for exp(+i phi).
    # A = u*Bz - w*Br, so br_dot = d_z A + eta*Br/r, etc.
    d = sp.diags
    A = d(bz)@u - d(br)@w
    qr = d(bzz)@u + d(bz)@uz - d(brz)@w - d(br)@wz + d(br/r)@e
    qt = d(br)@er + d(bz)@ez + d(brr+bzz)@e
    qz = -d(bzr)@u - d(bz)@ur + d(brr)@w + d(br)@wr + d(1/r)@(d(bz)@e-A)
    dp = -d(5*p/3)@div - d(jp)@A
    induction_pressure = sp.vstack([qr, qt, qz, dp], format='csr')
    # Momentum tested by virtual velocity. No algebraic symmetrization.
    # -curl(test x B) . b + test . (Jp x b) + div(test)*p1
    weak = sp.vstack([-qr - d(jp)@w, -qt, -qz + d(jp)@u, div], format='csr')
    momentum = (weak.T @ d(np.tile(vol, 4))).tocsr()
    mass = sum(mat.T @ d(vol*rho) @ mat for mat in (u,e,w)).tocsc()
    solve_mass = splu(mass).solve
    # A smooth local rotation, with no initial magnetic/pressure perturbation.
    rr, zz = ri*upper/(2*nr), zi*upper/(2*nz)
    seed = np.stack((zz, zz, -rr), axis=-1)
    seed *= (np.exp(-rr**2-zz**2)*(1-(rr/upper)**2)*(1-(zz/upper)**2)**2)[...,None]
    v0 = seed[free]
    v0 /= np.sqrt(v0 @ (mass@v0))
    tau = eq.radius*np.sqrt(mu_0*proton_mass*eq.peak)/eq.bc
    return induction_pressure, momentum, mass, solve_mass, lift, seed.shape, v0, tau


def integrate(system, step, end=18.0):
    derivative, force, mass, inverse, lift, shape, v0, tau = system
    v = v0.copy()
    bp = np.zeros(derivative.shape[0])
    intervals = round(end/step)
    assert abs(intervals*step-end) < 1e-10
    records = [(0., 1.)]
    every = round(.05/step)
    for k in range(1, intervals+1):
        bp += (step if k > 1 else .5*step)*(derivative@v)
        v += step*inverse(force@bp)
        if k % every == 0:
            a = np.sqrt(v@(mass@v))
            if not np.isfinite(a) or a > 1.e100:
                raise FloatingPointError(f'IVP unstable at {k*step:g} tau')
            records.append((k*step, a))
    t, amp = np.array(records).T
    fits = []
    for lo, hi in ((.50*end, .75*end), (.75*end, end)):
        sl = (t >= lo) & (t <= hi)
        slope, b = np.polyfit(t[sl], np.log(amp[sl]), 1)
        residual = np.log(amp[sl]) - slope*t[sl] - b
        fits.append(dict(start_tau=lo, stop_tau=hi, gamma_tau=slope,
                         gamma_s=slope/tau, max_abs_log_residual=float(abs(residual).max())))
    return dict(dt_tau=step, steps=intervals, fits=fits), t, amp, (lift@v).reshape(shape)


def run(order, prefix, data):
    system = setup(order=order)
    rows = []
    for name, dt in [('base', .003125), ('fine', .0015625)]:
        row, time, amp, vel = integrate(system, dt)
        rows.append(row)
        data[prefix+name+'_time_tau'] = time
        data[prefix+name+'_velocity_norm'] = amp
        data[prefix+name+'_final_velocity'] = vel
    result = dict(equilibrium='v1.Hill', n=1, parity='odd', nr=12, nz=12, order=order,
                  tau_s=system[-1], seed='smooth local rotation', runs=rows)
    growth = rows[1]['fits'][-1]['gamma_s']
    result['gamma_ivp'] = growth
    result['dt_rel'] = abs(1-rows[0]['fits'][-1]['gamma_s']/growth)
    result['window_rel'] = abs(1-rows[1]['fits'][0]['gamma_s']/growth)
    # Results from the eigensolver enter only after both time series are fitted.
    path = OUT/('m1_ivp.npz' if order == 4 else f'm1_ivp_q{order}.npz')
    if path.exists():
        with np.load(path, allow_pickle=False) as eig:
            assert eig['name'] == 'Hill' and eig['parity'] == 'odd' and eig['n'] == 1
            assert eig['G'] == 5/3 and eig['bg'] == .1 and eig['q'] == order
            assert eig['rc'] == eig['L'] == .8 and not eig['conformal']
            assert eig['x'].shape == vel.shape
            gamma = float(eig['gamma'])
            result.update(gamma_eig=gamma, rel_error=abs(1-growth/gamma))
            mass, lift = system[2], system[4]
            def normalize(x):
                v = (lift.T@x.ravel()) / np.asarray(lift.sum(axis=0)).ravel()
                return v/np.sqrt(v@(mass@v))
            result['velocity_overlap'] = abs(normalize(vel)@(mass@normalize(eig['x'])))
    print({k:v for k,v in result.items() if k != 'runs'}, flush=True)
    return result


def main():
    data = {}
    result = run(4, '', data)
    result['q8'] = run(8, 'q8_', data)
    OUT.mkdir(exist_ok=True)
    np.savez_compressed(OUT/'ivp.npz', **data)
    (OUT/'ivp.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n',
                               encoding='utf-8')


if __name__ == '__main__':
    main()
