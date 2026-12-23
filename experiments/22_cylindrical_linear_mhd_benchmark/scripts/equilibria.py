"""Experiment 22: SI equilibrium adapters. All inputs are read-only.

psi = r**2 F, u = -psi/psi0. Derivatives of F below use x=r/a, y=z/a.
The experimental screening field is retained in B, never in the mobile J.
"""
from functools import lru_cache
import importlib.util
from pathlib import Path
import sys
import numpy as np
from scipy.constants import elementary_charge as e, proton_mass as mp, mu_0 as mu

HERE = Path(__file__).resolve().parents[1]
ROOT = HERE.parents[1]
RW = .521894377364455
sys.dont_write_bytecode = True


def _load(key, path, **bindings):
    """Run only model definitions, with their historical import names isolated."""
    spec = importlib.util.spec_from_file_location('_e22_' + key, ROOT / path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    old = {k: sys.modules.get(k) for k in bindings}
    old_path = sys.path[:]
    try:
        sys.modules.update(bindings)
        spec.loader.exec_module(mod)
        return mod
    finally:
        sys.path[:] = old_path
        for k, v in old.items():
            if v is None:
                sys.modules.pop(k, None)
            else:
                sys.modules[k] = v


hill = _load('hill', 'v1/hill.py')


@lru_cache(None)
def _model(name):
    if name in ('Hill', 'Sphere'):
        return hill.Hill()
    if name == 'Smooth':
        solver = _load('gs', 'v3/solver.py')
        mod = _load('smooth', 'v3/equilibrium.py', hill=hill, solver=solver)
        return mod.Smooth()
    if name == 'A18':
        _model('Smooth')
        mod = _load('a18', 'experiments/09_v6_a18_10_tsc_4us/scripts/a18.py',
                    equilibrium=sys.modules['_e22_smooth'])
        return mod.A18()
    if name == 'Large':
        mod = _load('large', 'experiments/19_v6_periodic_e15_tsc_4us/scripts/model.py')
        m = mod.Hill(1.5)
        m.far = mod.Hill(1.).f0  # half of Bfar in experiment 19
        return m
    if name == 'Tube':
        mod = _load('tube', 'experiments/13_v6_pec_e15_design/scripts/design.py')
        m = mod.Tube(RW, N=320, E=1.5, L=2., periodic=True, nr0=416).solve()
        assert m.err < 3e-12 and abs(m.A) < 1e-9
        return m
    raise KeyError(name)


def _screen(jet, far, x, y, E, start, end):
    """Product rule for F=far+w(s)(F_free-far), s=hypot(x,y/E)."""
    s = np.maximum(np.hypot(x, y/E), start)
    w0 = end-start
    t = np.clip((s-start)/w0, 0., 1.)
    w = 1-t**3*(10-15*t+6*t*t)
    d = -30*t*t*(1-t)**2 / w0
    d2 = -60*t*(1-t)*(1-2*t)/w0**2
    sx, sy = x/s, y/(E*E*s)
    dx, dy = d*sx, d*sy
    h = d2-d/s
    f, fx, fy, fxx, fxy, fyy = jet
    g = f-far
    return (far+w*g, w*fx+g*dx, w*fy+g*dy,
            w*fxx+2*dx*fx+g*(h*sx*sx+d/s),
            w*fxy+dx*fy+dy*fx+g*h*sx*sy,
            w*fyy+2*dy*fy+g*(h*sy*sy+d/(s*E*E)))


def _sphere(m, x, y, screened):
    s = np.hypot(x, y)
    inside = s < 1.
    q = 1/np.maximum(s, 1.)
    f = m.bc*np.where(inside, .5*(s*s-1), (1-q**3)/3)
    g = m.bc*q**5
    h = np.where(inside, 0., -5*m.bc*q**7)
    jet = (f, x*g, y*g, g+x*x*h, x*y*h, g+y*y*h)
    if not screened:
        return jet
    return _screen(jet, m.bc/3, x, y, 1., m.screen_start/m.radius, m.screen_end/m.radius)


class Equilibrium:
    def __init__(self, name, bg):
        self.name, self.bg, self.m = name, bg, _model(name)
        m = self.m
        ref = _model('Hill')
        self.a = ref.radius
        self.zs = self.a*(1.5 if name in ('Tube', 'Large') else 1.)
        self.rho_peak = ref.peak*mp
        self.dp = (ref.peak-ref.bg)*(ref.ti+ref.te)*e
        self.pb = ref.bg*(ref.ti+ref.te)*e
        self.rc = RW if name == 'Tube' else ref.half_box
        self.L = 1.2 if name in ('Large', 'Sphere') else ref.half_box
        self.periodic = name != 'Sphere'
        if name == 'Tube':
            self.ro, self.bc, self.psi0 = self.a*m.xo, 2*m.K*m.F[0, 0], m.K*self.a**2*m.M
        elif name in ('Smooth', 'A18'):
            self.ro, self.bc, self.psi0 = m.ro, m.bc, m.psi0
        else:
            self.ro, self.bc, self.psi0 = self.a/np.sqrt(2), m.bc, m.bc*self.a**2/8
        self.tau = self.a*np.sqrt(mu*self.rho_peak)/self.bc

    def flux(self, r, z):
        """Normalized flux u using the original definitions (also for contour finding)."""
        m = self.m
        r, z = np.broadcast_arrays(np.asarray(r, float), np.abs(np.asarray(z, float)))
        if self.name == 'Sphere':
            f = _sphere(m, r/self.a, z/self.a, False)[0]
        elif self.name == 'Tube':
            f = -m.K*m.spl.ev(r/self.a, z/self.a)
        elif self.name == 'Large':
            f = m.F(r, z, self.L, 2*m.far)
        else:
            f = m.potential_factor(r, z)
        return -(r*r)*f/self.psi0

    def _profile(self, u):
        """Return excess pressure in units of Delta p and its derivative."""
        if self.name == 'Smooth':
            gs = sys.modules['_e22_gs']
            return gs.profile(u, self.m.width), gs.slope(u, self.m.width)
        if self.name == 'A18':
            m = self.m
            t = np.clip(u/m.width, 0, 1)
            y = np.where(u >= m.width, u-m.width/2,
                         m.width*t**4*(2.5-3*t+t*t))/(1-m.width/2)
            dy = t**3*(10-15*t+6*t*t)/(1-m.width/2)
            den = np.tanh(m.b+m.c+m.d)-np.tanh(m.b)
            g = np.tanh(m.b+m.c*y+m.d*y**3)
            return (g-np.tanh(m.b))/den, (1-g*g)*(m.c+3*m.d*y*y)*dy/den
        return np.maximum(u, 0.), (u > 0.).astype(float)

    def fields(self, r, z):
        r, z = np.broadcast_arrays(np.asarray(r, float), np.asarray(z, float))
        x, y = r/self.a, np.abs(z)/self.a
        m = self.m
        if self.name in ('Sphere', 'Hill'):
            jet = _sphere(m, x, y, self.name == 'Hill')
        elif self.name == 'Large':
            jet = _large(m, x, y)
        elif self.name == 'Tube':
            if np.any(r > self.rc+1e-12) or np.any(np.abs(z) > self.L+1e-12):
                raise ValueError('outside conducting cylinder')
            jet = tuple(-m.K*m.spl.ev(x, y, dx=i, dy=j)
                        for i, j in ((0,0), (1,0), (0,1), (2,0), (1,1), (0,2)))
        else:
            jet = _green(m, x, y)
        f, fx, fy, fxx, fxy, fyy = jet
        fx = np.where(x == 0., 0., fx)
        sign = np.sign(z)
        if self.periodic:
            sign = np.where(np.abs(z) == self.L, 0., sign)
        fy = sign*fy
        fxy = np.where(x == 0., 0., sign*fxy)
        u = -r*r*f/self.psi0
        excess, slope = self._profile(u)
        # grad psi = r (Bz, -Br). Jphi = r dp/dpsi. No curl(B_ext) here!
        return dict(br=-x*fy, bz=2*f+x*fx,
                    brr=-(fy+x*fxy)/self.a, brz=-x*fyy/self.a,
                    bzr=(3*fx+x*fxx)/self.a, bzz=(2*fy+x*fxy)/self.a,
                    jp=-r*self.dp*slope/self.psi0, u=u,
                    p=self.pb+self.dp*excess,
                    # Isolate inertia outside the separatrix. The equilibrium
                    # pressure and all closed-region quantities stay fixed.
                    rho=self.rho_peak*np.where(u>0,.1+.9*excess,self.bg))

    def currents(self, r, z, fields=None):
        """J_phi decomposition. Preserve finite GS/spline residual separately from coils."""
        b = self.fields(r, z) if fields is None else fields
        total = (b['brz']-b['bzr'])/mu
        jp = b['jp']
        if self.name in ('Sphere', 'Tube'):
            shell = np.zeros_like(total, dtype=bool)
        else:
            radius = np.hypot(r, np.asarray(z)*self.a/self.zs)
            shell = (radius > hill.Hill.screen_start) & (radius < hill.Hill.screen_end)
        ext = np.where(shell, total, 0.)
        return dict(total=total, jp=jp, jext=ext, residual=total-jp-ext)


@lru_cache(None)
def get(name, bg=.1):
    if not 0 < bg < 1:
        raise ValueError('invalid background density fraction')
    return Equilibrium(name, bg)


def _large(m, x, y):
    """Confocal quadratures of experiment 19. Their upper-end terms cancel in grad F."""
    E = m.E
    A, J, K, *_ = m.confocal(x*hill.Hill.radius, y*hill.Hill.radius)
    q = x*x + y*y - 1 - E*E
    c = E*E*(x*x-1) + y*y
    lam = np.maximum(0., .5*(q+np.sqrt(np.maximum(0., q*q+4*c))))
    X, Y = 1/(1+lam), 1/(E*E+lam)
    # dlam/dx, dlam/dy from x^2 X + y^2 Y = 1 in the exterior.
    den = np.where(c > 0., (x*X)**2+(y*Y)**2, 1.)
    wx = np.where(c > 0., -Y**1.5*x*X/den, 0.)
    wy = np.where(c > 0., -Y**1.5*y*Y/den, 0.)
    dA = m.scale*2*Y/(1-(E*E-1)*Y)**2
    dJ, dK = dA*X, dA*Y
    j, k = J-m.h/4, K+m.h
    jet = (m.f0-A+j*x*x+k*y*y, 2*x*j, 2*y*k,
           2*j+2*x*dJ*wx, 2*x*dJ*wy, 2*k+2*y*dK*wy)
    # L=1.20 m, so min(0.76*E,L-0.04)=0.76*E; the two cutoff ellipsoids are similar.
    return _screen(jet, m.far, x, y, E, .52/hill.Hill.radius, .76/hill.Hill.radius)


def _green(m, x, y):
    """Differentiate the very same tensor-product spline as Smooth / A18."""
    r = np.hypot(x, y)
    keep = r < m.screen_end/m.radius
    out = [np.full(x.shape, m.constant)] + [np.zeros(x.shape) for _ in range(5)]
    if np.any(keep):
        s = r[keep]
        X, Y = x[keep], y[keep]
        d = np.where(s > 0., s, 1.)
        sx, sy = X/d, Y/d
        ux, uy = -sy*sx/d, (1.-sy*sy)/d  # mu = y/s
        v, vs, vu, vss, vsu, vuu = (
            -m.scale*m.interp.ev(s, sy, dx=i, dy=j)
            for i, j in ((0,0), (1,0), (0,1), (2,0), (1,1), (0,2)))
        def second(si, sj, ui, uj, delta):
            sij = (delta-si*sj)/d
            uij = -(si*uj+sj*ui+sy*sij)/d
            return (vss*si*sj+vsu*(si*uj+sj*ui)+vuu*ui*uj+vs*sij+vu*uij)
        shape = m.shaping
        values = (m.constant+shape*(Y*Y-X*X/4)+v,
                  vs*sx+vu*ux-shape*X/2, vs*sy+vu*uy+2*shape*Y,
                  second(sx, sx, ux, ux, 1)-shape/2,
                  second(sx, sy, ux, uy, 0),
                  second(sy, sy, uy, uy, 1)+2*shape)
        for dst, src in zip(out, values):
            dst[keep] = src
    return _screen(out, m.constant, x, y, 1., m.screen_start/m.radius, m.screen_end/m.radius)


def audit_case(name):
    """Finite differences from reference models independent of analytic jet implementation."""
    eq = get(name)
    m = eq.m
    # Fixed off-grid points in the positive quadrant, cylindrical quadrature weights r.
    r, z = np.random.default_rng(2207).uniform(.0002, [eq.rc-.0002, eq.L-.0002], (12000, 2)).T
    f = eq.fields(r, z)
    currents = eq.currents(r, z, f)
    ref = _model('Hill')

    def pressure(rr, zz):
        if name == 'Tube':
            excess = np.maximum(0., (rr/eq.a)**2*m.spl.ev(rr/eq.a, zz/eq.a)/m.M)
            return eq.pb+eq.dp*excess
        return m.density(rr, zz)*e*(ref.ti+ref.te)

    def psi(rr, zz):
        if name == 'Sphere':
            s = np.hypot(rr, zz)/eq.a
            return eq.bc*rr**2*np.where(s < 1., .5*(s*s-1), (1-s**-3)/3.)
        return -eq.psi0*eq.flux(rr, zz)

    pref = pressure(r, z)
    np.testing.assert_allclose(f['p'], pref, rtol=2.e-12)
    np.testing.assert_allclose(f['rho'], mp*pref/(e*(ref.ti+ref.te)), rtol=2.e-12)
    np.testing.assert_allclose(eq.flux(r, z), f['u'], atol=1e-13, rtol=1e-13)
    np.testing.assert_allclose([eq.flux(eq.a, 0.), eq.flux(eq.ro, 0.)], [0., 1.], atol=1e-9)
    np.testing.assert_allclose(eq.fields(0., 0.)['bz'], -eq.bc, atol=1e-12)
    assert (f['jp'] <= 0.).all()
    assert np.all(f['jp'][f['u'] <= 0.] == 0.)
    assert not np.any((f['jp'] != 0.) & (currents['jext'] != 0.))
    div = f['brr']+f['bzz']+f['br']/r
    assert np.max(np.abs(div)) < 1e-11

    # No centered derivative across a sharp separatrix.
    h = 5e-7
    pfd, bfd, dfd, bexact, dexact, forces = [], [], [], [], [], []
    valid = np.ones_like(r, dtype=bool)
    for axis, dr, dz in [('r', h, 0.), ('z', 0., h)]:
        plus = (r+dr, z+dz)
        minus = (r-dr, z-dz)
        fp, fm = eq.fields(*plus), eq.fields(*minus)
        valid &= (fp['u']*fm['u'] > 0.)
        pfd.append((pressure(*plus)-pressure(*minus))/(2*h))
        bfd.append((psi(*plus)-psi(*minus))/(2*h*r))
        bexact.append(f['bz'] if axis == 'r' else -f['br'])
        forces.append(f['jp']*bexact[-1])
        for k in ('br', 'bz'):
            dfd.append((fp[k]-fm[k])/(2*h))
            dexact.append(f[k+axis])

    def rel(actual, expected, mask=valid):
        diff = np.asarray(actual)-np.asarray(expected)
        return np.sqrt(np.sum(r*mask*diff**2)/np.sum(r*mask*np.asarray(expected)**2))

    # Estimate local distance to psi=0 to expose interpolation errors at a current jump.
    off_edge = (np.abs(f['u'])*eq.psi0 > .005*r*np.hypot(f['br'], f['bz']))
    gs_error = ''
    if name == 'Tube':
        # Check the original finite-volume source (volume fraction), not a pointwise step.
        g = m.F
        lr = m.up[:,None]*np.diff(g, axis=0)+m.lo[:,None]*(np.roll(g, 1, axis=0)[:-1]-g[:-1])
        lz = np.diff(np.pad(g[:-1], ((0,0), (1,1)), mode='reflect'), 2, axis=1)
        gs_error = np.max(abs((lr+lz)*m.N**2+m.S[:-1]))
        assert gs_error < 1e-7

    row = dict(case=name, Rs_m=eq.a, Zs_m=eq.zs, RO_m=eq.ro, Rc_m=eq.rc,
               L_m=eq.L, Bc_T=eq.bc, tau_r_us=eq.tau*1e6,
               psi0_Wb_per_rad=eq.psi0, Nsample=r.size, Ndiff=valid.sum(),
               divB_max_T_m=np.max(abs(div)), B_from_psi_rel=rel(bexact, bfd),
               dB_rel=rel(dexact, dfd), JcrossB_vs_gradp_rel=rel(forces, pfd),
               Jp_min_A_m2=f['jp'].min(), Jp_outside_max_A_m2=np.max(abs(f['jp'][f['u'] <= 0.])),
               Jext_abs_max_A_m2=np.max(abs(currents['jext'])),
               Jres_all_over_Jp=rel(currents['total']-currents['jext'], f['jp'], True),
               Jres_core_over_Jp=rel(currents['total'], f['jp'], f['u'] > .1),
               Jres_off5mm_over_Jp=np.sqrt(np.sum(r*off_edge*currents['residual']**2)/
                                           np.sum(r*f['jp']**2)),
               tube_discrete_GS_max=gs_error,
               Br_wall_max_T=np.max(abs(eq.fields(eq.rc, np.linspace(0., eq.L, 257))['br'])))
    assert max(row[k] for k in ('B_from_psi_rel', 'dB_rel', 'JcrossB_vs_gradp_rel')) < 2e-7, row
    if name == 'Tube':
        assert row['Br_wall_max_T'] < 1e-10
    assert row['Jres_core_over_Jp'] < .002
    assert row['Jres_off5mm_over_Jp'] < .002
    return row


if __name__ == '__main__':
    import csv
    cases = ('Sphere', 'Hill', 'Smooth', 'A18', 'Tube', 'Large')
    rows = [audit_case(k) for k in cases]
    with (HERE/'results'/'balance.csv').open('w', newline='', encoding='utf8') as dst:
        output = csv.DictWriter(dst, fieldnames=rows[0])
        output.writeheader()
        output.writerows(rows)
    print('Verified model imports, B derivatives, J decomposition, and Jp x B vs grad p:', cases)



