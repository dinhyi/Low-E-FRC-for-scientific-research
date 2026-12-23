"""Exp 22 diagnostics and direct comparison with the read-only Exp 10 complex harmonics.

The archive stores positive-n Fourier coefficients. All overlap amplitudes are
absolute normalized complex inner products; the surface template scores are
their squares. X in the unfiltered table is xi.grad(psi); the comparison uses
r*delta Ephi, i.e. gamma*X for a growing ideal eigenmode before filtering.
"""
from pathlib import Path
import csv
import hashlib
import sys

sys.dont_write_bytecode = True
import numpy as np
from scipy.interpolate import RectBivariateSpline
from scipy.ndimage import gaussian_filter, map_coordinates

HERE = Path(__file__).resolve().parents[1]
OUT = HERE / 'results'
DATA = HERE.parent / '10_v6_mode_structure_diagnosis' / 'results'
SHA = dict(Hill='fb07c9376145ac3b4639f91d6de1159b404a5753c01564226aa585deb47a7002',
           Smooth='e822cfe75bde20a4f06bb197d85ef5c5f984659ab6edf17857a993b1294c1b9e',
           A18='24fbbde2e6812375c55135248ca9cb2d95a92ddd7da359dbc42b444863cd606c')
WIDTHS = (50, 25)
LEVELS = (.2, .4, .6, .8)
R = np.arange(1, 92) * .005
Z = (np.arange(-46, 46) + .5) * .01


def write(name, rows):
    with (OUT / (name + '.csv')).open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def check_input(tag):
    path = DATA / (tag + '.npz')
    assert hashlib.sha256(path.read_bytes()).hexdigest() == SHA[tag]
    with np.load(path, allow_pickle=False) as pack:
        np.testing.assert_array_equal(pack['names'], ['Br', 'Bphi', 'Bz', 'ni', 'Ephi'])
        np.testing.assert_allclose(pack['z'], Z, atol=1e-14)
        np.testing.assert_allclose(pack['r'], R, atol=1e-14)
    return path


def geometry(eq):
    """Exp 10 volume grid and 256-point contours, extended in z for E=1.5."""
    zz = (np.arange(-.4175, .42, .005) if eq.zs < .5 else np.arange(-.6175, .62, .005))
    r, z = np.meshgrid(np.arange(.005, .422, .005), zz)
    mask = eq.flux(r.ravel(), np.abs(z).ravel()).reshape(r.shape) > 0
    assert not np.any(mask[[0, -1]]) and not np.any(mask[:, -1])
    assert np.array_equal(mask, mask[::-1])
    r, z = r[mask], z[mask]
    fields = eq.fields(r, np.abs(z))
    br, bz = np.sign(z) * fields['br'], fields['bz']
    b = np.hypot(br, bz)
    assert np.min(b) > 0
    lines = []
    c, s = np.cos(np.arange(256) * np.pi / 128), np.sin(np.arange(256) * np.pi / 128)
    s[[0, 128]] = 0.  # midplane nodes exactly, including the inner leg
    for level in LEVELS:
        lo = np.zeros_like(c)
        hi = np.minimum(np.where(c < 0, eq.ro, eq.rc - eq.ro) / np.maximum(abs(c), 1e-9),
                        eq.L / np.maximum(abs(s), 1e-9))
        hi *= 1 - 1e-10
        assert np.max(eq.flux(eq.ro + c * hi, abs(s) * hi)) < level
        for _ in range(42):
            mid = .5 * (lo + hi)
            inside = eq.flux(eq.ro + c * mid, abs(s) * mid) > level
            lo, hi = np.where(inside, mid, lo), np.where(inside, hi, mid)
        x, y = eq.ro + mid * c, mid * s
        assert np.max(abs(eq.flux(x, abs(y)) - level)) < 1e-8
        dl = np.hypot(np.roll(x, -1) - x, np.roll(y, -1) - y)
        fld = eq.fields(x, abs(y))
        b1, b2 = np.sign(y) * fld['br'], fld['bz']
        wt = (dl + np.roll(dl, 1)) / (2 * np.hypot(b1, b2))
        assert b2[128] < 0 < b2[0] and np.all(np.isfinite(wt))
        lines.append((level, x, y, wt, x * b2, -x * b1))
    return r, z, br / b, bz / b, lines


def power(a, w):
    return np.sum(abs(a)**2 * w)


def overlap(a, b, w):
    # Complex phase = phase of b relative to a. Independent of overall sign in modulus.
    norm = np.sqrt(power(a, w) * power(b, w))
    return np.sum(a.conj() * b * w) / norm if norm else complex(np.nan, np.nan)


def summarize(sample, geom, odd=False):
    """sample returns Br, Bphi, Bz, Ephi (or Ephi/gamma), in cylindrical coordinates."""
    r, z, br, bz, lines = geom
    dr, dt, dz, ep = sample(r, z)
    B = np.array([dr, dt, dz])
    X = ep * r
    fracs = np.array([power(q, r) for q in (bz * dr - br * dz, br * dr + bz * dz, dt)])
    total = power(B, r)
    np.testing.assert_allclose(fracs.sum(), total, rtol=2e-11, atol=0)
    stats = dict(zip(('fpsi', 'fpar', 'fphi'), fracs / total))
    leg_rows = []
    for level, x, y, wt, radial, axial in lines:
        q = sample(x, y)[3] * x
        fits = {key: abs(overlap(h, q, wt))**2 for key, h in
                [('X_constant', np.ones_like(x)), ('X_radial', radial), ('X_axial', axial)]}
        a, b = q[128], q[0]
        peak = np.max(abs(q))
        weak = min(abs(a), abs(b)) / peak if peak else 0
        resolved = not odd and weak >= .1
        # No phase at a symmetry node. Retain weak-leg phases with an explicit flag.
        phase = np.angle(a * np.conj(b), deg=True) if not odd and weak > 1e-12 else None
        ratio = abs(a) / abs(b) if not odd and abs(b) > 0 else None
        suffix = str(round(100 * level))
        stats['phase' + suffix] = phase
        stats['resolved' + suffix] = int(resolved)
        leg_rows.append(dict(u=level, r_in=x[128], r_out=x[0], ratio=ratio, phase_deg=phase,
                             min_leg_vs_peak=weak, resolved=int(resolved), **fits))
    for key in fits:
        stats[key] = np.mean([row[key] for row in leg_rows])
    return stats, leg_rows, B, X


def direct(mode):
    def sample(r, z):
        xr, _, xz, qr, qt, qz, br, bz = mode.eval(r, z)
        return qr, 1j * qt, qz, xr * bz - xz * br
    return sample


def interpolator(arr):
    """Exactly the cubic interpolation in Exp 10 geometry10.components."""
    spl = [(RectBivariateSpline(Z, R, q.real), RectBivariateSpline(Z, R, q.imag))
           for q in arr.astype(complex)]
    return lambda r, z: np.stack([a.ev(z, r) + 1j * b.ev(z, r) for a, b in spl])


def cartesian(mode):
    """Model on the original 10 mm cell centres. Reuse identical (r, |z|) locations."""
    # The 160^3 box corners outside the chosen computational cylinder are zero.
    # The 4-sigma neighbourhood of the closed region lies inside both domains.
    x, y = np.meshgrid(2 * np.arange(160) - 159, 2 * np.arange(160) - 159, indexing='ij')
    r2, index = np.unique(x*x + y*y, return_inverse=True)
    index = index.reshape(x.shape)
    r = np.sqrt(r2) * .005
    z = (np.arange(80) + .5) * .01
    rr, zz = np.meshgrid(r, z, indexing='ij')
    xr, eta, xz, qr, qt, qz, br, bz = mode.eval(rr, zz)
    phi = np.arctan2(y, x)
    c, s = np.cos(phi)[..., None], np.sin(phi)[..., None]
    real = 2 * np.cos(mode.n * phi)[..., None]
    imag = -2 * np.sin(mode.n * phi)[..., None]  # 2 Re(i exp(i n phi))
    sign = 1 if mode.parity == 'even' else -1
    def mirror(arr, p):
        return np.concatenate((p * arr[..., ::-1], arr), axis=-1)
    # B_r and B_phi have the opposite z-reflection parity to xi_r.
    yield mirror(qr[index] * (c * real) - qt[index] * (s * imag), -sign)
    yield mirror(qr[index] * (s * real) + qt[index] * (c * imag), -sign)
    yield mirror(qz[index] * real, sign)
    # -gamma xi x B0. Filtering Ephi as a scalar would mix n-1 and n+1 incorrectly.
    assert mode.gamma > 0
    er, et = -mode.gamma * eta * bz, mode.gamma * (xr * bz - xz * br)
    yield mirror(er[index] * (c * imag) - et[index] * (s * real), sign)
    yield mirror(er[index] * (s * imag) + et[index] * (c * real), sign)


def reduce_model(mode, widths=WIDTHS):
    """Replicate Exp 10 reduce.project on a single real harmonic, no extra filtering of PIC."""
    theta = np.arange(128) * np.pi / 64
    c, s = np.cos(theta), np.sin(theta)
    idx = np.array([c, s])[:, None, :] * R[None, :, None] / .01 + 79.5
    phase = np.exp(-1j * mode.n * theta) / 128
    # By FFT linearity, apply the cylindrical projection and Fourier projection
    # one Cartesian component at a time instead of keeping several 3-D grids.
    transforms = (((0, c), (1, -s)), ((0, s), (1, c)), ((2, 1.),), ((3, -s),), ((3, c),))
    out = {w: np.zeros((4, len(Z), len(R)), complex) for w in widths}
    for field, components in zip(cartesian(mode), transforms):
        for w in widths:
            f = gaussian_filter(field, w / 10., mode='nearest') if w else field
            samples = np.stack([map_coordinates(q, idx, order=3) for q in f.transpose(2, 0, 1)[34:126]])
            for j, factor in components:
                out[w][j] += np.sum(samples * (factor * phase), axis=-1)
    for a in out.values():
        assert np.isfinite(a).all()
        sign = np.array([-1, -1, 1, 1])[:, None, None] * (1 if mode.parity == 'even' else -1)
        assert np.max(abs(a - sign * a[:, ::-1])) < 1e-10 * np.max(abs(a))
    return out


def pic_series(path, tag, n, width, geom):
    times = (2400, 3200, 4000) if n == 4 else (3200, 4000)
    with np.load(path, allow_pickle=False) as pack:
        for ns in times:
            arr = pack[f'n{n}_t{ns}_w{width}'][[0, 1, 2, 4]]
            stats, _, B, X = summarize(interpolator(arr), geom)
            if ns == 4000 and width == 50:
                # Independent check against the rounded values in the Exp 10 report.
                expected = {('Hill', 4): (.246, .703, .514), ('Smooth', 4): (.252, .547, .667),
                            ('A18', 4): (.455, .131, .852), ('A18', 2): (.391, .527, .200)}
                np.testing.assert_allclose([stats[k] for k in ('fpsi','X_constant','X_radial')],
                                           expected[tag, n], atol=.00055, rtol=0)
            yield ns, stats, B, X


def rates(ns, amplitude):
    """Estimate effective amplitude growth in s^-1 from sparse observations."""
    t, y = np.array(ns) * 1.e-9, np.log(amplitude)
    slope, offset = np.polyfit(t, y, 1)
    local = np.diff(y) / np.diff(t)
    return slope, local[0], local[-1], np.max(abs(y - (slope*t + offset)))


def compare(row, mode, geom, save=True):
    tag, n, parity = row['name'], mode.n, mode.parity
    path = check_input(tag)
    r, z = geom[:2]
    reflected = np.lexsort((r, -z))
    np.testing.assert_allclose(z[reflected], -z, atol=1e-12)
    np.testing.assert_array_equal(r[reflected], r)
    signs = np.array([-1, -1, 1])[:, None] * (1 if parity == 'even' else -1)
    filtered = reduce_model(mode)
    if save:
        dest = OUT / 'projections'
        dest.mkdir(exist_ok=True)
        np.savez_compressed(dest / Path(row['file']).name, r=R, z=Z, names=['Br','Bphi','Bz','Ephi'],
                            **{f'w{w}': a for w, a in filtered.items()})
    result = []
    for width, arr in filtered.items():
        mhd, _, model_B, model_X = summarize(interpolator(arr), geom, odd=(parity=='odd'))
        np.testing.assert_allclose(model_B[:, reflected] * signs, model_B,
                                   atol=1e-9*np.max(abs(model_B)), rtol=1e-9)
        records = []
        for ns, pic, B, X in pic_series(path, tag, n, width, geom):
            partial = .5 * (B + signs * B[:, reflected])
            cB, cX = overlap(model_B, B, r), overlap(model_X, X, r)
            parity_fraction = power(partial, r) / power(B, r)
            assert abs(cB)**2 <= parity_fraction + 1e-9
            rms, rms_p = (np.sqrt(power(q, r) / r.sum()) for q in (B, partial))
            records.append(dict(name=tag, n=n, parity=parity, file=row['file'], ns=ns, sigma=width,
                                gamma=mode.gamma, overlap_B=abs(cB), overlap_X=abs(cX),
                                real_B=cB.real, imag_B=cB.imag, real_X=cX.real, imag_X=cX.imag,
                                pic_parity_B=parity_fraction, overlap_B_parity=abs(overlap(model_B, partial, r)),
                                pic_B_rms_T=rms, pic_B_parity_rms_T=rms_p,
                                **{'mhd_'+k:v for k,v in mhd.items()},
                                **{'pic_'+k:v for k,v in pic.items()}))
        times = [rec['ns'] for rec in records]
        for key, suffix in [('pic_B_rms_T', ''), ('pic_B_parity_rms_T', '_parity')]:
            rate, first, last, dev = rates(times, [rec[key] for rec in records])
            for rec in records:
                rec['gamma_pic'+suffix] = rate
                rec['ratio'+suffix] = mode.gamma/rate if rate != 0 else None
                rec['first_rate'+suffix] = first
                rec['last_rate'+suffix] = last
                rec['max_log_deviation'+suffix] = dev
        result.extend(records)
    return result


def test_projection():
    """A harmonic polynomial is unchanged by the Cartesian Gaussian away from the edge."""
    class Polynomial:
        n, parity, gamma = 2, 'even', 1.

        @staticmethod
        def eval(r, z):
            # r exp(i phi) = x+i y, r^2 exp(2i phi) = (x+i y)^2.
            return r, r, 0.*r, r*z, r*z, r*r, 0.*r, np.ones_like(r)

    r, z = np.meshgrid(R, Z)
    expected = np.array([r*z, 1j*r*z, r*r, r])
    return max(float(np.max(abs(a - expected))) for a in reduce_model(Polynomial()).values())


def main():
    from fem import Mode, Grid
    from energy import decompose
    from equilibria import get
    error = test_projection()
    print('Synthetic harmonic max absolute error', error, flush=True)
    assert error < 1e-10
    with (OUT / 'spectrum.csv').open(encoding='utf-8-sig', newline='') as f:
        rows = list(csv.DictReader(f))
    geoms = {name: geometry(get(name)) for name in sorted({r['name'] for r in rows})}
    metrics, legs, comparisons = [], [], []
    grids = {}
    for row in rows:
        mode = Mode(OUT / row['file'])
        tag, n, parity = row['name'], mode.n, mode.parity
        assert n == int(row['n']) and parity == row['parity'] and mode.eq.name == tag
        np.testing.assert_allclose(mode.gamma, float(row['gamma']), rtol=2e-6)
        geom = geoms[tag]
        summary, detail, _, _ = summarize(direct(mode), geom, odd=(parity=='odd'))
        if abs(mode.ev[0])<1e-5 and float(row['external_mass_share'])>.99999:
            # The closed-region field is leakage from a marginal exterior mode.
            summary = {k:0 if k.startswith('resolved') else None for k in summary}
            for leg in detail:
                for key in ('ratio','phase_deg','min_leg_vs_peak','X_constant','X_radial','X_axial'):
                    leg[key] = None
                leg['resolved'] = 0
        if tag not in grids:
            grids[tag] = Grid(mode.eq,mode.nr,mode.nz,mode.q,mode.rc)
        metrics.append({**row, **summary, **decompose(mode,grids[tag])})
        for info in detail:
            legs.append({k: row[k] for k in ('name', 'n', 'parity', 'closure', 'file')} | info)
        if row['closure'] == 'std' and tag in SHA and (n==4 or (tag=='A18' and n==2)):
            print('Cartesian reduction', tag, n, parity, flush=True)
            comparisons.extend(compare(row, mode, geom))
    assert len(legs) == 4*len(rows) and len(comparisons) == 44
    write('metrics', metrics)
    write('legs', legs)
    write('overlap', comparisons)
    with (OUT/'mesh.csv').open(encoding='utf-8-sig', newline='') as f:
        fine = [r for r in csv.DictReader(f) if r['file'].startswith('mesh/m40/')
                and r['name'] in SHA and (r['n']=='4' or (r['name']=='A18' and r['n']=='2'))]
    rerun = []
    for row in fine:
        rerun.extend(compare(row,Mode(OUT/row['file']),geoms[row['name']],save=False))
    assert len(rerun)==44
    write('overlap_fine',rerun)
    print('Metrics, surfaces, overlaps:', len(metrics), len(legs), len(comparisons))


if __name__ == '__main__':
    main()
