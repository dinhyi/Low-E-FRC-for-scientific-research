"""Scalar-only Exp 23 workflows. Filtered runs replace only the requested cases."""
from time import perf_counter
import gc
import math

import numpy as np

from . import cases, storage as st
from .diagnostics import diagnose
from .equilibrium import solve, encode_npz, load_npz, EquilibriumError
from .legacy import source, module
from .pressure import RS, HillLaw, law_for, MU0

R = st.RESULTS


def replay():
    """Frozen data are checks, never inputs to the nonlinear solves."""
    version = st.code_id()
    rows = []
    for name, key, fname, tag in (
            ('03', 'verify19', 'equilibria', 3), ('15', 'design', 'equilibria', 'periodic'),
            ('16', 'solve16', 'equilibria', 'close160'), ('17', 'solve17', 'equilibrium', 'periodic'),
            ('18', 'solve18', 'equilibrium', 'periodic'), ('19', 'verify19', 'equilibria', 'L120')):
        path = source(key).parents[1]/'results'/(fname+'.csv')
        frozen, = [r for r in st.read_csv(path) if r['case'] == tag and
                   (r.get('N') == 320 or r.get('dx_mm') == 1.25)]
        if key == 'verify19':
            eq = module('equilibria').get('Hill' if name == '03' else 'Large')
            d = module(key).criterion(eq.zs/RS,320)[3]
            calc = (eq.a, eq.zs, 2e3*np.pi*eq.psi0, eq.bc, eq.tau*1e6, d.min())
            ref = (frozen['rs'], frozen['zs'], frozen['phi_mWb'], -frozen['center_T'],
                   frozen['tau_us'], frozen['Dmin'])
        else:
            mode = {'15':'natural','16':'fixed_unshaped'}.get(name,'fixed_shaped')
            g = solve(frozen['rw_m'], 1. if name=='17' else 1.5, HillLaw(), 320, mode)
            metrics = diagnose(g)
            calc = (g.rs, g.zs, metrics['phi_mwb'], metrics['bc_t'], metrics['tau_us'],
                    metrics['d_min'])
            ref = (frozen['rs_m'], frozen['zs_m'], frozen['phi_mWb'], -frozen['Bz0_T'],
                   frozen.get('tau_actual_us', frozen.get('tau_A_us')), frozen['D_min'])
        for field, x, target, tol in zip(('rs_m','zs_m','phi_mwb','bc_t','tau_us','d_min'),
                                         calc, ref, (2e-6,2e-6,2e-3,2e-5,2e-5,2e-3)):
            delta = abs(x-target) if x is not None else math.inf
            rows.append(dict(experiment=name, field=field, value=x, reference=target,
                             abs_error=delta, tolerance=tol, passed=delta<tol,
                             source=path.relative_to(st.ROOT).as_posix(), version=version))
        print('Exp', name, 'PASS' if all(r['passed'] for r in rows[-6:]) else 'FAIL', flush=True)
    st.save_csv(R/'legacy.csv', rows)
    if not all(r['passed'] for r in rows):
        raise ArithmeticError('legacy mismatch: inspect results/legacy.csv')


def _record(case, N, limits):
    g = solve(case.rw, case.E, law_for(case.b), N, case.mode)
    r = diagnose(g, limits['guard_mm']/1000)
    x = g.x[:, None]
    j = g.K*x*g.law.slope(g.j*g.F/g.M)/(MU0*RS)
    r.update(converged=True, rs_m=g.rs, zs_m=g.zs, rw_m=g.rw,
             rs_error_mm=abs(g.rs-RS)*1000, rw_error_mm=abs(g.rw-case.rw)*1000,
             elongation_rel=abs(g.zs/(g.rs*case.E)-1), A=float(g.A), C=float(g.C),
             M=g.M, K_t=g.K, nr=len(g.x)-1, nz=len(g.z)-1, err=g.err, iterations=g.it+1,
             ns_over_np=g.law.sep_ratio, j_peak_ma_m2=j.max()/1e6,
             psi_cos_wb_rad=-g.K*g.rw**2*g.A)
    if any(isinstance(v, (float, np.floating)) and not np.isfinite(v) for v in r.values()):
        raise EquilibriumError('non-finite diagnostic')
    return r


def _merge(path, rows, names):
    previous = st.read_csv(path) if names and path.exists() else []
    st.save_csv(path, [r for r in previous if r['case'] not in names]+rows)


def _preferred(records, cfg, limits):
    """At most one fixed-size preview table per configuration."""
    def rank(r):
        return (r['mode']=='natural', abs(r['b']-cfg['linear']['focus_b']),
                abs(r['j_width_mm']-limits['width_target_mm']))
    for name in cases.NAMES:
        ok = [r for r in records if r['case']==name and r['passed'] and r['b']]
        if ok:
            yield min(ok, key=rank)


def materialize(row, *, use_preview=True):
    path = R/'selected'/(row['case']+'.npz')
    if (use_preview and row.get('table_sha256') and path.is_file()
            and st.digest(path)==row['table_sha256']):
        g = load_npz(path)
    else:
        g = solve(row['rw_target'],row['E'],law_for(row['b']),row['N'],row['mode'])
    if g.mode != row['mode'] or g.law.b != row['b'] or g.N != row['N']:
        raise ArithmeticError('wrong equilibrium ID')
    np.testing.assert_allclose([g.K,g.M,g.rw,g.rs,g.zs,g.A,g.C],
                               [row[k] for k in ('K_t','M','rw_m','rs_m','zs_m','A','C')],
                               rtol=1.e-8,atol=1.e-10)
    return g


def export(row, limits):
    path = R/'selected'/(row['case']+'.npz')
    st.publish(path, encode_npz(materialize(row)), cap=limits['table_bytes'])
    return st.digest(path)


def equilibrium(cfg, criteria, names=None, coarse=False):
    dest = R/'coarse' if coarse else R
    levels = cfg['levels'][:1] if coarse else cfg['levels']
    c, limits = criteria['gs'], criteria['storage']
    version = st.code_id()
    records, changes, cache = [], [], {}
    for case in cases.matrix(cfg,names):
        prev, start = None, perf_counter()
        for N in levels:
            r = dict(**case.fields(), N=N, version=version, preliminary=coarse)
            cache_key = (case.mode,case.E,case.b,N)
            try:
                if case.mode=='natural' and cache_key in cache:
                    r.update(cache[cache_key])
                    r['rw_error_mm'] = 1000*abs(r['rw_m']-case.rw)
                else:
                    numerical = _record(case,N,c)
                    r.update(numerical)
                    if case.mode == 'natural':
                        cache[cache_key] = numerical
            except (ArithmeticError, ValueError, AssertionError, IndexError,
                    np.linalg.LinAlgError, EquilibriumError) as exc:
                r.update(converged=False,error=f'{type(exc).__name__}: {exc}')
            bad = cases.gs_reasons(r,c)
            if prev is not None:
                delta = None
                if r['converged'] and prev['converged']:
                    delta = abs(r['phi_mwb']/prev['phi_mwb']-1)
                ok = delta is not None and delta<c['flux_change_rel']
                if not ok:
                    bad.append('flux_change_rel')
                changes.append(dict(**case.fields(), N0=prev['N'], N1=N, flux_change_rel=delta,
                                    passed=ok, version=version,
                                    **{k:r.get(k) for k in ('gs_max','force_l2','force_sep','force_sol',
                                                           'guard_max_u','j_width_mm','d_edge_min')}))
            r.update(passed=not bad, reasons='|'.join(bad), peak_bytes=st.check_rss(limits['gs_rss_mib']))
            records.append(r)
            prev = r
        print(case.key, f'{perf_counter()-start:.2f}s', prev['reasons'] or 'PASS', flush=True)
    if not coarse:
        for row in _preferred([r for r in records if r['N']==levels[-1]], cfg, c):
            row['table_sha256'] = export(row, limits)
    _merge(dest/'equilibria.csv',records,names)
    _merge(dest/'convergence.csv',changes,names)
    if not any(r['converged'] for r in records):
        raise EquilibriumError('no converged rows; inspect equilibria.csv')


def fine_rows(cfg, names=None):
    version = st.code_id()
    rows = [r for r in st.read_csv(R/'equilibria.csv') if not names or r['case'] in names]
    expected = {(case.key,N) for case in cases.matrix(cfg,names) for N in cfg['levels']}
    if (len(rows)!=len(expected) or {(r['id'],r['N']) for r in rows} != expected
            or any(r['version']!=version or r['preliminary'] for r in rows)):
        raise ValueError('missing/stale equilibrium rows; rerun equilibrium for these cases')
    return [r for r in rows if r['N']==cfg['levels'][-1]]


ENERGY = ('bend','bcomp','pcomp','gradp','current','sum_energy','curl_energy',
          'magnetic_bending','gas_compression','magnetic_compression','pressure_curvature',
          'curvature_remainder','kin_r','kin_phi','kin_z','sol_inertia_share')


def mesh_error(base, fine, c):
    if max(abs(base['lambda0']),abs(fine['lambda0'])) < c['near_zero_lambda']:
        return 0.
    if fine['gamma_tau'] == base['gamma_tau'] == 0:
        return abs(fine['lambda0']-base['lambda0'])/max(abs(fine['lambda0']),c['near_zero_lambda'])
    return abs(fine['gamma_tau']-base['gamma_tau'])/max(fine['gamma_tau'], 1e-15)


def linear(cfg, criteria, names=None, n_fem=None, closures=None):
    from .linear import iter_modes
    settings, c = cfg['linear'], criteria['mhd']
    fine = fine_rows(cfg, names)
    main = settings['n_fem'] if n_fem is None else n_fem
    if not 10 <= main <= 64:
        raise ValueError('n-fem must be in 10..64')
    focus = {r['id'] for r in _preferred(fine,cfg,criteria['gs'])}
    version = st.code_id()
    spectra, energy, mesh = [], [], []
    def flush():
        for k, rows in (('spectrum',spectra),('energy',energy),('mesh_convergence',mesh)):
            _merge(R/(k+'.csv'),rows,names)
    for r in fine:
        if not r['passed']:
            continue
        g = materialize(r)
        key, name = r['id'], r['case']
        extra = key in focus and name in settings['focus_cases']
        # A non-standard main grid is a single-resolution timing/diagnostic run.
        refine = extra and main == settings['n_fem']
        levels = settings['refine'] if refine else [main]
        control = not r['b'] and name in settings['focus_cases'] and r['mode']=='fixed_shaped'
        selected = closures or settings['focus_closures' if extra or control else 'closures']
        start = perf_counter()
        for bc in cases.walls(r,criteria['gs']):
            previous = {}
            for m in levels:
                for closure in (selected if m == main else (['std'] if 'std' in selected else [])):
                    second = settings['secondary_modes'] if extra and m==main and closure=='std' else []
                    for values in iter_modes(g,bc,m,closure,secondary=second):
                        full = dict(id=key,case=name,b=r['b'],mode=r['mode'],version=version,
                                    focus=extra,main=m==main,**values)
                        bad = cases.mhd_reasons(full,c)
                        full.update(passed=not bad, reasons='|'.join(bad),
                                    peak_bytes=st.check_rss(criteria['storage']['linear_rss_mib']))
                        if m == main:
                            spectra.append(full)
                            energy.append({k:full[k] for k in ('id','case','mode','b','wall_bc','n',
                                                            'parity','closure','n_fem','version',*ENERGY)})
                        if closure=='std':
                            pair = (full['n'],full['parity'])
                            old = previous.get(pair)
                            delta = None if old is None else mesh_error(old,full,c)
                            mesh.append(dict(id=key,case=name,n=pair[0],parity=pair[1],wall_bc=bc,
                                             b=r['b'],n_fem=m,gamma_tau=full['gamma_tau'],
                                             lambda0=full['lambda0'],prev_rel=delta,version=version,
                                             numerical_ok=not bad,focus=extra,
                                             converged=delta is not None and delta < c['mesh_rel']))
                            previous[pair] = full
        del g
        gc.collect()
        print(key, f'{perf_counter()-start:.1f}s', len(spectra), 'main roots', flush=True)
        flush()
    flush()
