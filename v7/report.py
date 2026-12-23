"""Pair by actual wall, closure, parity and n. Missing evidence stays explicit."""
from itertools import product
from collections import defaultdict
import json

from . import cases, storage as st
from .workflow import R, fine_rows, export, ENERGY, mesh_error, _preferred
from .diagnostics import gs_residual, wall_guard
from .equilibrium import load_npz

FIGURES = ('profiles', 'flux', 'spectrum', 'walls')


def _read(name):
    return st.read_csv(R/(name+'.csv'))


def _index(rows, keys):
    table = {tuple(r[k] for k in keys):r for r in rows}
    if len(table) != len(rows):
        raise ValueError(f'duplicate records for {keys}')
    return table


def _far(r, other, roots, criteria):
    """Compare same b in F18 and F20. A failed test still permits finite-wall use."""
    if not other or not r['passed'] or not other['passed']:
        return {}
    drift = max(abs(other[k]/r[k]-1) for k in ('phi_mwb','bc_t','j_peak_ma_m2'))
    changes = []
    for bc in cases.walls(r,criteria['gs']):
        for n, p in product(range(1,5), ('even','odd')):
            key = (bc,'std',n,p)
            a, b = (roots[s['id']].get(key) for s in (r, other))
            if not a or not b or not (a['passed'] and b['passed']) or a['n_fem']!=b['n_fem']:
                return {}
            changes.append(mesh_error(b,a,criteria['mhd']))
    return dict(far_eq_rel=drift,far_growth_rel=max(changes),
                far_scalar_ok=(drift < criteria['mhd']['far_equilibrium_rel'] and
                               max(changes) < criteria['mhd']['far_growth_rel']))


def summarize(cfg, criteria):
    fine = fine_rows(cfg)
    main, meshes, energies = (_read(k) for k in ('spectrum','mesh_convergence','energy'))
    version, lin = st.code_id(), cfg['linear']
    ids = {r['id'] for r in fine if r['passed']}
    if any(r['version']!=version or r['id'] not in ids for seq in (main,meshes,energies) for r in seq):
        raise ValueError('stale MHD results; rerun linear')
    keys = ('id','wall_bc','closure','n','parity')
    energy = _index(energies, keys)
    modes = _index(main, keys)
    if modes.keys() != energy.keys():
        raise ValueError('energy/spectrum sector mismatch')
    roots = defaultdict(dict)
    for sector, row in modes.items():
        e = energy[sector]
        if any(e[k]!=row[k] for k in (*ENERGY,'n_fem')):
            raise ValueError(f'energy record mismatch {sector}')
        roots[row['id']][sector[1:]] = row
    grid = _index(meshes, ('id','wall_bc','n','parity','n_fem'))
    expected_focus = {r['id'] for r in _preferred(fine,cfg,criteria['gs'])
                      if r['case'] in lin['focus_cases']}
    controls = {(r['case'],r['mode']):r for r in fine if not r['b']}
    pairs, comparison, choices = [], [], {}
    for r in fine:
        name, mode, uid = r['case'],r['mode'],r['id']
        bad = [] if r['passed'] else [r['reasons']]
        data = roots[uid]
        ref = controls[name,mode]
        # Natural branches at different radii cannot act as same-wall controls.
        if r['b'] and mode == 'natural' and (name,'fixed_shaped') in controls:
            ref = controls[name,'fixed_shaped']
        paired = bool(r['passed'] and ref['passed'] and
                      1000*abs(r['rw_m']-ref['rw_m']) < criteria['gs']['rw_error_mm'])
        base = roots[ref['id']] if paired else {}
        if r['passed']:
            walls = cases.walls(r,criteria['gs'])
            if not paired:
                bad.append('no_matched_Hill')
            focus = uid in expected_focus
            if any(t['focus']!=focus for t in data.values()):
                raise ValueError('inconsistent focus flags')
            control = not r['b'] and name in lin['focus_cases'] and mode=='fixed_shaped'
            required = lin['focus_closures'] if focus or control else lin['closures']
            for bc, closure, n, p in product(walls,required,range(1,5),('even','odd')):
                t = data.get((bc,closure,n,p))
                if not t:
                    bad.append('incomplete_spectrum')
                    continue
                if t['n_fem'] != lin['n_fem']:
                    bad.append('nonstandard_mesh')
                bad.extend(cases.mhd_reasons(t,criteria['mhd']))
                if paired:
                    control = base.get((bc,closure,n,p))
                    if not control or not control['passed'] or control['n_fem']!=t['n_fem']:
                        bad.append('Hill_spectrum')
                if closure!='std' or not r['b']:
                    continue
                if n in lin['secondary_modes'] and not t['second_checked']:
                    bad.append('secondary_pending')
                series = [grid.get((uid,bc,n,p,m)) for m in lin['refine']]
                if not all(series):
                    bad.append('mesh_pending')
                elif not all(s['numerical_ok'] for s in series):
                    bad.append('mesh_numerics')
                elif mesh_error(series[-2],series[-1],criteria['mhd']) >= criteria['mhd']['mesh_rel']:
                    bad.append('mesh_change')
        for sector, s in data.items():
            h = base.get(sector)
            if h and h['n_fem'] != s['n_fem']:
                h = None
            pairs.append(dict(id=uid,case=name,mode=mode,b=r['b'],wall_bc=s['wall_bc'],
                              n=s['n'],parity=s['parity'],closure=s['closure'],n_fem=s['n_fem'],
                              gamma_tau=s['gamma_tau'],hill_id=ref['id'] if h else None,
                              hill_gamma_tau=h['gamma_tau'] if h else None,
                              delta_gamma_tau=s['gamma_tau']-h['gamma_tau'] if h else None))
        far = {}
        if name=='F20':
            other = next(q for q in fine if q['case']=='F18' and q['b']==r['b'])
            far = _far(r,other,roots,criteria)
        std = [s for s in data.values() if s['closure']=='std']
        stats = {}
        for n in range(1,5):
            stats[f'gamma{n}_max'] = max((s['gamma_tau'] for s in std if s['n']==n),default=None)
        summary = {k:r.get(k) for k in ('id','case','mode','law','b','rw_target','rw_m','rs_m',
            'E','zs_m','ns_over_np','A','C','K_t','M','bn_max_t','psi_cos_wb_rad','phi_mwb',
            'bc_t','tau_us','d_min','d_edge_min','hall','force_l2','j_width_mm','wall_gap_mm',
            'j_peak_ma_m2','guard_max_u','x_sol_cells','extra_o')}
        summary.update(gs_pass=r['passed'],hill_id=ref['id'] if paired else None,
                       hill_phi_mwb=ref.get('phi_mwb') if paired else None,
                       hill_d_min=ref.get('d_min') if paired else None,
                       delta_phi_mwb=r['phi_mwb']-ref['phi_mwb'] if paired else None,
                       roots=len(data), focus=uid in expected_focus, passed=not bad, reasons='|'.join(dict.fromkeys(bad)),
                       **stats, **far)
        comparison.append(summary)
        if not bad and r['b']:
            rank = (abs(r['b']-lin['focus_b']), mode=='natural', max(stats.values()))
            if name not in choices or rank < choices[name][0]:
                choices[name] = rank,r,summary
    return comparison, pairs, choices


def inputs():
    return {k:st.digest(R/(k+'.csv')) for k in
            ('legacy','equilibria','convergence','spectrum','energy','mesh_convergence')}


def compare(cfg,criteria):
    comparison,pairs,choices = summarize(cfg,criteria)
    legacy = _read('legacy')
    if len(legacy)!=36 or not all(x['passed'] and x['version']==st.code_id() for x in legacy):
        raise ValueError('replay missing or stale')
    selected = {}
    for name, (_,r,summary) in choices.items():
        sha = export(r,criteria['storage'])
        selected[name] = dict(**summary, sha256=sha, table=f'selected/{name}.npz',
                              N=r['N'], nr=r['nr'], nz=r['nz'], wall_bcs=cases.walls(r,criteria['gs']))
    st.save_csv(R/'comparison.csv',comparison)
    st.save_csv(R/'paired_spectrum.csv',pairs)
    st.save_json(R/'selected.json',dict(version=st.code_id(), inputs=inputs(),
                 tables={k:st.digest(R/(k+'.csv')) for k in ('comparison','paired_spectrum')},
                 selected=selected,unselected=[k for k in cases.NAMES if k not in selected],
                 decisions=[{k:r[k] for k in ('id','gs_pass','passed','reasons')} for r in comparison]))
    print('Qualified SOL configurations:', ', '.join(selected) or 'none; see comparison.csv')


def audit(cfg, criteria, snapshot):
    fine = fine_rows(cfg)
    legacy = _read('legacy')
    if ({(r['experiment'],r['field']) for r in legacy} !=
            set(product((3,15,16,17,18,19),('rs_m','zs_m','phi_mwb','bc_t','tau_us','d_min')))
            or any(not r['passed'] or not abs(r['value']-r['reference'])<r['tolerance']
                   or r['version']!=st.code_id() for r in legacy)):
        raise ValueError('legacy regression failed')
    c = criteria['gs']
    levels = cfg['levels']
    eq = _index(_read('equilibria'),('id','N'))
    changes = _index(_read('convergence'),('id','N1'))
    if any(r['peak_bytes']>criteria['storage']['gs_rss_mib']*2**20 for r in eq.values()):
        raise MemoryError('GS RSS limit')
    if any(r['peak_bytes']>criteria['storage']['linear_rss_mib']*2**20 for r in _read('spectrum')):
        raise MemoryError('linear RSS limit')
    if (len(changes)!=len(fine)*(len(levels)-1)
            or any(v['version']!=st.code_id() for v in changes.values())):
        raise ValueError('incomplete convergence table')
    for r in fine:
        bad = cases.gs_reasons(r,c)
        for a,b in zip(levels,levels[1:]):
            key = r['id']
            lo,hi = eq[key,a],eq[key,b]
            diff = changes[key,b]
            success = bool(lo['converged'] and hi['converged'] and
                           abs(hi['phi_mwb']/lo['phi_mwb']-1)<c['flux_change_rel'])
            if diff['N0']!=a or diff['passed']!=success:
                raise ValueError(f'inconsistent convergence {key}')
            if b == levels[-1] and not success:
                bad.append('flux_change_rel')
        if bool(bad) == r['passed']:
            raise ValueError(f'inconsistent GS gate {key}')
    comparison,pairs,choices = summarize(cfg,criteria)
    if not any(r['passed'] and r['b'] for r in fine):
        raise ValueError('no smooth solution passed the GS gate')
    if any('incomplete_spectrum' in r['reasons'] or 'nonstandard_mesh' in r['reasons']
           or (r['focus'] and ('mesh_pending' in r['reasons'] or 'secondary_pending' in r['reasons']))
           for r in comparison):
        raise ValueError('main spectrum missing or nonstandard')
    data = json.loads((R/'selected.json').read_text(encoding='utf-8'))
    if (data['inputs']!=inputs() or data['version']!=st.code_id() or
            data['tables']!={k:st.digest(R/(k+'.csv')) for k in ('comparison','paired_spectrum')}
            or set(data['selected'])!=set(choices)):
        raise ValueError('stale comparisons')
    for name, (_,r,_) in choices.items():
        rec = data['selected'][name]
        path = R/'selected'/(name+'.npz')
        if rec['id'] != r['id'] or rec['sha256']!=st.digest(path):
            raise ValueError(f'selected table mismatch {name}')
        g = load_npz(path)
        if (g.law.b!=r['b'] or g.mode!=r['mode'] or abs(g.K-r['K_t'])>1e-8
                or abs(gs_residual(g)).max()>=c['residual']
                or wall_guard(g,c['guard_mm']/1000)>-g.law.b):
            raise ValueError(f'failed reload {name}')
    figures = json.loads((R/'figures.json').read_text(encoding='utf-8'))
    if figures['selection']!=st.digest(R/'selected.json'):
        raise ValueError('plots from a different comparison')
    for k in FIGURES:
        path = st.EXP/'fig'/(k+'.png')
        if figures['png'][k]!=st.digest(path) or path.read_bytes()[:8]!=b'\x89PNG\r\n\x1a\n':
            raise ValueError(f'missing plot {k}')
    summary = dict(equilibria=len(eq), feasible=sum(r['passed'] for r in fine),
                   main_roots=len(pairs), selected=list(choices),
                   unqualified=len([r for r in comparison if not r['passed']]))
    print(summary, st.manifest(criteria,snapshot,summary), 'experiment bytes')
