"""Exp 23 declarations, stable IDs and numerical acceptance tests."""
from dataclasses import dataclass
from itertools import product
from math import isfinite
import tomllib

from .legacy import ROOT
from .pressure import RS

EXP = ROOT / 'experiments' / '23_v7_gs_sol_linear_benchmark'
NAMES = ('P15', 'P16', 'P18', 'F18', 'F20', 'P17', 'F10')
BOUNDARIES = ('natural', 'fixed_unshaped', 'fixed_shaped')


@dataclass(frozen=True)
class Case:
    name: str
    E: float
    rw: float
    mode: str
    b: float

    @property
    def key(self):
        law = 'hill' if not self.b else f'b{round(100*self.b):02d}'
        return f'{self.name}_{self.mode}_{law}'

    def fields(self):
        return dict(id=self.key, case=self.name, E=self.E, rw_target=self.rw,
                    mode=self.mode, b=self.b, law='SOL' if self.b else 'Hill')


def load(experiment=23):
    if str(experiment) != '23':
        raise ValueError('only experiment 23 is registered')
    cfg, criteria = [tomllib.loads((EXP / filename).read_text(encoding='utf-8'))
                     for filename in ('cases.toml', 'criteria.toml')]
    if cfg['experiment'] != 23 or set(cfg['case']) != set(NAMES) or cfg['include_hill'] is not True:
        raise ValueError('Exp 23 requires all seven geometries and Hill controls')
    if cfg['levels'] != [80, 160, 320] or cfg['b'] != [.5, .6, .7, .8]:
        raise ValueError('invalid Exp 23 refinement or pressure grid')
    for name, spec in cfg['case'].items():
        modes = spec['modes']
        if (spec['E'] not in (1., 1.5) or not RS < spec['rw'] <= 1. or
                not modes or len(set(modes)) != len(modes) or not set(modes) <= set(BOUNDARIES)
                or (spec['E'] == 1. and modes != ['fixed_shaped'])):
            raise ValueError(f'invalid geometry {name}')
    lin = cfg['linear']
    if (not set(lin['focus_cases']) <= set(NAMES) or lin['focus_b'] not in cfg['b']
            or lin['refine'] != sorted(set(lin['refine'])) or len(lin['refine']) < 2
            or lin['n_fem'] not in lin['refine']
            or not all(isinstance(x, int) and 10 <= x <= 64 for x in lin['refine'])
            or not {'std'} <= set(lin['closures']) <= set(lin['focus_closures']) <= {'std', 'eff'}
            or not set(lin['secondary_modes']) <= {1, 2, 3, 4}):
        raise ValueError('invalid linear grid')
    required = {
        'gs': 'fixed residual shape_residual rs_error_mm rw_error_mm elongation_rel '
              'flux_change_rel force_l2 force_target hill_force_l2 width_min_mm '
              'width_target_mm guard_mm extra_o hall bn_tolerance_t',
        'mhd': 'asymmetry energy residual curvature_rel mesh_rel near_zero_lambda '
               'far_growth_rel far_equilibrium_rel',
        'storage': 'experiment_bytes table_bytes test_bytes fixtures_bytes scratch_bytes '
                   'test_rss_mib gs_rss_mib linear_rss_mib',
        'warpx': 'charge_bg weight_rel flux_rel force_rel force_target electric_warn_v_m '
                 'electric_max_v_m density_min_m3 kinetic_rise rejected_substeps',
    }
    for section, keys in required.items():
        if set(criteria[section]) != set(keys.split()):
            raise ValueError(f'check criteria.toml [{section}]')
        for k, v in criteria[section].items():
            if (type(v) not in (int, float) or not isfinite(v)
                    or (v != 0 if k in ('extra_o', 'rejected_substeps') else v <= 0)):
                raise ValueError(f'invalid {section}.{k}')
    limits = criteria['storage']
    gs = criteria['gs']
    if (limits['experiment_bytes'] > 30_000_000 or limits['table_bytes'] > 2_500_000
            or limits['test_bytes'] > 1_000_000 or gs['guard_mm'] < 20
            or gs['width_target_mm'] < gs['width_min_mm'] or gs['force_target'] > gs['force_l2']):
        raise ValueError('inconsistent geometry or storage limits')
    return cfg, criteria


def matrix(cfg, names=None):
    if names and set(names)-set(NAMES):
        raise ValueError(f'unknown cases {set(names)-set(NAMES)}')
    for name, spec in cfg['case'].items():
        if not names or name in names:
            for mode, b in product(spec['modes'], [0., *cfg['b']]):
                yield Case(name, spec['E'], spec['rw'], mode, b)


def walls(row, gs):
    # Even if its harmonic vanishes, the shaped Hill control must also be
    # available at the same displacement constraint as its SOL partner.
    paired_hill = not row['b'] and row['mode']=='fixed_shaped'
    return ('slip', 'tied') if paired_hill or row['bn_max_t'] > gs['bn_tolerance_t'] else ('slip',)


def gs_reasons(r, c):
    if not r.get('converged'):
        return [r.get('error', 'nonconvergence')]
    bad = []
    for k, limit in [('err', 'fixed'), ('gs_max', 'residual'),
                     ('shape_residual', 'shape_residual'), ('rs_error_mm', 'rs_error_mm'),
                     ('rw_error_mm', 'rw_error_mm'), ('elongation_rel', 'elongation_rel'),
                     ('hall', 'hall'), ('force_l2', 'force_l2' if r['b'] else 'hill_force_l2')]:
        if r.get(k) is None or not 0 <= r[k] < c[limit]:
            bad.append(k)
    if not r['topology_ok'] or r['extra_o'] > c['extra_o']:
        bad.append('topology')
    if r['b']:
        if (r.get('j_width_mm') or 0.) < c['width_min_mm']:
            bad.append('j_width_mm')
        if (r.get('wall_gap_mm') or 0.) < c['guard_mm'] or not r['guard_max_u'] <= -r['b']:
            bad.append('guard')
        if r['source_error'] > 1.e-12 or r.get('force_sol') is None:
            bad.append('SOL_source')
    if r.get('d_min') is None or r.get('d_edge_min') is None:
        bad.append('D_unavailable')
    return bad


def mhd_reasons(r, c):
    bad = []
    if not 0 <= r['sol_inertia_share'] <= 1:
        bad.append('inertia')
    if not max(r['k_asym'], r['w_asym']) < c['asymmetry']:
        bad.append('symmetry')
    if not r['residual'] < c['residual']:
        bad.append('eigen_residual')
    for k in ('rayleigh', 'sum_energy', 'curl_energy'):
        if not abs(r[k]-r['lambda0']) < c['energy']:
            bad.append(k)
    if r['second_checked']:
        has = r['roots_below_minus_001'] >= 2
        if (has != r['has_second'] or (has and not (
                r['lambda1'] < -.01 and r['second_residual'] < c['residual']
                and r['second_mass_overlap'] < 1.e-10))):
            bad.append('second_root')
    if r['lambda0'] < -c['near_zero_lambda']:
        if not abs(r['curvature_remainder']/r['lambda0']) < c['curvature_rel']:
            bad.append('curvature')
    return bad
