"""Whitelist of file-level imports. Do not execute archived drivers."""
from functools import lru_cache
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from types import FunctionType
import sys

ROOT = Path(__file__).resolve().parents[1]
_SOURCES = {
    'model': (19, 'model'), 'screen': (19, 'screen'), 'verify19': (19, 'verify'),
    'tsc': (3, 'tsc'), 'gs': (8, 'gs'), 'design': (13, 'design'),
    'solve16': (16, 'solve16'), 'solve17': (17, 'solve'),
    'solve18': (18, 'solve'), 'load14': (18, 'load14'),
    **{k: (22, k) for k in ('equilibria', 'fem', 'energy', 'validate',
                              'compare', 'secondary')},
}
_BIND = {'screen': ('model',), 'verify19': ('screen',),
         'solve16': ('design',), 'solve18': ('solve16',), 'solve17': ('solve16',),
         'fem': ('equilibria',), 'energy': ('fem',), 'validate': ('fem',),
         'secondary': ('fem', 'compare', 'energy')}


def source(key):
    number, name = _SOURCES[key]
    base, = (ROOT / 'experiments').glob(f'{number:02d}_*')
    return base / 'scripts' / (name + '.py')


def bind(func, **bindings):
    """Local globals for old functions with hardwired factories or CSV sinks."""
    adapted = FunctionType(func.__code__, dict(func.__globals__, **bindings),
                           func.__name__, func.__defaults__, func.__closure__)
    adapted.__kwdefaults__ = func.__kwdefaults__
    return adapted


@lru_cache(None)
def module(key):
    if key == 'solve':
        return module('solve18')
    path = source(key)
    deps = {k: module(k) for k in _BIND.get(key, ())}
    spec = spec_from_file_location('_v7_archive_' + key, path)
    mod = module_from_spec(spec)
    old_path, old_modules = sys.path[:], sys.modules.copy()
    old_bytecode = sys.dont_write_bytecode
    old_out = module('design').out if key.startswith('solve') else None
    try:
        sys.dont_write_bytecode = True
        sys.path.insert(0, str(ROOT))
        # The old TSC driver imports v5.initial, which itself imports v1.trace.
        if key in ('tsc', 'gs'):
            for name in ('solver', 'trace', 'hill', 'experiment', 'plotfile',
                         'cases4', 'diagnose', 'loading', 'balance_scan', 'lattice',
                         'prepare', 'velocity', 'v5', 'v5.initial'):
                sys.modules.pop(name, None)
        sys.modules.update(deps)
        sys.modules[spec.name] = mod
        spec.loader.exec_module(mod)
        if key == 'tsc':
            mod.balance = sys.modules['balance_scan']
        return mod
    finally:
        sys.dont_write_bytecode = old_bytecode
        sys.path[:] = old_path
        if old_out is not None:
            module('design').out = old_out
        # Keep private module names (dataclasses require them); restore all
        # temporarily exposed historical short names, including indirect imports.
        for name in list(sys.modules):
            if name.startswith(('_v7_archive_', '_e22_')):
                continue
            if name in old_modules:
                if sys.modules[name] is not old_modules[name]:
                    sys.modules[name] = old_modules[name]
            else:
                file = getattr(sys.modules[name], '__file__', None)
                if name == 'v5' or (file and Path(file).is_absolute()
                                    and Path(file).is_relative_to(ROOT)
                                    and not name.startswith('v7')):
                    sys.modules.pop(name, None)
        for name, previous in old_modules.items():
            if name not in sys.modules:
                sys.modules[name] = previous
