"""Official V7 Smooth-SOL PEC baseline registry and verified loader.

Formal baseline names (all E=1.5, R_s=0.400 m, b=0.70, EB PEC):
- V7-CW : Close-Wall mirrored PEC baseline  (R_w = 0.460 m; legacy code P18)
- V7-SW : Standard-Wall PEC baseline        (R_w = 0.522 m; legacy code P15)
- V7-FW : Far-Wall converged PEC baseline   (R_w = 0.720 m; legacy code F18)
"""
from functools import lru_cache
import hashlib
import json
from pathlib import Path

BASELINES_DIR = Path(__file__).resolve().parent
REGISTRY_PATH = BASELINES_DIR / 'registry.json'
NAMES = ('V7-CW', 'V7-SW', 'V7-FW')
DEFAULT = 'V7-SW'


@lru_cache(maxsize=1)
def _registry():
    return json.loads(REGISTRY_PATH.read_text(encoding='utf-8'))


def list_baselines():
    """Return the canonical ordered tuple of official V7 baseline names."""
    return tuple(_registry()['order'])


def resolve_name(name):
    """Map an official name or historical experimental alias to its canonical name."""
    if not isinstance(name, str) or not name.strip():
        raise KeyError(f'unknown V7 baseline: {name!r}')
    key = name.strip()
    reg = _registry()
    if key in reg['aliases']:
        return reg['aliases'][key]
    low = key.lower()
    if low in reg['aliases']:
        return reg['aliases'][low]
    raise KeyError(f'unknown V7 baseline: {name!r}; expected one of {list_baselines()}')


def get_metadata(name):
    """Return a deep copy of the registry metadata for a baseline."""
    canonical = resolve_name(name)
    return json.loads(json.dumps(_registry()['baselines'][canonical]))


def table_path(name, *, verify=True):
    """Return the path to the compact 2-D equilibrium NPZ table, verifying SHA-256."""
    meta = get_metadata(name)
    path = BASELINES_DIR / meta['table']
    if not path.is_file():
        raise FileNotFoundError(f'missing baseline equilibrium table: {path}')
    if verify:
        with path.open('rb') as src:
            actual = hashlib.file_digest(src, 'sha256').hexdigest()
        if actual != meta['sha256']:
            raise ValueError(
                f'SHA-256 mismatch for {meta["name"]}: expected {meta["sha256"]}, got {actual}'
            )
    return path


def load_baseline(name, *, verify=True):
    """Load and reconstruct a verified V7 equilibrium object (SOLTube)."""
    from ..equilibrium import load_npz
    return load_npz(table_path(name, verify=verify))


__all__ = [
    'BASELINES_DIR',
    'DEFAULT',
    'NAMES',
    'REGISTRY_PATH',
    'get_metadata',
    'list_baselines',
    'load_baseline',
    'resolve_name',
    'table_path',
]
