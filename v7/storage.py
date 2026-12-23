"""Bounded, atomic experiment output and read-only historical provenance."""
import csv
import hashlib
import io
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from .cases import EXP
from .legacy import ROOT

RESULTS = EXP / 'results'
_LIMIT = 30_000_000


def require_hpc(allow_large):
    if allow_large is not True or not os.getenv('SLURM_JOB_ID', '').isdigit():
        raise PermissionError('full 3-D builds require explicit opt-in inside a Slurm job')


def guard_3d(shape, *, allow_large=False):
    import operator
    dims = tuple(map(operator.index, shape))
    if len(dims) != 3 or min(dims) <= 0:
        raise ValueError('expected three positive dimensions')
    if max(dims) > 32:
        require_hpc(allow_large)
    return 8*math.prod(dims)


def peak_rss():
    """Process high-water working set in bytes, independent of Python's heap."""
    if os.name != 'nt':
        import resource
        return int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss) * (
            1 if sys.platform == 'darwin' else 1024)
    import ctypes as ct
    from ctypes import wintypes as w
    class Counters(ct.Structure):
        _fields_ = [('cb', w.DWORD), ('faults', w.DWORD),
                    ('peak', ct.c_size_t), ('rest', ct.c_size_t * 7)]
    counters = Counters()
    counters.cb = ct.sizeof(counters)
    current = ct.windll.kernel32.GetCurrentProcess
    current.restype = w.HANDLE
    get_memory = ct.windll.psapi.GetProcessMemoryInfo
    get_memory.argtypes = (w.HANDLE, ct.POINTER(Counters), w.DWORD)
    if not get_memory(current(), ct.byref(counters), counters.cb):
        raise ct.WinError()
    return int(counters.peak)


def check_rss(limit_mib):
    peak = peak_rss()
    if peak > limit_mib*2**20:
        raise MemoryError(f'process peak {peak/2**20:.1f} MiB exceeds {limit_mib} MiB')
    return peak


def writable(path):
    p = Path(path).resolve()
    if (EXP.resolve() != EXP or not p.is_relative_to(EXP)
            or p.relative_to(EXP).parts[:1] not in (('results',), ('fig',))):
        raise PermissionError(f'outside Exp 23 output roots: {path}')
    return p


def footprint(base=EXP):
    return sum(p.stat().st_size for p in base.rglob('*') if p.is_file())


def budget(current, extra, cap=_LIMIT):
    if min(current, extra) < 0 or current+extra >= cap:
        raise ValueError(f'byte budget would be exceeded: {current}+{extra} >= {cap}')


def publish(path, payload, *, cap=None):
    """Account for the replacement plus the old version during atomic writes."""
    p = writable(path)
    if cap is not None:
        budget(0, len(payload), cap)
    budget(footprint(), len(payload), _LIMIT)
    p.parent.mkdir(exist_ok=True, parents=True)
    with tempfile.NamedTemporaryFile(dir=p.parent, delete=False) as f:
        tmp = Path(f.name)
        try:
            f.write(payload)
        except BaseException:
            f.close()
            tmp.unlink(missing_ok=True)
            raise
    try:
        os.replace(tmp, p)
    finally:
        tmp.unlink(missing_ok=True)


def save_json(path, data):
    publish(path, (json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False,
                               default=lambda x: x.item())+'\n').encode())


def save_csv(path, rows):
    buf = io.StringIO(newline='')
    keys = list(dict.fromkeys(k for row in rows for k in row))
    w = csv.DictWriter(buf, keys or ['id'], lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
    publish(path, buf.getvalue().encode())


def _scalar(s):
    if s == '':
        return None
    if s in ('True', 'False'):
        return s == 'True'
    try:
        return float(s) if any(c in s for c in '.Ee') else int(s)
    except ValueError:
        return s


def read_csv(path):
    with Path(path).open('r', encoding='utf-8-sig', newline='') as f:
        return [{k: _scalar(v) for k, v in row.items()} for row in csv.DictReader(f)]


def digest(path):
    with Path(path).open('rb') as src:
        return hashlib.file_digest(src, 'sha256').hexdigest()


def code_id():
    files = sorted((ROOT/'v7').glob('*.py')) + sorted(EXP.glob('*.toml'))
    return hashlib.sha256(''.join(p.name+digest(p) for p in files).encode()).hexdigest()


def history():
    """Metadata only, never bring archived 3-D data into memory."""
    dirs = [ROOT/f'v{i}' for i in range(1, 6)]
    dirs += [next((ROOT/'experiments').glob(f'{i:02d}_*')) for i in range(1, 23)]
    skipped, count, h = [], 0, hashlib.sha256()
    for d in dirs:
        for base, sub, names in os.walk(d, onerror=lambda ex: skipped.append(str(ex.filename))):
            sub.sort()
            for name in sorted(names):
                path = Path(base)/name
                s = path.stat()
                h.update(f'{path.relative_to(ROOT).as_posix()} {s.st_size} {s.st_mtime_ns}\n'.encode())
                count += 1
    return dict(count=count, metadata_sha256=h.hexdigest(), unreadable=skipped)


def verify_archive(snapshot):
    """Check tracked files against the annotated baseline including index changes."""
    git = ['git', '--no-optional-locks', '-C', str(ROOT)]
    paths = [f'v{i}' for i in range(1, 6)] + [f'experiments/{i:02d}_*' for i in range(1, 23)]
    ref = subprocess.check_output(git+['rev-parse','v6.0.0^{commit}'], text=True).strip()
    for flag in ([], ['--cached']):
        subprocess.run(git+['diff', '--quiet', '--no-ext-diff', *flag, ref, '--', *paths],
                       check=True)
    if history() != snapshot:
        raise RuntimeError('history metadata changed during this invocation')
    return ref


def manifest(criteria, snapshot, summary):
    limit = criteria['storage']
    budget(footprint(), 0, limit['experiment_bytes'])
    ref = verify_archive(snapshot)
    files = sorted(p for base in (ROOT/'v7', EXP) for p in base.rglob('*')
                   if p.is_file() and not any(part.startswith('.') or part in
                                              ('__pycache__','private','runs','fields','logs','coarse')
                                              for part in p.relative_to(base).parts)
                   and p.name not in ('manifest.json','history.json'))
    hashes = {}
    for p in files:
        size = p.stat().st_size
        if p.is_relative_to(EXP) and p.suffix == '.npz':
            budget(0, size, limit['table_bytes'])
        hashes[p.relative_to(ROOT).as_posix()] = dict(bytes=size, sha256=digest(p))
    import numpy, scipy
    data = dict(v6_commit=ref, code_id=code_id(), history=snapshot,
                python=sys.version, numpy=numpy.__version__, scipy=scipy.__version__,
                criteria=criteria, summary=summary, files=hashes)
    path = RESULTS/'manifest.json'
    raw = (json.dumps(data, indent=2, allow_nan=False)+'\n').encode()
    budget(footprint(), len(raw), limit['experiment_bytes'])
    publish(path, raw)
    return footprint()
