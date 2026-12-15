"""Single-level WarpX plot reader reused from formation_26.11_rebuild_v2.
Only the double-precision VisMF and Cartesian field routines are needed.
"""
import math
from pathlib import Path
import re
import numpy as np

BOX_RE = re.compile(r'\(\(([-\d, ]+)\)\s+\(([-\d, ]+)\)\s+\(([01, ]+)\)\)')


def require(ok, message):
    if not ok:
        raise ValueError(message)


def triple(s):
    return tuple(int(v) for v in s.replace(',', ' ').split())


def vismf_meta(prefix):
    prefix = Path(prefix)
    lines = prefix.with_name(prefix.name+'_H').read_text().splitlines()
    require(len(lines) >= 8, 'Short VisMF header '+str(prefix))
    version, ncomp = int(lines[0]), int(lines[2])
    require(version in (1, 2) and ncomp > 0, 'Unsupported VisMF version/components')
    vals = [int(v) for v in re.findall(r'-?\d+', lines[3])]
    ng = tuple(vals*3) if len(vals) == 1 else tuple(vals)
    require(len(ng) == 3 and min(ng) >= 0, 'Invalid VisMF guard count')
    boxes = [tuple(triple(v) for v in m.groups()) for line in lines
             for m in [BOX_RE.fullmatch(line.strip())] if m]
    fod = [line.split() for line in lines if line.startswith('FabOnDisk:')]
    require(boxes and len(boxes) == len(fod), 'Missing VisMF boxes/FabOnDisk entries')
    nbox_match = re.match(r'\((\d+)\s', lines[4])
    require(nbox_match and int(nbox_match.group(1)) == len(boxes), 'Wrong BoxArray count')
    countline = lines.index(')', 5)+1
    require(int(lines[countline]) == len(fod), 'Wrong FabOnDisk count')
    if version == 2:
        require('(8, (64 11 52 0 1 12 0 1023))' in '\n'.join(lines)
                and '(8, (8 7 6 5 4 3 2 1))' in '\n'.join(lines),
                'Version 2 requires little-endian IEEE double data')
    records = []
    for box, entry in zip(boxes, fod):
        low, high, stag = box
        require(len(low) == len(high) == len(stag) == 3, 'Expected 3D VisMF')
        dims = tuple(h-l+1+2*g for l,h,g in zip(low,high,ng))
        require(min(dims) > 0 and len(entry) == 3, 'Invalid VisMF box')
        name, offset = entry[1], int(entry[2])
        require(Path(name).name == name and offset >= 0, 'Invalid FabOnDisk path/offset')
        datafile = prefix.parent/name
        require(datafile.is_file(), 'Missing '+str(datafile))
        start = offset
        if version == 1:
            with datafile.open('rb') as f:
                f.seek(offset)
                raw = f.readline(4096)
                require(raw.endswith(b'\n') and raw.startswith(b'FAB '), 'Missing FAB header')
                line = raw.decode('ascii')
                require('(8, (64 11 52 0 1 12 0 1023))' in line
                        and '(8, (8 7 6 5 4 3 2 1))' in line, 'Unsupported FAB real format')
                match = BOX_RE.search(line)
                require(match is not None, 'Missing FAB box')
                blo,bhi,bstag = [triple(s) for s in match.groups()]
                require(blo == tuple(l-g for l,g in zip(low,ng))
                        and bhi == tuple(h+g for h,g in zip(high,ng)) and bstag == stag,
                        'FAB box differs from VisMF valid box plus guards')
                require(int(line[match.end():].strip()) == ncomp, 'FAB component mismatch')
                start += len(raw)
        size = math.prod(dims)*ncomp*8
        require(datafile.stat().st_size >= start+size, 'Truncated '+str(datafile))
        records.append((datafile,start,size,box,dims,ng,ncomp))
    return records


def read_plot(path, names):
    p = Path(path)
    lines = (p / "Header").read_text().splitlines()
    if not lines[0].startswith("HyperCLaw-V1.") or lines[-1].strip() != "Level_0/Cell":
        raise ValueError(f"Unsupported AMReX Header at {p}")
    n = int(lines[1])
    var = lines[2:n + 2]
    d, t, levels = lines[n+2:n+5]
    if int(d) != 3 or int(levels) != 0 or len(set(var)) != n:
        raise ValueError("Expected one Cartesian 3D level and unique fields")
    domain = BOX_RE.fullmatch(lines[n+8].strip())
    if not domain:
        raise ValueError("Unsupported domain index bounds")
    low, high, stag = [np.array(triple(s)) for s in domain.groups()]
    shape = tuple(high - low + 1)
    step = int(lines[n+9].strip())
    lo, hi, dx = [np.fromstring(lines[i], sep=" ") for i in (n+5,n+6,n+10)]
    if (any(np.any(~np.isfinite(a)) or a.size != 3 for a in (lo,hi,dx))
        or np.any(stag) or min(shape) < 2 or min(dx) <= 0 or
        not np.allclose(dx * shape, hi-lo, rtol=1e-12, atol=1e-15)):
        raise ValueError("Invalid Cartesian grid geometry")
    xyz = [l + (np.arange(s) + .5)*h for l,s,h in zip(lo,shape,dx)]
    keys = {name:var.index(name) for name in names}
    out = {name:np.empty(shape, dtype=np.float64) for name in keys}
    present = np.zeros(shape, bool)
    for filename, start, size, box, dims, ng, ncomp in vismf_meta(p/"Level_0"/"Cell"):
        if ncomp != n or any(box[2]):
            raise ValueError("Invalid cell data/component count")
        i0 = np.array(box[0])-low
        i1 = np.array(box[1])-low+1
        dest = tuple(slice(a,b) for a,b in zip(i0,i1))
        if np.any(i0 < 0) or np.any(i1 > shape) or np.any(present[dest]):
            raise ValueError("Invalid/overlapping valid boxes")
        present[dest] = True
        src = tuple(slice(g,s-g) for g,s in zip(ng,dims))
        with open(filename, "rb") as f:
            count = int(np.prod(dims))
            for name,c in keys.items():
                f.seek(start+8*c*count)
                arr = np.fromfile(f, dtype="<f8", count=count).reshape(dims, order="F")[src]
                if not np.isfinite(arr).all():
                    raise ValueError(f"{p}: nonfinite {name}")
                out[name][dest] = arr
    if not present.all():
        raise ValueError(f"{p}: incomplete Cartesian level")
    return step, float(t), xyz, out

