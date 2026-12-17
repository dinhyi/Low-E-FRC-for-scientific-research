"""Windowed axial spectra near the equator. No change to any simulation file."""
import csv
import sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path.cwd() / "v1"))
from plotfile import read_plot


def sample(folder, step):
    i, t, xyz, data = read_plot(folder/"fields"/f"step{step:06d}", ("Ex","Ey","Bx","By"))
    x, y, z = xyz
    assert i == step and len(x) in (112,160) and np.isclose(z[1]-z[0],1.6/len(x))
    r2 = x[:,None]**2+y[None,:]**2
    ring = (r2 >= .60**2) & (r2 < .64**2)
    sl = np.abs(z) < .24
    assert sl.sum() == (48 if len(x)==160 else 34)
    return t, {f: np.stack([data[f+k][ring][:,sl] for k in 'xy']) for f in 'EB'}


def spectrum(delta):
    # Subtract each line's window-weighted mean before tapering. Parseval normalization.
    window = np.hanning(delta.shape[-1])
    d = delta - np.average(delta, axis=-1, weights=window)[...,None]
    p = (abs(np.fft.rfft(d*window, axis=-1))**2).sum(axis=0).mean(axis=0)
    p *= 1./(window.size*np.sum(window**2))
    p[1:-1] *= 2.
    np.testing.assert_allclose(p.sum(), np.average((d**2).sum(axis=0).mean(axis=0),
                                                 weights=window**2), rtol=1.e-10)
    freq = np.fft.rfftfreq(window.size)
    high = p[freq >= .25].sum()
    return np.sqrt(p.sum()), np.sqrt(high), 100*high/p.sum(), window.size/(p[1:].argmax()+1)


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    _, initial = sample(folder,0)
    for j, step in enumerate(sys.argv[2:]):
        t, f = sample(folder,int(step))
        out = dict(time_ns=round(t*1.e9,5), lines=f['E'].shape[1])
        for name in 'EB':
            results = spectrum(f[name]-initial[name])
            for key, val in zip(["rms","short_rms","short_pct","peak_cells"],results):
                out[name+"_"+key] = val
        if not j:
            writer = csv.DictWriter(sys.stdout, list(out),lineterminator="\n")
            writer.writeheader()
        writer.writerow(out)
