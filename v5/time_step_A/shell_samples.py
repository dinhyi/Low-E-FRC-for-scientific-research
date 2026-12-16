"""Read original V5 snapshots without writing into the run. Use from the cluster project root."""
from pathlib import Path
import csv
import sys

import numpy as np

sys.path.insert(0, str(Path.cwd() / "v1"))
from plotfile import read_plot
from hill import Q, MU, Hill


def inspect(folder, step):
    model = Hill()
    names = ("rho", "Ex", "Ey", "Ez", "Bx", "By", "Bz")
    i, t, axis, fields = read_plot(folder/"fields"/f"step{step:06d}", names)
    assert i == step
    x,y,z = np.ix_(*axis)
    dx = axis[0][1]-axis[0][0]
    assert abs(dx-.01) < 1.e-12
    radius = np.sqrt(x*x + y*y + z*z)
    shell = (radius >= model.screen_start) & (radius < model.screen_end)
    core = radius < model.radius
    n = fields["rho"]/Q
    e = np.sqrt(sum(fields['E'+a]**2 for a in 'xyz'))
    b = np.sqrt(sum(fields['B'+a]**2 for a in 'xyz'))
    hot = e > 5.e5
    low = n < .5*model.bg
    row = dict(step=i, time_ns=round(t*1.e9,6), min_n=n.min(), R_nmin=radius.flat[n.argmin()],
               R_Emax=radius.flat[e.argmax()], R_Bmax=radius.flat[b.argmax()],
               E_max=e.max(), B_max=b.max(), E_core_max=e[core].max(),
               E_core_rms=np.sqrt(np.mean(e[core]**2)), E_shell_rms=np.sqrt(np.mean(e[shell]**2)),
               below=int(low.sum()), below_shell=int(np.count_nonzero(low & shell)),
               hot=int(hot.sum()), hot_shell=int(np.count_nonzero(hot & shell)),
               hot_low=int(np.count_nonzero(low & hot)), above1T=int((b>1).sum()),
               above1T_shell=int(np.count_nonzero((b>1) & shell)))
    ratio = b/np.maximum(n,.5*model.bg)
    dt = t/step if step else float('nan')
    row['H_proxy'] = 3*dt*ratio.max()/(8*MU*Q*dx**2)
    # Compare with shell occupancy after matching spherical radius and |z| in dx-wide bins.
    bins = (np.floor(radius[shell]/dx).astype(int)*100 +
            np.floor(np.broadcast_to(np.abs(z),n.shape)[shell]/dx).astype(int))
    total = np.bincount(bins)
    events = np.bincount(bins[hot[shell]],minlength=len(total))
    for dim, face in (("xy", (abs(x)<dx)|(abs(y)<dx)), ("z", abs(z)<dx)):
        near = np.broadcast_to(face, n.shape)
        row[dim+"_hot"] = int(np.count_nonzero(near & hot & shell))
        counts = np.bincount(bins[near[shell]], minlength=len(total))
        row[dim+"_expected"] = np.sum(events*counts/np.maximum(total,1))
    return row


if __name__ == "__main__":
    for j, num in enumerate(sys.argv[2:]):
        rec = inspect(Path(sys.argv[1]),int(num))
        if not j:
            writer = csv.DictWriter(sys.stdout, list(rec), lineterminator="\n")
            writer.writeheader()
        writer.writerow(rec)
