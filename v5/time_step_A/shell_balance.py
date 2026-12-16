"""Reconstruct the zero-flow scalar-pressure force balance. Run from project root."""
import csv
import sys
from pathlib import Path
from dataclasses import replace
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from v5.initial import Hill, plan, refined_density, make_density, _deposit, lattice
from balance_scan import average, curl, MU, Q


def analyze(n):
    m = Hill()
    dx = 2*m.half_box/n
    sub = 4 if n == 112 else 8
    case = replace(plan()['hill112'], cells=n, name=f'hill{n}').case()
    density = make_density(case) if n == 112 else refined_density(m, n)
    B, _, J = lattice(m, case, density)
    rho = Q*_deposit(density, 2)
    del density
    a = (np.arange(n)-n//2)*dx
    x = np.ix_(a, a, a)
    r = np.sqrt(sum((v+dx/2)**2 for v in x))
    shell = (r >= m.screen_start) & (r < m.screen_end)
    Bc = np.sqrt(sum(average(B[i], i, 1)**2 for i in range(3)))
    Jc = [average(average(J[i], (i+1)%3, 1), (i+2)%3, 1) for i in range(3)]
    Jnorm = np.sqrt(sum(v*v for v in Jc))
    gradJ = np.sqrt(sum(((np.roll(v,-1,i)-np.roll(v,1,i))/(2*dx))**2
                        for v in Jc for i in range(3)))
    nc = rho/Q
    for i in range(3):
        nc = average(nc, i, 1)
    rec = {"cells": n}
    for name, field in [('B_T', Bc), ('Jext_Am2', Jnorm), ('gradJ_Am3', gradJ)]:
        rec[name+'_max'] = field.max()
        rec[name+'_R_m'] = r.flat[field.argmax()]
    rec["shell_n_min"] = nc[shell].min()
    rec["shell_n_max"] = nc[shell].max()
    rec["shell_H_proxy"] = np.max(Bc[shell]/nc[shell])*3.e-9/(sub*MU*Q*dx**2)
    del Jc, Bc, Jnorm, gradJ, nc
    # Move edges and faces to nodes, then return the cross product to each edge.
    plasma = [v/MU-J[i] for i, v in enumerate(curl(B, dx, -1))]
    b = [average(average(B[i], (i+1)%3, -1), (i+2)%3, -1) for i in range(3)]
    p = [average(plasma[i], i, -1) for i in range(3)]
    regions = [(0., 2.), (m.screen_start, m.screen_end), (.36, .44)]
    sums = np.zeros((len(regions), 6))
    for i, (j,k) in enumerate(((1,2), (2,0), (0,1))):
        R = np.sqrt(sum((v+(dx/2 if t == i else 0))**2 for t,v in enumerate(x)))
        F = average(p[j]*b[k]-p[k]*b[j], i, 1)
        grad = (m.ti+m.te)*(np.roll(rho, -1, i)-rho)/dx
        terms = (J[i], plasma[i], F, grad, F-grad)
        for row,(lo,hi) in zip(sums,regions):
            mask = (R >= lo) & (R < hi)
            row += [mask.sum(), *[(v[mask]**2).sum() for v in terms]]
    rec["shell_net_over_external_J"] = np.sqrt(sums[1,2]/sums[1,1])
    rec["shell_JxB_rms_Nm3"] = np.sqrt(sums[1,3]/sums[1,0])
    rec["shell_gradP_rms_Nm3"] = np.sqrt(sums[1,4]/sums[1,0])
    rec["shell_residual_rms_Nm3"] = np.sqrt(sums[1,-1]/sums[1,0])
    rec["shell_fraction_residual2"] = sums[1,-1]/sums[0,-1]
    rec["separatrix_fraction_residual2"] = sums[2,-1]/sums[0,-1]
    return rec


if __name__ == "__main__":
    for cells in (112, 160):
        row = analyze(cells)
        if cells == 112:
            writer = csv.DictWriter(sys.stdout, list(row),lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
