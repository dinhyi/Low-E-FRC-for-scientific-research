"""Initial Faraday derivative on the Yee grid, using WarpX 26.10's magnetic substep.

See HybridPICModel.cpp:2734-2743 and HybridPICSolveE.cpp:1218-1232.
The initial ion mean velocity vanishes. The electron pressure is included
in the ion-push E but omitted in the electric field used for induction.
"""
import numpy as np
from cases4 import plan, OUT
from equilibrium import Hill, Smooth, Q
from balance_scan import curl, average, electric_edges, _deposit
from rotated import arrays, basis
from mesh import load_arrays
from measure import FieldSpace, smooth, angle_and_size
from data import write_csv, cube


def predict(model,n,tag):
    dx = 1.6/n
    axis = (np.arange(n)+.5)*dx-.8
    space = FieldSpace(axis,rotation=basis(tag))
    density,(b,e,j),checks = load_arrays(model,n) if tag=="z" else arrays(model,n,tag)
    # The electrostatic reference is an exact discrete gradient.
    nd = _deposit(density,2)
    potential_field = electric_edges(model,nd)
    edge_n = [average(nd,i,1) for i in range(3)]
    if min(v.min() for v in edge_n) <= .5*model.bg:
        raise ArithmeticError("Density floor must be inactive for this identity")
    ef = [e[i]+model.te*(np.roll(nd,-1,i)-nd)/(dx*edge_n[i]) for i in range(3)]
    curl_grad = max(np.max(abs(q)) for q in curl(potential_field,dx,1))
    if curl_grad>1.e-6:
        raise ValueError("Faraday derivative of gradient failed")
    b0 = np.stack([average(v,i,1) for i,v in enumerate(b)])
    # Time unit microseconds.
    induction = np.stack([-average(v,i,1)*1.e-6 for i,v in enumerate(curl(ef,dx,1))])
    loaded = np.stack([-average(v,i,1)*1.e-6 for i,v in enumerate(curl(e,dx,1))])
    del density,b,e,j,ef,edge_n,nd
    ref = space.magnetic(smooth(b0,dx,50))
    rate = space.magnetic(smooth(induction,dx,50))
    normB = space.samples.integral(ref)
    coeff,amplitude,total = space.transform(rate,normB)
    before,before_amp,_ = space.transform(space.magnetic(smooth(loaded,dx,50)),normB)
    init,init_amp,initial_norm = space.transform(ref,normB)
    row = dict(profile=type(model).__name__.lower(),cells=n,tag=tag,
               pressure_error_pct=checks["pressure_error_pct"],
               max_curl_grad_Vm2=curl_grad,init_B4_pct=init_amp[4],total_pct_us=total,
               ion_push_dB4_pct_us=before_amp[4])
    for i in range(13):
        row[f"dB{i}_pct_us"] = amplitude[i]
    for field in ("mirror_pct","midplane_pct"):
        row[field] = space.symmetry(coeff)[field] if amplitude[4]>1.e-9 else None
    return row,coeff,before


def main():
    rows = []
    maps = {}
    for model in (Hill(),Smooth()):
        for n,tag in [(64,"z"),(80,"z"),(96,"z"),(112,"z"),(64,"body"),(64,"face"),(80,"body")]:
            row,coeff,before = predict(model,n,tag)
            print(row["profile"],n,tag,*[round(row[f"dB{k}_pct_us"],5) for k in (0,2,3,4,6,8)],flush=True)
            rows.append(row)
            maps[f"{row['profile']}_{n}_{tag}"] = coeff
            maps[f"{row['profile']}_{n}_{tag}_ion"] = before
    OUT.mkdir(exist_ok=True)
    write_csv(OUT/"induction.csv",rows)
    np.savez_compressed(OUT/"induction.npz",**maps)


if __name__=="__main__":
    main()
