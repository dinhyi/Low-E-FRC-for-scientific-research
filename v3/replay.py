"""Compare all seven common field dumps with the original 120 ns run."""
import json
from pathlib import Path
import numpy as np
from reference import FOLDER, ORIGINAL, ROOT, HERE
from plotfile import read_plot
from experiment import write_json

VARIABLES = "rho Bx By Bz Ex Ey Ez T_proton divB".split()


def replay():
    base = ROOT/"v2"/"runs"/ORIGINAL
    if (base/"inputs").read_bytes().replace(b"max_step = 120\n",b"max_step = 1600\n") != (FOLDER/"inputs").read_bytes():
        raise ValueError("Deck changed")
    if json.loads((base/"loading.json").read_text()) != json.loads((FOLDER/"loading.json").read_text()):
        raise ValueError("Loading changed")
    history = []
    for step in range(0,121,20):
        key = f"fields/step{step:06d}"
        i,t,x,f = read_plot(base/key,VARIABLES)
        j,u,y,g = read_plot(FOLDER/key,VARIABLES)
        if i != j or step != i or t!=u or not np.array_equal(x,y):
            raise ValueError("Incompatible output")
        errors = {k:float(np.max(np.abs(f[k]-g[k]))) for k in VARIABLES}
        if not all(np.allclose(f[k],g[k],rtol=1e-10,atol=1e-10) for k in VARIABLES):
            raise ValueError((step, errors))
        history.append(dict(step=step,maximum_absolute_differences=errors))
    p = HERE / "analysis" / "replay.json"
    p.parent.mkdir(exist_ok=True)
    write_json(p,dict(deck_change="max_step 120 -> 1600",identical_loading=True,
                      all_field_values_identical=all(max(row["maximum_absolute_differences"].values())==0
                                                     for row in history),history=history))
    print(p,history[-1])


if __name__=="__main__":
    replay()
