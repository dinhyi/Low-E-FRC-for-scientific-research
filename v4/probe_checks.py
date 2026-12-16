"""Validate the signed initial n=4 density distribution in both physical orientations."""
import numpy as np
from cases4 import OUT
from balance_scan import average, _deposit
from data import coordinates,write_csv
from extensions import plan,rotation
from response import seed
from equilibrium import Smooth
from mesh import load_arrays
from rotated import arrays
from measure import FieldSpace,smooth
from compare4 import overlap


def prepare(n,diagonal):
    model = Smooth()
    if diagonal:
        density,fields,_ = arrays(model,n,"body")
    else:
        density,fields,_ = load_arrays(model,n)
    ref = f"smooth{n}"+("_body" if diagonal else "")
    trial = plan()[ref]
    space = FieldSpace(coordinates(trial),rotation=rotation(trial))

    def sample(d):
        rho = _deposit(d,2)
        for k in range(3):
            rho = average(rho,k,1)
        return space.scalar(smooth(rho[None,...],space.d,50)[0])[None,...]

    base = sample(density)
    norm = space.samples.integral(base)
    result = {}
    for wave in ("sin","cos"):
        t = plan()[ref+"_"+wave+"_plus"]
        positive,f1,metrics = seed(t,model,density,fields)
        negative,f2,other = seed(plan()[ref+"_"+wave+"_minus"],model,density,fields)
        for a,b,c in zip(f1[0],f2[0],fields[0]):
            np.testing.assert_array_equal(a,c)
            np.testing.assert_array_equal(b,c)
        np.testing.assert_allclose(.5*(positive+negative),density,atol=0,rtol=2.e-14)
        coeff,amps,total = space.transform((sample(positive)-sample(negative))/2,norm)
        share = (amps[4]/total)**2
        if share<.999 or abs(metrics["max_fraction"]/t.amplitude-1)>.03:
            raise ValueError((ref,wave,share,metrics))
        result[wave] = (coeff,dict(case=ref,phase=wave,site_max_pct=100*metrics["max_fraction"],
            N4_initial_pct=amps[4],N4_share_pct=100*share,
            weight_relative_change=max(abs(m["relative_weight_change"]) for m in (metrics,other)),
            plane_weight_change=metrics.get("max_plane_fraction_change")))
        del positive,negative,f1,f2
    phase = overlap(result["cos"][0],result["sin"][0],space.weights)
    if phase["overlap"]<.999 or abs(phase["shift_deg"]-22.5)>.02:
        raise ArithmeticError("Unexpected sign or alignment of the two input waves")
    for coeff,entry in result.values():
        entry["shift_cos_to_sin_deg"] = phase["shift_deg"]
        entry["cos_sin_overlap"] = phase["overlap"]
    return result,space.weights


def validate():
    records = []
    for n in (64,80):
        base,w = prepare(n,False)
        tilted,w2 = prepare(n,True)
        np.testing.assert_array_equal(w,w2)
        for wave in ("cos","sin"):
            reference = base[wave][0]
            for group in (base,tilted):
                current,entry = group[wave]
                change = overlap(reference,current,w)
                if change["cosine"]<.999:
                    raise ArithmeticError("Changing the orientation changed the input profile")
                entry.update(delta_to_axis_pct=change["relative_difference_pct"],
                             cosine_to_axis=change["cosine"])
                records.append(entry)
        print("Checked both orientations at",n,flush=True)
    write_csv(OUT/"probe_checks.csv",records)


if __name__=="__main__":
    validate()
