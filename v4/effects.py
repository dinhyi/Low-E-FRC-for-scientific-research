"""One-factor differences, including finite-ensemble reproducibility estimates."""
from itertools import combinations
import numpy as np

from cases4 import OUT
from extensions import plan
from compare4 import load,series,overlap
from data import write_csv
from measure import squared


def pairs(profile):
    p = profile
    r = p+"96_1600"
    coarse = p+"64"
    yield "grid",coarse,p+"80"
    yield "grid",p+"80",r
    yield "grid",r,p+"112"
    yield "grid",coarse,p+"112"
    yield "particle_number",coarse,coarse+"_same_particles"
    yield "grid_same_particles",coarse+"_same_particles",r
    yield "half_step",r,p+"_half"
    yield "ion_step",r,p+"_half_2"
    yield "magnetic_step",p+"_half_2",p+"_half"
    for a,b in combinations([r,p+"_seed53",p+"_seed101"],2):
        yield "seed",a,b
    yield "velocities",r,p+"_paired"
    yield "positions",r,p+"_jitter"
    yield "positions",r,p+"_jitter2"
    yield "position_seed",p+"_jitter",p+"_jitter2"
    yield "threads",r,p+"_threads8"
    yield "spacing",r,p+"_spread"
    yield "randomness",p+"_spread",p+"_jitter"
    yield "randomness",p+"_spread",p+"_jitter2"
    for n in (64,80,96):
        name = p+str(n)
        yield "direction",name if n!=96 else r,name+"_body"
    yield "direction",coarse+"_wide",coarse+"_body_wide"
    for suffix in ("","_body"):
        yield "boundary",coarse+suffix,coarse+suffix+"_wide"


def compare_pair(key,a,b):
    np.testing.assert_array_equal(a.t,b.t)
    np.testing.assert_array_equal(a.w,b.w)
    first = series(a.table,"B4_pct")
    second = series(b.table,"B4_pct")
    end = overlap(a.b[-1],b.b[-1],a.w)
    late = overlap(a.b[40:],b.b[40:],a.w)
    # Normalize both curves by their own initial field for amplitudes. The
    # vector comparisons above and below use actual coefficients in tesla.
    i = int(np.argmax(abs(second-first)))
    return dict(profile=a.trial.profile,factor=key,reference=a.trial.name,test=b.trial.name,
                B4_ref_pct=first[-1],B4_test_pct=second[-1],B4_diff_pp=second[-1]-first[-1],
                B4_relative_pct=100*(second[-1]/first[-1]-1),
                peak_abs_diff_pp=abs(second[i]-first[i]),peak_abs_diff_ns=a.t[i],
                B4_relative_late_pct=100*(np.linalg.norm(second[40:])/np.linalg.norm(first[40:])-1),
                B4_max_norm_diff_pp=100*np.sqrt(2*max(squared(d,a.w) for d in (b.b-a.b))/a.normB),
                cosine_late=late["cosine"],vector_difference_late_pct=late["relative_difference_pct"],
                N4_ref_pct=float(a.table[-1]["N4_pct"]),N4_test_pct=float(b.table[-1]["N4_pct"]),
                B3_ref_pct=float(a.table[-1]["B3_pct"]),B3_test_pct=float(b.table[-1]["B3_pct"]),**end)


def ensemble(data,field):
    ref = data[0]
    # All three seeds have the same initial field and density to roundoff.
    members = np.stack([a.b if field=="B" else a.n for a in data])
    norm = ref.normB if field=="B" else ref.normN
    scale = np.sqrt(2/norm)*100
    def power(one):
        return np.sum(abs(one)**2*ref.w,axis=tuple(range(2,one.ndim))) * scale**2
    strengths = np.sqrt(power(members))
    total = power(members).mean(axis=0)
    mean = members.mean(axis=0,keepdims=True)
    variance = power(members-mean).sum(axis=0)/(len(data)-1)
    shared = total-variance
    # Cross-products of independent seed pairs estimate the squared
    # amplitude of the common complex field without the sample-mean bias.
    direct = np.zeros_like(shared)
    pairs = list(combinations(range(len(data)),2))
    for i,j in pairs:
        prod = np.real(np.conj(members[i])*members[j])
        direct += np.sum(prod*ref.w,axis=tuple(range(1,prod.ndim)))*scale**2/len(pairs)
    np.testing.assert_allclose(shared,direct,rtol=1.e-10,atol=1.e-15)
    for i,ns in enumerate(ref.t):
        yield dict(profile=ref.trial.profile,field=field,time_ns=int(ns),
                   A4_mean_pct=strengths[:,i].mean(),A4_min_pct=strengths[:,i].min(),
                   A4_max_pct=strengths[:,i].max(),A4_std_pct=strengths[:,i].std(ddof=1),
                   A4_scatter_field_pct=np.sqrt(variance[i]),cross_power_pct2=shared[i],
                   mean_power_pct2=total[i],
                   common_fraction_pct=100*shared[i]/total[i] if total[i]>0 else None)


def main():
    trials = plan()
    comparisons,stats = [],[]
    for p in ("smooth","hill"):
        data = {}
        for key,ref,case in pairs(p):
            if not all((OUT/name/"modes.npz").exists() for name in (ref,case)):
                continue
            for name in (ref,case):
                if name not in data:
                    data[name] = load(trials[name])
            comparisons.append(compare_pair(key,data[ref],data[case]))
        seeds = [p+"96_1600",p+"_seed53",p+"_seed101"]
        if all(name in data for name in seeds):
            for field in ("B","N"):
                stats.extend(ensemble([data[name] for name in seeds],field))
    if comparisons:
        write_csv(OUT/"factor_effects.csv",comparisons)
    if stats:
        write_csv(OUT/"seed_statistics.csv",stats)
    print("paired comparisons",len(comparisons),"seed statistics",len(stats))


if __name__=="__main__":
    main()
