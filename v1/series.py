"""Documented cases for the local CPU study. Start each case in a fresh process."""
from experiment import Case,run,RUNS
import sys


def cases():
    fixed = dict(balance="poisson")
    tests = [Case("correct"+str(n),cells=n,**fixed) for n in (40,48,64,80)]
    tests.extend([Case("random48",loading="random",**fixed),
                  Case("double48",pairs=2,**fixed), Case("quad48",pairs=4,**fixed),
                  Case("sub2",sub=2,**fixed),Case("sub8",sub=8,**fixed),
                  Case("halfdt",dt_ns=.5,sub=2,**fixed),Case("quarterdt",dt_ns=.25,sub=2,**fixed),
                  Case("unadjusted48")])
    # Long runs keep identical trajectories of the random *initial samples*
    # for +epsilon and -epsilon. Fields and particles evolve freely after t=0.
    for suffix,n,seed,stop in [("",40,17,1600),("_fine",48,17,600),
                               ("_s31",40,31,600),("_s53",40,53,1600)]:
        common=dict(cells=n,seed=seed,sub=2,balance="poisson",duration_ns=stop,sample_ns=20)
        tests.append(Case("free"+suffix,**common))
        for tag,mode,amp in [("tilt",1,1.5),("ellipse",2,.04)]:
            for sign,label in [(1,"_p"),(-1,"_m")]:
                tests.append(Case(tag+label+suffix,mode=mode,amplitude=sign*amp,**common))
                if not suffix:
                    tests.append(Case(tag+label+"_half",mode=mode,amplitude=sign*amp/2,
                                      **dict(common,duration_ns=600)))
    return {c.name:c for c in tests}


if __name__=="__main__":
    options=cases()
    if not sys.argv[1:]:
        for name,c in options.items():
            print(name, "done" if (RUNS/name/"lines.json").exists() else "not verified", c)
    for name in sys.argv[1:]:
        run(options[name])

