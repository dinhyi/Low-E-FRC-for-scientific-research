"""Run the project matrix after validation. All meshes are Q2 element counts."""
import csv
import json
import sys
from concurrent.futures import ThreadPoolExecutor
import subprocess
from itertools import product
from fem import OUT, Grid, equilibria, table, CLOSURES
from validate import check

CASES = ('A18','Hill','Smooth','Tube','Large')
# Approximate scales only for the first factorization. The SPD test, not
# the guesses, decides whether each negative shift is left of every root.
GUESSES = dict(A18=(.0001,4,2,7,5,10,7,12),
               Hill=(.14,1.2,1,2,1.5,2.3,2,2.5),
               Smooth=(.4,1.4,1.8,2.4,3,3.2,4.5,4),
               Tube=(.25,.8,.8,1.1,1,1.3,1.2,1.4),
               Large=(.18,.9,.6,1.15,.85,1.3,1,1.4))

def group(args):
    name,m,bg,wide,closures,prefix,q = args
    eq = equilibria.get(name,bg)
    rc = 1. if wide else eq.rc
    nr,nz = round(m*rc/.8),round(m*eq.L/.8)
    g = Grid(eq,nr,nz,q,rc)
    rows = []
    for closure in closures:
        for i,(n,p) in enumerate(product(range(1,5),('even','odd'))):
            result = g.assemble(n,p,CLOSURES[closure]).solve(GUESSES[name][i],count=1)
            check(result)
            path = f'{prefix}/{name}_{n}_{p}_{closure}.npz'
            g.save(OUT/path,name,bg)
            row = dict(file=path,name=name,n=n,parity=p,closure=closure,bg=bg,rc=rc,L=eq.L,
                       nr=nr,nz=nz,q=q,Bc=eq.bc,tau_s=eq.tau,Zs=eq.zs,**result)
            rows.append(row)
            print(prefix,name,closure,n,p,round(result['gamma_tau'],6),flush=True)
    return rows

def launch(job):
    block = OUT/job[5]
    block.mkdir(parents=True,exist_ok=True)
    dest = block/(job[0]+'.csv')
    subprocess.run([sys.executable,'-B',__file__,'worker',json.dumps(job)],check=True)
    with dest.open() as f:
        return list(csv.DictReader(f))

def main():
    with (OUT/'m1.csv').open() as f:
        m1 = list(csv.DictReader(f))
    for row in m1:
        check({k:float(row[k]) for k in ('w_asym','k_asym','lambda0','sum_energy','rayleigh','residual')})
    assert len(m1)==55 and json.loads((OUT/'ivp.json').read_text())['q8']['rel_error']<.02
    with (OUT/'guide.csv').open() as f:
        tests = list(csv.DictReader(f))
    assert len(tests)==12 and all(float(t['rel_error'])<.01 and int(t['negatives'])==0 for t in tests)
    kind = sys.argv[1] if len(sys.argv)>1 else 'main'
    if kind=='worker':
        job = json.loads(sys.argv[2])
        table(f'{job[5]}/{job[0]}.csv', group(job))
        return
    if kind=='main':
        jobs = [(s,32,.1,False,('std','eff'),'modes',6) for s in CASES]
        output = 'spectrum.csv'
    elif kind=='sensitivity':
        jobs = [(s,24,b,w,('std',),f'sens/bg{round(100*b)}_R{int(w)}',6)
                for s,b,w in product(CASES,(.1,.05,.02),(False,True)) if s!='Tube' or not w]
        output = 'sensitivity.csv'
    elif kind=='mesh':
        jobs = [(s,m,.1,False,('std',),f'mesh/m{m}',6)
                for m in (16,24,40) for s in CASES]
        output = 'mesh.csv'
    else:
        raise ValueError(kind)
    with ThreadPoolExecutor(max_workers=4) as ex:
        rows = [r for batch in ex.map(launch,jobs) for r in batch]
    table(output,rows)

if __name__=='__main__':
    main()
