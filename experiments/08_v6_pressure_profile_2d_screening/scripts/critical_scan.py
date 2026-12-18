from critical import *
from scan import evaluate,write,OUT
from concurrent.futures import ProcessPoolExecutor

def path(args):
    i,w,ps=args
    tag=f'B{i:03}_{round(100*ps):02}'
    init=None
    diag=[]
    last=None
    for m,n,k in [(5,96,14),(7,136,20),(9,192,28)]:
        try:
            if init is not None:init=np.pad(init,(0,m-len(init)))
            g,err=critical(w,ps,m,n,k,init)
            init=np.array(g.law.pars[2:])
            u=np.linspace(.02,.98,241)
            G,T=g.geometry(u,128,.002)
            row=evaluate(g,tag,ps,u,G)
            P,H=g.law.sample(u)
            dist=np.log(P)+gamma*np.log(T)
            band=u>=w
            test=np.linspace(.00001,1,2000)
            if min(g.law.both(test)[1]) < -1e-6:raise ValueError('nonmonotone')
            diag.append(dict(case_id=tag,w=w,p_s=ps,order=m,n=n,k=k,error=err,phi=row["phi_p_mWb"],
                log_invariant_range=np.ptp(dist[band]),D_peak_core=max(abs(G[band]-H[band]/gamma/P[band])),
                min_edge=np.min((G-H/gamma/P)[~band]),note='ok'))
            last=row
        except Exception as exc:
            diag.append(dict(case_id=tag,w=w,p_s=ps,order=m,n=n,k=k,error=None,phi=None,
                log_invariant_range=None,D_peak_core=None,min_edge=None,note=str(exc)))
            break
    return last,diag

if __name__=='__main__':
    tasks=[(i,w,ps) for i,w in enumerate((.25,.30,.40,.45)) for ps in (.075,.10,.15,.20,.25,.30)]
    rows=[];msg=[]
    with ProcessPoolExecutor(max_workers=5) as pool:
        for row,diag in pool.map(path,tasks):
            if row:rows.append(row)
            msg+=diag
            print(diag[-1]['case_id'],diag[-1]['order'],diag[-1]['note'],flush=True)
            write('coupling.csv',msg)
            if rows:write('critical.csv',rows)
