from scan import *
from refine import ext,pd
from critical import critical

def branch(pair):
    i,start=pair
    w,_,*x=json.loads(start.params)
    x=np.array(x)
    sol=[];msg=[]
    for psid in range(250,24,-10):
        ps=psid/1000
        try:
            g,err=critical(w,ps,len(x),192,28,init=x)
            if g.law.both(np.linspace(0,1,2001))[1].min()<-1e-7:raise ValueError('nonmonotone')
            u=np.linspace(.02,.98,241);G,T=g.geometry(u,128,.002)
            P,H=g.law.sample(u)
            band=u>=w
            row=evaluate(g,f'B{i}_p{psid:03}',ps,u,G)
            A=np.log(P)+gamma*np.log(T)
            msg.append(dict(case_id=row['case_id'],w=w,ps=ps,residual=err,spread=np.ptp(A[band]),
                max_core_D=max(abs(G[band]-H[band]/gamma/P[band])),edge_min=min((G-H/gamma/P)[~band]),
                reentry=ext(g)[0],note='ok'))
            sol.append(row)
            x=np.array(g.law.pars[2:])
        except Exception as exc:
            msg.append(dict(case_id=f'B{i}_p{psid:03}',w=w,ps=ps,residual=None,spread=None,max_core_D=None,
                edge_min=None,reentry=None,note=str(exc)))
            break
    return sol,msg

if __name__=='__main__':
    df=pd.read_csv(OUT/'critical.csv')
    from types import SimpleNamespace
    todo=[(i,SimpleNamespace(params=df[df.case_id==key].iloc[0].params)) for i,key in enumerate(('B001_25','B003_25','B002_30'))]
    rows=[];log=[]
    with ProcessPoolExecutor(max_workers=3) as pool:
        for r,t in pool.map(branch,todo):
            log+=t;rows+=r
            print(t[-1],flush=True)
            write('continuation.csv',log)
            if rows:write('boundary.csv',rows)
