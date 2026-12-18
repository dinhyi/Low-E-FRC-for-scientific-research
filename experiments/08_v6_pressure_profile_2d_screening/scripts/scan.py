from gs import *
import csv,json
from concurrent.futures import ProcessPoolExecutor
import os
OUT=HOME/'results'
OUT.mkdir(exist_ok=True)
def write(name,rows):
    with (OUT/name).open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator='\n')
        w.writeheader();w.writerows(rows)
def designs():
    yield 'Hill',(),1
    yield 'Smooth',(),1
    for w in (.06,.12,.20):
        for b in (.45,.8,1.15,1.5):
            for c in (0,.12,.25,.4,.6):
                yield 'A',(w,-3.3,b,c),1
    for w in (.08,.16,.25):
        for b in (-2.4,-1.8,-1.2,-.8,.6,1.5):
            yield 'C',(w,b,1.),1
        for b in (2,3,4,5):
            for c in (.22,.4,.6,.8):
                yield 'P',(w,b,c),1
    for E in (1.25,1.5):
        for f,p in [('Smooth',()),('A',(.12,-3.3,.8,.25)),('C',(.16,-1.8,1.)),('P',(.16,3,.4))]:
            yield f,p,E

def evaluate(g,name,ps,u,G):
    v,d=g.law.both(u)
    P=ps+(1-ps)*v
    slope=(1-ps)*d
    risk=slope/(gamma*P)
    D=G-risk
    phi,bc,be,shape=g.scales(ps)
    jump=float(g.law.family=='Hill')*(1-ps)*a*pmax/(phi*.001/(2*np.pi))
    peak=(1-ps)*g.law.both(np.linspace(0,1,4001))[1].max()
    # Minimum pressure ratio at fixed shape (current amplitude scales out).
    if np.min(G)>0:
        ratio=np.max(d/(gamma*G)-v)
        threshold=max(0.,ratio)/(1+max(0.,ratio))
    else:threshold=None
    lim=1-(80/g.scales(0)[0])**2
    family=g.law.family
    # First possible re-entry of vacuum flux along the axis outside the X point.
    tail=g.hax[round(g.n*g.E)+1:]
    crossings=np.where(tail>=0)[0]
    reentry=(g.E+(1+crossings[0])/g.n)*a if len(crossings) else None
    return dict(case_id=name,family=('C' if family=='P' else family),E=g.E,p_s=ps,
        phi_p_mWb=phi,B_center_T=bc,B_ext_T=be,R_O_m=g.xo*a,gs_residual=g.err,
        max_abs_dpdu=peak,sep_current_jump=jump,D_min=D.min(),u_at_D_min=u[D.argmin()],
        D_pos_fraction=np.mean(D>0),passes_flux_80mWb=bool(phi>=80),passes_interchange=bool(D.min()>0),
        law=family,params=json.dumps(g.law.pars),shaping_T=shape,ps_critical=threshold,ps_flux_max=lim,
        axis_reentry_m=reentry,n_radial=g.n,harmonics=g.k,max_J_MAm2=peak*a*pmax/(phi*.001/(2*np.pi))*1e-6,
        volume_grid=len(u))

def run(arg):
    id,(f,p,E)=arg
    key=f'{f}{id:03}'
    try:
        g=GS(Law(f,p),E,192,28)
        u=np.linspace(.02,.98,241)
        G,T=g.geometry(u,128,.002)
        return [evaluate(g,key+f'_{int(100*ps):02}',ps,u,G) for ps in ((.10,) if id<2 else (.10,.15,.20,.25))],None
    except Exception as err:return [],dict(key=key,law=f,params=json.dumps(p),E=E,reason=str(err))

if __name__=='__main__':
    rows=[];errors=[]
    with ProcessPoolExecutor(max_workers=5) as pool:
        for i,(r,err) in enumerate(pool.map(run,enumerate(designs()))):
            rows+=r
            if err:errors.append(err)
            if i%20==0:print(i,len(rows),len(errors),flush=True)
    write('primary.csv',rows)
    if errors:write('rejected.csv',errors)
    print(len(rows),len(errors))
