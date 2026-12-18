"""Local collocation of an offset from marginal interchange stability."""
from broad import *
from frozen import evaluate
from critical import Chebyshev,root
def fit_job(t):
    family,w,p0,offset,ps,*extra=t
    amp=extra[0] if extra else 0.
    prefix='L%03d_'%round(amp*100) if family=='L' else family
    tag=prefix+'%02d_%03d_%s%03d'%(round(w*100),round(p0*1000),'m' if offset<0 else 'p',round(abs(offset)*1000))
    m=7
    x=w+(1-w)*(.5+.5*np.cos(np.pi*(np.arange(m+1)+.5)/(m+1)))
    def fit(z):return Chebyshev.fit(x,z,m,domain=[w,1]).coef[1:]
    def fun(c):
        g=GS(Critical(w,p0,c),1,88,14,tol=1e-10)
        _,T=g.geometry(x,96,.0008)
        return c-fit(-gamma*(np.log(T)+offset*x+amp*x**6/6))
    try:
        if family!='T':
            file,key=('anchored.csv','R27_100_p015_10') if family=='N' else ('original.csv','B0_p%03d'%round(1000*p0))
            seed=make('B',json.loads(pd.read_csv(OUT/file).set_index('case_id').loc[key,'params']))
            init=fit(seed.l(x))
        else:init=fit(np.log(p0+(1-p0)*np.expm1(1.5*x)/np.expm1(1.5)))
        sol=root(fun,init,options={'eps':1e-11,'xtol':1e-8,'maxfev':75})
        if max(abs(sol.fun))>1e-6:raise ValueError('collocation')
        pars=[w,p0,*sol.x.tolist()]
        if make('B',pars).both(np.linspace(0,1,10001))[1].min()<-1e-8:raise ValueError('nonmonotone')
        return evaluate((tag,pars,[ps])),None
    except (ValueError,AssertionError) as ex:
        return [],(tag,ps,str(ex))
def generate(family,jobs,rejected,filename):
    jobs=[(family,*j) for j in jobs]
    with ProcessPoolExecutor(max_workers=4) as pool:
        runs=list(pool.map(fit_job,jobs))
    frame=pd.DataFrame([r for group,_ in runs for r in group])
    pd.DataFrame([r for _,r in runs if r],columns=['trial','ps','reason']).to_csv(OUT/rejected,index=False)
    print(len(frame))
    frame.to_csv(OUT/filename,index=False,float_format='%.13g')
if __name__=='__main__':
    jobs=[(w,ps,d,ps) for w in (.18,.22,.24,.26,.28,.30,.34) for ps,d in ((.1,.025),(.1,.07),(.1,-.20),(.1,-.40),(.15,.025),(.2,.025))]
    generate('T',jobs,'rejected.csv','targeted.csv')
