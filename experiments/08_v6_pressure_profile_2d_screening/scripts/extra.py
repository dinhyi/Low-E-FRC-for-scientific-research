"""Broaden the transition and add background pressure to marginal shapes."""
from refine import *
from types import SimpleNamespace

def trial(arg):
    i,p=arg
    try:
        g=GS(Law('A',p),1,224,32)
        u=np.linspace(.02,.98,241)
        G,T=g.geometry(u,128,.002)
        return [evaluate(g,f'Ax{i:02}_{int(ps*100):02}',ps,u,G) for ps in (.1,.15,.2,.25)],None
    except Exception as exc:return [],dict(key=f'Ax{i:02}',law='A',params=json.dumps(p),E=1,reason=str(exc))

if __name__=='__main__':
    guesses=[(w,-3.3,b,c) for w in (.28,.32,.38,.44) for b in (.25,.45,.65) for c in (.075,.12,.16)]
    r=[];fail=[]
    with ProcessPoolExecutor(max_workers=4) as pool:
        for row,problem in pool.map(trial,enumerate(guesses)):
            r+=row
            if problem:fail.append(problem)
    if fail:write('extra_rejected.csv',fail)
    u=np.linspace(.02,.98,241)
    for row in pd.read_csv(OUT/'boundary.csv').itertuples():
        if row.case_id not in ('B0_p130','B0_p150','B0_p180','B1_p170','B1_p190','B1_p200','B1_p220'):continue
        g=GS(law(row),1,224,32)
        G,T=g.geometry(u,128,.002)
        for ps in (.15,.20,.25):
            if ps<=row.p_s:continue
            out=evaluate(g,f'C{row.case_id}_{int(ps*100):02}',ps,u,G)
            out['family']='C'
            r.append(out)
    write('extra.csv',r)
    df=pd.DataFrame(r)
    print(df[(df.D_min>0)&df.passes_flux_80mWb&df.axis_reentry_m.isna()].sort_values('D_min',ascending=False)[['case_id','phi_p_mWb','D_min','max_abs_dpdu','ps_critical']].round(4).to_string(index=False))
