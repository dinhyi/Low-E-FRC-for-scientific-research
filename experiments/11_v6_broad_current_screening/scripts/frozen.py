from broad import *
def evaluate(t):
    tag,pars,targets=t
    g=GS(make('B',pars),1,224,32)
    u=np.linspace(.02,.98,241)
    G,_=g.geometry(u,128,.001)
    ex=outside(g)
    result=[]
    for ps in targets:
        D=stability(g,ps,u,G)
        result.append(dict(case_id=tag+'_%02d'%round(ps*100),family='C',source='11',law='B',params=json.dumps(pars),E=1.,p_s=ps,D_min=D.min(),u_at_D_min=u[D.argmin()],**metrics(g,ps),**ex))
    return result

if __name__=='__main__':
    df=pd.read_csv(OUT/'original.csv')
    jobs=[]
    for r in df[df.family=='B'].itertuples():
        if not (.08<=r.p_s<=.23):continue
        targets=[ps for ps in (.10,.15,.20) if ps!=r.p_s and 'C'+r.case_id+'_%02d'%round(ps*100) not in set(df.case_id) and (ps==.1 or ps-.04<=r.p_s<ps)]
        if targets:jobs.append(('W'+r.case_id[1:],json.loads(r.params),targets))
    with ProcessPoolExecutor(max_workers=4) as pool:
        frame=pd.DataFrame([r for group in pool.map(evaluate,jobs) for r in group])
    print(len(frame))
    frame.to_csv(OUT/'frozen.csv',index=False,float_format='%.13g')
