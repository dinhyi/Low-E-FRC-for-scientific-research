"""Check shortlisted profiles on a finer free-boundary mesh and export coefficients."""
from broad import *
SELECT=['N27_100_p025_10','R25_100_m450_10']
CHECK=REF+SELECT+['N24_100_p006_10','R23_100_p015_10','R27_100_p015_10','R25_150_p015_15','R31_150_p015_15','R29_150_p015_15','T18_150_p025_15','T18_200_p025_20','T24_200_p025_20','R31_200_p015_20','R33_100_m450_10','P070_10','A003_10','W0_p140_15','W0_p150_10','CB0_p180_20']
def audit(row):
    tag=row['case_id']
    ps=row['p_s']
    pars=json.loads(row['params'])
    law=make(row['law'],pars)
    g=GS(law,1,576,64,tol=1e-11)
    u=np.linspace(.02,.98,961)
    G,_=g.geometry(u,384,.0005)
    D=stability(g,ps,u,G)
    t=np.r_[np.geomspace(.0005,.0199,35),np.linspace(.9801,.9995,34)]
    G2,_=g.geometry(t,480,.0001)
    D2=stability(g,ps,t,G2)
    # Independent fourth-order PDE check in normalized coordinates.
    r,z=np.meshgrid(np.arange(1,248)/240,np.arange(0,247)/240)
    h=.001
    U=g.flux(r,z)
    src=r*r*law.both(U)[1]/g.M
    def step(dr,dz):
        b,c,v,f=[g.flux(r+i*dr,z+i*dz) for i in (-2,-1,1,2)]
        term=(-b+16*c-30*U+16*v-f)/(12*h*h)
        if dr:term-=(b-8*c+8*v-f)/(12*h*r)
        return term
    mask=(np.hypot(r,z)<1.18)&(U>.001)
    if row['law']=='Hill':mask&=np.hypot(r,z)<.995
    residual=np.linalg.norm((step(h,0)+step(0,h)+src)[mask])/np.linalg.norm(src[mask])
    data=metrics(g,ps,16001)
    # Independently evaluate J from the curl of the field at z=0.
    x=np.arange(.005,.398,.0005)/a
    flux=lambda r,z:g.flux(r,z)*data['phi_p_mWb']*.001/(2*np.pi)
    dx=.0005
    C=flux(x,0)
    jr=((flux(x+dx,0)+flux(x-dx,0)+flux(x,dx)+flux(x,-dx)-4*C)/dx**2-
        (flux(x+dx,0)-flux(x-dx,0))/(2*dx*x))/(-a**3*mu0*x*1e6)
    rm,um,j,b,n=mid(g,ps,16001)
    jerr=np.max(abs(jr-np.interp(x*a,rm,j)))/j.max()
    data.update(case_id=tag,p_s=ps,D_min=D.min(),u_at_D_min=u[D.argmin()],tail_min=D2.min(),
                pde_relative=residual,J_curl_relative=jerr,**outside(g))
    for k in ['J_peak_MAm2','w_J_mm','D_min','edge_width_mm','phi_p_mWb']:
        data[k+'_initial']=row[k]
    cfg=None
    if tag in SELECT:
        assert jerr<.003 and residual<.003 and not data['extra_rays']
        name=tag+'_green.csv'
        pd.DataFrame(np.column_stack([g.s,g.A]),columns=['R_over_rs']+['A_%d'%l for l in g.ell]).to_csv(OUT/name,index=False,float_format='%.17g')
        cfg=dict(coefficients=name,E=1.,rs_m=a,Ti_eV=750,Te_eV=150,np_m3=2e21,nb_m3=ps*2e21,ps=ps,
            law=row['law'],params=pars,scale_T=np.sqrt(mu0*pmax*(1-ps)/g.M),M=g.M,F=g.F,D_shaping=g.D,
            B_ext_T=data['B_ext_T'],CD_T=data['CD_T'],psi_O_Wb_per_radian=-data['phi_p_mWb']/(2e3*np.pi),
            phi_p_mWb=data['phi_p_mWb'],B_center_T=data['B_center_T'],R_O_m=g.xo*a,tau_A_us=data['tau_A_us'],
            D_min=data['D_min'],J_peak_MAm2=data['J_peak_MAm2'],w_J_mm=data['w_J_mm'],edge_width_mm=data['edge_width_mm'])
    m=pd.DataFrame(dict(case_id=tag,r_m=rm[::8],u=um[::8],J_MAm2=j[::8],Bz_T=b[::8],n_m3=n[::8]))
    q=pd.DataFrame(dict(case_id=tag,u=u,D=D,G=G))
    return data,cfg,m,q
def all_rows():
    df=pd.concat([pd.read_csv(OUT/(fn+'.csv'),dtype={'source':str}) for fn in ['original','frozen','targeted','anchored','ring','near']],ignore_index=True)
    assert df.case_id.is_unique and (df.source=='08').sum()==676
    return df
if __name__=='__main__':
    df=all_rows().set_index('case_id').loc[CHECK].reset_index()
    with ProcessPoolExecutor(max_workers=4) as pool:
        runs=list(pool.map(audit,df.to_dict('records')))
    pd.DataFrame([r for r,*_ in runs]).to_csv(OUT/'verification.csv',index=False,float_format='%.13g')
    (OUT/'selected.json').write_text(json.dumps({r['case_id']:c for r,c,*_ in runs if c},indent=2),encoding='utf8')
    for i,name in [(2,'midplane'),(3,'stability')]:
        pd.concat([q[i] for q in runs]).to_csv(OUT/(name+'.csv'),index=False,float_format='%.12g')
