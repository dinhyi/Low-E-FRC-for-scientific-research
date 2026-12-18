"""Assemble all successful equilibria. Use the highest tested resolution for ranking."""
from verify11 import *
from scipy.interpolate import RectBivariateSpline
def saved(tag):
    c=json.loads((OUT/'selected.json').read_text(encoding='utf8'))[tag]
    green=np.loadtxt(OUT/c['coefficients'],delimiter=',',skiprows=1)
    s,A=green[:,0],green[:,1:]
    assert A.shape==(721,64)
    mu=np.linspace(-1,1,769)
    interp=RectBivariateSpline(s,mu,A@basis(mu,2*np.arange(64)).T)
    law=make(c['law'],c['params'])
    def profile(r,z):
        x,y=np.broadcast_arrays(np.asarray(r)/a,np.asarray(z)/a)
        R=np.hypot(x,y)
        if np.any(R>1.25):raise ValueError("use exterior continuation beyond 0.50 m")
        u=x*x*(interp.ev(R,y/np.maximum(R,1e-25))-c['F']-c['D_shaping']*(y*y-.25*x*x))/c['M']
        f,fp=law.both(u)
        n=c['nb_m3']+(c['np_m3']-c['nb_m3'])*f
        J=x*a*pmax*(1-c['ps'])*fp/(-c['psi_O_Wb_per_radian'])*1e-6
        return u,n,J
    return profile
def main():
    df=all_rows().set_index('case_id')
    v=pd.read_csv(OUT/'verification.csv').set_index('case_id')
    df['checked']=df.index.isin(v.index)
    df['delta_phi_08_initial']=df.pop('delta_phi_08')
    for k in v:
        if not k.endswith('_initial'):df.loc[v.index,k]=v[k]
    df['eligible']=(df.E==1)&(df.extra_rays==0)&(df.phi_p_mWb>=80)&(df.family!='B')&(df.sep_jump_MAm2.abs()<1e-6)
    df['positive']=(df.D_min>0)&(df.tail_min.fillna(1)>0)
    df['edge15']=df.edge_width_mm>=15
    df['edge20']=df.edge_width_mm>=20
    df['recommended']=df.index.isin(SELECT)
    best=[]
    for p in [.1,.15,.20,-.1]:
        t=df[df.eligible & (df.p_s==abs(p)) & (df.positive if p>0 else ((df.D_min>-.5)&(df.D_min<=0)))]
        for cut in [0,15,20]:
            z=t[t.edge_width_mm>=cut].sort_values('J_peak_MAm2')
            if len(z):
                r=z.iloc[0]
                best.append(dict(ps=abs(p),criterion='positive' if p>0 else 'relaxed',minimum_edge_mm=cut,count=len(z),minimum_J=z.index[0],peak=r.J_peak_MAm2,FWHM=r.w_J_mm,edge=r.edge_width_mm,D_min=r.D_min,widest=z.w_J_mm.idxmax(),max_FWHM=z.w_J_mm.max()))
    pd.DataFrame(best).to_csv(OUT/'limits.csv',index=False,float_format='%.10g')
    df.to_csv(OUT/'broad_screening.csv',float_format='%.13g')
    m=pd.read_csv(OUT/'midplane.csv')
    for tag in SELECT:
        model=saved(tag)
        a1=m[m.case_id==tag]
        u,n,j=model(a1.r_m.to_numpy(),0.)
        np.testing.assert_allclose([u.max(),u[-1],u[0]],[1,0,0],atol=1.e-6)
        np.testing.assert_allclose(j,a1.J_MAm2,atol=2.e-7)
        np.testing.assert_allclose(n,a1.n_m3,rtol=1.e-8)
        assert df.loc[tag,'eligible'] and df.loc[tag,'edge15']
        assert df.loc[tag,'positive']==(tag==SELECT[0])
        print(tag,abs(j-a1.J_MAm2).max())
    print(len(df),df.eligible.sum(),df.loc[df.checked,'extra_rays'].max())
if __name__=='__main__':main()
