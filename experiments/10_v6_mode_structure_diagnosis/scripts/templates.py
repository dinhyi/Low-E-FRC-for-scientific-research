"""Compare spatial templates on the same line. Each fit has one complex coefficient."""
from geometry10 import *
def fit(q,y,wt):
    return abs(np.sum(y*q.conj()*wt))**2/(np.sum(abs(q)**2*wt)*np.sum(abs(y)**2*wt))
def main():
    rows=[]
    t=pd.read_csv(D/'surfaces.csv')
    arcs=np.load(D/'contours.npz')
    mds=pd.concat([pd.read_csv(next(E.parent.glob("08_*"))/'results'/p) for p in ('midplane.csv','fine_midplane.csv')])
    for tag in cases:
        model,ro,u,dm,fr=eq(tag)
        mid=mds[mds.case_id==ident[cases.index(tag)]]
        Jpeak=mid.loc[mid.Jphi_Am2.abs().idxmax(),'r_m']
        with np.load(D/(tag+'.npz')) as pack:
            for (n,ns,w),df in t[t.case==tag].groupby(['n','ns','sigma']):
                key=f'n{n}_t{ns}_w{w}'
                raw=pack[key].astype(complex)
                r,z=pack['r'],pack['z']
                Jr=(1j*n*raw[2]/r-np.gradient(raw[1],z,axis=0))/MU
                Jz=(np.gradient(raw[1]*r,r,axis=1)-1j*n*raw[0])/(r*MU)
                current=components([Jr,Jz],r,z)
                data=arcs[tag+'_'+key]
                for j,v in enumerate(df.itertuples()):
                    assert v.surface==arcs['labels'][j]
                    f=dict(zip(arcs['keys'],data[j].astype(complex)))
                    x,y,dl=[f[k].real for k in ['r','z','dl']]
                    br,bz,b=fr(x,y)
                    wt=dl/b
                    # kappa = (b.grad)b. Positive kappa dot grad p indicates adverse curvature.
                    def kvec(sign):
                        ds=sign*.0001
                        return np.stack(fr(x+ds*br,y+ds*bz)[:2])
                    kr,kz=(kvec(1)-kvec(-1))/.0002
                    adverse=kr*(-bz)+kz*br
                    rad=x*b*bz
                    axial=-x*b*br
                    q=f['X']
                    jr,jz=current(x,y)
                    # Linearized ion-normal velocity times |grad psi|; use for sensitivity only.
                    n0=model.density(x,y)
                    hall=x*b*(bz*jr-br*jz)/(Q*n0)
                    electron=1j*n*model.te*f['dn']/n0
                    ion=q+hall+electron
                    row=dict(case=tag,n=n,ns=ns,sigma=w,surface=v.surface,u=v.u,r_Jpeak=Jpeak,
                        curvature_in=adverse[128],curvature_out=adverse[0],
                        bad_fraction=np.sum(wt*(adverse>0))/wt.sum(),
                        B_energy_bad=np.average((adverse>0).astype(float),weights=wt*sum(abs(f[k])**2 for k in ('Bpar','Bpsi','Bphi'))),
                        B0_min=min(b),correction_rms=np.sqrt(np.sum(abs(ion-q)**2*wt)/np.sum(abs(q)**2*wt)),
                        ion_phase=np.angle(ion[128]*ion[0].conjugate(),deg=True),ion_ratio=abs(ion[128])/abs(ion[0]),
                        ion_min_vs_peak=min(abs(ion[128]),abs(ion[0]))/max(abs(ion)))
                    for label,arr in [('X',q),('ion',ion),('N',f['dn'])]:
                        for name,h in [('constant',np.ones_like(x)),('radial',rad),('axial',axial)]:
                            row[label+'_'+name]=fit(arr,h,wt)
                    assert abs(row['X_constant']-v.X_constant)<1e-5
                    rows.append(row)
    df=pd.DataFrame(rows)
    df.to_csv(D/'fits.csv',index=False,float_format='%.9g')
    cols=['X_constant','X_radial','X_axial','N_radial','ion_constant','ion_radial','correction_rms']
    g=df[df.surface.str.startswith('u')].groupby(['case','n','ns','sigma'])[cols].mean().reset_index()
    g.to_csv(D/'fit_means.csv',index=False,float_format='%.8g')
    print(g[g.sigma==50].round(3).to_string(index=False))
    print(df.query("sigma==50 & ns==4000 & n==4 & surface.str.startswith('u')",engine="python")[['case','u','r_Jpeak','curvature_in','curvature_out','bad_fraction','B_energy_bad','ion_phase','ion_ratio']].round(3).to_string(index=False))
if __name__=='__main__':main()
