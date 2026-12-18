"""Run after diagnose10.py, templates.py and figures.py."""
from geometry10 import *
from PIL import Image
def run():
    h=pd.read_csv(D/'headers.csv')
    assert len(h)==15 and (h['count']==9).all() and (h.var7=='Ez').all()
    p,l,t,c=[pd.read_csv(D/(x+'.csv')) for x in ['peaks','legs','surfaces','crosscheck']]
    assert (len(p),len(l),len(t),len(c))==(33,2079,231,27)
    assert max(abs(c.reference_r_m-c.rms_r_m))<.0001 and max(abs(c.parity-c.reference_parity))<.05
    assert max(abs(p.fpsi+p.fpar+p.fphi-1))<1.e-8
    assert max(abs(t.fpsi+t.fpar+t.fphi-1))<1.e-8
    assert max(abs(t.tube_fpsi+t.tube_fpar+t.tube_fphi-1))<1.e-8
    assert len(pd.read_csv(D/'fits.csv'))==231
    # Analytic Hill directions and amplitudes.
    m,ro,u,dm,frame=eq('Hill')
    x,y,dl=line('Hill',.6)
    nr,nz,b=frame(x,y)
    np.testing.assert_allclose(nr*b,-m.bc*x*y/.16,atol=2e-8)
    np.testing.assert_allclose(nz*b,m.bc*((2*x*x+y*y)/.16-1),atol=2e-8)
    assert nz[0]>.99 and nz[128]<-.99
    diff=abs(np.angle(np.exp(1j*np.deg2rad(l[l.field=='vpsi'].phase_deg.values-l[l.field=='X'].phase_deg.values)),deg=True))
    assert np.nanmax(diff)<1.e-5
    # Independent azimuth sign convention.
    phi=2*np.pi*np.arange(128)/128
    for n in (2,4):
        wave=np.cos(n*phi+.7)
        np.testing.assert_allclose(np.fft.rfft(wave,norm='forward')[n],.5*np.exp(.7j))
    curves=np.load(D/'contours.npz')
    assert len(curves.files)==35
    md=pd.concat([pd.read_csv(next(E.parent.glob("08_*"))/'results'/x) for x in ('midplane.csv','fine_midplane.csv')])
    rows=[]
    for tag in cases:
        m,ro,u,dm,frame=eq(tag)
        sub=md[md.case_id==ident[cases.index(tag)]].reset_index(drop=True)
        jidx=sub.Jphi_Am2.abs().idxmax()
        gi=abs(np.gradient(sub.n_m3,sub.r_m)).argmax()
        with np.load(D/(tag+'.npz')) as f:
            for a in p[p.case==tag].itertuples():
                x,y=np.meshgrid(np.arange(.005,.42,.005),np.arange(-.4175,.42,.005))
                smp=components(f[f'n{a.n}_t{a.ns}_w{a.sigma}'].astype(complex),f['r'],f['z'])
                br,bz,b=frame(x,y)
                q=np.sum(abs(smp(x,y)[:3])**2,axis=0)
                wt=x*q*(u(x,y)>0)
                R=np.hypot(x-ro,y)
                rows.append(dict(case=tag,n=a.n,ns=a.ns,sigma=a.sigma,ro_m=ro,
                    r_Jpeak_m=sub.r_m[jidx],u_Jpeak=sub.u[jidx],r_gradn_peak_m=sub.r_m[gi],u_gradn_peak=sub.u[gi],
                    peak_dB_over_B0=a.B_amp/a.B_B0,energy_where_coeff_over_half=(wt*(q>.25*b*b)).sum()/wt.sum(),
                    centroid_r_m=(wt*x).sum()/wt.sum(),centroid_distance_O_m=(wt*R).sum()/wt.sum(),
                    frac_within_20mm_O=(wt*(R<=.02)).sum()/wt.sum()))
    q=pd.DataFrame(rows)
    q.to_csv(D/'gradients.csv',index=False,float_format='%.10g')
    print(q[(q.ns==4000)&(q.sigma==50)].round(4).to_string(index=False))
    for f in (E/'fig').glob('*.png'):
        with Image.open(f) as im:im.verify()
    assert len(list((E/'fig').glob('*.png')))==13
    print('PASS')
if __name__=='__main__':run()
