"""Import the small receipt and compare evolution without modifying prior experiments."""
from pathlib import Path
import io, json, tarfile, sys
import pandas as pd
import numpy as np

E=Path(__file__).resolve().parents[1]
A=E.parent/'03_v5_tsc_4us/results/tsc'
D=E/'results'
H=E.parent/"04_v6a_body_diagonal_tsc_4us/results"
T=[0,1600,2400,3200,4000]
def receive(package):
    D.mkdir(exist_ok=True)
    with tarfile.open(package) as tf:
        for item in tf:
            name=item.name
            assert item.isfile() and Path(name).name==name and item.size<10**7
            content=tf.extractfile(item).read()
            if name in ('energy.txt','rho_bounds.txt','count.txt','extrema.txt'):
                key=name[:-4]
                stride=dict(energy=40,rho_bounds=20).get(key,1)
                a=np.loadtxt(io.BytesIO(content),ndmin=2)
                assert np.isfinite(a).all()
                np.testing.assert_array_equal(a[:,0],np.arange(0,8001,stride))
                np.testing.assert_allclose(a[:,1],a[:,0]*.5e-9,rtol=1e-11)
                if key=='count':assert np.all(a[:,2:4]==89915392)
                if key=='extrema':assert (a[:,5]>=0).all()
                for lo in range(0,len(a),4001):
                    nm=key+(f'_{lo}' if stride==1 else '')+'.csv'
                    header=(A/nm).read_text().splitlines()[0]
                    assert a.shape[1]==len(header.split(','))
                    with (D/nm).open('w',newline='',encoding='ascii') as stream:
                        np.savetxt(stream,a[lo:lo+4001],fmt=['%d']+['%.14e']*(a.shape[1]-1),
                               header=header,comments='',delimiter=',')
                continue
            target=(E/'logs' if name.endswith('.txt') else D)/name
            assert not target.exists() or target.read_bytes()==content
            target.write_bytes(content)

def gauge(tag,d):
    e=pd.concat([pd.read_csv(d/('extrema_'+s+'.csv')) for s in ('0','4001')])
    c=pd.concat([pd.read_csv(d/('count_'+s+'.csv')) for s in ('0','4001')])
    k=pd.read_csv(d/'energy.csv')
    n=pd.read_csv(d/'rho_bounds.csv').rho_min/1.602176634e-19
    assert len(e)==len(c)==8001 and len(k)==201 and len(n)==401
    return dict(grid=tag,E_MVm=e.E.max()/1e6,E_peak_ns=e.loc[e.E==e.E.max(),'time_s'].iloc[0]*1e9,
        B_T=e.B.max(),nmin_m3=n.min(),energy_pct=100*(k.kinetic_J.iloc[-1]/k.kinetic_J.iloc[0]-1),
        weight_error=abs(c.weight/c.weight.iloc[0]-1).max(),hot_steps=int((e.E>5e5).sum()))

def coordinates():
    z=((np.arange(64)+.5)/32-1)[:,None]*.4
    r=np.sqrt(.4**2-z*z)*(np.arange(32)+.5)[None,:]/32
    return r,np.broadcast_to(z,r.shape)


def save(name,rows):
    pd.DataFrame(rows).to_csv(D/(name+'.csv'),index=False,lineterminator='\n',float_format='%.12g')


def overlap(c,d,w):
    # c = fine grid, d = coarse. The real part is the physical cosine of
    # the reconstructed real 3-D harmonics with axes fixed.
    dot=np.sum(w*c.conj()*d)
    cc=np.sum(w*abs(c)**2)
    dd=np.sum(w*abs(d)**2)
    q=dot/np.sqrt(cc*dd)
    assert np.isfinite(q) and abs(q)<1+1.e-12
    return dict(fixed=q.real,aligned=abs(q),angle_deg=-np.angle(q,deg=True)/4)


def shape(c,w):
    r,z=coordinates()
    p=np.sum(abs(c)**2,axis=0)
    energy=np.sum(w*p)
    # Under reflection through z=0, B is an axial vector and N is scalar.
    signs=np.array([-1,-1,1] if c.shape[0]==3 else [1])[:,None,None]
    even=.5*(c+signs*c[:,::-1,:])
    peak=np.unravel_index(p.argmax(),p.shape)
    return dict(norm_pct=np.sqrt(energy),peak_r_m=r[peak],peak_abs_z_m=abs(z[peak]),
                mirror_pct=100*np.sum(w*abs(even)**2)/energy,
                shell_pct=100*np.sum(w*p*(np.hypot(r,z)>=.35))/energy,
                rms_z_m=np.sqrt(np.sum(w*p*z*z)/energy))


def slope(t,a,i,j):
    return np.log(a[j]/a[i])/(t[j]-t[i])


def shared(t,coarse,fine,limits):
    # Endpoints interpolated in log amplitude only. No extrapolation.
    if not all(np.all(np.diff(a)>0) for a in (coarse,fine)):
        return []
    lo=max(limits[0],coarse[0],fine[0])
    hi=min(limits[1],coarse[-1],fine[-1])
    if hi<=lo:
        return []
    rows=[]
    for n,a in ((112,coarse),(160,fine)):
        l,h=np.interp(np.log([lo,hi]),np.log(a),t)
        rows.append(dict(grid=n,lo_pct=lo,hi_pct=hi,from_us=l,to_us=h,
                         gamma_per_us=np.log(hi/lo)/(h-l)))
    return rows


def compare():
    control=(A/'inputs').read_text()
    assert control==(E/'scripts/inputs_1449658').read_text()
    assert control.replace('160 160 160','112 112 112').replace('max_grid_size = 80','max_grid_size = 56')==(D/'inputs').read_text()
    zero=json.loads((D/'zero_verified.json').read_text())
    replay=json.loads((D/'verified.json').read_text())
    assert zero['passed'] and replay['passed'] and zero['blocks']==replay['blocks']
    assert zero['binary_stat']==replay['binary_stat']==json.loads((A/'verified.json').read_text())['binary_stat']
    assert zero['vs_target']['points']==112**3 and len(replay['blocks'])==8
    grids=(112,160)
    M={n:pd.read_csv(D/f'{n}_modes.csv') for n in grids}
    hist={n:pd.read_csv(D/f'{n}_history.csv') for n in grids}
    archived=pd.read_csv(H/'z_modes.csv').query("method=='Cubic'").reset_index(drop=True)
    for k in ['time_ns','total_pct']+[f'n{i}' for i in range(13)]:
        np.testing.assert_allclose(M[160][k],archived[k],atol=2e-10,rtol=0)
    src=pd.read_csv(A/'grid.csv')
    ref=pd.read_csv(H/'z_returns.csv')
    for k in ['flux_mWb','elongation']:
        np.testing.assert_allclose(hist[160][k],src[k],atol=2.e-9,rtol=0)
    for k in ['both_crossed','both_10mm','both_20mm','median_mm','p90_mm']:
        np.testing.assert_allclose(hist[160][k],ref[k],atol=1.e-8,rtol=0)
    layers=[]
    for n in grids:
        lines=pd.read_csv(D/f'{n}_lines.csv')
        assert len(lines)==640 and list(hist[n].time_ns)==T
        for ns,group in lines.groupby('time_ns'):
            worst=group.pivot(index=['flux_level','azimuth_deg'],columns='direction',values='distance_mm').max(axis=1,skipna=False)
            assert len(worst)==64
            check=hist[n].query('time_ns==@ns').iloc[0]
            assert worst.notna().sum()==check.both_crossed
            assert (worst<=10).sum()==check.both_10mm and (worst<=20).sum()==check.both_20mm
            for level,ds in worst.groupby(level=0):
                assert len(ds)==16
                layers.append(dict(grid=n,time_ns=ns,level=level,seeds=len(ds),both=ds.count(),
                                   both_10mm=(ds<=10).sum(),both_20mm=(ds<=20).sum()))
    save('layers',layers)
    save('stability',[gauge(112,D),gauge(160,A)])
    t=np.array(T[1:])/1000
    spatial,cosines,growth,ratios,matched=[],[],[],[],[]
    C={}
    for n in grids:
        with np.load(D/f'c{n}.npz',allow_pickle=False) as f:
            C[n]=dict(f)
    w=C[160]['weights']
    np.testing.assert_array_equal(C[112]['weights'],w)
    r,z=coordinates()
    np.testing.assert_allclose(w,2*np.pi*r*np.sqrt(.16-z*z)/32*.0125)
    # Reconstruct the real single harmonic on a 16-point angular grid.
    # For m=4 this integrates all products exactly up to floating-point error.
    phase=np.exp(4j*np.arange(16)*np.pi/8)
    def physical(c):
        return (np.sqrt(w[...,None])*(c[...,None]*phase).real).ravel()
    for k in ('B','N'):
        values={}
        for n in grids:
            modes=M[n].query('field==@k')
            assert list(modes.time_ns)==T
            values[n]=modes.n4.to_numpy()[1:]
            for row in modes.itertuples():
                ns=row.time_ns
                info=shape(C[n][k+str(ns)],w)
                np.testing.assert_allclose(info['norm_pct'],row.n4 if ns else row.absolute4_pct,atol=1e-12,rtol=1e-10)
                spatial.append(dict(field=k,grid=n,time_ns=ns,**info))
        c,f=values[112],values[160]
        for i,ns in enumerate(T[1:]):
            ratios.append(dict(field=k,time_ns=ns,coarse_pct=c[i],fine_pct=f[i],ratio=c[i]/f[i]))
        for i,j in ((0,1),(1,2),(2,3),(1,3),(0,2)):
            g=slope(t,c,i,j)
            h=slope(t,f,i,j)
            growth.append(dict(field=k,from_us=t[i],to_us=t[j],gamma112=g,gamma160=h,relative_pct=100*(g/h-1)))
        for name,limits in [('full_shared',(0,np.inf)),('restricted',(1,6) if k=='B' else (.5,3.5)),
                            ('late_shared',(max(c[1],f[1]),min(c[-1],f[-1])))]:
            for row in shared(t,c,f,limits):
                matched.append(dict(field=k,window=name,**row))
        for ns in T:
            for ms in T:
                if (ns==0)!=(ms==0):continue
                u,v=C[160][k+str(ms)],C[112][k+str(ns)]
                q=overlap(u,v,w)
                x,y=physical(u),physical(v)
                np.testing.assert_allclose(q['fixed'],np.dot(x,y)/(np.linalg.norm(x)*np.linalg.norm(y)),rtol=0,atol=1e-11)
                cosines.append(dict(field=k,time112_ns=ns,time160_ns=ms,**q))
    assert len(matched)==12, 'Review common intervals before interpretation'
    for name,rows in [('spatial',spatial),('overlap',cosines),('growth',growth),
                      ('amplitudes',ratios),('matched',matched)]:
        save(name,rows)
    print('Checked both inputs, 8 blocks, all archived control frames, norms, weights, returns and time axes.')


if __name__=='__main__':
    if len(sys.argv)>1:receive(sys.argv[1])
    compare()
