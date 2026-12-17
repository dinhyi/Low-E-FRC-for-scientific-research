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
                if key=='count':assert np.all(a[:,2:4]==262144000)
                if key=='extrema':assert (a[:,5]>=0).all()
                for lo in range(0,len(a),4001):
                    nm=key+(f'_{lo}' if stride==1 else '')+'.csv'
                    header=(A/nm).read_text().splitlines()[0]
                    assert a.shape[1]==len(header.split(','))
                    np.savetxt(D/nm,a[lo:lo+4001],fmt=['%d']+['%.14e']*(a.shape[1]-1),
                               header=header,comments='',delimiter=',')
                continue
            target=(E/'logs' if name.endswith('.txt') else D)/name
            assert not target.exists() or target.read_bytes()==content
            target.write_bytes(content)

def merged(name):
    return pd.concat([pd.read_csv((D if x=="smooth" or name=="shape" else H)/(x+"_"+name+".csv")) for x in ("z","body","smooth")],ignore_index=True)

def gauge(tag,d):
    e=pd.concat([pd.read_csv(d/('extrema_'+s+'.csv')) for s in ('0','4001')])
    c=pd.concat([pd.read_csv(d/('count_'+s+'.csv')) for s in ('0','4001')])
    k=pd.read_csv(d/'energy.csv')
    n=pd.read_csv(d/'rho_bounds.csv').rho_min/1.602176634e-19
    assert len(e)==len(c)==8001 and len(k)==201 and len(n)==401
    return dict(axis=tag,E_MVm=e.E.max()/1e6,E_peak_ns=e.loc[e.E==e.E.max(),'time_s'].iloc[0]*1e9,
        B_T=e.B.max(),nmin_m3=n.min(),energy_pct=100*(k.kinetic_J.iloc[-1]/k.kinetic_J.iloc[0]-1),
        weight_error=abs(c.weight/c.weight.iloc[0]-1).max(),hot_steps=int((e.E>5e5).sum()))

def compare():
    assert (A/'inputs').read_bytes().replace(b'\r',b'')==(D/'inputs').read_bytes()
    initial=json.loads((D/'zero_verified.json').read_text())
    replay=json.loads((D/'verified.json').read_text())
    assert initial['passed'] and replay['passed'] and replay['blocks']==initial['blocks']
    assert initial['binary_stat']==replay['binary_stat']==json.loads((A/'verified.json').read_text())['binary_stat']
    src=pd.read_csv(A/'grid.csv')
    modes=merged("modes")
    main=modes[modes.method=='Cubic']
    legacy=modes[(modes.method=='FieldSpace')&(modes.axis=='z')]
    for label in ('B','N'):
        band=legacy[legacy.field==label]
        for n in (1,2,4):
            np.testing.assert_allclose(band[f'n{n}'],src[f'{label}{n}_pct'],atol=2e-10,rtol=0)
        np.testing.assert_allclose(band.total_pct,src[label+'50_pct'],atol=2e-10,rtol=0)
    curves=merged('returns')
    np.testing.assert_array_equal(curves[curves.axis=='z'].both_10mm,pd.read_csv(A/'returns.csv').both_10mm)
    np.testing.assert_allclose(pd.read_csv(H/'z_diagnostics.csv').flux_mWb,src.flux_mWb,atol=1.e-10,rtol=0)
    gammas=[]
    for (axis,method,label),q in modes.groupby(['axis','method','field']):
        assert list(q.time_ns)==T
        for n in (3,4):
            u=q[f'n{n}'].values
            for lo,hi in [(1,2),(2,3),(3,4),(2,4)]:
                gammas.append(dict(axis=axis,method=method,field=label,n=n,start_ns=T[lo],end_ns=T[hi],
                               gamma_per_us=1000*np.log(u[hi]/u[lo])/(T[hi]-T[lo])))
    lines=merged('lines')
    layers=[]
    for (tag,ns,level),q in lines.groupby(['axis','time_ns','flux_level']):
        assert len(q)==32
        row=dict(axis=tag,time_ns=ns,level=level)
        for k in ('distance_mm','coarse_mm'):
            a=q.pivot(index='azimuth_deg',columns='direction',values=k)
            assert a.shape==(16,2)
            row[k+'_10']=int((a<=10).all(axis=1).sum())
            row[k+'_20']=int((a<=20).all(axis=1).sum())
        layers.append(row)
    layers=pd.DataFrame(layers)
    for _,v in curves.iterrows():
        assert layers[(layers.axis==v.axis)&(layers.time_ns==v.time_ns)].distance_mm_10.sum()==v.both_10mm
    gauge_table=pd.DataFrame([gauge('z',A),gauge('body',H),gauge('smooth',D)])
    geo=merged("shape")
    hist=geo.merge(merged("diagnostics"),on=["axis","time_ns"]).merge(curves,on=["axis","time_ns"])
    np.testing.assert_allclose(geo[geo.axis=="z"].short_mT,1000*pd.read_csv(A/"shell.csv").B_short_rms,atol=1e-8)
    for k in ["tilt_deg","ellipse_pct","elongation"]:
        np.testing.assert_allclose(geo[geo.axis=="z"][k],src[k],atol=1e-9)
    assert len(hist)==15 and len(main)==30
    for name,table in [('history',hist),('spectrum',main),('growth',pd.DataFrame(gammas)),('layers',layers),('stability',gauge_table)]:
        table.to_csv(D/(name+'.csv'),index=False,lineterminator='\n')
    print(gauge_table.to_string(index=False))
    print(main[main.time_ns==4000][['axis','time_ns','field','total_pct','n1','n2','n3','n4','n5','n6']].round(5).to_string(index=False))
    print(curves[curves.time_ns==4000][['axis','time_ns','both_crossed','both_10mm','both_20mm','median_mm','p90_mm']].round(3).to_string(index=False))

if __name__=='__main__':
    if len(sys.argv)>1:receive(sys.argv[1])
    compare()
