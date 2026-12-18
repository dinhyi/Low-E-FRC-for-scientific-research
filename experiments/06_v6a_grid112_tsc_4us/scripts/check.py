"""Verify cylindrical sampling, mirror signs, phase, growth and clipping."""
import numpy as np
from reduce import D, coordinates, shape, overlap, shared, save
import project


def main():
    r,z=coordinates()
    rows=[]
    for n in (112,160):
        axis=((np.arange(n)+.5)*1.6/n-.8)[project.region(n)]
        sp=project.Cubic(axis,rotation=project.basis('z'))
        x,y,h=np.ix_(axis,axis,axis)
        arg=(x+1j*y)/.4
        for m in (3,4):
            signal=np.real(arg**m)+0*h
            filtered=project.smooth(signal[None],sp.d,50)[0]
            for tag,u in [('N',sp.scalar(filtered)[None]),
                          ('B',sp.magnetic(np.array([0,0,1])[:,None,None,None]*filtered))]:
                c,a,_=sp.transform(u,sp.samples.integral(u))
                leakage=np.linalg.norm(np.delete(a,m))
                assert leakage<.02 and abs(a[m]-100)<.001
                rows.append(dict(grid=n,field=tag,mode=m,target_pct=a[m],leakage_pct=leakage))
                if m==4:
                    np.testing.assert_allclose(c[-1].real,.5*(r/.4)**4,atol=3e-5)
                    np.testing.assert_allclose(shape(c,sp.weights)['mirror_pct'],100)
                    q=overlap(c,c*2*np.exp(-4j*np.deg2rad(15)),sp.weights)
                    np.testing.assert_allclose([q[k] for k in ('fixed','aligned','angle_deg')],[.5,1,15])
        v=np.stack([z,r*z,r]).astype(complex)
        np.testing.assert_allclose(shape(v,sp.weights)['mirror_pct'],100)
        np.testing.assert_allclose(shape(v*z,sp.weights)['mirror_pct'],0,atol=1e-12)
    t=np.arange(4)*.8
    a=np.exp(1.02*t)
    matched=shared(t,2*a,a,(1,6))
    assert len(matched)==2
    for item in matched:
        np.testing.assert_allclose([item['gamma_per_us'],item['lo_pct'],item['hi_pct']],[1.02,2,6])
    assert not shared(t,2*a,a,(20,30)) and not shared(t,a[::-1],a,(1,6))
    D.mkdir(exist_ok=True)
    save('calibration',rows)
    print('Checks passed. Maximum leakage (%):',max(x['leakage_pct'] for x in rows))


if __name__=='__main__':
    main()
