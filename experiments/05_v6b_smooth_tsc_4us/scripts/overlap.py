"""Complex Fourier shape overlap. Complements amplitude ratios, with no fitted eigenmode."""
from analysis import *
def measure(run,tag,out):
    R=basis("z")
    cut=region(160)
    rows=[]
    last={}
    for ns in (0,1600,2400,3200,4000):
        a,f=raw_frame(TRIAL,ns,run,NAMES[:4])
        dat=np.stack([f[k][(cut,)*3] for k in NAMES[:4]])
        if ns==0:
            sp=Cubic(a[cut],rotation=R)
            start=dat
            continue
        val=smooth(dat-start,sp.d,50)
        for label,y in [('B',sp.magnetic(val[:3])),('N',sp.scalar(val[3])[None,...])]:
            c=np.fft.rfft(y,axis=-1,norm='forward')
            w=sp.weights[None,...]
            power=np.sum(w[...,None]*abs(c)**2,axis=(0,1,2))
            power[1:-1]*=2
            for m in (3,4):
                u=c[...,m]
                norm=np.sqrt(np.sum(w*abs(u)**2))
                v=u/norm
                previous=last.get((m,label))
                proj=None if previous is None else np.sum(w*previous.conj()*v)
                last[(m,label)]=v
                rows.append(dict(axis=tag,time_ns=ns,field=label,n=m,
                    mode_power_pct=100*power[m]/power[1:].sum(),
                    multiples_power_pct=100*power[m::m].sum()/power[1:].sum(),
                    real_overlap=proj.real if proj is not None else None,
                    overlap=abs(proj) if proj is not None else None,
                    phase_shift_deg=-np.angle(proj,deg=True)/m if proj is not None else None))
    write(out,tag+'_overlap.csv',rows)

if __name__=='__main__':
    measure(Path(sys.argv[3]),sys.argv[1],Path(sys.argv[2]))
