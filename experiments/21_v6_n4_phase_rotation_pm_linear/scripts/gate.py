from pathlib import Path
import numpy as np,sys,os,json
E=Path(__file__).resolve().parents[1]
ref=E.parent/'03_v5_tsc_4us'
sys.path.insert(0,str(ref/'scripts'))
import tsc
init=Path(os.environ['LOW_E_FRC_INIT'])
va=.4/1.135275293147e-6
case=int(sys.argv[2])
eps=[0,.002,.002,.002,.002,.001,.001][case]
pol=-1 if case in (2,4,6) else 1
angle=22.5 if case in (3,4) else 0
def sites(i):
    ix=(i//4,i//2%2,i%2)
    x,y,z=np.ix_(*[(np.arange(160)+.5)*.005-.8+.8*j for j in ix])
    w=np.memmap(init/('block_%d%d%d.bin'%ix),mode='r',dtype='<f8',offset=9*80**3*8,shape=(80,80,80,8,13))[...,0]
    w=w.reshape(80,80,80,2,2,2).transpose(0,3,1,4,2,5).reshape((160,)*3)
    a=(x*x+y*y)/.16
    u=4*a*(1-a-z*z/.16)
    f=np.maximum(u,0)**3*a**1.5
    b=f+3*np.maximum(u,0)**2*a**1.5*(2*u-8*a*a)/4
    ph=np.arctan2(y,x)
    h=4*(ph-np.deg2rad(angle))
    v=(f*np.cos(h)-1j*b*np.sin(h))*np.exp(1j*ph)
    return ix,w,u,v
def scale():
    m=k=0
    for i in range(8):
        _,w,u,v=sites(i)
        m+=w[u>0].sum()
        k+=(w*abs(v)**2).sum()
    return va*np.sqrt(m/k)
def start():
    s=scale()
    steps=int(sys.argv[3])
    text=(ref/'runs/job-1449658/inputs').read_text().replace('max_step = 8000',f'max_step = {steps}').replace('0:0:1,3200:8000:1600','0:4800:800').replace(' T_proton divB','').replace('diags_names = snapshots','diags_names = snapshots mid')
    text+=f"""
mid.diag_type = Full
mid.format = plotfile
mid.file_prefix = mid/step
mid.write_species = 0
mid.diag_lo = -0.50 -0.50 -0.01
mid.diag_hi = 0.50 0.50 0.01
mid.intervals = 0:4800:100
mid.fields_to_plot = Bx By Bz rho
phase21.epsilon = {eps}
phase21.angle = {angle}
phase21.scale = {s}
phase21.polarity = {pol}
"""
    assert 'algo.particle_shape = 2' in text and 'mid.diag_type' in text
    Path('inputs').write_text(text)
def audit():
    fields=['rho','Bx','By','Bz']
    a=tsc.read_plot('fields/step000000',fields)[3]
    b=tsc.read_plot(ref/'runs/job-1449658/fields/step000000',fields)[3]
    diff={k:float(np.max(abs(a[k]-b[k]))/np.max(abs(b[k]))) for k in fields}
    axes,mid=tsc.read_plot('mid/step000000',fields)[2:]
    shape=list(mid['rho'].shape)
    print(diff,shape,flush=True)
    assert shape==[100,100,2] and max(diff.values())<1e-12
    for k in fields:np.testing.assert_allclose(mid[k],a[k][30:130,30:130,79:81],rtol=1e-11,atol=1e-12)
    cnt=np.loadtxt('diags/reducedfiles/count.txt',ndmin=2)
    err=max(abs(cnt[:,4]/1.03979328827546e21-1))
    assert err<1e-12 and (cnt[:,2:4]==262144000).all()
    assert 'finalized' in Path('warpx.log').read_text(errors='replace')
    j=np.empty((320,)*3,complex)
    K=M=V=T=0
    s=float(Path('inputs').read_text().split('phase21.scale = ')[1].splitlines()[0])
    for i in range(8):
        ix,w,u,v=sites(i)
        q=np.fromfile('pair'+str(i)).reshape(80,80,80,2,2,2,5).transpose(0,3,1,4,2,5,6).reshape(-1,160,160,5)
        m=q[...,0]+1j*q[...,1]
        V=max(V,np.max(abs(m-v*s*eps*pol)),np.max(abs(q[...,2])))
        T=max(T,np.max(abs(q[...,3]/q[...,4]-1)))
        K+=(w*abs(m)**2).sum()
        M+=w[u>0].sum()
        j[tuple(slice(k*160,(k+1)*160) for k in ix)]=w*m
    x,y=np.ogrid[-80:80,-80:80];ph=np.arctan2(y,x)
    J=tsc.deposit(j.real)+1j*tsc.deposit(j.imag)
    coeff=np.sum((J.sum(2)*np.exp(-1j*ph)).real*np.exp(-4j*ph))
    phase=np.angle(coeff*pol*np.exp(4j*np.deg2rad(angle)),deg=True)/4 if eps else 0
    rms=np.sqrt(K/M)
    result=dict(case=case,eps=eps,shape=shape,errors=diff,weight_error=err,phase_error=phase,rms=rms,velocity_error=V,temp_error=T,K=K,scale=s)
    print(result,flush=True)
    assert abs(phase)<.5 and T<1e-10 and V<1e-6 and abs(rms-eps*va)<max(.001*eps*va,1e-8)
    Path('audit.json').write_text(json.dumps(result,indent=2))
if __name__=='__main__':dict(start=start,audit=audit)[sys.argv[1]]()
