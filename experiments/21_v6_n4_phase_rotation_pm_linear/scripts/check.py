"""Local acceptance and response tables. Input directories results/C1...C6."""
import csv,json,numpy as np
from pathlib import Path
E=Path(__file__).resolve().parents[1]
R=E/'results'
def table(name,rows):
    with (R/name).open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
def compare(a,b):
    x,y=np.linalg.norm(a),np.linalg.norm(b)
    if min(x,y)==0:return np.nan,np.nan,np.nan
    z=np.vdot(a,b)/(x*y)
    return abs(z),(-np.angle(z,deg=True)/4)%90,np.linalg.norm(a-1j*b)/x
def fit(t,a):
    y=np.log(a)
    g,b=np.polyfit(t,y,1)
    return float(g),float(1-np.sum((y-g*t-b)**2)/np.sum((y-y.mean())**2)),float(y[-1]-y[0])
def main():
    N=6 if (R/'C6/modes.npz').exists() else 4
    packs=[]
    for i in range(1,N+1):
        p=R/f'C{i}'
        a=json.loads((p/'audit.json').read_text())
        assert a['case']==i and max(a['errors'].values())<1e-12 and abs(a['phase_error'])<.5
        assert abs(a['rms']/(a['eps']*.4/1.135275293147e-6)-1)<.001
        packs.append(np.load(p/'modes.npz'))
    rows=[];checks={}
    for key in ['mid0','fields0','fields25','fields50']:
        r,z=packs[0]['r'],packs[0][key.rstrip('0123456789')+'_z']
        weight=np.sqrt(r*(r*r+z[:,None]**2<=.16))
        for field,sel in [('B',slice(1,4)),('rho',slice(0,1))]:
            a=np.stack([p[key][:,sel].astype(complex) for p in packs])
            a=(a-a[:,:1])*weight[None,None,None,:,:,None]
            d=(a[::2]-a[1::2])/2
            t=np.linspace(0,2.4,a.shape[1])
            out=[]
            for j,time in enumerate(t):
                c,s=d[:2,j,...,3]
                ov,ang,err=compare(c,s)
                norm=np.linalg.norm
                noise=np.sqrt(np.mean([norm(d[i,j,...,n-1])**2 for i in [0,1] for n in [3,5,6,7]]))
                row=dict(channel=key,field=field,time_us=time,overlap=ov,angle_deg=ang,rotation_error=err,
                         snr=min(norm(c),norm(s))/max(noise,1e-99))
                for k,v in enumerate(a[:,j,...,3]):
                    row[f'C{k+1}']=norm(v)
                for k,v in enumerate(d[:,j,...,3]):
                    row[['RC','RS','Rhalf'][k]]=norm(v)/(.002 if k<2 else .001)
                if N==6:row['half_error']=norm(2*d[2,j,...,3]-c)/max(norm(c),1e-99)
                rows.append(row);out.append(row)
            if field=='B':
                part=[x for x in out if x['time_us']>=.39999]
                fc,fs=[fit(np.array([x['time_us'] for x in part]),[x[k] for x in part]) for k in ['RC','RS']]
                checks[key]=dict(C=fc,S=fs,phase=all(abs(x['angle_deg']-22.5)<=3 and x['overlap']>=.95 for x in part),
                    signal=all(x['snr']>=10 for x in part),growth=min(fc[2],fs[2])>=2 and min(fc[1],fs[1])>=.98 and abs(fc[0]-fs[0])<=.1*max(fc[0],fs[0]),
                    half=all(x['half_error']<=.1 for x in part) if N==6 else None)
    table('response.csv',rows)
    (R/'criteria.json').write_text(json.dumps(checks,indent=2))
    from analysis21 import audit
    audit(table,compare,fit,checks)
if __name__=='__main__':main()
