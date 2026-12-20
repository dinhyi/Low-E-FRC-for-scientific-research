"""Read the actual staircase masks at step 0. Use identical field grid for all frames."""
import sys,numpy as np,csv
from pathlib import Path
root,job=map(Path,sys.argv[1:3]);gate=sys.argv[3]=='gate'
sys.path.insert(0,str(root/'v1'))
from plotfile import read_plot
q=1.602176634e-19
shape=(128,128,160)
reg=np.zeros(shape,bool);seen=np.zeros(shape,bool)
for p in Path.cwd().glob('native_0_*.bin'):
    with p.open('rb') as f:
        hdr=np.fromfile(f,'<i4',6)
        a,b,c=hdr[3:];n=a*b*c
        sl=tuple(slice(i,i+j) for i,j in zip(hdr,hdr[3:]))
        f.seek(24+6*8*n+2*4*n)
        reg[sl]=np.fromfile(f,'<i4',n).reshape(c,b,a).T>0
        seen[sl]=True
assert seen.all() and (reg==reg[:,:,:1]).all()
np.savetxt(job/'active.csv',reg[:,:,0].astype(int),fmt='%d',delimiter=',')
print('complete cells',reg.sum()); assert abs(int(reg.sum())-1030400)<3000
x=(np.arange(128)-63.5)*.01
r=np.broadcast_to(np.hypot(x[:,None],x[None,:])[:,:,None],shape)
geom=r<.460
near=reg&(r>.440)
cut=geom&~reg
rows=[]
for p in sorted(Path('fields' if gate else 'monitor').glob('step*')):
    step,t,axes,g=read_plot(p,['rho','Ex','Ey','Ez'])
    n=g['rho']/q
    E=np.sqrt(sum(g[i]**2 for i in ('Ex','Ey','Ez')))
    idx=np.unravel_index((E*reg).argmax(),shape)
    row=dict(step=step,ns=t*1e9,r_peak=r[idx],z_peak=axes[2][idx[2]])
    for key,mask in [('fluid',reg),('wall',near),('cut',cut),('inner',reg&(r<.44))]:
        nv=n[mask];ev=E[mask]
        row.update({key+'_nmin':nv.min(),key+'_under':int((nv<1.e20).sum()),key+'_E':ev.max(),key+'_Erms':np.sqrt(np.mean(ev**2)),key+'_nmean':nv.mean()})
    rows.append(row)
    with (job/'wall.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
print(len(rows),rows[-1])

if gate:
 with (job/'density.csv').open('w',newline='') as f:
    wr=csv.writer(f);wr.writerow(['step','minimum','under','cut_min','cut_under','wall_min'])
    for frame in sorted(Path('density').glob('step*')):
        k,t,axes,a=read_plot(frame,['rho']);n=a['rho']/q
        wr.writerow([k,n[reg].min(),np.sum(n[reg]<1e20),n[cut].min(),np.sum(n[cut]<1e20),n[near].min()])
