"""Generate the engineering comparison and run independent equilibrium checks."""
from pathlib import Path
import csv
import numpy as np
from scipy.constants import e, mu_0 as mu, m_p
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
o=Path(__file__).resolve().parents[1];d=o/'results'
for name in ('Microsoft YaHei','Noto Sans CJK SC','SimHei','SimSun'):
    if name in {f.name for f in font_manager.fontManager.ttflist}:break
plt.rcParams.update({'font.family':name,'axes.unicode_minus':False,'font.size':11,
   'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#8799a1','text.color':'#193c47',
   'axes.labelcolor':'#193c47','axes.titleweight':'bold','lines.linewidth':2})
rows=list(csv.DictReader((d/'equilibria.csv').open()))
assert len(rows)==12
fig,axs=plt.subplots(2,2,figsize=(14,8.7),layout='constrained')
fig2,ax=plt.subplots(2,2,figsize=(13,8),layout='constrained')
fig.suptitle('理想导体圆柱壁内的极向磁通   |   E = 1.50',fontsize=19)
fig2.suptitle('中平面剖面与理想交换稳定性   |   E = 1.50',fontsize=18)
colors=['#a24a29','#378582','#4354a0','#111d38']
summary=[]
for j,row in enumerate(rows[-4:]):
    tag=row['case'];rw=float(row['rw_m'])
    rec=np.load(d/(tag+'.npz'));r=rec['r_m'];z=rec['z_m']
    mid=np.loadtxt(d/(tag+'_mid.csv'),delimiter=',',skiprows=1)
    D=np.loadtxt(d/(tag+'_D.csv'),delimiter=',',skiprows=1)
    psi=rec['psi_Wb_per_rad'];br=rec['Br_T'];bz=rec['Bz_T'];F=rec['F']
    # Independent flux via radial integral and force balance away from the jump.
    from scipy.integrate import cumulative_trapezoid
    phi=-2e3*np.pi*cumulative_trapezoid(r*bz[:,0],r,initial=0).min()
    assert abs(phi-float(row['phi_mWb']))<.01
    assert abs(float(row['phi_mWb'])-float(rows[-8+j]['phi_mWb']))<.005
    assert abs(float(row['D_min'])-float(rows[-8+j]['D_min']))<.005
    assert abs(float(row['rs_m'])-.4)<1e-9 and abs(float(row['zs_m'])-.6)<1e-9
    assert abs(br[-1]).max()<1e-9 and float(row['gs_residual_max'])<2e-5
    def dr(t):return np.gradient(t,r,axis=0)
    def dz(t):return np.gradient(t,z,axis=1)
    J=(dz(br)-dr(bz))/mu
    P=rec['ni_m3']*900*e
    force=np.hypot(J*bz-dr(P),-J*br-dz(P))
    from scipy.ndimage import binary_erosion
    mask=binary_erosion(F>0,iterations=5)
    force_rel=np.linalg.norm(force[mask])/np.linalg.norm((J*np.hypot(bz,br))[mask])
    assert force_rel<.001
    summary.append((tag,phi,force_rel))
    col=colors[j];a=axs.flat[j]
    label=('周期边界' if j==3 else '端面磁通给定')+'   '+f'{rw:.3f} m'
    Z=np.r_[-z[:0:-1],z];flux=np.c_[psi[:,:0:-1],psi]*2e3*np.pi
    a.contourf(Z,r,flux,[-110,-80,-60,-40,-20,0,400],colors=['#bdd9e5','#cfe4eb','#e0edf3','#ebf4f6','#f5fafb','#fcfaf5'])
    a.contour(Z,r,flux,np.arange(-90,0,10),colors='#16628b',linewidths=.9,linestyles='solid')
    a.contour(Z,r,flux,np.arange(20,350,35),colors='#ba8a52',linewidths=.85)
    a.contour(Z,r,flux,[0],colors='#c94623',linewidths=1.8)
    a.plot([-.6,.6],[0,0],'o',ms=4,color='#c94623',clip_on=False)
    a.plot(0,float(row['RO_m']),'o',ms=4,color='#142a45')
    a.plot([Z[0],Z[-1]],[rw]*2,color='#253d43',lw=3)
    a.set(aspect='equal',xlim=(-.83,.83),ylim=(0,.60),xlabel='轴向位置 z (m)',ylabel='半径 r (m)')
    a.set_title(f'{label}     捕获磁通 {float(row["phi_mWb"]):.2f} mWb',fontsize=12)
    for k,xv,yv in [(0,r,mid[:,2]),(1,r,mid[:,3]/1e21),(2,r,mid[:,4]),(3,D[:,0],D[:,-1])]:
        ax.flat[k].plot(xv,yv,color=col,label=label,ls='--' if j==3 else '-',lw=1.85)
for k,ylabel in enumerate(['轴向磁场 (T)','离子密度 ($10^{21}$ / m³)','环向电流密度 (MA/m²)','交换判据 D(u)']):
    p=ax.flat[k];p.set(ylabel=ylabel,xlabel='半径 r (m)' if k<3 else '归一化磁通 u')
    p.grid(alpha=.17)
    if k<3:p.axvline(.40,lw=1,ls=':',color='grey')
    else:p.axhline(0,lw=1,color='#b5350e')
ax[0,1].legend(frameon=False,fontsize=9)
fig.savefig(o/'fig/flux.png',dpi=180);fig2.savefig(o/'fig/profiles.png',dpi=180)
with (d/'validation.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['case','integrated_flux_mWb','interior_force_L2_relative']);w.writerows(summary)
print(summary)
# V5 conservative density floor, common bound across all four designs.
budget=[]
for nx,ny,nz,sub in [(128,128,160,8),(128,128,160,10),(160,160,160,10)]:
    cells=nx*ny*nz; dt=.5e-9;dx=.01;nf=1e20
    bc=float(rows[-1]['Bmax_T']);bound=1.65*bc if sub==8 else 1.65*max(float(row['Bmax_T']) for row in rows[-4:])
    hall=3*dt*bound/(mu*e*nf*dx**2*sub)
    assert hall<=.12
    budget.append([nx,ny,nz,sub,dt*1e9/sub,bound,hall,dt*e*bound/m_p,dt*6*np.sqrt(750*e/m_p)/dx,
        cells*64,cells*5*72,4190/60*cells/160**3*sub/8])
with (d/'budget.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow('nx ny nz sub dtB_ns Bbound_T hall gyro crossing particle_upper bytes5 base_minutes_scaled'.split());w.writerows(budget)
print(budget)
# Angular fourth harmonic of the distance to a perfectly square wall (geometry only).
t=(np.arange(65536)+.5)*2*np.pi/65536
radius=1/np.maximum(abs(np.cos(t)),abs(np.sin(t)))
print('square r4/mean',2*(radius*np.cos(4*t)).mean()/radius.mean())
