"""Plot equilibrium feasibility, not 3D simulation results."""
from pathlib import Path
import pandas as pd,numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
e=Path(__file__).resolve().parents[1];d=e/'results'
plt.rcParams.update({'font.family':next(i for i in ('Microsoft YaHei','Noto Sans CJK SC','SimHei') if i in {f.name for f in font_manager.fontManager.ttflist}),'axes.unicode_minus':False,'axes.spines.top':False,'axes.spines.right':False,'font.size':11})
navy='#145876';orange='#ba4a20';teal='#008678';ink='#123544'
m=pd.read_csv(d/'matched.csv');z=pd.read_csv(d/'lengths.csv')
f,axs=plt.subplots(1,2,figsize=(13,5),layout='constrained')
f.suptitle('实验 16    /    轴向周期能否让导体壁靠近分离面？',fontsize=17,color=ink)
a,b=axs
a.axhspan(.456,.472,color=teal,alpha=.12)
a.text(3.8,.462,'目标壁半径 0.456–0.472 m',ha='center',color=teal)
a.plot(m.period_m,m.rw_m,'o-',color=navy,ms=5)
a.axhline(.517606,ls=':',lw=1,color='gray')
a.annotate('实验 15    0.5219 m',xy=(1.6,.5219),xytext=(2.4,.532),arrowprops={'arrowstyle':'->','color':navy})
a.text(3.3,.508,'长周期极限约 0.5176 m',color=navy)
a.set(title='固定分离面半径 0.400 m，反求壁半径',ylabel='匹配壁半径 (m)',ylim=(.449,.54))
for mm,col in [(472,navy),(460,orange),(456,teal)]:
 b.plot(z.period_m,z['rs_'+str(mm)],color=col,lw=2,label=f'壁半径 {mm/1000:.3f} m')
b.axhline(.400,color=ink,ls='--')
b.text(4,.4015,'要求 0.400 m',ha='center')
b.set(title='固定壁半径，求实际分离面半径',ylabel='分离面半径 (m)',ylim=(.347,.407))
b.legend(ncols=1,loc='upper left',bbox_to_anchor=(0,.87),frameon=False)
for a in axs:
 a.set(xlabel='轴向周期全长 (m)',xlim=(1.34,6.55),xticks=[1.44,2,3,4,5,6.4]);a.grid(alpha=.16)
f.savefig(e/'fig/matching.png',dpi=175)
f,axs=plt.subplots(1,3,figsize=(15,4.7),layout='constrained')
for a,key,title,limit in zip(axs,['ref15','close160','match320'],['实验 15 复现','指定近壁半径，分离面收缩','固定分离面，延长周期'],[.8,.8,1.6]):
 with np.load(d/(key+'.npz')) as g:
  r=g['r_m'];z=g['z_m'];u=g['psi_Wb_per_rad'];u=u/u.min()
  a.contour(z,r,u,levels=[-2,-1.5,-1,-.75,-.5,-.25],colors='#bda78e',linewidths=.8)
  a.contourf(z,r,u,levels=[0,.2,.4,.6,.8,1.001],cmap='Blues',alpha=.72)
  a.contour(z,r,g['F'],levels=[0],colors=orange,linewidths=2)
  a.axhline(.4,ls=':',color=ink);a.axhline(r[-1],lw=2,color=teal)
  a.set(xlim=(0,.81),ylim=(0,.55),xlabel='轴向 z (m)',ylabel='半径 r (m)',title=title+'\n壁半径 %.4f m，半周期 %.1f m'%(r[-1],limit))
  a.set_aspect('equal')
f.suptitle('中平面至轴向一侧的磁通等值线    /    橙线为分离面，绿线为柱壁，虚线为 0.40 m',fontsize=15,color=ink)
f.savefig(e/'fig/flux.png',dpi=170)
