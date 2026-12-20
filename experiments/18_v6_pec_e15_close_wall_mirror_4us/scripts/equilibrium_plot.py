from overview import *
d=base/'results'
a=np.load(base/'scripts/periodic.npz')
f,axs=plt.subplots(1,2,figsize=(14,5.2),layout='constrained')
p,q=axs
z=a['z_m']; r=a['r_m']
zz=np.r_[-z[:0:-1],z]
sym=lambda v:np.concatenate([v[:,:0:-1],v],axis=1)
p.contour(zz,r,sym(a['psi_Wb_per_rad'])*2000*np.pi,levels=np.arange(20,410,30),colors='#ba8b5b',linewidths=.9)
p.contourf(zz,r,sym(a['psi_Wb_per_rad'])*2000*np.pi,levels=np.arange(-100,1,10),cmap='Blues',alpha=.8)
p.contour(zz,r,sym(a['F']),levels=[0],colors=orange,linewidths=2)
p.axhline(r[-1],lw=2,color=teal)
p.set(xlabel='轴向位置 z (m)',ylabel='半径 r (m)',title='近壁平衡   E = 1.5   /   橙色为分离面，绿色为导体壁',ylim=[0,.55],xlim=[-.8,.8])
q.plot(zz,sym(a['Bz_T'])[-1],color=navy,label='壁面轴向磁场')
q.plot(zz,sym(a['Br_T'])[-1]*np.sign(zz),color=teal,label='壁面径向磁场')
q.plot(zz,-.0435343436022*np.cos(np.pi*zz/.8),'--',color=orange,label='调形场在轴线上的轴向分量')
q.axhline(0,c='gray',lw=.5);q.set(xlabel='轴向位置 z (m)',ylabel='磁场 (T)',title='初始磁场与轴向周期调形',xlim=[-.8,.8]);q.legend(frameon=False,loc='center')
f.savefig(base/'fig/equilibrium.png',dpi=160)
