from verify import *
import os
os.environ['MPLCONFIGDIR']=str(out.parent/'private'/'mpl')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
from matplotlib.colors import TwoSlopeNorm
plt.rcParams.update({'font.family':['Microsoft YaHei','DejaVu Sans'],'axes.unicode_minus':False,
 'font.size':11,'axes.titlelocation':'left','axes.spines.top':False,'axes.spines.right':False,
 'text.color':'#193444','axes.labelcolor':'#193444','axes.edgecolor':'#90A8AB','axes.titlepad':9})
fig=out.parent/'fig'
navy,green,orange,gray='#114871','#007F74','#C34A21','#677780'
cols=[navy,orange,'#866895',green]
def savefig(f,name):
    f.savefig(fig/(name+'.png'),dpi=180,facecolor='white',bbox_inches='tight')
    plt.close(f)
F,ax=plt.subplots(2,1,figsize=(12,8.4),layout='constrained')
for ax1,i in zip(ax,[0,3]):
    tag,M,L,b=cases[i]
    r,z,f,bz,br,j,je,g,mag,q=field(M,L,.0025,b)
    Z=np.r_[-z[:0:-1],z]
    def both(arr):return np.c_[arr[:,:0:-1],arr]
    psi=2000*np.pi*r[:,None]**2*both(f)
    im=ax1.pcolormesh(Z,r,both(je),cmap='RdBu_r',vmin=-3.5,vmax=3.5,shading='auto',rasterized=True)
    ax1.contour(Z,r,psi,levels=np.arange(-90,0,15),colors=navy,linewidths=1.2,linestyles='solid')
    ax1.contour(Z,r,psi,levels=[10,40,90,160,250,350,500,700,900],colors='#42535d',linewidths=.65)
    ax1.contour(Z,r,both(q),levels=[1,1.30,1.90],colors=[orange,green,green],linestyles=['-','--','--'],linewidths=[2,1.2,1.2])
    ax1.set(xlim=(-1.21,1.21),ylim=(0,.81),ylabel='半径 r (m)',xlabel='轴向位置 z (m)')
    ax1.set_aspect('equal')
    ax1.vlines([-L,L],0,.8,color='black',lw=1)
    ax1.set_title(('实验 03   |   球形 Hill  ·  E = 1.00' if not i else '实验 19   |   椭球 Hill  ·  E = 1.50')+f'       捕获磁通 {M.phi:.2f} mWb')
    ax1.xaxis.set_major_locator(MultipleLocator(.2))
F.colorbar(im,ax=ax,shrink=.78,label='环向补偿电流密度 (MA/m²)')
F.suptitle('周期盒平衡与补偿电流   /   橙线为分离面，绿虚线为屏蔽层边界',fontsize=16)
savefig(F,'equilibrium')
F,axs=plt.subplots(2,2,figsize=(12.6,7.4),layout='constrained')
for i,(tag,M,L,b) in enumerate(cases[:4]):
    r,z,f,bz,br,j,je,g,mag,q=field(M,L,.00125,b)
    lab=['03 球形','19 半长 1.00 m','19 半长 1.12 m','19 半长 1.20 m'][i]
    for ax1,v in zip(axs[0],[np.max(abs(je),axis=0),g.max(axis=0)]):
        ax1.plot(z,v,color=cols[i],lw=2,label=lab)
    if i in (0,3):
        axs[1,0].plot(r,bz[:,0],color=cols[i],lw=2,label=lab)
        u,G,P,D=criterion(M.E,320)
        axs[1,1].plot(u,D,color=cols[i],lw=[4,2,2,2][i],ls='--' if i else '-',label=lab)
for ax1,label,unit in zip(axs.flat,['各轴向位置的补偿电流峰值','补偿电流梯度峰值','中平面轴向磁场','理想纯交换判据（两条曲线重合）'],['MA/m²','MA/m³','T','D(u)']):
    ax1.set_title(label);ax1.set_ylabel(unit);ax1.grid(alpha=.18);ax1.axhline(0,lw=.7,color=gray)
for ax1 in axs[0]:ax1.set_xlabel('轴向位置 z (m)')
axs[1,0].set_xlabel('半径 r (m)');axs[1,1].set_xlabel('归一化磁通 u  ·  0 为分离面，1 为磁零环')
axs[0,0].legend(fontsize=9,ncol=2,frameon=False,loc='upper left')
axs[1,0].legend(frameon=False,fontsize=9)
F.suptitle('相同盒边远场 0.4816 T 下的屏蔽层对照   /   二维网格 1.25 mm',fontsize=16)
savefig(F,'screen')

