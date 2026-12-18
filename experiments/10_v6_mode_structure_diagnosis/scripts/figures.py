"""Reproducible Chinese plots; phases are complex harmonic phases, not azimuths."""
from geometry10 import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
F=E/'fig';F.mkdir(exist_ok=True)
fonts={f.name for f in font_manager.fontManager.ttflist}
bg='#faf9f5';ink='#152f44'
mpl.rcParams.update({'font.family':next(f for f in ('Microsoft YaHei','SimHei','Noto Sans CJK SC') if f in fonts),
 'axes.unicode_minus':False,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#a3b4b8',
 'font.size':10,'axes.titlesize':12,'axes.titleweight':'bold','axes.titlepad':8,'axes.titlelocation':'left',
 'text.color':ink,'axes.labelcolor':ink,'figure.facecolor':bg,'axes.facecolor':bg,'legend.frameon':False})
items=[('Hill',4),('Smooth',4),('A18',4),('A18',2)]
labels=['Hill   n=4','Smooth   n=4','A18_10   n=4','A18_10   n=2']
colors=['#3b6689','#b65b2a','#00846f','#8d4a8b']
p=pd.read_csv(D/'peaks.csv')
fits=pd.read_csv(D/'fit_means.csv')
def save(fig,name):
    fig.savefig(F/(name+'.png'),dpi=170)
    plt.close(fig)
def maps(tag,n,t):
    m,ro,u,dm,frame=eq(tag)
    with np.load(D/(tag+'.npz')) as a:
        func=components(a[f'n{n}_t{t}_w50'].astype(complex),a['r'],a['z'])
    r,z=np.meshgrid(np.linspace(.005,.435,216),np.linspace(-.43,.43,431))
    U=u(r,z);U[:,0]=0
    raw=func(r,z)
    f,b=project(raw,frame,r,z)
    peak=p[(p.case==tag)&(p.n==n)&(p.sigma==50)&(p.ns==t)].iloc[0]
    fig,axes=plt.subplots(2,5,figsize=(14,10.6))
    fig.subplots_adjust(left=.058,right=.987,bottom=.136,top=.8148,wspace=.25,hspace=.31)
    fig.text(.055,.944,f"{'A18_10' if tag=='A18' else tag}    /    n = {n}    /    {t/1000:.1f} µs",size=20,weight='bold')
    fig.text(.056,.900,'上排为复系数模长，各列独立色标。下排为对应相位，低于该分量峰值 10% 的位置留白。只显示平衡分离面内部。',size=11)
    for col,(field,label,unit) in enumerate([(f['dn']/1e18,'密度','10¹⁸ / m³'),(f['Bpsi']*1e3,'法向磁场','mT'),(f['Bpar']*1e3,'平行磁场','mT'),(f['Bphi']*1e3,'环向磁场','mT'),(f['vpsi']/1000,'法向漂移','km/s')]):
        valid=(U>0)&np.isfinite(field)
        if col in (1,2,4):valid&=b>=.02
        mx=np.max(abs(field[valid]))
        for i in [0,1]:
            ax=axes[i,col]
            fill=np.where(valid,abs(field),np.nan) if not i else np.where(valid&(abs(field)>.1*mx),np.angle(field,deg=True),np.nan)
            im=ax.pcolormesh(r,z,fill,cmap='viridis' if not i else 'twilight_shifted',shading='auto',rasterized=True,vmin=0 if not i else -180,vmax=mx if not i else 180)
            ax.contour(r,z,U,levels=[1e-6],colors='#445668',linewidths=1)
            ax.contour(r,z,U,levels=[dm],colors='#ff8354',linewidths=1.45,linestyles='--')
            ax.plot(ro,0,'o',ms=5,mec='black',mfc='white')
            ax.plot(peak.B_r,peak.B_z,marker='*',ms=10,mec='black',mfc='#ffdf50',mew=.65)
            ax.set_aspect('equal');ax.set_xticks([0,.2,.4]);ax.set_yticks(np.arange(-.4,.41,.2))
            ax.set_xlim(0,.435)
            if not col:ax.set_ylabel('z (m)')
            else:ax.tick_params(labelleft=False)
            if i:ax.set_xlabel('r (m)')
            else:
                ax.set_title(label+'  ('+unit+')',fontsize=10)
                cb=fig.colorbar(im,cax=ax.inset_axes([0,-.125,1,.035]),orientation='horizontal',ticks=[0,mx/2,mx],format='%.2g')
                cb.ax.tick_params(labelsize=9)
    fig.colorbar(im,cax=fig.add_axes([.31,.070,.38,.014]),orientation='horizontal',ticks=[-180,-90,0,90,180],format='%d°')
    fig.text(.055,.021,'深色边界为初始分离面，橙色虚线为 D 最小磁面，白点为磁零环，星号为总磁扰动峰值。50 mm 平滑，法向指向 ψ 增大方向。')
    save(fig,f'{tag}_n{n}_{t}')
def legs():
    fig,axes=plt.subplots(4,3,figsize=(13,11))
    fig.subplots_adjust(left=.08,right=.97,bottom=.103,top=.84,wspace=.25,hspace=.43)
    fig.text(.065,.939,'沿初始闭合磁力线的变化    /    4 µs',fontsize=19,weight='bold')
    fig.text(.065,.899,'各分量以自身外腿相位为零，用全圈最大模长归一化。实线为实部，虚线为虚部。0° 和 360° 为外腿，180° 为内腿。')
    fig.legend(handles=[Line2D([0],[0],color=c,lw=2,label=f'u = {v}') for c,v in zip(colors,[.2,.4,.6,.8])],ncol=4,bbox_to_anchor=(.97,.892))
    a=np.load(D/'contours.npz')
    for i,(tag,n) in enumerate(items):
        v=a[f'{tag}_n{n}_t4000_w50']
        for j,(key,name) in enumerate(zip(['dn','X','Bpar'],['密度扰动','磁通坐标变化率  r Eφ','平行磁扰动'])):
            ax=axes[i,j];ax.set_title(labels[i]+'    '+name,fontsize=11)
            arr=v[:4,list(a['keys']).index(key)]
            for q,c in zip(arr,colors):
                q=np.r_[q,q[0]]*np.exp(-1j*np.angle(q[0]))/max(abs(q))
                ax.plot(np.linspace(0,360,len(q)),q.real,c=c,lw=1.6)
                ax.plot(np.linspace(0,360,len(q)),q.imag,c=c,lw=1,alpha=.7,ls='--')
            ax.set(xlim=(0,360),ylim=(-1.07,1.07),xticks=[0,90,180,270,360],yticks=[-1,0,1])
            ax.grid(alpha=.26);ax.axvline(180,c=ink,lw=.8)
            if i==3:ax.set_xlabel('极向角 (度)')
    fig.text(.065,.027,'极向角绕磁零环逆时针增加。归一化只用于比较同一分量的沿场结构，不能据此比较不同磁面的绝对振幅。')
    save(fig,'poloidal')
def summary():
    fig,axs=plt.subplots(2,2,figsize=(12.5,8.2))
    fig.subplots_adjust(left=.085,right=.965,bottom=.124,top=.803,hspace=.44,wspace=.22)
    fig.text(.068,.927,'内外腿运动与磁扰动的空间分布',weight='bold',size=19)
    fig.legend(handles=[Line2D([0],[0],color=c,lw=2,marker='o',label=x) for c,x in zip(colors,labels)],loc='upper left',bbox_to_anchor=(.058,.90),ncol=4)
    for ax,(d,key,name) in zip(axs.flat,[(p,'fpsi','法向磁扰动能量占比'),(p,'B_u','总磁扰动峰值所在磁面 u'),(fits,'X_constant','沿场常数拟合'),(fits,'X_radial','整体径向位移拟合')]):
        ax.set_title(name)
        for (tag,n),c in zip(items,colors):
            v=d[(d.case==tag)&(d.n==n)&(d.sigma==50)]
            ax.plot(v.ns/1000,v[key],c=c,lw=2,marker='o',mfc=bg,mew=2)
        ax.set(ylim=(-.02,1.05),xticks=[2.4,3.2,4.],xlabel='时间 (µs)')
        ax.grid(alpha=.24)
    fig.text(.067,.026,'下排为磁通坐标变化率与单一空间形状的归一化内积模平方，四个磁面等权平均。两种拟合独立计算，分数不相加。')
    save(fig,'overview')
if __name__=='__main__':
    summary();legs()
    for tag,n in items:
        for t in ([2400,3200,4000] if n==4 else [3200,4000]):maps(tag,n,t)
