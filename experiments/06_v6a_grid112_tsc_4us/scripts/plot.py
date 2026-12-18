"""Regenerate the three figures from local small tables and complex coefficients."""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from reduce import D,E,coordinates

F=E/'fig'
F.mkdir(exist_ok=True)
fonts={f.name for f in font_manager.fontManager.ttflist}
font=next((x for x in ['Microsoft YaHei','Noto Sans CJK SC','SimHei'] if x in fonts),'sans-serif')
ink='#173547'
colors={112:'#bc481b',160:'#006b83'}
bg='#fcfbf7'
plt.rcParams.update({'font.family':font,'font.size':11,'text.color':ink,'axes.labelcolor':ink,
    'axes.titlelocation':'left','axes.titlepad':12,'axes.titleweight':'bold','axes.spines.top':False,
    'axes.spines.right':False,'axes.edgecolor':'#8b9da1','xtick.color':ink,'ytick.color':ink,
    'figure.facecolor':bg,'axes.facecolor':bg,'axes.unicode_minus':False,
    'mathtext.fontset':'dejavusans','legend.frameon':False,'lines.linewidth':2})

def header(fig,title,explain):
    fig.text(.062,.945,title,fontsize=18,weight='bold',va='top')
    fig.text(.063,.865,explain,fontsize=11,color='#496474')

def curve(ax,x,y,n):
    ax.plot(x,y,color=colors[n],marker='o' if n==112 else 's',label=f'{n}³',ms=6)
    ax.grid(axis='y',alpha=.25)
    ax.set_xlabel('时间 (µs)')
    ax.set_xticks(x)

def growth():
    fig,axs=plt.subplots(2,2,figsize=(12,8.1))
    fig.subplots_adjust(left=.09,right=.965,top=.765,bottom=.095,wspace=.22,hspace=.55)
    header(fig,'四阶扰动的幅值与增长速度','上排为相对初态的变化，纵轴用对数刻度。下排按相邻快照计算平均增长率，虚线标出 2.40 至 4.00 µs 的平均值。')
    a=pd.read_csv(D/'amplitudes.csv')
    g=pd.read_csv(D/'growth.csv')
    for j,(field,title) in enumerate([('B','磁场'),('N','密度')]):
        sub=a[a.field==field]
        x=sub.time_ns.values/1000
        ax,bx=axs[:,j]
        ax.set_title(title+'四阶模幅值 (%)')
        bx.set_title(title+'分段增长率 ($\\mathrm{µs}^{-1}$)')
        for n,name in [(112,'coarse_pct'),(160,'fine_pct')]:
            curve(ax,x,sub[name],n)
            col='gamma'+str(n)
            rates=g[g.field==field][col].values
            bx.bar(np.arange(3)+(-.185 if n==112 else .185),rates[:3],width=.34,color=colors[n])
            bx.axhline(rates[3],ls='--',color=colors[n],lw=1.3)
        ax.set_yscale('log')
        ticks=np.array([.25,.5,1,2,4,8,16,32])
        ax.set_yticks(ticks[(ticks>=ax.get_ylim()[0])&(ticks<=ax.get_ylim()[1])])
        ax.yaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter('%g'))
        ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        ax.legend(loc='upper left',ncol=2)
        bx.set_xticks(range(3),[f'{l:g}–{h:g}' for l,h in zip(x,x[1:])])
        bx.set_xlabel('时间段 (µs)')
        bx.grid(axis='y',alpha=.23)
        bx.set_axisbelow(True)
    fig.savefig(F/'growth.png',dpi=165)
    plt.close(fig)


def maps():
    fig,axes=plt.subplots(2,4,figsize=(13,8.5))
    fig.subplots_adjust(left=.065,right=.92,top=.762,bottom=.11,hspace=.42,wspace=.18)
    header(fig,'四阶模主要分布在哪里','每幅图按各自峰值归一化。白点标出峰值，虚线标出球半径 0.35 m。相似度使用复系数及全部分量，允许整体转动。')
    r,z=coordinates()
    overlap=pd.read_csv(D/'overlap.csv')
    for i,(k,field) in enumerate([('B','磁场'),('N','密度')]):
        for j,(ns,n) in enumerate([(2400,112),(2400,160),(4000,112),(4000,160)]):
            ax=axes[i,j]
            with np.load(D/f'c{n}.npz') as f:
                amp=np.linalg.norm(f[k+str(ns)],axis=0)
            peak=np.unravel_index(amp.argmax(),amp.shape)
            im=ax.contourf(r,z,amp/amp.max(),levels=np.linspace(0,1,31),cmap='viridis')
            ax.scatter(r[peak],z[peak],s=32,fc='white',ec=ink)
            th=np.linspace(-np.pi/2,np.pi/2,120)
            ax.plot(.35*np.cos(th),.35*np.sin(th),lw=1,ls='--',color='white')
            ax.plot(.4*np.cos(th),.4*np.sin(th),lw=.75,color=ink)
            ax.set_aspect('equal')
            ax.set_title(f'{field}  {n}³  ·  {ns/1000:.1f} µs',fontsize=11)
            ax.set_xticks([0,.2,.4])
            ax.set_yticks([-.4,-.2,0,.2,.4])
            if j==0:ax.set_ylabel('轴向位置 z (m)')
            if i==1:ax.set_xlabel('半径 r (m)')
            if j%2==0:
                q=overlap.query('field==@k and time112_ns==@ns and time160_ns==@ns').aligned.iloc[0]
                ax.text(1.45,.68,f'相似度\n{q:.3f}',transform=ax.transAxes,ha='center',fontsize=10)
    fig.colorbar(im,cax=fig.add_axes([.93,.19,.012,.49]),ticks=np.arange(6)/5)
    fig.savefig(F/'structure.png',dpi=165)
    plt.close(fig)


def stability():
    fig,axes=plt.subplots(2,2,figsize=(12,8))
    fig.subplots_adjust(left=.09,right=.965,top=.762,bottom=.1,wspace=.22,hspace=.57)
    header(fig,'两档网格的场强、能量与磁力线返回','返回统计采用相同的 64 个起点。正反两向各走一圈后，都回到距起点 10 mm 内才计入。')
    for ax,label in zip(axes.flat,['全域最大电场 (MV/m)','质子总动能变化 (%)','中平面反向磁通降幅 (%)','双向返回的起点数']):
        ax.set_title(label)
    for n,src in [(112,D),(160,E.parent/'03_v5_tsc_4us/results/tsc')]:
        a=pd.read_csv(D/f'{n}_history.csv')
        x=a.time_ns/1000
        curve(axes[1,0],x,a.loss_pct,n)
        curve(axes[1,1],x,a.both_10mm,n)
        e=pd.concat([pd.read_csv(src/f'extrema_{i}.csv') for i in (0,4001)])
        p=pd.read_csv(src/'energy.csv')
        for ax,q,y in [(axes[0,0],e,e.E/1e6),(axes[0,1],p,100*(p.kinetic_J/p.kinetic_J.iloc[0]-1))]:
            ax.plot(q.time_s*1e6,y,color=colors[n],lw=1.1,label=f'{n}³')
            ax.grid(axis='y',alpha=.23)
            ax.set_xlabel('时间 (µs)')
    axes[0,0].legend(ncol=2)
    axes[1,1].set_ylim(0,68)
    axes[1,1].set_yticks([0,16,32,48,64])
    fig.savefig(F/'stability.png',dpi=165)
    plt.close(fig)

if __name__=='__main__':
    growth()
    maps()
    stability()
