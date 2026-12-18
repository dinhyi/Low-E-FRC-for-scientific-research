"""Draw the paired 160³ measurements. Only the saved samples are marked."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt, font_manager
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap

E=Path(__file__).resolve().parents[1]
D=E/'results'
F=E/'fig'
F.mkdir(exist_ok=True)
for family in ("Microsoft YaHei","Noto Sans CJK SC","Source Han Sans SC","SimHei"):
    if family in font_manager.get_font_names():break
else:raise ValueError('Chinese font required')
ink='#163347'; dim='#506570'; bg='#faf9f4'; navy='#205891'; teal='#008177'
cols={'ref':navy,'low':teal}
names={'ref':'实验 03   /   S* = 78.56','low':'实验 07   /   S* = 39.28'}
marks={'ref':'o','low':'D'}
mpl.rcParams.update({'font.family':[family,'DejaVu Sans'],'font.size':11,'figure.facecolor':bg,
    'axes.facecolor':bg,'text.color':ink,'axes.labelcolor':dim,'axes.edgecolor':'#ced7d6',
    'axes.spines.top':False,'axes.spines.right':False,'xtick.color':dim,'ytick.color':dim,
    'axes.unicode_minus':False,'xtick.major.size':0,'ytick.major.size':0})

def title(fig,heading,subtitle):
    fig.text(.063,.958,'F R C     /     静态平衡        +        密度对照                                      03   ×   07      ·      WarpX  26.11      /      160³',color=dim,fontsize=10)
    fig.text(.063,.895,heading,fontsize=21,fontweight='bold')
    fig.text(.063,.851,subtitle,fontsize=11,color=dim)

def evolution():
    m=pd.read_csv(D/'modes.csv')
    h=pd.read_csv(D/'history.csv')
    fig,axes=plt.subplots(2,2,figsize=(12.5,8.6))
    fig.subplots_adjust(left=.098,right=.945,bottom=.121,top=.742,hspace=.62,wspace=.24)
    title(fig,'降低密度后，四阶扰动如何演化？','相同的初始几何、离子与电子温度、粒子数和时间步长。磁场和密度扰动均除以本组初始场的均方根。')
    fig.legend(handles=[Line2D([],[],color=cols[k],marker=marks[k],lw=2.5,label=names[k]) for k in cols],
               ncol=2,loc='center',bbox_to_anchor=(.708,.811),frameon=False,fontsize=11)
    for i,(ax,(label,key,heading)) in enumerate(zip(axes.flat,[
         ('B','n4','磁场四阶扰动  /  %'),('N','n4','密度四阶扰动  /  %'),
         ('B','high3_pct','磁场三阶及以上扰动合计  /  %'),('L','both_10mm','两向均回到起点 10 mm 内  /  共 64 个')])):
        ax.set_title(heading,loc='left',fontsize=13,pad=9)
        vals=[]
        for tag in cols:
            f=m[(m.case==tag)&(m.field==label)] if label!='L' else h[h.case==tag]
            y=f[key].to_numpy(); x=f.time_ns.to_numpy()/1000
            x,y=x[1:],y[1:]
            ax.plot(x,y,lw=2.4,marker=marks[tag],ms=6,c=cols[tag],zorder=3)
            vals.append(y)
        hi=max(np.max(v) for v in vals)
        if label=='L':
            ax.set_ylim(max(0,min(np.min(v) for v in vals)-9),65)
            ax.axhline(58,ls=':',color='#98693e',lw=1.2)
            ax.yaxis.set_major_locator(mpl.ticker.MaxNLocator(nbins=5,integer=True))
        else:ax.set_ylim(0,hi*1.22)
        ax.set_xticks(x);ax.set_xlim(1.52,4.48)
        y0,y1=ax.get_ylim()
        for j,tag in enumerate(cols):
            val=vals[j][-1]
            drift=(1 if (val>vals[1-j][-1] or (val==vals[1-j][-1] and j==0)) else -1)*.053*(y1-y0) if abs(vals[0][-1]-vals[1][-1])<.095*(y1-y0) else 0.
            ax.text(4.07,val+drift,f'{val:.2f}' if label!='L' else str(int(val)),color=cols[tag],va='center',fontsize=11,weight='bold')
        ax.grid(axis='y',lw=.75,c='#dae0df')
        ax.set_xlabel('时间  /  µs')
    fig.text(.064,.028,'球形分析区半径 0.40 m，空间平滑宽度 50 mm。连线仅连接已保存的采样点。右下虚线表示原计划的 58 个起点。',fontsize=10,color=dim)
    fig.savefig(F/'evolution.png',dpi=170);plt.close(fig)

def spatial():
    f=np.load(D/'coefficients.npz',allow_pickle=False)
    ov=pd.read_csv(D/'overlap.csv')
    fig,axes=plt.subplots(2,3,figsize=(12.5,7.0))
    fig.subplots_adjust(left=.104,right=.906,bottom=.165,top=.737,hspace=.44,wspace=.25)
    title(fig,'磁场四阶扰动集中在哪里？','每幅图按本帧最大幅值归一化，只比较位置和形状。下排标出的相似度使用三个分量的复系数，允许一个整体方位角差。')
    cmap=LinearSegmentedColormap.from_list('radial',['#f0f2eb','#a1d3cb','#22988c','#186583','#10284b'])
    z=np.linspace(-.4,.4,65)[:,None]
    r=np.sqrt(np.maximum(.16-z*z,0))*np.linspace(0,1,33)
    for j,t in enumerate([2400,3200,4000]):
        overlap=ov[(ov.field=='B')&(ov.n==4)&(ov.time_ns==t)].overlap.iloc[0]
        for i,tag in enumerate(cols):
            ax=axes[i,j]
            a=f[tag+'_B4'][j+2]
            b=np.sqrt((abs(a)**2).sum(axis=0))
            c=ax.pcolormesh(np.broadcast_to(z,r.shape),r,b/b.max(),vmin=0,vmax=1,cmap=cmap,shading='flat',rasterized=True)
            ax.plot(z[:,0],r[:,-1],lw=.65,c='#738787')
            ax.set_aspect('equal');ax.set_xticks([-.4,-.2,0,.2,.4]);ax.set_yticks([0,.2,.4])
            if not i:ax.set_title(f'{t/1000:.1f} µs',pad=9,fontsize=13)
            if i:ax.set_xlabel(f'z  /  m       相似度 {overlap:.3f}',fontsize=10)
            if not j:ax.set_ylabel('r  /  m')
            if not j:ax.text(-.29,.5,'S* = 78.56' if not i else 'S* = 39.28',transform=ax.transAxes,color=cols[tag],fontsize=11,rotation=90,va='center',ha='center',weight='bold')
    cb=fig.colorbar(c,cax=fig.add_axes([.931,.198,.011,.505]),ticks=[0,.5,1])
    cb.outline.set_visible(False)
    fig.text(.063,.044,'横轴为轴向位置，纵轴为离轴距离。圆弧是固定分析范围。颜色表示各位置的四阶磁场分量幅值。',fontsize=10,color=dim)
    fig.savefig(F/'spatial.png',dpi=170);plt.close(fig)
if __name__=='__main__':evolution();spatial()
