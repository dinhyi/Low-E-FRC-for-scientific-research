"""Rebuild all graphics from the three sets of archived tables."""
from reduce import *
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
out=E/"fig"
out.mkdir(exist_ok=True)
ink='#183343'
bg='#fbfaf6'
plt.rcParams.update({'font.sans-serif':['Microsoft YaHei','Noto Sans CJK SC','DejaVu Sans'],
    'axes.unicode_minus':False,'font.size':11,'text.color':ink,'axes.labelcolor':ink,
    'axes.facecolor':bg,'figure.facecolor':bg,'axes.spines.top':False,'axes.spines.right':False,
    'axes.edgecolor':'#98aab0','xtick.color':ink,'ytick.color':ink,'legend.frameon':False})
series=[('z','03  Hill · z 轴','#286092','o-'),('body','04  Hill · 体对角线','#918075','^--'),
        ('smooth','05  平滑平衡 · z 轴','#be4624','s-')]
def frame(title,subtitle,cols=2):
    fig,ax=plt.subplots(2,cols,figsize=(14,8))
    fig.subplots_adjust(left=.077,right=.97,bottom=.1,top=.79,hspace=.43,wspace=.23)
    fig.text(.045,.932,title,fontsize=20,weight='bold')
    fig.text(.045,.88,subtitle,fontsize=11,color='#49636b')
    for a in ax.flat:
        a.set_axisbelow(True)
        a.grid(axis='y',color='#d8dfdd',lw=.7)
        a.set_xlim(-.04,4.06)
        a.set_xticks([0,.8,1.6,2.4,3.2,4])
    for a in ax[-1]:a.set_xlabel("时间（μs）")
    return fig,ax
def save(fig,name,ncol=3):
    fig.legend(*fig.axes[0].get_legend_handles_labels(),ncol=ncol,loc='upper right',bbox_to_anchor=(.97,.938))
    fig.savefig(out/(name+'.png'),dpi=165)
    plt.close(fig)

m=pd.read_csv(D/'spectrum.csv')
h=pd.read_csv(D/'history.csv')
fig,ax=frame("三种平衡条件下的方位模演化","核心球半径 0.40 m，采用 5 cm 高斯平滑与三次插值。纵轴为各阶变化量与初态均方根之比（%）。五帧之间的连线只作引导。",3)
for i,(signal,label) in enumerate([('B','磁场'),('N','密度')]):
    limit=m[m.field==signal][[f'n{k}' for k in range(1,7)]].max().max()*1.11
    for j,(tag,title,_,_) in enumerate(series):
        g=m[(m.field==signal)&(m.axis==tag)]
        a=ax[i,j]
        a.set_title(title+'   /   '+label,loc='left')
        a.set_ylim(-limit*.015,limit)
        for n,c in enumerate(['#987f67','#549789','#c88112','#15558c','#b05372','#7359b1'],1):
            a.plot(g.time_ns/1000,g[f'n{n}'],'o-',color=c,lw=2.4 if n in (3,4) else 1.15,ms=4,label=f'n={n}')
save(fig,'spectrum',6)
fig,ax=frame('磁通、磁场与单圈返回','磁通在各自的中平面计算。磁力线用未平滑的三维磁场追踪，同一磁通比例每层取 16 个起点。虚线标出 58 个起点和 10 mm。')
for a,title in zip(ax.flat,['反向磁通降幅（%）','核心平滑磁场总变化（%）','双向均返回 10 mm 内的起点数（共 64 个）','两向较大偏移的第 90 百分位（mm）']):
    a.set_title(title,loc='left')
for tag,label,c,fmt in series:
    g=h[h.axis==tag]
    for a,y in zip(ax.flat,[g.loss_pct,m[(m.axis==tag)&(m.field=='B')].total_pct,g.both_10mm,g.p90_mm]):
        a.plot(g.time_ns/1000,y,fmt,color=c,label=label,lw=2,ms=5)
ax[1,0].axhline(58,ls=':',color='#799090')
ax[1,1].axhline(10,ls=':',color='#799090')
save(fig,'topology')
fig,ax=frame('场极值与质子动能','场极值每步记录。动能每 20 ns 采样。右下图为局部轴向波长不超过 4 cm 的横向磁场变化，体对角线的重采样会影响短波。')
for a,title in zip(ax.flat,['最大电场（MV/m）','最大磁场（T）','质子动能变化（%）','外围短波磁场均方根（mT）']):
    a.set_title(title,loc='left')
for (tag,label,c,fmt),path in zip(series,[A,H,D]):
    v=pd.concat([pd.read_csv(path/f'extrema_{n}.csv') for n in [0,4001]])
    u=pd.read_csv(path/'energy.csv')
    g=h[h.axis==tag]
    for a,y in zip(ax[0],[v.E/1e6,v.B]):
        a.plot(v.time_s*1e6,y,color=c,lw=.65,alpha=.85,label=label)
    ax[1,0].plot(u.time_s*1e6,100*(u.kinetic_J/u.kinetic_J.iloc[0]-1),color=c,lw=1.7)
    ax[1,1].plot(g.time_ns/1000,g.short_mT,fmt,color=c,lw=2,ms=5)
save(fig,'stability')
