"""Render the paired FRC-frame experiment. Uses only CSV files."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from reduce import E,D,A,merged
out=E/"fig"
out.mkdir(exist_ok=True)
ink='#16333e'
bg='#fbfaf5'
blue='#22668b'
red='#bd512a'
colors=['#8e9ba0','#598579','#cd5526','#155d8c','#a58e58','#84589c']
plt.rcParams.update({'font.sans-serif':['Microsoft YaHei','Noto Sans CJK SC','DejaVu Sans'],
    'axes.unicode_minus':False,'font.size':11,'text.color':ink,'axes.labelcolor':ink,
    'axes.facecolor':bg,'figure.facecolor':bg,'axes.spines.top':False,'axes.spines.right':False,
    'axes.edgecolor':'#98aab0','xtick.color':ink,'ytick.color':ink,'legend.frameon':False})
labels=('实验 03   ·   z 轴','实验 04   ·   体对角线')
def canvas(title,sub,n=2):
    fig,ax=plt.subplots(n,2,figsize=(13,3.25*n+1.8))
    fig.subplots_adjust(left=.08,right=.97,bottom=.11,top=.82,hspace=.46,wspace=.21)
    fig.text(.045,.935,title,fontsize=20,weight="bold")
    fig.text(.045,.878,sub,fontsize=11,color='#49636b')
    for a in ax.flat:
        a.grid(axis='y',color='#d8dfdd',lw=.7)
        a.set_axisbelow(True)
        a.set_xlim(-.04,4.08)
        a.set_xticks([0, .8, 1.6, 2.4, 3.2, 4])
    for a in ax[-1]:a.set_xlabel("时间（μs）")
    return fig,ax
def save(fig,name):
    fig.savefig(out/(name+'.png'),dpi=170)
    plt.close(fig)

m=pd.read_csv(D/"spectrum.csv")
fig,ax=canvas("平衡轴转向后，哪一阶扰动增长最快？","各阶幅值为相对初态的变化，占初始场均方根的百分比。仅连接实测帧，0 至 1.6 μs 之间没有中间场快照。")
for i,(field,desc) in enumerate([('B','磁场'),('N','密度')]):
    ymax=0
    for j,tag in enumerate(('z','body')):
        g=m[(m.axis==tag)&(m.field==field)]
        a=ax[i,j]
        a.set_title(labels[j]+"  /  "+desc,loc="left",fontsize=13)
        for k,c in enumerate(colors,1):
            v=g[f'n{k}']
            ymax=max(ymax,v.max())
            a.plot(g.time_ns/1000,v,'o-',color=c,label=f'n={k}',ms=4,lw=2.4 if k in (3,4) else 1.35)
        a.set_ylabel('幅值（%）')
    for a in ax[i]:a.set_ylim(-.015*ymax,ymax*1.2)
ax[0,0].legend(ncol=3,loc='upper left',columnspacing=1)
save(fig,'modes')

fig,ax=canvas("两种朝向下的平衡与磁力线返回","上排用 5 cm 高斯平滑后的核心磁场和未平滑的中平面磁通。下排直接追踪三维磁力线，要求正反方向均满足距离限制。")
g=merged('diagnostics')
r=merged('returns')
for j,(tag,c) in enumerate([('z',blue),('body',red)]):
    u=m[(m.axis==tag)&(m.field=='B')]
    v=g[g.axis==tag]
    w=r[r.axis==tag]
    for a,series in zip(ax.flat,(u.total_pct,v.loss_pct,w.both_10mm,w.p90_mm)):
        a.plot(u.time_ns/1000,series,'o-' if j==0 else 's--',color=c,label=labels[j],lw=2,ms=5)
for a,name in zip(ax.flat,("核心磁场总变化（%）","反向磁通降幅（%）","两向均返回 10 mm 内的起点数（共 64 个）","较差方向返回距离的第 90 百分位（mm）")):
    a.set_title(name,loc='left',fontsize=13)
ax[1,0].axhline(58,color='#83949a',ls=':')
ax[1,1].axhline(10,color='#83949a',ls=':')
ax[0,0].legend()
save(fig,"equilibrium")

fig,ax=canvas("数值稳定性与质子动能","每步记录全域电场、磁场极值，每 10 ns 记录密度下界，每 20 ns 记录质子动能。动能变化不等同于总能量误差。")
for j,(path,c) in enumerate([(A,blue),(D,red)]):
    ex=pd.concat([pd.read_csv(path/f'extrema_{s}.csv') for s in (0,4001)])
    rho=pd.read_csv(path/'rho_bounds.csv')
    energy=pd.read_csv(path/'energy.csv')
    for a,x,y in zip(ax.flat,(ex,ex,rho,energy),(ex.E/1.e6,ex.B,rho.rho_min/16.02176634,100*(energy.kinetic_J/energy.kinetic_J.iloc[0]-1))):
        a.plot(x.time_s*1.e6,y,color=c,label=labels[j],lw=.8 if len(x)>800 else 1.5,alpha=.85)
for a,name in zip(ax.flat,("电场峰值（MV/m）","磁场峰值（T）","最低数密度（$10^{20}$ $\\mathrm{m}^{-3}$）","质子动能变化（%）")):
    a.set_title(name,loc='left',fontsize=13)
ax[0,0].axhline(.5,color='#83949a',ls=':')
ax[1,0].axhline(1,color='#83949a',ls=':')
ax[0,0].legend()
save(fig,'stability')
