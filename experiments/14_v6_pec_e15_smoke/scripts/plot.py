from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
o=Path(__file__).resolve().parents[1]
def read(k):return pd.read_csv(o/'results'/(k+'.csv'))
for name in ['Microsoft YaHei','Noto Sans CJK SC','SimHei']:
    if name in {f.name for f in font_manager.fontManager.ttflist}:break
plt.rcParams.update({'font.family':name,'axes.unicode_minus':False,'font.size':11,'axes.spines.top':False,
    'axes.spines.right':False,'axes.edgecolor':'#9aafae','axes.labelcolor':'#193943','text.color':'#193943'})
p=read('profiles');c=read('circle');m=read('modes')
fig,axes=plt.subplots(2,2,figsize=(12.8,8.1),layout='constrained')
for step,color in zip([0,10],['#136589','#b74b21']):
    g=p[p.step==step];h=c[c.step==step]
    label='初始' if step==0 else '5 ns'
    a,b,d,f=axes.flat
    a.plot(g.r_mm,g.nmin/1e20,color=color,label=label,linewidth=2)
    b.plot(g.r_mm,g.Emax/1000,color=color,label=label,linewidth=2)
    d.plot(h.depth_mm,h.Et_Vm/1000,'o-',color=color,label=label)
    f.plot(h.depth_mm,h.dBn_T*1000,'o-',color=color,label=label)
a.axhline(1,color='.4',ls=':',label='密度下限')
for ax in [a,b]:
    ax.set_xlabel('半径 (mm)')
    ax.axvspan(502,521.894,color='#aa8633',alpha=.15)
for ax in [d,f]:ax.set_xlabel('从理想圆柱壁向内的距离 (mm)')
for ax,t in zip(axes.flat,['完整流体格内最低密度 ($10^{20}$ / m³)','完整流体格内最大电场 (kV/m)','圆柱面插值  |Eₜ| 峰值 (kV/m)','圆柱面插值  |ΔBᵣ| 峰值 (mT)']):
    ax.set_title(t.replace('Eₜ','$E_t$').replace('ΔBᵣ',r'$\Delta B_r$'),loc='left',fontsize=13)
    ax.grid(alpha=.18);ax.legend(frameon=False)
fig.suptitle('圆柱导体短程验证   /   初态与第 10 步',fontsize=18)
fig.savefig(o/'fig/wall.png',dpi=180)
fig,axes=plt.subplots(1,2,figsize=(11.5,4.5),layout='constrained')
for ax,field,label in zip(axes,['B','density'],['磁场','离子密度']):
    for j,step in enumerate([0,10]):
        g=m[(m.field==field)&(m.step==step)].sort_values('sigma_mm')
        bars=ax.bar(np.arange(2)+(j-.5)*.34,g.n4_abs_pct,width=.34,color=['#136589','#b74b21'][j],label=['初始','5 ns'][j])
        ax.bar_label(bars,fmt='%.3g',padding=3)
    ax.set_xticks([0,1],['未平滑','50 mm 高斯平滑'])
    ax.set_title(label+'四阶幅值 (%)')
    ax.set_ylim(0,ax.get_ylim()[1]*1.29)
    ax.legend(frameon=False,ncol=2);ax.grid(axis='y',alpha=.2)
fig.suptitle('核心球内四阶方位扰动   /   相对初态总场的幅值',fontsize=16)
fig.savefig(o/'fig/modes.png',dpi=180)
