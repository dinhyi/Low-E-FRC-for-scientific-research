from pathlib import Path
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
base=Path(__file__).resolve().parents[1]
for name in ['Microsoft YaHei','Noto Sans CJK SC','SimHei']:
    if name in {f.name for f in fm.fontManager.ttflist}:break
plt.rcParams.update({'font.family':name,'axes.unicode_minus':False,'axes.spines.top':False,'axes.spines.right':False,'font.size':11,'axes.titleweight':'bold','axes.titlecolor':'#153345'})
navy='#165c80';orange='#b44728';teal='#008075';grey='#706979'
def gate(mode):
    folder=base/'results'/mode
    w=pd.read_csv(folder/'wall.csv')
    a=np.loadtxt(folder/'extrema.txt');en=np.loadtxt(folder/'energy.txt')
    fig,axs=plt.subplots(2,2,figsize=(13,8.5),layout='constrained')
    fig.suptitle('近壁圆柱导体与磁镜调形  E = 1.5   /   '+('400 ns 稳定性检查' if mode=='gate' else '4 µs 演化'),fontsize=18)
    t=a[:,1]*1e9
    p,q,r,u=axs.flat
    p.plot(t,a[:,5]/1e3,color=navy,label='全域每步最大值')
    p.plot(w.ns,w.wall_E/1e3,'o-',ms=3,color=orange,label='近壁 20 mm 内完整流体格')
    p.axhline(500,color=grey,ls=':',label='警戒值')
    p.set_title('电场峰值 (kV/m)')
    for k,label,col in [('fluid','全部完整流体格',navy),('wall','近壁完整流体格',orange),('cut','柱内切割格',teal)]:
        q.plot(w.ns,w[k+'_nmin']/1e20,ls='--' if k=='wall' else '-',color=col,label=label)
        r.plot(w.ns,w[k+'_under'],ls='--' if k=='wall' else '-',color=col,label=label)
    q.set_title('最低离子密度 ($10^{20}$ / m³)');q.axhline(1,color=grey,ls=':')
    r.set_title('低于密度下限的单元数');r.set_yscale('symlog',linthresh=1)
    u.plot(t,100*(en[:,2]/en[0,2]-1),color=navy,label='相对初值')
    u.set_title('全域质子动能变化 (%)')
    for ax in axs.flat:
        ax.set(xlabel='时间 (ns)',xlim=(0,t[-1]));ax.grid(alpha=.15);ax.legend(frameon=False,fontsize=9)
    fig.savefig(base/'fig'/(mode+'.png'),dpi=180)
if __name__=='__main__':
    import sys
    gate(sys.argv[1])
