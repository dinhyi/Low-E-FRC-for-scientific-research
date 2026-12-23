"""Rebuild the Chinese figures from experiment 22 and the archived Exp 10 NPZ."""
from pathlib import Path
import os
HERE = Path(__file__).resolve().parents[1]
os.environ['MPLCONFIGDIR'] = str(HERE/'.mplcache')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from fem import OUT, equilibria
from compare import DATA, R, Z

family = next((n for n in ['Microsoft YaHei','Noto Sans CJK SC','SimHei']
               if n in font_manager.get_font_names()),'sans-serif')
ink,muted,blue,red,green = '#182D44','#4D6178','#1964A6','#C3422C','#0C8175'
plt.rcParams.update({'font.family':family,'font.size':11,'axes.titleweight':'bold',
                     'axes.titlepad':12,'axes.labelcolor':ink,'text.color':ink,
                     'xtick.color':muted,'ytick.color':muted,'axes.edgecolor':'#B3C0CC',
                     'axes.spines.top':False,'axes.spines.right':False,
                     'axes.unicode_minus':False,'legend.frameon':False})
def read(name):
    return pd.read_csv(OUT/(name+'.csv'))

def start(w,h,title,subtitle):
    f = plt.figure(figsize=(w,h))
    f.text(.045,1-.48/h,title,fontsize=19,weight='bold')
    f.text(.045,1-.87/h,subtitle,color=muted,fontsize=11.3)
    return f

def save(f,name):
    f.savefig(HERE/'fig'/(name+'.png'),dpi=160,facecolor='white')
    plt.close(f)

def grid(ax):
    ax.grid(axis='y',lw=.7,color='#E1E7EE')
    ax.set_axisbelow(True)

def credibility():
    f = start(14,5.8,'求解器自检   |   球形 Hill 的倾斜增长与近壁响应',
            '左图和中图使用轴向周期延拓的屏蔽平衡。右图使用无屏蔽球形平衡，导体壁贴合外部磁面，两端固定。')
    axes = f.subplots(1,3)
    f.subplots_adjust(left=.073,right=.975,bottom=.19,top=.70,wspace=.33)
    a,b,c = axes
    data = read('m1')
    series = np.load(OUT/'ivp.npz')
    t = series['q8_fine_time_tau']
    v = series['q8_fine_velocity_norm']
    rate = data.query('name=="Hill" and q==8').gamma_tau.item()
    a.plot(t,np.log(v),color=green,lw=3,label='独立初值推进')
    a.plot(t,np.log(v[-1])+rate*(t-t[-1]),'--',color=ink,lw=1.6,label='本征增长率')
    a.set(title='平滑转动种子  ·  n = 1 奇',xlabel=r'时间  $t/\tau_{A,r}$',ylabel='速度质量范数的自然对数')
    a.legend(loc='upper left')
    d = data.query('name=="Hill" and q==6')
    b.plot(d.nr,d.gamma_Z,'o-',ms=8,color=red)
    for x,y in zip(d.nr,d.gamma_Z):
        b.text(x,y+.002,f'{y:.4f}',ha='center')
    b.axhline(1,ls='--',color=muted,lw=1)
    b.set(xticks=d.nr,xlim=(8,36),ylim=(.98,1.017),title='三档 Q2 网格  ·  n = 1 奇',
          xlabel='径向与轴向单元数',ylabel=r'$\gamma Z_s/V_{A,c}$')
    for n,color,marker in zip([1,3,4],[red,green,blue],['o','s','^']):
        d = data[(data.name=='Sphere')&(data.n==n)&(data.nr==20)&(data.parity=='odd')]
        c.semilogx((d.rc/.4-1)*100,d.gamma_Z/d.gamma_Z.iloc[0],'-'+marker,
                   label=f'n = {n} 奇',lw=2,ms=7,color=color)
    c.set(xticks=[1,3,6,10,100],xticklabels=['1','3','6','10','100'],ylim=(.32,1.05),
          title='贴合壁间隙扫描',xlabel='中面间隙 / 分界面半径  (%)',ylabel='相对远壁增长率')
    c.legend(loc='lower right')
    for ax in axes: grid(ax)
    save(f,'01_validation')

def spectrum():
    d = read('metrics')
    f = start(14,8.2,'五组平衡的最低本征值分支   |   奇偶宇称分别求解',
              '实线为标准闭合 Γ = 5/3，空心点为 Γ = 14/9。每个点代表该宇称内最快的增长率。各图纵轴范围不同。')
    axes = f.subplots(2,3).ravel()
    f.subplots_adjust(left=.075,right=.975,bottom=.105,top=.79,wspace=.30,hspace=.55)
    for ax,name,title in zip(axes,['Hill','Smooth','A18','Tube','Large'],
        ['Hill  ·  E = 1.0','Smooth  ·  E = 1.0','A18_10  ·  E = 1.0','Exp 15 圆柱壁  ·  E = 1.5','Exp 19 大域  ·  E = 1.5']):
        for p,color in [('even',blue),('odd',red)]:
            for closure in ('std','eff'):
                q = d[(d.name==name)&(d.parity==p)&(d.closure==closure)]
                ax.plot(q.n,q.gamma_tau,('o-' if closure=='std' else 's'),ms=6 if closure=='std' else 9,
                        lw=2.1,color=color,mfc=color if closure=='std' else 'none',mew=1.3)
        ax.set(title=title,xticks=range(1,5),xlim=(.75,4.25),ylim=(-.14,d[d.name==name].gamma_tau.max()*1.16),
               xlabel='方位模数 n',ylabel=r'$\gamma\tau_{A,r}$')
        grid(ax)
    a = axes[-1]
    a.axis('off')
    for y,txt,color in [(.93,'奇宇称    中面允许轴向位移',red),(.78,'偶宇称    中面允许径向位移',blue)]:
        a.text(.02,y,txt,transform=a.transAxes,color=color,weight='bold',fontsize=12)
    a.text(.02,.54,'A18_10   /   n = 4',fontsize=14,weight='bold',transform=a.transAxes)
    a.text(.02,.35,'奇模  3.273     偶模  2.552',transform=a.transAxes,fontsize=13)
    a.text(.02,.05,'n = 1 偶模为外区近零根。\n图中的零值不代表严格稳定。',transform=a.transAxes,color=muted)
    save(f,'02_spectrum')

def comparison():
    o = read('overlap')
    f = start(14,7.9,'与 WarpX 复谐波直接对照   |   n = 4',
              '上排为闭合区复磁矢量的归一化重叠度，下排为理想 MHD 增长率与 WarpX 全窗磁扰动振幅增长率之比。')
    axes = f.subplots(2,3,sharey='row')
    f.subplots_adjust(left=.079,right=.97,bottom=.115,top=.765,hspace=.43,wspace=.16)
    for (a,b),name in zip(axes.T,['Hill','Smooth','A18']):
        a.set(title='A18_10' if name=='A18' else name)
        for p,color,dx in [('even',blue,-.18),('odd',red,.18)]:
            for w,style in [(50,'o-'),(25,'s--')]:
                q = o[(o.n==4)&(o.name==name)&(o.parity==p)&(o.sigma==w)]
                a.plot(q.ns/1000,q.overlap_B,style,color=color,ms=6,lw=2)
                b.bar((w==25)+dx,q.ratio.iloc[0],width=.31,color=color)
                b.text((w==25)+dx,q.ratio.iloc[0]+.045,f'{q.ratio.iloc[0]:.2f}',ha='center',color=color)
        b.axhline(1,color=ink,lw=1,ls='--')
        a.set(xticks=[2.4,3.2,4.],xlabel='时刻  (μs)',ylim=(-.045,1.06))
        b.set(xticks=[0,1],xticklabels=['50 mm','25 mm'],xlabel='三维高斯平滑宽度',ylim=(0,2.30))
        grid(a)
        grid(b)
    axes[0,0].set_ylabel('磁场重叠度')
    axes[1,0].set_ylabel('增长率比值')
    f.legend([Line2D([0],[0],color=x,lw=2,ls=l,marker=m) for x in (blue,red) for l,m in [('-','o'),('--','s')]],
             ['偶模 50 mm','偶模 25 mm','奇模 50 mm','奇模 25 mm'],loc='center',bbox_to_anchor=(.5,.835),ncol=4)
    save(f,'03_overlap')

def shape():
    f = start(12.8,7.8,'A18_10   |   n = 4 的法向运动结构',
              '同一 50 mm 平滑下的复振幅 X = r δEφ。各图独立去除整体相位，按闭合区内最大模长归一，再取实部。')
    axes = f.subplots(1,3)
    f.subplots_adjust(top=.795,bottom=.17,left=.083,right=.90,wspace=.21)
    with np.load(DATA/'A18.npz') as d:
        pic = d['n4_t4000_w50'][4]*R
    models = [np.load(OUT/f'projections/A18_4_{p}_std.npz')['w50'][3]*R for p in ['even','odd']]
    r,z = np.meshgrid(R,Z)
    u = equilibria.get('A18').flux(r,z)
    mask = u>0
    # Orient both modes to their largest lobe, then project PIC onto the even mode's phase.
    def orient(a):
        return a*np.exp(-1j*np.angle(a[mask][np.argmax(abs(a[mask]))]))
    even,odd = map(orient,models)
    pic = pic*np.exp(-1j*np.angle(np.sum((even.conj()*pic*r)[mask])))
    for ax,a,label in zip(axes,[odd,even,pic],['理想奇模  ·  轴向','理想偶模  ·  径向','WarpX  ·  4.0 μs']):
        field = np.where(mask,a.real/np.max(abs(a[mask])),np.nan)
        im = ax.pcolormesh(r,z,field,cmap='RdBu_r',vmin=-1,vmax=1,shading='nearest')
        ax.contour(r,z,u,levels=[.0,.2,.5,.8],colors=ink,linewidths=[1,.55,.55,.55],alpha=.65)
        ax.axhline(0,color=ink,lw=.7,ls=':')
        ax.set(title=label,xlim=(0,.42),ylim=(-.42,.42),xticks=[0,.1,.2,.3,.4],xlabel='半径 r  (m)')
        ax.set_aspect('equal')
    axes[0].set_ylabel('轴向 z  (m)')
    for ax in axes[1:]:
        ax.tick_params(labelleft=False)
    f.colorbar(im,cax=f.add_axes([.91,.215,.014,.53]),label='归一化实部')
    f.text(.07,.055,'黑线标出分界面和 u = 0.2、0.5、0.8 磁面。WarpX 与偶模按复内积对齐。图示 X 为运动代理量，定量判别同时使用三分量磁场。',fontsize=10.5,color=muted)
    save(f,'04_A18_structure')

if __name__=='__main__':
    credibility()
    spectrum()
    comparison()
    shape()
