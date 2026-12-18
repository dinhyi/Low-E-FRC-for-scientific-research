from pathlib import Path
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt,font_manager
import numpy as np,pandas as pd
E=Path(__file__).resolve().parents[1]
D=E/'results'
A=next(E.parent.glob('10_*'))/'results'
font=font_manager.FontProperties(fname='C:/Windows/Fonts/msyh.ttc').get_name()
ink='#17384c'
plt.rcParams.update({'font.family':font,'axes.unicode_minus':False,'font.size':11,'text.color':ink,'axes.labelcolor':ink,
 'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#bbcbd0','xtick.color':ink,'ytick.color':ink,
 'axes.titlecolor':ink,'axes.titlepad':10,'axes.grid':True,'grid.color':'#e3ecee','axes.axisbelow':True})
tags=['Hill','Smooth','A18','R25']
colors=['#557d9c','#8a679c','#bd5117','#008271']
def frame(title,note):
    fig,axes=plt.subplots(2,2,figsize=(13,9))
    fig.subplots_adjust(top=.812,bottom=.12,left=.085,right=.96,hspace=.39,wspace=.22)
    fig.text(.085,.93,title,fontsize=20)
    fig.text(.085,.882,note,fontsize=11)
    return fig,axes.ravel()
def save(fig,name,note):
    fig.text(.085,.018,note,fontsize=10)
    fig.savefig(E/'fig'/(name+'.png'),dpi=178,bbox_inches='tight',pad_inches=.26)
    plt.close(fig)
def csv(name):return pd.read_csv(D/(name+'.csv'))
def four(name):
    return pd.concat([pd.read_csv(f/(name+'.csv')) for f in (A,D)]).query("sigma==50 and n==4")
fig,axes=frame('四组平衡的四阶扰动与磁通保持','实心点为快照。四阶扰动取核心球内相对初场的变化，平滑尺度为 50 mm。返回率以 64 个起点为分母。')
for tag,c in zip(tags,colors):
    m=csv('modes').query('case==@tag and sigma_mm==50 and time_ns>0')
    hist=csv('history').query('case==@tag')
    for ax,f,title in zip(axes[:2],['B','N'],['四阶磁场幅值  (%)','四阶密度幅值  (%)']):
        t=m[m.field==f]
        ax.semilogy(t.time_ns/1000,t.n4,'o-',c=c,label=tag,lw=2)
        ax.set_title(title,loc='left')
        ax.set_xticks([1.6,2.4,3.2,4])
    for ax,y,ttl in zip(axes[2:],[100-hist.loss_pct,hist.both_10mm*100/64],['捕获磁通保留率  (%)','正反两向均在 10 mm 内返回  (%)']):
        ax.plot(hist.time_ns/1000,y,'o-',color=c,lw=2)
        ax.set_title(ttl,loc='left')
        ax.set_xticks([0,1.6,2.4,3.2,4])
for ax in axes:ax.set_xlabel('时间  (µs)')
fig.legend(*axes[0].get_legend_handles_labels(),ncol=4,frameon=False,loc='upper left',bbox_to_anchor=(.078,.876))
save(fig,'four_cases','上排纵轴为对数。磁通取固定中平面，磁力线用未平滑三维场追踪一圈，积分步长 2 mm。')
fig,axes=frame('四阶扰动的极向结构','4.0 µs，归一化磁通 u = 0.6。将外腿的复相位设为零，实部为负表示与外腿方向相反。')
for tag,c,ax in zip(tags,colors,axes):
    with np.load((D if tag=='R25' else A)/'contours.npz') as a:
        m=dict(zip(a['keys'],a[tag+'_n4_t4000_w50'][2]))
        assert a['labels'][2]=='u60'
    x=np.arange(257)*360/256
    for field,style,col,title in [('X','-',c,'法向漂移代理量'),('dn','--',ink,'密度扰动')]:
        q=m[field];v=q*np.exp(-1j*np.angle(q[0]))/max(abs(q))
        ax.plot(x,np.r_[v.real,v[0].real],style,c=col,label=title,lw=2)
        if field=='X':ax.plot(x,np.r_[v.imag,v[0].imag],':',c=c,lw=1.7,label='漂移代理量虚部')
    ax.set_title(tag,loc='left')
    ax.axhline(0,c=ink,lw=.65)
    ax.set_xticks([0,90,180,270,360],['外腿','90°','内腿','270°','外腿'])
    ax.set_xlim(0,360);ax.set_ylim(-1.1,1.1)
fig.legend(*axes[0].get_legend_handles_labels(),ncol=3,frameon=False,loc='upper left',bbox_to_anchor=(.078,.876))
save(fig,'poloidal','两条曲线各按自身最大模归一。漂移代理量为 r Eφ 的四阶复系数，不能直接当作离子速度。四个磁面的完整相位见数据表。')
fig,axes=frame('电流展宽后，增长速度与径向极化是否同步变化？','磁场四阶模，50 mm 平滑。两种空间拟合各自独立，取四个磁面的平均值。')
for ax,k,title in zip(axes[:2],['X_radial','X_constant'],['整体径向位移拟合度','沿磁力线为常数的拟合度']):
    for tag,c in zip(tags,colors):
        t=four('fit_means').query('case==@tag').sort_values('ns')
        ax.plot(t.ns/1000,t[k],'o-',c=c,lw=2,label=tag)
    ax.set_ylim(0,1.04);ax.set_xticks([2.4,3.2,4]);ax.set_xlabel('时间  (µs)');ax.set_title(title,loc='left')
for ax,name,title,col in zip(axes[2:],['growth','equal_tau'],['2.4–4.0 µs 的归一化增长率','1.6–2.5 个阿尔芬时间的归一化增长率'],['gamma_tau','gamma_tau']):
    t=csv(name).query("sigma_mm==50 and field=='B' and metric=='n4'")
    if name=='growth':t=t.query('from_ns==2400 and to_ns==4000')
    bars=ax.bar(tags,t.set_index('case').loc[tags,col],color=colors,width=.55)
    ax.bar_label(bars,fmt='%.3f',padding=3)
    ax.margins(y=.18);ax.set_title(title,loc='left')
fig.legend(*axes[0].get_legend_handles_labels(),ncol=4,frameon=False,loc='upper left',bbox_to_anchor=(.078,.876))
save(fig,'evolution','归一化增长率为 γ₄ τ_A。右下图在各自的阿尔芬时间坐标中对相邻快照的对数幅值插值，未外推。'.replace('γ₄ τ_A','γ4 × τA'))
