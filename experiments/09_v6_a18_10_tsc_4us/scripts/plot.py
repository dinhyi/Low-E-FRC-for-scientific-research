from audit import D,dirs,pd,np
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt,font_manager
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
bg='#faf9f4';ink='#173247'
colors=['#466587','#bf612b','#008477']
tags=list(dirs);names=['03  Hill','05  Smooth','09  A18_10']
fonts={f.name for f in font_manager.fontManager.ttflist}
mpl.rcParams.update({'font.family':next(f for f in ('Microsoft YaHei','SimHei','Noto Sans CJK SC') if f in fonts),
 'axes.unicode_minus':False,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#a3b4b8',
 'font.size':11,'axes.titlesize':13,'axes.titleweight':'bold','axes.titlepad':10,'axes.titlelocation':'left',
 'text.color':ink,'axes.labelcolor':ink,'axes.facecolor':bg,'figure.facecolor':bg,'legend.frameon':False})
h,m,g=[pd.read_csv(D/(k+'.csv')) for k in ('history','modes','growth')]
def page(title,sub,n=2):
    fig,ax=plt.subplots(2,n,figsize=(13,8.6))
    fig.subplots_adjust(top=.805,left=.078,right=.965,bottom=.123,wspace=.27,hspace=.47)
    fig.text(.066,.922,title,fontsize=20,weight='bold')
    fig.text(.066,.866,sub,color='#4b666c')
    fig.legend(handles=[Line2D([0],[0],color=c,marker='o',lw=2.2,label=name) for c,name in zip(colors,names)],loc='upper right',bbox_to_anchor=(.97,.963),ncol=3)
    for a in ax.flat:a.grid(axis='y',lw=.6,alpha=.35)
    return fig,ax
def finish(fig,name,foot):
    fig.text(.066,.032,foot,fontsize=10,color='#4b666c')
    fig.savefig(D.parent/'fig'/(name+'.png'),dpi=175)
    plt.close(fig)
def series(ax,tab,key,title,norm=False):
    ax.set_title(title)
    for tag,c in zip(tags,colors):
        y=tab[tab.case==tag]
        x=y.time_ns/1000
        if norm:x=x/h[h.case==tag].tau_us.iloc[0]
        ax.plot(x,y[key],'-o',lw=2,ms=5,color=c)
    ax.set_xlabel('时间 / 参考阿尔芬时间' if norm else '时间 (µs)')
    if not norm:ax.set_xticks([0,.8,1.6,2.4,3.2,4])
base=m[m.sigma_mm==50]
b=base[base.field=='B'];d=base[base.field=='N']
fig,a=page('四阶扰动的时间演化','固定 0.40 m 核心球，三次插值，50 mm 高斯平滑。幅值以各自初始场的均方根归一化。')
for i,tab in enumerate([b,d]):
    for j in range(2):series(a[i,j],tab,'n4',('磁场','密度')[i]+'四阶幅值 (%)   ·   '+('物理时间','阿尔芬时间')[j],j)
finish(fig,'growth','每个点对应一个实测快照，连线只帮助阅读。右列 A18_10 的观测窗口较短，不能据此推断更晚的演化。')
fig,a=page('不同阶数与空间尺度的响应','左列为 4 µs 的磁场和密度扰动。右列为三个平滑尺度下，2.4 至 4 µs 的四阶区间增长率乘参考阿尔芬时间。')
for i,lbl in enumerate(['B','N']):
    aa,bb=a[i];name=['磁场','密度'][i]
    aa.set_title(name+'各阶幅值 (%)');bb.set_title(name+'四阶增长率 γ(4) τ_A')
    for j,(tag,c) in enumerate(zip(tags,colors)):
        v=base[(base.field==lbl)&(base.case==tag)&(base.time_ns==4000)].iloc[0]
        aa.bar(np.arange(5)+.245*(j-1),[v[k] for k in ('n1','n2','n3','n4','high_pct')],.22,color=c)
        x=g[(g.field==lbl)&(g.case==tag)&(g.from_ns==2400)&(g.to_ns==4000)&(g.metric=='n4')].sort_values('sigma_mm')
        bb.bar(np.arange(3)+.245*(j-1),x.gamma_tau,.22,color=c)
    aa.set_xticks(range(5),['n = 1','n = 2','n = 3','n = 4','n ≥ 3'])
    bb.set_xticks(range(3),['无平滑','25 mm','50 mm'])
finish(fig,'modes','左列采用 50 mm 平滑。n ≥ 3 合计为第 3 至 64 阶幅值的平方和开方，包含第 4 阶。')
fig,a=page('磁通、磁力线与密度主轴','磁通按各自离散初帧归一化。三维磁力线从四个初始磁通层出发，沿正反方向各追踪一圈。')
for ax,key,title in zip(a.flat,['loss_pct','both_10mm','median_mm','tilt_deg'],['中平面反向磁通降幅 (%)','双向返回偏移均 ≤ 10 mm 的起点数','双向返回偏移中位数 (mm)','密度主轴倾角 (度)']):
    series(ax,h,key,title)
a[0,1].set_ylim(0,68)
finish(fig,'topology','64 个起点，积分步长 2 mm。中位数只统计双向完成一圈的起点，取两方向较大偏移。倾角受密度主轴可分辨程度影响。')
