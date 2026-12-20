from process import *
import os
os.environ['MPLCONFIGDIR']=str(base/'private/mpl')
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
mpl.rcParams.update({'font.family':'Microsoft YaHei','axes.unicode_minus':False,'axes.spines.top':False,'axes.spines.right':False,'axes.axisbelow':True,'axes.grid':True,'grid.alpha':.18,'axes.titlelocation':'left','axes.titlesize':13,'font.size':11,'axes.labelcolor':'#234150','text.color':'#143340','axes.edgecolor':'#92a3ac','xtick.color':'#3e545f','ytick.color':'#3e545f'})
navy,red,gold,green,grey=['#0a5484','#bb4229','#bf8110','#008475','#6a6a82']
def start(title,sub,rows=2):
    f,a=plt.subplots(rows,2,figsize=(13,4+rows*2.5))
    f.subplots_adjust(top=.84,left=.085,right=.97,wspace=.24,hspace=.55,bottom=.09)
    f.text(.075,.942,title,fontsize=20,weight='bold')
    f.text(.075,.893,sub,fontsize=11,color='#45606a')
    for ax in a.flat:
        ax.set_xlim(-.08,8.08);ax.set_xticks(range(9));ax.set_xlabel('时间 (µs)')
        ax.axvline(4,ls=':',color='#7f9aa3',lw=1.2)
    return f,a.flat
def end(f,name):
    f.savefig(base/'fig'/(name+'.png'),dpi=165);plt.close(f)
def line(ax,y,label,col):
    ax.plot(time,y,'o-',label=label,c=col,ms=4,lw=1.8)
def legend(ax,n=2):
    ax.legend(ncol=n,frameon=False,fontsize=9,loc='best',columnspacing=1.0)
v=read('history');time=v.ns/1000
f,p=start('实验 20   /   四阶磁扰动、磁通与磁力线返回','周期盒 E = 1.50     ·     圆点为三维快照，连线仅辅助读图     ·     竖虚线为与实验 19 重合的时刻')
for mm,c in zip([25,50,0],[red,navy,grey]):line(p[0],v[f'B{mm}_n4'],f'{mm} mm' if mm else '无平滑',c)
for y in [10,20]:p[0].axhline(y,color=gold,lw=1,ls='--')
p[0].set_title('四阶磁扰动相对幅值 (%)');legend(p[0],3)
line(p[1],100-v.retain,'磁通损失',navy)
for y in [1,5,10]:p[1].axhline(y,color=gold,lw=1,ls='--')
p[1].set_title('中平面反向磁通损失 (%)')
for k,name,c in zip(['complete','both20','both15','both10'],['完成一圈','≤ 20 mm','≤ 15 mm','≤ 10 mm'],[grey,green,navy,red]):line(p[2],v[k],name,c)
p[2].set_title('双向均达标的起点数（共 64 个）');p[2].set_ylim(-2,68);legend(p[2])
line(p[3],v.med_mm_m,'中位数',navy);line(p[3],v.p90_mm_m,'90 分位',red);legend(p[3]);p[3].set_title('双向均完成者的每米路径偏移 (mm/m)')
end(f,'window')
f,p=start('核心球内的磁场与密度扰动','扣除各自初态，以初始场范数归一化 (%)     ·     对数纵轴     ·     高阶合计包含第四阶',3)
for i,s in enumerate([0,25,50]):
    for j,k in enumerate(['B','N']):
        ax=p[2*i+j]
        for l,c in zip(['n1','n2','n3','n4','high'],[green,gold,navy,red,grey]):
            ax.plot(time[1:],v[k+str(s)+'_'+l].values[1:],marker='o',ms=4,c=c,ls='--' if l=='high' else '-',label='n ≥ 3' if l=='high' else 'n = '+l[-1])
        ax.set(yscale='log',title=('磁场' if j==0 else '密度')+'   /   '+('无平滑' if not s else str(s)+' mm'))
        ax.set_xlim(1.4,8.1);ax.set_xticks([1.6,2.4,3.2,4,5,6,7,8])
        if i==0:legend(ax,2)
end(f,'spectrum')
f,p=start('位型变化与数值稳定性','上排根据三维快照计算。下排取每步极值，红虚线表示警戒值或密度下限。')
for s,c in zip([10,25,50],[grey,navy,green]):line(p[0],v[f'E_{s}'],f'{s} mm',c)
p[0].set_title('由轴向反场长度估计的拉长比');legend(p[0],3)
line(p[1],v.major_tilt_deg,'主轴',navy);p[1].set_title('密度最大主轴与 z 轴夹角 (°)')
for ax,y,k,name,z in [(p[2],load('extrema')[:,5]/1e3,500,'全域峰值电场 (kV/m)',v.Emax_Vm/1e3),(p[3],load('rho_bounds')[:,3]/16.02176634,1,'最低离子密度 ($10^{20}$ $\\mathrm{m}^{-3}$)',v.nmin/1e20)]:
    ax.plot(np.arange(len(y))/2000,y,color=navy,lw=1);ax.axhline(k,ls='--',color=red);ax.set_title(name)
end(f,'health')
