from summarize import *
import os
os.environ['MPLCONFIGDIR']=str(base/'private/mpl')
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
mpl.rcParams.update({'font.family':'Microsoft YaHei','axes.unicode_minus':False,'axes.spines.top':False,'axes.spines.right':False,
 'font.size':10.5,'axes.titlelocation':'left','axes.titlepad':9,'axes.titlesize':12,'text.color':'#142f42','axes.labelcolor':'#233949',
 'axes.edgecolor':'#a2b2ba','xtick.color':'#496171','ytick.color':'#496171','axes.grid':True,'axes.axisbelow':True,'grid.color':'#e6ebed','grid.linewidth':.7})
labels=['03  周期盒  E=1','19  周期盒  E=1.5','17  导体壁  E=1','15  导体壁  E=1.5']
palette=['#5079ba','#0e3a6d','#d59a44','#ac422a']
dest=base/'fig'
def start(title,detail,nrow=2,ncol=2,width=12,height=8):
    f,a=plt.subplots(nrow,ncol,figsize=(width,height),squeeze=False)
    f.text(.067,.945,title,fontsize=18,weight='bold');f.text(.067,.90,detail,fontsize=10.8,color='#425e69')
    f.subplots_adjust(left=.076,right=.975,bottom=.115,top=.805,wspace=.25,hspace=.48)
    return f,a
def end(f,name,legend=True):
    if legend:f.legend(*f.axes[0].get_legend_handles_labels(),loc='lower center',ncol=5,frameon=False,bbox_to_anchor=(.5,0))
    f.savefig(dest/(name+'.png'),dpi=165);plt.close(f)
def series(ax,i,x,y):
    ax.plot(x,y,marker='o' if i%2 else 's',ms=5,ls='-' if i%2 else '--',c=palette[i],label=labels[i],lw=1.9)
def main():
    m,h,p,g,pol,legs=[pd.read_csv(out/(k+'.csv')) for k in ('all_modes','all_history','returns','rates','polarization','legs')]
    f,a=start('拉长比对四阶磁场扰动的影响','上排为核心球内的相对幅值，平滑尺度 25 mm。下排比较三种平滑尺度下的归一化增长率。')
    for j,c in enumerate(tau):
        d=m.query('case==@c and field=="B" and sigma==25 and ns>0')
        series(a[0,j//2],j,d.ns/1000,d.n4)
    for j,k in enumerate(['周期盒','圆柱导体壁']):
        a[0,j].set(title=k+'   /   四阶磁场幅值 (%)',xticks=[1.6,2.4,3.2,4],xlabel='时间 (µs)',ylim=(0,1.12*m.query('sigma==25 and field=="B"').n4.max()))
    for j,window in enumerate(['physical','normalized']):
        ax=a[1,j]
        for i,c in enumerate(tau):
            d=g.query('field=="B" and component=="n4" and window==@window and case==@c').sort_values('sigma')
            series(ax,i,d.sigma,d.gamma_tau)
        ax.set(title=('相同物理时间' if j==0 else '相同阿尔芬时间')+'   /   $\\gamma_4\\tau_A$',xticks=[0,25,50],xlabel='高斯平滑尺度 (mm)')
    lim=np.array([ax.get_ylim() for ax in a[1]])
    for ax in a[1]:ax.set_ylim(lim[:,0].min(),lim[:,1].max())
    f.legend(*( [a[1,0].get_legend_handles_labels()[0],labels] ),loc='lower center',ncol=4,frameon=False)
    end(f,'factorial',False)
    f,a=start('中平面磁通与三维磁力线返回','每帧 64 个起点，双向追踪各一圈。偏移按较差方向统计，仅对双向均完成的起点计算中位数。')
    for j,c in enumerate(tau):
        d=h.query('case==@c');r=p.query('case==@c and u=="all"')
        for ax,y in zip(a.flat,[d.retain,d.both10,d['median'],r.median_mm_per_m]):series(ax,j,d.ns/1000,y)
    for ax,title in zip(a.flat,['磁通保持率 (%)','双向均在 10 mm 内返回的起点数','返回偏移中位数 (mm)','每米路径偏移中位数 (mm/m)']):
        ax.set(title=title,xticks=[0,1.6,2.4,3.2,4],xlabel='时间 (µs)')
    end(f,'topology')
    for v,k in [('B','磁场'),('N','离子密度')]:
        f,a=start(k+'扰动的方位谱','扣除初态，幅值以各自初态范数归一化 (%)。各列依次为无平滑、25 mm、50 mm。',4,3,14,13)
        f.subplots_adjust(top=.85,bottom=.084,hspace=.55)
        for j,c in enumerate(tau):
            for i,mm in enumerate([0,25,50]):
                ax=a[j,i];d=m.query('case==@c and field==@v and sigma==@mm and ns>0')
                for l,col in enumerate(['n1','n2','n3','n4','high']):
                    ax.plot(d.ns/1000,d[col],marker='o',ls='--' if l==4 else '-',color=['#8f7098','#159582','#477dcc','#c54415','#202e3c'][l],label='n ≥ 3 合计' if l==4 else 'n = '+col[-1],ms=4)
                ax.set(yscale='log',xticks=[1.6,2.4,3.2,4],title=labels[j]+'   /   '+str(mm)+' mm')
                if j==3:ax.set_xlabel('时间 (µs)')
                if i==0:ax.set_ylabel('幅值 (%)')
        for axes in a.T:
            lim=np.array([ax.get_ylim() for ax in axes])
            for ax in axes:ax.set_ylim(lim[:,0].min(),lim[:,1].max())
        end(f,'spectrum_'+v)
    f,a=start('实验 19   /   四阶磁扰动与磁面内外两侧相位','初始闭合区，25 mm 平滑。相位取内侧减外侧，空心点表示较弱一侧低于该场峰值的 5%。',1,2,12,5.5)
    f.subplots_adjust(top=.78,bottom=.21)
    d=pol.query('sigma==25 and n==4')
    ax,b=a[0]
    for k,l,color in zip(['fpsi','fpar','fphi'],['法向','沿磁场','环向'],['#104f81','#bc552c','#1e9780']):
        ax.plot(d.ns/1000,d[k]*100,'o-',color=color,label=l)
    ax.set(title='各分量的磁扰动能量占比 (%)',xlabel='时间 (µs)',xticks=[2.4,3.2,4],ylim=(0,104))
    ax.legend(frameon=False,ncol=3,fontsize=9,loc='upper center')
    for i,(k,l,color) in enumerate(zip(['dn','Ephi','Bpar'],['离子密度','环向电场','沿场磁扰动'],['#104f81','#bc552c','#1e9780'])):
        d=legs.query('ns==4000 and n==4 and sigma==25 and field==@k')
        b.scatter(d.u+.018*(i-1),d.phase_deg,edgecolor=color,facecolor=np.where(d.min_over_peak<.05,'white',color),label=l)
    b.set(title='4 µs 时的内外相位差 (度)',xticks=[.2,.4,.6,.8],yticks=[-180,-90,0,90,180],ylim=(-205,205),xlabel='归一化磁通 u（向右接近磁零环）')
    b.legend(loc='upper center',bbox_to_anchor=(.5,-.15),ncol=3,frameon=False,fontsize=9)
    end(f,'polarization19',False)
if __name__=='__main__':main()
