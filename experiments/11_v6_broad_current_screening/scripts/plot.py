from verify11 import *
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt, font_manager
from matplotlib.lines import Line2D
from matplotlib.ticker import ScalarFormatter
for f in ['C:/Windows/Fonts/msyh.ttc','/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc']:
    if Path(f).exists():
        font_manager.fontManager.addfont(f)
        font=font_manager.FontProperties(fname=f).get_name()
        break
else:raise ValueError('请在字体列表添加中文字体路径')
ink='#173548'
plt.rcParams.update({'font.family':font,'axes.unicode_minus':False,'font.size':11,'text.color':ink,'axes.labelcolor':ink,
     'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#c1cdd1','xtick.color':ink,'ytick.color':ink,
     'axes.titlecolor':ink,'axes.titlepad':9,'axes.grid':True,'grid.color':'#e7eef1','axes.axisbelow':True})
tags=REF+SELECT
names=['Hill','Smooth','A18_10','保持判据为正','放宽交换判据']
colors=['#677488','#8666ac','#b74c17','#007b70','#1a57aa']
def header(fig,title,desc):
    fig.text(.075,.947,title,fontsize=21)
    fig.text(.075,.903,desc,fontsize=11.5,color='#456574')
def save(fig,name):
    fig.savefig(HERE/'fig'/(name+'.png'),dpi=176,bbox_inches='tight',pad_inches=.24)
    plt.close(fig)
def pareto():
    t=pd.read_csv(OUT/'broad_screening.csv').set_index('case_id')
    t=t[t.E==1]
    fig,ax=plt.subplots(2,2,figsize=(14,10))
    fig.subplots_adjust(top=.80,bottom=.102,left=.075,right=.98,hspace=.36,wspace=.16)
    header(fig,'电流展宽与交换稳定性之间的取舍','上排为全部球形平衡，下排放大临界区域。折线连接各背景压力比下过渡层至少 15 mm 的非支配点。')
    labs=[]
    for k,(q,xlab) in enumerate(zip(['J_peak_MAm2','w_J_mm'],['环向电流峰值  (MA/m²)','中平面半高全宽  (mm)'])):
        top,bt=ax[:,k]
        top.set_title(['峰值越低越好','分布越宽越好'][k],loc='left')
        top.set_yscale('symlog',linthresh=.5)
        top.set_yticks([-6,-3,-1,-.5,0,.5],['-6','-3','-1','-0.5','0','0.5'])
        bt.set_title('临界区域',loc='left')
        bt.set_xlim((6.8,14.8) if k==0 else (85,216))
        bt.set_ylim(-.56,.235)
        for a1 in (top,bt):
            a1.axhline(0,color=ink,lw=1,ls='--')
            a1.set_xlabel(xlab)
            if not k:a1.set_ylabel('交换判据最小值')
            a1.scatter(t[q],t.D_min,color='#c7cfd4',s=11,alpha=.65)
            for ps,c in zip([.10,.15,.20],['#008777','#5757aa','#d3900a']):
                z=t[t.eligible&t.edge15&(t.p_s==ps)].sort_values([q,'D_min'],ascending=[k==0,False])
                f=z[z.D_min>z.D_min.cummax().shift(fill_value=-np.inf)]
                a1.scatter(z[q],z.D_min,color=c,s=20,alpha=.68)
                a1.plot(f[q],f.D_min,color=c,lw=1.3)
                if k==0 and a1==top:labs.append(Line2D([],[],color=c,marker='o',label='分离面压力比 %.2f'%ps))
            for i,tag in enumerate(tags):
                row=t.loc[tag]
                a1.scatter(row[q],row.D_min,s=100 if i<3 else 140,marker='D' if i<3 else '*',color=colors[i],edgecolors='white',zorder=6)
                if a1==top and i>=2 or a1==bt and i<2:continue
                offset=([ (9,0),(8,-6),(9,7),(-7,14),(8,-1)] if not k else [(-8,0),(8,-6),(-10,7),(6,16),(-8,11)])[i]
                a1.annotate(names[i],(row[q],row.D_min),xytext=offset,textcoords='offset points',ha='left' if offset[0]>0 else 'right',
                    fontsize=10,color=colors[i],bbox=dict(boxstyle='round,pad=.12',fc='white',alpha=.9,ec='none'),zorder=7)
    labs.append(Line2D([],[],marker='o',lw=0,color='#c7cfd4',label='其他球形平衡'))
    fig.legend(handles=labs,loc='upper left',bbox_to_anchor=(.067,.89),ncol=4,frameon=False)
    fig.text(.075,.014,'虚线为 D = 0。彩色比较限于磁通 ≥ 80 mWb、外场延拓无额外反号的平滑非临界族。上排纵轴在 ±0.5 以外取对数。',fontsize=10)
    save(fig,'pareto')
def curves():
    m=pd.read_csv(OUT/'midplane.csv')
    v=pd.read_csv(OUT/'stability.csv')
    fig,axes=plt.subplots(2,2,figsize=(14,10))
    fig.subplots_adjust(top=.805,bottom=.11,left=.075,right=.98,hspace=.37,wspace=.16)
    header(fig,'同一背景密度下的五组平衡','氢等离子体   /   分离面半径 0.40 m   /   拉长比 1.00   /   分离面压力比 0.10   /   离子与电子温度 750、150 eV')
    for i,(ax,q,title) in enumerate(zip(axes.flat,['J_MAm2','Bz_T','n_m3','D'],['环向电流绝对值  (MA/m²)','轴向磁场  (T)','数密度  (10²¹/m³)','纯交换稳定性判据  D(u)'])):
        for j,tag in enumerate(tags):
            z=(v if i==3 else m).query('case_id==@tag')
            x=z.u if i==3 else z.r_m*1e3
            y=z[q]/(1.e21 if i==2 else 1.)
            ax.plot(x,y,label=names[j],color=colors[j],lw=1.6 if j<2 else 2.2,ls=['--',':','-','-','-.'][j])
            if i==0:
                ax.scatter(x.loc[y.idxmax()],y.max(),s=40,c=colors[j],edgecolor='white',zorder=4,clip_on=False)
        ax.set_title(title,loc='left')
        if i in [1,3]:ax.axhline(0,color=ink,lw=.9,ls='--')
        if i==3:
            ax.set_yscale('symlog',linthresh=.55)
            ticks=[-3,-1,-.5,0,.5,1,3,10]
            ax.set_yticks(ticks,list(map(str,ticks)))
            ax.set_xlabel('归一化磁通 u  （0 为分离面，1 为磁零环）')
        else:
            ax.set_xlabel('中平面半径 r  (mm)')
            ax.set_xlim(0,401)
    fig.legend(*axes[0,0].get_legend_handles_labels(),loc='upper left',bbox_to_anchor=(.067,.888),frameon=False,ncol=5)
    fig.text(.075,.018,'圆点表示峰值。Hill 在 400 mm 处取内侧极限。右下图在 ±0.55 以外取对数，曲线覆盖 0.02 ≤ u ≤ 0.98。',fontsize=10)
    save(fig,'profiles')
if __name__=='__main__':
    pareto()
    curves()
