from refine import *
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
DIR=HOME/'fig'
DIR.mkdir(exist_ok=True)
def read(*files):
    return pd.concat([pd.read_csv(OUT/(f+'.csv')) for f in files],ignore_index=True)

if __name__=='__main__':
    df=read('primary','critical','extra','boundary')
    # Remove equivalent restarts of the same B solution at fixed w and ps.
    df=df[~df.case_id.isin(['B0_p250','B1_p250'])]
    ver=read('verification','fine')
    df=pd.concat([df[~df.case_id.isin(ver.case_id)],ver],ignore_index=True)
    assert df.case_id.is_unique and np.isfinite(df.D_min).all()
    df.loc[(df.family=='Hill'),'edge_width_mm']=0
    df['dominated']=pd.Series(False,index=df.index,dtype='boolean')
    df.rename(columns={'max_J_MAm2':'J_upper_MAm2'},inplace=True)
    df['n_bg_m3']=2e21*df.p_s
    df['flux_at_critical_mWb']=df.phi_p_mWb*np.sqrt((1-df.ps_critical)/(1-df.p_s))
    df['selection']='screen_only'
    df.loc[df.family=='B','selection']='marginal_reference'
    df.loc[df.extra_rays>0,'selection']='outer_flux_reentry'
    df.loc[df.case_id.isin(['A18_10','Ax03_20']),'selection']='recommended'
    core=df[(df.E==1)&(df.family!='B')]
    for i,x in core.iterrows():
        df.loc[i,'dominated']=bool(((core.phi_p_mWb>=x.phi_p_mWb)&(core.D_min>=x.D_min)&
            ((core.phi_p_mWb>x.phi_p_mWb)|(core.D_min>x.D_min))).any())
    df.loc[(df.family=='B')|(df.E!=1),'dominated']=None
    df.to_csv(OUT/'screening.csv',index=False,float_format='%.13g')
    probes=read('profiles','fine_profiles')
    mid=read('midplane','fine_midplane')
    ids=['Hill000_10','Smooth001_10','A18_10','Ax03_20','B0_p120']
    labels=['Hill · 03','Smooth · 05','A18_10','Ax03_20','临界族 B，压力比 0.12']
    colors=['#485b76','#b8743f','#008271','#974077','#6196c7']
    bg='#fcfbf8';ink='#162f43'
    fonts={f.name for f in font_manager.fontManager.ttflist}
    mpl.rcParams.update({'font.family':next(x for x in ['Microsoft YaHei','SimHei','Noto Sans CJK SC'] if x in fonts),
        'axes.unicode_minus':False,'axes.spines.top':False,'axes.spines.right':False,
        'axes.titlelocation':'left','axes.titlepad':11,'axes.labelcolor':ink,'axes.edgecolor':'#8899a4',
        'axes.titlesize':13,'font.size':11,'axes.titleweight':'bold','text.color':ink,
        'figure.facecolor':bg,'axes.facecolor':bg,'legend.frameon':False})
    def draw(name,title,data,x,items,note):
        nv=len(items)
        fig,axes=plt.subplots(1,nv,figsize=(13.6,5.6))
        fig.subplots_adjust(left=.068,bottom=.218,top=.716,right=.975,wspace=.28)
        fig.text(.062,.892,title,weight='bold',size=18)
        for ax,(y,lab,scale) in zip(axes,items):
            ax.set_title(lab)
            ax.axhline(0,lw=.9,color='#607686')
            ax.set_xlabel('归一化磁通 u' if x=='u' else '中平面半径 r (m)')
            ax.grid(axis='y',alpha=.22)
            if x=='r_m':ax.axvline(.4,lw=.9,color='#788288',ls=':')
            for j,tag in enumerate(ids):
                sub=data[data.case_id==tag]
                ax.plot(sub[x],sub[y]*scale,label=labels[j],color=colors[j],lw=1.9 if j in [2,3] else 1.55,ls=['--','-.','-','-','--'][j])
            if name=='stability':
                hi=max(data[data.case_id.isin(ids)][y]*scale)
                ax.set_yscale('symlog',linthresh=.5)
                ticks=[t for t in [-10,-5,-2,-1,-.5,0,.25,.5,1,2,5,10,20,50] if ax.get_ylim()[0]<=t<=ax.get_ylim()[1]]
                ax.set_yticks(ticks,[f'{t:g}' for t in ticks])
                ax.yaxis.set_minor_formatter(mpl.ticker.NullFormatter())
            if name=='pressure' and y=='dpdu':
                ax.scatter(0,0.9,s=28,color=colors[0],zorder=5)
        fig.legend(*axes[0].get_legend_handles_labels(),loc='upper left',bbox_to_anchor=(.052,.87),ncol=5)
        fig.text(.064,.046,note,fontsize=10,color='#52657a')
        fig.savefig(DIR/(name+'.png'),dpi=170);plt.close(fig)
    draw('pressure','压力剖面与电流过渡',probes,'u',[('p','相对峰值压力 p / p_max',1),('dpdu','归一化压力对 u 的导数',1)],
         'u = 0 对应分离面，u = 1 对应磁零环。曲线显示 0.02–0.98，左侧圆点为 Hill 的分离面内侧导数。'.replace('左侧圆点','右图圆点'))
    draw('stability','交换稳定性由磁通管几何与压力梯度共同决定',probes,'u',
         [('geometry','磁通管几何项',1),('pressure','压力梯度项（含负号）',1),('D','两项之和 D(u)',1)],
         '纵轴在 ±0.5 内线性，外侧按对数压缩。右图高于零才满足纯交换模稳定的必要条件。临界族内区接近零。')
    draw('midplane','中平面的磁场、离子密度与环向电流',mid,'r_m',
         [('Bz_T','轴向磁场 (T)',1),('n_m3','离子密度 (10²¹ / m³)',1e-21),('Jphi_Am2','环向电流密度 (MA/m²)',1e-6)],
         '竖虚线为初始分离面。电流采用有符号的环向分量，密度为离子数密度。横轴止于外围补偿电流区之前。')
    fig,ax=plt.subplots(figsize=(11.5,6.7))
    fig.subplots_adjust(top=.79,bottom=.17,left=.10,right=.95)
    fig.text(.072,.906,'捕获磁通与最不利磁面的交换稳定性',weight='bold',size=18)
    ax.axhline(0,color=ink,lw=.85);ax.axvline(80,color=ink,lw=.95,ls='--')
    ax.fill_between([80,110],0,1.2,color='#e7f3e9')
    for f,c,label in [('A','#08746e','A · 双曲正切'),('B','#699ad4','B · 临界迭代'),('C','#a24a86','C · 平滑组合')]:
        z=df[(df.family==f)&(df.E==1)]
        ax.scatter(z.phi_p_mWb,z.D_min,s=18,c=c,alpha=.64,label=label)
    z=df[df.E>1];ax.scatter(z.phi_p_mWb,z.D_min,s=25,c='#867756',marker='x',label='拉长对照')
    z=df[df.dominated==False].sort_values('phi_p_mWb')
    ax.plot(z.phi_p_mWb,z.D_min,ls=':',lw=1,c='#395c5a',label='两指标前沿')
    for tag,label,step in zip(ids[:4],labels,[(6,-16),(8,-10),(8,15),(-65,32)]):
        x=df[df.case_id==tag].iloc[0]
        ax.scatter(x.phi_p_mWb,x.D_min,s=115,c='#e67b29',marker='*',edgecolor=ink,lw=.65,zorder=5)
        ax.annotate(label,(x.phi_p_mWb,x.D_min),xytext=step,textcoords='offset points',fontsize=10,arrowprops=dict(arrowstyle='-',lw=.7),bbox=dict(fc=bg,alpha=.85,ec='none',pad=1))
    ax.set_yscale('symlog',linthresh=.5)
    ax.set_ylim(-10,1.1);ax.set_xlim(min(df.phi_p_mWb)-1,111)
    ticks=[-8,-4,-2,-1,-.5,-.25,0,.25,.5,1]
    ax.set_yticks(ticks,[str(t) for t in ticks])
    ax.set_xlabel('初始捕获磁通 (mWb)');ax.set_ylabel('D 最小值')
    ax.legend(loc='lower left',bbox_to_anchor=(-.03,1.012),ncol=5,fontsize=10)
    fig.text(.072,.045,'绿色区域满足两项筛选要求。前沿只比较 E = 1 的非临界解，未考虑外部磁场反转和过渡层分辨率。纵轴在 ±0.5 以外按对数压缩。',fontsize=10)
    fig.savefig(DIR/'pareto.png',dpi=170)
    print(df.groupby(['E','family']).size())
    print('both',len(core[core.passes_flux_80mWb & core.passes_interchange]))
    print('total',len(df),'min',df.D_min.min())
