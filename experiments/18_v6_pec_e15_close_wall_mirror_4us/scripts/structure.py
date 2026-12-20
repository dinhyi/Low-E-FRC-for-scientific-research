"""Compare magnetic polarization in the initial closed volume."""
from process import *
def main():
    count=[]
    for case in cases:
        path=next(base.parent.glob('10_*'))/'results' if case=='Hill' else (previous if case=='PEC' else sphere if case=='Sphere' else d)
        legs=pd.read_csv(path/'legs.csv')
        peak=pd.read_csv(path/('peaks.csv' if case=='Hill' else 'polarization.csv'))
        if case=='Hill':
            peak=peak[peak.case=='Hill']
            legs=legs[(legs.case=='Hill')&legs.surface.isin(['u20','u40','u60','u80'])].copy()
            legs['min_over_peak']=legs.min_leg_vs_peak
        for mm in [0,25,50]:
            pick=(peak.n==4)&(peak.ns==4000)&(peak.sigma==mm)
            pol=peak[pick].iloc[0]
            for k in [.2,.4,.6,.8]:
                row=dict(case=case,sigma=mm,u=k,fpsi=pol.fpsi,fpar=pol.fpar,fphi=pol.fphi)
                for what in ['dn','Ephi','Bpar']:
                    v=legs[(legs.field==what)&(legs.n==4)&(legs.ns==4000)&(legs.sigma==mm)&np.isclose(legs.u,k)].iloc[0]
                    row[what+'_ratio']=v.ratio
                    row[what+'_phase']=abs(v.phase_deg)
                    row[what+'_ok']=bool(v.min_over_peak>=.1)
                count.append(row)
    a=pd.DataFrame(count)
    save(a,'leg_comparison')
    page,ax=plt.subplots(1,3,figsize=(14,5),layout='constrained')
    page.suptitle('4 µs 时四阶扰动的空间结构   /   25 mm 平滑',fontsize=17)
    for j,c in enumerate(cases):
        y=a[(a.case==c)&(a.sigma==25)]
        ax[0].bar(np.arange(3)+.21*(j-1.5),100*y[['fpsi','fpar','fphi']].iloc[0],width=.20,color=colors[c],label=labels[c])
        for l,what in enumerate(['dn','Ephi'],1):
            sel=y[what+'_ok']
            ax[l].plot(y.u,y[what+'_phase'],color=colors[c],lw=1,alpha=.6)
            for flag in (True,False):
                v=y[sel==flag]
                ax[l].scatter(v.u,v[what+'_phase'],s=48,edgecolor=colors[c],facecolor=colors[c] if flag else 'white',zorder=3)
    ax[0].set_xticks(range(3),['法向','沿磁场','环向'])
    ax[0].set(title='磁扰动能量占比 (%)',ylim=(0,100))
    for a0,w in zip(ax[1:],['密度','环向电场']):
        a0.set(title=w+'内外侧相位差 (°)',xlabel='归一化磁通 u',xticks=[.2,.4,.6,.8],ylim=(-6,186),yticks=[0,45,90,135,180])
    for a0 in ax:a0.grid(axis='y',alpha=.15)
    page.legend(*ax[0].get_legend_handles_labels(),loc='outside lower center',title='空心点表示至少一侧信号较弱，相位仅供参考',ncols=4,frameon=False)
    page.savefig(fig/'structure.png',dpi=180);plt.close(page)
    print(a[a.sigma==25].round(3).to_string(index=False))
if __name__=='__main__':main()
