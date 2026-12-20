"""Local postprocessing. No raw plotfiles required."""
import numpy as np,pandas as pd,json
from pathlib import Path
from overview import plt,navy,orange,teal,grey,base
ref=next(base.parent.glob('03_*'))/'results'
d=base/'results'; fig=base/'fig'
previous=base.parent/'15_v6_pec_e15_4us/results'
cases={'Hill':1.135,'Sphere':1.133599268120781,'PEC':1.060,'Near':1.0578578295082146}
colors={'Sphere':teal,'Hill':navy,'PEC':orange,'Near':'#7b4599'}
labels={'Near':'18   近壁  E = 1.5','Sphere':'17   远壁  E = 1','Hill':'03   周期盒  E = 1','PEC':'15   远壁  E = 1.5'}
sphere=base.parent/'17_v6_pec_e10_4us/results'
def combine(tag):
    a=pd.concat([pd.read_csv((d if c=='Near' else sphere if c=='Sphere' else previous)/(c+'_'+tag+'.csv')) for c in cases],ignore_index=True)
    return a
def rates(m):
    rows=[]
    lo=2.4/min(cases.values());hi=4/max(cases.values())
    for (c,mm,field),group in m.groupby(['case','sigma','field']):
        tau=cases[c]
        for window,start,end in [('physical',2.4,4),('normalized',lo*tau,hi*tau),('late',3.2,4)]:
            for col in ['n1','n2','n3','n4','n5','n6','high']:
                y=group[col].values[2:];x=group.ns.values[2:]*.001
                assert min(y)>0 and np.allclose(x,[2.4,3.2,4])
                a,b=np.exp(np.interp([start,end],x,np.log(y)))
                gamma=np.log(b/a)/(end-start)
                rows.append(dict(case=c,field=field,sigma=mm,component=col,window=window,
                     t0_us=start,t1_us=end,alfven0=start/tau,alfven1=end/tau,amp0_pct=a,amp1_pct=b,
                     gamma_per_us=gamma,gamma_tau=gamma*tau))
    return pd.DataFrame(rows)
def layers():
    a=combine('lines')
    b=a.pivot(index=['case','ns','flux_level','azimuth_deg'],columns='direction',values='distance_mm').fillna(np.inf)
    rows=[]
    for (c,t,k),g in b.groupby(['case','ns','flux_level']):
        v=g.max(axis=1)
        rows.append(dict(case=c,ns=t,u=k,complete=int(np.isfinite(v).sum()),
               both10=int((v<=10).sum()),both15=int((v<=15).sum()),both20=int((v<=20).sum())))
    return pd.DataFrame(rows)
def save(a,key):
    a.to_csv(d/(key+'.csv'),index=False,float_format='%.11g')
def figs(m,h,g):
    for f,field in [('B','磁场'),('N','离子密度')]:
        page,ax=plt.subplots(4,3,figsize=(14.8,14),layout='constrained',sharex=True)
        page.suptitle(field+'方位扰动   /   相对初场的变化幅值 (%)',fontsize=18)
        for j,c in enumerate(cases):
            for k,mm in enumerate([0,25,50]):
                a=ax[j,k];part=m[(m.case==c)&(m.field==f)&(m.sigma==mm)&(m.ns>0)]
                for comp,col in zip(['n1','n2','n3','n4','high'],[grey,teal,navy,orange,'#182935']):
                    a.plot(part.ns/1e3,part[comp],'o--' if comp=='high' else 'o-',ms=4,color=col,
                       label='n ≥ 3 合计' if comp=='high' else 'n = '+comp[-1])
                a.set(title=labels[c]+'   /   '+(str(mm)+' mm' if mm else '无平滑'),yscale='log',xticks=[1.6,2.4,3.2,4.0])
                a.grid(alpha=.15,which='both')
                if j==3:a.set_xlabel('时间 (µs)')
                if k==0:a.set_ylabel('幅值 (%)')
        for k in range(3):
            l=min(a.get_ylim()[0] for a in ax[:,k]);r=max(a.get_ylim()[1] for a in ax[:,k])
            for a in ax[:,k]:a.set_ylim(l,r)
        page.legend(*ax[0,0].get_legend_handles_labels(),loc='outside lower center',ncols=5,frameon=False)
        page.savefig(fig/('modes_'+f+'.png'),dpi=175);plt.close(page)
    page,ax=plt.subplots(2,2,figsize=(13,8.3),layout='constrained')
    page.suptitle('磁通与磁力线返回   /   原始三维场',fontsize=18)
    for a,key,title in zip(ax.flat,['retain','both10','p90','major_tilt_deg'],
            ['中平面反向磁通保持率 (%)','正反向偏移均不超过 10 mm 的起点数（共 64 个）','完成一圈后较大偏移的第 90 百分位 (mm)','密度主轴相对 z 轴的倾角 (°)']):
        for c in cases:
            v=h[h.case==c];a.plot(v.ns/1e3,v[key],'o-',color=colors[c],label=labels[c])
        a.grid(alpha=.16);a.set(title=title,xlabel='时间 (µs)',xticks=[0,1.6,2.4,3.2,4])
        if key=='both10':a.set_ylim(0,67)
    page.legend(*ax[0,0].get_legend_handles_labels(),loc='outside lower center',ncols=4,frameon=False)
    page.savefig(fig/'retention.png',dpi=180);plt.close(page)
    page,ax=plt.subplots(1,2,figsize=(12.7,4.8),layout='constrained')
    page.suptitle('四阶幅值的对数增长率   /   两种时间窗口',fontsize=17)
    for a,win,title,col in [(ax[0],'physical','同一物理时间窗   2.4–4.0 µs','gamma_per_us'),(ax[1],'normalized','同一阿尔芬时间窗   2.269–3.524','gamma_tau')]:
        for j,c in enumerate(cases):
            vals=g[(g.case==c)&(g.window==win)&(g.component=='n4')]
            y=[vals[(vals.field==f)&(vals.sigma==w)][col].iloc[0] for f in ['B','N'] for w in [0,25,50]]
            a.bar(np.arange(6)+.21*(j-1.5),y,width=.20,label=labels[c],color=colors[c])
        a.axhline(0,color='k',lw=.6);a.set(title=title,ylabel='增长率 (1/µs)' if col=='gamma_per_us' else '增长率 × 阿尔芬时间')
        a.set_xticks(range(6),[v+'\n'+w for v in ['磁场','密度'] for w in ['原始','25 mm','50 mm']]);a.grid(alpha=.15,axis='y')
    page.legend(*ax[0].get_legend_handles_labels(),loc='outside lower center',ncols=4,frameon=False)
    page.savefig(fig/'growth.png',dpi=180);plt.close(page)
def main():
    m=combine('modes');h=combine('hist');g=rates(m)
    save(g,'growth'); save(layers(),'layers')
    ctrl=pd.read_csv(ref/'checkpoints.csv').query("job == 1449658")
    v=h[h.case=='Hill']
    assert (ctrl.time_ns.to_numpy()==v.ns.to_numpy()).all()
    recon=pd.DataFrame(dict(ns=v.ns,phi_error_mWb=v.flux.values-ctrl.flux_mWb.values,
               delta10=v.both10.values-ctrl.both_10mm.values,delta20=v.both20.values-ctrl.both_20mm.values,
               median_error_mm=v['median'].values-ctrl.median_mm.values))
    save(recon,'hill_check')
    print(recon.to_string(index=False))
    for field in ['B','N']:
        print(m[(m.field==field)&(m.ns==4000)].iloc[:,:11].round(5).to_string(index=False))
    print(h[h.case=='PEC'].iloc[:,:11].to_string(index=False))
    print(h[h.case=='PEC'][['flux','retain']].to_string(index=False))
    figs(m,h,g)
if __name__=='__main__':main()
