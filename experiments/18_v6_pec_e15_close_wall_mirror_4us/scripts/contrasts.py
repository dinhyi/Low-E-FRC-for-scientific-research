"""Signed, ordered configuration contrasts, not isolated causal effects."""
from process import *
def main():
 m=combine('modes');g=pd.read_csv(d/'growth.csv');h=combine('hist')
 rows=[]
 def diff(name,sub,col):
  y=sub.set_index('case')[col]
  a,b,c,z=[float(y[i]) for i in cases]
  rows.append(dict(metric=name,Hill03=a,Sphere17=b,PEC15=c,Near18=z,change15to18=z-c,pct15to18=100*(z/c-1) if c else np.nan,
   change03to17=b-a,change17to15=c-b,change03to15=c-a,
   pct03to17_of03=(b-a)/a*100 if a else np.nan,pct17to15_of03=(c-b)/a*100 if a else np.nan,
   pct_total_of03=(c-a)/a*100 if a else np.nan))
 for mm in (0,25,50):
  for field in ('B','N'):
   tag=field+'_'+str(mm)+'mm_'
   for ns in [1600,2400,3200,4000]:
    for k in ['n1','n2','n3','n4','high']:
     diff(tag+str(ns)+'_'+k,m.query('sigma==@mm and field==@field and ns==@ns'),k)
   for window in ['physical','normalized']:
    for col in ['gamma_per_us','gamma_tau']:
     diff(tag+window+'_'+col,g.query('component=="n4" and sigma==@mm and field==@field and window==@window'),col)
 for k in ['both10','both15','both20','median','p90','flux','retain','major_tilt_deg']:
  diff(k,h.query('ns==4000'),k)
 path=pd.read_csv(d/'path_lengths.csv',dtype={'u':str})
 for u in ['all','0.2']:
  for k in ['median_mm_per_m','p90_mm_per_m']:
   diff(u+'_'+k,path[(path.ns==4000)&(path.u==u)],k)
 a=pd.DataFrame(rows);save(a,'contrasts')
 print(a[a.metric.str.contains('^B_25mm_(?:1600_n4|2400_n4|4000_|normalized_gamma_tau)|^both|^0.2_')].round(4).to_string(index=False))
 f,ax=plt.subplots(1,3,figsize=(15,5.2),layout='constrained')
 for c in cases:
  v=m[(m.case==c)&(m.field=='B')&(m.sigma==25)&(m.ns>0)]
  ax[0].plot(v.ns/1000,v.n4,'o-',color=colors[c],label=labels[c])
  v=h[h.case==c];ax[1].plot(v.ns/1000,v.both10,'o-',color=colors[c])
  v=path[(path.u=='0.2')&(path.case==c)];ax[2].plot(v.ns/1000,v.median_mm_per_m,'o-',color=colors[c])
 ax[0].set_title('四阶磁扰动幅值 (%)   /   25 mm 平滑')
 ax[1].set_title('双向 10 mm 内返回的起点数（共 64 个）')
 ax[2].set_title('最外层每米路径的偏移中位数 (mm/m)')
 for i,u in enumerate(ax):
  u.set(xlabel='时间 (µs)',xticks=[0,1.6,2.4,3.2,4] if i else [1.6,2.4,3.2,4]);u.grid(alpha=.2)
 f.legend(*ax[0].get_legend_handles_labels(),loc='outside lower center',ncols=4,frameon=False)
 f.savefig(fig/'comparison.png',dpi=170)
if __name__=='__main__':main()
