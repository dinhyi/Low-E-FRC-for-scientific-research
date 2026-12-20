from process import *
w=pd.read_csv(d/'gate/wall.csv')
v=pd.read_csv(previous/'gate/wall.csv')
a=pd.read_csv(d/'gate/density.csv')
print(a.describe().to_string())
print('peak wall vs inner',w.wall_E.max(),w.inner_E.max(),(w.wall_E>w.inner_E).sum())
print('cut mean end',w.cut_nmean.iloc[-1],v.cut_nmean.iloc[-1])
f,axs=plt.subplots(2,2,figsize=(12,8),layout='constrained')
for ax,k,title,mult in zip(axs.flat,['wall_E','fluid_nmin','cut_nmin','cut_under'],['近壁 20 mm 内完整流体格最大电场 (kV/m)','完整流体格最低密度 ($10^{20}$ / m³)','柱内切割格最低密度 ($10^{20}$ / m³)','低于下限的柱内切割格数（各壁距总格数不同）'],[1e-3,1e-20,1e-20,1]):
 for c,b in [('Sphere',pd.read_csv(sphere/'gate/wall.csv')),('PEC',v),('Near',w)]:
  t,val=b.ns,b[k]
  if c=='Near' and k!='wall_E':
   t=a.step*.5;val=a['minimum' if k=='fluid_nmin' else k.replace('cut_nmin','cut_min')]
  ax.plot(t,val*mult,color=colors[c],label=labels[c],lw=1.6)
 if 'nmin' in k:ax.axhline(1,color=grey,ls=':')
 ax.set(title=title,xlabel='时间 (ns)');ax.grid(alpha=.18)
f.legend(*axs[0,0].get_legend_handles_labels(),loc='outside lower center',ncols=3,frameon=False)
f.savefig(fig/'gate_compare.png',dpi=170)
