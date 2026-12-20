from process import *
a=combine('modes')
b=pd.read_csv(d/'common_refs.csv')
cmp=pd.concat([b,a[a.case=='Near'][b.columns]],ignore_index=True)
assert len(cmp)==120 and not cmp.duplicated(['case','ns','field','sigma']).any()
ix=['case','sigma','field','ns']
x=a.set_index(ix).sort_index();y=cmp.set_index(ix).sort_index()
assert x.index.equals(y.index)
assert np.allclose(x.xs(0,level='sigma').n4,y.xs(0,level='sigma').n4,atol=1e-8)
save(cmp,'common_modes')
v=rates(cmp)
save(v,'common_growth')
rr=rates(a)
out=[]
for mm in (0,25,50):
 for name,q in [('own',a),('common',cmp)]:
  g=(rr if name=='own' else v)
  dat=q.query('field=="B" and sigma==@mm')
  row=dict(mask=name,sigma=mm)
  for ns in [1600,2400,4000]:
   z=dat[dat.ns==ns].set_index('case').n4
   row['B4_change_pct_'+str(ns)]=100*(z.Near/z.PEC-1)
  for win in ['physical','normalized']:
   z=g.query('field=="B" and sigma==@mm and component=="n4" and window==@win').set_index('case').gamma_tau
   row[win+'_15']=z.PEC;row[win+'_18']=z.Near;row[win+'_pct']=100*(z.Near/z.PEC-1)
  out.append(row)
o=pd.DataFrame(out);save(o,'sensitivity');print(o.round(5).to_string(index=False))
