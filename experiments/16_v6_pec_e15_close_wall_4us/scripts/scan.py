"""Sweep integer axial box lengths and inverse wall matching."""
from solve16 import *
def scan():
 rows=[]
 for nz in [*range(144,321),360,400,480,640]:
  row=dict(Nz=nz,period_m=nz*.01)
  for mm in (456,460,472):
   g=natural(mm/1000,80,nz)
   row['rs_'+str(mm)]=g.rs
   row['err_'+str(mm)]=g.err
  rows.append(row)
  if nz%20==0:print(nz,row['rs_472']);save('lengths',rows)
 save('lengths',rows)
 rows=[]
 for nz in [144,152,160,168,176,184,200,216,240,280,320,400,480,640]:
  g=matched(80,nz)
  rows.append(dict(Nz=nz,period_m=nz*.01,rw_m=g.rw,gap=g.rw/a-1,rs_m=g.rs,err=g.err))
  save('matched',rows)
 rows=[]
 for nz in [144,160,240,320,640]:
  for mm in range(456,473):
   g=natural(mm/1000,80,nz)
   rows.append(dict(Nz=nz,rw_m=mm/1000,rs_m=g.rs,E=.60/g.rs,err=g.err))
  save('radii',rows)
if __name__=='__main__':scan()
