"""Reproduce the 2-D equilibrium and check its sampled 10 mm Yee fields, without WarpX."""
import csv,json
from pathlib import Path
from screen import *
from scipy.optimize import brentq
from scipy.special import roots_legendre
out=Path(__file__).resolve().parents[1]/'results'
B03=2*ref.f0
m=Hill(1.5)
cases=[('03',ref,.8,B03),('L100',m,1.,B03),('L112',m,1.12,B03),('L120',m,1.2,B03),
       ('L100opt',m,1.,.383),('L112opt',m,1.12,.443),('L120natural',m,1.2,2*m.f0)]
def save(name,rows):
    with (out/(name+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def criterion(E,N):
    u=np.linspace(.02,.98,97)
    h=.4/N
    y=u[:,None]+h*np.arange(-2,3)
    t,w=roots_legendre(N)
    th=(t+1)*np.pi/2
    d=np.sqrt(1-y[...,None])
    xx=(1+d*np.cos(th))/2
    V=2*np.pi*a**3*E*(np.pi/2)*np.sum(w*(d*np.sin(th)/2)**2/np.sqrt(xx),axis=-1)
    l,b,c,f,g=V.T
    G=-(-l+16*b-30*c+16*f-g)/(h*(l-8*b+8*f-g))
    P=.6/(u+1/9)
    return u,G,P,G-P

def cfl(B,s):
    return 3*1.65*B*.5e-9/(mu*e*1e20*.01**2*s)

def scan(tag,model,L,B,N):
    h=a/N
    r,z,f,bz,br,j,je,g,mag,q=field(model,L,h,B)
    R,Z=np.ix_(r,z)
    p=dp*4*(R/a)**2*np.maximum(0,1-q*q)
    grad=np.gradient(p,h)
    grad[0][0,:]=0.;grad[1][:,0]=0.
    fr=(j-je)*1e6*bz
    fz=-(j-je)*1e6*br
    err=(fr-grad[0])**2+(fz-grad[1])**2
    def res(mask):
        return np.sqrt(np.sum(err*R*mask)/np.sum((fr**2+fz**2)*R*mask))
    phi=-2e3*np.pi*(r*r*f[:,0]).min()
    w=np.linspace(0,np.pi/2,401)
    rs=brentq(lambda x:model.free(x,0),.39,.41,xtol=1.e-14)
    zs=brentq(lambda y:model.free(0,y),.97*a*model.E,1.03*a*model.E,xtol=1.e-14)
    boundary=abs(model.free(a*np.cos(w),model.E*a*np.sin(w))).max()
    # F must not have another null outside the separatrix.
    assert f[q>1+1e-6].min()>0 and boundary<1e-10
    assert abs(f[-2:]-B/2).max()<1e-12 and abs(f[:,-2:]-B/2).max()<1e-12
    u,G,P,D=criterion(model.E,N)
    J0=model.bc*(4+model.E**-2)/mu/a/1e6
    interior=q<1-2*h/a
    ex=(q>1+2*h/a)&(q<1.3-2*h/a)
    return dict(case=tag,dx_mm=1000*h,E=model.E,L=L,rs=rs,zs=zs,phi_grid_mWb=phi,phi_mWb=model.phi,
        center_T=bz[0,0],B_uniform_T=2*model.f0,shape_T=model.h,B_far_T=B,Bmax_T=mag.max(),
        tau_us=model.tau,S_over_E=a*np.sqrt(mu*n*e**2/mp)/model.E,
        Dmin=D.min(),u_min=u[D.argmin()],J_MA_m2=abs(je).max(),grad_MA_m3=g.max(),
        rJ=r[np.unravel_index(abs(je).argmax(),je.shape)[0]],zJ=z[np.unravel_index(abs(je).argmax(),je.shape)[1]],
        force_all=res(True),force_inner=res(interior),vacuum_J_over_peak=abs(j[ex]).max()/J0,
        contour_F_err_T=boundary,hall8=cfl(mag.max(),8),hall10=cfl(mag.max(),10))

def curl(u,d):
    def diff(v,i):return (np.roll(v,-d,i)-v)/(.01*d)
    return [diff(u[k],j)-diff(u[j],k) for j,k in [(1,2),(2,0),(0,1)]]

def yee(tag,m,L,B):
    # first octant with four ghost cells, reflection-symmetric amplitudes
    h=.01;H=h/2
    axis=lambda n:np.arange(-4,n+5)*h
    X=np.ix_(axis(80),axis(80),axis(round(L/h)))
    x,y,z=X
    C=[t+H for t in X]
    core=(slice(4,-4),)*3
    A=[-y*m.F(np.hypot(x+H,y),z,L,B),x*m.F(np.hypot(x,y+H),z,L,B),0.*z]
    b=curl(A,1)
    V=m.V(np.hypot(*C[:2]),C[2])
    Hfield=[]
    for i in range(3):
        p=C.copy();p[i]=X[i]
        q=m.rho(np.hypot(*p[:2]),p[2])
        dv=(V-np.roll(V,1,axis=i))/h
        Hfield.append(np.where(q>1.15,(b[i]-dv)/mu,0.))
    J=curl(Hfield,-1);total=curl(b,-1)
    # average from edges to nodes and interpolate B to its own cell centres
    jj=[(u+np.roll(u,1,i))*.5e-6 for i,u in enumerate(J)]
    mag=np.sqrt(sum(u*u for u in jj))
    # vector Jacobian Frobenius norm, Cartesian components, includes azimuthal basis rotation
    gradient=np.sqrt(sum(t*t for u in jj for t in np.gradient(u,h)))
    match=max(abs((v/mu-u)[core])[m.rho(np.hypot(x,y),z)[core]>1.28].max() for u,v in zip(J,total))
    bmax=np.sqrt(sum(((u+np.roll(u,-1,i))*.5)**2 for i,u in enumerate(b)))[core].max()
    # scalar vacuum gradient independent of the screen
    R=.48;Z=.27;t=1e-5
    Br=-R*(m.free(R,Z+t)-m.free(R,Z-t))/(2*t)
    Bz=2*m.free(R,Z)+R*(m.free(R+t,Z)-m.free(R-t,Z))/(2*t)
    vcheck=max(abs((m.V(R+t,Z)-m.V(R-t,Z))/(2*t)-Br),abs((m.V(R,Z+t)-m.V(R,Z-t))/(2*t)-Bz))
    assert vcheck<1e-7 and match<1e-5
    return dict(case=tag,J_node_MA_m2=mag[core].max(),grad_MA_m3=gradient[core].max(),B_cc_T=bmax,
        exterior_J_error_A_m2=match,V_check_T=vcheck,hall8=cfl(bmax,8),hall10=cfl(bmax,10))
if __name__=='__main__':
    rows=[]
    for c in cases:
        for N in [160,320]:
            v=scan(*c,N);rows.append(v)
            print(c[0],N,*['%.7g'%v[k] for k in ['phi_grid_mWb','J_MA_m2','grad_MA_m3','force_all','force_inner','Dmin','hall8']])
    save('equilibria',rows)
    np.savetxt(out/'criterion.csv',np.array(criterion(1.5,320)).T,delimiter=',',header='u,G,P,D',comments='')
    ys=[]
    for c in cases:
        v=yee(*c);ys.append(v);print(v['case'],v['J_node_MA_m2'],v['grad_MA_m3'],v['exterior_J_error_A_m2'])
    save('yee',ys)
    for seq in [rows[1::2],ys]:
        x,y=seq[0],seq[3]
        assert all(y[k]<x[k] for k in x if k.startswith(('J_','grad_')))
    assert max(abs(criterion(1,160)[3]-criterion(1.5,320)[3]))<.001
    print('PASS')

