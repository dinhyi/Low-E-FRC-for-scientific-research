"""Independent curl form and curvature accounting on saved Q2 project modes."""
import numpy as np
from scipy.constants import mu_0 as mu
from fem import shape

def refine_null(g):
    """Split the null cell at R_O and refine its neighbours in a 3x2 patch."""
    dr,dz = g.rc/g.nr,g.eq.L/g.nz
    i0 = int(g.eq.ro/dr)
    i,j = np.indices((g.nr,g.nz)).reshape(2,-1)
    outside = (abs(i-i0)>1)|(j>1)
    h,v = np.polynomial.legendre.leggauss(24)
    pieces = []
    for i in range(i0-1,i0+2):
        cut = [-1,2*(g.eq.ro/dr-i)-1,1] if i==i0 else [-1,1]
        for j in (0,1):
            for l,u in zip(cut,cut[1:]):
                x = (u+l)/2+(u-l)*h/2
                y,x = np.tile(h,24),np.repeat(x,24)
                r,z = dr*(i+(1+x)/2),dz*(j+(1+y)/2)
                w = np.kron(v,v)*dr*dz*(u-l)/8*r
                n,nr,nz = shape(x,y)
                pieces.append((i,j,r,z,w,n,nr*2/dr,nz*2/dz))
    i,j,r,z,w,n,nr,nz = map(np.asarray,zip(*pieces))
    el = (2*i[:,None]+np.repeat(np.arange(3),3),2*j[:,None]+np.tile(np.arange(3),3))
    b = {k:a.reshape(r.shape) for k,a in g.eq.fields(r.ravel(),z.ravel()).items()}
    return (outside,el,r,w,n,nr,nz,b)

def decompose(mode, grid):
    """All contributions to omega² tau². Use only Jp, also in the magnetic square."""
    assert not mode.conformal
    b,r,w = grid.b,grid.r,grid.w
    br,bz,j = b['br'],b['bz'],b['jp']
    B2 = br*br+bz*bz
    assert np.min(B2)>0
    xe = mode.x[grid.el]
    a,t,c = (grid.N@xe).transpose(2,0,1)
    ar,tr,cr = (grid.Nr@xe).transpose(2,0,1)
    az,tz,cz = (grid.Nz@xe).transpose(2,0,1)
    # curl of (i eta Bz, -A, -i eta Br), using both mixed field derivatives
    A = a*bz-c*br
    qr = mode.n*t*br/r + az*bz+a*b['bzz']-cz*br-c*b['brz']
    qt = tz*bz+tr*br+t*(b['bzz']+b['brr'])
    qz = (mode.n*t*bz-A)/r-ar*bz-a*b['bzr']+cr*br+c*b['brr']
    div = (a-mode.n*t)/r+ar+cz
    M = np.sum(w*b['rho']*(a*a+t*t+c*c))
    def val(f):
        return np.sum(w*f)*mode.eq.tau**2/M
    direct = val((qr*qr+qt*qt+qz*qz)/mu + mode.G*b['p']*div**2+
                 j*(A*div+c*qr-a*qz))
    np.testing.assert_allclose(direct,mode.ev[0],atol=1e-8,rtol=0)
    np.testing.assert_allclose(M/mode.eq.rho_peak,1,atol=1e-9)
    if not hasattr(grid,'refined'):
        grid.refined = refine_null(grid)
    other,el,r2,w2,N,Nr,Nz,b2 = grid.refined
    def integral(br,bz,j,b,w,A,qr,qt,qz,div):
        B2 = br**2+bz**2
        BgradBr = br*b['brr']+bz*b['brz']
        BgradBz = br*b['bzr']+bz*b['bzz']
        return np.array([np.sum(w*x)*mode.eq.tau**2/M for x in (
            ((qr*bz-qz*br)**2/B2+qt**2)/mu,mode.G*b['p']*div**2,
            (qr*br+qz*bz-mu*j*A)**2/(mu*B2),
            -2*j*A*A*(bz*BgradBr-br*BgradBz)/B2**2)])
    total = integral(br,bz,j,b,w*other[:,None],A,qr,qt,qz,div)
    a,t,c = (N@mode.x[el]).transpose(2,0,1)
    ar,tr,cr = (Nr@mode.x[el]).transpose(2,0,1)
    az,tz,cz = (Nz@mode.x[el]).transpose(2,0,1)
    br,bz = b2['br'],b2['bz']
    A = a*bz-c*br
    qr = mode.n*t*br/r2+az*bz+a*b2['bzz']-cz*br-c*b2['brz']
    qt = tz*bz+tr*br+t*(b2['bzz']+b2['brr'])
    qz = (mode.n*t*bz-A)/r2-ar*bz-a*b2['bzr']+cr*br+c*b2['brr']
    div = (a-mode.n*t)/r2+ar+cz
    bend,sound,mag,curvature = total+integral(br,bz,b2['jp'],b2,w2,A,qr,qt,qz,div)
    return dict(curl_energy=direct,magnetic_bending=bend,gas_compression=sound,
                magnetic_compression=mag,pressure_curvature=curvature,
                curvature_remainder=direct-(bend+sound+mag+curvature),
                branch='near_zero' if abs(mode.ev[0])<1e-5 else
                       ('growing' if mode.ev[0]<0 else 'oscillating'))
