"""Independent lattice check of both outer-current prescriptions and the inner force law."""
import json
import numpy as np
from hill import Hill, MU, Q


def check(m, cells):
    d = 2*m.half_box/cells
    origin = -m.half_box + d*np.arange(cells)
    grid = np.ix_(origin,origin,origin)
    h = d/2
    def forward(values, i):
        return (np.roll(values,-1,axis=i)-values)/d
    def backward(values, i):
        return (values-np.roll(values,1,axis=i))/d
    def curl(vectors, deriv):
        return [deriv(vectors[(i+2)%3],(i+1)%3)-deriv(vectors[(i+1)%3],(i+2)%3)
                for i in range(3)]
    def stagger(mask):
        return tuple(v + h*inc for v,inc in zip(grid,mask))
    def norm(x,y,z):
        return np.sqrt(x*x+y*y+z*z)
    def scalar(x,y,z):
        return m.bc*z*(2+(m.radius/np.maximum(m.radius,norm(x,y,z)))**3)/3
    # Subtract the uniform part analytically before periodizing A.
    def fluct(x,y,z):
        return m.potential_factor(np.hypot(x,y),z)-m.bc/3
    edges=[stagger([i==j for j in range(3)]) for i in range(3)]
    faces=[stagger([i!=j for j in range(3)]) for i in range(3)]
    A=[-edges[0][1]*fluct(*edges[0]),edges[1][0]*fluct(*edges[1]),np.zeros((cells,)*3)]
    B=curl(A,forward)
    B[2] += 2*m.bc/3
    J=[v/MU for v in curl(B,backward)]
    cut=(m.radius+m.screen_start)/2
    J_mask=[np.where(norm(*edge)>cut,j,0) for j,edge in zip(J,edges)]
    # Evaluate the face scalar gradient with its analytic continuation across
    # the seam. H itself is nonperiodic there, but its curl vanishes at the seam.
    def H(i,face):
        x,y,z=face
        shift = [(h if k==i else 0) for k in range(3)]
        plus=tuple(v+s for v,s in zip(face,shift))
        minus=tuple(v-s for v,s in zip(face,shift))
        grad=(scalar(*plus)-scalar(*minus))/d
        return np.where(norm(x,y,z)>cut,(B[i]-grad)/MU,0)
    current = curl([H(i,f) for i,f in enumerate(faces)],backward)
    for i,j in enumerate(current):
        # On an edge on the low box face, the analytic uniform field and
        # scalar gradient have exactly zero curl using continued ghost data.
        for k in range(3):
            if k!=i:
                sl=[slice(None)]*3
                sl[k]=0
                j[tuple(sl)]=0
    def relative_div(v):
        return np.max(abs(sum(backward(u,i) for i,u in enumerate(v))))*d/max(np.max(abs(u)) for u in v)
    inner_current=max(np.max(abs(v[norm(*edge)<m.radius])) for edge,v in zip(edges,current))
    outside=max(np.max(abs((u-v)[norm(*edge)>m.screen_start])) for edge,u,v in zip(edges,J,current))
    vals=dict(cells=cells, dx_m=d, max_div_B_Tpm=np.max(abs(sum(forward(b,i) for i,b in enumerate(B)))),
              relative_div_J_cut=relative_div(J_mask), relative_div_J_curl=relative_div(current),
              max_external_current_inside_Am2=inner_current,
              max_uncompensated_current_beyond_screen_start_Am2=outside)
    if vals["relative_div_J_curl"]>1.e-10 or inner_current>1.e-6 or outside>1.e-4:
        raise ArithmeticError(vals)
    return vals


def check_interior(m):
    # Direct analytic curl, independent numerical gradient of p_i+p_e.
    r,z=np.meshgrid(np.linspace(.001,.395,101),np.linspace(-.39,.39,151))
    keep=np.hypot(r,z)<m.radius-1e-4
    r,z=r[keep],z[keep]
    br=-m.bc*r*z/m.radius**2
    bz=m.bc*((2*r*r+z*z)/m.radius**2-1)
    j=-5*m.bc*r/(MU*m.radius**2)
    h=1.e-6
    p=lambda r,z: Q*(m.ti+m.te)*m.density(r,z)
    gr=(p(r+h,z)-p(r-h,z))/(2*h)
    gz=(p(r,z+h)-p(r,z-h))/(2*h)
    err=np.linalg.norm([gr-j*bz,gz+j*br])/np.linalg.norm([gr,gz])
    if err>1.e-8:
        raise ArithmeticError(err)
    return err


if __name__=="__main__":
    m=Hill()
    report=dict(model=m.report(), analytic_force_error_L2=check_interior(m),
                lattice=[check(m,n) for n in (48,64,96)])
    with open("validation.json","w") as f:
        json.dump(report,f,indent=2)
    print(json.dumps(report,indent=2))

