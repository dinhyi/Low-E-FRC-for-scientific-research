"""Show the original angular signal on a fixed plane, without imposing any symmetry."""
import argparse
import numpy as np
from scipy.ndimage import map_coordinates

from cases4 import OUT
from extensions import plan,rotation
from data import cube,write_csv
from measure import smooth
from plots4 import save,plt,heading,INK,MUTED,GRID,TEAL,ORANGE,BLUE
from matplotlib.colors import LinearSegmentedColormap


def plane(t,z=.15):
    a,b0 = cube(t,0)
    axis,b = cube(t,1600)
    np.testing.assert_array_equal(a,axis)
    matrix = rotation(t)
    if matrix is None:
        matrix = np.eye(3)
    # Delta of B projected along the original FRC axis in the lab frame.
    dx = axis[1]-axis[0]
    value = 1000*np.einsum("i,i...->...",matrix[:,2],b[:3]-b0[:3])
    value = smooth(value[None,...],dx,50)[0]
    def sample(x,y):
        xyz = np.stack(np.broadcast_arrays(x,y,z))
        indices = (np.einsum("ij,j...->i...",matrix,xyz)-axis[0])/dx
        return map_coordinates(value,indices,order=1,mode="constant",cval=np.nan)

    edge = np.sqrt(.4**2-z*z)
    r = np.linspace(0,edge,501)
    phi = 2*np.pi*np.arange(720)/720
    average = sample(r[:,None]*np.cos(phi),r[:,None]*np.sin(phi)).mean(axis=1)
    x = np.linspace(-.4,.4,501)
    xx,yy = np.meshgrid(x,x)
    radius = np.hypot(xx,yy)
    img = sample(xx,yy)-np.interp(radius,r,average)
    img[radius>edge] = np.nan
    ring = .31
    signal = sample(ring*np.cos(phi),ring*np.sin(phi))
    signal -= signal.mean()
    if not np.isfinite(img[radius<=edge]).all() or not np.isfinite(signal).all():
        raise ValueError("Insufficient coverage")
    return img,edge,ring,phi,signal


def section(profile,n):
    base = f"{profile}{n}"
    name = base if n!=96 else profile+"96_1600"
    data = [plane(plan()[key]) for key in (name,base+"_body")]
    maximum = max(np.nanmax(abs(d[0])) for d in data)
    scale = 5*np.ceil(maximum/5)
    colors = LinearSegmentedColormap.from_list("signed",["#093950","#007a9a","#9cced6",
                                         "#faf9ef","#eac094","#d46027","#7f1f14"])
    fig = plt.figure(figsize=(13.6,10.1))
    label = "平滑平衡" if profile=="smooth" else "Hill 基准"
    heading(fig,"静态 FRC    /    第四轮     横截面",
         "从同一个横截面，直接看一圈有几次起伏",
         f"{label}   ·   {n}³   ·   1.60 µs      沿各自的 FRC 轴，从中心向前 15 cm 取截面。轴向磁场先减去初始值，再减去同半径的周向平均。")
    table = []
    height = max(abs(d[4]).max() for d in data)*1.24
    for i,(img,edge,ring,phi,signal) in enumerate(data):
        center = [.273,.735][i]
        ax = fig.add_axes([center-.132,.37,.264,.355])
        im = ax.imshow(img,origin="lower",extent=(-.4,.4,-.4,.4),vmin=-scale,vmax=scale,
                       cmap=colors,interpolation="none")
        ax.set_aspect("equal")
        ax.add_patch(plt.Circle((0,0),edge,fill=False,color=MUTED,lw=.8))
        ax.add_patch(plt.Circle((0,0),ring,fill=False,color=INK,lw=.95,ls=(0,(4,3))))
        ax.plot(ring,0,marker="o",color=INK,mec="white",ms=6)
        ax.text(edge+.012,0,"0°",ha="left",va="center",color=INK,fontsize=10)
        ax.text(0,.386,"90°",ha="center",va="bottom",color=INK,fontsize=10)
        ax.axis("off")
        title = ["平衡轴沿网格轴","平衡轴沿体对角线"][i]
        ax.set_title(title,pad=11,fontsize=16)
        line = fig.add_axes([center-.184,.125,.368,.19])
        line.axhline(0.,lw=.9,color=GRID)
        line.set_axisbelow(True)
        line.grid(axis="x",lw=.8,color=GRID)
        k = (4,3)[i]
        fk = np.fft.rfft(signal,norm="forward")
        part = 2*np.real(fk[k]*np.exp(1j*k*phi))
        deg = np.r_[np.rad2deg(phi),360]
        line.plot(deg,np.r_[signal,signal[0]],lw=2.5,color=INK,label="虚线圆上的磁场变化")
        line.plot(deg,np.r_[part,part[0]],lw=1.7,ls="--",color=[ORANGE,TEAL][i],label=f"其中的 n = {k} 分量")
        line.set(xlim=(0,360),ylim=(-height,height),xticks=np.arange(0,361,60),xlabel="绕轴方位角（°）")
        if i==0:
            line.set_ylabel("磁场变化（mT）")
        line.legend(ncol=2,loc="lower center",bbox_to_anchor=(.5,1.),fontsize=10.3)
        for j,angle in enumerate(np.rad2deg(phi)):
            table.append(dict(case=[name,base+"_body"][i],z_m=.15,r_m=ring,angle_deg=angle,
                         B_parallel_mT=signal[j],B_component_mT=part[j],n=k))
        print(title,"peak",round(abs(signal).max(),2),"n=1..6 mT",np.round(2*abs(fk[1:7]),2))
    side = fig.add_axes([.492,.423,.013,.239])
    c = fig.colorbar(im,cax=side)
    c.outline.set_visible(False)
    side.set_title("mT",fontsize=11,pad=9)
    write_csv(OUT/("section_"+base+".csv"),table)
    save(fig,"section_"+base,
         "采用 5 cm 高斯平滑，两图使用同一色标。虚线圆的半径为 31 cm，实心圆点为起点。单个圆周只用于示意，主要结论取自完整球形区域内的三个磁场分量。")


if __name__=="__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--profile",default="smooth",choices=["smooth","hill"])
    cli.add_argument("--n",type=int,default=64,choices=[64,80,96])
    args = cli.parse_args()
    section(args.profile,args.n)
