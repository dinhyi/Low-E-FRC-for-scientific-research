"""Local rendering only. Run from any directory with the warpx-env Python."""
from pathlib import Path
import sys,os,shutil,subprocess,hashlib
import numpy as np
import pandas as pd
from PIL import Image
base=Path(__file__).resolve().parents[1]
src=base/'results/evolution'
out=base/'fig/evolution'
out.mkdir(exist_ok=True,parents=True)
os.environ['MPLCONFIGDIR']=str(base/'private/mpl')
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,Normalize,AsinhNorm
from matplotlib.patches import Circle
from matplotlib.lines import Line2D
from matplotlib.collections import LineCollection
from matplotlib import patheffects as pe
from matplotlib.ticker import FuncFormatter
ink='#132f43'; dim='#446374';accent='#00756e';coral='#bf431e'
mpl.rcParams.update({'font.family':'Microsoft YaHei','font.size':12,'axes.unicode_minus':False,
 'text.color':ink,'axes.labelcolor':dim,'axes.edgecolor':'#b7c8cb','xtick.color':dim,'ytick.color':dim,
 'xtick.labelsize':10,'ytick.labelsize':10,'axes.linewidth':.65,'xtick.major.size':3,'ytick.major.size':3,
 'xtick.direction':'out','ytick.direction':'out','mathtext.fontset':'stix','figure.facecolor':'white'})
h=pd.read_csv(base/'results/history.csv')
T=h.ns.to_numpy()/1000
assert np.allclose(T,[0,1.6,2.4,3.2,4,5,6,7,8])
for line in (src/'SHA256SUMS').read_text().splitlines():
    digest,name=line.split()
    assert hashlib.sha256((src/name).read_bytes()).hexdigest()==digest
data=[]
for i,t in enumerate(T):
    with np.load(src/('slice%d.npz'%round(t*2000))) as d:
        s=dict(d)
    assert s['step']==round(t*2000) and s['job']==(1479080 if i<=4 else 1479898)
    assert abs(s['flux']-h.flux[i])<1e-5
    assert np.isclose(s['E_25'],h.E_25[i],atol=1e-4)
    if i!=4:assert np.isclose(s['Emax_Vm'],h.Emax_Vm[i])
    if 'lines' in s:
        f=next(base.parent.glob('19_*/results/Long_lines.csv')) if i<=4 else base/'results/Life_lines.csv'
        lines=pd.read_csv(f)
        pos=lines[(lines.ns==t*1000)&(lines.direction==1)]
        dx=np.linalg.norm(s['lines'][:,0]-s['lines'][:,-1],axis=1)*1000
        assert np.array_equal(pos.distance_mm.notna(),s['back'].astype(bool))
        good=pos.distance_mm.notna()
        assert np.allclose(dx[good],pos.distance_mm[good],atol=.005)
    data.append(s)
x,z,r=[data[0][k] for k in ('x','z','r')]
def cmap(cols):return LinearSegmentedColormap.from_list('frc',cols,N=1024)
cm=[cmap(['#0c1c39','#153959','#10587b','#007b8a','#1b9e92','#6abc8d','#b3d686','#f1dc71','#ffedaa','#fffce1']),
 cmap(['#092459','#15508a','#3388b6','#8ac5d7','#f7f7f4','#f7b68d','#e56b42','#b42f2a','#681127']),
 cmap(['#101931','#373468','#625094','#ab4b80','#e26854','#fcad46','#fff6ad'])]
norm=[Normalize(0,2.2),AsinhNorm(.045,vmin=-.65,vmax=.65),AsinhNorm(.04,vmin=0,vmax=.7)]
ticks=[[0,.2,.5,1,1.5,2,2.2],[-.65,-.3,-.1,-.03,0,.03,.1,.3,.65],[0,.02,.05,.1,.2,.4,.7]]
labels=['离子密度    /    $10^{21}$ m$^{-3}$','轴向磁场变化    /    T','电场强度    /    MV/m']
def bar(f,j,rect,fs=11):
    a=f.add_axes(rect)
    b=f.colorbar(mpl.cm.ScalarMappable(norm[j],cm[j]),cax=a,orientation='horizontal',ticks=ticks[j],
                 format=FuncFormatter(lambda v,k:('%g'%v).replace('-','−')))
    b.minorticks_off();b.outline.set_linewidth(.4)
    a.tick_params(labelsize=fs-1,pad=3)
    a.set_title(labels[j],fontsize=fs,color=dim,pad=6)
def head(f,num,title,subtitle):
    f.text(.047,.96,'F R C     /     20     +     '+num,color=accent,fontsize=11,weight='bold',va='center')
    f.text(.953,.96,'周期盒      $E_0$ = 1.50      /      0 – 8 µs',ha='right',color=dim,fontsize=11,va='center')
    f.add_artist(Line2D([.047,.953],[.942,.942],transform=f.transFigure,color='#acbfca',lw=.7))
    f.text(.047,.915,title,fontsize=23,weight='bold',va='center')
    f.text(.047,.877,subtitle,fontsize=12,color=dim,va='center')
def save(f,name):
    f.savefig(out/(name+'.png'),dpi=220)
    plt.close(f)
def axis(a,limx,limy,xx,yy,labels=True):
    a.set(xlim=(-limx,limx),ylim=(-limy,limy),aspect='equal')
    for axis,L in [(a.xaxis,limx),(a.yaxis,limy)]:
        axis.set_ticks(np.arange(-2,3)*(.4 if L>=.8 else .3 if L>.61 else .2))
    if labels:
        a.set_xlabel(xx+' (m)',labelpad=2,fontsize=11);a.set_ylabel(yy+' (m)',labelpad=2,fontsize=11)
    else:a.set_xticks([]);a.set_yticks([])
def plane(a,i,k,mini=False):
    s=data[i]
    if k in (0,1):
        v=s['nxy'] if k==0 else s['bxy']-data[0]['bxy']
        a.imshow(v.T,extent=(-.8,.8,-.8,.8),origin='lower',cmap=cm[k],norm=norm[k],interpolation='nearest')
        if k==0:
            c=a.contour(x,x,s['bxy'].T,[0],colors='#ff684c',linewidths=1.12)
            c.set_path_effects([pe.withStroke(linewidth=1.95,foreground='#331827')])
        a.add_patch(Circle((0,0),.4,fill=False,color='white' if k==0 else '#293745',ls=(0,(4,4)),lw=.85,alpha=.86 if k==0 else .62))
        axis(a,.48,.48,'x','y',not mini)
    else:
        m=s['nxz'];b=s['bxz']
        rr=np.r_[-r[:0:-1],r];p=np.concatenate((s['psi'][:0:-1],s['psi']))
        def orient(v):return v.T if mini else v
        a.imshow(orient(m),extent=((-0.8,.8,-1.2,1.2) if mini else (-1.2,1.2,-.8,.8)),origin='lower',cmap=cm[0],norm=norm[0],interpolation='nearest')
        a.contour(*((rr,z) if mini else (z,rr)),orient(p),[-80,-60,-40,-20],linewidths=.8,colors='#08213a',linestyles='solid')
        a.contour(*((rr,z) if mini else (z,rr)),orient(p),[0],linewidths=1.1,colors='white',linestyles='dashed')
        c=a.contour(*((x,z) if mini else (z,x)),orient(b),[0],colors='#ff634e',linewidths=.95)
        c.set_path_effects([pe.withStroke(linewidth=1.6,foreground='#46172a')])
        if mini:axis(a,.55,.82,'x','z',False)
        else:axis(a,.82,.48,'z','x')
def panels(k):
    mer=k==2
    f=plt.figure(figsize=(18,13.5) if mer else (14,17))
    head(f,'0'+str(k+1),['中平面离子密度与轴向场反转','中平面轴向磁场相对初态的变化','子午面离子密度与极向磁通'][k],
         ['z = 0     /     白虚线为初始分离面半径 0.40 m，红线为各时刻 $B_z$ = 0。右上角标注双向返回偏移均不超过 10 mm 的起点数。',
          'z = 0     /     Δ$B_z$ = $B_z$(t) − $B_z$(0)    ·    虚线为初始分离面。右上角为核心磁场四阶幅值（25 mm 平滑），切片未平滑。',
          'y = 0     /     红线为切面 $B_z$ = 0，白虚线为零磁通，深色线为 −20、−40、−60、−80 mWb。磁通按器壁轴方位平均，右上角给出拉长比。'][k].replace('器壁轴','装置轴'))
    for i,t in enumerate(T):
        row,col=divmod(i,3)
        w=.267 if not mer else .276
        H=w*f.get_figwidth()/f.get_figheight()*(.96/1.64 if mer else 1)
        left=(.075 if not mer else .064)+col*(.316 if not mer else .318)
        top=.831-row*(.248 if not mer else .238)
        a=f.add_axes([left,top-H,w,H]);plane(a,i,k)
        a.tick_params(labelsize=11)
        a.text(0,1.032,f'{t:.1f} µs',transform=a.transAxes,fontsize=15,weight='bold')
        a.text(1,1.032,[f'{h.both10[i]} / 64',f'n = 4    {h.B25_n4[i]:.2f}%',f'E = {h.E_25[i]:.3f}'][k],transform=a.transAxes,ha='right',fontsize=12,color=accent)
        if col:a.set_ylabel('');a.tick_params(labelleft=False)
        if row<2:a.set_xlabel('');a.tick_params(labelbottom=False)
    bar(f,k%2,[.22,.042,.56,.012],13)
    save(f,['midplane_density_9frames','midplane_dBz_9frames','meridional_9frames'][k])

def electric():
    f=plt.figure(figsize=(16,16))
    head(f,'04','核心近轴强电场与外围屏蔽区','上排 z = 45 mm，下排 y = 5 mm，两切面均穿过 7 µs 峰值格。白虚线为屏蔽区内缘，图上方数值为该帧三维场极值。')
    for i in [6,7,8]:
        s=data[i];l=.064+.31*(i-6)
        f.text(l,.842,f'{T[i]:.1f} µs',weight='bold',fontsize=16)
        f.text(l+.268,.843,'峰值 %.3f   /   外围 %.3f'%(s['Emax_Vm']/1e6,s['shell_Emax']/1e6),ha='right',fontsize=11,color=accent)
        for j in range(2):
            a=f.add_axes([l,.563 if j==0 else .323,.268,.268 if j==0 else .17867])
            u=np.linspace(0,2*np.pi,401)
            R=np.sqrt(.52**2-(.005 if j else .045/1.5)**2)
            v=s['exz'] if j else s['exy'].T
            a.imshow(v,cmap=cm[2],norm=norm[2],extent=(-1.2,1.2,-.8,.8) if j else (-.8,.8,-.8,.8),origin='lower',interpolation='nearest')
            a.plot((1.5 if j else 1)*R*np.cos(u),R*np.sin(u),ls=(0,(4,4)),color='white',lw=.85,alpha=.77)
            if j:axis(a,.9,.6,'z','x')
            else:axis(a,.6,.6,'x','y')
            if i==7:
                pt=(.045 if j else .005,.005)
                a.scatter(*pt,s=135,edgecolor='#fff6c3',facecolor='none',lw=1.3)
                a.annotate('0.683 MV/m',xy=pt,xytext=(.16,.84),textcoords='axes fraction',arrowprops=dict(arrowstyle='-',color='white',lw=1.2,shrinkB=9),color='white',weight='bold',fontsize=12,bbox=dict(boxstyle='round,pad=.2',fc=ink,ec='none',alpha=.85))
    bar(f,2,[.28,.233,.44,.011],12)
    a=f.add_axes([.085,.059,.85,.105])
    v=np.loadtxt(base/'results/extrema.txt');time=v[:,0]/2000;y=v[:,5]/1e6
    peak=y.argmax()
    assert abs(y[peak]-.96056)<.00001 and time[peak]==6.9345
    assert np.isclose(data[7]['exy'][80,80],data[7]['exz'][80,124]) and np.isclose(data[7]['exy'][80,80],y[14000],atol=1e-4)
    a.plot(time,y,color='#285677',lw=.8)
    a.plot(T[6:],h.shell_Emax[6:]/1e6,'o',c=accent,ms=6,zorder=4)
    a.axhline(.5,color=coral,ls='--',lw=1)
    a.text(5.96,.545,'警戒值 0.5',color=coral,fontsize=10)
    a.scatter(time[peak],y[peak],color=coral,zorder=3)
    a.annotate('6.9345 µs   /   0.961 MV/m，未记录位置',xy=(time[peak],y[peak]),xytext=(6.05,1.02),color=coral,arrowprops=dict(arrowstyle='-',color=coral),fontsize=11)
    a.set(xlim=(5.95,8.05),ylim=(0,1.18),xlabel='时间 (µs)',ylabel='|E|  (MV/m)',xticks=np.arange(6,8.1,.25),yticks=[0,.5,1])
    a.spines[['top','right']].set_visible(False)
    a.set_title('全局逐步峰值（蓝线）与外围快照峰值（绿点）',loc='left',fontsize=12,pad=9,weight='bold')
    a.set_title('7 µs 峰值格心    (5, 5, 45) mm',loc='right',fontsize=11,pad=9,color=dim)
    save(f,'core_efield_7us')

def lines3():
    f=plt.figure(figsize=(16,14))
    head(f,'05','三维磁力线的单圈轨迹','同一正交投影视角    /    每个初始磁通层显示 4 个等角起点的正向轨迹，圆点为起点。右侧数字统计全部 64 个起点的双向返回。')
    colors=['#1253a1','#00887f','#cf7912','#ad3861']
    # Orthographic camera looking down onto the axis; depth-sort every segment.
    a,b=np.deg2rad([29,27])
    u=np.array([0,-np.sin(a),np.cos(a)])
    v=np.array([np.cos(b),-np.sin(b)*np.cos(a),-np.sin(b)*np.sin(a)])
    M=np.stack((u,v,np.cross(u,v)),axis=1)
    for j,i in enumerate([0,4,6,8]):
        left=.047+.468*(j%2);top=.806-.359*(j//2)
        ax=f.add_axes([left,top-.306,.438,.306])
        ax.set(xlim=(-.742,.742),ylim=(-.462,.462),aspect='equal')
        ax.axis('off')
        ax.set_facecolor('#f5f8f9')
        f.text(left,top+.016,f'{T[i]:.1f} µs',size=18,weight='bold')
        f.text(left+.434,top+.018,'10 mm 内返回    %d / 64'%h.both10[i],size=13,color=accent,ha='right')
        f.add_artist(Line2D([left,left+.434],[top+.005]*2,color='#ccd8df',lw=.7,transform=f.transFigure))
        ax.plot(*np.stack([-.7*M[2,:2],.7*M[2,:2]]).T,ls='--',lw=.9,color='#aebfc8',zorder=0)
        seg=[];col=[]
        for k in range(0,64,4):
            p=data[i]['lines'][k]@M
            ax.scatter(*p[0,:2],s=14,color=colors[k//16],edgecolor='white',lw=.5,zorder=4)
            w=np.stack([p[:-1],p[1:]],axis=1)
            w=w[np.linalg.norm(w[:,0]-w[:,1],axis=1)>1e-6]
            seg.extend(w)
            col.extend([mpl.colors.to_rgb(colors[k//16])]*len(w))
        w=np.array(seg);order=w[:,:,2].mean(1).argsort()
        depth=w[order,:,2].mean(1)
        shade=np.clip(.76+depth*.72,.35,1)[:,None]
        lc=LineCollection(w[order,:,:2],colors=1-(1-np.array(col)[order])*shade,linewidths=1.67,capstyle='round')
        ax.add_collection(lc)
        for axis,d in zip('xyz',M[:,:2]):
            o=np.array([-.604,-.344])
            ax.annotate('',xy=o+d*.09,xytext=o,arrowprops=dict(arrowstyle='->',lw=.95,color=dim,shrinkA=0,shrinkB=0))
            ax.text(*(o+d*.12),axis,ha='center',va='center',fontsize=10,color=dim)
        ax.plot([.45,.65],[-.406]*2,c=dim,lw=1.6)
        ax.text(.55,-.387,'0.20 m',size=10,ha='center',color=dim)
    f.text(.132,.084,'初始磁通层',weight='bold',fontsize=13)
    for j,c in enumerate(colors):
        l=.268+.152*j
        f.add_artist(Line2D([l,l+.033],[.09]*2,transform=f.transFigure,lw=3,color=c))
        f.text(l+.043,.084,['20%','40%','60%','80%'][j],color=c,weight='bold',size=13)
    f.text(.5,.038,'从中平面内侧起步，沿瞬时三维磁场追踪至完成一圈或达到追踪上限。投影中线条相交不能证明磁重联。',ha='center',color=dim,size=12)
    save(f,'fieldlines_3d_compare')

def movie():
    frames=[]
    durations=[round(s*1500) for s in np.diff(T)]+[2400]
    for i,t in enumerate(T):
        f=plt.figure(figsize=(16,9),dpi=120)
        f.text(.037,.919,'周期盒 FRC 的八微秒演化',weight='bold',size=24)
        f.text(.963,.927,f'实验 19 + 20     /     三维场快照    {i+1:02d}  ·  09',color=accent,ha='right',size=14,weight='bold')
        f.add_artist(Line2D([.037,.963],[.89,.89],transform=f.transFigure,color='#b2c5cb',lw=1))
        for k,(l,w,name) in enumerate([(.037,.246,'中平面   /   离子密度'),(.312,.246,'中平面   /   轴向磁场变化'),(.587,.376,'子午面   /   离子密度与磁通')]):
            f.text(l,.838,name,size=15,weight='bold')
            H=w*16/9*(1 if k<2 else .96/1.64)
            ax=f.add_axes([l,.588-H/2,w,H])
            plane(ax,i,k)
            ax.set_xticks([]);ax.set_yticks([]);ax.set_xlabel('');ax.set_ylabel('')
            ax.text(.04,.938,'y ↑   x →' if k<2 else 'x ↑   z →',color='white' if k!=1 else ink,transform=ax.transAxes,size=10,weight='bold',va='center')
            ax.plot([.21,.41] if k<2 else [.55,.75],[-.421]*2,color=ink if k==1 else 'white',lw=1.7)
            ax.text(.31 if k<2 else .65,-.395,'0.2 m',ha='center',color=ink if k==1 else 'white',fontsize=10)
        bar(f,0,[.043,.288,.235,.014],11)
        bar(f,1,[.319,.288,.233,.014],11)
        f.text(.59,.318,'红线   $B_z$ = 0      /      白虚线   零磁通      /      深色线   负磁通',color=dim,size=12)
        f.text(.59,.265,'方位平均磁通轮廓      ·      拉长比   %.2f'%h.E_25[i],color=dim,size=12)
        f.add_artist(mpl.patches.Rectangle((0,0),1,.213,transform=f.transFigure,color=ink))
        for l,key,val in zip([.04,.258,.492,.751],['模拟时刻','捕获磁通保持率','四阶磁扰动   /   25 mm','双向返回   /   10 mm 内'],
                    [f'{t:.1f} µs',f'{h.retain[i]:.2f}%',f'{h.B25_n4[i]:.2f}%',f'{h.both10[i]} / 64']):
            f.text(l,.154,key,color='#b1cbd4',size=13)
            f.text(l,.075,val,color='white',size=24,weight='bold')
        f.add_artist(Line2D([.04,.96],[.037]*2,lw=2,transform=f.transFigure,color='#385569'))
        f.add_artist(Line2D([.04,.04+t*.115],[.037]*2,lw=2,transform=f.transFigure,color='#53d4bb'))
        for ti in T:
            f.add_artist(Line2D([.04+ti*.115],[.037],marker='o',ms=7 if t==ti else 3,color='#66e7ce' if ti<=t else '#90a7b3',transform=f.transFigure))
        f.canvas.draw()
        frames.append(Image.fromarray(np.asarray(f.canvas.buffer_rgba())[:,:,:3].copy()))
        plt.close(f)
    gif=out/'evolution_8us.gif'
    small=[v.resize((1440,810),Image.Resampling.LANCZOS) for v in frames]
    sheet=Image.new('RGB',(3*480,3*270))
    for i,v in enumerate(small):sheet.paste(v.resize((480,270)),(480*(i%3),270*(i//3)))
    palette=sheet.quantize(colors=256,method=Image.Quantize.MEDIANCUT)
    imgs=[v.quantize(palette=palette,dither=Image.Dither.NONE) for v in small]
    imgs[0].save(gif,save_all=True,append_images=imgs[1:],duration=durations,loop=0,optimize=False,disposal=1)
    with Image.open(gif) as im:
        assert im.n_frames==9
        for i in range(9):
            im.seek(i);assert im.info['duration']==durations[i]
    if shutil.which('ffmpeg'):
        mp4=out/'evolution_8us.mp4'
        proc=subprocess.Popen(['ffmpeg','-loglevel','error','-y','-f','rawvideo','-pixel_format','rgb24','-video_size','1920x1080','-framerate','10','-i','-','-vf','fps=30','-c:v','libx264','-threads','4','-crf','14','-pix_fmt','yuv420p','-movflags','+faststart',str(mp4)],stdin=subprocess.PIPE)
        for v,dt in zip(frames,durations):
            b=v.tobytes()
            for _ in range(dt//100):proc.stdin.write(b)
        proc.stdin.close();assert proc.wait()==0
        subprocess.run(['ffmpeg','-v','error','-xerror','-i',str(mp4),'-f','null','-'],check=True)
    print('Animation checks PASS')
if __name__=='__main__':
    for k in range(3):panels(k)
    electric();lines3();movie()


