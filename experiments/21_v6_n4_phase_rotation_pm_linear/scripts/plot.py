from pathlib import Path
import os
E=Path(__file__).resolve().parents[1]
os.environ['MPLCONFIGDIR']=str(E/'private')
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
mpl.rcParams.update({'font.sans-serif':['Microsoft YaHei','SimHei','Noto Sans CJK SC'],'axes.unicode_minus':False,'axes.spines.top':False,'axes.spines.right':False})
data=pd.read_csv(E/'results/response.csv')
for field,label in [('B','磁场'),('rho','电荷密度')]:
    fig,axes=plt.subplots(2,2,figsize=(12,7.5),layout='constrained')
    a,b,c,d=axes.flat
    for ch,name,col in zip(['mid0','fields0','fields25','fields50'],['中平面','三维原场','三维 25 mm','三维 50 mm'],['#a3adac','#747390','#bf5927','#006b70']):
        f=data[(data.channel==ch)&(data.field==field)&(data.time_us>0)]
        for ax,k in [(b,'angle_deg'),(c,'overlap'),(d,'snr')]:
            ax.plot(f.time_us,f[k],'.-',color=col,label=name)
        if ch=='fields50':
            for i in range(1,5):
                a.semilogy(f.time_us,f[f'C{i}']/f.C1.iloc[0],'o-',label=f'C{i}')
    a.legend(ncol=2); b.axhspan(19.5,25.5,color='#cbe7df',alpha=.45);b.axhline(22.5,ls=':',color='black')
    c.axhline(.95,ls=':',color='black');d.set_yscale('log');d.axhline(10,ls=':',color='black')
    c.legend(ncol=2,fontsize=9)
    for ax,title in zip(axes.flat,['各组相对幅值（50 mm，以 C1 首个非零帧为单位）','正负差分后的方位差（度）','复数空间重叠度','四阶信号与邻阶幅值之比']):
        ax.set_title(title,loc='left');ax.set_xlabel('时间（μs）');ax.grid(alpha=.16)
    fig.suptitle('实验 21    '+label+'四阶扰动的旋转响应',fontsize=18)
    fig.savefig(E/f'fig/{field}.png',dpi=200)

import numpy as np
R=E/'results'
a=pd.read_csv(R/'response.csv')
a=a[(a.channel=='fields50')&(a.field=='B')&(a.time_us>0)]
m=pd.read_csv(R/'mhd.csv')
b=pd.read_csv(R/'reference.csv')
b=b[(b.key=='fields50')&(b.field=='B')&(b.t>2.39)]
f,axes=plt.subplots(2,2,figsize=(12,8),layout='constrained')
x,y,h,j=axes.flat
for pair,col,mark in [('C','#006b70','o'),('S','#c8622a','x')]:
    vals=a['R'+pair].to_numpy()
    x.semilogy(a.time_us,vals/vals[0],marker=mark,color=col,label=pair+' 方向')
    h.plot(a.time_us.to_numpy()[1:]-.2,np.diff(np.log(vals))/.4,marker=mark,color=col,label=pair+' 方向')
    for tag,ls in [('std','-'),('eff','--')]:
        d=m[(m.model==tag)&(m.key=='fields50')&(m.pair==pair)]
        j.plot(d.t,d.overlap,ls,marker=mark,color=col,label=pair+' / '+tag)
        if pair=='C':h.axhline(d.mhd_gamma.iloc[0],ls=ls,color='#777777',label=tag)
for k,cols,col,title in [(0,['plus','minus'],'#81969c','相对初态'),(1,['plus_minus_base','minus_minus_base'],'#006b70','扣除实验 03')]:
    y.bar(np.arange(4)+(k-.5)*.36,b[cols].values.flatten()/b.base.iloc[0],.36,color=col,label=title)
y.set_xticks(range(4),['C1','C2','C3','C4']);y.set_ylabel('以实验 03 同时刻幅值为单位')
for ax,title in zip(axes.flat,['差分响应幅值（相对 0.4 μs）','2.4 μs 各组幅值','相邻帧对数增长率（1/μs）','与柱坐标本征模的复磁场重叠度']):
    ax.set_title(title,loc='left');ax.grid(axis='y',alpha=.2);ax.legend(ncol=2,fontsize=9)
    if ax is not y:ax.set_xlabel('时间（μs）' if ax is not h else '区间中点（μs）')
f.suptitle('实验 21    四阶磁场响应与理想 MHD 对照   /   50 mm',fontsize=17)
f.savefig(E/'fig/comparison.png',dpi=190)
