"""Headless, bounded-size figures. Show failed or preliminary rows explicitly."""
import io
import json
import os

from . import storage as st
from .pressure import MU0, NP, RS
from .workflow import R, fine_rows, materialize
from .report import inputs, FIGURES

import numpy as np

os.environ['MPLCONFIGDIR'] = str(st.ROOT/'v7'/'.work'/'mpl')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

BLUE, RED, TEAL, INK = '#19569a', '#c35428', '#008174', '#203044'
STYLE = {'font.family':'DejaVu Sans', 'font.size':9, 'axes.titlesize':10,
         'axes.labelcolor':INK, 'text.color':INK, 'axes.spines.right':False,
         'axes.spines.top':False, 'axes.edgecolor':'#8b9aa8',
         'axes.grid':True, 'axes.axisbelow':True, 'grid.alpha':.18,
         'axes.titleweight':'bold', 'legend.frameon':False, 'legend.fontsize':8}


def _save(fig, key):
    buf = io.BytesIO()
    try:
        fig.savefig(buf, format='png', dpi=240, facecolor='white')
        st.publish(st.EXP/'fig'/(key+'.png'),buf.getvalue())
    finally:
        plt.close(fig)


def _label(row):
    return f"{row['case']}   b = {row['b']:.2f}" + ('' if row['final'] else '   [screen]')


def _profiles(rows, guard):
    rows = rows[:3]
    fig, ax = plt.subplots(2,len(rows),squeeze=False,figsize=(3.6*len(rows),5.1),layout='constrained')
    flux, panels = plt.subplots(len(rows),1,squeeze=False,figsize=(7,2.9*len(rows)),layout='constrained')
    for i, row in enumerate(rows):
        g = materialize(row)
        r = np.linspace(0,g.rw,2401)
        u = (r/RS)**2*g.spl.ev(r/RS,0)/g.M
        j = g.K*(r/RS)*g.law.slope(u)/(RS*MU0*1e6)
        a, b = ax[:,i]
        a.set_title(_label(row))
        a.plot(r,g.law.density(u)/NP,color=BLUE,label=r'$n/n_p$')
        a.plot(r,g.law.slope(u),color=TEAL,ls='--',label=r"$f'(u)$")
        a.set(xlim=(0,g.rw),ylim=(0,1.13),xlabel='Radius (m)')
        a.legend(loc='upper left',ncol=2)
        b.plot(1000*(r-g.rs),j,color=RED,lw=2)
        b.set(xlim=(-105,min(100,1000*(g.rw-g.rs))),xlabel=r'$r-R_s$ (mm)')
        if i == 0:
            a.set_ylabel('Normalized profile')
            b.set_ylabel(r'$|J_\varphi|$ (MA m$^{-2}$)')
        a.axvline(g.rs,ls=':',color=INK)
        b.axvline(0,ls=':',color=INK)
        if row['j_width_mm'] is not None:
            right = np.arange(j.argmax(),len(r))
            for t in (.9,.1):
                ix = right[np.argmax(j[right] <= t*j.max())]
                b.plot(1000*(r[ix]-g.rs),j[ix],'o',color=TEAL,ms=5)
            b.text(.97,.91,f"10-90%   {row['j_width_mm']:.1f} mm",
                   ha='right',va='top',transform=b.transAxes,bbox=dict(fc='white',ec='none',alpha=.9))
        v = panels[i,0]
        z = RS*np.r_[-g.z[:0:-1],g.z]
        f = np.concatenate((g.F[:,:0:-1],g.F),axis=1)
        u = g.j*f/g.M
        v.grid(False)
        v.contourf(z,RS*g.x,u,levels=np.linspace(-1,1,31),extend='both',cmap='RdBu_r')
        v.contour(z,RS*g.x,u,levels=[.2,.4,.6,.8],colors='white',linewidths=.65)
        v.contour(z,RS*g.x,f,levels=[0],colors=INK,linewidths=1.5)
        if u.min() <= -row['b']:
            v.contour(z,RS*g.x,u,levels=[-row['b']],colors='#ffda6a',linewidths=1.5)
        v.axhspan(g.rw-guard,g.rw,fc='white',alpha=.5,hatch='///',ec=INK,lw=.4)
        v.set(title=_label(row),ylabel='Radius (m)',xlabel='Axial position (m)',aspect='equal')
        del g
    flux.suptitle('Normalized flux   |   black: separatrix    gold: SOL cutoff    hatch: PEC guard',fontsize=10)
    _save(fig,'profiles')
    _save(flux,'flux')


def _spectrum(rows, paired):
    fig, ax = plt.subplots(2,2,figsize=(8,5.8),layout='constrained',sharex=True,sharey=True)
    labels = {r['id']:_label(r) for r in rows}
    for v, row in zip(ax.flat, rows):
        for p,marker in [('even','o'),('odd','s')]:
            for bc,col,ls,hill in [('slip',INK,':',True),('slip',BLUE,'-',False),
                                   ('tied',RED,'--',False),('tied',TEAL,':',True)]:
                key = 'hill_gamma_tau' if hill else 'gamma_tau'
                a = sorted((s['n'],s[key]) for s in paired if s['id']==row['id'] and
                           s['parity']==p and s['wall_bc']==bc and s[key] is not None)
                if a:
                    v.plot(*zip(*a),color=col,ls=ls,marker=marker,ms=4,
                           markerfacecolor='white' if p=='odd' else col)
        v.set_title(labels[row['id']])
        v.set_xticks([1,2,3,4])
        v.set_ylim(bottom=0)
    for v in list(ax.flat)[len(rows):]:
        v.set_visible(False)
    if not rows:
        ax[0,0].set_visible(True)
        ax[0,0].text(.5,.5,'No eligible SOL spectrum',ha='center',transform=ax[0,0].transAxes)
    fig.suptitle('Solid blue: slip   /   dashed orange: tied   /   dotted: Hill (slip black, tied green)\n'
                 r'$\Gamma=5/3$     filled circles: even     open squares: odd',fontsize=10)
    fig.supxlabel('Toroidal mode number n',fontsize=10)
    fig.supylabel(r'$\gamma\tau_A$',fontsize=11)
    _save(fig,'spectrum')


def _walls(paired, comparison, criteria):
    fig, (ax,far) = plt.subplots(1,2,figsize=(9.1,3.8),layout='constrained')
    indexed = {(s['id'],s['n'],s['parity'],s['wall_bc']):s['gamma_tau'] for s in paired}
    for name in ('P15','P18','F18','F20','P17','F10'):
        pts = [(s['gamma_tau'],indexed[s['id'],s['n'],s['parity'],'tied']) for s in paired
               if s['case']==name and s['wall_bc']=='slip' and s['b'] and
               (s['id'],s['n'],s['parity'],'tied') in indexed]
        if pts:
            ax.scatter(*zip(*pts),s=14,label=name,alpha=.7)
    size = max([.1,*indexed.values()])
    ax.plot([0,size],[0,size],':',color=INK,lw=1)
    ax.set(title='Wall sensitivity',xlabel=r'Slip  $\gamma\tau_A$',ylabel=r'Tied  $\gamma\tau_A$',
           aspect='equal')
    if ax.collections:
        ax.legend(ncol=2)
    points = sorted((r['b'],r['far_eq_rel'],r['far_growth_rel']) for r in comparison
                    if r.get('far_growth_rel') is not None)
    if points:
        w, y, z = np.array(points).T
        for values, col, key, name in ((y,TEAL,'far_equilibrium_rel','Equilibrium'),
                                       (z,RED,'far_growth_rel','Spectrum')):
            far.plot(w,100*values,'o-',color=col,label=name)
            far.axhline(100*criteria['mhd'][key],color=col,ls=':',lw=1)
        far.legend()
    else:
        far.text(.5,.5,'No matched F18 / F20 pair',ha='center',transform=far.transAxes)
    far.set(title='Finite-wall check   F18 vs F20',ylabel='Maximum relative change (%)',
            xlabel='SOL half-width b  (0 = Hill)')
    _save(fig,'walls')


def render(cfg,criteria):
    data = json.loads((R/'selected.json').read_text(encoding='utf-8'))
    if (data['version']!=st.code_id() or data['inputs']!=inputs()
            or data['tables']!={k:st.digest(R/(k+'.csv')) for k in ('comparison','paired_spectrum')}):
        raise ValueError('run compare again before plotting')
    fine = fine_rows(cfg)
    rows = []
    for name in ('P18','P15','F20','F18','P17','F10','P16'):
        uid = data['selected'].get(name,{}).get('id')
        eligible = [r for r in fine if r['case']==name and r['converged'] and r['b']]
        if eligible:
            r = min(eligible,key=lambda r:(r['id']!=uid,not r['passed'],r['mode']=='natural',
                                           abs(r['b']-cfg['linear']['focus_b'])))
            rows.append(dict(**r,final=r['id']==uid))
    if not rows:
        raise ValueError('no converged smooth profile to plot')
    paired = [r for r in st.read_csv(R/'paired_spectrum.csv') if r['closure']=='std']
    with plt.rc_context(STYLE):
        _profiles(rows,criteria['gs']['guard_mm']/1000)
        _spectrum([r for r in rows if r['passed']],paired)
        _walls(paired,st.read_csv(R/'comparison.csv'),criteria)
    st.save_json(R/'figures.json',dict(selection=st.digest(R/'selected.json'),
                 png={k:st.digest(st.EXP/'fig'/(k+'.png')) for k in FIGURES}))
