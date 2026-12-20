"""Build the tables in the report from audited, small CSV files."""
from process import *

def table(cols,rows):
    h='|'+'|'.join(cols)+'|\n|'+'|'.join(['---']+['---:']*(len(cols)-1))+'|\n'
    return h+''.join('|'+'|'.join(map(str,r))+'|\n' for r in rows)

def main():
    m=combine('modes');h=combine('hist')
    save(m,'all_modes');save(h,'all_history');save(combine('refine'),'all_stepsizes')
    gr=pd.read_csv(d/'growth.csv')
    ids={'Hill':'03','Sphere':'17','PEC':'15','Near':'18'}
    figs=[]
    for field,name in [('B','磁场'),('N','离子密度')]:
        vals=[]
        for mm in [0,25,50]:
            for c in cases:
                a=m[(m.sigma==mm)&(m.case==c)&(m.field==field)].set_index('ns')
                amp=[a.loc[t,'n4'] for t in (1600,2400,3200)]
                amp.extend(a.loc[4000,['n1','n2','n3','n4','high']])
                v=gr[(gr.case==c)&(gr.field==field)&(gr.sigma==mm)&(gr.component=='n4')].set_index('window')
                amp.extend([v.loc['physical','gamma_per_us'],v.loc['physical','gamma_tau'],v.loc['normalized','gamma_tau']])
                vals.append([ids[c],mm]+[f'{n:.3f}' for n in amp])
        figs.append('## '+name+'\n\n'+table(['组','平滑 mm','1.6 四阶','2.4 四阶','3.2 四阶','4.0 一阶','二阶','三阶','四阶','≥3 合计','γ₄','γ₄τA','同阿尔芬窗 γ₄τA'],vals))
    p=pd.read_csv(d/'leg_comparison.csv')
    vals=[]
    for c in cases:
        for j in p[(p.sigma==25)&(p.case==c)].itertuples():
            vals.append([ids[c],j.u]+[f'{100*v:.1f}' for v in (j.fpsi,j.fpar,j.fphi)]+[f'{getattr(j,k+"_phase"):.1f}'+('' if getattr(j,k+'_ok') else '†') for k in ['dn','Ephi','Bpar']])
    figs.append('## 四阶极化与内外腿相位差\n\n4 µs、25 mm 平滑。前三列占比在各自初始闭合区积分，单位 %。相位差取绝对值，单位度。† 表示至少一侧小于该分量空间峰值的 10%。\n\n'+table(['组','u','法向','平行','环向','密度','环向电场','平行磁场'],vals))
    tr=combine('refine')
    vals=[]
    for c in cases:
        for j in tr[(tr.ns==4000)&(tr.case==c)].itertuples():
            vals.append([ids[c],j.ds,j.complete,j.both10,j.both15,j.both20,f'{j.median:.4f}',f'{j.p90:.4f}'])
    figs.append('## 4 µs 双向单圈返回与步长复核\n\n各组 64 个起点。长度单位 mm。\n\n'+table(['组','步距','完成','≤10','≤15','≤20','中位数','90 分位'],vals))
    (base/'TABLES.md').write_text('# 四组诊断表\n\n03 为周期盒，17 为球形圆柱壁组，15 和 18 为拉长圆柱壁组（壁距分别为 30.47%、15%）。时间单位 µs，扰动幅值单位 %，γ₄ 单位 µs⁻¹。除末列外增长率取 2.4–4.0 µs。\n\n'+'\n'.join(figs),encoding='utf-8')
if __name__=='__main__':main()
