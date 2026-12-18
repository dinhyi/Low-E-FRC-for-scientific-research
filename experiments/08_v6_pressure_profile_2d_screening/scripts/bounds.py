from verify import *
from types import SimpleNamespace
def evaluate_one(job):
    tag,ps,params=job
    row=SimpleNamespace(case_id=tag,family='A',law='A',p_s=ps,E=1,params=json.dumps(params))
    records=[]
    for n,k in [(320,40),(480,56)]:
        records+=refined((row,n,k))
    output,prof,mid=audit(row)
    return records,output,prof,mid
if __name__=='__main__':
    tasks=[('A004_p030',.03,[.06,-3.3,.45,.25]),('A004_p027',.027,[.06,-3.3,.45,.25]),
           ('A006_p010',.01,[.06,-3.3,.45,.6]),('A18_10',.1,[.18,-3.3,.45,.12]),
           ('A16_10',.1,[.16,-3.3,.45,.12]),('Ax03_15',.15,[.28,-3.3,.45,.075])]
    with ProcessPoolExecutor(max_workers=4) as pool:
        rows=list(pool.map(evaluate_one,tasks))
    write('fine_checks.csv',[r for lst,*_ in rows for r in lst])
    write('fine.csv',[r[1] for r in rows])
    for i,name in [(2,'fine_profiles'),(3,'fine_midplane')]:
        pd.concat([r[i] for r in rows]).to_csv(OUT/(name+'.csv'),index=False,float_format='%.11g')
    print(pd.read_csv(OUT/'fine.csv')[['case_id','phi_p_mWb','D_min','extended_D_min','extra_rays','edge_width_mm','ps_critical']].to_string(index=False))
