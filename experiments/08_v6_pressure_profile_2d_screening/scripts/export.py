"""Export normalized Green coefficients of the two selected 2D equilibria."""
from refine import *
if __name__=='__main__':
    items=pd.read_csv(OUT/'screening.csv')
    meta={}
    for row in items[items.selection=='recommended'].itertuples():
        g=GS(law(row),row.E,int(row.n_radial),int(row.harmonics),tol=1e-11)
        scale=np.sqrt(mu0*pmax*(1-row.p_s)/g.M)
        phi,bc,be,sh=g.scales(row.p_s)
        assert abs(phi-row.phi_p_mWb)<1.e-7
        name=row.case_id+'_green.csv'
        pd.DataFrame(np.column_stack([g.s,g.A]),columns=['R_over_rs']+
          [f'A_{l:d}' for l in g.ell.astype(int)]).to_csv(OUT/name,index=False,float_format='%.17g')
        meta[row.case_id]=dict(coefficients=name,E=row.E,rs_m=a,Ti_eV=750,Te_eV=150,
            np_m3=2e21,ps=row.p_s,params=json.loads(row.params),scale_T=scale,
            M=g.M,F=g.F,D_shaping=g.D,B_ext_T=be,CD_T=sh,
            psi_O_Wb_per_radian=-phi/(2e3*np.pi),phi_p_mWb=phi)
        arr=pd.read_csv(OUT/name,float_precision='round_trip').to_numpy()
        assert np.allclose(g.A,arr[:,1:],atol=1.e-16,rtol=1.e-14)
        print(row.case_id,phi,bc,be,sh)
    (OUT/'selected.json').write_text(json.dumps(meta,indent=2,allow_nan=False)+'\n',encoding='utf8')
