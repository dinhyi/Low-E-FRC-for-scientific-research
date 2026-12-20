"""Times are step-indexed. Sampling is not a measurement between steps."""
from process import *
def events():
    e,b,k=load('extrema'),load('rho_bounds'),load('energy')
    rows=[]
    for name,y,hi in [('E_gt_500k',e[:,5],True),('n_lt_floor',b[:,3]/1.602176634e-19,False)]:
        exceed=y>5e5 if hi else y<1e20
        idx=np.flatnonzero(exceed)
        for ix in np.split(idx,np.flatnonzero(np.diff(idx)>1)+1):
            if not len(ix):continue
            j=ix[(y[ix].argmax() if hi else y[ix].argmin())]
            rows.append(dict(event=name,start_step=ix[0],end_step=ix[-1],samples=len(ix),first_us=ix[0]/2000,last_us=ix[-1]/2000,extreme_us=j/2000,extreme_SI=y[j]))
    save(pd.DataFrame(rows),'episodes')
    # Unambiguous sampled crossings, with separate pre/post electric alert comparison.
    frames=read('history');bins=[]
    for k0 in range(0,16000,200):
        ix=np.arange(k0+(1 if k0 else 0),k0+201)
        bins.append(dict(end_us=(k0+200)/2000,Emax=e[ix,5].max(),E_count=(e[ix,5]>5e5).sum(),nmin=b[ix,3].min()/1.602176634e-19,n_count=(b[ix,3]<16.02176634).sum()))
    save(pd.DataFrame(bins),'bins_100ns')
    print('peak field', e[e[:,5].argmax(),[0,5]],'min density', b[b[:,3].argmin(),0],b[:,3].min()/1.602176634e-19)
    print('change %',100*(k[:,2].min()/k[0,2]-1),100*(k[:,2].max()/k[0,2]-1))
    print(pd.DataFrame(rows).groupby('event').agg({'samples':'sum','first_us':'min','last_us':'max'}))
if __name__=='__main__':events()
