import numpy as np, pandas as pd
from ld_fit import *
# validation on the 9,468 set
mk9=set(open("/mnt/user-data/uploads/Desktop/CH2 GWAS/CH2_GWAS_markers_9468.txt").read().split())
g0=pd.read_pickle('geno12740.pkl'); print('9468 list size',len(mk9), g0.Marker.isin(mk9).sum())
def pairs(sel):
    gg=g0[sel].reset_index(drop=True); X=gg.iloc[:,3:].to_numpy(float); X=np.where(np.isnan(X),np.nanmean(X,1,keepdims=True),X)
    k=X.std(1)>0; gg=gg[k].reset_index(drop=True); X=X[k]; rows=[]
    for ch,idx in gg.groupby('Chrom').groups.items():
        idx=np.array(sorted(idx)); C=np.corrcoef(X[idx])**2; iu=np.tril_indices(len(idx)); pos=gg.Position.to_numpy()[idx]
        rows.append(pd.DataFrame(dict(ch=ch,d=np.abs(pos[iu[0]]-pos[iu[1]])/1e6,r2=C[iu])))
    return pd.concat(rows,ignore_index=True)
import ld_fit
P9=pairs(g0.Marker.isin(mk9)); ld_fit.R=P9
res=[]
for s in range(20):
    xs,ys=ld_fit.fit(P9.sample(10000,random_state=s)); res.append(ld_fit.cross(xs,ys))
print('9468 set (validation): mean %.2f sd %.2f; original figure 1.95'%(np.mean(res),np.std(res)))
# per chromosome, 12,734 set
ld_fit.R=R
for ch,s in R.groupby('ch'):
    rr=[]
    for sd_ in range(10):
        xs,ys=ld_fit.fit(s.sample(10000,random_state=sd_)); rr.append(ld_fit.cross(xs,ys))
    print(ch,'%.2f'%np.nanmean(rr),'(sd %.2f)'%np.nanstd(rr))
