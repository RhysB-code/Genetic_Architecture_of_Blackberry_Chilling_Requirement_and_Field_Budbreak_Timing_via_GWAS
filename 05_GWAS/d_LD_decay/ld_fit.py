import numpy as np, pandas as pd, cvxpy as cp
from scipy.interpolate import BSpline
g=pd.read_pickle('geno12740.pkl')
G=g.iloc[:,3:].to_numpy(float)
# mean impute per marker (GWASpoly LD.plot uses data@geno)
mu=np.nanmean(G,1,keepdims=True); G=np.where(np.isnan(G),mu,G)
sd=G.std(1)
keep=sd>0; print('monomorphic dropped',(~keep).sum())
g=g[keep].reset_index(drop=True); G=G[keep]
rows=[]
for ch,idx in g.groupby('Chrom').groups.items():
    idx=np.array(sorted(idx)); X=G[idx]; pos=g.Position.to_numpy()[idx]
    C=np.corrcoef(X)**2
    iu=np.tril_indices(len(idx))          # lower triangle incl. diagonal, as in LD.plot
    d=np.abs(pos[iu[0]]-pos[iu[1]])/1e6
    rows.append(pd.DataFrame(dict(ch=ch,d=d,r2=C[iu])))
R=pd.concat(rows,ignore_index=True); print(len(R))
R.to_pickle('ld_pairs.pkl')
def fit(sub,k=8,lam=None):
    dmax=R.d.max()
    # cubic B-spline basis with k basis functions on [0,dmax]
    deg=3; nint=k-deg-1+1  # number of intervals
    inner=np.linspace(0,dmax,k-deg+1)
    t=np.r_[[0]*deg,inner,[dmax]*deg]
    def basis(x):
        return BSpline.design_matrix(np.clip(x,0,dmax),t,deg).toarray()
    B=basis(sub.d.to_numpy()); y=sub.r2.to_numpy()
    b=cp.Variable(k)
    cons=[b[1:]-b[:-1]<=0, b[2:]-2*b[1:-1]+b[:-2]>=0]
    pen=0 if lam is None else lam*cp.sum_squares(b[2:]-2*b[1:-1]+b[:-2])
    cp.Problem(cp.Minimize(cp.sum_squares(y-B@b)+pen),cons).solve()
    xs=np.linspace(0,dmax,500); ys=basis(xs)@b.value
    return xs,ys
def cross(xs,ys,thr=0.1):
    h=np.where(ys<=thr)[0]
    if len(h)==0 or h[0]==0: return np.nan
    i=h[0]; return xs[i-1]+(ys[i-1]-thr)/(ys[i-1]-ys[i])*(xs[i]-xs[i-1])
if __name__=='__main__':
    res=[]
    for s in range(30):
        sub=R.sample(10000,random_state=s)
        xs,ys=fit(sub); res.append(cross(xs,ys))
    print('crossing Mb over 30 seeds: mean %.2f sd %.2f min %.2f max %.2f'%(np.mean(res),np.std(res),np.min(res),np.max(res)))
    # all-pairs binned reference
    bins=np.r_[0,np.arange(0.25,6.01,0.25)]
    R['b']=pd.cut(R.d,bins); t=R.groupby('b',observed=True).agg(r2=('r2','mean'),d=('d','mean'))
    print(t.round(3).head(20))
