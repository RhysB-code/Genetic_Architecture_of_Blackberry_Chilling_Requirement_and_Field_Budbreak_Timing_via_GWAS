import pandas as pd, numpy as np
base="/mnt/user-data/uploads/Desktop/CH2 GWAS/"
ov=pd.read_csv(base+"GENO_Inputs_Seq_Files/Overlap_CaptureSeq_FlexSeq_SharedMarkers_GWASready_plusPF.csv")
fl=pd.read_csv(base+"Thesis_Figures/Shared_markers_concordance_and_rescue_flags.csv")
dp=pd.read_excel('/mnt/attach/outputs/chill/Table_S4_DAPC_membership.xlsx')
print(len(dp))
gen=dp.iloc[:,0].astype(str).tolist()
samp=[c for c in ov.columns if c not in('Marker','Chrom','Position')]
miss=[g for g in gen if g not in samp]; print('missing genotypes',len(miss),miss[:5])
M=ov[samp].round()
fin=ov.Marker.isin(fl.loc[fl.final,'Marker'])
win=ov.Marker.isin(fl.loc[fl.win,'Marker'])
print('final',fin.sum(),'win',win.sum(), 'win&final',(win&fin).sum())
f1=(M[win]==1).sum()/M[win].notna().sum()
collapsed=f1.index[f1>=0.95]; print('collapsed cols',len(collapsed))
M2=M.copy(); M2.loc[win,collapsed]=np.nan
out=pd.concat([ov[['Marker','Chrom','Position']],M2[[g for g in gen if g in samp]]],axis=1)[fin].reset_index(drop=True)
print(out.shape)
out.to_pickle('/tmp/t3/geno12740.pkl')
