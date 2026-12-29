"""SEA-AD receptor ranks. Run in a prepared working directory with Data S2 as argument."""
import sys,os
from pathlib import Path
for opt in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[opt]='1'
A=Path.cwd();D=A/'out';S2=Path(sys.argv[1])
import numpy as np, pandas as pd
from inference import dep,mat,holm
from scipy import stats
def residual(x,q):return x-q@(q.T@x)
def unit(x):return x/np.maximum(np.linalg.norm(x,axis=0),1e-12)
def H(k):
    u,v,_=np.linalg.svd(k,full_matrices=False)
    return u[:,v>1e-8*v[0]]
def zmat(k):return (k-k.mean(0))/np.maximum(k.std(0),1e-12)
def logc(x,idx):
    return np.log2(1+1e6*x[:,idx].astype(float)/x.sum(1)[:,None])
def save(tab,name):
    tab.to_csv(D/(name+'.csv'),float_format='%.10g',index=False)
s=np.load(A/'data/SEA.npz')
meta=pd.read_csv(A/'data/SEA.csv')
n=len(meta);assert n==40 and (s['donors']==meta.donor).all()
t=pd.read_csv(A/'out/BICAN_reselected.csv')
rec=pd.read_csv(S2/'gpcr/mapped.csv')
genes=pd.Index(s['genes']);assert genes.is_unique and (genes[rec.feature]==rec.SEA_gene).all()
ix=genes.get_indexer(t.gene);assert ix.min()>=0
w=t.weight.to_numpy()
p=logc(s['pfc'],ix)
K=np.c_[np.ones(n),zmat(s['B'])]
np.testing.assert_allclose(K[:,1:],zmat(meta[['age','male','pmi','grade','rin','xdepth','depth1','depth2']].to_numpy()),atol=1e-6)
ct=s['d2'][:,rec.feature]
rec['detection']=(ct>0).mean(0)
rec['CPM']=np.median(1e6*ct.astype(float)/s['d2'].sum(1)[:,None],axis=0)
rec=rec[rec.detection>=.8].copy().reset_index(drop=True)
assert rec.gene.iat[0]=='DRD2' and not rec.SEA_gene.isin(t.gene).any()
rec['fold']=rec.CPM/rec.CPM.iat[0]
rec['both_atlases']=rec.SEA_gene.isin(pd.read_csv(A/'data/genes.csv',keep_default_na=False).gene)
q=H(K);nr=n-q.shape[1]
expr=logc(s['d2'],rec.feature.to_numpy())
add=logc(s['d1'],genes.get_indexer(['DRD1','DRD2']))
yy=np.column_stack([expr,add])
def calc(p,y,q):
    a=unit(unit(residual(p,q))@w)
    b=unit(residual(y,q))
    return a@b,a,b
r,x,y=calc(p,yy,q)
np.testing.assert_allclose(r[[0,-2]],[.5970503782,-.1112035819],atol=2e-9)
rec['r']=r[:-2]
rec['p_zero']=2*stats.t.sf(np.abs(rec.r)*np.sqrt((nr-1)/(1-rec.r**2)),nr-1)
rec['BH_zero']=stats.false_discovery_control(rec.p_zero)
rec['rank_pos']=rec.r.rank(ascending=False,method='min').astype(int)
rec['rank_abs']=rec.r.abs().rank(ascending=False,method='min').astype(int)
gp=rec.GPCR==1
match=rec['fold'].between(.5,2.)
sets={'receptors':np.ones(len(rec),bool),'GPCR':gp,'matched_receptors':match,'matched_GPCR':gp&match,'shared_receptors':rec.both_atlases,'shared_GPCR':gp&rec.both_atlases}
Q=H(np.column_stack([K,zmat(np.column_stack([meta.multi,meta.multi1,meta.multi2,np.log(meta.n),np.log(meta.n1),np.log(meta.n2),meta.patch1,meta.patch2,pd.get_dummies(meta.study)]).astype(float))]))
rec['r_extendedQC']=calc(p,yy,Q)[0][:-2]
# The M02 score excludes panel genes and uses BICAN residual scale.
m=pd.read_csv(D/'membership.csv',keep_default_na=False)
m=m[(m.module=='M02')&(~m.gene.isin(t.gene))]
assert len(m)==2386
mi=genes.get_indexer(m.gene);assert min(mi)>=0
M=logc(s['pfc'],mi)@(1/m.resid_sd.to_numpy())
rec['r_M02']=unit(residual(M,q))@y[:,:len(rec)]
assert abs(rec.r_M02.iat[0]-.6759676682)<1.e-8
rec['p_M02_zero']=2*stats.t.sf(np.abs(rec.r_M02)*np.sqrt((nr-1)/(1-rec.r_M02**2)),nr-1)
rec['BH_M02_zero']=stats.false_discovery_control(rec.p_M02_zero)
rec['BH_across_scores']=stats.false_discovery_control(np.r_[rec.p_zero,rec.p_M02_zero])[:len(rec)]
rec['BH_M02_across_scores']=stats.false_discovery_control(np.r_[rec.p_zero,rec.p_M02_zero])[len(rec):]
print(rec.iloc[0][['r','p_zero','BH_zero','r_M02','p_M02_zero','BH_M02_zero','BH_across_scores','BH_M02_across_scores']])
def diff(i):
    a=dep(mat(np.column_stack([x,y[:,0],y[:,i]])),nr,(0,1),(0,2))
    b=dep(mat(np.column_stack([x,y[:,0],-y[:,i]])),nr,(0,1),(0,2))
    return dict(delta=a['delta'],lo=a['lo'],hi=a['hi'],p_delta=a['p'],diff_abs=abs(r[0])-abs(r[i]),p_abs_IUT=max(a['p'],b['p']))
rows=[]
for i in [-2,-1,*[rec.index[rec.gene==t0].item() for t0 in ['DRD1','DRD3','DRD4']]]:
    rows.append(dict(cell='D1' if i<0 else 'D2',gene={-2:'DRD1',-1:'DRD2'}.get(i,rec.gene.iat[i]),r_comparator=r[i],r_index=r[0],**diff(i)))
v=pd.DataFrame(rows)
v['p_Holm5']=holm(v.p_delta);v['p_abs_Holm5']=holm(v.p_abs_IUT)
print(v.round(5).to_string(index=False));save(v,'dopamine_tests')
extra=pd.DataFrame([{}]+[diff(i) for i in range(1,len(rec))])
rec=pd.concat([rec,extra],axis=1)
rec.loc[1:,'p_Holm_all_diffs']=holm(rec.p_delta.to_numpy()[1:])
for key,sel in [('matched',match),('matched_GPCR',match&gp)]:
    j=sel&(rec.gene!='DRD2')
    rec.loc[j,'p_Holm_'+key]=holm(rec.p_delta[j].to_numpy())
save(rec.sort_values('rank_pos'),'SEA_receptors')
print(rec.loc[gp&match,['gene','r','CPM','delta','p_delta','p_Holm_matched_GPCR']].round(5))
print(rec.sort_values('rank_pos').head(7)[['gene','r','BH_zero','r_extendedQC','r_M02','p_delta']].round(5))
# Donor bootstrap and leave-one-out sensitivity. Candidate membership is fixed; weights fixed; regressions refitted.
rng=np.random.default_rng(20261228)
def resample(idx):
    qe=H(K[idx])
    r_,_,y_=calc(p[idx],yy[idx],qe)
    return np.stack([r_[:-2],unit(residual(M[idx],qe))@y_[:,:len(rec)]])
allbs=np.array([resample(rng.integers(0,n,n)) for i in range(5000)])
allloo=np.array([resample(np.delete(np.arange(n),i)) for i in range(n)])
sums=[]
for panel,bs,loo,sc in zip(['31','M02'],allbs.transpose(1,0,2),allloo.transpose(1,0,2),[r[:-2],rec.r_M02.to_numpy()]):
  for name,sel in sets.items():
    ij=np.where(sel)[0];assert ij[0]==0
    rank=lambda arr:1+(arr[...,ij]>arr[...,[0]]).sum(-1)
    br=rank(bs);lr=rank(loo)
    dg=bs[:,0]-np.median(bs[:,ij[1:]],axis=1)
    sums.append(dict(panel=panel,group=name,n_genes=len(ij),rank=rank(sc),rank_abs=rank(abs(sc)),rank_extendedQC=rank(rec.r_extendedQC.to_numpy()) if panel=="31" else np.nan,r2=sc[0],other_median=np.median(sc[ij[1:]]),boot_fraction_first=(br==1).mean(),boot_fraction_top10=(br<=10).mean(),boot_median_rank=np.median(br),loo_best=lr.min(),loo_worst=lr.max(),boot_diff_vs_median_lo=np.quantile(dg,.025),boot_diff_vs_median_hi=np.quantile(dg,.975)))
sm=pd.DataFrame(sums)
print(sm.round(4).to_string(index=False));save(sm,'rank_stability')
