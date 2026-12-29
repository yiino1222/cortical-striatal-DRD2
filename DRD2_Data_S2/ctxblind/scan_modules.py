"""Sensitivity scan of all eight BICAN cortical modules, independent of the striatal target contrast.
Only aggregate outputs. See README.md for required archives and caveats.
"""
import os, argparse
for v in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']: os.environ[v]='1'
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
root=Path(__file__).resolve().parent
cli=argparse.ArgumentParser(description=__doc__)
cli.add_argument('--sea',type=Path,default=root.parent/'Striatum31_analysis/data/SEA.npz')
cli.add_argument('--data',type=Path,default=root.parent/'DRD2_RNA_ATAC_Source/data')
cli.add_argument('--mapping',type=Path,default=root.parent/'DRD2_Receptor_Specificity/mapped.csv')
cli.add_argument('--out',type=Path,default=root)
args=cli.parse_args()
args.out.mkdir(parents=True,exist_ok=True)
def save(df,name): df.to_csv(args.out/(name+'.csv'),index=False,float_format='%.14g')
def z(x):return (x-x.mean(0))/x.std(0)
def residualise(x,h):
    out=x-h@(h.T@x)
    return out/np.linalg.norm(out,axis=0)
def logc(x,j):return np.log2(1+1e6*x[:,j].astype(float)/x.sum(axis=1)[:,None])
s=np.load(args.sea,allow_pickle=False)
g=pd.Index(s['genes'])
assert g.is_unique and len(g)==36601
n=len(s['pfc'])
assert n==len(s['d2'])==40 and s['B'].shape==(n,8)
design=np.c_[np.ones(n),z(s['B'])]
h,sv,v=np.linalg.svd(design,full_matrices=False)
assert np.linalg.matrix_rank(design)==9
df=n-h.shape[1]-1
gp=pd.read_csv(args.mapping,keep_default_na=False).query('GPCR==1').copy()
assert (g[gp.feature]==gp.SEA_gene).all() and gp.SEA_gene.is_unique and gp.gene.is_unique
d2=s['d2']
gp['detection']=(d2[:,gp.feature]>0).mean(0)
gp=gp[gp.detection>=.8].reset_index(drop=True)
assert len(gp)==443
target_idx=gp.feature.to_numpy()
labels=gp.gene.to_numpy()
y=residualise(logc(d2,target_idx),h)
m=pd.read_csv(args.data/'cortical_membership.csv',keep_default_na=False)
m=m[m.module!='unassigned'].copy()
assert len(m.module.unique())==8 and m.gene.is_unique and m.gene.isin(g).all()
assert (m.resid_sd>0).all()
m['excluded']=m.gene.isin(gp.SEA_gene)
assert not set(m.gene[~m.excluded])&set(gp.gene)
def score(t):
    j=g.get_indexer(t.gene)
    assert j.min()>=0
    return logc(s['pfc'],j)@(1/t.resid_sd.to_numpy())/len(j)
mods=sorted(m.module.unique())
sets=[m[m.module==lab] for lab in mods]
x=np.column_stack([score(t[~t.excluded]) for t in sets])
r=residualise(x,h).T@y
p=stats.t.sf(np.abs(r)*np.sqrt(df/(1-r*r)),df)*2
q=stats.false_discovery_control(p.flatten()).reshape(p.shape)
M=len(mods)*len(gp)
b=pd.DataFrame({'module':np.repeat(mods,len(gp)),'gene':np.tile(labels,len(mods)),'r':r.ravel(),'p_two_sided':p.ravel(),'q_BH_3544':q.ravel(),'p_Bonferroni_3544':np.minimum(1,p.ravel()*M)})
b['rank_signed_in_module']=b.groupby('module').r.rank(ascending=False,method='min').astype(int)
b['rank_signed_overall']=b.r.rank(ascending=False,method='min').astype(int)
b['rank_absolute_overall']=b.r.abs().rank(ascending=False,method='min').astype(int)
b['lo95']=np.tanh(np.arctanh(b.r)-stats.norm.ppf(.975)/np.sqrt(df-1))
b['hi95']=np.tanh(np.arctanh(b.r)+stats.norm.ppf(.975)/np.sqrt(df-1))
b=b.sort_values(['module','rank_signed_in_module'])
save(b,'module_gpcr_scan')
c=pd.DataFrame([dict(module=mod,source_genes=len(t),excluded_gpcr=int(t.excluded.sum()),retained_genes=int((~t.excluded).sum())) for mod,t in zip(mods,sets)])
c=c.merge(b[b.rank_signed_in_module==1][['module','gene','r','q_BH_3544']].rename(columns={'gene':'leading_gene','r':'leading_r','q_BH_3544':'leading_q'}),on='module')
for gene in ('DRD2','ADORA2A'):
    cc=b[b.gene==gene][['module','rank_signed_in_module','r','p_two_sided','q_BH_3544']].copy()
    cc.columns=['module']+[gene+'_'+lab for lab in ('rank','r','p','q')]
    c=c.merge(cc,on='module')
save(c,'module_overview')
print(c.round(5).to_string(index=False))
print(b.nsmallest(8,'p_two_sided').to_string(index=False))
print('total BH q<0.05',int((b.q_BH_3544<.05).sum()))
print('leading positive pairs',b.nsmallest(4,'rank_signed_overall').to_string(index=False))
# Only after the full target-free screen, verify the original figure's CTX-only score.
original=pd.read_csv(args.data/'receptors.csv',keep_default_na=False).query('GPCR==1').set_index('gene').loc[labels]
assert len(original)==len(gp)
str_genes=pd.read_csv(args.data/'genes.csv').gene
ref_genes=m[(m.module=='M02')&~m.gene.isin(str_genes)]
assert len(ref_genes)==2386
ref=residualise(score(ref_genes),h)@y
np.testing.assert_allclose(ref,original.r_M02.to_numpy(),atol=1.e-8,rtol=1.e-8)
assert labels[ref.argmax()]=='DRD2'
print('Original panel check',labels[ref.argmax()],ref.max(),'max absolute error',np.max(np.abs(ref-original.r_M02.to_numpy())))
# Secondary comparisons within the M02 scan. Conditional sensitivity, not a test of being #1.
j=mods.index('M02')
k=np.where(labels=='DRD2')[0].item()
ss=np.arange(len(labels))!=k
a,b=r[j,k],r[j,ss]
v=y[:,k]@y[:,ss]
rho=((v-.5*a*b)*(1-a*a-b*b-v*v)+v**3)/((1-a*a)*(1-b*b))
Z=(np.arctanh(a)-np.arctanh(b))*np.sqrt((df-1)/(2-2*rho))
p2=2*stats.norm.sf(np.abs(Z))
ix=np.argsort(p2)
pholm=np.zeros_like(p2)
pholm[ix]=np.minimum(1.,np.maximum.accumulate(p2[ix]*np.arange(len(ix),0,-1)))
def ci(u): return [np.tanh(np.arctanh(u)+t*stats.norm.ppf(.975)/np.sqrt(df-1)) for t in [-1,1]]
la,ua=ci(a)
lb,ub=ci(b)
def rad(v1,v2):return np.sqrt(v1*v1+v2*v2-2*rho*v1*v2)
dd=pd.DataFrame(dict(comparator=labels[ss],r_DRD2=a,r_comparator=b,r_target_genes=v,delta=a-b,lo95=a-b-rad(a-la,ub-b),hi95=a-b+rad(ua-a,b-lb),p_two_sided=p2,p_Holm442=pholm))
dd=dd.sort_values('r_comparator',ascending=False)
save(dd,'M02_secondary_comparisons')
print(dd[dd.comparator.isin(['CMKLR2','ADORA2A','DRD1'])].to_string(index=False))
# Bootstrap signed ranks for the fixed GPCR-excluded M02. No reselection of modules.
def sample(idx):
    H,D,_=np.linalg.svd(design[idx],full_matrices=False)
    H=H*(D[...,None,:]>D[...,:1,None]*1.e-9)
    def transform(x):
        e=x[idx]-H@(H.swapaxes(-2,-1)@x[idx])
        return e/np.maximum(np.linalg.norm(e,axis=-2,keepdims=True),1.e-14)
    return (transform(x[:,[j]]).swapaxes(-2,-1)@transform(logexpr))[:,0,:]
logexpr=logc(d2,target_idx)
np.testing.assert_allclose(sample(np.arange(n)[None,:])[0],r[j],atol=1.e-10)
rng=np.random.default_rng(20261229)
br=np.concatenate([sample(rng.integers(0,n,size=(50,n))) for _ in range(100)])
loo=sample(np.vstack([np.delete(np.arange(n),i) for i in range(n)]))
boot=[]
for name in ('DRD2','ADORA2A','CMKLR2','GABBR1'):
    col=np.where(labels==name)[0].item()
    def rank(T): return 1+(T>T[:,[col]]).sum(1)
    ranks=rank(br)
    boot.append(dict(gene=name,original_rank=rank(r[[j]])[0],n_resamples=len(br),fraction_first=(ranks==1).mean(),fraction_top10=(ranks<=10).mean(),median_rank=np.median(ranks),LOO_best_rank=np.min(rank(loo)),LOO_worst_rank=np.max(rank(loo))))
print(pd.DataFrame(boot))
save(pd.DataFrame(boot),'M02_secondary_ranks')
