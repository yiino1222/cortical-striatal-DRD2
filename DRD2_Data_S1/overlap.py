"""Competitive enrichment for STR genes among BICAN cortical modules. No subject-level inputs."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import hypergeom,fisher_exact
d=Path(__file__).resolve().parent/'data'
def read(f):return pd.read_csv(d/f,keep_default_na=False)
def out(t,n):
 pd.DataFrame(t).to_csv(d/n,index=False,float_format='%.12g')
m=read('cortical_membership.csv')
s=read('gene_screen.csv.gz')
v=m.merge(s,on='gene',validate='1:1').sort_values('rank').reset_index(drop=True)
v['positive']=(v[['delta_CaH','delta_Pu','delta_NAC']]>0).all(axis=1)
v['selected']=v['rank']<=31
assert list(v.iloc[:31].gene)==list(read('genes.csv').gene)
modules=sorted(set(m.module)-{'unassigned'})
assert len(v)==11592 and len(modules)==8 and v.positive.sum()==5247
t=[]
for rule,df in [('all_joint',v),('joint_positive',v[v.positive]),('joint_assigned',v[v.module!='unassigned'])]:
    N=len(df);n=df.selected.sum()
    for q in modules:
        hit=df.module==q;K=hit.sum();a=(hit&df.selected).sum()
        tbl=[[a,n-a],[K-a,N-K-n+a]]
        od,p=fisher_exact(tbl,alternative='greater')
        assert np.isclose(p,hypergeom.sf(a-1,N,K,n),rtol=1e-10,atol=0)
        t.append(dict(universe=rule,module=q,full_size=sum(m.module==q),N=N,eligible_in_module=K,n_STR=n,observed=a,expected=K*n/N,fold=a*N/(K*n),odds_ratio=od,p_upper=p,p_bonferroni8=min(1,p*8)))
out(t,'enrichment.csv')
print(pd.DataFrame(t).query("module=='M02'").to_string(index=False))
out(v.loc[v.selected,['gene','rank','module','delta_CaH','delta_Pu','delta_NAC','max_region_p']],'STR_membership.csv')
dft=m[m.module=='M02'].copy()
dft['shared']=dft.gene.isin(v[v.selected].gene)
dft['jointly_eligible']=dft.gene.isin(v.gene)
dft['CTX_only_weight']=np.where(dft.shared,0,1/(2386*dft.resid_sd))
assert len(dft)==2414 and dft.shared.sum()==28 and dft.jointly_eligible.sum()==2396
out(dft,'CTX_membership.csv')
# The empirical null samples genes with matched properties without conditioning on module label.
# There is NO exclusion by module. In the separate specificity test (Fig S1), membership is held fixed.
G=v.merge(read('GC.csv'),on='gene',how='left',validate='1:1')
assert list(G.gene)==list(v.gene)
G.GC=pd.to_numeric(G.GC,errors='coerce')
print('missing GC',G.GC.isna().sum(),'of',len(G))
G.GC=G.GC.fillna(G.GC.median())
features=['log_length','log_CPM_mean','log_residual_SD','GC_percent']
A=np.column_stack([np.log(G.span),G['mean'],np.log(G.resid_sd),G.GC])
assert np.isfinite(A).all()
st=[];ex=[];dist=[];rng=np.random.default_rng(27141228)
B=99999
for rule,mask in [('all_joint',np.ones(len(G),bool)),('joint_positive',G.positive.values)]:
    idx=np.flatnonzero(mask&~G.selected.values)
    z=(A-A[mask].mean(0))/A[mask].std(0)
    p=np.array([idx[np.argsort(((z[idx]-t)**2).sum(1),kind='stable')[:30]] for t in z[:31]])
    sam=np.empty((B,31),dtype=np.int32)
    for j in range(31):
        x=rng.choice(p[j],B);bad=(x[:,None]==sam[:,:j]).any(1)
        while bad.any():
            x[bad]=rng.choice(p[j],bad.sum());bad=(x[:,None]==sam[:,:j]).any(1)
        sam[:,j]=x
    codes=pd.Categorical(G.module,categories=modules).codes
    counts=np.column_stack([(codes[sam]==j).sum(1) for j in range(8)])
    for col,f in enumerate(features):
        ex.append(dict(rule=rule,feature=f,STR_mean=A[:31,col].mean(),control_mean=A[sam,col].mean(),mean_difference_SD=z[:31,col].mean()-z[sam,col].mean()))
    for key,n in [('M02',counts[:,1]),('maximum_across_8',counts.max(1))]:
        st.append(dict(rule=rule,statistic=key,draws=B,observed=28,null_mean=n.mean(),p025=np.quantile(n,.025),p975=np.quantile(n,.975),max=n.max(),ge28=(n>=28).sum(),p_upper=(1+(n>=28).sum())/(B+1)))
        dist.extend([dict(rule=rule,statistic=key,overlap=j,frequency=freq) for j,freq in enumerate(np.bincount(n,minlength=32))])
out(st,'property_matched_overlap.csv');out(dist,'property_matched_distribution.csv');out(ex,'property_matching_balance.csv')
print(pd.DataFrame(st).to_string(index=False));print('maximum mean imbalance in SDs',max(abs(i['mean_difference_SD']) for i in ex))
