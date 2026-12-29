"""Target-swap control for Figure 3. All outputs are aggregate, no donor-level exports.
Run python gpcr_control.py --analysis /path/to/Striatum31_analysis --source /path/to/DRD2_RNA_ATAC_Source/data
Supply --mapped /path/to/DRD2_Receptor_Specificity/mapped.csv if not staged next to this script.
"""
import os,sys,argparse
from pathlib import Path
for var in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'): os.environ[var]='1'
import numpy as np
import pandas as pd
from scipy import stats
here=Path(__file__).resolve().parent
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--analysis',type=Path,default=here.parent/'Striatum31_analysis')
parser.add_argument('--source',type=Path,default=here.parent/'DRD2_RNA_ATAC_Source/data')
parser.add_argument('--mapped',type=Path,default=here/'mapping_443.csv')
parser.add_argument('--out',type=Path,default=here)
args=parser.parse_args()
A,D,M,O=[p.resolve() for p in (args.analysis,args.source,args.mapped,args.out)]
O.mkdir(exist_ok=True,parents=True)
sys.path.insert(0,str(A))
os.chdir(A)
# Original analysis base provides the design matrices and log2(1+CPM) with full library denominators
from base import g,gi,s,cohort,regions,res,unit,z
def save(tbl,key):
    pd.DataFrame(tbl).to_csv(O/(key+'.csv'),float_format='%.12g',index=False)
rec=pd.read_csv(D/'receptors.csv')
mapped=pd.read_csv(M)
gp=rec.loc[rec.GPCR==1,['gene','CPM','fold','r','r_M02']].merge(mapped[['gene','SEA_gene','feature']],on='gene',validate='1:1')
gp=gp.sort_values('gene').reset_index(drop=True)
assert len(gp)==443 and (s['genes'][gp.feature.to_numpy()]==gp.SEA_gene).all() and gp.SEA_gene.is_unique
i2=gp.index[gp.gene=='DRD2'].item()
ia=gp.index[gp.gene=='ADORA2A'].item()
sea=cohort('SEA')
assert sea['h'].shape==(40,9)
d2=s['d2']
allrec=np.log2(1+1e6*d2[:,gp.feature.to_numpy()].astype(float)/d2.sum(axis=1)[:,None])
Y=unit(res(allrec,sea['h']))
C=unit(res(sea['X'],sea['h']))
w=pd.read_csv(D/'genes.csv')
orig=g.get_indexer(w.gene)
oscore=unit(C[:,orig]@w.weight.values)
np.testing.assert_allclose(oscore@Y,gp.r,atol=1e-8)
ref=pd.read_csv(D/'gene_screen.csv.gz',keep_default_na=False)
K=regions[:3]
ds=[]
background=~g.isin(['DRD1','DRD2','DRD3','DRD4','DRD5'])
gp['mapped_BICAN']=gp.SEA_gene.isin(g)
for k in K:
    v=cohort(k)
    a,b,h=v['A'],v['B'],v['h']
    bg=((a>0).mean(axis=0)>=.8)&((b>0).mean(axis=0)>=.8)
    background&=bg
    gp['detection_'+k]=pd.Series((b>0).mean(axis=0),index=g).reindex(gp.SEA_gene).to_numpy()
    ds.append((unit(res(a,h)),unit(res(b,h)),len(h)-h.shape[1]-2))
gp['eligible']=gp.mapped_BICAN&(gp[['detection_'+k for k in K]].fillna(0)>=.8).all(axis=1)
save(gp,'target_eligibility')
assert len(g[background])==15277 and set(g[background])==set(ref.gene)
pi=np.where(background)[0]
pi=pi[np.argsort(g[pi].to_numpy())] # ties resolved alphabetically
pred_gp=g[pi].isin(gp.SEA_gene)
assert not any(g[orig].isin(gp.SEA_gene))
print('GPCRs mapped, eligible, candidate inputs among 443:',gp.mapped_BICAN.sum(),gp.eligible.sum(),pred_gp.sum(),flush=True)
cah=z(ds[0][0][:,pi]+ds[0][1][:,pi])
def build(targets,comparator):
    """Vectorised Dunn-Clark statistic for non-overlapping, paired dependent correlations."""
    jj=g.get_indexer(gp.SEA_gene.iloc[targets]);assert jj.min()>=0
    valid=(pi[:,None]!=jj[None,:])&(pi[:,None]!=gi[comparator])
    minimum_z=np.full(valid.shape,np.inf,float)
    for k,(A,B,dfz) in zip(K,ds):
        X1,X2=A[:,pi],B[:,pi]
        R1=A[:,gi[comparator]]
        R2=B[:,jj]
        a=X2.T@R2
        b=(X1.T@R1)[:,None]
        r=np.sum(X1*X2,axis=0)[:,None]
        t=(X2.T@R1)[:,None]
        u=X1.T@R2
        w=R1@R2
        # A comparator cannot be its own predictor. Mask before the Fisher transform.
        b=np.where(pi[:,None]!=gi[comparator],b,0.)
        valid&=a>b
        a=np.where(valid,a,0.)
        cc=(r*w+t*u-a*(r*t+u*w)-b*(r*u+t*w)+.5*a*b*(r*r+t*t+u*u+w*w))/((1-a*a)*(1-b*b))
        Z=(np.arctanh(a)-np.arctanh(b))*np.sqrt(dfz/np.maximum(2-2*cc,1e-12))
        minimum_z=np.minimum(minimum_z,np.where(valid,Z,-np.inf))
    for j,target in enumerate(targets):
        for strict in [False,True]:
            sel=valid[:,j]&(~pred_gp if strict else True)
            ix=np.where(sel)[0]
            if len(ix)<31:
                raise ValueError('Fewer than 31 valid inputs',gp.gene[target],len(ix))
            ids=ix[np.argsort(-minimum_z[ix,j],kind='stable')[:31]]
            eig,vec=np.linalg.eigh(cah[:,ids].T@cah[:,ids]/len(cah))
            wt=vec[:,-1]*np.sign(vec[:,-1].sum())
            ix=pi[ids]
            score=unit(C[:,ix]@wt)
            r=score@Y
            idx_top=np.argmax(r)
            ranks=stats.rankdata(-r,method='min')
            if target==i2 and comparator=='DRD1':
                np.testing.assert_array_equal(ix,orig)
                np.testing.assert_allclose(wt,weights,atol=1e-8)
                np.testing.assert_allclose(r,gp.r,atol=1e-8)
            assert gp.SEA_gene[target] not in g[ix] and comparator not in g[ix] and not (strict and pred_gp[ids].any())
            panel=dict(target=gp.gene[target],reference=comparator,exclusions='all443' if strict else 'target',
                       all_positive=int(sel.sum()),pc1_fraction=eig[-1]/31,
                       overlap_DRD2=len(set(ix)&set(orig)),inputs_in_443=int(pred_gp[ids].sum()),score_r_original=float(score@oscore),
                       target_r=float(r[target]),target_rank=int(ranks[target]),winner=gp.gene[idx_top],winner_r=float(r[idx_top]),
                       DRD2_r=float(r[i2]),DRD2_rank=int(ranks[i2]),ADORA2A_r=float(r[ia]),ADORA2A_rank=int(ranks[ia]),
                       target_r_original=gp.r[target],target_rank_original=rank_orig[target],target_cpm=gp.CPM[target],
                       fold_vs_DRD2=gp['fold'][target])
            records.append(panel)
            for rank,(gn,coef,pmax) in enumerate(zip(g[ix],wt,2*stats.norm.sf(minimum_z[ids,j])),1):
                panels.append(dict(target=gp.gene[target],reference=comparator,exclusions=panel['exclusions'],rank=rank,gene=gn,weight=coef,max_region_P=pmax))
            if target in [ia,i2]:
                print(panel,flush=True)
                for ig in range(len(gp)):
                    focus.append(dict(target=gp.gene[target],reference=comparator,exclusions=panel['exclusions'],receptor=gp.gene[ig],r=r[ig],rank=int(ranks[ig])))
weights=w.weight.to_numpy()
rank_orig=stats.rankdata(-gp.r,method='min')
records=[];panels=[];focus=[]
eligible=np.where(gp.eligible)[0]
assert ia in eligible and i2 in eligible
for start in range(0,len(eligible),32):
    build(eligible[start:start+32],'DRD1')
build([ia],'ADORA1')
df=pd.DataFrame(records)
df['rank_self_r_across_targets']=df.groupby(['reference','exclusions']).target_r.rank(method='min',ascending=False)
df.loc[df.reference!='DRD1','rank_self_r_across_targets']=np.nan
save(df,'scores')
save(panels,'panels')
save(focus,'focus_ranks')
summary=[]
for k,sel in df[df.reference=='DRD1'].groupby('exclusions'):
    for group,zv in [('all',sel),('alternative',sel[sel.target!='DRD2']),('expression_matched',sel[sel.fold_vs_DRD2.between(.5,2)])]:
        s0=dict(exclusions=k,group=group,n=len(zv),self_first=(zv.target_rank==1).sum(),self_top10=(zv.target_rank<=10).sum(),
                  self_median_rank=zv.target_rank.median(),DRD2_first=(zv.DRD2_rank==1).sum(),DRD2_top10=(zv.DRD2_rank<=10).sum(),
                  DRD2_median_rank=zv.DRD2_rank.median(),DRD2_median_r=zv.DRD2_r.median(),
                  median_score_r=zv.score_r_original.median(),self_r_above_DRD2=(zv.target_r>sel.loc[sel.target=='DRD2','target_r'].item()).sum(),median_overlap=zv.overlap_DRD2.median(),any_gpcr_in_panel=(zv.inputs_in_443>0).sum())
        summary.append(s0)
        print(s0,flush=True)
    print('Self winners',sel[sel.target_rank==1].target.tolist(),'common winners',sel.winner.value_counts().head(7).to_dict())
save(summary,'summary')
