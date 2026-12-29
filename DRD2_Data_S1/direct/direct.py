"""Post hoc, aggregate-only receptor transcript associations in D2 SPN pseudobulks.

Run python direct.py --data /absolute/path/to/Striatum31_analysis/data --mapping /absolute/path/to/Data_S2/gpcr/mapped.csv
No donor identifiers, profiles or residuals are written.
"""
import argparse
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import t,norm
wd=Path(__file__).resolve().parent
cli=argparse.ArgumentParser(description=__doc__)
cli.add_argument('--data',type=Path,required=True)
cli.add_argument('--mapping',type=Path,required=True)
cli.add_argument('--out',type=Path,default=wd)
a=cli.parse_args()
d=a.data
s=np.load(d/'SEA.npz',allow_pickle=False)
mapping=pd.read_csv(a.mapping, keep_default_na=False).query("GPCR == 1")
selected=['DRD2','CMKLR2','GABBR1','GABBR2','CMKLR1']
mt=mapping.set_index('gene').loc[selected]
assert mt.SEA_gene.tolist()==['DRD2','GPR1','GABBR1','GABBR2','CMKLR1']
assert mt.Ensembl.loc['CMKLR2']=='ENSG00000183671'
assert (s['genes'][mt.feature]==mt.SEA_gene).all()
res=[]
def project(cov):
    u=np.column_stack(cov).astype(float)
    s=u.std(axis=0)
    design=np.column_stack((np.ones(len(u)),(u-u.mean(0))/np.where(s<1.e-11,np.inf,s)))
    Q=np.eye(len(u))-design@np.linalg.pinv(design,rcond=1.e-8)
    rank=int(round(len(u)-np.trace(Q)))
    return Q,rank

def assess(source,region,counts,library,cov,n0,k0):
    Q,k=project(cov)
    n=len(counts)
    assert (n,k)==(n0,k0)
    cpm=1.e6*counts.astype(float)/np.asarray(library)[:,None]
    x=Q@np.log2(1+cpm)
    mat=np.corrcoef(x.T)
    df=n-k-1
    for i,j in [(0,1),(0,2),(1,2),(0,3),(0,4)]:
        r=mat[i,j]
        z=np.arctanh(r)
        l,h=np.tanh(z+norm.ppf([.025,.975])/np.sqrt(df-1))
        p=2*t.sf(abs(r)*np.sqrt(df/(1-r*r)),df)
        res.append(dict(cohort=source,region=region,class_label='D2 SPN',gene_x=selected[i],gene_y=selected[j],
                        n=n,rank_incl_intercept=k,df=df,n_pos_x=int((cpm[:,i]>0).sum()),n_pos_y=int((cpm[:,j]>0).sum()),
                        median_cpm_x=float(np.median(cpm[:,i])),median_cpm_y=float(np.median(cpm[:,j])),
                        partial_r=r,fisher_lo95=l,fisher_hi95=h,nominal_p=p))
    return mat
rsea=assess('SEA-AD','caudate',s['d2'][:,mt.feature.to_numpy()],s['d2'].sum(1),[s['B']],40,9)
assert abs(rsea[0,1]-.45321932651645)<1.e-12
assert abs(rsea[0,2]-.70128233347818)<1.e-12
g=pd.Index(pd.read_csv(d/'genes.csv',keep_default_na=False).gene)
assert 'GPR1' not in g and 'CMKLR2' in g
assert g.is_unique and g.get_indexer(selected).min()>=0
planes=np.load(d/'spn.npz')['planes']
assert planes.shape[:2]==(4,len(g))
raw=sum((planes[j,g.get_indexer(selected)].T.astype('u4')<<(8*j)) for j in range(4))
spn=pd.read_csv(d/'spn.csv.gz');spn['ix']=np.arange(len(spn))
meta=pd.read_csv(d/'meta.csv').set_index('donor')
for reg,n,k in [('CaH',134,25),('Pu',112,25),('NAC',85,23)]:
    areas=[spn[spn.group==x].set_index('donor') for x in ['DFC_L23',reg+'_D1',reg+'_D2']]
    ids=areas[0].index.intersection(areas[1].index).intersection(areas[2].index)
    m=meta.loc[ids]
    cov=[m.age,m.age**2,m.sex,pd.get_dummies(m.bank),m.rqs,m.pmi.fillna(0),m.pmi.isna()]
    for i,v in enumerate(areas):
        z=v.loc[ids]
        cov.extend([np.log(z.umi/z.n),z.frac_contamination/z.n,z.assay4/z.n,np.log(z.n)])
        if i:cov.append(z.strio/z.n)
    assess('BICAN',reg,raw[z.ix],z.umi,cov,n,k)
out=pd.DataFrame(res)
assert len(out)==20
def holm(p):
    p=np.array(p); ix=np.argsort(p)
    a=np.empty_like(p)
    a[ix]=np.minimum(1,np.maximum.accumulate(p[ix]*np.arange(len(ix),0,-1)))
    return a
out['p_Holm20']=holm(out.nominal_p)
a.out.mkdir(exist_ok=True,parents=True)
out.to_csv(a.out/'direct_D2_pairs.csv',index=False,float_format='%.14g')
print(out[['cohort','region','gene_x','gene_y','partial_r','nominal_p','p_Holm20']].to_string(index=False))
