"""Paired-donor, selection-aware sensitivity test for the STR/CTX overlap.

Run python permutation.py /path/to/Striatum31_analysis/data
Requires the BICAN pseudobulk files and SEA.npz (only the latter's gene labels are used).
No donor data or identifying information are written.
"""
import os
for k in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[k]="1"
from pathlib import Path
from time import monotonic
import argparse
import numpy as np
import pandas as pd
from scipy.stats import hypergeom, norm
from scipy.special import ndtr
def col(*a): return np.column_stack(a).astype('f8')
def basis(*a):
    t=col(*a);assert np.isfinite(t).all()
    x=(t-t.mean(0))/np.maximum(1e-12,t.std(0))
    x[:,t.std(0)<1e-11]=0
    u,s,_=np.linalg.svd(col(np.ones(len(t)),x),full_matrices=False)
    return u[:,s>1e-8*s[0]]
def res(x,h): return x-h@(h.T@x)
def unit(x):return x/np.maximum(np.linalg.norm(x,axis=0),1e-12)
def tech(a):return col(np.log(a.umi/a.n),a.frac_contamination/a.n,a.assay4/a.n,np.log(a.n))
def dem(m):return col(m.age,m.age**2,m.sex,pd.get_dummies(m.bank),m.rqs,m.pmi.fillna(0),m.pmi.isna())
def assemble(D,extra):
    ref=pd.read_csv(D/'genes.csv',keep_default_na=False).set_index('gene')
    g=ref.index.intersection(pd.Index(np.load(D/'SEA.npz')['genes']),sort=False)
    q=pd.read_csv(D/'spn.csv.gz');q['pos']=q.index
    raw=np.load(D/'spn.npz')['planes'].transpose(2,1,0).copy().view('<u4')[:,:,0][:,ref.index.get_indexer(g)]
    expr=np.log2(1+1e6*raw.astype(float)/q.umi.values[:,None])
    Q={k:t.set_index('donor') for k,t in q.groupby('group')};P=Q['DFC_L23']
    meta=pd.read_csv(D/'meta.csv').set_index('donor')
    def region(r):
        a,b=Q[r+'_D1'],Q[r+'_D2'];ids=P.index.intersection(a.index).intersection(b.index)
        a,b,p=a.loc[ids],b.loc[ids],P.loc[ids]
        h=basis(dem(meta.loc[ids]),tech(p),tech(a),a.strio/a.n,tech(b),b.strio/b.n)
        return ids,expr[a.pos.values],expr[b.pos.values],h
    reg=[region(r) for r in ('CaH','Pu','NAC')]
    match=~g.isin([f'DRD{i}' for i in range(1,6)])
    for _,a,b,_ in reg:
        match &= ((a>0).mean(0)>=.8)&((b>0).mean(0)>=.8)
    genes=g[match].sort_values();gi=g.get_indexer(genes)
    assert len(genes)==15277
    m=pd.read_csv(D/'membership.csv',keep_default_na=False).set_index('gene')
    mid=m.module.reindex(genes)
    possible=mid.notna().to_numpy()
    symbols=[f'M0{i}' for i in range(1,9)]
    labels=pd.Index(symbols).get_indexer(mid)+1
    assert possible.sum()==11592 and (labels==2).sum()==2396
    ids=pd.Index(sorted(set.union(*(set(x[0]) for x in reg))))
    availability=2**np.arange(3)@np.array([ids.isin(x[0]) for x in reg])
    assert len(ids)==140 and (availability==7).sum()==68
    if extra=='bank':
        availability=availability+8*pd.Categorical(meta.loc[ids,'bank']).codes.astype(int)
    groups=[np.flatnonzero(availability==s) for s in np.unique(availability)]
    print('Strata sizes',list(map(len,groups)),flush=True)
    layers=[]
    for ii,a,b,h in reg:
        y=unit(res(col(b[:,g.get_loc('DRD2')],a[:,g.get_loc('DRD1')]),h))
        a,b=[np.ascontiguousarray(unit(res(z[:,gi],h))) for z in [a,b]]
        ix=ids.get_indexer(ii);jid=ii.get_indexer(ids)
        layers.append((ix,jid,h,y,a,b,(a*b).sum(0)))
    return genes,symbols,labels,possible,layers,groups
def zscores(layer,idx):
    ix,jid,h,y,A,B,r=layer
    N=len(ix);nperm=len(idx)
    key=jid[idx[:,ix]]
    assert key.min()>=0
    # Shared donor permutation of both receptor residuals, then refit original nuisance model.
    R=unit(res(y[key].transpose(1,0,2).reshape(N,-1),h)).T
    Y2=R[0::2];Y1=R[1::2]
    w=(Y2*Y1).sum(1)[:,None]
    D2=R@B;D1=R@A
    a,t,b,u=D2[0::2],D2[1::2],D1[1::2],D1[0::2]
    cc=(r*w+t*u-a*(r*t+u*w)-b*(r*u+t*w)+.5*a*b*(r*r+t*t+u*u+w*w))/((1-a*a)*(1-b*b))
    Z=(np.arctanh(a)-np.arctanh(b))*np.sqrt((N-h.shape[1]-2)/(2-2*cc))
    return Z
def count(Z,labels):
    # Positive differences in all regions make min signed Z equivalent to ranking by max two-sided P.
    ids=np.argpartition(-Z,30,axis=1)[:,:31]
    assert np.take_along_axis(Z,ids,axis=1).min()>0
    m=labels[ids]
    return np.stack([(m==j).sum(1) for j in range(1,9)],1)
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('data',type=Path);parser.add_argument('--n',type=int,default=9999)
    parser.add_argument('--seed',type=int,default=20261228);parser.add_argument('--extra',choices=['none','bank'],default='none')
    parser.add_argument('--outdir',type=Path,default=Path(__file__).parent)
    par=parser.parse_args()
    start=monotonic();out=par.outdir;out.mkdir(parents=True,exist_ok=True)
    genes,symbols,labels,possible,layers,groups=assemble(par.data,par.extra)
    rng=np.random.default_rng(par.seed);B=par.n;N=sum(len(g) for g in groups)
    repl={'original':[],'joint':[]};batch=32
    for j in range(0,B+1,batch):
        k=min(batch,B+1-j);idx=np.tile(np.arange(N),(k,1))
        for block in groups:idx[:,block]=rng.permuted(idx[:,block],axis=1)
        if not j:idx[0]=np.arange(N)
        for i,layer in enumerate(layers):
            R=zscores(layer,idx)
            if not i: Z=R
            else:np.minimum(Z,R,out=Z)
        assert np.isfinite(Z).all()
        if j==0:
            assert (Z[0]>0).sum()==6378
            head=np.argsort(-Z[0])[:31]
            assert genes[head[0]]=='DLGAP3' and genes[head[-1]]=='DNMT3A'
            assert np.isclose(2*ndtr(-Z[0,head[-1]]),7.392987922e-7,rtol=1e-8,atol=0)
            assert (labels[head]==2).sum()==28 and possible[head].all()
            pd.DataFrame(dict(gene=genes[head],pmax=2*ndtr(-Z[0,head]),module=np.array(['none']+symbols)[labels[head]])).to_csv(out/'observed_STR_selection.csv',index=False)
        repl['original'].append(count(Z,labels))
        Z[:,~possible]=-np.inf
        repl['joint'].append(count(Z,labels))
        if j%512==0:
            temp=np.vstack(repl['joint'])[1:]
            print(j+k-1,round(monotonic()-start,1),int((temp.max(1)>=28).sum()),flush=True)
    summary=[]
    for screen,k in [('original',len(labels)),('joint',possible.sum())]:
        H=np.vstack(repl[screen]);obs=H[0];s=H[1:]
        z=pd.DataFrame(H,columns=symbols);z.insert(0,'draw',np.arange(B+1));z['max_overlap']=H.max(1)
        mcounts=(labels[:,None]==np.arange(1,9)).sum(0)
        # Optional module-size standardisation by the within-draw minimum Fisher tail.
        lookup=hypergeom.sf(np.arange(32)[:,None]-1,k,mcounts,31)
        z['min_hypergeom_p']=lookup[H,np.arange(8)].min(1)
        z.to_csv(out/(screen+'_overlap_draws.csv.gz'),index=False,compression={'method':'gzip','mtime':0})
        for test,t in [('M02',H[:,1]),('max_count_8',H.max(1)),('max_neglog_p_8',-np.log10(z.min_hypergeom_p.values))]:
            hits=int((t[1:]>=t[0]).sum())
            summary.append(dict(screen=screen,N=k,test=test,observed=t[0],n_shuffles=B,n_ge_obs=hits,p_upper=(hits+1)/(B+1),mean=t[1:].mean(),q025=np.quantile(t[1:],.025),median=np.median(t[1:]),q975=np.quantile(t[1:],.975),max_null=t[1:].max(),extra_stratum=par.extra,rng_seed=par.seed))
    df=pd.DataFrame(summary);print(df.to_string(index=False));df.to_csv(out/'donor_permutation.csv',index=False)
    print('done',monotonic()-start)
if __name__=='__main__':main()
