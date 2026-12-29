"""Optional donor-disjoint reanalysis. Requires the unpacked BICAN_DRD2_analysis directory.
Run: python disjoint.py /path/to/BICAN_DRD2_analysis
No files in the input directory are overwritten. A fixed, archived BICAN partition is used in both directions.
The module corresponding to M02 is labelled by the largest Jaccard similarity to the full BICAN
M02 after de novo partitioning. Every de novo module is tested against the de novo STR panel.
"""
import os,sys
from pathlib import Path
for key in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS']: os.environ[key]='1'
DST=Path(__file__).resolve().parent
SRC=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else DST
sys.path.insert(0,str(SRC));os.chdir(SRC)
from base import *
from extract import extract
from math import comb
def scan(k,selected):
    co=cohort(k); ix=co['ids'].isin(selected); ids=co['ids'][ix]
    A=co['A'][ix]; B=co['B'][ix]
    h=H(co['K'][ix])
    mask=((A>0).mean(0)>=.8)&((B>0).mean(0)>=.8)&~g.isin(['DRD1','DRD2','DRD3','DRD4','DRD5'])
    U=unit(res(c(B[:,gi['DRD2']],A[:,gi['DRD1']]),h))
    A=unit(res(A[:,mask],h)); B=unit(res(B[:,mask],h))
    a=B.T@U[:,0]; b=A.T@U[:,1]; r=(A*B).sum(0)
    t=B.T@U[:,1]; u=A.T@U[:,0]; w=U[:,0]@U[:,1]
    cc=(r*w+t*u-a*(r*t+u*w)-b*(r*u+t*w)+.5*a*b*(r*r+t*t+u*u+w*w))/((1-a*a)*(1-b*b))
    Z=(np.arctanh(a)-np.arctanh(b))*np.sqrt((len(h)-h.shape[1]-2)/(2-2*cc))
    p=2*stats.norm.sf(abs(Z))
    assert np.isfinite(p).all()
    return pd.DataFrame({'gene':g[mask],'delta':a-b,'p':p,'region':k}),ids,h.shape[1]
def striatum(selected):
    rows=[]; identifiers=set(); nn={}
    for k in regions[:3]:
        t,ids,rank=scan(k,selected);rows.append(t)
        identifiers.update(ids);nn[k+'_n']=len(ids);nn[k+'_adjustment_rank']=rank
    v=pd.concat(rows).pivot(index='gene',columns='region',values=['delta','p']).dropna()
    allow=(v.delta>0).all(1)
    ranking=pd.DataFrame({'pmax':v.p.max(1)[allow]}).reset_index().sort_values(['pmax','gene'])
    assert len(ranking)>=31
    nn['str_n']=len(identifiers);nn['str_eligible']=len(v);nn['str_directional']=len(ranking)
    return ranking.iloc[:31].copy(),set(v.index),set(v.index[allow]),nn,identifiers
def cortex(selected):
    t=P.loc[selected];x=seq(t)
    mask=((x>=1).mean(0)>=.8)&~g.isin(['DRD1','DRD2','DRD3','DRD4','DRD5','XIST','RPS4Y1','DDX3Y','KDM5D','UTY','EIF1AY','ZFY'])
    h=H(dem(meta.loc[selected]),tech(t))
    clusters=extract(res(x[:,mask],h),k=25,seed=2714)
    labels=pd.Series('unassigned',index=g[mask],name='module')
    for i,j in enumerate(clusters):
        labels.iloc[j]=f'C{i+1:02d}'
    return labels,len(clusters),h.shape[1]
def exact(n,k,r,d):
    if n==0 or k==0 or r==0:return 1.
    return sum(comb(k,j)*comb(n-k,r-j) for j in range(d,r+1))/comb(n,r)
ref=pd.read_csv(O/'membership.csv',keep_default_na=False)
m02=set(ref.loc[ref.module=='M02','gene'])
sp=read('split.csv').set_index('donor').reindex(P.index)['set']
discovery=sp.index[sp.eq('discovery')];other=sp.index[~sp.eq('discovery')]
assert len(P)==144 and len(discovery)==58 and len(other)==86
resrows=[];panelrows=[];modulerows=[]
for key,ctx,strs in [('discovery_CTX',discovery,other),('other_CTX',other,discovery)]:
    chosen,universe,positive,numbers,used=striatum(strs)
    assert not set(ctx)&set(used)
    labels,total,h_rank=cortex(ctx)
    mods=[k for k in sorted(labels.unique()) if k!='unassigned']
    jitter={}
    for m in mods:
        genes=set(labels.index[labels==m]);jitter[m]=len(genes&m02)/len(genes|m02)
    corresponding=max(jitter,key=jitter.get)
    sel=set(chosen.gene)
    for j,(_,v) in enumerate(chosen.iterrows(),start=1):
        panelrows.append(dict(analysis=key,rank=j,gene=v.gene,pmax=v.pmax,ctx_module=labels.get(v.gene,'not_eligible')))
    modulerows.append(labels.rename_axis('gene').reset_index().assign(analysis=key))
    for m in mods:
        genes=set(labels.index[labels==m])
        for background,u in [('all_eligible',universe),('directional',positive)]:
            U=set(labels.index)&u
            n=len(U);k=len(genes&U);r=len(sel&U);d=len(genes&sel&U)
            pv=exact(n,k,r,d)
            resrows.append(dict(analysis=key,background=background,ctx_n=len(ctx),ctx_adjustment_rank=h_rank,ctx_eligible=len(labels),modules=total,**numbers,shared_donors=len(set(ctx)&set(used)),module=m,ctx_size=len(genes),
                            jaccard_M02=jitter[m],closest_M02=m==corresponding,N=n,K=k,R=r,D=d,
                            expected=r*k/n,fold=d*n/(r*k) if k*r else np.nan,P=pv,P_Bonf_modules=min(1,pv*total)))
res=pd.DataFrame(resrows)
for background in ['all_eligible','directional']:
    ix=res.background==background
    res.loc[ix,'P_Bonf_modules_and_directions']=np.minimum(1,res.loc[ix,'P']*ix.sum())
res.to_csv(DST/'disjoint_results.csv',index=False)
pd.DataFrame(panelrows).to_csv(DST/'disjoint_sets.csv',index=False)
pd.concat(modulerows,ignore_index=True).to_csv(DST/'disjoint_modules.csv.gz',compression={'method':'gzip','mtime':0},index=False)
print(res.loc[res.closest_M02].to_string(index=False))
