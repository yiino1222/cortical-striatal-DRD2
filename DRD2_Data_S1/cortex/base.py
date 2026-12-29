"""Pseudobulk expression and covariate definitions. One analytic unit per donor."""
import os
for k in ['MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS']:os.environ[k]='1'
import pandas as pd,numpy as np
from pathlib import Path
from scipy import stats
I=Path('data');O=Path('out');O.mkdir(exist_ok=True)
def out(obj,key):
 d=pd.DataFrame(obj);d.to_csv(O/(key+'.csv'),index=False,float_format='%.10g');return d
def c(*x):return np.column_stack(x).astype('f8')
def z(x):
 x=np.asarray(x);return (x-x.mean(0))/np.maximum(1e-12,x.std(0))
def H(*x):
 t=c(*x);assert np.isfinite(t).all()
 u=z(t);u[:,t.std(0)<1e-11]=0
 U,s,_=np.linalg.svd(c(np.ones(len(t)),u),full_matrices=False)
 return U[:,s>1e-8*s[0]]
def res(x,h):return x-h@(h.T@x)
def unit(x):return x/np.maximum(np.linalg.norm(x,axis=0),1e-12)
def R(x,y,h):return unit(res(x,h)).T@unit(res(y,h))
def pval(r,df):return 2*stats.t.sf(abs(r)*np.sqrt(df/np.maximum(1-r*r,1e-14)),df)
def bh(x):return stats.false_discovery_control(np.asarray(x))
def test(x,y,h):
 n=len(h);df=n-h.shape[1]-1; r=R(x,y,h)
 l,u=np.tanh(np.arctanh(np.clip(r,-.99999999,.99999999))+np.array([-1,1])*1.96/np.sqrt(df-1))
 return dict(n=n,df=df,r=r,p=pval(r,df),lo=l,hi=u)
def compare(x,y,a,h):
 r,b=R(x,c(y,a),h);v=R(y,a,h);df=len(x)-h.shape[1]-1
 det=max(1-r*r-b*b-v*v+2*r*b*v,1e-14)
 t=(r-b)*np.sqrt((df+1)*(1+v)/(2*det*(df+1)/(df-1)+(.5*(r+b))**2*(1-v)**3))
 return dict(r_ref=b,p_ref=pval(b,df),r_targets=v,diff=r-b,p_diff=2*stats.t.sf(abs(t),df-1))
def norm(a,den):return np.log2(1+1e6*a.astype(float)/np.asarray(den)[:,None])
def tech(a):return c(np.log(a.umi/a.n),a.frac_contamination/a.n,a.assay4/a.n,np.log(a.n))
def extra(a):return c(a.pct_intronic/a.n,a.pct_mt/a.n,a.num_genes/a.n)
def dem(m):return c(m.age,m.age**2,m.sex,pd.get_dummies(m.bank),m.rqs,m.pmi.fillna(0),m.pmi.isna())
def full(m,p,*q):return c(dem(m),tech(p),*(c(tech(t),t.strio/t.n) for t in q))
def batch(a):return a.filter(regex='^batch_').to_numpy()/a.n.to_numpy()[:,None]
def idx(*keys):
 ix=Q['DFC_L23'].index
 for k in keys:ix=ix.intersection(Q[k].index)
 return ix
def seq(a):return expr[a.pos.to_numpy()]
def cohort(k):
 if k=='SEA':
    K=s['B'];E=c(S.multi,S.multi1,S.multi2,np.log(S.n),np.log(S.n1),np.log(S.n2),S.patch1,S.patch2,pd.get_dummies(S.study))
    return dict(tag=k,ids=S.index,X=SX,A=SA,B=SB,K=K,h=H(K),E=E)
 i=idx(k+'_D1',k+'_D2');d=meta.loc[i];p,a,b=[Q[t].loc[i] for t in ['DFC_L23',k+'_D1',k+'_D2']]
 K=full(d,p,a,b);E=c(extra(p),extra(a),extra(b),d.pc1,d.pc2)
 return dict(tag=k,ids=i,X=seq(p),A=seq(a),B=seq(b),K=K,h=H(K),E=E,D=d,t=(p,a,b))
def linked(d2=True):
 t=[v+'_D'+l for v in ['CaH','Pu','NAC'] for l in ['1','2']]
 i=idx(*t);d=meta.loc[i];p=Q['DFC_L23'].loc[i];ab=[Q[k].loc[i] for k in t];K=full(d,p,*ab);h=H(K)
 y=c(*(seq(x)[:,gi['DRD2' if d2 else 'DRD1']] for x in ab[int(d2)::2]))
 return i,seq(p),z(res(y,h)),h
def read(k):return pd.read_csv(I/k,keep_default_na=k not in ['genes.csv','cortical_weights.csv.gz'])
meta=read('meta.csv').set_index('donor');q=read('spn.csv.gz');q['pos']=q.index
Q={k:t.set_index('donor') for k,t in q.groupby('group')};P=Q['DFC_L23']
gen=read('genes.csv').set_index('gene')
s=np.load(I/'SEA.npz');S=read('SEA.csv').set_index('donor')
assert (s['donors']==S.index).all()
g=gen.index.intersection(pd.Index(s['genes']),sort=False)
gi=dict(zip(g,range(len(g))))
raw=np.load(I/'spn.npz')['planes'].transpose(2,1,0).copy().view('<u4')[:,:,0][:,gen.index.get_indexer(g)]
expr=norm(raw,q.umi);CP=seq(P)
def project(t,genes):
 ix=pd.Index(genes).get_indexer(g);assert ix.min()>=0
 return norm(t[:,ix],t.sum(1))
SX,SA,SB=[project(s[k],s['genes']) for k in ['pfc','d1','d2']]
wold=read('cortical_weights.csv.gz').set_index('gene').weight
w=wold.reindex(g,fill_value=0).values
assert np.allclose(SX@w,S.proxy)
def legacy(co):
 if co['tag']=='SEA':return SX@w
 pos=Q['DFC_L23'].loc[co['ids']].pos
 t=np.load(I/'spn.npz')['planes'].transpose(2,1,0).copy().view('<u4')[:,:,0][pos]
 return norm(t,q.loc[pos].umi)@wold.reindex(gen.index,fill_value=0).values
def modules():
 m=pd.read_csv(O/'membership.csv',keep_default_na=False)
 labs=sorted(set(m.module)-{'unassigned'})
 W=np.zeros((len(g),len(labs)))
 for j,v in enumerate(labs):
    a=m[m.module==v];W[g.get_indexer(a.gene),j]=1/(len(a)*a.resid_sd)
 return m,labs,W
regions=['CaH','Pu','NAC','SEA']
if __name__=='__main__':
 print(len(g),len(P),len(S))
 for k in regions:
    co=cohort(k);print(k,test(legacy(co),co['B'][:,gi['DRD2']],co['h']))
