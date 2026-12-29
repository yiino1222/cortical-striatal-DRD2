"""Caudate analysis functions used by Data S1.

The active functions below come from base.py, loading.py, axis31.py and
transfer.py. The adapter replaces eager loading of unrelated BICAN discovery
analyses with the exact BICAN-only STR weights supplied in Data S1.
"""
import os
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from inference import analyze, boot, dep, holm, jack, mat

I=Path(os.environ.get("CAUDATE_INPUT","data"))
s=np.load(I/"SEA.npz",allow_pickle=False)
g=pd.Index(pd.read_csv(I/"genes.csv",keep_default_na=False).gene)
g=g.intersection(pd.Index(s["genes"]),sort=False)
assert len(g)==17891 and g.is_unique
d=pd.read_csv(I/"local.csv")
a=np.load(I/"local.npz",allow_pickle=False)
pg=pd.Index(a["genes"])
assert len(d)==127 and pg.is_unique
assert a["peaks"][[0,4,5]].tolist()==["chr5-175443927-175445163",
       "chr11-113473878-113474920","chr11-113474974-113475808"]

# Original functions, grouped by source module.
# base.py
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

def test(x,y,h):
 n=len(h);df=n-h.shape[1]-1; r=R(x,y,h)
 l,u=np.tanh(np.arctanh(np.clip(r,-.99999999,.99999999))+np.array([-1,1])*1.96/np.sqrt(df-1))
 return dict(n=n,df=df,r=r,p=pval(r,df),lo=l,hi=u)

def norm(a,den):return np.log2(1+1e6*a.astype(float)/np.asarray(den)[:,None])

def project(t,genes):
 ix=pd.Index(genes).get_indexer(g);assert ix.min()>=0
 return norm(t[:,ix],t.sum(1))

# loading.py
def design(d,mode='main'):
 x=[d.male,d.aud]
 if mode!='no_age':x+=[d.Age]
 if mode!='no_pool':x+=[pd.get_dummies(d.pool)]
 if mode!='basic':
    for lab in ['D1','D2']:
        x+=[np.log(d[lab]),np.log(d[lab+'_umi']),np.log(d[lab+'_atac']),d[lab+'_tss'],d[lab+'_Striosome']/d[lab]]
        if mode=='ext':x+=[d[lab+'_nucl'],d[lab+'_mt']]
 return c(*x)

def Gcounts(lab,t='01'):
 return sum(a['R'+lab+u] for u in t),sum(a['R'+lab+u+'_depth'] for u in t)

def GX(lab,t='01'):
 x,D=Gcounts(lab,t);return norm(x,D)

# axis31.py
def centered(x,h):return z(res(x,h))

def pairscore(x,y,h):return z(centered(x,h)+centered(y,h))

def Atrack(t='D2',half='01'):
 cnt=sum(a['A'+t+k] for k in half)
 den=sum(a['A'+t+k+'_depth'] for k in half)
 assert a['peaks'][4].startswith('chr11-113473878') and a['peaks'][5].startswith('chr11-113474974')
 return norm(c(cnt[:,4:6].sum(1),cnt),den)

# transfer.py
def did(D,h):
    # Each bootstrap / donor deletion keeps the paired readouts together
    r=mat(res(D,h))
    def f(x):return x[...,0,2]-x[...,1,3]-x[...,0,4]+x[...,1,5]
    J=f(jack(D,h)); v=f(r)
    b=np.concatenate([f(q) for q in boot(D,h,np.random.default_rng(87555),5000)])
    se=J.std()*np.sqrt(len(J)-1)
    return dict(RNA_difference=r[0,2]-r[1,3],ATAC_difference=r[0,4]-r[1,5],interaction=v,bootlo=np.quantile(b,.025),boothi=np.quantile(b,.975),se=se,p=2*stats.t.sf(abs(v/se),len(h)-h.shape[1]-1))

# Adapter. Retain only the outputs used by the three caudate scripts.
# Y[:,1] and Y[:,3] match the original receptor columns in loading.DATA.
def DATA(k):
    if k=="SEA":
        A,B,C=[project(s[t],s["genes"]) for t in ("d1","d2","pfc")]
        h=H(s["B"])
        feature=g
        assert h.shape==(40,9)
    elif k=="Green":
        A,B,C=GX("D1"),GX("D2"),None
        h=H(design(d))
        feature=pg
        assert h.shape==(127,36)
    else:
        raise ValueError("Choose SEA or Green")
    Y=c(B[:,feature.get_loc("DLGAP3")],B[:,feature.get_loc("DRD2")],
        A[:,feature.get_loc("DLGAP3")],A[:,feature.get_loc("DRD1")])
    return dict(k=k,A=A,B=B,C=C,Y=Y,h=h)

def wide(v):
    if v["k"]=="Green":
        # The 31-gene STR set uses the full, unsplit RNA pseudobulks.
        panel=pd.read_csv('out/BICAN_reselected.csv')
        j=g.get_indexer(panel.gene)
        with np.load(I/'green_wide.npz',allow_pickle=False) as fp:
            assert j.min()>=0 and len(j)==31 and fp['observed'][j].all()
            return [norm(fp[t],Gcounts(t)[1]) for t in ['D1','D2']]
    return v["A"],v["B"]
