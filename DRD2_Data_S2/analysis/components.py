"""SEA-AD frontal STR / CTX-only decomposition. No donor records exported.
Run by itself to recompute tests from input_correlations.csv, or pass --data
and --sea pointing at the unzipped source directory and SEA-AD counts (see README).
"""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from scipy import stats
root=Path(__file__).resolve().parent
ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('--data', type=Path)
ap.add_argument('--sea',type=Path)
ap.add_argument('--out',type=Path,default=root)
args=ap.parse_args()
out=args.out
out.mkdir(exist_ok=True,parents=True)
def write(tbl,name):
    pd.DataFrame(tbl).to_csv(out/(name+'.csv'),index=False,float_format='%.14g')
def holm(p):
    p=np.asarray(p)
    i=np.argsort(p)
    return np.minimum(1.,np.maximum.accumulate(np.arange(len(i),0,-1)*p[i]))[np.argsort(i)]
def corr(x):
    u=x-x.mean(axis=-2,keepdims=True)
    u/=np.linalg.norm(u,axis=-2,keepdims=True)
    return u.swapaxes(-1,-2)@u
def residual(x,h):
    return x-h[:,None]*(h@x/(h@h))[None,:]
N,K=40,9
def evaluate(a,b,c,rank=K):
    # a and b share one score, c is the D2–D1 receptor correlation
    df=N-rank-1
    scal=np.sqrt(df-1)
    def CI(x):return np.tanh(np.arctanh(x)+np.array([-1,1])*stats.norm.ppf(.975)/scal)
    def tp(x):return 2*stats.t.sf(abs(x)*np.sqrt(df/(1-x*x)),df)
    dep=((c-.5*a*b)*(1-a*a-b*b-c*c)+c**3)/((1-a*a)*(1-b*b))
    Z=(np.arctanh(a)-np.arctanh(b))*scal/np.sqrt(2-2*dep)
    def rad(x,y):return np.sqrt(x*x+y*y-2*dep*x*y)
    l,u=CI(a)
    v,w=CI(b)
    d=a-b
    det=1-a*a-b*b-c*c+2*a*b*c
    tw=d*np.sqrt((df+1)*(1+c)/(2*det*(df+1)/(df-1)+((a+b)/2)**2*(1-c)**3))
    return dict(r2=a,p_r2=tp(a),lo_r2=l,hi_r2=u,r1=b,p_r1=tp(b),lo_r1=v,hi_r1=w,
                delta=d,lo_delta=d-rad(a-l,w-b),hi_delta=d+rad(u-a,b-v),
                Z_DC=Z,p_delta=2*stats.norm.sf(abs(Z)),p_Williams=2*stats.t.sf(abs(tw),df-1))
D=args.data
if D:
    src=pd.read_csv(D/'SEA.csv')
    assert len(src)==N
    V=src[['score','M02','DRD2_D2','DRD1_D1']].to_numpy()
    assert np.isfinite(V).all()
    S=corr(V)
    W=pd.read_csv(D/'genes.csv')
    weights=W.weight.to_numpy()
    rebuild=src[W.gene].to_numpy()@weights
    np.testing.assert_allclose((rebuild-rebuild.mean())/rebuild.std(),V[:,0],atol=2e-8)
    cols=['STR','CTX_only','DRD2_in_D2','DRD1_in_D1']
    pd.DataFrame(S,index=cols,columns=cols).to_csv(out/'input_correlations.csv',float_format='%.16g')
    # Check the 31-gene ranking from full BICAN screen
    g=pd.read_csv(D/'gene_screen.csv.gz',keep_default_na=False)
    pos=(g[['delta_CaH','delta_Pu','delta_NAC']]>0).all(axis=1)
    short=g.loc[pos].copy()
    short['pmax']=short[['p_CaH','p_Pu','p_NAC']].max(axis=1)
    top=short.sort_values(['pmax','gene']).head(31)
    assert len(g)==15277 and len(short)==6378 and list(top.gene)==list(W.gene)
    write(top[['gene','delta_CaH','p_CaH','delta_Pu','p_Pu','delta_NAC','p_NAC','pmax']],'screen_verification_top31')
    orig=pd.read_csv(D/'estimates.csv').query('area=="SEA"').set_index('predictor')
    rows=[]
    for j,label in enumerate(['panel','rest_M02','panel_given_M02','M02_given_panel']):
        s=j%2
        h=V[:,1-s]
        X=V[:,[s,2,3]]
        R=corr(X if j<2 else residual(X,h))
        res=evaluate(R[0,1],R[0,2],R[1,2],K+int(j>=2))
        for key in orig.columns.intersection(list(res)):
            np.testing.assert_allclose(res[key],orig.loc[label,key],atol=1e-8)
        rows.append(dict(predictor=label,**res))
    write(rows,'original_checks')
else:
    S=pd.read_csv(root/'input_correlations.csv',index_col=0).to_numpy()
assert np.linalg.eigvalsh(S).min()>0
def coords(R):
    rho=R[...,0,1,None]
    a,b=R[...,0,2:],R[...,1,2:]
    return np.concatenate([(a+b)/np.sqrt(2+2*rho),(b-a)/np.sqrt(2-2*rho)],axis=-1)
axes=['Common','Relative']
vals=coords(S)
res=[]
for j,label in enumerate(axes):
    a,b=vals[2*j:2*j+2]
    res.append(dict(component=label,donors=N,design_rank=K,df=N-K-1,
        score_variance_fraction=(1+(-1)**j*S[0,1])/2,**evaluate(a,b,S[2,3])))
tab=pd.DataFrame(res)
rps=tab[['p_r2','p_r1']].to_numpy().ravel()
dps=tab.p_delta.to_numpy()
tab[['p_r2_holm4','p_r1_holm4']]=holm(rps).reshape(2,2)
tab['p_delta_holm2']=holm(dps)
h6=holm(np.r_[rps,dps])
tab[['p_r2_holm6','p_r1_holm6']]=h6[:4].reshape(2,2)
tab['p_delta_holm6']=h6[4:]
write(tab,'component_tests')
print(tab.T)
if D:
    def z(x):return (x-x.mean(axis=0))/x.std(axis=0)
    st,ct,y2,y1=z(V).T
    scores=np.column_stack([(st+ct)/np.sqrt(2),(ct-st)/np.sqrt(2)])
    chk=corr(np.column_stack((scores,y2,y1)))
    assert abs(chk[0,1])<1e-13
    np.testing.assert_allclose(chk[:2,2:].ravel(),vals,atol=1e-13)
    np.testing.assert_allclose(scores.var(axis=0)/2,tab.score_variance_fraction)
if D and args.sea:
    # Refitting starts from archived pseudobulk counts and the actual 8 covariates.
    raw=np.load(args.sea,allow_pickle=False)
    assert raw['pfc'].shape==(40,36601) and raw['B'].shape==(40,8)
    genes=pd.Index(raw['genes'])
    cm=pd.read_csv(D/'CTX_membership.csv',keep_default_na=False)
    cm=cm.loc[~cm.shared]
    assert len(cm)==2386 and not set(cm.gene)&set(W.gene)
    assert genes.is_unique and all(t in genes for t in [*cm.gene,*W.gene,'DRD2','DRD1'])
    def expr(which,sel):
        a=raw[which].astype(float)
        return np.log2(1+1e6*a[:,genes.get_indexer(sel)]/a.sum(axis=1,keepdims=True))
    mat=np.column_stack((expr('pfc',W.gene),
                         expr('pfc',cm.gene)@cm.CTX_only_weight.to_numpy(),
                         expr('d2',['DRD2']),expr('d1',['DRD1'])))
    H=np.column_stack((np.ones(N),z(raw['B'])))
    assert np.linalg.matrix_rank(H)==K
    def zs(x):
        return (x-x.mean(axis=-2,keepdims=True))/x.std(axis=-2,keepdims=True)
    def refit(ix):
        design=H[ix]
        q,d,_=np.linalg.svd(design,full_matrices=False)
        q=q*(d[...,None,:]>d[...,:1,None]*1e-9)
        t=mat[ix]
        e=zs(t-q@(q.swapaxes(-2,-1)@t))
        return np.concatenate((e[...,:31]@weights[:,None],e[...,31:]),axis=-1)
    ids=np.arange(N)
    original=refit(ids)
    # The archive for figures uses increasing STR score order.
    original=zs(original)[np.argsort(original[:,0])]
    print('Largest absolute difference in 160 standardised donor values:',abs(original-V).max())
    np.testing.assert_allclose(original,V,atol=5e-8)
    np.testing.assert_allclose(corr(original),S,atol=2e-9)
    # Resample all tissues together. Keep BICAN weights fixed, refit all SEA-AD models.
    def stats_vec(x):
        a,b,c,d=np.moveaxis(coords(corr(x)),-1,0)
        dc,dr=a-b,c-d
        return np.stack([a,b,c,d,dc,dr,dc-dr,np.abs(dc)-np.abs(dr)],axis=-1)
    jack=stats_vec(refit(np.array([np.delete(ids,j) for j in ids])))
    est=stats_vec(original)
    rng=np.random.default_rng(20261229)
    boot=np.concatenate([stats_vec(refit(rng.integers(N,size=(500,N)))) for _ in range(100)])
    assert np.isfinite(boot).all()
    se=np.sqrt((N-1)*jack.var(axis=0))
    jb=2*stats.t.sf(abs(est/se),N-K-1)
    lo,hi=np.quantile(boot,[.025,.975],axis=0)
    names=['Common_DRD2','Common_DRD1','Relative_DRD2','Relative_DRD1','Delta_common','Delta_relative','Delta_common_minus_Delta_relative','Abs_Delta_common_minus_Abs_Delta_relative']
    sens=pd.DataFrame(dict(measure=names,estimate=est,bootstrap_lo=lo,bootstrap_hi=hi,
         LOO_min=jack.min(axis=0),LOO_max=jack.max(axis=0),jackknife_SE=se))
    # Student t approximation only for the signed secondary comparison, as in Fig. 4D.
    sens['jackknife_P_signed_comparison_only']=np.nan
    sens.loc[6,'jackknife_P_signed_comparison_only']=jb[6]
    # Use the same t reference for the nominal test and the signed interval.
    df=N-K-1
    half_width=stats.t.ppf(.975,df)*se[6]
    sens.loc[6,'jackknife_t_df']=df
    sens.loc[6,'jackknife_t_lo']=est[6]-half_width
    sens.loc[6,'jackknife_t_hi']=est[6]+half_width
    print(sens.to_string(index=False))
    write(sens,'refit_sensitivity')
