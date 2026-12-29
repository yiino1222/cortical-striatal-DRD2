"""Recreate and compare BICAN DRD2 and ADORA2A discovery and SEA-AD evaluation.
Args: Striatum31_analysis root, DRD2_RNA_ATAC_Source/data, mapped.csv.
Fixed gene sets, fixed 443 outcomes and BICAN coefficients in all SEA-AD bootstrap refits.
"""
from pathlib import Path
import os,sys
for opt in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[opt]='1'
outdir=Path(__file__).resolve().parent
original,tab,mapped=map(lambda x: Path(x).resolve(),sys.argv[1:4])
os.chdir(original);sys.path.insert(0,str(original))
from base import cohort,unit,z,res,H,np,pd,g,gi,s,regions
from scipy import stats
def save(t,name):pd.DataFrame(t).to_csv(outdir/(name+'.csv'),index=False,float_format='%.12g')
gp=pd.read_csv(tab/'receptors.csv').query('GPCR==1').merge(pd.read_csv(mapped)[['gene','feature','SEA_gene']],on='gene',validate='1:1')
assert len(gp)==443
idx2=gp.index[gp.gene=='DRD2'][0]
idxa=gp.index[gp.gene=='ADORA2A'][0]
targets=[('DRD2','DRD1'),('ADORA2A','DRD1'),('ADORA2A','ADORA1')]
cands=pd.read_csv(tab/'gene_screen.csv.gz',keep_default_na=False)
ix=g.get_indexer(cands.gene)
assert ix.min()>=0
S=pd.Index(s['genes'])
R=list()
for reg in regions[:3]:
    u=cohort(reg);Q=u['h']
    u1=unit(res(u['A'],Q));u2=unit(res(u['B'],Q))
    a=u1[:,ix];b=u2[:,ix]
    rho=(a*b).sum(0)
    if reg=='CaH':joint=z(a+b)
    R.append((reg,len(Q)-Q.shape[1]-2,u1,u2,a,b,rho))
membership=pd.read_csv(tab/'cortical_membership.csv',keep_default_na=False)
m2=membership.query('module=="M02"')
def logx(src,ind):return np.log2(1+1e6*src[:,ind].astype(float)/src.sum(axis=1,keepdims=True))
def findgenes(t,base):
    dd=cands[['gene']].copy()
    for reg,df,u1,u2,a,b,rho in R:
        x=u2[:,gi[t]];y=u1[:,gi[base]]
        p=x@b;q=y@a
        m=y@b;n=x@a;v=x@y
        dep=(rho*v+m*n-p*(rho*m+n*v)-q*(rho*n+m*v)+.5*p*q*(rho*rho+m*m+n*n+v*v))/np.maximum(1e-10,(1-p*p)*(1-q*q))
        stat=(np.arctanh(np.clip(p,-.999999999,.999999999))-np.arctanh(np.clip(q,-.999999999,.999999999)))*np.sqrt(df/np.maximum(2-2*dep,1e-12))
        dd['delta_'+reg]=p-q;dd['p_'+reg]=2*stats.norm.sf(abs(stat))
    dd=dd.loc[~dd.gene.isin([t,base])]
    dd=dd[(dd.filter(regex='^delta_')>0).all(axis=1)].copy()
    dd['pmax']=dd.filter(regex='^p_').max(axis=1)
    z31=dd.sort_values(['pmax','gene']).head(31).copy()
    elig=z31.index.to_numpy()
    lam,eig=np.linalg.eigh(joint[:,elig].T@joint[:,elig]/len(joint))
    w=eig[:,-1]*np.sign(eig[:,-1].sum())
    z31['weight']=w
    z31['target']=t;z31['comparator']=base
    return z31,len(dd),lam[-1]/lam.sum()
X=[];W=[];K=[];names=[];panels=[]
for t,b in targets:
    d,N,prop=findgenes(t,b)
    if t=='DRD2':
        assert list(d.gene)==list(pd.read_csv(tab/'genes.csv').gene)
        np.testing.assert_allclose(d.weight,pd.read_csv(tab/'genes.csv').weight,atol=1e-9)
    panels.append(d)
    gg=S.get_indexer(d.gene);assert gg.min()>=0
    no=m2[~m2.gene.isin([*d.gene,t,b])]
    X.append(logx(s['pfc'],gg)); W.append(d.weight.values)
    K.append(logx(s['pfc'],S.get_indexer(no.gene))@(1/no.resid_sd.to_numpy())/len(no))
    names.append(dict(target=t,D1_comparator=b,eligible_positive=N,pc1=prop,STR_genes_in_M02=d.gene.isin(m2.gene).sum(),overlap_with_DRD2_panel=d.gene.isin(panels[0].gene).sum(),M02_remaining=len(no),GPCR_predictors=d.gene.isin(gp.SEA_gene).sum()))
save(pd.concat(panels),'target_panels')
X=np.column_stack(X);K=np.column_stack(K);W=np.array(W)
assert (s['genes'][gp.feature.to_numpy()]==gp.SEA_gene).all()
Y=logx(s['d2'],gp.feature.to_numpy());M=H(s['B'])
def fit(i):
    q=H(M[i]);n=len(i);xl=unit(res(X[i],q)).reshape(n,len(W),31)
    F=unit(np.einsum('ntg,tg->nt',xl,W))
    C=unit(res(K[i],q))
    S=np.column_stack([F,C])
    O=unit(res(Y[i],q))
    return S.T@O, S.T@S, O[:,idx2]@O[:,idxa]
r,dep,rec=fit(np.arange(40))
np.testing.assert_allclose(r[0],gp.r,atol=1e-8)
np.testing.assert_allclose(r[3],gp.r_M02,atol=1e-8)
print('Final data verified',rec,flush=True)
rng=np.random.default_rng(20261229)
bs=np.stack([fit(rng.integers(0,40,40))[0] for _ in range(5000)])
def comp(x,y,r):
    delta=x-y
    c=((r-x*y/2)*(1-x**2-y**2-r**2)+r**3)/((1-x**2)*(1-y**2))
    p=2*stats.norm.sf(abs((np.arctanh(x)-np.arctanh(y))*np.sqrt(29/(2-2*c))))
    lo_x,hi_x=np.tanh(np.arctanh(x)+np.array([-1,1])*stats.norm.ppf(.975)/np.sqrt(29))
    lo_y,hi_y=np.tanh(np.arctanh(y)+np.array([-1,1])*stats.norm.ppf(.975)/np.sqrt(29))
    rad=lambda a,b:np.sqrt(a**2+b**2-2*a*b*c)
    return delta,delta-rad(x-lo_x,hi_y-y),delta+rad(hi_x-x,y-lo_y),p
resu=[]
for j,rr in enumerate(r):
    rank=1+(rr[:,None]>rr[[idx2,idxa]]).sum(0)
    bootrk=1+(bs[:,j,:,None]>bs[:,j,:][:,None,[idx2,idxa]]).sum(1)
    dlt,lo,hi,p=comp(rr[idx2],rr[idxa],rec)
    row=dict(**names[j%3],score_type='STR' if j<3 else 'fixed_M02_minus_panel',r_with_original_STR=dep[j,0],r_with_original_CTX=dep[j,3],top_gene=gp.gene.iat[rr.argmax()],r_top=rr.max(),r_DRD2=rr[idx2],rank_DRD2=rank[0],r_ADORA2A=rr[idxa],rank_ADORA2A=rank[1],r_DRD2_minus_r_ADORA2A=dlt,lo=lo,hi=hi,p_nominal=p)
    for l,sym in enumerate(['DRD2','ADORA2A']):
        row[sym+'_boot_median_rank']=np.median(bootrk[:,l])
        row[sym+'_boot_top1']=(bootrk[:,l]==1).mean()
        row[sym+'_boot_top10']=(bootrk[:,l]<=10).mean()
    resu.append(row)
save(resu,'paired_targets')
print(pd.DataFrame(resu).T.round(4).to_string())
