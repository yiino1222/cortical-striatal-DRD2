"""Within-module controls and partial correlations from matched.py, BICAN-only arm.
Supply extracted Data S1 directory as the argument. The optional --plots switch
writes standardised residuals to the private working directory. Do not distribute them.
"""
from base import *
import sys
from scipy import sparse
from inference import holm,dep,mat
m,labs,W=modules()
assert labs[1]=='M02'
m2=W[:,1]
D=Path(__file__).resolve().parent
S1=Path(sys.argv[1]).resolve()
rngN=9999
N1=pd.read_csv('out/BICAN_reselected.csv')
common=pd.Index((D/'control_genes.txt').read_text().splitlines())
G=m.merge(pd.read_csv(S1/'data/GC.csv'),on='gene',how='left')
G.GC=G.GC.fillna(G.GC.median());G.kME=pd.to_numeric(G.kME,errors='coerce')
F=np.c_[np.log(G.span),G['mean'],np.log(G.resid_sd),G.GC,G.kME]
ind=g.get_indexer(G.gene);assert ind.min()>=0
eligible=G.gene.isin(common).to_numpy()
def sets(t):
    ids=pd.Index(G.gene).get_indexer(t.gene)
    assert min(ids)>=0 and eligible[ids].all()
    arr=np.zeros((rngN+1,31),int);arr[0]=ids
    r=np.random.default_rng(82671)
    for i,j in enumerate(ids):
        union=G.module.eq(G.module.iat[j]).to_numpy()
        ix=np.where(union & np.isfinite(F).all(1) & eligible & (~G.gene.isin(t.gene).to_numpy()))[0]
        dist=(F[ix]-F[j])/np.nanstd(F[union],axis=0)
        dist[:,-1]*=2
        near=ix[np.argsort((dist**2).sum(1))[:30]]
        draw=r.choice(near,rngN)
        again=(draw[:,None]==arr[1:,:i]).any(1)
        while again.any():
            draw[again]=r.choice(near,again.sum());again=(draw[:,None]==arr[1:,:i]).any(1)
        arr[1:,i]=draw
    assert np.all(np.diff(np.sort(arr,axis=1),axis=1)>0)
    return ind[arr]
def row(x):
    return x/np.maximum(np.linalg.norm(x,axis=1,keepdims=True),1e-12)
def contrast(x,y2,y1,h):
    d=dep(mat(res(np.column_stack([x,y2,y1]),h)),len(h)-h.shape[1],(0,1),(0,2))
    r2=test(x,y2,h);r1=test(x,y1,h)
    return dict(r2=r2['r'],p_r2=r2['p'],r1=r1['r'],p_r1=r1['p'],delta=d['delta'],p_delta=d['p'],lo_delta=d['lo'],hi_delta=d['hi'],abs_delta=abs(r2['r'])-abs(r1['r']))
def project(arr,w):
    return sparse.csr_matrix((np.tile(w,arr.shape[0]),arr.ravel(),np.arange(0,arr.size+1,len(w))),shape=(len(arr),len(g)))

def gen():
    for k in regions:
        d=cohort(k)
        yield k,'base',d['X'],d['B'][:,gi['DRD2']],d['A'][:,gi['DRD1']],d['h'],np.ones(len(g),bool)
def main():
    panels=[('BICAN_only',N1,sets(N1))]
    A=[];B=[]
    for k,base,C,y2,y1,h,avail in gen():
        Y=res(C,h);a2=res(y2,h);a1=res(y1,h)
        for nam,t,arr in panels:
            assert avail[arr].all()
            assert (g[arr[0]]==t.gene.to_numpy()).all()
            w=t.weight.values
            M=m2.copy();M[~avail]=0;M[arr[0]]=0
            broad=Y@M
            sc=project(arr,w)@z(Y).T
            unit=row(sc);r2=unit@(a2/np.linalg.norm(a2));r1=unit@(a1/np.linalg.norm(a1))
            aa=dict(area=k,model=base,panel=nam,n=len(h))
            for metric,rr in [('r2',r2),('signed',r2-r1),('absolute',np.abs(r2)-np.abs(r1))]:
                p=(1+(rr[1:]>=rr[0]).sum())/len(rr)
                A.append(dict(**aa,metric=metric,observed=rr[0],ref_mean=rr[1:].mean(),ref_p05=np.percentile(rr[1:],5),ref_p95=np.percentile(rr[1:],95),p_emp=p))
            if k=='SEA':out(dict(r=r2[1:]),'matched_sets')
            if '--plots' in sys.argv:
                vals=pd.DataFrame(dict(score=z(sc[0]),DRD2_D2=z(a2),DRD1_D1=z(a1),M02=z(broad)))
                if k=='SEA':vals[t.gene.tolist()]=z(Y[:,arr[0]])
                vals.sort_values('score').to_csv(O/(k+'.csv'),index=False,float_format='%.14g')
            a=sc[0];corr=np.corrcoef(a,broad)[0,1]
            for lab,sig,des in [('panel',a,h),('rest_M02',broad,h),('panel_given_M02',a,H(h,broad)),('M02_given_panel',broad,H(h,a))]:
                vals=contrast(sig,y2,y1,des)
                if lab=='panel':
                    np.testing.assert_allclose([vals['r2'],vals['r1']],[r2[0],r1[0]],atol=1e-8)
                B.append(dict(**aa,predictor=lab,r_panel_M02=corr,n_M02=(M!=0).sum(),**vals))
    a=pd.DataFrame(A);b=pd.DataFrame(B)

    additional=pd.read_csv(D/'menon_holm_inputs.csv')
    for pan,sub in b.groupby('predictor'):
        for mtr in ['p_r2','p_delta']:
            b.loc[sub.index,mtr+'_holm']=holm(np.r_[sub[mtr].to_numpy(),additional.loc[additional.predictor.eq(pan),mtr].to_numpy()])[:len(sub)]
    out(a,'matched_bican_sea')
    out(b,'estimates')
    print(b.query('area=="SEA"')[['predictor','r2','r1','delta','p_delta']])
if __name__=='__main__':main()
