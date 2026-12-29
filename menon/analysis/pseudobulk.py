import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[name]='1'
from grab import *
import numpy as np
WS=[pd.read_csv(f).set_index('gene').weight for f in ('BICAN_only.csv','weights.csv')]
panels=['BICAN_only','original']
def summary(x,ii):
    z=x[:,2+np.atleast_1d(ii)].astype(float)
    d=x[:,0].astype(float);den=d.sum();counts=z.sum(0)
    p=counts/den;a=z-d[:,None]*p
    B=a/((counts+1.e-6*den)*np.log(2))
    cov=B.T@B*len(d)/max(1,len(d)-1)
    return np.log2(1.+1.e6*p),cov,counts
def aggregate(t):
    z=np.load(done(t),allow_pickle=False)
    assert np.allclose(z['qc'],1)
    x,genes,lab,atac,batch,mt=[z[k] for k in ['x','genes','label','atac','batch','mt']]
    gi=pd.Index(genes); col=lambda k:x[:,2+gi.get_loc(k)]
    upper=((col('CUX2')>0)|(col('LINC00507')>0))&(col('FEZF2')==0)&(col('FOXP2')==0)
    isCtx=t.BrainRegion!='PUT'
    if isCtx:
        ex=lab=='Excitatory'
        masks={'Exc':ex,'Upper':ex&upper,'ExcRORB':ex|(lab=='RORB-Neuron'),'ExcJoint':ex&atac}
    else:
        masks={}
        for p0 in ['D1','D2']:
            mask=(lab=='DR'+p0+'-MSNs')
            masks[p0]=mask;masks[p0+'Joint']=mask&atac
    rows=[]
    for l,mask in masks.items():
        b=x[mask]
        if len(b)==0:continue
        bnum=batch[mask]
        uq,cnt=np.unique(bnum,return_counts=True)
        info=dict(donor=t.BannerDonorID,recovered=bool(z.get('recovered',False)),area=t.BrainRegion,cell=l,n=len(b),depth=np.log(b[:,0].mean()),umi=b[:,0].sum(),mt=mt[mask].mean(),atac=atac[mask].mean(),
          rp=np.mean(np.char.startswith(bnum,'RP')),nBatch=len(uq),dominant=uq[cnt.argmax()],ngene=np.log(b[:,1].mean()))
        if isCtx:
            for k,w in enumerate(WS):
                ii=gi.get_indexer(w.index);assert ii.min()>=0
                val,cv,c=summary(b,ii)
                info['x'+str(k)]=val;info['v'+str(k)]=cv; info['min'+str(k)]=c.min()
        else:
            for a in ['SLC17A7','PENK','ADORA2A','TAC1','PDYN','FOXP1']:info[a]=b[:,2+gi.get_loc(a)].sum()*1e6/b[:,0].sum()
            for g in ('DRD1','DRD2'):
                val,cv,c=summary(b,gi.get_loc(g))
                info[g]=val[0];info[g+'_v']=cv[0,0];info[g+'_c']=c[0]
        rows.append(info)
    return rows
def main():
    import sys
    m=j[j.BrainRegion.isin(['PUT','CING'] if 'partial' in sys.argv else ['PUT','CING','MTG'])]
    assert all(done(t).exists() for t in m.itertuples())
    L=[a for t in m.itertuples() for a in aggregate(t)]
    M=pd.DataFrame(L);M.to_pickle('work/pb.pkl')
    ss=s.set_index('BannerID')
    Z=pd.DataFrame(dict(mci=(ss.MCI=='yes').astype(int),pdgroup=(ss.PD=='yes').astype(int),ad=(ss.AD=='yes').astype(int),dem=ss.dementia_yn.astype(int),age=ss.age_at_death.astype(float),sex=ss.sex.astype(float),pmi=ss.PMI.astype(float),mmse=pd.to_numeric(ss.last_mmse_test_score,errors='coerce'),lb=pd.to_numeric(ss.sum_lb_density,errors='coerce')))
    Z.to_csv('work/donor.csv')
    print(M.groupby(['area','cell']).n.agg(['sum','median','min','max']))
    print(M[M.cell=='D2'][['n','DRD2_c']].describe().round(1))
if __name__=='__main__':
    Path('work').mkdir(exist_ok=True);main()
