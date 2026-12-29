"""Grouped same-donor cortex--PUT association and paired readout comparisons."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
import numpy as np,pandas as pd
from scipy import stats
from pathlib import Path
out=Path('results');out.mkdir(exist_ok=True)
M=pd.read_pickle('work/pb.pkl');Z=pd.read_csv('work/donor.csv',index_col=0)
assert len(Z)==101 and set(Z.index)==set(M.donor)
ws=[pd.read_csv(f).weight.values for f in ['BICAN_only.csv','weights.csv']]
def group(area,name):return M[(M.area==area)&(M.cell==name)].set_index('donor')
def z(v):return (v-v.mean(0))/np.maximum(v.std(0),1.e-10)
def basis(v):
    u,s,_=np.linalg.svd(v,full_matrices=False)
    return u[:,s>s[0]*1.e-8]
def res(u,x):return x-u@(u.T@x)
def frame(mod,area='CING',cname='Exc',pair=False,joint=False,window='',n=20,k=0,check='base'):
    c=group(area,cname)
    types=['D2','D1'] if pair else ['D2']
    P={l:group('PUT',l+('Joint' if joint else '')) for l in types}
    s=Z.copy()
    if mod=='dem':s=s[s.pdgroup==1]
    if check=='noAD':s=s[s.ad==0]
    if check=='noMCI':s=s[s.mci==0]
    if check=='shortPMI':s=s[s.pmi<=8]
    A={}
    if joint:aa=pd.read_csv('atac.csv')
    for l,p in P.items():
        s=s.loc[s.index.intersection(p[p.n>=n].index)]
        if check=='no_recovered' or joint:s=s.loc[~p.loc[s.index].recovered]
        if check in ('quality','identity'):
            good=(p.PENK+p.ADORA2A if l=='D2' else p.TAC1+p.PDYN)>p.SLC17A7
            s=s[good.loc[s.index]]
        if check=='quality':
            s=s[np.exp(p.loc[s.index].depth)>=1000]
        if joint:
            a=A[l]=aa[aa.cell==l].set_index('BannerDonorID')
            assert np.array_equal(a.loc[s.index].n,p.loc[s.index].n) and np.array_equal(a.loc[s.index].RNA_UMI,p.loc[s.index].umi)
            assert (a.loc[s.index].RNA_check!='recovered').all()
        if check=='detect':
            s=s[p.loc[s.index,'DR'+l+'_c']>0]
            if joint:s=s[A[l].loc[s.index,'DR'+l+window]>0]
    s=s.loc[s.index.intersection(c[c.n>=n].index)]
    if check=='quality':s=s[np.exp(c.loc[s.index].depth)>=1000]
    c=c.loc[s.index]
    g=s['pdgroup' if mod=='PD' else 'dem'].values
    assert min(np.bincount(g))>=5
    x=np.stack(c['x'+str(k)]);vx=np.stack(c['v'+str(k)])
    vs=[s.age,s.sex,s.pmi,c.depth];cs=[c]
    names=[];y=[];v=[];raw=[]
    for l,pt in P.items():
        p=pt.loc[s.index];vs.append(p.depth);cs.append(p)
        name='DR'+l;names.append(l);y.append(p[name]);v.append(p[name+'_v']);raw.append(p[name+'_c'])
        if joint:
            a=A[l].loc[s.index]
            vs.extend([np.log(a.total/a.n),a.tss])
            name+=window;names.append(l+'_ATAC');y.append(a[name+'_log']);v.append(a[name+'_var']);raw.append(a[name])
    if check=='technical':
        for r in cs:vs.extend([r.atac,r.mt,np.log(r.n),r.rp])
    if check=='batch':
        for r in cs:vs.extend([r.rp,r.nBatch,r.atac])
    if check=='age_sex':vs=vs[:2]
    v=np.column_stack(v);y=np.column_stack(y);raw=np.column_stack(raw)
    if check=='rank':x=stats.rankdata(x,axis=0);y=stats.rankdata(y,axis=0)
    K=np.c_[np.ones(len(s)),z(np.column_stack(vs)),g-g.mean()]
    L=np.eye(len(names));cn=names.copy()
    def add(a,b):
        nonlocal L
        L=np.vstack((L,L[cn.index(a)]-L[cn.index(b)]));cn.append(a+'-minus-'+b)
    if pair:add('D2','D1')
    if joint:
        add('D2','D2_ATAC')
        if pair:
            add('D2_ATAC','D1_ATAC');add('D1','D1_ATAC')
            add('D2-minus-D2_ATAC','D1-minus-D1_ATAC')
    return dict(idx=s.index,K=K,g=g,x=x,y=y,vx=vx,vy=v,raw=raw,w=ws[k],L=L,cn=cn,names=names)
def fit(d,j=None,ME=False):
    if j is None:j=np.arange(len(d['g']))
    g=d['g'][j];u=basis(d['K'][j]);v=res(u,d['x'][j]);y=res(u,d['y'][j])
    b=d['w']/np.maximum(v.std(0),1.e-10);x=v@b
    bygroup=[g==0,g==1]
    R=np.stack([z(x[i])@z(y[i])/i.sum() for i in bygroup])
    a=dict(u=u,x=z(x),yy=z(y),g=g,r=R@d['L'].T)
    if ME:
        H=np.eye(len(g))-u@u.T
        vi=np.c_[np.einsum('i,nij,j->n',b,d['vx'][j],b),d['vy'][j]]
        reliab=np.stack([1-(H[i]**2).sum(0)@vi/np.maximum((np.c_[x[i],y[i]]**2).sum(0),1.e-10) for i in bygroup])
        # Empirical sampling variance is unidentified for an all-zero target.
        reliab[:,1:][np.stack([(d['raw'][j][i]==0).any(0) for i in bygroup])]=np.nan
        rr=R/np.sqrt(np.where(reliab[:,0:1]>0,reliab[:,0:1],np.nan)*np.where(reliab[:,1:]>0,reliab[:,1:],np.nan))
        rr[np.abs(rr)>1]=np.nan
        a.update(rel=reliab,adj=np.stack([np.sum(rr[:,l!=0]*l[l!=0],axis=1) for l in d['L']],axis=1))
    return a
def hc(A,y):
    inv=np.linalg.pinv(A)
    h=np.einsum('ij,ji->i',A,inv)
    b=inv@y
    e=(y-A@b)/np.maximum(1-h,1.e-8)[:,None]
    se=np.sqrt(np.sum((inv[-1,:,None]*e)**2,0));df=len(y)-np.linalg.matrix_rank(A)
    return b[-1],se,df,2*stats.t.sf(abs(b[-1]/se),df)
def effect(d,f):
    x,u,y,g=f['x'],f['u'],f['yy']@d['L'].T,f['g']
    return hc(np.c_[u,x,x*(g-g.mean())],y)
def evaluate(tag,mod,**kw):
    d=frame(mod,**kw);f=fit(d,ME=True)
    b,se,df,p=effect(d,f);w=stats.t.ppf(.975,df)*se
    pooled,sp,dfp,pp=hc(np.c_[f['u'],f['x']],f['yy']@d['L'].T)
    g=d['g'];r0,r1=f['r'];rows=[]
    for i,t in enumerate(d['cn']):
        row=dict(analysis=tag,moderator=mod,target=t,panel=['BICAN_only','original'][kw.get('k',0)],n0=(g==0).sum(),n1=g.sum(),r0=r0[i],r1=r1[i],diff=r1[i]-r0[i],pooled=pooled[i],pooled_p=pp[i],interaction=b[i],se=se[i],df=df,low=b[i]-w[i],high=b[i]+w[i],p_HC3=p[i])
        if kw.get('check')!='rank':
            row.update(me_r0=f['adj'][0,i],me_r1=f['adj'][1,i],me_diff=f['adj'][1,i]-f['adj'][0,i])
        rows.append(row)
    return rows
base={'main':{},'original':dict(k=1),'D1_D2':dict(pair=True),'MTG':dict(area='MTG'),'upper_proxy':dict(cname='Upper'),'incl_RORB':dict(cname='ExcRORB'),'n100':dict(n=100),'n500':dict(n=500),'paired_quality':dict(pair=True,n=100,check='quality'),'quality':dict(n=100,check='quality'),'MTG_quality':dict(area='MTG',n=100,check='quality'),'quality_original':dict(k=1,n=100,check='quality'),'upper_quality':dict(n=100,cname='Upper',check='quality')}
base.update({m:dict(check=m) for m in ['identity','no_recovered','noAD','noMCI','shortPMI','detect','technical','batch','rank','age_sex']})
base['noMCI_MTG']=dict(area='MTG',check='noMCI')
base.update(paired_original=dict(k=1,pair=True),MTG_original=dict(k=1,area='MTG'),paired_tech=dict(pair=True,check='technical'),paired_orig_tech=dict(pair=True,k=1,check='technical'))
joint={'joint':dict(joint=True),'joint_pair':dict(joint=True,pair=True),'joint_n100':dict(joint=True,n=100),'joint_detect':dict(joint=True,check='detect'),'joint_tech':dict(joint=True,check='technical'),'joint_TSS':dict(joint=True,window='_tss'),'joint_overlap':dict(joint=True,window='_overlap'),'joint_orig':dict(joint=True,k=1),'joint_MTG':dict(joint=True,area='MTG'),'joint_quality':dict(joint=True,check='quality',n=100),'joint_pair_quality':dict(joint=True,pair=True,check='quality',n=100)}
if __name__=='__main__':
    pool={**base,**(joint if Path('atac.csv').exists() else {})}
    tabs=pd.DataFrame([r for tag,kw in pool.items() for mod in ['PD','dem'] for r in evaluate(tag,mod,**kw)])
    tabs.to_csv(out/'primary.csv',index=False,float_format='%.9g')
    print(tabs.query('analysis in ["main","original","D1_D2","joint","quality","MTG"]').drop(columns=['panel','se','df','low','high']).round(3).to_string(index=False))
