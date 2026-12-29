"""Exploratory within-PD paired control analyses after observing the case-control results."""
from inference import *
def paired(a,b):
    # Same donors, same covariates, one technical depth per cortex.
    ii=a['idx'].intersection(b['idx'])
    def align(d,e):
        w=d['idx'].get_indexer(ii);u=e['idx'].get_indexer(ii)
        K=np.c_[d['K'][w],z(e['K'][u,4])]
        return {**d,'idx':ii,'K':K,**{name:d[name][w] for name in ('x','y','vy','vx','raw','g')}}
    l,r=align(a,b),align(b,a)
    assert np.allclose(l['y'],r['y']) and np.all(l['g']==r['g'])
    assert np.allclose(basis(l['K'])@basis(l['K']).T,basis(r['K'])@basis(r['K']).T)
    return l,r
def calc(d,j=None,me=True):
    a=fit(d,j);x=a['x'];yy=a['yy'];q=d['L'];g=a['g']
    tmp=x@yy/len(x);r=tmp@q.T
    if me:
        if j is None:j=np.arange(len(x))
        u=a['u'];v=res(u,d['x'][j]);w=d['w']/v.std(0)
        H=1-(u*u).sum(1)
        rel=1-H@np.c_[np.einsum('i,nij,j->n',w,d['vx'][j],w),d['vy'][j]]/(np.c_[v@w,res(u,d['y'][j])]**2).sum(0)
        assert min(rel)>0 and d['raw'][j].min()>0
        adj=(tmp/np.sqrt(rel[0]*rel[1:]))@q.T
    else:adj=np.zeros_like(r)
    return np.r_[r,adj]
def single(label,area,d,B,rng):
    g=d['g'];j=np.arange(len(g));a=fit(d)
    r=calc(d); loo=np.stack([calc(d,np.delete(j,i)) for i in j])
    assert np.allclose(r[:3],hc(np.c_[a['u'],a['x']],a['yy']@d['L'].T)[0])
    _,_,df,p=hc(np.c_[a['u'],a['x']],a['yy']@d['L'].T)
    sd=jk(loo,g);pv=2*stats.t.sf(abs(r/sd),df)
    t=stats.t.ppf(.975,df)
    l=r-t*sd;h=r+t*sd
    lo=hi=np.repeat(np.nan,3)
    if B:
        x,y=j[g==0],j[g==1]
        tal=np.stack([calc(d,np.r_[rng.choice(x,len(x)),rng.choice(y,len(y))],False)[:3] for z0 in range(B)])
        lo,hi=np.quantile(tal,[.025,.975],axis=0)
    rows=[]
    for i,name in enumerate(d['cn']):
        rows.append(dict(analysis=label,area=area,n=len(j),target=name,r=r[i],lo_boot=lo[i],hi_boot=hi[i],p_HC3=p[i],p_jk=pv[i],loo_min=loo[:,i].min(),loo_max=loo[:,i].max(),me_r=r[i+3],me_lo=l[i+3],me_hi=h[i+3],me_p_jk=pv[i+3],B=B))
    return rows,r,loo
if __name__=='__main__':
    rng=np.random.default_rng(302803)
    L=[];C=[]
    specs=dict(basic={},matched={},quality=dict(check='quality',n=100),original=dict(k=1),technical=dict(check='technical'),orig_technical=dict(k=1,check='technical'),batch=dict(check='batch'),noAD=dict(check='noAD'),excRORB=dict(cname='ExcRORB'),no_recovered=dict(check='no_recovered'),upper=dict(cname='Upper'),n500=dict(n=500))
    for label,args in specs.items():
        ds=[frame('dem',pair=True,area=ar,**args) for ar in ('CING','MTG')]
        if label=='matched':ds=paired(*ds)
        rr=[];ll=[]
        for d,area in zip(ds,['CING','MTG']):
            rows,r,loo=single(label,area,d,int(os.environ.get('B','5000')) if label in ['basic','matched','quality'] else 0,rng)
            L.extend(rows);rr.append(r);ll.append(loo)
        if label=='matched':
            delta=rr[1]-rr[0];df=len(d['g'])-np.linalg.matrix_rank(d['K'])-1
            se=jk(ll[1]-ll[0],d['g']);p=2*stats.t.sf(abs(delta/se),df);err=stats.t.ppf(.975,df)*se
            for i,name in enumerate(d['cn']):C.append(dict(target=name,n=len(d['g']),MTG_minus_CING=delta[i],low=delta[i]-err[i],high=delta[i]+err[i],p_jk=p[i],me_delta=delta[i+3],me_p_jk=p[i+3]))
    F=pd.DataFrame(L)
    for key in ['p_HC3','me_p_jk']:
        a=F.query('analysis=="basic" and target=="D2-minus-D1"').sort_values(key)
        F.loc[a.index,key+'_holm2']=np.minimum(1,np.maximum.accumulate(a[key].values*np.array([2.,1.])))
    F.to_csv(out/'within_PD.csv',index=False,float_format='%.9g');pd.DataFrame(C).to_csv(out/'cortical_pair.csv',index=False,float_format='%.9g')
