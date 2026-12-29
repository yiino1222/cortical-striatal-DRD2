"""Group-stratified donor bootstrap for r, and donor jackknife for measurement error sensitivity."""
from model import *
from multiprocessing import Pool
def jk(vals,g):
    sums=0
    for i in [0,1]:
        t=vals[g==i]
        sums+=(len(t)-1)/len(t)*np.sum((t-t.mean(0))**2,axis=0)
    return np.sqrt(sums)
def infer(task):
    tag,mod,seed=task
    kw={**base,**joint}[tag]
    rng=np.random.default_rng(seed);B=int(os.environ.get('B','5000'))
    d=frame(mod,**kw);f=fit(d,ME=True)
    g=d['g'];a,b=[np.where(g==i)[0] for i in (0,1)]
    p=np.arange(len(g));sol=[fit(d,np.delete(p,i),True) for i in p]
    bf=np.stack([effect(d,t)[0] for t in sol])
    ar=np.stack([q['adj'] for q in sol]);pt=f['adj']
    aj=np.stack([q['r'] for q in sol])
    me_d=pt[1]-pt[0];mse=jk(ar[:,1]-ar[:,0],g)
    pa=2*stats.t.sf(abs(me_d/mse),min(len(a),len(b))-1)
    lim=stats.t.ppf(.975,min(len(a),len(b))-1)*mse
    jse=jk(aj[:,1]-aj[:,0],g)
    jp=2*stats.t.sf(abs((f['r'][1]-f['r'][0])/jse),min(len(a),len(b))-1)
    within_s=jk(ar,g);wp=2*stats.t.sf(abs(pt/within_s),np.array([len(a)-1,len(b)-1])[:,None])
    boot=np.empty((B,2,len(d['cn'])))
    for i in range(B):
        j=np.r_[rng.choice(a,len(a)),rng.choice(b,len(b))]
        boot[i]=fit(d,j)['r']
    lo,hi=np.quantile(boot[:,1]-boot[:,0],[.025,.975],axis=0)
    l,h=np.quantile(boot,[.025,.975],axis=0)
    rows=[]
    for i,t in enumerate(d['cn']):
        r=f['r'][:,i]
        q={'analysis':tag,'moderator':mod,'target':t,'n0':len(a),'n1':len(b),'r0':r[0],'r1':r[1],'delta':r[1]-r[0],'delta_lo':lo[i],'delta_hi':hi[i],'delta_p_jk':jp[i],
           'loo_beta_min':bf[:,i].min(),'loo_beta_max':bf[:,i].max(),'loo_delta_min':(aj[:,1,i]-aj[:,0,i]).min(),'loo_delta_max':(aj[:,1,i]-aj[:,0,i]).max(),
           'me_delta':me_d[i],'me_lo':me_d[i]-lim[i],'me_hi':me_d[i]+lim[i],'me_p_jk':pa[i],'me_valid_loo':np.isfinite(ar[:,1,i]-ar[:,0,i]).sum(),'boot':B}
        for u in [0,1]:
            q.update({f'r{u}_lo':l[u,i],f'r{u}_hi':h[u,i],f'me_r{u}':pt[u,i],f'me_r{u}_p_jk':wp[u,i],f'rel_s{u}':f['rel'][u,0]})
            if t in d['names']:q[f'rel_y{u}']=f['rel'][u,1+i]
        rows.append(q)
    print(tag,mod,flush=True)
    return rows
if __name__=='__main__':
    runs=['main','identity','original','D1_D2','MTG','quality','paired_quality','upper_proxy','joint','joint_n100','joint_detect','joint_pair','joint_quality','MTG_quality']
    tasks=[(k,m,49271+2*i+q) for i,k in enumerate(runs) for q,m in enumerate(['PD','dem'])]
    with Pool(4) as pool:conf=pd.DataFrame([r for rows in pool.map(infer,tasks,chunksize=1) for r in rows])
    conf.to_csv(out/'inference.csv',index=False,float_format='%.9g')
    allp=pd.read_csv(out/'primary.csv')
    sub=allp.query('(analysis=="main" and target=="D2") or (analysis=="D1_D2" and target=="D2-minus-D1") or (analysis=="joint" and target=="D2-minus-D2_ATAC")').copy()
    sub=sub.sort_values('p_HC3')
    assert len(sub)==6
    sub['p_holm_6']=np.minimum(1.,np.maximum.accumulate(np.arange(6,0,-1)*sub.p_HC3.values))
    sub.to_csv(out/'interaction_family.csv',index=False,float_format='%.9g')
