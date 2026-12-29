"""Tests for dependent correlations of covariate-residualized variables."""
import numpy as np
import pandas as pd
from scipy import stats
def holm(p):
    p=np.asarray(p);order=np.argsort(p)
    return np.minimum(1,np.maximum.accumulate(p[order]*np.arange(len(p),0,-1)))[np.argsort(order)]
def mat(x):
    S=x.T@x;v=np.sqrt(np.maximum(S.diagonal(),1e-50));return S/v[:,None]/v[None,:]
def dep(R,nres,pair1,pair2):
    """Dunn & Clark Fisher z and Zou CI, with residual df nres = people - rank(design)."""
    i,j=pair1;k,l=pair2
    a=R[i,j];b=R[k,l]
    r,t,u,v=R[i,k],R[i,l],R[j,k],R[j,l]
    cc=(r*v+t*u-a*(r*t+u*v)-b*(r*u+t*v)+.5*a*b*(r*r+t*t+u*u+v*v))/((1-a*a)*(1-b*b))
    assert -1.000001<=cc<=1.000001
    ss=1/np.sqrt(nres-2)
    Z=(np.arctanh(a)-np.arctanh(b))/(ss*np.sqrt(max(2-2*cc,1e-14)))
    def ci(x):return np.tanh(np.arctanh(x)+np.array([-1,1])*stats.norm.ppf(.975)*ss)
    la,ua=ci(a);lb,ub=ci(b)
    rad=lambda q,w:np.sqrt(max(0,q*q+w*w-2*cc*q*w))
    P=lambda x:2*stats.t.sf(abs(x)*np.sqrt((nres-1)/(1-x*x)),nres-1)
    return dict(r=a,p_r=P(a),lo_r=la,hi_r=ua,r_ref=b,p_ref=P(b),lo_ref=lb,hi_ref=ub,delta=a-b,lo=a-b-rad(a-la,ub-b),hi=a-b+rad(ua-a,b-lb),corr_fisher=cc,Z=Z,p=2*stats.norm.sf(abs(Z)))
def jack(y,h):
    # All leave-one-person-out partial correlations from the rank-one downdate, refitting nuisance regressions.
    fit=y-h@(h.T@y);a=fit.T@fit;den=1-(h*h).sum(1)
    assert den.min()>1e-6
    ss=a[None,:,:]-fit[:,:,None]*fit[:,None,:]/den[:,None,None]
    return corrs(ss)
def corrs(ss):
    v=np.sqrt(np.maximum(ss.diagonal(axis1=1,axis2=2),1e-30))
    return ss/(v[:,:,None]*v[:,None,:])
def boot(Y,h,rng,nboot):
    N=len(Y);r=h.shape[1];E=Y-h@(h.T@Y)
    # Resample people, including all variables/covariates for a donor together, then refit by SVD.
    for off in range(0,nboot,128):
        ix=rng.integers(N,size=(min(nboot-off,128),N))
        X=h[ix];U,s,V=np.linalg.svd(X,full_matrices=False);U*=((s>1e-8*s[:,0:1])[:,None,:])
        F=E[ix];F-=U@(U.transpose(0,2,1)@F)
        yield corrs(F.transpose(0,2,1)@F)
def analyze(Y,h,items,seed,nboot=0):
    N,r=h.shape;S=mat(Y-h@(h.T@Y));jk=jack(Y,h)
    bt=np.concatenate(list(boot(Y,h,np.random.default_rng(seed),nboot))) if nboot else None
    rows=[]
    for label,(i,j),(k,l) in items:
        a=dep(S,N-r,(i,j),(k,l));js=jk[:,i,j]-jk[:,k,l]
        se=js.std()*np.sqrt(N-1)
        a.update(n=N,df=N-r-1,contrast=label,loo_min=js.min(),loo_max=js.max(),jack_se=se,p_jack=2*stats.t.sf(abs(a['delta'])/se,N-r-1))
        if bt is not None:
            bs=bt[:,i,j]-bt[:,k,l];ok=np.isfinite(bs)
            bd=np.abs(bt[:,i,j])-np.abs(bt[:,k,l])
            a.update(delta_abs=abs(a['r'])-abs(a['r_ref']),abs_boot_lo=np.quantile(bd[ok],.025),abs_boot_hi=np.quantile(bd[ok],.975))
            a.update(boot_n=ok.sum(),boot_lo=np.quantile(bs[ok],.025),boot_hi=np.quantile(bs[ok],.975))
        rows.append(a)
    return rows
