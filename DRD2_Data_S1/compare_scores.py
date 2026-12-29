"""Exploratory paired comparison of the correlations in Fig. 2F.
Run in any working directory. Input is the published plotting file of residuals.
"""
from pathlib import Path
import pandas as pd
import numpy as np
from scipy import stats
D=Path(__file__).resolve().parent/'data'
s=pd.read_csv(D/'SEA.csv')
# Intercept, age, sex, postmortem interval, pathology, cortical RIN, three depth measures.
rank=9
N=len(s)
assert N==40
n=N-rank+1    # effective n for correlations after adjustment
rr=s[['DRD2_D2','M02','score']].corr().to_numpy()
a,b,c=rr[0,1],rr[0,2],rr[1,2]
delta=a-b
det=np.linalg.det(rr)
t=delta*np.sqrt((n-1)*(1+c)/(2*(n-1)/(n-3)*det+((a+b)/2)**2*(1-c)**3))
p=2*stats.t.sf(abs(t),n-3)
# Zou interval for two overlapping correlations.
def ci(r):
    return np.tanh(np.arctanh(r)+np.array([-1.,1.])*stats.norm.ppf(.975)/np.sqrt(n-3))
rho=((c-.5*a*b)*(1-a*a-b*b-c*c)+c**3)/((1-a*a)*(1-b*b))
la,ua=ci(a)
lb,ub=ci(b)
def rad(l,r):return np.sqrt(l*l+r*r-2*rho*l*r)
lo=delta-rad(a-la,ub-b)
hi=delta+rad(ua-a,b-lb)
pc=(b-a*c)/np.sqrt((1-a*a)*(1-c*c))
pm=(a-b*c)/np.sqrt((1-b*b)*(1-c*c))
mt=pd.read_csv(D/'matched_sets.csv').r.to_numpy()
p0=(1+(mt>=b).sum())/(1+len(mt))
out=dict(n_donors=N,design_rank=rank,r_M02=a,r_31=b,r_between=c,delta_M02_minus_31=delta,lo95=lo,hi95=hi,Williams_t=t,df=n-3,P_two_sided=p,r_31_given_M02=pc,r_M02_given_31=pm,sets=len(mt),sets_ge_31=(mt>=b).sum(),P_matched_upper=p0)
old=pd.read_csv(D/'estimates.csv').query('area=="SEA"').set_index('predictor')
np.testing.assert_allclose([a,b,pc,pm],old.loc[['rest_M02','panel','panel_given_M02','M02_given_panel'],'r2'],atol=1e-8)
print(out)
pd.DataFrame([out]).to_csv(D/'score_comparison.csv',index=False,float_format='%.10g')
