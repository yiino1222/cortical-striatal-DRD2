"""Score the full cortical module, retained genes, and overlapping subset separately.
Run with the two inputs identified in README.md. No donor-level export."""
import sys
from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import t,norm
root=Path(__file__).resolve().parent
s=np.load(sys.argv[1]); D=Path(sys.argv[2])
x=pd.read_csv(D/'CTX_membership.csv')
def z(a):return (a-a.mean(0))/a.std(0)
H=np.linalg.qr(np.c_[np.ones(40),z(s['B'])])[0]
def U(y):
    r=y-H@(H.T@y)
    return r/np.linalg.norm(r,axis=0)
genes=pd.Index(s['genes'])
def log(t,gn):
    a=s[t]
    return np.log2(1+1e6*a[:,genes.get_indexer(gn)].astype(float)/a.sum(1)[:,None])
Y=U(np.column_stack([log('d2',['DRD2']),log('d1',['DRD1'])]))
def score(df):return U(log('pfc',df.gene)@(1/df.resid_sd.to_numpy()))
out=[]
for lab,mb in [('full_M02',x),('overlap_only',x[x.shared]),('CTX_only',x[~x.shared])]:
    y=score(mb);a,b=y@Y
    c=Y[:,0]@Y[:,1];d=((c-a*b/2)*(1-a*a-b*b-c*c)+c**3)/((1-a*a)*(1-b*b))
    tstat=(np.arctanh(a)-np.arctanh(b))*np.sqrt(29/(2-2*d))
    P=lambda r:2*t.sf(abs(r)*np.sqrt(30/(1-r*r)),30)
    out.append(dict(score=lab,n_genes=len(mb),r2=a,r1=b,p2=P(a),p1=P(b),delta=a-b,p_delta=2*norm.sf(abs(tstat)),r_with_full=y@score(x)))
np.testing.assert_allclose([out[-1]['r2'],out[-1]['r1']],[.6759676682,.0998374227],atol=1e-8)
pd.DataFrame(out).to_csv(root/'module_membership_check.csv',index=False,float_format='%.12g')
print(pd.DataFrame(out))
