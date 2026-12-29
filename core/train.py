"""BICAN screen and PC1 training, selected from transfer.py and axis31.py.
The archived outputs include a separate older panel. Only the BICAN branch is run here.
"""
from base import *
from inference import holm
def centered(x,h):return z(res(x,h))
def pairscore(x,y,h):return z(centered(x,h)+centered(y,h))
def pc(X):
 C=X.T@X/len(X);lam,V=np.linalg.eigh(C)
 w=V[:,-1]; w*=np.sign(w.sum())
 return w,lam[::-1]/lam.sum()
def dot(A,B):return (unit(A)*unit(B)).sum(0)
def scan(k):
 v=cohort(k);A,B,h=v['A'],v['B'],v['h'];sel=((A>0).mean(0)>=.8)&((B>0).mean(0)>=.8)&~g.isin(['DRD1','DRD2','DRD3','DRD4','DRD5'])
 A=unit(res(A[:,sel],h));B=unit(res(B[:,sel],h));U=unit(res(c(v['B'][:,gi['DRD2']],v['A'][:,gi['DRD1']]),h))
 a=B.T@U[:,0];b=A.T@U[:,1];r=dot(A,B);t=B.T@U[:,1];u=A.T@U[:,0];w=U[:,0]@U[:,1]
 cc=(r*w+t*u-a*(r*t+u*w)-b*(r*u+t*w)+.5*a*b*(r*r+t*t+u*u+w*w))/((1-a*a)*(1-b*b))
 Z=(np.arctanh(a)-np.arctanh(b))*np.sqrt((len(h)-h.shape[1]-2)/(2-2*cc))
 p=2*stats.norm.sf(abs(Z));return pd.DataFrame(dict(dataset=k,gene=g[sel],D2=a,D1=b,D1_to_D2=u,D2_to_D1=t,both_cells=r,delta=a-b,z=Z,p=p,q=bh(p),holm=holm(p)))
def ranking(T):
 q=T.pivot(index='gene',columns='dataset',values=['delta','p']).dropna()
 mx=q.p.max(1).where((q.delta>0).all(1),1.)
 return pd.DataFrame(dict(gene=q.index,pmax=mx.values,q=bh(mx))).sort_values(['pmax','gene'])

def run():
 ck=pd.concat([scan(k) for k in regions[:3]],ignore_index=True)
 ranked=ranking(ck)
 assert len(ranked)==15277
 out(ck,'regional_tests')
 out(ranked,'ranking')
 b=ranked.head(31).copy();ix=g.get_indexer(b.gene)
 v=cohort('CaH');B=pairscore(v['A'][:,ix],v['B'][:,ix],v['h']);vec,lam=pc(B)
 b['weight']=vec
 out(b,'BICAN_reselected')
 print('PC1 fraction',lam[0])
if __name__=='__main__':run()
