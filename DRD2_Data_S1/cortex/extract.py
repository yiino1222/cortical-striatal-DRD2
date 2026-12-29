"""No striatal values, previous scores or SEA-AD expression enter module discovery."""
from base import *
import networkx as nx
def extract(X,k=25,seed=2714,show=False):
 a=unit(z(np.clip(z(X),-3,3))).astype('f4');n=a.shape[1]
 G=nx.Graph();G.add_nodes_from(range(n))
 for i in range(0,n,256):
    b=a[:,i:i+256].T@a;b[np.arange(len(b)),np.arange(i,i+len(b))]=-2
    js=np.argpartition(-b,k,axis=1)[:,:k]
    for u,v in enumerate(js):
        for j in sorted(v[b[u,v]>=.3]):G.add_edge(i+u,int(j),weight=float(b[u,j])**4)
 if show:print('genes, edges',n,G.number_of_edges(),flush=True)
 groups=nx.community.louvain_communities(G,weight='weight',resolution=1,seed=seed)
 return sorted([np.array(sorted(t)) for t in groups if len(t)>=40],key=lambda v:(-len(v),v[0]))
def discovery():
 h=H(dem(meta.loc[P.index]),tech(P))
 mask=((CP>=1).mean(0)>=.8)&(~g.isin(['DRD1','DRD2','DRD3','DRD4','DRD5','XIST','RPS4Y1','DDX3Y','KDM5D','UTY','EIF1AY','ZFY']))
 U=res(CP[:,mask],h)
 return mask,U
if __name__=='__main__':
 mask,U=discovery();cls=extract(U,show=True)
 bg=pd.DataFrame(dict(gene=g[mask],span=gen.loc[g[mask],'span'].values,mean=CP[:,mask].mean(0),resid_sd=U.std(0),detection=(CP[:,mask]>0).mean(0),module='unassigned',kME=np.nan))
 for i,ix in enumerate(cls):
    lab=f'M{i+1:02d}';t=z(U[:,ix]);score=t.mean(1)
    kme=unit(t).T@unit(score)
    bg.loc[ix,'module']=lab;bg.loc[ix,'kME']=kme
    print(lab,len(ix),round(np.median(kme),2),round(np.median(bg.span[ix])),','.join(g[mask][ix[np.argsort(-kme)[:12]]]),flush=True)
 out(bg,'membership')
