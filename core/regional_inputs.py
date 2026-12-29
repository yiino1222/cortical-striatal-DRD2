"""Build local cortical inputs from four supplied SEA-AD h5ad files."""
from pathlib import Path
import sys,pandas as pd,numpy as np,h5py
S=Path.cwd();D=S/'out';cache=Path(sys.argv[1])
U='https://sea-ad-single-cell-profiling.s3.us-west-2.amazonaws.com/Multiregion_2026/pseudobulk_objects/SEAAD_{}_HIP_MEC_LEC_ITG_MTG_FI_STG_DFC_AnG_V1C_RNAseq_final-nuclei_pseudobulked.2026-06-22.h5ad'
def column(x):
 if isinstance(x,h5py.Group):
    lab=x['codes'][:];assert min(lab)>=0
    return x['categories'][:].astype(str)[lab]
 return x.asstr()[:] if x.dtype.kind in ['O','S'] else x[:]
raw=np.load(S/'data/SEA.npz');genes=pd.Index(raw['genes'])
m=pd.read_csv(D/'membership.csv',keep_default_na=False).query("module=='M02'")
assert len(m)==2414
keep=pd.read_csv(D/'BICAN_reselected.csv').gene.tolist()
rows=[]
for cl in ['L23-IT','L4-IT','L5-IT','L6-IT']:
 ff=cache/(cl+'.h5ad')
 if not ff.is_file():raise FileNotFoundError('Obtain '+U.format(cl)+' and store as '+str(ff))
 with h5py.File(ff) as f:
    assert np.array_equal(f['var/index'].asstr()[:],genes)
    info=pd.DataFrame({k:column(f['obs/'+k]) for k in ['Brain Region','Donor ID','RIN','Number of nuclei']})
    idx=info.groupby(['Brain Region','Donor ID'],sort=True).ngroup().to_numpy()
    labs=info.groupby(['Brain Region','Donor ID'],sort=True).agg(n=('Number of nuclei','sum'),rin=('RIN','mean')).reset_index()
    assert (labs['Donor ID'].to_numpy()[idx]==info['Donor ID']).all()
    counts=np.zeros((len(labs),len(genes)),np.int64)
    for i in range(0,len(info),256):
        x=f['X'][i:i+256,:]
        y=x.astype('int64');assert (x>=0).all() and (x==y).all()
        for k,j in enumerate(idx[i:i+256]):counts[j]+=y[k]
 if cl=='L23-IT':
    dfc=labs[labs['Brain Region']=='DFC']
    map0={counts[j].tobytes():j for j in dfc.index}
    match=[map0[v.tobytes()] for v in raw['pfc'].astype(np.int64)]
    assert len(set(match))==40 and np.array_equal(raw['pfc'],counts[match])
    cross=dict(zip(labs.loc[match,'Donor ID'],raw['donors']))
 labs['donor']=labs['Donor ID'].map(cross)
 q=labs.loc[labs.donor.notna() & labs['Brain Region'].ne('HIP'),['Brain Region','donor','n','rin']].copy().rename(columns={'Brain Region':'region'})
 val=counts[q.index]
 q['umi']=val.sum(1);q['xdepth']=np.log(q.umi/q.n);q['cell']=cl
 X=np.log2(1+1e6*val/q.umi.to_numpy()[:,None])
 for name,pan in [('restM02',keep)]:
    b=m[~m.gene.isin(pan)]
    ix=genes.get_indexer(b.gene);assert min(ix)>=0
    q[name]=X[:,ix]@(1/(len(m)*b.resid_sd.to_numpy()))
 q[keep]=X[:,genes.get_indexer(keep)]
 rows.append(q)
t=pd.concat(rows,ignore_index=True)
assert not t.duplicated(['region','donor','cell']).any()
print(t[t.n>=20].groupby(['region','cell']).size().unstack())
t.to_csv(D/'inputs.csv.gz',index=False,float_format='%.15g')
