"""PD-only exploratory composition sensitivity for cortex–putamen associations.

Run python reviewPD/cell_composition.py alongside the existing analysis/ tree
after building the local caches as described in the parent README. No downloads.
This is an aggregate-only export. Uses author labels in RNA-positive nuclei.
"""
from pathlib import Path
import os, sys
from concurrent.futures import ThreadPoolExecutor
for v in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[v]='1'
here=Path(__file__).resolve().parent
src=here.parent/'analysis'
os.chdir(src)
for name in ('media-2.xlsx','alltab2.json','work/donor.csv','work/pb.pkl','results/within_PD.csv'):
    assert Path(name).exists(), 'First rebuild the PD analysis cache.'
sys.path.insert(0,str(src))
from pd_paired import p
from withinPD import frame,group,fit,calc,single,jk,stats,np,pd,z,basis

CORTEX=['Excitatory','RORB-Neuron','VIP','PVALB','SST','LAMP5','Chandelier']
PUT=['DRD1-MSNs','DRD2-MSNs','DRD1-DRD2-MSNs','GABA-Put']
NONNEURONAL=['Oligo','Astrocyte','Microglia','OPC','PV-Macrophage',
    'Capillary','PV-Fibroblast','SMC','T-cell','Pericyte','Ependymal','Fibroblast']

def count(t):
    path=Path('anno')/(t.IGVF_CellMetadataAccession+'.tsv.gz')
    d=pd.read_csv(path,sep='\t',usecols=['cell_name','DonorID','BrainRegion','in_GEX'])
    assert d.DonorID.eq(t.BannerDonorID).all() and d.BrainRegion.eq(t.BrainRegion).all()
    labels=d.loc[d.in_GEX.eq(True),'cell_name']
    neurons=CORTEX if t.BrainRegion!='PUT' else PUT
    assert len(labels) and labels.isin(neurons+NONNEURONAL).all()
    return dict(donor=t.BannerDonorID,region=t.BrainRegion,total=len(labels),
        neurons=labels.isin(neurons).sum(),**labels.value_counts().to_dict())

def summarize(label,d):
    # Reuse former PD-only model, donor jackknife by dementia stratum, and
    # delta-method correction of within-donor nucleus sampling error.
    rows,est,loo=single(label['model'],label['area'],d,0,None)
    g=d['g'];N=len(g);K=d['K'];k=basis(K).shape[1];df=N-k-1
    S=jk(loo,g);crit=stats.t.ppf(.975,df)
    assert np.all(np.abs(est[[0,1,3,4]])<=1)
    assert np.all(np.abs(loo[:,[0,1,3,4]])<=1)
    assert np.allclose(est[[2,5]],est[[0,3]]-est[[1,4]])
    for i,row in enumerate(rows):
        yield dict(**label,n=N,nuisance_rank=k,model_rank=k+1,resid_df=df,
            target=row['target'],r=row['r'],lo=row['r']-crit*S[i],hi=row['r']+crit*S[i],
            p_jk=row['p_jk'],p_HC3=row['p_HC3'],me_r=row['me_r'],
            me_lo=row['me_lo'],me_hi=row['me_hi'],me_p_jk=row['me_p_jk'],
            me_loo_min=loo[:,i+3].min(),me_loo_max=loo[:,i+3].max())

def main():
    assert len(p)==303
    with ThreadPoolExecutor(5) as pool:
        t=pd.DataFrame(pool.map(count,p.itertuples())).fillna(0)
    assert t.groupby('region').donor.nunique().eq(101).all()
    t['fraction']=t.neurons/t.total
    q=t.pivot(index='donor',columns='region',values='fraction')
    r=t[t.region=='PUT'].set_index('donor')
    for key in ['D1','D2']:
        u=group('PUT',key)
        counts=r['DR'+key+'-MSNs']
        assert set(u.index)==set(r[counts>0].index)
        assert np.array_equal(u.n,counts.loc[u.index])
    for area in ['CING','MTG']:
        u=group(area,'Exc')
        assert np.array_equal(u.n,t[t.region==area].set_index('donor').loc[u.index,'Excitatory'])
    a=t.drop(columns=['donor','fraction']).groupby('region').sum().astype(int).T
    a.to_csv(here/'annotation_counts.csv')
    data=[];checks=[]
    for area in ['CING','MTG']:
        for ki,panel in enumerate(['BICAN_only','original']):
            d0=frame('dem',area=area,pair=True,k=ki,check='base')
            d1=frame('dem',area=area,pair=True,k=ki,check='technical')
            ix=d0['idx'];assert ix.equals(d1['idx'])
            frac=q.loc[ix,[area,'PUT']].to_numpy()
            lr=np.log(r.loc[ix,'DRD1-MSNs']/r.loc[ix,'DRD2-MSNs']).to_numpy()
            b=d0['K'];a=d1['K'];combined=z(np.column_stack([lr,frac]))
            assert np.isfinite(combined).all()
            # Technical adjustment includes log D1 and log D2 counts, whose
            # linear combination already spans log D1/D2.
            full=np.c_[a,combined[:,1:]]
            full_all=np.c_[a,combined]
            assert np.allclose(basis(full)@basis(full).T,basis(full_all)@basis(full_all).T)
            for name,X in [('base',b),('base_ratio',np.c_[b,combined[:,0]]),
                           ('base_fractions',np.c_[b,combined[:,1:]]),
                           ('base_all',np.c_[b,combined]),('technical',a),
                           ('technical_all',full)]:
                label=dict(panel=panel,area=area,model=name)
                data.extend(summarize(label,{**d0,'K':X}))
    F=pd.DataFrame(data)
    old=pd.read_csv('results/within_PD.csv')
    for (pan,tag),oldtag in {('BICAN_only','base'):'basic',('BICAN_only','technical'):'technical',
                              ('original','base'):'original',('original','technical'):'orig_technical'}.items():
        S=F[(F.model==tag)&(F.panel==pan)].merge(old[old.analysis==oldtag],on=['area','target','n'],validate='1:1')
        assert len(S)==6
        for m in ['r','p_jk','p_HC3','me_r','me_lo','me_hi','me_p_jk']:
            np.testing.assert_allclose(S[m+'_x'],S[m+'_y'],rtol=2e-7,atol=1e-8)
    for (pan,tag),sub in F[F.target=='D2-minus-D1'].groupby(['panel','model']):
        sub=sub.sort_values('me_p_jk');assert len(sub)==2
        F.loc[sub.index,'me_p_holm2']=np.minimum(1,np.maximum.accumulate(sub.me_p_jk.values*[2,1]))
    F.to_csv(here/'PD_composition.csv',index=False,float_format='%.10g')
    print(F.query("target=='D2-minus-D1'").drop(columns=['target','lo','hi','p_jk','me_loo_min','me_loo_max']).round(4).to_string(index=False))
if __name__=='__main__':main()
