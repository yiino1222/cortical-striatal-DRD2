"""Rebuild aggregate counts from public study metadata. No expression matrix is needed.
Run python pd_paired.py in an empty working directory with pandas and openpyxl.
Input downloads are ~230 MB. Output is an aggregate summary without donor identifiers.
"""
import urllib.request as ur
import concurrent.futures as cf
import pathlib,json,pandas as pd,openpyxl as xl,time
base='https://pmc-oa-opendata.s3.us-east-1.amazonaws.com/PMC13001318.1/media-2.xlsx'
meta='https://api.data.igvf.org/search/?type=TabularFile&lab.title=Ryan+Corces%2C+Gladstone+Institute+UCSF&field=accession&field=s3_uri&field=href&field=file_size&limit=all&format=json'
def save(url,fname):
    f=pathlib.Path(fname)
    if not f.is_file():
        with ur.urlopen(url,timeout=60) as response: f.write_bytes(response.read())
save(base,'media-2.xlsx')
save(meta,'alltab2.json')
wb=xl.load_workbook('media-2.xlsx',read_only=True)
def get0(k):
 rows=list(wb.worksheets[k].values)
 for j,r in enumerate(rows):
  if sum(a is not None for a in r)>=10:break
 return pd.DataFrame(rows[j+1:],columns=rows[j])
s=get0(0);d=get0(10)
f=pd.DataFrame(json.load(open('alltab2.json'))['@graph']).set_index('accession')
p=d[d.BrainRegion.isin(['PUT','CING','MTG'])].merge(s[['BannerID','PD']],left_on='BannerDonorID',right_on='BannerID',validate='many_to_one').merge(f,left_on='IGVF_CellMetadataAccession',right_index=True,validate='one_to_one')
pathlib.Path('anno').mkdir(exist_ok=True)
def proc(q):
 a=q.IGVF_CellMetadataAccession;local=pathlib.Path('anno')/(a+'.tsv.gz')
 for t in range(3):
  try:
   if not local.exists():
    assert q.file_size<3000000
    url=q.s3_uri.replace('s3://','https://s3.us-west-2.amazonaws.com/') if t==0 else q.s3_uri.replace('s3://igvf-public/','https://igvf-public.s3.us-west-2.amazonaws.com/') if t==1 else 'https://api.data.igvf.org'+q.href
    with ur.urlopen(url,timeout=15) as req:x=req.read(3000000)
    assert len(x)==q.file_size
    local.write_bytes(x)
   y=pd.read_csv(local,sep='\t',usecols=['cell_name','DonorID','BrainRegion','in_GEX','in_ATAC','nCount_RNA'])
   assert (y.DonorID==q.BannerDonorID).all() and (y.BrainRegion==q.BrainRegion).all()
   y=y[y.in_GEX==True]
   stats=y.cell_name.value_counts().to_dict()
   k=y[(y.cell_name=='DRD2-MSNs') if q.BrainRegion=='PUT' else (y.cell_name=='Excitatory')]
   return dict(idx=q.Index,dx=q.PD,reg=q.BrainRegion,n=len(y),target=len(k),both=k.in_ATAC.sum(),reads=k.nCount_RNA.sum(),**stats)
  except Exception as e:
   if t==2: print(a,repr(e)[:85],flush=True)
   time.sleep(.1)

def summarize(z):
 x=p.loc[z.idx,['BannerDonorID','PD','BrainRegion']].copy().reset_index(drop=True)
 assert (x.PD.values==z.dx.values).all() and (x.BrainRegion.values==z.reg.values).all()
 x['nuclei']=z.target.values
 x['multiome']=z.both.values
 x['D1']=z['DRD1-MSNs'].values
 x=x.merge(s[['BannerID','dementia_yn','AD']],left_on='BannerDonorID',right_on='BannerID',validate='many_to_one')
 keys=['BannerDonorID','PD','dementia_yn','AD']
 d1=x.pivot(index=keys,columns='BrainRegion',values='D1')
 rows=[]
 for mode in ['nuclei','multiome']:
  t=x.pivot(index=keys,columns='BrainRegion',values=mode)
  assert t.shape==(101,3) and not t.isna().any().any()
  for cortex in ['CING','MTG','CING+MTG']:
   for cut in [1,20,50,100,200,500]:
    ids=t[['PUT']+cortex.split('+')].ge(cut).all(1)
    y=t[ids].reset_index()
    pd_group=y[y.PD=='yes']
    rows.append(dict(assay='RNA' if mode=='nuclei' else 'RNA+ATAC',cortex=cortex,min_nuclei_each=cut,PD=len(pd_group),control=sum(y.PD=='no'),PD_no_dementia=sum(pd_group.dementia_yn==0),PD_dementia=sum(pd_group.dementia_yn==1),PD_AD_comorbidity=sum(pd_group.AD=='yes'),PD_also_RNA_D1=sum((ids&(d1.PUT>=cut))&(t.index.get_level_values('PD')=='yes')),control_also_RNA_D1=sum((ids&(d1.PUT>=cut))&(t.index.get_level_values('PD')=='no'))))
 df=pd.DataFrame(rows)
 df.to_csv('pd_paired.csv',index=False)
 print(df[(df.assay=='RNA')&df.min_nuclei_each.isin([1,20,100])].to_string(index=False))
 print(x.groupby('BrainRegion').nuclei.agg(['sum','median','min','max']))
if __name__=='__main__':
 assert len(p)==303 and len(set(s.BannerID)&set(d.BannerDonorID))==101
 with cf.ThreadPoolExecutor(12) as th:
  out=[x for x in th.map(proc,list(p.itertuples())) if x]
 assert len(out)==303, 'Rerun to fetch missing metadata'
 summarize(pd.DataFrame(out).fillna(0))
