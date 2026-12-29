from pd_paired import *
import tarfile,shutil,os
url='https://api.data.igvf.org/search/?type=MatrixFile&lab.title=Ryan+Corces%2C+Gladstone+Institute+UCSF&field=accession&field=s3_uri&field=href&field=file_size&limit=all&format=json'
save(url,'allmatrix.json')
mp=pd.DataFrame(json.load(open('allmatrix.json'))['@graph'])
j=d[d.BrainRegion.isin(['CING','MTG','PUT'])].merge(mp,left_on='IGVF_RNA_ProcessedMatrixFileAccession',right_on='accession',validate='one_to_one')
assert len(j)==303
from pathlib import Path
for pn in ['raw','cells']:Path(pn).mkdir(exist_ok=True)
def rpath(r):return Path('raw')/(r.accession+'.tar.gz')
def done(r):return Path('cells')/(r.accession+'.npz')
def download(t):
 path=rpath(t)
 if done(t).exists() or (path.exists() and path.stat().st_size==t.file_size):return True
 temp=path.with_suffix('.tmp')
 uris=[t.s3_uri.replace('s3://','https://s3.us-west-2.amazonaws.com/'),t.s3_uri.replace('s3://igvf-public/','https://igvf-public.s3.us-west-2.amazonaws.com/'),'https://api.data.igvf.org'+t.href]
 for attempt in range(5):
  try:
   while shutil.disk_usage('.').free<5.5e9 or len(list(Path('raw').glob('*.tar.gz')))>65:time.sleep(1)
   with ur.urlopen(uris[attempt%3],timeout=100) as q,open(temp,'wb') as h:
    shutil.copyfileobj(q,h,length=1024**2);assert h.tell()==t.file_size
   os.replace(temp,path);print('ok',t.Index,t.file_size,round(time.time()-tic,1),flush=True);return True
  except Exception as e:
   print('failed',t.Index,attempt,str(e)[:85],flush=True);time.sleep(2)
 return False
if __name__=='__main__':
 tic=time.time()
 order=j.assign(prio=j.BrainRegion.map({'MTG':1,'CING':0,'PUT':0})).sort_values(['prio','BannerDonorID'])
 with cf.ThreadPoolExecutor(10) as pool:
  out=list(pool.map(download,order.itertuples()))
 print('fetched',sum(out))
