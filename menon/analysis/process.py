"""Extract selected genes from 10X Matrix Market in one sequential pass, check barcodes."""
from grab import *
import gzip,io,ctypes as ct,numpy as np,traceback,subprocess
if not Path('libcounts.so').exists():subprocess.run('g++ -O3 -shared -fPIC select.cpp -o libcounts.so'.split(),check=True)
func=ct.CDLL('./libcounts.so').consume
func.restype=ct.c_longlong
func.argtypes=[ct.c_char_p,ct.c_longlong,ct.c_void_p,ct.c_int,ct.c_int,ct.c_int,ct.c_void_p]
genes=sorted(set(list(pd.read_csv('BICAN_only.csv').gene)+list(pd.read_csv('weights.csv').gene)+
  'DRD1 DRD2 DRD3 ADORA2A PENK TAC1 PDYN PPP1R1B FOXP1 GAD1 GAD2 SLC17A7 SATB2 CUX1 CUX2 LINC00507 FREM3 LTK GLP2R PCP4 RORB FEZF2 BCL11B TLE4 FOXP2 CARTPT CBLN2 LAMP5 CNR1 GPR149 GPR6 CHRM1 CHRM4 OPRM1 CALB1 OPRD1'.split()))
def ref_genes():
    f=Path('feature_order.txt')
    if f.exists():return f.read_text().splitlines()
    ref=next(Path('raw').glob('*.tar.gz'))
    with tarfile.open(ref) as arc:
        v=next(k for k in arc.getmembers() if k.name.endswith('features.tsv.gz'))
        names=gzip.decompress(arc.extractfile(v).read()).decode().splitlines()
    f.write_text('\n'.join(names)+'\n')
    return names
def readmtx(src,indices):
    line=src.readline()
    assert b'matrix coordinate integer' in line
    dims=src.readline()
    while dims.startswith(b'%'):dims=src.readline()
    a,b,nnz=map(int,dims.split())
    assert a==len(indices)
    x=np.zeros((b,len(genes)+2),np.int32)
    n=0;tail=b''
    while True:
        block=src.read(2**21)
        if not block:break
        block=tail+block
        stop=block.rfind(b'\n')+1
        tail=block[stop:]
        v=func(block,stop,indices.ctypes.data,a,b,x.shape[1],x.ctypes.data)
        assert v>=0
        n+=v
    if tail:n+=func(tail,len(tail),indices.ctypes.data,a,b,x.shape[1],x.ctypes.data)
    assert n==nnz
    return x
def getmat(path,names):
    index=pd.Index(genes).get_indexer(names).astype(np.int32)
    xx=None
    with gzip.open(path,'rb') as z,tarfile.open(fileobj=z,mode='r|',bufsize=2**20) as h:
        for k in h:
            if not k.isfile():continue
            src=h.extractfile(k)
            if k.name.endswith('counts.mtx'):xx=readmtx(src,index)
            if k.name.endswith('barcodes.tsv.gz'):
                try:v=gzip.decompress(src.read()).decode().splitlines()
                except UnicodeDecodeError:v=None
            if k.name.endswith('features.tsv.gz'):cols=gzip.decompress(src.read()).decode().splitlines()
    if cols!=names:
        assert len(cols)==len(names)
        return getmat(path,cols)
    assert xx is not None and (v is None or len(xx)==len(v))
    return xx,v
def one(t):
    path=rpath(t)
    a='anno/'+t.IGVF_CellMetadataAccession+'.tsv.gz'
    y=pd.read_csv(a,sep='\t')
    y=y[y.in_GEX].set_index('cell_barcode')
    x,v=getmat(path,ref_genes())
    recovered=v is None
    if recovered:
        pairs=['nCount_RNA','nFeature_RNA']
        assert sorted(map(tuple,x[:,:2]))==sorted(map(tuple,y[pairs].values))
        xx=pd.DataFrame(x[:,:2],columns=pairs)
        take=~xx.duplicated(keep=False)
        order=pd.MultiIndex.from_frame(xx.loc[take])
        y=y.loc[~y.duplicated(pairs,keep=False)].set_index(pairs).loc[order].reset_index()
        print('recovered only unambiguous',t.Index,take.sum(),len(take))
        x=x[take]
    else:
        assert len(y)==len(v) and y.index.is_unique and len(set(v))==len(v)
        y=y.loc[v]
    assert (y.BrainRegion==t.BrainRegion).all() and (y.DonorID==t.BannerDonorID).all()
    b1=(x[:,0]==y.nCount_RNA.to_numpy()).mean()
    b2=(x[:,1]==y.nFeature_RNA.to_numpy()).mean()
    cc=np.corrcoef(x[:,0],y.nCount_RNA)[0,1]
    print('QC',t.Index,t.BrainRegion,len(x),round(b1,4),round(b2,4),round(cc,5),round(np.median(x[:,0]/y.nCount_RNA.to_numpy()),4),flush=True)
    assert b1==b2==1.
    k=y.cell_name.isin(['DRD2-MSNs','DRD1-MSNs','DRD1-DRD2-MSNs'] if t.BrainRegion=='PUT' else ['Excitatory','RORB-Neuron']).to_numpy()
    out=done(t)
    with open(str(out)+'.tmp','wb') as h:
        np.savez_compressed(h,x=x[k],genes=np.array(genes),label=y.cell_name.to_numpy()[k].astype(str),atac=y.in_ATAC.to_numpy()[k].astype(bool),batch=y.batch.to_numpy()[k].astype(str),mt=y.mitoRatio_RNA.to_numpy()[k].astype(float),recovered=recovered,qc=np.array([b1,b2,cc]))
    os.replace(str(out)+'.tmp',out)
    path.unlink()
def worker(t):
    try:one(t);return True
    except Exception:
        print('error sample',t.Index,traceback.format_exc()[-500:],flush=True);return False
if __name__=='__main__':
    import multiprocessing as mp0
    names=ref_genes()
    print('missing',set(genes)-set(names),flush=True)
    from types import SimpleNamespace
    queue=[SimpleNamespace(**row._asdict()) for row in j.itertuples()];failed=[];start=time.time()
    with mp0.get_context('fork').Pool(4) as pool:
        while len(queue):
            ready=[t for t in queue if rpath(t).exists() and not done(t).exists()][:8]
            queue=[t for t in queue if t not in ready and not done(t).exists()]
            if ready:
                ok=pool.map(worker,ready)
                failed.extend(t.Index for t,z in zip(ready,ok) if not z)
                if len(failed)>5:break
            elif queue:
                if 'fetched' in Path('grab.log').read_text() or time.time()-start>3600:break
                time.sleep(1)
    print('remaining',len(queue),'failed',failed)
