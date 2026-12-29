"""Green caudate. Use only the 31 BICAN-reselected genes.
Run python green_halves.py /path/to/unpacked/Striatum31_analysis
The distributed split counts lack three STR genes. Never index missing entries as -1.
The full STR vs half outcome check shares nuclei between the score and outcome.
"""
import sys,os
from pathlib import Path
dest=Path(__file__).resolve().parent
root=Path(sys.argv[1]).resolve()
os.chdir(root)
sys.path.insert(0,str(root))
sys.dont_write_bytecode=True
from scipy.stats import t as student_t
from transfer import DATA, GX, Atrack, test, pg, g, c, mat, res, norm, Gcounts, centered, did, boot, np, pd, I
panel=pd.read_csv('out/BICAN_reselected.csv')
assert len(panel)==panel.gene.nunique()==31
weights=panel.weight.to_numpy()
h=DATA('Green')['h']
assert len(h)==127
full=np.load(I/'green_wide.npz')
fullix=g.get_indexer(panel.gene)
splitix=pg.get_indexer(panel.gene)
assert min(fullix)>=0 and full['observed'][fullix].all()
avail=splitix>=0
pd.DataFrame(dict(gene=panel.gene,weight=weights,split_counts_present=avail)).to_csv(dest/'coverage.csv',index=False)
print("Missing from split-nucleus counts",panel.gene[~avail].tolist())
for cl in ['D2','D1']:
    np.testing.assert_array_equal(full[cl][:,fullix[avail]],Gcounts(cl)[0][:,splitix[avail]])
def score(cl,split):
    if split=='01':
        x=norm(full[cl][:,fullix],Gcounts(cl)[1])
    else:
        assert avail.all(), 'Complete 31-gene split counts required'
        x=GX(cl,split)[:,splitix]
    return centered(x,h)@weights
def outcomes(split):
    return c(GX('D2',split)[:,pg.get_loc('DRD2')],GX('D1',split)[:,pg.get_loc('DRD1')],
             Atrack('D2',split)[:,0],Atrack('D1',split)[:,1])
models=[('01','01'),('01','0'),('01','1')]
if avail.all():
    models.extend([('0','1'),('1','0')])
rows=[]
for s,t in models:
    y=c(score('D2',s),score('D1',s),outcomes(t))
    r=mat(res(y,h))
    fit=did(y,h)
    if s==t=='01':
        np.testing.assert_allclose(fit['interaction'],1.009060593,atol=1e-8)
    rows.append(dict(score_nuclei='full' if s=='01' else 'half_'+s,
                     receptor_nuclei='full' if t=='01' else 'half_'+t,disjoint=not bool(set(s)&set(t)),
                     n=len(h),D2_RNA=r[0,2],D1_RNA=r[1,3],D2_ATAC=r[0,4],D1_ATAC=r[1,5],**fit))
results=pd.DataFrame(rows)
results['df']=len(h)-h.shape[1]-1
assert (results.df==90).all()
margin=student_t.ppf(.975,results.df)*results.se
results['lo']=results.interaction-margin
results['hi']=results.interaction+margin
np.testing.assert_allclose(results.p,2*student_t.sf(abs(results.interaction/results.se),results.df),rtol=1e-10)
results.to_csv(dest/'sensitivity.csv',index=False,float_format='%.10g')
print(results.to_string(index=False))
# Quantify how often either receptor's split reliability is nonpositive.
# Such draws make simple disattenuation undefined, without truncation.
Y=c(outcomes('0'),outcomes('1'))
draws=np.concatenate([np.diagonal(x[:,:4,4:],axis1=1,axis2=2) for x in boot(Y,h,np.random.default_rng(87555),5000)])
rel=[]
for i,lab in enumerate(['D2_RNA','D1_RNA','D2_ATAC','D1_ATAC']):
    lo,hi=np.quantile(draws[:,i],[.025,.975])
    rel.append(dict(outcome=lab,**test(Y[:,i],Y[:,i+4],h),bootstrap_lo=lo,bootstrap_hi=hi,
                    fraction_nonpositive=np.mean(draws[:,i]<=0),fraction_either_ATAC_nonpositive=np.mean(np.min(draws[:,2:],axis=1)<=0)))
pd.DataFrame(rel).to_csv(dest/'reliability.csv',index=False,float_format='%.10g')
print(pd.DataFrame(rel).to_string(index=False))
