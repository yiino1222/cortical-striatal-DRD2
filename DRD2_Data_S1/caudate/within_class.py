"""Paired changes in local STR correlations from chromatin accessibility to RNA.
Run with unpacked Striatum31_analysis as the first argument.
"""
import os,sys
from pathlib import Path
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[k]='1'
D=Path(__file__).resolve().parent/'data'
root=Path(sys.argv[1]).resolve()
os.chdir(root);sys.path.insert(0,str(root));sys.dont_write_bytecode=True
from transfer import DATA,wide,centered,g,Atrack,c,np,pd
from inference import analyze,holm
from scipy.stats import t as student_t
s=pd.read_csv(D/'STR.csv')
ii=g.get_indexer(s.gene);assert min(ii)>=0 and len(ii)==31
v=DATA('Green');h=v['h'];A,B=wide(v)
assert len(h)==127
S2=centered(B[:,ii],h)@s.weight.values
S1=centered(A[:,ii],h)@s.weight.values
Y=c(S2,S1,v['Y'][:,1],v['Y'][:,3],Atrack('D2')[:,0],Atrack('D1')[:,1])
df=pd.DataFrame(analyze(Y,h,[('D2',(0,2),(0,4)),('D1',(1,3),(1,5))],87555,5000))
# Keep the alternative Dunn–Clark and Zou results in explicitly labelled columns.
df=df.rename(columns={'lo':'zou_lo','hi':'zou_hi','p':'p_dunn_clark','Z':'z_dunn_clark'})
assert (df.df==90).all()
margin=student_t.ppf(.975,df.df)*df.jack_se
df['lo']=df.delta-margin
df['hi']=df.delta+margin
np.testing.assert_allclose(df.p_jack,2*student_t.sf(abs(df.delta/df.jack_se),df.df),rtol=1e-10)
df['holm_jack_2']=holm(df.p_jack)
checks=pd.read_csv(D/'correlations.csv').set_index('plot')
for a in df.itertuples():
    assert abs(a.r-checks.loc[a.contrast+'_RNA_Green','r'])<1e-8 and abs(a.r_ref-checks.loc[a.contrast+'_ATAC_Green','r'])<1e-8
assert np.isclose(df.delta.iloc[0]-df.delta.iloc[1],1.009060593)
df.to_csv(D/'within_class.csv',index=False,float_format='%.11g')
print(df[['contrast','r','r_ref','delta','lo','hi','boot_lo','boot_hi','p_jack','holm_jack_2']].to_string(index=False))
