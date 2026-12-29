"""Verify the original full-sample CTX clustering without overwriting the original model outputs."""
import os,sys
from pathlib import Path
D=Path(__file__).resolve().parent
os.chdir(Path(sys.argv[1]).resolve())
from extract import *
mask,U=discovery()
cls=extract(U,show=True)
genes=g[mask]
ref=pd.read_csv(D.parent/'data/cortical_membership.csv',keep_default_na=False).set_index('gene')
assert len(P)==144 and len(genes)==11674 and len(cls)==8
assert set(genes)==set(ref.index)
j=set.union(*[set(cohort(k)['ids']) for k in ['CaH','Pu','NAC']])
assert len(j)==len(j & set(P.index))==140
for i,ix in enumerate(cls):
    lab=f'M{i+1:02d}'
    assert set(genes[ix])==set(ref.index[ref.module==lab])
    print(lab,len(ix))
print('Verified membership and number of shared donors')
