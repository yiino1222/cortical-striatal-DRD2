"""Compare regenerated aggregate results with extracted Data S1 tables."""
import sys
import pandas as pd
from pathlib import Path

def read(folder,name):
    return pd.read_csv(folder/name,keep_default_na=False,na_values=[''])

ref=Path(sys.argv[1])/'data'
out=Path('out')

def check(name,table,cols=None):
    expected=read(ref,name)
    if cols is not None:expected=expected[cols]
    pd.testing.assert_frame_equal(table[expected.columns].reset_index(drop=True),
                                  expected,check_dtype=False,check_exact=False,
                                  rtol=1e-7,atol=1e-9)
    print('OK',name,len(expected))
 
screen=read(ref,'gene_screen.csv.gz')
assert len(screen)==15277
tests=read(out,'regional_tests.csv')
results=pd.DataFrame({'gene':screen.gene})
for area in ['CaH','Pu','NAC']:
    t=tests[tests.dataset.eq(area)].set_index('gene').loc[screen.gene]
    for stat in ['delta','p']:results[stat+'_'+area]=t[stat].to_numpy()
check('gene_screen.csv.gz',results,list(results))
check('genes.csv',read(out,'BICAN_reselected.csv'),['gene','weight'])
for name,outfile in [('estimates','estimates'),('matched_sets','matched_sets'),
                     ('receptors','SEA_receptors'),('dopamine','dopamine_tests')]:
    check(name+'.csv',read(out,outfile+'.csv'))
check('bootstrap.csv',read(out,'rank_stability.csv').query("group=='GPCR'"))
