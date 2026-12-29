"""Check the aggregate evidence shipped with this repository. No network or donor files."""
from pathlib import Path
import os,subprocess,sys,tempfile
if not __debug__:
    raise RuntimeError("Run with assertions enabled. Omit -O and -OO.")
ROOT=Path(__file__).resolve().parent
S1=ROOT/'DRD2_Data_S1'
S2=ROOT/'DRD2_Data_S2'
env=dict(os.environ,PYTHONDONTWRITEBYTECODE="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",OMP_NUM_THREADS="1")
def run(label,cwd,*args):
    print('\n'+label,flush=True)
    subprocess.run([sys.executable,'-B',*map(str,args)],cwd=cwd,env=env,check=True)
with tempfile.TemporaryDirectory() as temp:
    run('1/6  Gene selection, cortical overlap, score contrasts and RNA–ATAC estimates',S1,'check_data.py')
    run('2/6  Direct receptor correlations within D2 projection neurons',S1,'direct/check_direct.py')
    run('3/6  Module screen, receptor rankings and target substitutions',S2,'check_summary.py')
    run('4/6  Score components recalculated from the included correlation matrix',S2,'analysis/components.py','--out',temp)
    import pandas as pd
    import numpy as np
    a=pd.read_csv(Path(temp)/'component_tests.csv')
    b=pd.read_csv(S2/'analysis/component_tests.csv')
    pd.testing.assert_frame_equal(a,b,check_dtype=False,check_exact=False,rtol=1e-7,atol=1e-12)
    run('5/6  Caudate contrasts from measurement correlation matrices',ROOT,'green/check.py','--s1',S1)
    run('6/6  Exploratory Parkinson’s disease results',ROOT,'menon/check_s3.py',S1)
print('\nAll aggregate checks passed. No individual-level model was refitted.')
