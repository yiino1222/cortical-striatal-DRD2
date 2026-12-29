"""Recheck 12 archived base-model reference comparisons for the BICAN-only panel.
The archived p values are plus-one, upper-tail rank fractions for 9,999 draws.
Input matched.csv from DRD2_Review_Analysis/reviewMatch/. No donor-level rows.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
x=pd.read_csv(sys.argv[1]).query('model=="base" and panel=="BICAN_only" and metric in ("r2","signed")').copy()
assert len(x)==12
i=np.argsort(x.p_emp.to_numpy())
a=np.minimum(1,np.maximum.accumulate(x.p_emp.to_numpy()[i]*np.arange(12,0,-1)))[np.argsort(i)]
np.testing.assert_allclose(a,x.holm_r2_signed)
x['n_ge']=np.rint(x.p_emp*10000-1).astype(int)
x['draws']=9999
x.drop(columns=['holm_all']).to_csv(Path(__file__).parent/'matched_12.csv',index=False)
