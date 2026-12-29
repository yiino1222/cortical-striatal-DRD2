"""Check the aggregate within-striatal associations using only Data S1."""
from pathlib import Path
import pandas as pd
from scipy.stats import t, norm
import numpy as np
root=Path(__file__).resolve().parent
d=pd.read_csv(root/"direct_D2_pairs.csv")
s=pd.read_csv(root.parent/"data/M02_secondary_comparisons.csv").set_index("comparator")
assert len(d)==20 and d.groupby(["cohort","region"]).size().tolist()==[5]*4
assert not d.duplicated(["cohort","region","gene_x","gene_y"]).any()
df=d.n-d.rank_incl_intercept-1
assert (df==d.df).all()
r=d.partial_r
p=2*t.sf(abs(r)*np.sqrt(df/(1-r*r)),df)
np.testing.assert_allclose(p,d.nominal_p,rtol=1e-10)
for sign,obs in [(-1,d.fisher_lo95),(1,d.fisher_hi95)]:
    np.testing.assert_allclose(np.tanh(np.arctanh(r)+sign*norm.ppf(.975)/np.sqrt(df-1)),obs,atol=1e-12)
i=np.argsort(p)
corrected=np.minimum(1,np.maximum.accumulate(p[i]*np.arange(len(i),0,-1)))
np.testing.assert_allclose(corrected,d.p_Holm20.to_numpy()[i],rtol=1e-10)
pairs=d[(d.cohort=="SEA-AD") & (d.gene_x=="DRD2")]
assert len(pairs)==4
np.testing.assert_allclose(pairs.partial_r,s.loc[pairs.gene_y,"r_target_genes"],atol=1e-12)
print("All 20 direct receptor comparisons and four SEA-AD cross-checks passed.")
