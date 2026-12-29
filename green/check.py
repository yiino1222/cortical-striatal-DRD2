"""Check caudate point estimates and dependent tests without donor profiles."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from scipy import stats
from inference import dep

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--s1", type=Path, required=True, help="Extracted Data S1 folder")
parser.add_argument("--matrices",type=Path,default=Path(__file__).resolve().parent/"aggregate")
args = parser.parse_args()
base = args.s1/"caudate/data"

def matrix(name):
    r = pd.read_csv(args.matrices/(name+".csv"),index_col=0)
    assert r.index.equals(r.columns)
    np.testing.assert_allclose(np.diag(r),1)
    np.testing.assert_allclose(r,r.T)
    assert np.linalg.eigvalsh(r).min() > -1e-9
    return r

def equal(a,b):
    np.testing.assert_allclose(a,b,rtol=1e-7,atol=1e-15)

def check_correlation(r,summary):
    df=summary.df
    equal(r,summary.r)
    equal(2*stats.t.sf(abs(r)*np.sqrt(df/(1-r*r)),df),summary.p)
    equal(np.tanh(np.arctanh(r)+np.array([-1,1])*1.96/np.sqrt(df-1)),
          [summary.lo,summary.hi])

tab=pd.read_csv(base/"correlations.csv").set_index("plot")
s=matrix("sea")
check_correlation(s.iloc[0,1],tab.loc["frontal_shared"])
check_correlation(s.iloc[2,3],tab.loc["D2_RNA_SEA"])
r=matrix("green").to_numpy()
contr=pd.read_csv(base/"contrasts.csv").set_index("contrast")
within=pd.read_csv(base/"within_class.csv").set_index("contrast")
for cl,offset in [("D2",0),("D1",1)]:
    check_correlation(r[offset,offset+2],tab.loc[cl+"_RNA_Green"])
    check_correlation(r[offset,offset+4],tab.loc[cl+"_ATAC_Green"])
    equal(r[offset,offset+2]-r[offset,offset+4],within.loc[cl,"delta"])
for assay,offset in [("RNA",2),("ATAC",4)]:
    a=dep(r,127-36,(0,offset),(1,offset+1))
    for k,v in [("delta","estimate"),("lo","lo"),("hi","hi"),("p","p")]:
        equal(a[k],contr.loc[assay,v])
    print(assay,"D2 minus D1",a["delta"],"95% CI",a["lo"],a["hi"])
equal((r[0,2]-r[1,3])-(r[0,4]-r[1,5]),contr.loc["RNA_minus_ATAC","estimate"])
split=matrix("green_split")
for row in pd.read_csv(base/"split.csv").itertuples():
    col=row.cell+"_"+row.readout
    check_correlation(split.loc[col+"_0",col+"_1"],row)
print("Figures 2G and 4 verified from aggregate correlations. Resampling is separate.")
