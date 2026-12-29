"""Compute aggregate residual correlations across donors from prepared data."""
import argparse
import os
from pathlib import Path
import pandas as pd

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--s1", type=Path, required=True)
parser.add_argument("--inputs", type=Path, required=True)
parser.add_argument("--out", type=Path, required=True)
args = parser.parse_args()
os.environ["CAUDATE_INPUT"] = str(args.inputs.resolve())
from transfer import DATA, centered, norm, pairscore, c, g, Gcounts, Atrack, GX, pg, res, mat, I, np

panel = pd.read_csv(args.s1 / "caudate/data/STR.csv")
i = g.get_indexer(panel.gene)
assert len(panel) == 31 and min(i) >= 0
w = panel.weight.to_numpy()
args.out.mkdir(exist_ok=True, parents=True)

def save(tag, columns, h):
    x = c(*columns.values())
    r = mat(res(x,h))
    names = list(columns)
    pd.DataFrame(r,index=names,columns=names).to_csv(
        args.out / (tag + ".csv"),float_format="%.16g")

s = DATA("SEA")
h = s["h"]
save("sea", {
    "frontal_STR": centered(s["C"][:,i],h) @ w,
    "caudate_shared_STR": pairscore(s["A"][:,i],s["B"][:,i],h) @ w,
    "D2_STR": centered(s["B"][:,i],h) @ w,
    "D2_DRD2": s["Y"][:,1]},h)

s = DATA("Green")
h = s["h"]
with np.load(I/"green_wide.npz",allow_pickle=False) as full:
    assert full["observed"][i].all()
    scores = {cl+"_STR": centered(norm(full[cl][:,i],Gcounts(cl)[1]),h) @ w
              for cl in ("D2","D1")}
save("green",dict(scores, D2_RNA=s["Y"][:,1],D1_RNA=s["Y"][:,3],
                  D2_ATAC=Atrack("D2")[:,0],D1_ATAC=Atrack("D1")[:,1]),h)
halves = {}
for cl, rn, n in [("D2","DRD2",0),("D1","DRD1",1)]:
    for half in ["0","1"]:
        halves[cl+"_RNA_"+half] = GX(cl,half)[:,pg.get_loc(rn)]
        halves[cl+"_ATAC_"+half] = Atrack(cl,half)[:,n]
save("green_split",halves,h)
