"""Offline validation with the unpacked Data S1. Optional comparison to a completed refit."""
import argparse
from pathlib import Path
import pandas as pd
from scipy import stats
import numpy as np

def check(folder, match=False):
    x=pd.read_csv(folder/'sensitivity.csv')
    x=x[x.panel.eq('BICAN_only')]
    assert len(x)==24 and not x.duplicated(['model','area','target']).any()
    assert set(x.model)=={'base','base_all','technical','technical_all'}
    assert x.n.eq(x.area.map({'CING':75,'MTG':74})).all()
    assert np.all(x.resid_df==x.n-x.nuisance_rank-1)
    for prefix in ['','me_']:
        a=x.pivot(index=['model','area'],columns='target',values=prefix+'r')
        np.testing.assert_allclose(a['D2']-a['D1'],a['D2-minus-D1'],atol=2e-9)
        r=x[prefix+'r'];lo=x[prefix+'lo'];hi=x[prefix+'hi']
        np.testing.assert_allclose(r,(lo+hi)/2,atol=2e-9)
        se=(hi-lo)/(2*stats.t.ppf(.975,x.resid_df))
        np.testing.assert_allclose(x[prefix+'p_jk'],2*stats.t.sf(abs(r/se),x.resid_df),rtol=2e-7)
    for _,y in x[x.target=='D2-minus-D1'].groupby('model'):
        ordered=y.sort_values('me_p_jk')
        np.testing.assert_allclose(ordered.me_p_holm2,np.minimum(1,np.maximum.accumulate(
            ordered.me_p_jk.to_numpy()*np.array([2,1]))),atol=1e-9)
    h=pd.read_csv(folder/'interaction.csv')
    assert len(h)==1 and (h.n0[0],h.n1[0],h.df[0])==(18,75,83)
    np.testing.assert_allclose(2*stats.t.sf(abs(h.interaction/h.se),h.df),h.p_HC3,rtol=1e-7)
    w=h.se*stats.t.ppf(.975,h.df)
    np.testing.assert_allclose([h.interaction-w,h.interaction+w],[h.low,h.high],rtol=1e-7)
    print("Aggregate checks passed for 24 within-PD rows and the case-control interaction.")
    if match:
        root=Path(__file__).resolve().parent
        for ref,test,keys in [(x,root/'reviewPD/PD_composition.csv',['panel','area','model','target']),
                              (h,root/'analysis/results/interaction.csv',['analysis','moderator','target','panel'])]:
            inp=pd.read_csv(test)
            g=ref.merge(inp,on=keys,validate='one_to_one')
            assert len(g)==len(ref)
            for c in ref.columns:
                if c in keys or c=='p_holm_6': continue
                np.testing.assert_allclose(g[c+'_x'],g[c+'_y'],atol=1e-7,rtol=1e-6,equal_nan=True)
        print("Refitted estimates agree with Data S1.")

if __name__=='__main__':
    par=argparse.ArgumentParser(description=__doc__)
    par.add_argument('data_s1',type=Path,help='Root of the extracted Data S1 archive')
    par.add_argument('--match-refit',action='store_true')
    args=par.parse_args()
    check(args.data_s1/'data',args.match_refit)
