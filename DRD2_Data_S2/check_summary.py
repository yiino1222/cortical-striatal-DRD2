"""Check the aggregate data for Figures 3E, S4 and S5A–C without individual records."""
from pathlib import Path
import sys, tempfile, subprocess
import numpy as np
import pandas as pd
from scipy import stats
D=Path(__file__).resolve().parent
def read(s): return pd.read_csv(D/s,keep_default_na=False)
with tempfile.TemporaryDirectory() as out:
    subprocess.run([sys.executable,str(D/'analysis/components.py'),'--out',out],check=True,stdout=subprocess.DEVNULL)
    x=read('analysis/component_tests.csv').set_index('component')
    y=pd.read_csv(Path(out)/'component_tests.csv').set_index('component')
    pd.testing.assert_frame_equal(x,y,atol=2e-10,rtol=2e-9)
print('S4. Correlations, contrasts and multiplicity adjustments reproduced from the aggregate correlation matrix.')
z=read('analysis/refit_sensitivity.csv').set_index('measure').loc['Delta_common_minus_Delta_relative']
t_df=int(float(z.jackknife_t_df))
assert t_df == 30
h=stats.t.ppf(.975,t_df)*z.jackknife_SE
np.testing.assert_allclose([z.estimate-h,z.estimate+h],[float(z.jackknife_t_lo),float(z.jackknife_t_hi)])
np.testing.assert_allclose(2*stats.t.sf(abs(z.estimate/z.jackknife_SE),t_df),float(z.jackknife_P_signed_comparison_only))
print('S4D. Verified t interval and signed test against the same jackknife standard error.')
g=read('data/gene_screen.csv.gz')
suf=['CaH','Pu','NAC']
h=g[(g[['delta_'+j for j in suf]]>0).all(axis=1)].copy()
h['pmax']=h[['p_'+j for j in suf]].max(axis=1)
assert (len(g),len(h))==(15277,6378)
top=h.sort_values(['pmax','gene']).head(31)
assert list(top.gene)==list(read('data/genes.csv').gene)
m=read('data/CTX_membership.csv')
assert len(m)==2414 and len(set(m.gene)&set(top.gene))==28
print('BICAN. The ranking reproduces the 31 STR genes and their overlap with M02.')
s=read('gpcr/scores.csv')
f=read('gpcr/focus_ranks.csv')
for excl in ['target','all443']:
    a=s[(s.reference=='DRD1')&(s.exclusions==excl)].set_index('target')
    assert len(a)==317 and (a.drop('DRD2').target_rank==1).sum()==9
    np.testing.assert_allclose(a.target_r.rank(ascending=False,method='min'),a.rank_self_r_across_targets.astype(float))
    for t in ['DRD2','ADORA2A']:
        sub=f[(f.target==t)&(f.reference=='DRD1')&(f.exclusions==excl)].set_index('receptor')
        assert len(sub)==443
        np.testing.assert_allclose(sub.r.rank(ascending=False,method='min'),sub['rank'])
        assert sub.loc[t,'rank']==a.loc[t,'target_rank']
    assert a.loc['ADORA2A','target_rank']==(13 if excl=='target' else 14)
    assert a.loc['DRD2','target_rank']==1
    assert float(a.loc['DRD2','rank_self_r_across_targets'])==(38 if excl=='target' else 33)
    assert int(a.loc['ADORA2A','rank_self_r_across_targets'])==(143 if excl=='target' else 138)
    assert a.loc['ADORA2A','winner']=='HRH2'
    assert (a.target_rank==1).sum()==10
    assert (a.target_rank<=10).sum()==(44 if excl=='target' else 38)
    assert a.target_rank.median()==(108 if excl=='target' else 115)
print('S5A–C. Verified within-score ranks for DRD2 and ADORA2A and across-target ranks for 317 fitted scores.')
q=read('ctxblind/module_gpcr_scan.csv')
assert q.shape[0]==3544 and (q.groupby('module').size()==443).all()
p=2*stats.t.sf(abs(q.r)*np.sqrt(30/(1-q.r**2)),30)
np.testing.assert_allclose(p,q.p_two_sided,rtol=1e-9)
np.testing.assert_allclose(stats.false_discovery_control(p),q.q_BH_3544,rtol=1e-9)
np.testing.assert_allclose(q.groupby('module').r.rank(ascending=False,method='min'),q.rank_signed_in_module)
np.testing.assert_allclose(q.r.rank(ascending=False,method='min'),q.rank_signed_overall)
m2=q[q.module=='M02'].set_index('gene')
assert m2.loc['DRD2','rank_signed_in_module']==1 and m2.loc['DRD2','rank_signed_overall']==11
v=read('ctxblind/M02_secondary_comparisons.csv').set_index('comparator')
np.testing.assert_allclose(m2.loc['DRD2','r']-m2.loc[v.index,'r'],v.delta,atol=1e-11)
limits=np.tanh(np.arctanh(m2.loc['DRD2','r'])+np.array([-1,1])*stats.norm.ppf(.975)/np.sqrt(29))
np.testing.assert_allclose(limits,m2.loc['DRD2',['lo95','hi95']].astype(float),atol=1e-12)
print('3E. All 3,544 correlation tests and adjusted values, module ranks and 442 M02 differences verified.')

# Figure 3E aggregate validation

# M02. Only the signs of the estimates define the groups in this descriptive tally.
def verify_m02_ranks(m02, delta_table, freq):
    positive=m02[(m02.r>0)&(m02.q_BH_3544<.05)].sort_values('r',ascending=False)
    negative=m02[(m02.r<0)&(m02.q_BH_3544<.05)]
    assert list(positive.index)==['DRD2','CMKLR2','GABBR1'] and len(negative)==4
    np.testing.assert_allclose(positive.r,[.675,.648,.593],atol=.0005)
    np.testing.assert_allclose(positive.q_BH_3544,[.0063,.0105,.0313],atol=.00005)
    np.testing.assert_allclose(positive[['lo95','hi95']],[[.426,.828],[.387,.813],[.309,.781]],atol=.0005)
    np.testing.assert_allclose(delta_table.loc[['CMKLR2','GABBR1'],['delta','lo95','hi95','p_two_sided']],
                               [[.026,-.238,.296,.839],[.081,-.132,.319,.439]],atol=.0005)
    p=delta_table.p_two_sided.to_numpy()
    ordered=np.argsort(p)
    padj=np.minimum(1.,np.maximum.accumulate(p[ordered]*np.arange(len(p),0,-1)))
    np.testing.assert_allclose(delta_table.p_Holm442.to_numpy()[ordered],padj,atol=1.e-10)
    pos=delta_table[delta_table.r_comparator>0]
    neg=delta_table[delta_table.r_comparator<0]
    assert (len(pos),len(neg),sum(neg.p_Holm442<.05))==(155,287,124)
    assert list(pos[pos.p_Holm442<.05].index)==['OR9A2']
    ranks=freq.set_index('gene').loc[positive.index]
    assert (ranks.n_resamples==5000).all()
    np.testing.assert_allclose(ranks.fraction_top10,[.916,.944,.847])
    np.testing.assert_allclose(ranks.fraction_first,[.4112,.2686,.1146])
    assert ranks.median_rank.tolist()==[2,3,4]
    print('Figure 3E. Three positive and four negative adjusted associations, paired contrasts, and reported bootstrap frequencies checked.')
verify_m02_ranks(m2,v,read('ctxblind/M02_secondary_ranks.csv'))
