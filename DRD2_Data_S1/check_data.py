"""Compute the major reported checks using only the supplied aggregate tables."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
P=Path(__file__).resolve().parent
def load(k):
 return pd.read_csv(P/k,keep_default_na=False)
g=load('data/gene_screen.csv.gz').sort_values('rank')
s=load('data/genes.csv')
m=load('data/cortical_membership.csv')
assert len(g)==15277 and len(m)==11674
assert (g[['delta_CaH','delta_Pu','delta_NAC']]>0).all(axis=1).sum()==6378
assert g.iloc[:31].gene.tolist()==s.gene.tolist()
v=g.merge(m,on='gene',validate='one_to_one')
assert len(v)==11592
b=(v.module=='M02')
a=v['rank']<=31
assert b.sum()==2396 and (a&b).sum()==28 and a.sum()==31
tbl=[[sum(a&b),sum(a&~b)],[sum(~a&b),sum(~a&~b)]]
print('Bonferroni P, M02',min(1,fisher_exact(tbl,alternative='greater').pvalue*8))
for z in ['','bank/']:
 w=load('permutation/'+z+'joint_overlap_draws.csv.gz')
 w=w[w.draw>0];assert len(w)==9999
 print('Reselection P', z,(1+sum(w.max_overlap>=28))/10000)
est=load('data/estimates.csv')
obs=est[(est.area=='SEA')&(est.predictor=='panel')].iloc[0]
assert abs(obs.r2-obs.r1-obs.delta)<1e-8
print('SEA-AD signed difference',obs.r2-obs.r1)
null=load('data/matched_sets.csv')
assert (null.r>=obs.r2).sum()==5911
print('Within-module empirical P',(1+sum(null.r>=obs.r2))/(len(null)+1))
rc=load('data/receptors.csv');idx=rc.query('gene=="DRD2"').iloc[0]
for family in (rc,rc[rc.GPCR==1]):
 print('DRD2 rank and denominator',1+(family.r>idx.r).sum(),len(family))
r=load('caudate/data/correlations.csv').set_index('plot').r
x=r.D2_RNA_Green-r.D1_RNA_Green
y=r.D2_ATAC_Green-r.D1_ATAC_Green
assert np.isclose(x-y,1.0090605927)
print('Green RNA, ATAC, and difference',x,y,x-y)

# The three cross-assay contrasts use the same t approximation for inference.
from scipy.stats import t
a=load('caudate/data/within_class.csv').set_index('contrast').loc[['D2','D1']]
b=load('caudate/data/contrasts.csv').set_index('contrast')
e=b.loc['RNA_minus_ATAC']
assert np.isclose(a.loc['D2','delta']-a.loc['D1','delta'],e.estimate)
assert np.isclose(x-y,e.estimate)
assert (a.df==90).all() and float(e.df)==90
theta=np.r_[a.delta,e.estimate]
SE=np.r_[a.jack_se,float(e.jack_se)]
crit=t.ppf(.975,90)
np.testing.assert_allclose(theta-crit*SE,np.r_[a.lo,e.lo],atol=1e-9)
np.testing.assert_allclose(theta+crit*SE,np.r_[a.hi,e.hi],atol=1e-9)
p=2*t.sf(abs(theta/SE),90)
np.testing.assert_allclose(p,np.r_[a.p_jack,e.p],rtol=1e-8)
ordered=np.argsort(p[:2])
adj=np.minimum(1,np.maximum.accumulate(p[ordered]*[2,1]))
np.testing.assert_allclose(adj,a.holm_jack_2.values[ordered],rtol=1e-8)
assert (a.boot_n==5000).all() and int(float(e.boot_n))==5000
limits=np.column_stack((np.r_[a.boot_lo,float(e.boot_lo)],np.r_[a.boot_hi,float(e.boot_hi)]))
np.testing.assert_allclose(limits,[[.179582244,.616743700],[-.902747477,-.332521851],[.654746396,1.379469764]],atol=2e-8)
u=load('caudate/halves/sensitivity.csv')
np.testing.assert_allclose(u.interaction-crit*u.se,u.lo,atol=1e-8)
np.testing.assert_allclose(u.interaction+crit*u.se,u.hi,atol=1e-8)
np.testing.assert_allclose(2*t.sf(abs(u.interaction/u.se),90),u.p,rtol=1e-6)
print('Green cross-assay intervals, nominal P values, two Holm adjustments and sensitivity intervals verified.')

# Figure 3E. Check gene counts, correlation ranks, Fisher intervals and BH adjustment.
from scipy.stats import norm, false_discovery_control
scan=load('data/module_gpcr_scan.csv')
modules=load('data/module_overview.csv').set_index('module')
tested=set(rc.loc[rc.GPCR==1,'gene'])
assert len(tested)==443 and len(scan)==3544 and len(modules)==8
assert scan[['module','gene']].duplicated().sum()==0
assert set(scan.module)==set(modules.index)
for mod,row in modules.iterrows():
 block=scan[scan.module==mod]
 assert set(block.gene)==tested
 genes=set(m.loc[m.module==mod,'gene'])
 assert (len(genes),len(genes & tested),len(genes-tested))==(row.source_genes,row.excluded_gpcr,row.retained_genes)
 assert block.loc[block.r.idxmax(),'gene']==row.leading_gene
 for target in ['DRD2','ADORA2A']:
  record=block[block.gene==target].iloc[0]
  assert record.rank_signed_in_module==row[target+'_rank']
  np.testing.assert_allclose([record.r,record.q_BH_3544],[row[target+'_r'],row[target+'_q']],rtol=1e-10)
m02=set(m.loc[m.module=='M02','gene'])-tested
assert len(m02)==2366 and len(m02 & set(s.gene))==28
np.testing.assert_allclose(scan.groupby('module').r.rank(ascending=False,method='min'),scan.rank_signed_in_module)
np.testing.assert_allclose(scan.r.rank(ascending=False,method='min'),scan.rank_signed_overall)
df=40-9-1
P0=2*t.sf(abs(scan.r)*np.sqrt(df/(1-scan.r**2)),df)
np.testing.assert_allclose(scan.p_two_sided,P0,rtol=1e-9)
np.testing.assert_allclose(scan.q_BH_3544,false_discovery_control(P0),rtol=1e-9)
limits=np.tanh(np.arctanh(scan.r.to_numpy()[:,None])+np.array([-1,1])*norm.ppf(.975)/np.sqrt(df-1))
np.testing.assert_allclose(scan[['lo95','hi95']],limits,atol=1e-12,rtol=1e-10)
z=scan[scan.module=='M02'].set_index('gene')
e=z.loc['DRD2']
assert (e.rank_signed_in_module,e.rank_signed_overall)==(1,11)
np.testing.assert_allclose([e.r,e.lo95,e.hi95,e.q_BH_3544],[.67453823676118,.42605573508099,.82838897646212,.0062690170401995],rtol=1e-10)
pairs=load('data/M02_secondary_comparisons.csv').set_index('comparator')
assert len(pairs)==442 and set(pairs.index)==tested-{'DRD2'}
np.testing.assert_allclose(pairs.delta,e.r-z.loc[pairs.index,'r'],atol=1e-11)
assert z.loc['CMKLR2','rank_signed_in_module']==2 and round(pairs.loc['CMKLR2','p_two_sided'],3)==.839
rank_bs=load('data/M02_secondary_ranks.csv').set_index('gene').loc['DRD2']
assert rank_bs.original_rank==1 and rank_bs.n_resamples==5000 and rank_bs.median_rank==2
print('Figure 3E. M02–DRD2 r, unadjusted Fisher 95% limits and BH q across 3,544 pairs',e.r,e.lo95,e.hi95,e.q_BH_3544)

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
verify_m02_ranks(z,pairs,load('data/M02_secondary_ranks.csv'))
