"""Rebuild Figure S4 from the SEA-AD analysis files and de-identified plotted residuals.
python draw_S4.py --analysis ../analysis --sea ../DRD2_RNA_ATAC_Source/data/SEA.csv --out .
"""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

root=Path(__file__).resolve().parent
ap=argparse.ArgumentParser()
ap.add_argument('--analysis',type=Path,default=root.parent/'analysis')
ap.add_argument('--sea',type=Path,default=root.parent/'DRD2_RNA_ATAC_Source/data/SEA.csv')
ap.add_argument('--out',type=Path,default=root)
args=ap.parse_args()
args.out.mkdir(parents=True,exist_ok=True)
read=lambda name:pd.read_csv(args.analysis/(name+'.csv'))
tab=read('component_tests').set_index('component').loc[['Common','Relative']]
sens=read('refit_sensitivity').set_index('measure')
mm=read('module_membership_check').set_index('score').loc[['full_M02','overlap_only','CTX_only']]
raw=pd.read_csv(args.sea)
def z(x):return (x-x.mean(0))/x.std(0)
s,m,d2,d1=z(raw[['score','M02','DRD2_D2','DRD1_D1']].to_numpy()).T
components=np.column_stack(((s+m)/np.sqrt(2),(m-s)/np.sqrt(2)))
assert len(raw)==40 and list(mm.n_genes)==[2414,28,2386]
np.testing.assert_allclose(components.var(0)/2,tab.score_variance_fraction)
R=np.corrcoef(np.column_stack((components,d2,d1)).T)
assert abs(R[0,1])<1e-10
np.testing.assert_allclose(R[:2,2:],tab[['r2','r1']].to_numpy())
rsc=np.corrcoef(s,m)[0,1]
W,H=182*72/25.4,210*72/25.4
mpl.rcParams.update({'font.family':'Liberation Sans','font.size':8,'font.weight':'normal',
'text.color':'black','xtick.color':'black','ytick.color':'black','axes.labelcolor':'black',
'axes.edgecolor':'black','axes.linewidth':.55,'axes.spines.right':False,'axes.spines.top':False,
'xtick.major.size':2.3,'ytick.major.size':2.3,'xtick.major.width':.5,'ytick.major.width':.5,
'xtick.major.pad':2,'ytick.major.pad':2,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none',
'axes.unicode_minus':True,'svg.hashsalt':'drd2_s4'})
fig=plt.figure(figsize=(W/72,H/72),facecolor='white')
black='#000000';grid='#ccd3d5';soft='#e8f3f1';teal='#1f9e89';indigo='#414487';grey='#a4aeb2'
def label(x,y,s,sz=8,b=False,align='left',it=False):
    return fig.text(x/W,1-y/H,s,fontsize=sz,weight='bold' if b else 'normal',ha=align,va='center',color='black',fontstyle='italic' if it else 'normal')
def line(y,x=12,w=W-24,lw=.5,c=grey):
    fig.add_artist(mpl.lines.Line2D([x/W,(x+w)/W],[1-y/H]*2,lw=lw,color=c))
def rect(x,y,w,h,c):
    fig.patches.append(Rectangle((x/W,1-(y+h)/H),w/W,h/H,transform=fig.transFigure,facecolor=c,edgecolor='none',zorder=-2))
def panel(x,y,p,t):
    label(x,y,p,12.5,True);label(x+17,y,t,10.2,True)
def box(x,y,w,h):
    return fig.add_axes([x/W,1-(y+h)/H,w/W,h/H])
def val(x):return f'{x:.3f}'.replace('-','−')
def pval(x):return f'{x:.{max(3,1-int(np.floor(np.log10(x))))}f}'
def interval(l,u):return '['+val(l)+', '+val(u)+']'
def row(xs,ts,y,b=False,sz=8.2):
    for j,(x,t) in enumerate(zip(xs,ts)):label(x,y,t,sz,b,'left' if j==0 else 'right')
label(12,13,'Figure S4',10.3,True)
label(72,13,'Common and relative components of two cortical scores',12.1,True)
label(12,30,'I paired frontal L2/3 IT expression with caudate receptor RNA from the same 40 SEA-AD donors.',8.6)
line(41,lw=.9)
panel(12,54,'A','Decomposition of the frontal scores')
label(12,69,f'I standardised the adjusted STR (31 genes) and CTX-only (2,386 genes) scores across donors. Their correlation was {rsc:.3f}.',8.15)
label(12,84,'Common',8.6,True)
label(57,84,'= (STR + CTX-only) / √2',8.5)
label(247,84,'Relative',8.6,True)
label(287,84,'= (CTX-only − STR) / √2',8.5)
label(12,98,'Share of total score variance',8.1)
for j,(col,num) in enumerate(zip([teal,indigo],tab.score_variance_fraction)):
    label([139,501][j],98,f'{num:.1%} '+['common','relative'][j],8.2,True,['left','right'][j])
    rect(209+217*(0 if j==0 else 1-num),94.7,217*num,6.6,col)
line(109,lw=.5,c=grid)
panel(12,122,'B','Individual donors and fitted relationships')
label(503,122,'Both axes in residual SD units',8.1,False,'right')
for i in range(4):
    j,k=divmod(i,2)
    x0=[35,150,280,395][i]
    x=z(components)[:,j];y=[d2,d1][k]
    label(x0+50,139,['DRD2 in D2 SPNs','DRD1 in D1 SPNs'][k],8.25,True,'center')
    ax=box(x0,149,100,76)
    ax.set(xlim=(-3.8,2.7),ylim=(-3.1,3.1),xticks=[-3,0,2],yticks=[-2,0,2])
    if i in [1,3]:ax.set_yticklabels([])
    if i==0:ax.set_ylabel('Receptor RNA',labelpad=1.6,size=8.1)
    ax.axvline(0,color=grid,lw=.5,ls=(0,(3,2)))
    ax.axhline(0,color=grid,lw=.5,ls=(0,(3,2)))
    color=[teal,indigo][j]
    ax.scatter(x,y,s=11.5,facecolor=color,edgecolors='none',alpha=.83,zorder=2)
    seg=np.array([x.min(),x.max()])
    ax.plot(seg,R[j,k+2]*seg,color='black',lw=.85,zorder=3)
    if k==0:label(x0+107.5,245,['Common component','Relative component'][j],8.4,True,'center')
line(255,lw=.5,c=grid)
panel(12,268,'C','Correlations with receptor RNA and paired D2–D1 differences')
label(12,282,'Δr = r(DRD2 in D2 SPNs) − r(DRD1 in D1 SPNs). Holm adjustment covers four correlations and two differences separately.',8.05)
xs=[15,98,257,319,434,498]
for j,(x,h) in enumerate(zip(xs,['Component','Measure','95% CI','Estimate','95% CI','Holm P'])):
    if j==2:label(215,297,'Partial r or Δr',8,True,'center')
    else:label(x,297,h,8,True,'left' if j<2 else 'right')
line(304)
dy=13.4
ax=box(142,304,146,6*dy)
ax.set(xlim=(-.8,1.17),ylim=(5.5,-.5),xticks=[-.5,0,.5,1],yticks=[])
ax.set_xticklabels(['−0.5','0','0.5','1'])
ax.spines['left'].set_visible(False)
ax.axvline(0,color=grey,lw=.6,ls=(0,(2,2)))
ax.set_facecolor('none')
for i in range(6):
    j,k=divmod(i,3)
    entry=tab.iloc[j]
    nm=['r2','r1','delta'][k]
    v,l,u=[entry[x+nm] for x in ['','lo_','hi_']]
    p=entry['p_'+nm+('_holm4' if k<2 else '_holm2')]
    y=304+dy*(i+.5)
    if k==2:rect(12,y-dy/2,W-24,dy,soft if j==0 else '#efeff6')
    if k==0:label(15,y,tab.index[j],8.25,True)
    label(98,y,['DRD2','DRD1','Δr'][k],8.2,k==2,'left',k<2)
    ax.plot([l,u],[i,i],color=black,lw=.8,solid_capstyle='butt')
    ax.plot([v],[i],ls='none',marker='D' if k==2 else 'o',mec='white',mew=.4,mfc=[teal,indigo][j],ms=5)
    for pos,txt in zip(xs[3:],[val(v),interval(l,u),pval(p)]):label(pos,y,txt,8.3,k==2,'right')
line(401,lw=.5,c=grid)
panel(12,414,'D','Comparing the two D2–D1 differences')
label(12,429,'Signed',8.2,True)
label(12,443,'Absolute',8.2,True)
for j,idx in enumerate(['Delta_common_minus_Delta_relative','Abs_Delta_common_minus_Abs_Delta_relative']):
    item=sens.loc[idx]
    y=429+14*j
    label(70,y,['Δr (common) − Δr (relative)','|Δr (common)| − |Δr (relative)|'][j],8.3)
    label(249,y,val(item.estimate),8.3,True,'right')
    if j==0:
        label(267,y,'95% CI  '+interval(item.jackknife_t_lo,item.jackknife_t_hi),8.3)
        label(498,y,'Nominal P = '+pval(item.jackknife_P_signed_comparison_only),8.3,False,'right')
    else:
        label(267,y,'95% CI  '+interval(item.bootstrap_lo,item.bootstrap_hi),8.3)
        label(498,y,'Sensitivity analysis',8.15,False,'right')
label(12,457,'I used a jackknife SE and t(30) for the signed contrast. The absolute contrast uses a bootstrap CI only (50,000 draws).',8.05)
line(468,lw=.5,c=grid)
panel(12,481,'E','Sensitivity to the 28 genes shared by STR and the cortical module M02')
xt=[15,198,274,350,418,498]
row(xt,['Cortical score','Genes','DRD2 r','DRD1 r','Δr','Nominal P'],496,True,8)
line(503)
for j,(idx,item) in enumerate(mm.iterrows()):
    if j==2:rect(12,503+2*13.5,W-24,13.5,soft)
    row(xt,[['Full M02','Shared genes only','CTX-only'][j],f'{int(item.n_genes):,}',val(item.r2),val(item.r1),val(item.delta),pval(item.p_delta)],510+13.5*j,False,8.25)
line(553,lw=.8)
label(12,565,'In C, two-sided t tests and Fisher intervals assess correlations. Dunn–Clark tests and Zou intervals assess Δr.',8.1)
label(12,578,'All CIs are unadjusted. In E, each P value tests Δr within the indicated gene set. All three scores use the same scaling rule.',8.1)
for ext in ('pdf','svg','png'):
    fig.savefig(args.out/('DRD2_Figure_S4.'+ext),dpi=170,facecolor='white')
