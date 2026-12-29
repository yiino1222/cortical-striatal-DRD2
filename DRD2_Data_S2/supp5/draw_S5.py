"""Regenerate the supplementary figure from aggregate results only.
python draw_S5.py --swap ../gpcr --out .
"""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import ticker
from matplotlib.patches import Rectangle
root=Path(__file__).resolve().parent
ap=argparse.ArgumentParser()
ap.add_argument('--swap',type=Path,default=root.parent/'gpcr')

ap.add_argument('--out',type=Path,default=root)
args=ap.parse_args()
args.out.mkdir(parents=True,exist_ok=True)
read=lambda name:pd.read_csv(args.swap/(name+'.csv'))
allr=read('scores')
select=lambda a,x='target':a[(a.reference=='DRD1')&(a.exclusions==x)]
ss=select(allr).sort_values('rank_self_r_across_targets')
ff=select(read('focus_ranks'))
assert len(ss)==317 and len(ff)==886
assert ss.loc[ss.target=='DRD2','rank_self_r_across_targets'].item()==38
assert ss.loc[ss.target=='ADORA2A','target_rank'].item()==13

W,H=182*72/25.4,210*72/25.4
mpl.rcParams.update({'font.family':'Liberation Sans','font.size':8,'font.weight':'normal',
'text.color':'black','xtick.color':'black','ytick.color':'black','axes.labelcolor':'black',
'axes.edgecolor':'black','axes.linewidth':.55,'axes.spines.right':False,'axes.spines.top':False,
'xtick.major.size':2.3,'ytick.major.size':2.3,'xtick.major.width':.5,'ytick.major.width':.5,
'xtick.major.pad':2,'ytick.major.pad':2,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none',
'axes.unicode_minus':True,'svg.hashsalt':'drd2_s5'})
fig=plt.figure(figsize=(W/72,H/72),facecolor='white')
black='#000000';grid='#ccd3d5';soft='#e8f3f1';teal='#1f9e89';indigo='#414487';grey='#a4aeb2'
def label(x,y,s,sz=8,b=False,align='left',it=False):
    return fig.text(x/W,1-y/H,s,fontsize=sz,weight='bold' if b else 'normal',ha=align,va='center',color='black',fontstyle='italic' if it else 'normal')
def line(y,x=12,w=W-24,lw=.5,c=grey):
    fig.add_artist(mpl.lines.Line2D([x/W,(x+w)/W],[1-y/H]*2,lw=lw,color=c))
def bg(y,h,c=soft):
    fig.patches.append(Rectangle((12/W,1-(y+h)/H),(W-24)/W,h/H,transform=fig.transFigure,facecolor=c,edgecolor='none',zorder=-2))
def panel(x,y,p,t):
    label(x,y,p,12.5,True);label(x+17,y,t,10.2,True)
def box(x,y,w,h):
    return fig.add_axes([x/W,1-(y+h)/H,w/W,h/H])
def val(x):return f'{x:.3f}'.replace('-','−')
def point(ax,x,y,g):
    ax.plot(x,y,marker=('o' if g=='DRD2' else '^'),color=teal if g=='DRD2' else indigo,
        ls='none',ms=(6 if g=='DRD2' else 6.6),mec='white',mew=.6,zorder=5,clip_on=False)
def tag(ax,x,y,tx,ty,txt):
    ax.annotate(txt,(x,y),xytext=(tx,ty),textcoords='axes fraction',va='center',ha='left',size=8,
                arrowprops=dict(arrowstyle='-',lw=.6,color=black,shrinkB=3,shrinkA=2))
label(12,15,'Figure S5',10.5,True)
label(72,15,'Does choosing a GPCR as the target make it rank first?',12,True)
label(12,34,'I changed the target in D2 SPNs and kept DRD1 in D1 SPNs as the comparator. For each target I selected 31 genes',8.65)
label(12,46,'in BICAN and applied their weights to frontal L2/3 IT neurons in 40 SEA-AD donors. I correlated each cortical score',8.65)
label(12,58,'with 443 GPCR transcripts in caudate D2 SPNs from the same donors. Ranks run from most positive to most negative.',8.65)
line(70,lw=.9)
panel(12,85,'A','Rank within one cortical score')
panel(267,85,'B','Rank across 317 target–score pairs')
label(12,101,'Each line shows 443 correlations for one score.',8.5)
label(12,113,'The symbol marks the target used to select the genes.',8.5)
label(267,101,'For each score I kept only the correlation with its',8.5)
label(267,113,'own target. Each point represents one such pair.',8.5)
ax=box(40,132,200,110)
ay=box(295,132,200,110)
for a in (ax,ay):
    a.axhline(0,c=grey,lw=.55,ls=(0,(3,2)));a.set_ylabel('Partial r',size=8.2,labelpad=2)
ax.set_xscale('log')
ax.set(xlim=(.86,500),ylim=(-.67,.83),yticks=[-.5,0,.5])
ax.set_xticks([1,3,10,30,100,443],labels=['1','3','10','30','100','443'])
ax.xaxis.set_minor_locator(ticker.NullLocator())
ax.set_xlabel('Rank among 443 GPCRs (log scale)',size=8.2,labelpad=3)
for g,col in [('DRD2',teal),('ADORA2A',indigo)]:
    q=ff[ff.target==g].sort_values('rank')
    assert len(q)==443
    ax.plot(q['rank'],q.r,color=col,lw=1.3)
    d=q[q.receptor==g].iloc[0];point(ax,d['rank'],d.r,g)
    tag(ax,d['rank'],d.r,*((.16,.919) if g=='DRD2' else (.58,.85)),f"{g}   {int(d['rank'])}/443")
ay.set(xlim=(-4,323),ylim=(-.42,1.01),yticks=[-.25,0,.25,.5,.75,1.0])
ay.set_xticks([1,100,200,317])
ay.set_xlabel('Rank among 317 pairs',size=8.2,labelpad=3)
ay.scatter(ss.rank_self_r_across_targets,ss.target_r,s=4.2,color='#31688e',alpha=.75,lw=0)
for g in ['DRD2','ADORA2A']:
    d=ss[ss.target==g].iloc[0];pt=int(d.rank_self_r_across_targets)
    point(ay,pt,d.target_r,g)
    tag(ay,pt,d.target_r,*((.24,.86) if g=='DRD2' else (.51,.67)),f'{g}   {pt}/317')
line(276,lw=.5,c=grid)
def table(y,xs,vals,head=False,sz=8.5):
    for i,(x,s) in enumerate(zip(xs,vals)):
        label(x,y,s,sz,head,'left' if i==0 else 'right',i==0 and not head and vals[0] in ['DRD2','ADORA2A'])
x=[16,199,285,391,498]
table(290,x,['BICAN target','Top GPCR in A','Target r','Rank in A','Rank in B'],True)
line(299)
for j,gn in enumerate(['DRD2','ADORA2A']):
    r=ss.loc[ss.target==gn].iloc[0]
    if j==0:bg(300,17)
    table(308.5+j*17,x,[gn,r.winner,val(r.target_r),str(int(r.target_rank))+' / 443',str(int(r.rank_self_r_across_targets))+' / 317'])
line(335)
label(12,347,'The same DRD2 correlation ranks first for its score in A and 38th across pairs in B. Both panels use the first rule in C.',8.4)
line(360,lw=.8)
panel(12,376,'C','How often did the selected receptor rank first for its own score?')
label(12,393,'Of 443 GPCRs, 317 met the expression threshold in all three BICAN striatal regions. For each I recorded its rank',8.5)
label(12,405,'among the 443 GPCRs for its own score, as in A. I repeated this analysis excluding all tested GPCRs from the scores.',8.5)
heads=['Genes excluded from selection','First','Top ten','Median rank','DRD2 rank','ADORA2A rank']
xs=[16,197,256,324,400,499]
table(425,xs,heads,True,8.1)
line(434)
bg(435,18)
for i,(key,txt) in enumerate([('target','Target and DRD1–DRD5'),('all443','All 443 GPCRs and DRD1–DRD5')]):
    q=select(allr,key)
    row=[txt,str(int((q.target_rank==1).sum()))+'/317',str(int((q.target_rank<=10).sum()))+'/317',str(int(q.target_rank.median())),str(q[q.target=='DRD2'].target_rank.item())+'/443',str(q[q.target=='ADORA2A'].target_rank.item())+'/443']
    table(444+18*i,xs,row,False,8.4)
line(472)
label(12,487,'The target ranked first for 10 of 317 scores (3.2%) under each rule.',9.4,True)
label(12,503,'The first rule allowed other GPCRs to enter the score. For example, HRH2 was one of the 31 genes selected for',8.65)
label(12,515,'ADORA2A. When I excluded all 443 GPCRs and repeated selection, HRH2 still ranked first (r = 0.518) and ADORA2A',8.65)
label(12,527,'ranked 14th (r = 0.329). The original DRD2 score contained none of the 443 GPCRs and its gene list was unchanged.',8.65)
line(541,lw=.8)
label(12,554,'Circles mark DRD2 and triangles mark ADORA2A. Partial r refers to the correlation across donors after adjustment.',8.25)
label(12,566,'The counts include DRD2. The scores share donors and sometimes genes, so the frequencies are descriptive.',8.25)
label(12,578,'Figure 3E uses cortical coexpression modules to assess receptor ranks without the striatal selection step.',8.25)
for ext in ('pdf','svg','png'):
    fig.savefig(args.out/('DRD2_Figure_S5.'+ext),dpi=170,facecolor='white')
