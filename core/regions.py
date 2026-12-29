"""Evaluate regional contrasts using fixed 31-gene weights. Run in a prepared working directory."""
from pathlib import Path
import sys,os,itertools
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
D=Path.cwd()/'out'
import numpy as np,pandas as pd
import base as m
from inference import mat,dep,holm
from scipy import stats
S=m.S
data=pd.read_csv(D/'inputs.csv.gz').query('n>=20')
Y=pd.Series(m.SB[:,m.gi['DRD2']],index=S.index)
D1=pd.Series(m.SA[:,m.gi['DRD1']],index=S.index)
areas=['DFC','AnG','ITG','MTG','STG','V1C','FI','MEC','LEC']
core=areas[:6]
layers=['L23-IT','L4-IT','L5-IT','L6-IT']
panels={'BICAN_only':pd.read_csv('out/BICAN_reselected.csv')}
def base(i):
 s=S.loc[i];return m.c(s.age,s.male,s.pmi,s.grade,s.depth1,s.depth2)
def tc(u):return m.c(u.rin,u.xdepth)
def pair(a,b,y,h):
 t=m.compare(y,a,b,h)
 q=dep(mat(m.res(m.c(y,a,b),h)),len(h)-h.shape[1],(0,1),(0,2))
 return dict(n=len(h),rA=q['r'],rB=q['r_ref'],between=t['r_targets'],delta=t['diff'],lo=q['lo'],hi=q['hi'],p=t['p_diff'],p_dc=q['p'])
def save(d,k,by=None):
 f=pd.DataFrame(d)
 if by:
    f['q_BH']=f.groupby(by).p.transform(m.bh)
    f['p_Holm']=f.groupby(by).p.transform(holm)
 (D/'tables').mkdir(exist_ok=True)
 f.to_csv(D/'tables'/(k+'.csv'),index=False,float_format='%.10g')
 return f
A=[];T=[];G=[];C=[];R=[];F=[]
for layer in layers:
 vv={k:d.set_index('donor') for k,d in data[data.cell==layer].groupby('region') if len(d)>=20}
 valid=[k for k in areas if k in vv]
 for panel,w in panels.items():
    for which in (['31','M02'] if panel=='BICAN_only' else ['31']):
        tags=dict(panel=panel,layer=layer,score=which)
        def score(x,h):
            if which=='31':return m.z(m.res(x[w.gene].to_numpy(),h))@w.weight.to_numpy()
            return m.res(x.restM02.to_numpy(),h)
        for key in valid:
            i=S.index.intersection(vv[key].index)
            x=vv[key].loc[i];h=m.H(base(i),tc(x));s=score(x,h)
            z=m.test(s,Y.loc[i].to_numpy(),h)
            A.append(dict(**tags,area=key,**z,r_D1=m.R(s,D1.loc[i].to_numpy(),h),median_nuclei=x.n.median()))
        for a,b in itertools.combinations(valid,2):
            i=S.index.intersection(vv[a].index).intersection(vv[b].index)
            if len(i)<20:continue
            x=vv[a].loc[i];z=vv[b].loc[i]
            h=m.H(base(i),tc(x),tc(z))
            ds=pair(score(x,h),score(z,h),Y.loc[i].to_numpy(),h)
            T.append(dict(**tags,areaA=a,areaB=b,**ds))
        i=S.index
        for key in core:i=i.intersection(vv[key].index)
        XX=[vv[k].loc[i] for k in core];y=Y.loc[i].to_numpy()
        for mode in ['mean_tech','all_tech']:
            for j,k in enumerate(core):
                x=XX[j];rest=[u for j0,u in enumerate(XX) if j0!=j]
                h=m.H(base(i),tc(x),np.mean([m.z(tc(u)) for u in rest],axis=0)) if mode=='mean_tech' else m.H(base(i),*[tc(u) for u in XX])
                d=score(x,h);g=m.c(*[m.z(score(u,h)) for u in rest]).mean(1)
                G.append(dict(**tags,model=mode,area=k,**pair(d,g,y,h)))
                for what,var,xh in [('outside_DFC',g,h),('DFC',d,h),('DFC_given_outside',d,m.H(h,g)),('outside_given_DFC',g,m.H(h,d))]:
                    z=m.test(var,y,xh)
                    lab={'outside_DFC':'other5','DFC':'own','DFC_given_outside':'own_given_other5','outside_given_DFC':'other5_given_own'}[what]
                    C.append(dict(**tags,model=mode,area=k,term=lab,**z))
        h=m.H(base(i),*[tc(u) for u in XX])
        Z=m.c(*[m.z(score(u,h)) for u in XX])
        r=m.unit(m.res(y,h))@m.unit(Z)
        var=np.linalg.eigvalsh(np.corrcoef(Z.T))[-1]/6
        for j,k in enumerate(core):
            R.append(dict(**tags,area=k,**m.test(Z[:,j],y,h),PC1=var))
        a=m.H(h,Z.mean(1));b=m.H(h,Z)
        y1=m.res(y,a);y2=m.res(y,b);d1=b.shape[1]-a.shape[1];d2=len(i)-b.shape[1]
        f=((y1@y1-y2@y2)/d1)/(y2@y2/d2)
        F.append(dict(**tags,n=len(i),df1=d1,df2=d2,F=f,p=stats.f.sf(f,d1,d2),PC1=var,r_mean=m.R(Z.mean(1),y,h)))
by=['panel','layer','score']
A=save(A,'regions',by)
T=save(T,'pairs',by)
T2=save(T.query('areaA=="DFC"').drop(columns=['q_BH','p_Holm']),'DFC_vs_region',by)
G=save(G,'own_vs_other5',by+['model'])
C=save(C,'regional_components',by+['model','term'])
R=save(R,'joint_tech',by)
F=save(F,'beyond_mean',['panel','score'])
t='panel=="BICAN_only" and layer=="L23-IT"'
for x,cols in [(A,'area score n r p lo hi p_Holm'),(T2,'areaB score n rA rB delta lo hi p p_Holm'),(G.query('area=="DFC"'),'model score n rA rB between delta lo hi p'),(C.query('area=="DFC"'),'model score term n r lo hi p p_Holm')]:
 print(x.query(t)[cols.split()].round(5).to_string(index=False))
print(F.round(4).to_string(index=False))

# Family-wide cross-layer sensitivity analyses for all 6 fully covered L2/3 regions.
for table,file in [(C.query('term=="own_given_other5"'),'conditional_family'),(G,'direct_family')]:
 tt=table[table.panel.eq('BICAN_only')].copy()
 tt['holm_24']=tt.groupby(['score','model']).p.transform(holm)
 tt['holm_48']=tt.groupby('model').p.transform(holm)
 save(tt,file)
ts=T[T.panel.eq('BICAN_only')].copy()
ts['holm_across_layers']=ts.groupby('score').p.transform(holm)
save(ts,'pair_family')
# Refit nuisance terms, score scales and regional means on each donor deletion.
D0=[]
for layer in layers:
 reg=[data[(data.cell==layer)&(data.region==a)].set_index('donor') for a in core]
 i=S.index
 for u in reg:i=i.intersection(u.index)
 n=len(i);y=Y.loc[i].to_numpy()
 x=np.stack([u.loc[i,panels['BICAN_only'].gene].to_numpy() for u in reg])
 t=np.stack([tc(u.loc[i]) for u in reg])
 sizes=np.stack([np.log(u.loc[i].n.to_numpy()) for u in reg])
 w=panels['BICAN_only'].weight.to_numpy()
 for j in range(len(core)):
    def run(z,extra=False):
        others=[ii for ii in range(6) if ii!=j]
        A=m.c(base(i[z]),t[j,z],np.mean([m.z(t[b,z]) for b in others],axis=0))
        if extra:A=m.c(A,sizes[j,z],sizes[others][:,z].mean(0),np.log(S.loc[i[z]].n2))
        h=m.H(A)
        sc=m.c(*[m.z(m.z(m.res(b[z],h))@w) for b in x])
        T=sc[:,j];U=sc[:,others].mean(1)
        hh=m.H(h,U)
        return m.test(T,y[z],hh)
    z=np.arange(n);orig=run(z);aug=run(z,True)
    vals=np.array([run(np.delete(z,k))['r'] for k in z])
    se=vals.std()*np.sqrt(n-1)
    d0=C[(C.panel=='BICAN_only')&(C.layer==layer)&(C.score=='31')&(C.model=='mean_tech')&(C.area==core[j])&(C.term=='own_given_other5')]
    np.testing.assert_allclose(d0.r.item(),orig['r'],atol=1.e-8)
    D0.append(dict(layer=layer,area=core[j],n=n,r=orig['r'],p_base=orig['p'],loo_min=vals.min(),loo_max=vals.max(),jack_se=se,jack_p=2*stats.t.sf(abs(orig['r']/se),orig['df']),aug_r=aug['r'],aug_p=aug['p']))
dd=pd.DataFrame(D0);dd['p_base_H24']=holm(dd.p_base);dd['p_jack_H24']=holm(dd.jack_p);dd['p_aug_H24']=holm(dd.aug_p);save(dd,'conditional_checks')
print(dd[dd.area.isin(['MTG','DFC'])].round(4).to_string(index=False))
