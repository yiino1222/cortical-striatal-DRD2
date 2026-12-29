"""Optional re-derivation from unpacked Striatum31_analysis folder, no direct identifiers exported."""
import sys,os
from pathlib import Path
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
D=Path(__file__).resolve().parent/'data';D.mkdir(exist_ok=True)
root=Path(sys.argv[1]).resolve()
os.chdir(root);sys.path.insert(0,str(root));sys.dont_write_bytecode=True
from transfer import *
from scipy.stats import t as student_t
panel=pd.read_csv('out/BICAN_reselected.csv')
assert len(panel)==31
ix=g.get_indexer(panel.gene);wg=panel.weight.values
assert min(ix)>=0
panel[['gene','weight']].to_csv(D/'STR.csv',index=False)
summary=[];points=[];contr=[]
def fig(tag,x,y,h,nref):
    xx=centered(x,h);yy=centered(y,h)
    a=test(x,y,h);assert abs(a['r']-nref)<1.e-8
    summary.append(dict(plot=tag,**a))
    # Export only residual pairs, ordered independently per scatterplot.
    points.append(pd.DataFrame({'plot':tag,'x':xx,'y':yy}).sort_values('x'))
for site in ['SEA','Green']:
    v=DATA(site);h=v['h'];A,B=wide(v)
    scoreA=centered(A[:,ix],h)@wg;scoreB=centered(B[:,ix],h)@wg
    y2,y1=v['Y'][:,1],v['Y'][:,3]
    if site=='SEA':
        f=centered(v['C'][:,ix],h)@wg
        sh=pairscore(A[:,ix],B[:,ix],h)@wg
        fig('frontal_shared',f,sh,h,.7134712955)
        fig('D2_RNA_SEA',scoreB,y2,h,.7767894047)
    else:
        assert len(h)==127
        t2=Atrack('D2')[:,0];t1=Atrack('D1')[:,1]
        fig('D2_RNA_Green',scoreB,y2,h,.7398698797)
        fig('D1_RNA_Green',scoreA,y1,h,-.2396517472)
        fig('D2_ATAC_Green',scoreB,t2,h,.3629110967)
        fig('D1_ATAC_Green',scoreA,t1,h,.3924500625)
        for tag,u,w0 in [('RNA',y2,y1),('ATAC',t2,t1)]:
            a0=dep(mat(res(c(scoreB,u,scoreA,w0),h)),len(h)-h.shape[1],(0,1),(2,3))
            contr.append(dict(contrast=tag,estimate=a0['delta'],lo=a0['lo'],hi=a0['hi'],p=a0['p']))
        a0=did(c(scoreB,scoreA,y2,y1,t2,t1),h)
        for k,z0 in zip(['interaction','bootlo','boothi','p'],[1.009060593,.6547463961,1.379469764,2.768199661e-6]):np.testing.assert_allclose(a0[k],z0,rtol=5e-7)
        df=len(h)-h.shape[1]-1
        assert df==90
        estimate=a0['interaction']
        margin=student_t.ppf(.975,df)*a0['se']
        np.testing.assert_allclose(a0['p'],2*student_t.sf(abs(estimate/a0['se']),df),rtol=1e-10)
        contr.append(dict(contrast='RNA_minus_ATAC',estimate=estimate,lo=estimate-margin,hi=estimate+margin,p=a0['p'],
                          df=df,jack_se=a0['se'],boot_n=5000,boot_lo=a0['bootlo'],boot_hi=a0['boothi']))
        rel=[]
        for k,dr,i in [('D2','DRD2',0),('D1','DRD1',1)]:
            for typ,x,y in [('RNA',GX(k,'0')[:,pg.get_loc(dr)],GX(k,'1')[:,pg.get_loc(dr)]),('ATAC',Atrack(k,'0')[:,i],Atrack(k,'1')[:,i])]:
                rel.append(dict(cell=k,readout=typ,**test(x,y,h)))
for name,df in [('points',pd.concat(points)),('correlations',pd.DataFrame(summary)),('contrasts',pd.DataFrame(contr)),('split',pd.DataFrame(rel))]:
    df.to_csv(D/(name+'.csv'),index=False,float_format='%.11g')
print(pd.DataFrame(summary))
print(pd.DataFrame(contr))
print(pd.concat(points).groupby('plot')[['x','y']].agg(['min','max']))
