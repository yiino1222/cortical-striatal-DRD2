"""Convenience driver for the published RNA comparisons from original model functions.

From the analysis directory, after pseudobulk.py, run python refit_s3.py.
The optional --plot-inputs switch generates sensitive intermediate residuals
locally in work/plot_inputs for Data S1 draw.py. Do not redistribute them.
"""
import argparse
from withinPD import frame, fit, single, evaluate, np, pd, out, Path

def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--plot-inputs', action='store_true')
    args=cli.parse_args()
    rows=[]
    for a in ('CING','MTG'):
        for label,k,check in [('basic',0,'base'),('technical',0,'technical'),
                              ('original',1,'base'),('orig_technical',1,'technical')]:
            d=frame('dem',pair=True,area=a,k=k,check=check)
            table,_,_=single(label,a,d,0,None)
            rows.extend(table)
            if args.plot_inputs and label=='basic':
                f=fit(d)
                private=Path('work/plot_inputs')
                private.mkdir(exist_ok=True,parents=True)
                pd.DataFrame(np.c_[f['x'],f['yy']],columns=['score','DRD2_D2','DRD1_D1']).to_csv(
                    private/(a+'.csv'),index=False,float_format='%.10g')
    pd.DataFrame(rows).to_csv(out/'within_PD.csv',index=False,float_format='%.9g')
    table=pd.DataFrame(evaluate('D1_D2','PD',pair=True))
    hit=table[table.target=='D2-minus-D1']
    assert len(hit)==1
    hit.to_csv(out/'interaction.csv',index=False,float_format='%.9g')
    print(hit[['n0','n1','interaction','se','df','low','high','p_HC3']].to_string(index=False))

if __name__=='__main__':
    main()
