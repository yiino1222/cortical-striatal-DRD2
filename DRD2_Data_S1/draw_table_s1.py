"""Check the rankings against all regional P values and draw Table S1 from Data S1.

Run from the extracted archive with Python, pandas, NumPy, ReportLab and
Liberation fonts. With a nonstandard font path, specify --fonts DIR.
"""
from argparse import ArgumentParser
from pathlib import Path

import numpy as np
import pandas as pd
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.styles import ParagraphStyle
from reportlab.platypus import Paragraph


def get_data(data):
    def load(fname):
        return pd.read_csv(data/fname, keep_default_na=False).set_index('gene')
    region = ['CaH','Pu','NAC']
    screen = load('gene_screen.csv.gz')
    assert len(screen) == 15277 and screen.index.is_unique
    positive = (screen[['delta_'+r for r in region]] > 0).all(axis=1)
    assert positive.sum() == 6378
    selected = screen.loc[positive].copy()
    selected['peak_p'] = selected[['p_'+r for r in region]].max(axis=1)
    selected = selected.sort_index().sort_values('peak_p',kind='stable').iloc[:31].copy()
    assert np.array_equal(selected['rank'], np.arange(1,32))
    np.testing.assert_allclose(selected.peak_p,selected.max_region_p,rtol=1e-9,atol=0)
    selected['weight'] = load('genes.csv').weight
    selected['module'] = load('cortical_membership.csv').module
    archived = load('STR_membership.csv')
    assert selected.index.equals(archived.index)
    assert np.array_equal(selected.module,archived.module)
    assert (selected.module == 'M02').sum() == 28
    for column in ['rank','max_region_p']+['delta_'+k for k in region]:
        np.testing.assert_allclose(selected[column],archived[column],rtol=1e-9,atol=0)
    np.testing.assert_allclose(np.linalg.norm(selected.weight),1.,rtol=1e-8)
    return selected


def render(data, outfile, fonts):
    for alias, name in [('LS','Sans-Regular'), ('LSB','Sans-Bold'),
                        ('LSI','Sans-Italic'), ('LSBI','Sans-BoldItalic'),
                        ('LR','Serif-Regular'), ('LRI','Serif-Italic'),
                        ('LRB','Serif-Bold'), ('LRBI','Serif-BoldItalic')]:
        fm.registerFont(TTFont(alias, str(fonts/f'Liberation{name}.ttf')))
    fm.registerFontFamily('LR', normal='LR', bold='LRB', italic='LRI', boldItalic='LRBI')
    W, H = 595.304, 841.89
    c=Canvas(str(outfile),pagesize=(W,H),pageCompression=1)
    c.setTitle('Table S1. Striatal gene selection and fixed weights')
    c.setAuthor('Yusuke Iino')
    L, R = 53.95, 541.2
    def line(x,y,s,f='LS',size=9.5,align='left'):
        c.setFillColorRGB(0,0,0)
        c.setFont(f,size)
        {'left':c.drawString,'right':c.drawRightString,'centre':c.drawCentredString}[align](x,H-y,s)
    def para(text,y,size=10.65,leading=13.6):
        sty=ParagraphStyle('text',fontName='LR',fontSize=size,leading=leading,
                           textColor=HexColor('#000000'),splitLongWords=0)
        block=Paragraph(text,sty)
        w,h=block.wrap(R-L,110)
        block.drawOn(c,L,H-y-h)
        return y+h
    def rect(x,y,w,h,col):
        c.setFillColor(HexColor(col))
        c.rect(x,H-y-h,w,h,fill=1,stroke=0)
    line(L,33.5,'Y. Iino','LRB',10)
    line(R,33.5,'Cortical transcription and striatal DRD2','LS',8.5,'right')
    rect(L,40.15,R-L,.5,'#8B9D9E')
    line(L,814.6,'Supplemental information','LS',8.5)
    line(R,814.6,'Table S1','LS',8.5,'right')
    line(L,80.85,'Table S1. Striatal gene selection and fixed weights','LSB',14.)
    y=para('Related to Figures 1 and 2. In each region, Δ<i>r</i> is the correlation of a gene with '
           '<i>DRD2</i> in D2 SPNs minus its correlation with <i>DRD1</i> in D1 SPNs. '
           'I ranked the 6,378 genes with positive Δ<i>r</i> in all three regions by '
           'their largest regional <i>P</i> value, from smallest to largest.',91.)
    y+=9
    rect(L,y,R-L,28.,'#BFDCD4')
    line(59.,y+17.2,'Rank','LSB',9.1)
    line(94.,y+17.2,'Gene','LSB',9.1)
    line(158.,y+17.2,'Module','LSB',9.1)
    for x,region in zip([252.,312.,363.],['Caudate','Putamen','NAc']):
        line(x,y+11.65,region,'LSB',9.1,'right')
        line(x-3.65,y+22.3,'Δ','LSB',9.1,'right')
        line(x,y+22.3,'r','LSBI',9.1,'right')
    line(437.5,y+17.2,'Maximum','LSB',9.1,'right')
    line(440.,y+17.2,'P','LSBI',9.1)
    line(535.5,y+17.2,'Weight','LSB',9.1,'right')
    y+=28.
    for gene,row in data.iterrows():
        rank=int(row['rank'])
        if rank%2:rect(L,y,R-L,17.35,'#EEF5F3')
        if row.module!='M02':rect(153.0,y,45.25,17.35,'#E5E3F0')
        ty=y+12.
        line(76.,ty,str(rank),'LS',9.5,'right')
        line(94.,ty,gene,'LSI')
        line(158.,ty,row.module)
        for x,col in zip([252.,312.,363.],['delta_CaH','delta_Pu','delta_NAC']):
            line(x,ty,format(row[col],'.3f'),'LS',9.5,'right')
        mantissa,exponent=format(row.peak_p,'.2e').split('e')
        assert int(exponent)<0
        line(434.5,ty,mantissa+' × 10','LS',9.5,'right')
        line(435.,ty-3.6,'−'+str(-int(exponent)),'LS',8.15)
        line(535.5,ty,format(row.weight,'.6f'),'LS',9.5,'right')
        y+=17.35
    rect(L,y,R-L,.5,'#8B9D9E')
    y=para('NAc, nucleus accumbens. Shading in the module column identifies the three genes outside M02 '
           '(the CTX set). Regional <i>P</i> values come from nominal two-sided Dunn–Clark tests. '
           'The maximum <i>P</i> value serves as a ranking statistic. Weights are the coefficients of '
           'the first principal component estimated in the caudate. Data S1 provides these values '
           'at higher precision.', y+9.,10.25,13.0)
    assert y<790
    c.showPage()
    c.save()


if __name__ == '__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('--data',type=Path,default=Path('data'))
    p.add_argument('--fonts',type=Path,default=Path('/usr/share/fonts/truetype/liberation'))
    p.add_argument('--out',type=Path,default=Path('Table_S1.pdf'))
    a=p.parse_args()
    render(get_data(a.data), a.out, a.fonts)
