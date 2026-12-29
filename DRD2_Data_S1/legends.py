"""Build the side-by-side review copy, and optionally update legends in an existing manuscript.
python legends.py  [path/to/DRD2_RNA_ATAC_Legends.docx output_path.docx]
"""
from pathlib import Path
from xml.sax.saxutils import escape
import io,re,sys,fitz
from reportlab.pdfgen import canvas
from reportlab.lib import colors
from reportlab.lib.styles import ParagraphStyle
from reportlab.platypus import Paragraph
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from matplotlib import font_manager
D=Path(__file__).resolve().parent
def parse():
    figs={}
    for ll in (D/'legends.txt').read_text(encoding='utf-8').splitlines():
        if not ll.strip(): continue
        if ll.startswith('#'):
            n,title=ll[1:].split('|')
            rows=[];figs[n]=(title,rows)
        else: rows.append(ll.split('|'))
    assert list(figs)==['1','2','3','4','S1','S2','S3']
    assert [''.join(r[0] for r in k[1]) for k in figs.values()]==['ABCDE','ABCDEFG','ABCDE','ABCDE','---','ABCD','ABCD']
    return figs
figs=parse()
pattern=re.compile(r'(?<!\w)(?:DRD[12345]|ADORA2A|CMKLR2|GABBR1|SCARB1|GRIN2B|ΔΔr|Δr|r|P|n|q)(?!\w)')
def tokens(t):
    last=0
    for m in pattern.finditer(t):
        yield (t[last:m.start()],False)
        yield (m.group(),True)
        last=m.end()
    yield (t[last:],False)
def xml(t):
    tx=''.join(('<i>'+escape(y)+'</i>' if ital else escape(y)) for y,ital in tokens(t) if y)
    sup='⁻⁰¹²³⁴⁵⁶⁷⁸⁹'
    return re.sub('['+sup+']+',lambda a:'<super>'+a.group().translate(str.maketrans(sup,'−0123456789'))+'</super>',tx)
def word(src,out):
    from docx import Document
    from docx.shared import Pt,RGBColor
    from docx.oxml.ns import qn
    doc=Document(src)
    bp=next(j for j,p in enumerate(doc.paragraphs) if p.text.startswith('Figure 1.'))
    anchor=next(j for j,p in enumerate(doc.paragraphs) if p.text.startswith('Exploratory results in the Menon cohort'))
    last=doc.paragraphs[anchor]
    for p in doc.paragraphs[bp:anchor]:p._element.getparent().remove(p._element)
    def addrun(p,t,bd=False):
        for s,italic in tokens(t):
            if s:
                rr=p.add_run(s);rr.italic=italic
                if bd:rr.bold=True
                rr.font.color.rgb=RGBColor(0,0,0)
    for f,(title,sections) in figs.items():
        pp=last.insert_paragraph_before(style='Heading 2')
        fmt=pp.paragraph_format
        fmt.page_break_before=f!='S2';fmt.keep_with_next=True
        fmt.space_before=Pt(10 if f=='S2' else 0);fmt.space_after=Pt(8)
        addrun(pp,'Figure '+f+'. '+title,True)
        for a,l,t in sections:
            pp=last.insert_paragraph_before(style='Normal')
            fmt=pp.paragraph_format;fmt.space_before=Pt(0)
            fmt.space_after=Pt(6 if f in ['S1','S2','2'] else 9)
            fmt.keep_together=True
            fmt.line_spacing=1.0 if f in ['S1','S2','2','S3'] else 1.1
            addrun(pp,('('+a+') ' if a!='-' else '')+l+'. ',True)
            addrun(pp,t)
            if f in ['2','S1','S2','S3']:
                for r in pp.runs:r.font.size=Pt(11)
    doc.save(out)
def reader():
    for style in ['Reg','Bd','It','BI']:
        prop=font_manager.FontProperties(family='Liberation Sans',weight='bold' if style in ['Bd','BI'] else 'normal',style='italic' if style in ['It','BI'] else 'normal')
        pdfmetrics.registerFont(TTFont('LS'+style,font_manager.findfont(prop)))
    pdfmetrics.registerFontFamily('LSReg',normal='LSReg',bold='LSBd',italic='LSIt',boldItalic='LSBI')
    def st(h,z,r=1.21):return ParagraphStyle('words',fontName='LSBd' if h else 'LSReg',fontSize=z,leading=z*r,textColor=colors.black,spaceBefore=0,spaceAfter=0,splitLongWords=False)
    result=fitz.open()
    for fi,(f,(name,rows)) in enumerate(figs.items()):
        drawing=fitz.open(D/f'artwork/Figure_{f}.pdf')
        # Variable height keeps the graphic and its own legend on one page.
        ratio=drawing[0].rect.height/drawing[0].rect.width
        W=1124;L=28;lw=575;x=640;rw=W-x-27
        lh=lw*ratio
        def layout(fs):
            elements=[]
            for a,l,t in rows:
                lab=Paragraph(xml(l),st(True,fs+0.55,1.15))
                body=Paragraph(xml(t),st(False,fs,1.25))
                hh=lab.wrap(rw-(11 if f.startswith('S') else 15),1500)[1]
                bh=body.wrap(rw,1500)[1]
                elements.append((a,lab,body,hh,bh))
            total=sum(item[3]+item[4]+3 for item in elements)
            return elements,total
        size=12.85
        while size>9.8:
            elements,bh=layout(size)
            if bh+(len(rows)-1)*10<max(lh,488)+27:break
            size-=.08
        H=max(lh,bh+(len(rows)-1)*10)+112
        gap=min(22,(H-112-bh)/(len(rows)-1))
        mem=io.BytesIO()
        c=canvas.Canvas(mem,pagesize=(W,H),initialFontName='LSReg')
        def txt(x,y,label,bold,sz):
            c.setFillColorRGB(0,0,0);c.setFont('LSBd' if bold else 'LSReg',sz);c.drawString(x,H-y,label)
        def rule(x,y,u,v,color,w):
            c.setStrokeColor(colors.HexColor(color));c.setLineWidth(w);c.line(x,H-y,u,H-v)
        head=16.6
        while pdfmetrics.stringWidth(name,'LSBd',head)>W-175:head-=.2
        txt(28,35,'Figure '+f,True,16.3)
        rule(119,19,119,38,'#218F8D',2)
        txt(138,35,name,True,head)
        rule(28,53,W-27,53,'#7c8d90',.72)
        rule(615,69,615,H-35,'#c6d1d3',.65)
        # Every letter appears in the same order as in the figure.
        cy=73
        for i,(a,l,b,hh,bt) in enumerate(elements):
            if a!='-':
                txt(x-16,cy+size*.91,'('+a+')',True,size+.45)
                l.drawOn(c,x+(10 if f.startswith('S') else 14),H-cy-hh)
            else:
                rule(x-12,cy+2,x-12,cy+size,'#24888e',2)
                l.drawOn(c,x,H-cy-hh)
            cy+=hh+3
            b.drawOn(c,x,H-cy-bt)
            cy+=bt
            if i<len(rows)-1:cy+=gap
        assert cy < H-27, (cy,H)
        c.showPage();c.save()
        src=fitz.open(stream=mem.getvalue(),filetype='pdf');page=result.new_page(width=W,height=H)
        page.show_pdf_page(page.rect,src,0)
        top=70+max(0,(H-108-lh)*.32)
        page.show_pdf_page(fitz.Rect(L,top,L+lw,top+lh),drawing,0)
        print('Fig',f,'type',round(size,2),'size',round(H),'remaining',round(H-cy))
    result.set_toc([[1,'Figure '+f+'. '+title,i+1] for i,(f,(title,_)) in enumerate(figs.items())])
    result.set_metadata({'title':'Cortical expression and striatal DRD2 RNA | Figures and legends'})
    result.save(D/'DRD2_Figures_with_Legends.pdf',garbage=4,deflate=True)
if __name__=='__main__':
    reader()
    if len(sys.argv)>2:word(sys.argv[1],sys.argv[2])
