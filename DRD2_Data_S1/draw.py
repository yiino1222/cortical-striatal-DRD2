"""Regenerate the four figures from the included plotting tables. Layout units are scaled to a width of 182 mm."""
from pathlib import Path
from html import escape
import os, math
import numpy as np, pandas as pd
from matplotlib import colormaps,font_manager,colors
from reportlab.pdfgen import canvas
from reportlab.lib.units import mm
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
D=Path(__file__).resolve().parent
out=D/'artwork'
out.mkdir(exist_ok=True)
def read(s):return pd.read_csv(D/'data'/(s+'.csv'))
for style in ['R','B','I','BI']:
    face=font_manager.FontProperties(family='Liberation Sans',weight='bold' if 'B' in style else 'normal',style='italic' if 'I' in style else 'normal')
    pdfmetrics.registerFont(TTFont(style,font_manager.findfont(face)))
# Serif italics distinguish gene labels containing uppercase I from digits and lowercase L.
for style in ['GI','GBI']:
    face=font_manager.FontProperties(family='Liberation Serif',weight='bold' if 'B' in style else 'normal',style='italic')
    pdfmetrics.registerFont(TTFont(style,font_manager.findfont(face)))
W=720;sc=182*mm/W
black='#000000';white='#ffffff';grid='#d8dddf';light='#eff2f3';ink='#545a5d'
def vir(v,f=0):
    return colors.to_hex(np.asarray(colormaps['viridis'](float(np.clip(v,0,1)))[:3])*(1-f)+f)
teal,blue,purple,lime,yellow=vir(.54),vir(.26),vir(.065),vir(.81),vir(.99)
d2,d1=teal,purple
joint=canvas.Canvas(str(D/'DRD2_Figures.pdf'),pagesize=(W*sc,780*sc),pageCompression=1,initialFontName="R")
joint.setTitle('Cortical gene expression and striatal DRD2 RNA in humans')
joint.setAuthor('')
def text(x,y,s,sz=11,ft='R',anchor='l',rot=0):
    s=str(s)
    w=pdfmetrics.stringWidth(s,ft,sz)
    off={'l':0,'c':-.5,'r':-1}[anchor]*w
    if rot==0 and (x+off<-.4 or x+off+w>W+.4):print('boundary',num,s,round(x+off),round(x+off+w))
    for c in cvs:
        c.saveState();c.translate(x,-y);c.rotate(rot);c.setFont(ft,sz);c.setFillColor(HexColor(black));c.drawString(off,-sz*.342,s);c.restoreState()
    if svg is not None:
        family='Liberation Serif,Times New Roman,serif' if ft.startswith('G') else 'Liberation Sans,Arial,sans-serif'
        st='font-weight="bold"' if 'B' in ft else ''
        it='font-style="italic"' if 'I' in ft else ''
        svg.append(f'<text transform="translate({x:.4f},{y:.4f}) rotate({-rot})" x="{off:.4f}" y="{sz*.342:.4f}" font-family="{family}" font-size="{sz}" {st} {it} fill="#000000">{escape(s)}</text>')
def line(x,y,u,v,c=grid,w=.8):
    for p in cvs:
        p.setStrokeColor(HexColor(c));p.setLineWidth(w);p.line(x,-y,u,-v)
    if svg is not None:svg.append(f'<line x1="{x:.3f}" y1="{y:.3f}" x2="{u:.3f}" y2="{v:.3f}" stroke="{c}" stroke-width="{w}"/>')
def rect(x,y,w,h,c):
    for p in cvs:
        p.setFillColor(HexColor(c));p.rect(x,-y-h,w,h,stroke=0,fill=1)
    if svg is not None:svg.append(f'<rect x="{x:.4f}" y="{y:.4f}" width="{w:.4f}" height="{h:.4f}" fill="{c}"/>')
def marker(x,y,c,r=3.7,kind='o',edge=white,ew=.7):
    points=[(x-r,y-r),(x+r,y-r),(x+r,y+r),(x-r,y+r)] if kind=='s' else [(x,y-1.24*r),(x+r*1.06,y),(x,y+1.24*r),(x-r*1.06,y)]
    if kind=='^':points=[(x,y-1.16*r),(x+r*1.12,y+.93*r),(x-r*1.12,y+.93*r)]
    for p in cvs:
        p.setFillColor(HexColor(c));p.setStrokeColor(HexColor(edge));p.setLineWidth(ew)
        if kind=='o':p.circle(x,-y,r,stroke=int(ew>0),fill=1)
        else:
            q=p.beginPath();q.moveTo(points[0][0],-points[0][1])
            for a,b in points[1:]:q.lineTo(a,-b)
            q.close();p.drawPath(q,stroke=int(ew>0),fill=1)
    if svg is not None:
        s=f'<circle cx="{x:.3f}" cy="{y:.3f}" r="{r}"' if kind=='o' else '<polygon points="'+' '.join(f'{a:.3f},{b:.3f}' for a,b in points)+'"'
        svg.append(s+f' fill="{c}" stroke="{edge}" stroke-width="{ew}"/>')
def start(n,h,title,sub):
    global num,cvs,svg,H,single
    num=n;H=h;svg=None
    single=canvas.Canvas(str(out/f'Figure_{n}.pdf'),pagesize=(W*sc,h*sc),pageCompression=1,initialFontName="R")
    single.setTitle(title);single.setAuthor('')
    joint.setPageSize(((W+48)*sc,(H+133)*sc));joint.saveState();joint.scale(sc,sc);joint.translate(24,H+133-74)
    cvs=[joint]
    text(2,-50,'Figure '+str(n),14,'B')
    text(79,-50,title,17.2,'B')
    text(2,-26,sub,11.4);line(2,-10,W-2,-10,ink,.9)
    single.scale(sc,sc);single.translate(0,H)
    cvs=[joint,single];svg=[f'<svg xmlns="http://www.w3.org/2000/svg" width="182mm" height="{182*H/W:.4f}mm" viewBox="0 0 {W} {H}"><title>{escape(title)}</title>']
    rect(0,0,W,H,white)
def end(t1,t2):
    global cvs,svg
    svg.append('</svg>');(out/f'Figure_{num}.svg').write_text('\n'.join(svg))
    single.showPage();single.save();cvs=[joint];svg=None
    line(2,H+6,W-2,H+6,ink,.7)
    text(2,H+21,t1,10.6);text(2,H+38,t2,10.6)
    joint.restoreState();joint.showPage()
def panel(x,y,l,s):
    text(x,y,l,18,'B');text(x+23,y+1,s,13.3,'B')
def fmt(num,d=3):return f'{num:.{d}f}'.replace('-','−')
def fmtp(p):return '<0.001' if p<.001 else fmt(p)
def tick(z):return ('%g'%z).replace('-','−')
def xlabel(x,y,label):text(x,y,label,11,'R','c')
def ylabel(x,y,label):text(x,y,label,11,'R','c',90)
def key(x,y,lab,col,k='o',e=white):
    marker(x,y,col,4,k,e,.6);text(x+9,y,lab,10.8)
def ticks(x,y,w,h,xx,yy,xs,ys,sz=10.2):
    line(x,y,x,y+h,black,.9);line(x,y+h,x+w,y+h,black,.9)
    for v in xs:
        t=xx(v);line(t,y+h,t,y+h+3,black,.8);text(t,y+h+12,tick(v),sz,'R','c')
    for v in ys:
        t=yy(v);line(x-3,t,x,t,black,.8);text(x-6,t,tick(v),sz,'R','r')
def scatter(x,y,w,h,k,label,tar='DRD2_D2',ytitle=None,show_n=False):
    a=read(k);X=a.score;Y=a[tar];r=X.corr(Y);col=d2 if tar=='DRD2_D2' else d1
    text(x,y-16,label+(f' (n = {len(X)})' if show_n else ''),10.6 if show_n else 10.5,'B')
    text(x+w,y-16,'r = '+fmt(r),10.6,'R','r')
    xx=lambda t:x+(t+4.15)/8.3*w;yy=lambda t:y+(4.15-t)/8.3*h
    line(x,yy(0),x+w,yy(0),grid,.75);line(xx(0),y,xx(0),y+h,grid,.75)
    for a,b in zip(X,Y):
        assert abs(a)<4 and abs(b)<4
        marker(xx(a),yy(b),vir(.54 if tar=='DRD2_D2' else .065,.21),2.55 if len(X)>80 else 3.05,'o',white,.42)
    line(xx(min(X)),yy(r*min(X)),xx(max(X)),yy(r*max(X)),vir(.43 if tar=='DRD2_D2' else .02),1.95)
    ticks(x,y,w,h,xx,yy,[-4,-2,0,2,4],[-4,-2,0,2,4] if ytitle else [])
    if ytitle:ylabel(x-27,y+h/2,ytitle)
def forest(x,y,w,rows,step,bounds,ts,lw,rw,head='Δr  [95% CI]',short=False,sz=10.8,centertitle='',nd=2):
    a=x+lw;b=x+w-rw;bot=y+step*(len(rows)-1)+step*.56
    xx=lambda t:a+(t-bounds[0])/(bounds[1]-bounds[0])*(b-a)
    text(b+11,y-20,head,sz,'B')
    if centertitle:text((a+b)/2,y-20,centertitle,sz,'B','c')
    for t in ts:
        u=xx(t);line(u,y-step*.50,u,bot,ink if not t else grid,1 if not t else .65)
        text(u,bot+11,tick(t),10,'R','c')
    line(a,bot,b,bot,black,.8)
    for i,(label,r,lo,hi,col,*opt) in enumerate(rows):
        assert lo>=bounds[0] and hi<=bounds[1],(label,lo,hi,bounds)
        t=y+step*i
        text(x,t,label,sz)
        line(xx(lo),t,xx(hi),t,col,1.95)
        for k in (lo,hi):line(xx(k),t-3,xx(k),t+3,col,.95)
        marker(xx(r),t,col,4,'o' if col!=purple else 's')
        text(b+11,t,fmt(r,nd)+'  ['+fmt(lo,nd)+', '+fmt(hi,nd)+']',sz)
        if opt:text(x+w,t,opt[0],sz,'R','r')
    return bot
def cbar(x,y,w,mn,mx,vals,fade=0):
    for j in range(120):rect(x+j*w/120,y,w/120+.12,8,vir(j/119,fade))
    for t in vals:
        u=x+w*(t-mn)/(mx-mn);line(u,y+8,u,y+10.5,black,.55);text(u,y+18,tick(t),9.9,'R','c')
def arr(x,y,z):
    line(x,y,z,y,ink,1.2);line(z-5,y-3.7,z,y,ink,1.2);line(z-5,y+3.7,z,y,ink,1.2)
# Extra vector primitives for the donor-matching and gene-ranking diagrams.
def curve(x,y,k,path,fill='none',edge=ink,width=1):
    commands=[];p0=[]
    for op,*coords in path:
        co=[(x if j%2==0 else y)+k*q for j,q in enumerate(coords)]
        commands.append(op+' '+' '.join(f'{v:.3f}' for v in co))
        p0.append((op,[v if j%2==0 else -v for j,v in enumerate(co)]))
    for c in cvs:
        c.saveState();c.setLineWidth(width);c.setLineJoin(1);c.setLineCap(1)
        if fill!='none':c.setFillColor(HexColor(fill))
        if edge!='none':c.setStrokeColor(HexColor(edge))
        p=c.beginPath()
        for op,args in p0:getattr(p,{'M':'moveTo','C':'curveTo','L':'lineTo','Z':'close'}[op])(*args)
        c.drawPath(p,stroke=int(edge!='none'),fill=int(fill!='none'));c.restoreState()
    svg.append('<path d="'+' '.join(commands)+f'" fill="{fill}" stroke="{edge}" stroke-width="{width}" stroke-linecap="round" stroke-linejoin="round"/>')
def brain(x,y,k):
    # Schematic lateral view, rostral to the left. A cutaway indicates striatal sampling.
    def p(data,*a):curve(x,y,k,data,*a)
    p([('M',73,59),('C',80,73,77,81,87,91),('L',100,91),('C',94,84,90,72,93,62),('Z',)],'#e5e9eb','#636b6e',1)
    p([('M',84,66),('C',79,79,89,87,102,85),('C',114,84,124,76,118,65),('C',105,56,94,59,84,66),('Z',)],'#dfe6e8','#636b6e',1)
    for i in range(4):
        p([('M',88+i*2,71+i*3),('C',95+i*2,75+i*3,111,72+i*3,116-i,69+i*3)],'none','#8b979a',.65)
    p([('M',11,63),('C',4,62,1,55,3,48),('C',0,40,5,31,11,28),('C',10,21,19,14,26,14),('C',30,6,40,6,46,7),('C',52,1,66,0,73,5),('C',80,1,92,6,95,11),('C',102,10,111,15,114,22),('C',122,23,129,32,128,38),('C',136,48,134,58,128,62),('C',125,71,117,71,110,69),('C',102,75,92,75,85,72),('C',73,74,63,81,52,76),('C',44,78,35,74,34,66),('C',26,63,18,67,11,63),('Z',)],'#f3f5f5','#566367',1.1)
    p([('M',4,48),('C',1,40,6,31,12,29),('C',12,20,20,15,27,15),('C',32,7,40,7,46,8),('C',51,4,55,4,59,4),('C',56,14,63,13,58,22),('C',54,28,53,35,49,40),('C',41,44,34,48,29,55),('C',25,61,21,65,12,62),('C',5,61,3,55,4,48),('Z',)],(vir(.065,.68) if num==2 else vir(.32,.7)),'none',0)
    for r0 in [[(12,28),(24,26,23,34,33,29),(41,24,42,17,53,18)],[(5,48),(11,45,17,37,28,41),(34,43,39,38,42,34)],[(26,14),(37,14,34,19,41,20)],[(13,56),(17,51,21,49,29,50)],[(60,4),(54,11,64,14,59,22),(54,28,55,35,50,39)],[(71,6),(65,10,72,17,68,23),(65,29,61,31,62,36)],[(35,66),(34,56,44,49,58,48),(75,47,72,35,86,35)],[(88,10),(78,14,86,25,73,28)],[(95,11),(101,20,89,24,91,30),(93,36,101,34,103,40)],[(114,22),(106,25,109,36,118,36),(125,35,127,42,129,45)],[(43,66),(53,52,65,59,77,51),(83,46,88,43,92,43)],[(52,76),(55,66,65,66,78,62),(89,58,94,60,99,53)],[(85,72),(89,64,97,70,105,59),(111,49,102,44,116,44)],[(111,69),(107,63,113,57,120,58),(126,58,128,53,128,50)]]:
        p([('M',*r0[0])]+[('C',*a) for a in r0[1:]],'none','#819094',.78)
    p([('M',38,45),('C',39,31,55,25,71,29),('C',86,32,89,42,81,51),('C',74,58,63,57,56,59),('C',46,62,35,56,38,45),('Z',)],'#ffffff','#a4afb1',.68)
    p([('M',45,42),('C',43,38,49,31,60,31),('C',71,30,80,36,82,41),('C',73,33,62,35,58,39),('C',53,45,47,47,45,42),('Z',)],vir(.47),vir(.4),.65)
    p([('M',56,49),('C',57,44,68,38,74,41),('C',83,46,67,53,57,52),('Z',)],vir(.63),vir(.42),.65)
    p([('M',46,47),('C',47,43,54,44,54,49),('C',55,54,47,55,46,47),('Z',)],vir(.81),vir(.49),.65)
# Render exponents as separate positioned text for cross-platform font support.
original_text=text
def text(x,y,s,sz=11,ft='R',anchor='l',rot=0):
    if '⁻' not in str(s):return original_text(x,y,s,sz,ft,anchor,rot)
    a,rest=s.split('⁻');sup='⁰¹²³⁴⁵⁶⁷⁸⁹'
    i=0
    while i<len(rest) and rest[i] in sup:i+=1
    power='−'+''.join(str(sup.index(c)) for c in rest[:i])
    runs=[(a,sz,0),(power,sz*.78,-sz*.415),(rest[i:],sz,0)]
    width=sum(pdfmetrics.stringWidth(t,ft,h) for t,h,_ in runs)
    x-=width*{'l':0,'c':.5,'r':1}[anchor]
    for t,h,off in runs:
        if t:original_text(x,y+off,t,h,ft)
        x+=pdfmetrics.stringWidth(t,ft,h)
def prob(p):
    if p>=.001:return fmt(p)
    m,e=f'{p:.2e}'.split('e')
    return m+' × 10'+str(int(e)).translate(str.maketrans('-0123456789','⁻⁰¹²³⁴⁵⁶⁷⁸⁹'))
def stplot(x,y,w,h,k,lab,tar,yl=None):
    t=read(k);X=t.score;Y=t[tar];r=X.corr(Y)
    a=tab.loc[k];p=a.p_r2 if tar=='DRD2_D2' else a.p_r1
    assert abs(r-(a.r2 if tar=='DRD2_D2' else a.r1))<1e-7
    text(x+w/2,y-32,lab,11.9,'B','c')
    text(x+w/2,y-15,'r = '+fmt(r)+'     P = '+prob(p),10.85,'R','c')
    xx=lambda t:x+(t+4.12)/8.24*w;yy=lambda t:y+(4.12-t)/8.24*h
    line(x,yy(0),x+w,yy(0),grid,.75);line(xx(0),y,xx(0),y+h,grid,.75)
    for a,b in zip(X,Y):
        assert abs(a)<4 and abs(b)<4
        marker(xx(a),yy(b),vir(.54 if tar=='DRD2_D2' else .065,.17),2.68 if len(X)>80 else 3.02,'o',white,.46)
    line(xx(min(X)),yy(r*min(X)),xx(max(X)),yy(r*max(X)),vir(.4 if tar=='DRD2_D2' else .02),1.85)
    ticks(x,y,w,h,xx,yy,[-4,-2,0,2,4],[-4,-2,0,2,4] if yl else [])
    if yl:ylabel(x-29,y+h/2,yl)
def selection_step(x,n,col,heading):
    rect(x,169,48,20,vir(col,.84))
    text(x+24,179,['Screen','Retain','Select'][n-1],10.65,'B','c')
    text(x+58,179,heading,12,'B')
tab=read('estimates').query('predictor=="panel"').set_index('area')
start(1,948,'A cortical expression score tracks striatal DRD2 RNA across donors',
      'Each donor contributed frontal layer 2/3 intratelencephalic (IT) neurons and striatal spiny projection neurons (SPNs).')
panel(4,14,'A','Donor-matched human single-nucleus RNA sequencing')
brain(5,35,.86)
line(32,52,56,35,blue,1);line(56,35,137,35,blue,1);marker(32,52,blue,3.4)
line(61,74,104,95,teal,1);line(104,95,137,95,teal,1);marker(61,74,teal,3.4)
text(144,36,'Frontal cortex',12,'B')
text(144,53,'L2/3 IT neurons',11.3)
text(144,69,'STR score (31 genes)',11.3)
text(144,94,'Striatum',12,'B')
text(144,110,'DRD2 in D2 SPNs and DRD1 in D1 SPNs',11.1)
line(361,32,361,119,grid,.85)
text(382,37,'BICAN',12.4,'B');text(434,37,'140 donors',11.4)
text(382,55,'Select genes in three striatal regions and fit caudate weights.',11.1)
line(388,67,388,85,ink,1.05);line(384,80,388,85,ink,1.05);line(392,80,388,85,ink,1.05)
text(402,76,'Keep the same 31 genes and weights',10.95,'B')
text(382,98,'SEA-AD',12.4,'B');text(438,98,'40 donors',11.4)
text(382,115,'Test the frontal score against each donor’s caudate RNA.',11.1)
line(4,130,716,130)
panel(4,148,'B','Gene selection in BICAN and association with striatal DRD2')
selection_step(6,1,.1,'15,277 eligible genes')
text(6,201,'For each gene and region, compare',11.05)
text(6,217,'r(gene, DRD2) in D2 SPNs with',11.05)
text(6,233,'r(gene, DRD1) in D1 SPNs.',11.05)
arr(191,179,219)
selection_step(233,2,.36,'6,378 genes')
text(233,201,'Keep genes with a larger D2 r in all',11.05)
text(233,217,'three regions. Rank by the largest P',11.05)
text(233,233,'for the correlation difference, lowest first.',11.05)
arr(433,179,466)
selection_step(481,3,.57,'Top 31 genes (STR)')
text(481,201,'At rank 31, the largest P was 7.39 × 10⁻⁷.',11.05)
text(481,217,'Use the first principal component of shared',11.05)
text(481,233,'caudate D1 and D2 RNA to set weights.',11.05)
line(4,249,716,249)
for j,(code,title) in enumerate([('CaH','Caudate head'),('Pu','Putamen'),('NAC','Nucleus accumbens')]):
    stplot(36+j*239,297,193,108,code,title+f' (n = {int(tab.loc[code].n)})','DRD2_D2','DRD2 in D2 SPNs (SD)' if not j else None)
xlabel(370,435,'Frontal L2/3 IT STR score (SD)')
text(360,452,'BICAN donors contributed to selection. Scatterplot P values test partial r = 0 and are descriptive after selection.',10.45,'I','c')
line(4,465,716,465)
panel(4,484,'C','Frontal STR score in SEA-AD')
se=read('SEA');ww=read('genes')
assert np.allclose(np.corrcoef(se[ww.gene].values@ww.weight.values,se.score)[0,1],1)
text(6,506,'Score = standardised sum of 31 weighted RNA values',10.95,'B')
text(6,521,'Each column is one donor. Multiply each L2/3 IT gene',10.95)
text(6,536,'z-score by its fixed BICAN weight before summing.',10.95)
text(70,557,'Lower score',10.5);text(308,557,'Higher score',10.5,'R','r');arr(139,557,238)
for i,gene in enumerate(ww.gene):
    y=569+i*10.83
    text(62,y+5.4,gene,10.7,'GI','r')
    for j,val in enumerate(se[gene]):rect(72+5.9*j,y,5.93,10.87,vir((val+2)/4))
text(5,921,'RNA (SD)',10.75);cbar(72,917,236,-2,2,[-2,-1,0,1,2])
panel(332,484,'D','Caudate receptor RNA in SEA-AD (n = 40)')
for j,key0 in enumerate(['DRD2_D2','DRD1_D1']):
    stplot(366+j*194,544,149,125,'SEA',['DRD2 in D2 SPNs','DRD1 in D1 SPNs'][j],key0,'Receptor RNA (SD)' if not j else None)
xlabel(538,701,'Frontal L2/3 IT STR score (SD)')
line(334,720,716,720)
panel(332,744,'E','Difference between paired correlations')
text(336,771,'Δr = r(score, DRD2 in D2 SPNs) − r(score, DRD1 in D1 SPNs)',11.4)
rows=[]
for i,(k,lab0) in enumerate(zip(['CaH','Pu','NAC','SEA'],['BICAN caudate','BICAN putamen','BICAN accumbens','SEA-AD caudate'])):
    a=tab.loc[k];rows.append((lab0,a.delta,a.lo_delta,a.hi_delta,blue if i<3 else teal,prob(a.p_delta)))
text(335,804,'Cohort and site',10.6,'B');text(714,804,'P',10.6,'B','r')
forest(335,824,379,rows,26.4,(-.05,1.13),[0,.5,1],101,173,sz=10.6,centertitle='Δr')
end('Each point in B and D and each column in C represents one donor. Values are standardised residuals. BICAN samples overlap by region.',
    'P values are nominal and two-sided. SEA-AD was excluded from fitting. The decision to prioritise this panel was retrospective.')

regions=['DFC','AnG','ITG','MTG','STG','V1C']
rn=['Frontal','Angular gyrus','Inferior temporal','Middle temporal','Superior temporal','Primary visual']
layers=['L23-IT','L4-IT','L5-IT','L6-IT']
def heat(x,y,tab,lo,hi):
    for j,lab in enumerate(['L2/3 IT','L4 IT','L5 IT','L6 IT']):
        text(x+102+j*60+29.2,y,lab,10.9,'B','c')
    for i,k in enumerate(regions):
        yy=y+12+i*24
        text(x,yy+11.5,rn[i],10.9)
        for j,lay in enumerate(layers):
            val=tab.query('area==@k and layer==@lay').r.item()
            xx=x+102+j*60
            rect(xx,yy,58.5,22.6,vir((val-lo)/(hi-lo),.465))
            text(xx+29.25,yy+11.3,fmt(val),11.3,'B','c')
r0=read('regions')
ct=read('regional_components').query('model=="mean_tech" and score=="31"')
# Figure 2. Separate screens, overlap statistics and non-overlapping cortical scores.
start(2,995,'One cortical module contains 28 of the 31 striatal genes',
      'I clustered cortical genes without striatal RNA and compared each module with genes selected in the striatum.')
ol=read('enrichment').query('universe=="all_joint"').sort_values('module')
b2=ol[ol.module=='M02'].iloc[0]
map31=read('STR_membership').sort_values('rank')
permut=pd.read_csv(D/'permutation/joint_overlap_draws.csv.gz')
null=permut.query('draw>0').max_overlap.to_numpy();np2=(sum(null>=b2.observed)+1)/(len(null)+1)
assert len(null)==9999 and b2.observed==28 and sum(null>=28)==30 and np.isclose(np2,.0031)
spl=pd.read_csv(D/'split/disjoint_results.csv').query('background=="all_eligible" & closest_M02')
assert list(spl.D)==[25,17] and (spl.shared_donors==0).all()
# Panel 2A. The brain and the network are schematics. The donor counts, cluster counts
# and the 31 marks below are the observations in the analysis tables.
def donor_symbol(x,y,left,right=None):
    # One human glyph per category. A split colour denotes a paired donor.
    if right is None:right=left
    curve(x,y,1,[('M',0,-1.5),('C',-4,-1.5,-6,0,-6,5),('L',-6,6),('L',0,6),('Z',)],left,'none',0)
    curve(x,y,1,[('M',0,-1.5),('C',4,-1.5,6,0,6,5),('L',6,6),('L',0,6),('Z',)],right,'none',0)
    marker(x,y-5.5,left,3.2,'o',white,0)
    if left!=right:curve(x,y,1,[('M',0,-8.7),('C',4.3,-8.7,4.3,-2.3,0,-2.3),('Z',)],right,'none',0)
def arrow_2a(x,y,right,col):
    line(x,y,right-3,y,col,1.25)
    curve(right,y,1,[('M',-6,-3.6),('L',0,0),('L',-6,3.6),('Z',)],col,'none',0)
def eight_groups(x,y):
    # Eight small node groups stand for the Louvain communities. The geometry is illustrative.
    centres=[(-18,-11),(-5,-16),(9,-11),(20,-3),(-20,5),(-8,0),(-5,14),(10,9)]
    for a,b in [(0,1),(0,4),(1,2),(1,5),(2,3),(2,5),(3,7),(4,5),(5,6),(6,7),(5,7)]:
        u,v=centres[a];w,z=centres[b]
        line(x+u,y+v,x+w,y+z,'#b6bdbe',.8)
    for i,(u,v) in enumerate(centres):
        color=vir([.42,.04,.22,.60,.73,.38,.6,.18][i])
        n=[5,5,4,4,4,4,3,3][i]
        nodes=[(u+5.1*math.cos(a+i*1.7),v+4.7*math.sin(a+i*1.7)) for a in np.arange(n)*(math.pi*2/n)]
        for j,(wx,wy) in enumerate(nodes):
            a,b=nodes[(j+1)%n]
            line(x+wx,y+wy,x+a,y+b,color,.67)
            line(x+u,y+v,x+wx,y+wy,color,.71)
        for a,b in nodes:marker(x+a,y+b,color,1.96,'o',white,.37)
        marker(x+u,y+v,color,2.15,'o',white,.42)
panel(4,12,'A','Two gene screens in BICAN')
donor_symbol(332,12,purple,teal);text(345,12,'140 donors with both tissues',11.4,'B')
text(518,12,'+',13,'B','c')
donor_symbol(544,12,purple);text(556,12,'4 donors with cortex only',11.4,'B')
line(4,26,716,26,grid,.72)
brain(4,51,.77)
for (px,py,bx,by,c0) in [(24,67,65,38,purple),(53,84,83,132,teal)]:
    line(px,py,bx,by,c0,1.15);line(bx,by,115,by,c0,1.15)
    marker(px,py,c0,3.8,'o',white,.8)
for y0,cc,name,detail,genes in [
 (39,purple,'Cortex   ·   144 donors','DLPFC L2/3 IT neurons','11,674 genes (≥ 1 CPM in ≥ 80%)'),
 (100,teal,'Striatum   ·   140 donors','D1 and D2 SPNs in 3 regions','15,277 eligible genes')]:
    text(123,y0,name,12.3,'B')
    text(123,y0+16.2,detail,10.8)
    text(123,y0+32.4,genes,10.8)
    arrow_2a(285,y0+16,302,cc)
    arrow_2a(525,y0+16,541,cc)
line(123,85,714,85,grid,.66)
text(312,39,'Cluster cortical genes by coexpression',11.45,'B')
text(312,55.2,'Up to 25 neighbours per gene, r ≥ 0.30.',10.8)
edge_label='Louvain clustering, edge weight = r'
text(312,71.4,edge_label,10.8)
text(312.45+pdfmetrics.stringWidth(edge_label,'R',10.8),66.7,'4',8.7)
text(312,100,'Larger D2 correlation in all 3 regions',11.45,'B')
text(312,116.2,'r(gene, DRD2) in D2 > r(gene, DRD1) in D1',10.45)
text(312,132.4,'Rank 6,378 genes by largest P, lowest first.',10.8)
eight_groups(577,56)
text(616,47,'8 modules',12.8,'B')
text(616,65,'At least 40 genes',10.9)
for j in range(len(map31)):
    a,b=divmod(j,8)
    marker(553.5+6.64*b,105.6+a*7.15,teal,2.65,'o',white,0)
text(616,107,'STR set',12.8,'B')
text(616,125,'Top 31 genes',10.9)
line(4,151,716,151)
panel(4,169,'B','STR genes in each cortical module')
panel(370,169,'C','28 of 31 STR genes belong to the CTX set')
for x0,tt,al in [(6,'Module','l'),(126,'All genes','r'),(153,'STR genes in module','l'),(345,'Count','r')]:text(x0,194,tt,10.65,'B',al)
for i,a in enumerate(ol.itertuples()):
    t=214+17.4*i;isctx=a.module=='M02';ft='B' if isctx else 'R'
    if isctx:rect(5,t-8.5,346,17,vir(.58,.865))
    text(8,t,'M02   CTX set' if isctx else a.module,11.15,ft)
    text(125,t,f'{a.full_size:,}',10.9,ft,'r')
    line(152,t,311,t,'#d9ddde',.66)
    for j in range(a.observed):marker(154.5+j*5.65,t,purple if isctx else teal,2.31,'o',white,0)
    text(345,t,a.observed,11.2,ft,'r')
text(6,359,'Each dot represents one STR gene. Modules are ordered by size.',10.55)
text(6,375,'M02 contains the most STR genes. I call it the CTX set.',10.65)
text(374,192,'Observed overlap',10.9,'B');text(500,192,'Expected by size',10.9,'B');text(714,192,'Enrichment',10.9,'B','r')
text(374,211,'28  (90.3%)',13.2,'B');text(500,211,fmt(b2.expected,2)+' genes',13.2,'B');text(714,211,fmt(b2.fold,2)+'×',13.2,'B','r')
text(374,231,'One-sided Fisher test, 8 modules',10.85)
text(714,231,'Adjusted P = '+prob(b2.p_bonferroni8),10.85,'B','r')
x,y,w,h=399,258,305,65
cnt=np.bincount(null,minlength=32)
xx=lambda t:x+(t-3.5)/(31.5-3.5)*w
yy=lambda t:y+h-h*t/1100
for z0 in [500,1000]:line(x,yy(z0),x+w,yy(z0),grid,.65)
for z0 in range(4,32):
    u=xx(z0-.5);v=xx(z0+.5);t=yy(cnt[z0])
    rect(u+.47,t,v-u-.94,y+h-t,vir(.26,.25) if z0<28 else teal)
line(xx(28),y-2,xx(28),y+h,black,1.25)
text(xx(28)-5,255,'Observed 28',10.3,'B','r')
ticks(x,y,w,h,xx,yy,[5,10,15,20,25,30],[0,500,1000],9.75)
text(400,248,'Permutations',10.3)
text(551,351,'Largest overlap with any of 8 modules after reselecting 31 genes',10.1,'R','c')
text(374,375,'30 of 9,999 draws had 28 or more genes',11,'B')
text(714,375,'P = '+fmt(np2,4),11.2,'B','r')
line(4,390,716,390)
panel(4,407,'D','Internal check in BICAN   ·   Separate donor groups for the two screens')
for i,(d0,nctx,nstr,over,expt) in enumerate([('Split 1',58,82,25,4.74),('Split 2',86,58,17,4.96)]):
    x=6+366*i
    text(x,430,d0,11.25,'B')
    text(x+44,430,f'Cortex {nctx} donors  /  striatum {nstr} donors',10.9)
    for j in range(31):
        rect(x+j*5.75,443,4.4,9.2,purple if j<over else (grid if i or j<30 else white))
    text(x+187,448,f'{over}/{30+i} shared',11.2,'B');text(x+344,448,f'{expt:.2f} expected',10.65,'R','r')
text(6,471,'Purple marks STR genes in the closest CTX module. The two reselected STR lists had only three genes in common.',10.65)
line(4,484,716,484)
panel(4,501,'E','Cortical scores from non-overlapping gene sets in SEA-AD')
marker(12,526,teal,4.25);text(24,526,'STR score   ·   31 genes',12.25,'B')
marker(378,526,purple,4.25,'s');text(390,526,'CTX-only score   ·   2,414 − 28 = 2,386 genes',12.25,'B')
text(6,546,'Weight cortical RNA z-scores by the fixed caudate coefficients.',10.8)
text(372,546,'Exclude the 28 shared genes and average scaled cortical RNA.',10.8)
for ji,ki in enumerate(['31','M02']):
    x=6+ji*366;heat(x,569,r0[r0.score==ki],.30,.75)
    text(x,739,'Partial r',10.8);cbar(x+102,735,235,.30,.75,[.3,.45,.60,.75],.465)
text(360,770,'Colour shows the partial correlation with DRD2 RNA in caudate D2 SPNs across 38–40 donors.',10.95,'B','c')
line(4,784,716,784)
# 4. RNA and ATAC use the same 127 Green caudate donors throughout.
qdir=D/'caudate'/'data'
green=lambda nm:pd.read_csv(qdir/(nm+'.csv'))
pts=green('points')
est=green('correlations').set_index('plot')
con=green('contrasts').set_index('contrast')
within=green('within_class').set_index('contrast')
reli=green('split').set_index(['cell','readout'])
assert np.isclose(within.loc['D2'].delta-within.loc['D1'].delta,con.loc['RNA_minus_ATAC'].estimate)
def multiscatter(x,y,w,h,k,col,name,yl,xl):
    a=pts[pts['plot']==k]
    st=est.loc[k]
    x0=a.x.to_numpy();y0=a.y.to_numpy()
    assert len(x0)==st.n and abs(np.corrcoef(x0,y0)[0,1]-st.r)<1e-7
    assert max(abs(x0))<4.01 and max(abs(y0))<4.01
    fx=lambda v:x+(v+4.09)/8.18*w
    fy=lambda v:y+(4.09-v)/8.18*h
    text(x+w/2,y-33,name,12.5,'B','c')
    text(x+w/2,y-15,'r = '+fmt(st.r)+'     P = '+prob(st.p),11.1,'R','c')
    line(x,fy(0),x+w,fy(0),grid,.7);line(fx(0),y,fx(0),y+h,grid,.7)
    for u,v in zip(x0,y0):marker(fx(u),fy(v),col,2.8 if st.n>50 else 3.4,'o',white,.55)
    line(fx(x0.min()),fy(st.r*x0.min()),fx(x0.max()),fy(st.r*x0.max()),col,2)
    ticks(x,y,w,h,fx,fy,[-4,-2,0,2,4],[-4,-2,0,2,4] if yl else [],10.5)
    if yl:ylabel(x-27,y+h/2,yl)
    xlabel(x+w/2,y+h+32,xl)

panel(4,802,'F','SEA-AD   ·   Frontal scores and caudate DRD2')
panel(370,802,'G','SEA-AD   ·   Cortical and caudate STR scores')
sea=read('estimates').query('area=="SEA"').set_index('predictor')
cmp=read('score_comparison').iloc[0]
text(6,823,'L2/3 IT neurons    ·    40 donors    ·    D2 SPNs',11.15)
text(372,823,'Same 40 donors    ·    Cortical and local associations',11.15)
for x0,lab0,anc in [(6,'Score','l'),(75,'Adjust for','l'),(177,'Partial r','c'),(229,'r  [95% CI]','l'),(355,'P','r')]:
    text(x0,844,lab0,10.5,'B',anc)
for xc,wide0 in [(177,86)]:
    for q0 in [-.4,0,.4,.8]:
        v=xc+(q0-.25)/1.3*wide0
        line(v,856,v,932,ink if q0==0 else grid,.84 if q0==0 else .65)
        text(v,942,tick(q0),9.55,'R','c')
line(5,894,355,894,grid,.6)

def mini_ci(xc,width,t,r,lo,hi,color,shape):
    xp=lambda z:xc+(z-.25)/1.3*width
    line(xp(lo),t,xp(hi),t,color,1.85)
    for b in [lo,hi]:line(xp(b),t-3,xp(b),t+3,color,.9)
    marker(xp(r),t,color,3.85,shape)
for j,(k,l0,other) in enumerate([('panel','STR','—'),('rest_M02','CTX-only','—'),('panel_given_M02','STR','CTX-only'),('M02_given_panel','CTX-only','STR')]):
    a=sea.loc[k];r=a.r2;col=teal if j%2==0 else purple;mk='o' if j%2==0 else 's'
    lo,hi=np.tanh(np.arctanh(r)+np.array([-1.,1.])*1.959964/np.sqrt(29-int(j>=2)))
    t=864+j*20
    marker(10,t,col,3.8,mk);text(19,t,l0,10.7);text(75,t,other,10.5)
    mini_ci(177,86,t,r,lo,hi,col,mk)
    text(226,t,fmt(r,3)+' ['+fmt(lo,2)+', '+fmt(hi,2)+']',10.5)
    text(355,t,fmtp(a.p_r2),10.5,'R','r')
text(6,960,'Correlation between frontal scores',11.1);text(355,960,'r = '+fmt(cmp.r_between),11.1,'B','r')
text(6,978,'CTX-only minus STR before adjustment',10.6);text(355,978,'Δr = '+fmt(cmp.delta_M02_minus_31)+'     P = '+fmt(cmp.P_two_sided),10.8,'R','r')

for j,(tag,lab0,yl,xl) in enumerate([('frontal_shared','Shared caudate STR','D1 + D2 score','Frontal L2/3 IT STR'),('D2_RNA_SEA','Caudate D2 SPNs','DRD2 RNA','Caudate D2 STR')]):
    multiscatter(403+177*j,873,130,79,tag,blue if j==0 else teal,lab0,yl,xl)
end('Of 11,592 jointly eligible genes, 2,396 belonged to CTX. In split 1, 30 of the 31 reselected STR genes were eligible in cortex.',
    'G shows standardised residuals. The left plot uses shared D1 and D2 expression in the caudate. The right plot uses only caudate D2 SPNs.')

# 3. Receptor ranking, expression comparators, paired contrasts, bootstrap stability.
start(3,1063,'DRD2, CMKLR2 and GABBR1 track the cortical M02 score',
      'I ranked 1,087 receptor genes in caudate D2 SPNs by signed correlation with the frontal L2/3 IT score in 40 SEA-AD donors.')
panel(4,16,'A','Receptor expression and cortical association')
panel(372,16,'B','GPCRs with expression similar to DRD2')
key(46,44,'Other receptors',vir(.24,.56));key(154,44,'GPCRs',teal);key(236,44,'DRD2',yellow,'d',black)
key(438,44,'STR score',teal);key(552,44,'CTX-only score',purple,'s')
rank=read('receptors');g=rank[rank.GPCR==1]
x,y,w,h=48,68,291,162
xx=lambda v:x+(np.log10(v)+2.32)/6.22*w
yy=lambda r:y+(1.03-r)/1.75*h
line(x,yy(0),x+w,yy(0),ink,.7)
for d,co in [(rank[rank.GPCR==0],vir(.22,.57)),(g,vir(.56,.13))]:
    for a in d.itertuples():
        assert x<=xx(a.CPM)<=x+w and y<yy(a.r)<y+h
        marker(xx(a.CPM),yy(a.r),co,1.85,'o',white,.16)
ticks(x,y,w,h,xx,yy,[.01,.1,1,10,100,1000],[-.6,-.3,0,.3,.6,.9])
xlabel(x+w/2,y+h+33,'Median expression in D2 SPNs (CPM)');ylabel(9,y+h/2,'Partial r with STR score')
for nm,tx,ty in [('SCARB1',182,89),('GRIN2B',316,81),('DRD2',252,70)]:
    a=rank[rank.gene==nm].iloc[0];u=xx(a.CPM);v=yy(a.r)
    line(tx+5 if nm=='SCARB1' else tx,ty+6,u,v,black,.85)
    text(tx,ty,nm,10.7,'BI','c')
    if nm=='DRD2':marker(u,v,yellow,4.4,'d',black,1.05)
    else:marker(u,v,black,2.8,'o',white,.5)
matched=g[g.fold.between(.5,2)].sort_values('r',ascending=False)
x,y,w,h=434,64,271,166;xx=lambda t:x+(t+.26)/1.02*w
rect(382,y,325,h/8,vir(.86,.79))
for z in [-.2,0,.2,.4,.6]:
    line(xx(z),y,xx(z),y+h,ink if z==0 else grid,.8);text(xx(z),y+h+12,tick(z),10.2,'R','c')
line(x,y+h,x+w,y+h,black,.8)
for j,a in enumerate(matched.itertuples()):
    t=y+(j+.5)*h/8
    text(427,t,a.gene,11.1,'I' if j else 'BI','r')
    line(xx(a.r),t,xx(a.r_M02),t,ink,1.4)
    marker(xx(a.r),t,teal,4.3)
    marker(xx(a.r_M02),t,purple,3.7,'s')
xlabel(x+w/2,y+h+33,'Partial r with cortical score')
test=rank.loc[rank.gene=='DRD2'].iloc[0]
assert len(rank)==1087
text(6,290,'Highest signed correlations across 1,087 receptor genes',10.9,'B')
text(6,308,'GRIN2B  0.646        SCARB1  0.612        DRD2  0.597',10.9)
text(382,290,'DRD2 after BH correction across 1,087 receptor genes',10.9,'B')
key(386,308,'STR score   q = '+fmt(test.BH_zero),teal)
key(565,308,'CTX-only   q = '+fmt(test.BH_M02_zero,4),purple,'s')
line(4,326,716,326)
panel(4,348,'C','Dopamine receptor and cell-type comparisons')
text(6,376,'Reference correlation',11,'B');text(131,376,'DRD2 in D2 SPNs, r = 0.597',11)
dopa=read('dopamine');rows=[]
for a in dopa.itertuples():
    rows.append((a.gene+' in '+a.cell,a.delta,a.lo,a.hi,teal if a.cell=='D2' else purple,fmt(a.p_Holm5,4)))
text(6,407,'Comparator',10.5,'B')
text(360,407,'Holm P',10.7,'B','r')
forest(6,427,354,rows,29,(-.22,1.42),[0,.5,1],74,160,sz=10.75,centertitle='Signed Δr')
text(6,593,'Δr is the reference correlation minus the comparator.',11)
text(6,612,'For DRD2 alone, the cell-type contrast CI includes zero.',11)
panel(380,348,'D','Stability of the GPCR ranking')
text(382,376,'DRD2 rank across 5,000 donor bootstrap samples',11)
bs=read('bootstrap')
# Bar labels sit on white to keep all data text black and readable.
for j,(n,a) in enumerate(zip(['STR score','CTX-only score'],bs.itertuples())):
    y=427+j*75;z=[0,a.boot_fraction_first,a.boot_fraction_top10,1]
    text(382,y-19,n,11.3,'B')
    text(709,y-19,f'Top 10 in {100*z[2]:.1f}%',11.1,'R','r')
    for b,(lo,hi,col) in enumerate(zip(z[:-1],z[1:],[purple,teal,vir(.9)])):
        rect(382+328*lo,y-3,328*(hi-lo)-.9,21,col)
        text(382+328*(hi+lo)/2,y+30,f'{(hi-lo)*100:.1f}%',10.3,'R','c')
for x0,lab,col in [(387,'First',purple),(463,'2nd–10th',teal),(571,'Below 10th',vir(.9))]:key(x0,565,lab,col,'s')
text(382,593,'The median rank was second for both scores.',11)
text(382,612,'The STR score placed DRD2 first in 31.8% of samples.',11)
# Independently score the eight cortical modules without any evaluated GPCR.
# Each row displays all 443 partial correlations, signed and on a common scale.
scan=read('module_gpcr_scan')
overview=read('module_overview').sort_values('module').reset_index(drop=True)
comp=read('M02_secondary_comparisons').set_index('comparator')
assert len(scan)==3544 and len(overview)==8 and len(comp)==442
assert (scan.groupby('module').gene.nunique()==443).all()
assert set(scan.gene)==set(g.gene)
assert (overview.source_genes-overview.excluded_gpcr==overview.retained_genes).all()
assert overview[overview.module=='M02'].retained_genes.item()==2366
target=scan[(scan.module=='M02')&(scan.gene=='DRD2')].iloc[0]
runner=comp.loc['CMKLR2']
assert target.rank_signed_in_module==1 and target.rank_signed_overall==11
assert scan[(scan.module=='M02')&(scan.gene=='CMKLR2')].rank_signed_in_module.item()==2
np.testing.assert_allclose(np.tanh(np.arctanh(target.r)+np.array([-1,1])*1.959963984540054/np.sqrt(29)),[target.lo95,target.hi95])
line(4,630,716,630)
panel(4,649,'E','Cortical coexpression modules scored without striatal gene selection')
text(6,669,'I excluded the 443 tested GPCRs from each cortical score.',11)
text(712,669,'Ranks run from the most positive to the most negative r.',10.85,'R','r')
selected=scan.query("module == 'M02' and r > 0 and q_BH_3544 < 0.05").sort_values('rank_signed_in_module')
hits=selected.gene.tolist()
assert hits==['DRD2','CMKLR2','GABBR1']
assert overview.loc[overview.module.isin(['M05','M08']),'leading_gene'].tolist()==['OR52I1','OR52I1']
# Symbols are separated vertically, preserving each association's exact horizontal position.
styles=[(teal,'o',-5.85),(purple,'s',0),(vir(.83),'^',5.85)]
for xpos,lab,align in [(6,'Module','l'),(91,'Genes','r'),(245,'Partial r across 443 GPCRs','c'),(712,'Top GPCR','r')]:
    text(xpos,697,lab,10.85,'B',align)
text(512,686,'Rank within each module',10.85,'B','c')
for qx,nm,(colour,sym,_) in zip([435,510,591],hits,styles):
    marker(qx-(24 if nm=='DRD2' else 31),701,colour,3.5,sym,white,.45)
    text(qx+5,701,nm,10.95,'BI','c')
line(4,711,716,711,ink,.65)
top=723;step=21.0
rect(4,top+step/2,712,step,vir(.56,.87))
x0,x1=104,388
mx=lambda r:x0+(r+.85)*(x1-x0)/1.8
floor=top+step*7.5
for v0 in [-.8,-.4,0,.4,.8]:
    p0=mx(v0)
    line(p0,712,p0,floor,ink if v0==0 else grid,.65)
    line(p0,floor,p0,floor+3,black,.7)
    text(p0,floor+11,tick(v0),10.5,'R','c')
line(x0,floor,x1,floor,black,.7)
offset_rng=np.random.default_rng(934)
for i,ms in overview.iterrows():
    ys=top+step*i;mod=ms.module
    row=scan[scan.module==mod].sort_values('rank_signed_in_module')
    assert row.gene.iloc[0]==ms.leading_gene
    assert np.isclose(row[row.gene=='DRD2'].r.item(),ms.DRD2_r)
    off=offset_rng.uniform(-.265,.265,len(row))*step
    ft='B' if mod=='M02' else 'R'
    for hidx,val0 in enumerate(row.itertuples()):
        if val0.gene in hits:continue
        u=mx(val0.r)
        assert x0<=u<=x1
        marker(u,ys+off[hidx],vir(.27,.65),1.04,'o',white,0)
    for qx,nm,(colour,sym,dy) in zip([435,510,591],hits,styles):
        t0=row.loc[row.gene==nm].iloc[0]
        marker(mx(t0.r),ys+dy,colour,3.12,sym,white,.47)
        text(qx,ys,str(t0.rank_signed_in_module),11.2,ft,'c')
    text(7,ys,mod,11.1,ft)
    text(91,ys,f'{ms.retained_genes:,}',11.1,ft,'r')
    text(712,ys,ms.leading_gene,11.5,'GBI' if mod=='M02' else 'GI','r')
line(4,903,716,903)
text(6,920,'Three GPCRs correlated positively with M02 at BH q < 0.05 across all 3,544 tests',12.5,'B')
# Keep tests against zero and tests against the observed correlation of DRD2 separate.
for xh,lab,al in [(7,'GPCR','l'),(160,'Partial r','c'),(248,'r  [95% CI]','l'),(410,'BH q','c'),(462,'Δr (DRD2 − GPCR)  [95% CI]','l'),(712,'Nominal P','r')]:
    text(xh,942,lab,10.85,'B',al)
line(5,952,714,952,ink,.67)
fmap=lambda r:84+152*(r-.2)/.7
for v in [.2,.4,.6,.8]:
    xh=fmap(v);line(xh,954,xh,1018,grid,.65)
    line(xh,1018,xh,1021,black,.7)
    text(xh,1029,fmt(v,1),10.25,'R','c')
line(84,1018,236,1018,ink,.75)
line(442,933,442,1017,grid,.75)
for pos,(s0,(colour,sym,_)) in enumerate(zip(selected.itertuples(),styles)):
    wy=964+21*pos
    text(7,wy,s0.gene,11.4,'BI')
    line(fmap(s0.lo95),wy,fmap(s0.hi95),wy,ink,1.7)
    for v in [s0.lo95,s0.hi95]:line(fmap(v),wy-3.6,fmap(v),wy+3.6,ink,1)
    marker(fmap(s0.r),wy,colour,4.1,sym,white,.7)
    text(248,wy,f'{fmt(s0.r)}  [{fmt(s0.lo95)}, {fmt(s0.hi95)}]',11.15)
    text(410,wy,fmt(s0.q_BH_3544,4),11.15,'R','c')
    if pos==0:
        text(462,wy,'Reference',11)
        text(712,wy,'—',11,'R','r')
    else:
        cc=comp.loc[s0.gene]
        assert np.isclose(cc.delta,target.r-s0.r)
        text(462,wy,f'{fmt(cc.delta)}  [{fmt(cc.lo95)}, {fmt(cc.hi95)}]',11.15)
        text(712,wy,fmt(cc.p_two_sided),11.15,'R','r')
text(6,1049,'The q values test each correlation against zero. The P values compare each correlation with that of DRD2.',11)
end('Module scores exclude all 443 tested GPCRs. M02 retained 2,366 genes. The M02–DRD2 pair ranked 11th among all 3,544 signed correlations.',
    'All intervals are unadjusted. Differences use unrounded correlations. A high rank does not establish a significant difference between receptors.')
start(4,758,'The D2–D1 contrast is larger for RNA than for locus accessibility',
    'Green cohort    ·    Paired caudate RNA and ATAC from 127 donors, including 61 controls and 66 donors with alcohol use disorder.')
panel(4,15,'A','Test local STR scores against receptor RNA and chromatin accessibility in each cell type')
for i,(k,col) in enumerate([('D2',teal),('D1',purple)]):
    x=6+366*i
    rect(x,36,345,64,vir(.52 if i==0 else .05,.93))
    rect(x,36,3,64,col)
    text(x+12,53,k+' spiny projection neurons',11.9,'B')
    text(x+12,75,'Local STR score',11.7,'B')
    text(x+12,90,'31 genes in '+k+' SPNs',10.5)
    line(x+121,82,x+140,82,ink,1.1);line(x+140,69,x+140,92,ink,1.1)
    line(x+140,69,x+153,69,ink,1.1);line(x+140,92,x+153,92,ink,1.1)
    text(x+161,69,'DR'+k+' RNA',11.55,'B')
    text(x+161,91,'ATAC at the DR'+k+' locus',11.55,'B')
text(6,118,'I applied the same BICAN weights to D2 and D1 SPNs separately. Each point in B and C represents one donor.',11.25)
line(4,133,716,133)
panel(4,151,'B','D2 SPNs   ·   DRD2')
panel(370,151,'C','D1 SPNs   ·   DRD1')
for i,(k,col) in enumerate([('D2',teal),('D1',purple)]):
    x=6+i*366
    for j,ass in enumerate(['RNA','ATAC']):
        tag=k+'_'+ass+'_Green'
        multiscatter(x+31+167*j,212,145,143,tag,col,['Receptor RNA','Locus ATAC'][j],'Receptor measure (SD)' if j==0 else None,k+' STR score (SD)')
    a=within.loc[k]
    text(x+2,412,'RNA minus ATAC',11.35,'B')
    text(x+347,412,'Difference = '+fmt(a.delta)+'   ['+fmt(a.lo)+', '+fmt(a.hi)+']',11.4,'B','r')
    text(x+2,430,'Unadjusted 95% CI',10.9)
    text(x+347,430,'Holm P = '+prob(a.holm_jack_2),11.15,'R','r')
line(4,446,716,446)
panel(4,464,'D','How much does the D2–D1 difference change between assays?')
text(6,486,'Δr = r in D2 SPNs − r in D1 SPNs for each assay.',11.65,'B');text(714,486,'ΔΔr = Δr for receptor RNA − Δr for locus ATAC.',11.65,'B','r')
for u,lab,anc in [(6,'Comparison','l'),(311,'Difference in r','c'),(473,'Estimate  [95% CI]','l'),(713,'P','r')]:
    text(u,510,lab,11.25,'B',anc)
xp=lambda v:178+(v+.36)/1.87*266
for q in [-.25,0,.25,.5,.75,1.,1.25,1.5]:
    line(xp(q),523,xp(q),602,ink if q==0 else grid,1 if q==0 else .65)
    text(xp(q),614,tick(q),10.4,'R','c')
line(178,602,444,602,black,.8)
for j,(k,lab0) in enumerate([('RNA','Δr   ·   Receptor RNA'),('ATAC','Δr   ·   Locus ATAC'),('RNA_minus_ATAC','ΔΔr   ·   RNA minus ATAC')]):
    a=con.loc[k];t=534+j*27
    col=blue if j<2 else teal
    ft='B' if j==2 else 'R'
    text(6,t,lab0,11.7,ft)
    line(xp(a.lo),t,xp(a.hi),t,col,2)
    for v in [a.lo,a.hi]:line(xp(v),t-3.5,xp(v),t+3.5,col,1)
    marker(xp(a.estimate),t,col,4.6,'o' if j<2 else 's')
    text(473,t,fmt(a.estimate)+'  ['+fmt(a.lo)+', '+fmt(a.hi)+']',11.6,ft)
    text(713,t,prob(a.p),11.6,ft,'r')
line(4,630,716,630)
panel(4,649,'E','ATAC measurements have lower split-half correlations than receptor RNA')
line(362,666,362,743,grid,.85)
for j,k in enumerate(['D2','D1']):
    x=6+366*j
    text(x+6,672,k+' SPNs',11.3,'B')
    text(x+140,672,'Split-half r',11.1,'B','c')
    text(x+234,672,'r  [95% CI]',11.1,'B')
    xx=lambda z:x+62+(z+.2)/1.25*162
    for z0 in [0,.5,1]:
        line(xx(z0),689,xx(z0),731,ink if z0==0 else grid,.75)
        text(xx(z0),742,tick(z0),10.1,'R','c')
    for i,ass in enumerate(['RNA','ATAC']):
        a=reli.loc[(k,ass)]
        y=697+i*25
        text(x+6,y+0.5,ass,11.15)
        col=teal if not j else purple
        line(xx(a.lo),y,xx(a.hi),y,col,1.8)
        for b in [a.lo,a.hi]:line(xx(b),y-3,xx(b),y+3,col,.9)
        marker(xx(a.r),y,col,4.2,'o' if i==0 else 's')
        text(x+234,y,fmt(a.r)+'  ['+fmt(a.lo,2)+', '+fmt(a.hi,2)+']',11.0)
end('Cross-assay differences in B–D use jackknife standard errors and a t approximation. All 95% intervals are unadjusted.',
    'B and C report Holm-adjusted P values for the two differences. Low ATAC reproducibility limits inference about regulation.')

joint.save()

# S1 is exported separately from the four main figures.
joint=canvas.Canvas(str(D/'DRD2_Figure_S1.pdf'),pagesize=(W*sc,540*sc),pageCompression=1,initialFontName='R')
joint.setAuthor('');joint.setTitle('Figure S1. Matched gene sets test the specificity of the STR score')
start('S1',395,'Matched gene sets test the specificity of the STR score',
      'Related to Figure 2. Do the 31 selected genes correlate more strongly with caudate DRD2 than other, similar sets of 31 genes?')
text(6,17,'Frontal L2/3 IT score versus DRD2 RNA in caudate D2 SPNs',13.55,'B')
text(714,17,'SEA-AD    n = 40 donors',11.8,'B','r')
text(6,42,'For each of the 31 genes, draw a replacement from the same coexpression module and retain the original weight.',11.5)
text(6,60,'Match on expression, gene length, residual variability, GC content and strength of module membership.',11.5)
rr=read('matched_sets').r.to_numpy();ro=sea.loc['panel'].r2
x,y,w,h=58,120,404,176
bs,ed=np.histogram(rr,bins=np.arange(.44,.751,.01))
assert bs.sum()==9999
mx=int(np.ceil(bs.max()/200))*200
xx=lambda t:x+(t-.44)/.31*w; yy=lambda t:y+h-t/mx*h
for t in range(300,mx+1,300):line(x,yy(t),x+w,yy(t),grid,.6)
# A bin spans the observed r. Its two pieces are deliberately kept in one bar.
for l,m,b in zip(ed[:-1],ed[1:],bs):
    rect(xx(l)+.37,yy(b),xx(m)-xx(l)-.74,y+h-yy(b),vir(.30,.24))
line(xx(ro),y-7,xx(ro),y+h,black,1.55)
text(xx(ro),y-19,'Observed r = '+fmt(ro),11.5,'B','c')
ticks(x,y,w,h,xx,yy,[.45,.50,.55,.60,.65,.70,.75],[0,300,600,900,1200],10.9)
xlabel(x+w/2,332,'Partial correlation of each cortical score with caudate DRD2')
ylabel(12,y+h/2,'Number of matched gene sets')
line(487,110,487,309,grid,.85)
for j,(label0,num0) in enumerate([('Observed STR score',f'r = {fmt(ro)}'),('Mean of 9,999 matched sets',f'r = {fmt(rr.mean())}'),('Sets at or above the observed r','5,911 of 9,999  (59.1%)'),('One-sided empirical P',fmt(cmp.P_matched_upper))]):
    text(510,123+49*j,label0,11.35)
    text(510,142+49*j,num0,13.7,'B')
line(5,353,715,353)
text(6,375,'The observed correlation was typical of equally sized gene sets matched for cortical coexpression and gene properties.',11.75,'B')
end('Each bar counts sets in a bin of width 0.01. The line marks the observed STR correlation. The empirical P uses a plus-one correction.',
    'The empirical P compares the selected genes with matched sets. A separate test of zero correlation appears in Figure 1D.')
joint.save()


# Supplementary Figure S2
joint=canvas.Canvas(str(D/'DRD2_Figure_S2.pdf'),pagesize=(W*sc,680*sc),pageCompression=1,initialFontName='R')
joint.setAuthor('');joint.setTitle('Figure S2. Regional comparisons and sensitivity of gene overlap')
start('S2',540,'Regional comparisons and sensitivity of gene overlap',
      'Panels A–C use SEA-AD cortical scores. Panel D tests the overlap of genes selected from BICAN striatum and cortex.')
panel(4,16,'A','Frontal versus other cortical areas')
text(6,40,'STR score and caudate DRD2 in 40 donors',11.25,'B')
text(6,57,'Compare frontal L2/3 IT with the mean of the other five areas.',11.0)
lab=['Frontal','Other five, mean','Frontal given mean','Mean given frontal']
cd=ct.query('area=="DFC" and layer=="L23-IT"').set_index('term')
rows=[]
for j,k in enumerate(['own','other5','own_given_other5','other5_given_own']):
    a=cd.loc[k];rows.append((lab[j],a.r,a.lo,a.hi,teal if j%2==0 else blue,fmtp(a.p)))
text(349,84,'P',10.7,'B','r')
forest(6,104,343,rows,24,(-.32,.82),[-.3,0,.3,.6],103,150,'r  [95% CI]',sz=10.6,centertitle='Partial r')
a=read('own_vs_other5').query('model=="mean_tech" and score=="31" and area=="DFC" and layer=="L23-IT"').iloc[0]
text(6,221,'Frontal minus other five, before mutual adjustment',11,'B')
text(6,239,f'Δr = {fmt(a.delta)}   (95% CI {fmt(a.lo)} to {fmt(a.hi)})     P = {fmt(a.p)}',11)
panel(370,16,'B','Regional associations after adjustment')
text(372,40,'STR score and caudate DRD2',11.25,'B')
text(372,57,'Adjust each area for the other five in the same IT subclass.',11.0)
heat(372,83,ct[ct.term=='own_given_other5'],-.4,.6)
text(372,252,'Partial r',10.8);cbar(474,248,231,-.4,.6,[-.4,-.2,0,.2,.4,.6],.465)

line(4,281,716,281)
panel(4,300,'C','Frontal STR and CTX-only scores')
panel(319,300,'D','Sensitivity of the 28-gene overlap')
text(6,324,'SEA-AD L2/3 IT neurons in 40 donors',11.45,'B')
s=read('SEA');X=s.score;Y=s.M02;corr=X.corr(Y)
x,y,w,h=45,364,224,130
xx=lambda t:x+(t+3.85)/7*w;yy=lambda t:y+(2.8-t)/6.65*h
line(x,yy(0),x+w,yy(0),grid,.75);line(xx(0),y,xx(0),y+h,grid,.75)
for a,b in zip(X,Y):marker(xx(a),yy(b),vir(.29,.18),3.2,'o',white,.55)
line(xx(min(X)),yy(corr*min(X)),xx(max(X)),yy(corr*max(X)),blue,1.7)
ticks(x,y,w,h,xx,yy,[-3,-2,-1,0,1,2,3],[-3,-2,-1,0,1,2])
xlabel(x+w/2,527,'STR score (SD)');ylabel(9,y+h/2,'CTX-only score (SD)')
text(6,343,'Correlation between scores, r = '+fmt(corr),11)

text(322,324,'Null model',11.2,'B')
text(709,324,'Upper-tail P',11.2,'B','r')
def pm(name):
    df=pd.read_csv(D/'permutation'/name/'donor_permutation.csv')
    return df.query('screen=="joint" & test=="max_count_8"').p_upper.item()
pmat=read('property_matched_overlap').query('rule=="all_joint" & statistic=="maximum_across_8"').p_upper.item()
pos=read('enrichment').query('universe=="joint_positive" & module=="M02"').iloc[0]
for j,(lab0,p0) in enumerate([('All 11,592 eligible genes, Fisher test',prob(b2.p_bonferroni8)),
    ('Only 5,247 genes with D2 > D1 in all regions, Fisher test',prob(pos.p_bonferroni8)),
    ('Gene sets matched on four properties (99,999 draws)',fmt(pmat,5)),
    ('Reselect STR genes after donor permutation (9,999 draws)',fmt(pm(''),4)),
    ('Also permute within brain bank (9,999 draws)',fmt(pm('bank'),4))]):
    t=349+24*j
    if not j%2:rect(320,t-10.9,395,21.8,vir(.45,.905))
    text(325,t,lab0,10.9);text(709,t,p0,11.15,'B','r')
text(322,471,'Fisher tests use Bonferroni correction for eight cortical modules.',10.8)
text(322,488,'Simulations use the largest overlap across all eight modules.',10.8)
text(322,512,'Gene matching here allows module assignment to vary.',11.15,'B')
text(322,528,'Figure S1 holds module assignment fixed to test score specificity.',10.8)
end('In A and B, each area is compared with the mean of the other five areas within the same IT subclass. C shows residual scores.',
    'In D, the four matching variables are mean expression, residual variability, gene length and GC content.')
joint.save()

joint=canvas.Canvas(str(D/'DRD2_Figure_S3.pdf'),pagesize=(W*sc,900*sc),pageCompression=1,initialFontName='R')
joint.setAuthor('');joint.setTitle('Figure S3. Cortical STR scores and putamen RNA in Parkinson’s disease')
# 4. PD cohort. Uncorrected and corrected estimates come from different rows of the original outputs.
start('S3',772,'Cortical STR scores and putamen RNA in Parkinson’s disease',
      'Menon cohort    ·    The two cortical analyses share 74 donors. I applied the STR weights to the broader excitatory neuron class.')
for j,(k,lab) in enumerate([('CING','Anterior cingulate'),('MTG','Middle temporal')]):
    x=4+j*365
    panel(x,16,'AB'[j],lab+' cortex (n = '+str(len(read(k)))+')')
    for i,tar in enumerate(['DRD2_D2','DRD1_D1']):
        scatter(x+34+165*i,64,147,143,k,['D2 SPNs, DRD2','D1 SPNs, DRD1'][i],tar,'RNA (residual SD)' if not i else None)
    xlabel(x+187,240,'Cortical STR score (residual SD)')
line(4,260,716,260)
panel(4,284,'C','Difference between paired correlations in the putamen')
key(16,313,'Anterior cingulate',teal)
key(149,313,'Middle temporal',purple,'s')
text(332,313,'Δr = r(DRD2 in D2 SPNs) − r(DRD1 in D1 SPNs)',11.5,'B')
sen=read('sensitivity').query('target=="D2-minus-D1"')
x0=178;x1=432;xx=lambda t:x0+(t+.45)/1.45*(x1-x0)
text(7,345,'Adjustment',11,'B')
text((x0+x1)/2,345,'Signed Δr',11,'B','c')
for i,s in enumerate(['Anterior cingulate','Middle temporal']):
    text(515+i*134,343,s,11.2,'B','c')
    text(515+i*134,359,'Δr  [95% CI]',10.6,'R','c')
line(448,369,714,369,ink,.6)
rect(448,405,266,34,vir(.57,.885))
for j in [-.4,-.2,0,.2,.4,.6,.8,1]:
    line(xx(j),370,xx(j),545,ink if j==0 else grid,1 if not j else .65)
    text(xx(j),557,tick(j),10.4,'R','c')
line(x0,545,x1,545,black,.8)
for i,(model,note) in enumerate([('base','Basic model, uncorrected'),('base','Basic model, corrected'),('base_all','+ Nuclear composition'),('technical','+ Technical covariates'),('technical_all','+ Both covariate sets')]):
    y=387+i*35
    text(7,y,note,11.2,'B' if i==1 else 'R')
    if i==0:
        line(5,y+17,169,y+17,grid,.8);line(454,y+17,714,y+17,grid,.8)
    for j,k in enumerate(['CING','MTG']):
        col=teal if not j else purple;t=y-4.8+9.6*j
        a=sen.query('area==@k and model==@model').iloc[0]
        r,l,u=[a[('me_' if i else '')+c] for c in ['r','lo','hi']]
        assert -.45<l<u<1
        line(xx(l),t,xx(u),t,col,1.75)
        for z in [l,u]:line(xx(z),t-2.8,xx(z),t+2.8,col,.85)
        marker(xx(r),t,col,3.9,'o' if not j else 's')
        text(515+j*134,y,fmt(r,3)+' ['+fmt(l,3)+', '+fmt(u,3)+']',10.85,'B' if i==1 else 'R','c')
line(448,545,714,545,ink,.6)
text(7,575,'Rows 2–5 correct for nuclear sampling error. Intervals use a donor jackknife stratified by dementia status.',10.75)

line(4,593,716,593)
panel(4,612,'D','Association of cortical STR with DRD2 RNA in putamen D2 SPNs')
text(6,633,'Partial correlations before and after additional technical adjustment, without nuclear sampling correction.',11.4)
for j,(k,nm0) in enumerate([('CING','Anterior cingulate'),('MTG','Middle temporal')]):
    x=6+366*j
    text(x,657,nm0,11.75,'B')
    text(x+220,657,'r  [95% CI]',11.05,'B')
    text(x+342,657,'P',11,'B','r')
    f=lambda v:x+115+(v+.15)/.85*95
    for z in [0,.3,.6]:
        line(f(z),671,f(z),718,ink if z==0 else grid,.8)
        text(f(z),727,tick(z),10.15,'R','c')
    for ix0,model0 in enumerate(['base','technical']):
        a=read('sensitivity').query('area==@k & target=="D2" & model==@model0').iloc[0]
        cc=teal if j==0 else purple
        y=680+25*ix0
        text(x,y,['Basic model','+ Technical variables'][ix0],10.9)
        line(f(a.lo),y,f(a.hi),y,cc,1.8)
        for z in [a.lo,a.hi]:line(f(z),y-3,f(z),y+3,cc,1)
        marker(f(a.r),y,cc,4,'o' if j==0 else 's')
        text(x+214,y,fmt(a.r)+' ['+fmt(a.lo,2)+', '+fmt(a.hi,2)+']',10.7)
        text(x+342,y,fmt(a.p_jk),10.7,'R','r')
text(6,751,'After technical adjustment, the middle temporal association with DRD2 remained positive. Both D2–D1 intervals in C included zero.',11.15)
end('D reports nominal two-sided jackknife P values. The cortical areas and excitatory neuron populations differ from the frontal SEA-AD analysis.',
    'In a separate anterior cingulate analysis, the diagnosis interaction for the D2–D1 contrast had P = 0.220 (75 cases and 18 controls).')
joint.save()
