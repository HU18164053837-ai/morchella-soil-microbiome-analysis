from pathlib import Path
import pandas as pd
from reportlab.graphics.shapes import Drawing, String, Line, Circle, Rect
from reportlab.graphics import renderPDF, renderSVG
from reportlab.lib.colors import HexColor, white
import pypdfium2 as pdfium

out = Path(__file__).resolve().parent
source = out / 'Source_Data'
figures = out / 'Main_Figures'
source.mkdir(exist_ok=True)
figures.mkdir(exist_ok=True)
ink = HexColor('#273640')
blue = HexColor('#006BAD')
pink = HexColor('#C57073')
pale = HexColor('#D6DFEF')
sky = HexColor('#668FCA')
grid = HexColor('#DEE5EA')
systems = ['local', 'PRJNA1536759', 'Tan2021']
titles = ['Greenhouse soil', 'Covering soil', 'Semi-synthetic substrate']

def t(x, y, s, size=9, bold=False, anchor='start'):
    d.add(String(x, y, str(s), fontName='Helvetica-Bold' if bold else 'Helvetica',
                 fontSize=size, fillColor=ink, textAnchor=anchor))

def line(x, y, xx, yy, c=ink, w=1):
    d.add(Line(x, y, xx, yy, strokeColor=c, strokeWidth=w))

def dot(x,y,c=blue,r=3):
    d.add(Circle(x,y,r,fillColor=c,strokeColor=None))

def save(i, folder=figures):
    name = folder / f'Figure_{i}'
    renderPDF.drawToFile(d, str(name.with_suffix('.pdf')))
    renderSVG.drawToFile(d, str(name.with_suffix('.svg')))
    doc = pdfium.PdfDocument(str(name.with_suffix('.pdf')))
    doc[0].render(scale=600/72).to_pil().convert('RGB').save(
        name.with_suffix('.tiff'), dpi=(600,600), compression='tiff_lzw')

def start(h):
    global d
    d=Drawing(530,h)
    d.add(Rect(0,0,530,h,fillColor=white,strokeColor=None))

def read(name):
    return pd.read_csv(source/name, sep='\t')

def axis(x,y,w,h, maximum, ticks):
    for v in ticks:
        yy=y+h*v/maximum
        line(x,yy,x+w,yy,grid,.6)
        t(x-6, yy-3, f'{v:g}',7,anchor='end')
    line(x,y,x+w,y)

def plotpoints(g,x,y,w,h, labels, key, maxy, value, c=blue, points=True):
    last=None
    for j,s in enumerate(labels):
        a=g[g[key].astype(str)==str(s)]
        xx=x+w*(j+.5)/len(labels)
        t(xx,y-14,s,8,anchor='middle')
        if a.empty:
            t(xx,y+15,'missing',7,anchor='middle')
            last=None
            continue
        vals=a[value].tolist()
        if points:
            for k,v in enumerate(vals):
                dot(xx+(k-(len(vals)-1)/2)*2.6,y+h*v/maxy,sky,2)
        yy=y+h*sum(vals)/len(vals)/maxy
        if last: line(*last,xx,yy,c,1.4)
        dot(xx,yy,c,3)
        last=(xx,yy)

start(272)
design=read('Figure_1_Design.tsv')
for i, r in design.iterrows():
    y=225-78*i
    t(20,y+24,chr(97+i),13,True)
    t(43,y+24,r.system,12,True)
    t(510,y+24,r.marker,8,anchor='end')
    cells=r.stages.split('|')
    for j, s in enumerate(cells):
        xx=43+j*115
        d.add(Rect(xx,y-2,105,17,fillColor=pale,strokeColor=None,rx=3,ry=3))
        t(xx+52,y+3,s,8,anchor='middle')
    t(43,y-16,r.units,8)
    t(43,y-29,r.limit,8)
save(1)

a=read('Figure_2_Trajectories.tsv')
a=a[a.branch.isin(['Fungi','fungi'])]
a['percent']=100*a.fraction
start(342)
groups=[(a[a.study=='local'],['M','A'],'Greenhouse soil'),
        (a[a.study=='PRJNA1536759'],['ACK','AM','AP','AS'],'Covering soil')]
for tr in ['OF1','OF2','NF']:
    groups.append((a[a.treatment==tr],['0','45','90','135'],f'Tan substrate • {tr}'))
t(17,325,'Morchella  |  % of fungal reads',10,True)
for i,(g,labels,title) in enumerate(groups):
    x=[43,300,43,215,385][i]
    w=[198,198,126,126,126][i]
    y=202 if i<2 else 53
    t(x,y+104,chr(97+i)+'  '+title,9,True)
    axis(x,y,w,88,100,[0,25,50,75,100])
    plotpoints(g,x,y,w,88,labels,'stage',100,'percent')
    for j,s in enumerate(labels):
        v=g[g.stage.astype(str)==s]
        if not v.empty:
            n=v.robust_detected.astype(str).str.lower().isin(['true','1']).sum()
            t(x+w*(j+.5)/len(labels),y-27,f'{n}/{len(v)}',7,anchor='middle')
t(17,9,'Points, libraries and means. Lower labels, libraries meeting the detection threshold.',8)
save(2)

b=read('Figure_3_Distances.tsv')
start(330)
t(18,312,'Bray–Curtis distance',11,True)
for i, (study,g) in enumerate(b.groupby('system',sort=False)):
    y=250-i*100
    t(20,y+15,chr(i+97)+'  '+study,9,True)
    x,w=151,351
    for j in range(6):
        xx=x+w*j/5
        line(xx,y-45,xx,y+5,grid)
        t(xx,y-57,f'{j/5:.1f}',7,anchor='middle')
    for k,(field,label,color) in enumerate([('full','Full',pink),('residual','Residual',blue),('within','Within-stage',sky)]):
        v=g[g.scope==field].value.dropna().tolist()
        if not v: continue
        yy=y-14*k
        t(x-8,yy-3,label,8,anchor='end')
        for j,z in enumerate(v): dot(x+w*z,yy+((j%5)-2)*1.2,color,2.4)
t(19,9,'Greenhouse: paired positions. Public: stage separation and within-stage dispersion summaries.',8)
save(3)

n=read('Figure_4_Null.tsv')
n=n[(n.metric=='Bray')&(n.feature_set.str.lower()=='fungi')]
start(435)
t(18,416,'Residual Bray–Curtis distances',11,True)
dot(305,418,blue);t(313,415,'Observed',8)
dot(385,418,pink);t(393,415,'Null 95th percentile',8)
for i,(study,g) in enumerate(n.groupby('study',sort=False)):
    y=[393,239,175][i]
    x,w=152,353
    t(17,y+4,chr(i+97)+'  '+titles[i],9,True)
    for k,r in enumerate(g.itertuples()):
        yy=y-13*(k+1)
        key=r.unit if i==0 else r.Morchella_removed_contrast.replace('_to_',' to ').replace('_',' ')
        t(x-8,yy-3,key,7,anchor='end')
        line(x+w*r.null95,yy,x+w*r.observed,yy,grid)
        dot(x+w*r.null95,yy,pink,2.6)
        dot(x+w*r.observed,yy,blue,3)
    yy=y-13*len(g)-9
    line(x,yy,x+w,yy,grid)
    for j in range(6): t(x+w*j/5,yy-10,f'{j/5:.1f}',7,anchor='middle')
save(4)

v=read('Figure_5_Actinomycetota.tsv')
z=read('Figure_5_Dominant_Removal.tsv')
f=read('Figure_5_Fungal_Genera.tsv')
start(375)
t(20,350,'a  Actinomycetota and Pseudarthrobacter',10,True)
t(20,336,'Change from baseline (percentage points)',8)
x,w=142,350
for j,r in enumerate(v.itertuples()):
    yy=315-j*15
    t(x-8,yy-3,r.label,8,anchor='end')
    line(x,yy,x+w,yy,grid,.7)
    for k,(value,c) in enumerate([(r.phylum_delta,blue),(r.genus_delta,pink),(r.rest_renormalized_delta,sky)]):
        dot(x+w*(100*value+50)/100,yy+2*(k-1),c,3)
for j in range(6):t(x+w*j/5,163,-50+20*j,7,anchor='middle')
for xpos,label,c in [(34,'Phylum',blue),(115,'Genus',pink),(205,'Phylum after genus removal',sky)]:
    dot(xpos,150,c);t(xpos+7,147,label,8)
t(20,122,'b  Dominant-genus deletion',10,True)
sz=z[(z.branch.str.lower()=='fungi') & (z.treatment=='OF1') & (z.follow==90) & (z.comparator=='Botryotrichum')]
if not sz.empty:
    t(20,104,f'OF1 day 0 to 90: Bray–Curtis 0.912 without Morchella, {sz.iloc[0].comparator_removed_Bray:.3f} without Botryotrichum.',8)
t(20,76,'c  Selected fungi in amended substrates',10,True)
for j,r in enumerate(f.head(4).itertuples()):
    t(20,57-j*12,f'{r.treatment}  {r.genus}  |  {r.contrast.replace("_"," ")}',8)
    t(510,57-j*12,f'{100*r.mean_base:.1f}% to {100*r.mean_follow:.1f}%',8,anchor='end')
save(5)

