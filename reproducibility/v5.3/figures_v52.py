from pathlib import Path
import shutil
import pandas as pd

root=Path(__file__).resolve().parent
source=root/'Source_Data'
base=root.parent/'Phase5B_Manuscript_Reconstruction'
if base.exists():
    for p in (base/'Source_Data').glob('*.tsv'):
        if not (source/p.name).exists(): shutil.copy2(p,source/p.name)
    shutil.copytree(base/'Supplementary_Figures',root/'Supplementary_Figures',dirs_exist_ok=True)
    shutil.copy2(base/'build_figures.py',root/'figure_base.py')
# Reuse the rendering primitives without rerunning legacy panels.
ns={'__file__':str(root/'figure_base.py')}
exec((root/'figure_base.py').read_text(encoding='utf-8-sig').split('start(272)')[0],ns)
start,t,dot,line,axis,save,read=[ns[x] for x in ('start','t','dot','line','axis','save','read')]
blue,pink,sky,grid=[ns[x] for x in ('blue','pink','sky','grid')]
from reportlab.graphics.shapes import Rect
from reportlab.lib.colors import HexColor
grey=HexColor('#626A73')
labels={'A':'0','B':'45','C':'90','D':'135'}
names={'OF1':'Compost C1','OF2':'Compost C2','NF':'Bare quartz'}
def key(r):
    if r.system=='Greenhouse soil': return r.unit
    if r.system=='Covering soil': return f'{r.baseline}–{r.follow}'
    return f'{r.unit} {labels[r.baseline]}–{labels[r.follow]}'
def micax(x,y,w,y2):
    for i in range(6):
        line(x+w*i/5,y,x+w*i/5,y2,grid,.65)
        t(x+w*i/5,y-12,f'{i/5:.1f}',7,anchor='middle')

start(261)
items=[
('Greenhouse soil','PacBio full-length ITS and 16S',['Before (M)','After (A)'],'Three matched positions per greenhouse; three greenhouses.','Stage and sequencing movie coincide.'),
('Covering soil','Illumina ITS1',['Before sowing','Mycelium','Primordia','Fruiting'],'Six soil libraries per phase; physical unit linkage unresolved.','19 Nov 2024  →  16 Dec 2024  →  13 Jan 2025  →  11 Feb 2025'),
('Semi-synthetic substrate','Illumina ITS1 and 16S V4–V5',['Day 0','Day 45','Day 90','Day 135'],'Three trays per condition: quartz + C1, quartz + C2, or bare quartz.','Bare-quartz day 0 is missing; tray links across dates unresolved.')]
pd.DataFrame(items,columns=['system','marker','stages','units','limitations']).assign(stages=lambda d:d.stages.map('|'.join)).to_csv(source/'Figure_1_Design_v52.tsv',sep='\t',index=False)
for i,(name,marker,stages,unit,limit) in enumerate(items):
    y=212-i*75
    t(16,y+22,chr(97+i),12,True);t(38,y+22,name,13,True);t(510,y+22,marker,8,anchor='end')
    for j,s in enumerate(stages):
        x=38+j*119
        ns['d'].add(Rect(x,y-1,106,16,fillColor=ns['pale'],strokeColor=None,rx=2,ry=2))
        t(x+53,y+4,s,8,anchor='middle')
    t(38,y-16,unit,8);t(38,y-29,limit,8)
save(1)

tr=read('Figure_2_Trajectories.tsv')
tr=tr[tr.branch.eq('Fungi')].copy()
tr['percent']=tr.fraction*100
tr['paired_position']=tr['sample'].where(tr.study.eq('local')).str[1:]
tr.to_csv(source/'Figure_2_Trajectories_v52.tsv',sep='\t',index=False)
start(347)
t(16,330,'Morchella  |  % of fungal reads',11,True)
groups=[(tr[tr.study=='local'],['M','A'],'Greenhouse paired positions'),(tr[tr.study=='PRJNA1536759'],['ACK','AM','AP','AS'],'Covering soil')]+[(tr[tr.treatment==k],['0','45','90','135'],names[k]) for k in names]
for i,(g,st,title) in enumerate(groups):
    x=[43,294,43,215,387][i]; w=[192,192,122,122,122][i]; y=205 if i<2 else 51
    t(x,y+104,f'{chr(97+i)}  {title}',9,True)
    axis(x,y,w,87,100,[0,25,50,75,100])
    if i==0:
        for j,(_,pair) in enumerate(g.groupby('paired_position',sort=True)):
            p=pair.set_index('stage').percent
            xx=x+w*.25+(j-4)*3; yy=x+w*.75+(j-4)*3
            line(xx,y+.87*p.M,yy,y+.87*p.A,sky,.7)
            dot(xx,y+.87*p.M,sky,2);dot(yy,y+.87*p.A,sky,2)
    ns['plotpoints'](g,x,y,w,87,st,'stage',100,'percent',points=i!=0)
    for j,label in enumerate(st):
        v=g[g.stage.astype(str)==label]
        if len(v): t(x+w*(j+.5)/len(st),y-28,f'{v.robust_detected.sum()}/{len(v)}',7,anchor='middle')
t(16,10,'Fractions show library detection. The A-group raw-read candidates have unresolved taxonomy.',8)
save(2)

emp=read('Within_Between_Community_Distance_Results.tsv')
fung=emp[emp.branch.eq('Fungi')]
start(340)
t(16,321,'Community structure before and after dominant-genus exclusion',11,True)
t(16,303,'Bray–Curtis centroid separation and sample-to-centroid dispersion',8)
x,w=146,352
micax(x,25,w,283)
for i,(_,f) in enumerate(fung.groupby(['system','unit','baseline','follow'],sort=False)):
    y=280-17*i
    r=f.iloc[0]
    t(x-8,y-2,key(r),8,anchor='end')
    for q in f.itertuples():
        c=blue if q.scope=='residual' else pink
        off=-2.5 if q.scope=='residual' else 2.5
        dot(x+w*q.centroid_distance,y+off,c,2.8)
        for v in (q.baseline_dispersion,q.follow_dispersion): dot(x+w*v,y+off,c,1.4)
t(152,40,'Large = centroid separation; small = group mean dispersion',7)
dot(160,8,pink);t(168,5,'Full',8)
dot(220,8,blue);t(228,5,'Morchella excluded',8)
save(3)

nu=read('Figure_4_Null.tsv')
nu=nu[(nu.metric=='Bray')&(nu.feature_set.eq('Fungi'))]
start(550)
t(16,527,'Residual fungal community differences',12,True)
x,w=150,352
for panel,top,subtitle in [('a',497,'Conditional read sampling: observed versus simulated 95th percentile'),('b',215,'Empirical heterogeneity: across-stage versus mean within-stage distance')]:
    t(16,top,panel+'  '+subtitle,9,True)
    records=[]
    if panel=='a':
        for r in nu.itertuples():
            lab=r.unit if r.study=='local' else r.Morchella_removed_contrast.replace('_to_','–').replace('_',' ')
            records.append((lab,r.null95,r.observed))
    else:
        for r in fung[fung.scope.eq('residual')].itertuples():
            records.append((key(r),r.within_equal,r.observed_mean))
    dy=10.1 if panel=='a' else 11.8
    y0=top-23
    micax(x,y0-dy*(len(records)-1)-8,w,y0+5)
    for i,(s,u,v) in enumerate(records):
        yy=y0-dy*i
        t(x-8,yy-2,s,7,anchor='end')
        line(x+w*u,yy,x+w*v,yy,grid,1.2)
        dot(x+w*u,yy,pink,2.4);dot(x+w*v,yy,blue,2.4)
    t(16,y0-dy*(len(records)-1)-30,'Reference (pink); observed (blue). Bray–Curtis distance.',8)
save(4)

act=read('Figure_5_Actinomycetota.tsv')
res=read('Figure_5_Local_Residual_v52.tsv')
dom=read('Figure_5_Dominant_Removal.tsv')
dom=dom[(dom.branch.eq('Fungi')) & (dom.treatment.eq('OF1')) & (dom.follow.eq(90)) & dom.comparator.eq('Botryotrichum')].copy()
start(363)
t(15,343,'a  Greenhouse fungi after Morchella exclusion',10,True)
t(15,327,'Percentage-point change by position',8)
x,w=133,370
for j,(g,k) in enumerate(res.groupby('genus',sort=False)):
    y=298-25*j
    t(x-6,y-2,g,8,anchor='end')
    lo,hi=-25,65
    line(x,y,x+w,y,grid)
    line(x+w*(0-lo)/(hi-lo),y-7,x+w*(0-lo)/(hi-lo),y+7,grey)
    for i,v in enumerate(k.delta_pp):
        dot(x+w*(v-lo)/(hi-lo),y+(i%3-1)*2,sky,2.3)
    dot(x+w*(k.delta_pp.mean()-lo)/(hi-lo),y,blue,4)
for v in [-25,0,25,50,65]:t(x+w*(v+25)/90,230,v,7,anchor='middle')
t(15,207,'b  Dominant-genus deletion, compost C1 day 0 to 90',10,True)
for j,(g,v) in enumerate([('Morchella',float(dom.iloc[0].Morchella_removed_Bray)),('Botryotrichum',float(dom.iloc[0].comparator_removed_Bray))]):
    y=184-15*j
    t(x-6,y-2,g,8,anchor='end');line(x,y,x+w,y,grid);line(x,y,x+w*v,y,blue,3);t(x+w*v+5,y-2,f'{v:.3f}',7)
t(15,142,'c  Bacterial phylum, constituent genus and renormalized remainder',10,True)
for j,r in enumerate(act.itertuples()):
    y=120-10*j
    t(x-5,y-2,r.label,7,anchor='end')
    line(x,y,x+w,y,grid)
    for k,(v,c) in enumerate(zip((r.phylum_delta,r.genus_delta,r.rest_renormalized_delta),(blue,pink,sky))):
        dot(x+w*(100*v+50)/100,y+(k-1),c,2)
for j,(name,c) in enumerate([('Actinomycetota',blue),('Pseudarthrobacter',pink),('Residual phylum',sky)]):
    dot(22+j*147,10,c);t(29+j*147,7,name,8)
for v in [-50,-25,0,25,50]:t(x+w*(v+50)/100,20,v,7,anchor='middle')
save(5)


