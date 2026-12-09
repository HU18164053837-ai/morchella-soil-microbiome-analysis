from pathlib import Path
import os
import sys
root=Path(__file__).resolve().parents[1]
deps=root.parent/'Phase6D_Scientific_Figure_Reconstruction/.plot_deps'
if deps.exists():sys.path.append(str(deps))
os.environ.setdefault('MPLCONFIGDIR',str(root/'.mpl-cache'))
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from figure_style import *
import numpy as np
import pandas as pd

S=root/'Source_Data'; OUT=root/'Main_Figures'; SUP=root/'Supplementary_Figures'
for d in (OUT,SUP,root/'Review_Previews'):d.mkdir(exist_ok=True)
STAGES={'Greenhouse':['M','A'],'Covering soil':['ACK','AM','AP','AS'],'Tan substrate':['0','45','90','135']}
STUDIES=list(STAGES)
TREAT=['C1','C2','NC']
COV=list(COVER.values())
def read(n):return pd.read_csv(S/f'{n}.tsv',sep='\t')
def write(df,n):df.to_csv(S/f'{n}.tsv',sep='\t',index=False)
def label(ax,x):
    ax.text(-.055,1.085,x,transform=ax.transAxes,ha='right',va='top',fontsize=9,fontweight='bold')
def grid(ax,axis='y'):
    ax.set_axisbelow(True);ax.grid(axis=axis,color=LIGHT,lw=.6)
def save(fig,n,folder=OUT):
    chosen=os.environ.get('MORCHELLA_FIGURES','').split(',')
    if chosen!=[''] and n not in chosen:
        plt.close(fig)
        return
    fig.savefig(folder/f'{n}.pdf')
    fig.savefig(folder/f'{n}.svg')
    fig.savefig(folder/f'{n}.tiff',dpi=600,pil_kwargs={'compression':'tiff_lzw'})
    fig.savefig(folder/f'{n}.png',dpi=300)
    from PIL import Image
    with Image.open(folder/f'{n}.png') as im:
        im.thumbnail((756,1600),Image.Resampling.LANCZOS)
        im.save(root/'Review_Previews'/f'{n}_183mm.png')
    plt.close(fig)
width_in=183/25.4
def canvas(h,mm=183):return plt.figure(figsize=(mm/25.4,h),layout='constrained')
def paired_positions(ax,a,x='PCo1',y='PCo2'):
    for _,g in a.groupby('paired_position'):
        ax.plot(g[x],g[y],color='#9AAAB5',lw=.65,alpha=.75,zorder=1)
def show_tax(s):
    return '$\\it{'+s+'}$' if s.replace(' ','').isalpha() and s not in {'Others','Unclassified'} else s.replace('_gen_Incertae_sedis',' (gen. incertae sedis)').replace('_',' ')
def jitter(n,extent=.11):return np.linspace(-extent,extent,n) if n>1 else [0]

dom=read('Dominance_samples').fillna({'treatment':''})
dom.stage=dom.stage.astype(str)
composition=read('Fungal_genus_library_composition').fillna({'treatment':''})
composition.stage=composition.stage.astype(str)
effect=read('Within_Between_Community_Distance_Results')
effect=effect[effect.branch.eq('Fungi')].copy()

# Figure 1 — sample structure, data volumes, QC and analytical logic.
f=canvas(5.5);g=f.add_gridspec(3,2,height_ratios=[1.38,1.23,.88],width_ratios=[1,1.23])
ax=f.add_subplot(g[0,:]);label(ax,'a')
ax.set_xlim(0,1);ax.set_ylim(-.55,2.75);ax.axis('off')
design=[('Greenhouse', ['Before (M)','After (A)'],'3 greenhouses × 3 matched positions'),
        ('Covering soil', COV,'6 libraries per stage; field-unit linkage unresolved'),
        ('Tan substrate',['Day 0','Day 45','Day 90','Day 135'],'C1, C2 and bare quartz (NC); 3 trays per treatment/date; NC day 0 missing')]
for i,(system,st,note) in enumerate(design):
    y=2.15-i*1.05
    ax.text(.01,y,system,weight='bold',va='center',color=INK)
    xx=np.linspace(.30,.94,len(st))
    ax.plot(xx,[y]*len(xx),color=GREY,lw=1)
    for k,(x,t) in enumerate(zip(xx,st)):
        ax.scatter(x,y,s=21,c=COL[k],marker=MARK[k],zorder=3)
        ax.text(x,y+.19,t,ha='center',fontsize=6.7)
    ax.text(.30,y-.26,note,ha='left',fontsize=6.5,color='#435762')
    # Diagram encodes sampling units rather than physical facility geometry.
    if i==0:
        for h,gh in enumerate(('GH2','GH3','GH4')):
            xx0=.014+h*.072
            ax.text(xx0+.022,y-.20,gh,ha='center',fontsize=6.5)
            ax.scatter(xx0+np.arange(3)*.022,[y-.36]*3,s=8,c=SYSTEM[0],marker=GH[gh])
        ax.text(.30,y-.45,'Cultivation stage was confounded with sequencing run (PacBio movie).',fontsize=6.6,color='#435762')
    elif i==1:
        for x0 in xx:ax.scatter(x0+np.arange(-2.5,3)*.009,[y-.43]*6,s=4,c=SYSTEM[1])
    else:
        for h,t in enumerate(TREAT):
            x0=.012+h*.062
            ax.add_patch(Rectangle((x0,y-.39),.047,.135,fill=False,lw=.55,edgecolor=SYSTEM[2]))
            ax.text(x0+.0235,y-.325,t,ha='center',va='center',fontsize=6.5)

ax=f.add_subplot(g[1,0]);label(ax,'b')
qc=read('Design_QC')
for i,system in enumerate(STUDIES):
    a=qc[qc.system.eq(system)].set_index('marker').libraries
    its=int(a.ITS);six=int(a.get('16S',0))
    ax.barh(i,its,color=MARKER[0],height=.54)
    ax.barh(i,six,left=its,color=MARKER[1],height=.54)
    ax.text(its/2,i,str(its),color='white',ha='center',va='center',weight='bold')
    if six:ax.text(its+six/2,i,str(six),color='white',ha='center',va='center',weight='bold')
ax.set_yticks(range(3),['Greenhouse\nPacBio','Covering soil\nIllumina','Tan substrate\nIllumina']);ax.invert_yaxis()
ax.set(xlim=(0,70),xlabel='Core libraries (126 total)')
ax.legend(handles=[Patch(color=MARKER[0],label='ITS (75)'),Patch(color=MARKER[1],label='16S (51)')],loc='upper right',bbox_to_anchor=(1,.99))
ax=f.add_subplot(g[1,1]);label(ax,'c')
qc['retention']=100*qc.nonchimeric/qc.primer_retained
write(qc,'Figure1_core_library_QC')
for i,q in enumerate(qc.itertuples()):
    c=MARKER[0] if q.marker=='ITS' else MARKER[1]
    ax.barh(i,100,color=LIGHT,height=.52)
    ax.barh(i,q.retention,color=c,height=.52)
    ax.text(104,i,f'{q.nonchimeric/1e6:.2f} M  |  {q.ASVs_with_reads:,}',va='center',fontsize=6.5)
ax.set_yticks(range(5),[f'{["GH","Cover","Tan"][STUDIES.index(s)]} {m}' for s,m in zip(qc.system,qc.marker)])
ax.invert_yaxis();ax.set(xlim=(0,152),xticks=[0,25,50,75,100],xlabel='Nonchimeric / primer-recognized reads or pairs (%)')
ax.set_title('Final reads  |  ASVs',loc='right',fontsize=7)
ax=f.add_subplot(g[2,:]);label(ax,'d');ax.axis('off')
ax.set(xlim=(0,1),ylim=(0,1))
for x,w,bits,title in [(0.01,.15,[.5,.28,.22],'Full community (100%)'),
                        (.24,.15,[.5,.28,.22],'Exclude $\\it{Morchella}$'),
                        (.47,.15,[0,.56,.44],'Reclose remainder (100%)')]:
    y=.47;u=x
    for k,piece in enumerate(bits):
        if piece:
            color=(SCHEMATIC[k] if x!=.24 or k else LIGHT)
            ax.add_patch(Rectangle((u,y),w*piece,.16,facecolor=color,edgecolor='white',lw=.5,hatch='///' if x==.24 and not k else None))
            u+=w*piece
    ax.text(x+w/2,.72,title,ha='center',fontsize=7.5)
    if x<.47:ax.annotate('',(x+w+.07,.55),(x+w+.01,.55),arrowprops={'arrowstyle':'->','lw':.65,'color':INK})
for yy,title in [(.72,'Conditional finite-read multinomial null'),(.39,'Within-stage empirical heterogeneity reference')]:
    ax.annotate('',(.70,yy),(.63,.55),arrowprops={'arrowstyle':'->','lw':.65,'color':INK})
    ax.text(.712,yy,title,va='center',fontsize=6.6)
ax.text(.01,.14,'Schematic proportions only',fontsize=6.6,color='#52616A')
save(f,'Figure_1')

# Figure 2 — all libraries in trajectories, equal-library stage averages in stacks.
stage_rows=[]
f=canvas(6.1);g=f.add_gridspec(2,5,height_ratios=[1,1.02],width_ratios=[.83,1.05,1,1,1])
keygroups=[('Greenhouse',''),('Covering soil','')]+[('Tan substrate',x) for x in TREAT]
for i,(system,treat) in enumerate(keygroups):
    st=STAGES[system]; dat=dom[(dom.system==system)&(dom.treatment==treat)].copy()
    dat['x']=dat.stage.map(dict(zip(st,range(len(st)))))
    ax=f.add_subplot(g[0,i]);label(ax,chr(97+i) if i<2 else chr(97+i))
    if i==0:
        assert dat.paired_position.notna().all()
        offsets=dict(zip(sorted(dat.paired_position.unique()),jitter(9,.08)))
        dat['plot_x']=dat.x+dat.paired_position.map(offsets)
        for _,ss in dat.groupby('paired_position'):
            ax.plot(ss.plot_x,ss.percent,color='#9AAAB5',lw=.7,zorder=1)
    ticks=[]
    for k,s in enumerate(st):
        vals=dat[dat.stage.eq(s)]
        if len(vals):
            if i==0:
                for gh,series in vals.groupby(vals.paired_position.str[0]):
                    ax.scatter(series.plot_x,series.percent,s=19,facecolors=STAGE[k],marker=GH['GH'+gh],alpha=.8,edgecolors='white',lw=.35,zorder=2)
            else:
                ax.scatter(k+np.asarray(jitter(len(vals),.10)),vals.percent,s=17,color=SYSTEM[1 if i==1 else 2],alpha=.48,edgecolors='white',lw=.3,zorder=2)
        ticks.append(f'{vals.robust_detected.sum()}/{len(vals)}' if len(vals) else '')
    m=dat.groupby('x').percent.mean()
    ax.plot(m.index,m.values,color=INK,marker='o',ms=3,lw=1.05,zorder=3)
    tick=['M','A'] if i==0 else (['Pre','Myc','Prim','Fruit'] if i==1 else st)
    ax.set_xticks(range(len(st)),[a+'\n'+b for a,b in zip(tick,ticks)]);ax.tick_params(axis='x',pad=2)
    ax.set(xlim=(-.35,len(st)-.65),ylim=(0,103),title=(system if i<2 else f'Tan · {treat}'))
    if i==0:ax.set_ylabel('$\\it{Morchella}$ (% fungal reads)')
    else:ax.set_yticklabels([])
    if treat=='NC':ax.text(0,44,'No\nlibrary',ha='center',va='center',fontsize=6,color='#52616A')
    if i==0:
        ax.text(1,15,'Not detected',ha='center',fontsize=5.6,color='#52616A')
        ax.legend(handles=[Line2D([],[],marker=GH[h],lw=0,color=INK,label=h,ms=3.6) for h in GH],ncol=1,loc='upper right',fontsize=5.6)

    grid(ax)
full=composition[composition.scope.eq('Full')]
pal={'Morchella':TAXON_MAIN,'Others':'#E2E6E5','Unclassified':'#869399'}
other_colors=TAXON_COLORS
picked=['Morchella']
for system in STUDIES:
    a=full[full.system.eq(system)&~full.genus.isin(['Morchella','Unclassified'])]
    picked+=list(a.groupby('genus').fraction.sum().sort_values(ascending=False,kind='stable').head(3).index)
picked=list(dict.fromkeys(picked))
for n,c in zip(picked[1:],other_colors):pal[n]=c
order=picked+['Unclassified','Others']
for i,(system,treat) in enumerate(keygroups):
    ax=f.add_subplot(g[1,i])
    if i==0:label(ax,'f')
    ax.set_title(system if i<2 else f'Tan · {treat}',pad=5)
    a=full[(full.system==system)&(full.treatment==treat)].copy()
    a['display_genus']=a.genus.where(a.genus.isin(order),'Others')
    a=a.groupby(['sample','stage','display_genus'],as_index=False).fraction.sum()
    for k,s in enumerate(STAGES[system]):
        v=a[a.stage.eq(s)]
        if v.empty:continue
        vals=v.groupby('display_genus').fraction.sum()/v['sample'].nunique()*100
        assert abs(vals.sum()-100)<1e-6
        bottom=0
        for n in order:
            h=vals.get(n,0)
            ax.bar(k,h,bottom=bottom,color=pal[n],width=.65,edgecolor='white',lw=.22)
            bottom+=h;stage_rows.append((system,treat,s,n,h,v['sample'].nunique()))
    ax.set_ylim(0,100);ax.set_xlim(-.5,len(STAGES[system])-.5)
    tick=['M','A'] if i==0 else (['Pre','Myc','Prim','Fruit'] if i==1 else STAGES[system])
    ax.set_xticks(range(len(tick)),tick)
    if i==0:ax.set_ylabel('Mean fungal composition (%)')
    else:ax.set_yticklabels([])
    ax.spines['bottom'].set_visible(False)
f.get_layout_engine().set(rect=(0,.1,1,.9))
f.legend(handles=[Patch(color=pal[n],label=show_tax(n)) for n in order],loc='lower center',ncol=5,bbox_to_anchor=(.52,.003),fontsize=6)
write(pd.DataFrame(stage_rows,columns=['system','treatment','stage','genus','percent','libraries']),'Figure2_fungal_composition')
save(f,'Figure_2')

def simple_id(unit,base,follow):
    if unit.startswith('GH'):return unit
    if unit=='cover':return f'{COVER.get(base,base)}–{COVER.get(follow,follow)}'
    treat={'OF1':'C1','OF2':'C2','NF':'NC'}.get(unit,unit)
    days={'A':'0','B':'45','C':'90','D':'135'}
    return f'{treat} {days.get(str(base),base)}–{days.get(str(follow),follow)}'


def contrast_key(unit,base,follow):
    d={'A':0,'B':45,'C':90,'D':135,'AM':1,'AP':2,'AS':3}
    return ({'OF1':0,'OF2':1,'NF':2}.get(unit,0),str(unit),d.get(str(follow),0))
def symbol(marker,c,label,filled=True):
    return Line2D([],[],marker=marker,markerfacecolor=c if filled else 'white',markeredgecolor=c,lw=0,label=label,ms=4.2)
def dumbbell(ax,a,b,y,c):
    ax.plot([a,b],[y,y],c=c,lw=.7,alpha=.66,zorder=2)
    ax.scatter(a,y,s=23,facecolors='white',edgecolors=c,lw=.85,zorder=3)
    ax.scatter(b,y,s=11,facecolors=c,edgecolors='white',lw=.35,zorder=4)
# Figure 3 — independent Bray–Curtis ordinations and directly comparable distance summaries.
co=read('PCoA_coordinates').fillna({'treatment':''});co.stage=co.stage.astype(str)
eigen=read('PCoA_eigen_summary')
f=canvas(7.25);g=f.add_gridspec(3,3,width_ratios=[1,1,1.10])
for i,system in enumerate(STUDIES):
    for j,mode in enumerate(['Full','Residual']):
        ax=f.add_subplot(g[i,j]);label(ax,chr(97+i*3+j))
        a=co[(co.system==system)&(co.scope==mode)]
        if i==0:paired_positions(ax,a)
        for k,s in enumerate(STAGES[system]):
            q=a[a.stage.eq(s)]
            if i==2:
                for h,t in enumerate(TREAT):
                    v=q[q.treatment.eq(t)]
                    ax.scatter(v.PCo1,v.PCo2,facecolors=STAGE[k],edgecolors='white',linewidths=.35,s=26,marker=TAN[t])
            elif i==0:
                for gh,z in q.groupby(q.paired_position.str[0]):
                    ax.scatter(z.PCo1,z.PCo2,c=STAGE[k],s=27,marker=GH['GH'+gh],edgecolors='white',linewidths=.4)
            else:ax.scatter(q.PCo1,q.PCo2,c=STAGE[k],s=26,marker=MARK[k],edgecolors='white',linewidths=.4)
        e=eigen[(eigen.system==system)&(eigen.scope==mode)].iloc[0]
        ax.set(xlabel=f'PCo1 ({e.axis1_positive_pct:.1f}%)',ylabel=f'PCo2 ({e.axis2_positive_pct:.1f}%)',title=(('Full fungal community' if j==0 else 'Residual fungal community') if i==0 else (system if j==0 else '')))
        if i==0 and j==0:ax.text(.97,.97,'Greenhouse',transform=ax.transAxes,ha='right',va='top',weight='bold',fontsize=6.5)
        ax.set_aspect('equal',adjustable='datalim');ax.axvline(0,lw=.4,color=LIGHT,zorder=0);ax.axhline(0,lw=.4,color=LIGHT,zorder=0)
        if j==1 and i<2:
            bins=['M','A'] if i==0 else ['Pre','Myc','Prim','Fruit']
            ax.legend(handles=[Line2D([0],[0],marker='o' if i==0 else MARK[k],color=STAGE[k],lw=0,label=s,ms=3.5) for k,s in enumerate(bins)],loc='upper right',ncol=2,fontsize=5.8)
    ax=f.add_subplot(g[i,2]);label(ax,chr(99+i*3))
    s=effect[effect.system.eq(system if i else 'Greenhouse soil')]
    wide=s.pivot(index=['unit','baseline','follow'],columns='scope',
                 values=['centroid_distance','baseline_dispersion','follow_dispersion'])
    wide=wide.loc[sorted(wide.index,key=lambda k:contrast_key(*k))]
    for n,(key,row) in enumerate(wide.iterrows()):
        a,b=row['centroid_distance']['full'],row['centroid_distance']['residual']
        c=SYSTEM[i]
        ax.plot([a,b],[n,n],c=c,lw=.7,alpha=.66,zorder=2)
        ax.scatter(a,n,s=35,facecolors='white',edgecolors=c,lw=.9,zorder=3)
        ax.scatter(b,n,s=10,facecolors=c,edgecolors='white',lw=.3,zorder=4)
    ax.set(xlim=(-.03,1.03),xlabel='Centroid Bray–Curtis',title='Centroid separation' if i==0 else '')
    ax.set_yticks(range(len(wide)),[simple_id(*x) for x in wide.index],fontsize=6.1)
    ax.invert_yaxis()
    grid(ax,'x')
f.get_layout_engine().set(rect=(0,.10,1,.90))
groups=[
 ('Tan day',[symbol('o',STAGE[i],day) for i,day in enumerate(STAGES['Tan substrate'])]),
 ('Tan treatment',[symbol(TAN[t],INK,t) for t in TREAT]),
 ('Greenhouse',[symbol(GH[h],INK,h) for h in GH]),
 ('Centroids',[symbol('o',INK,'Full',False),symbol('o',INK,'Residual')]),
]
for x,(title,handles) in zip([.16,.40,.63,.86],groups):
    f.legend(handles=handles,title=title,loc='lower center',ncol=len(handles),
             bbox_to_anchor=(x,.01),fontsize=6.5,title_fontsize=6.7,
             handlelength=.8,handletextpad=.3,columnspacing=.7,borderpad=.2)
save(f,'Figure_3')

# Figure 4 — distinguish exact conditional-statistic references from empirical distances.
f=canvas(7);g=f.add_gridspec(2,2,height_ratios=[1.53,1],width_ratios=[1,1.08])
nu=read('Figure_4_Null');br=nu.query("feature_set=='Fungi' and metric=='Bray'")

def null_order(row):
    order={'local':0,'PRJNA1536759':1,'Tan2021':2}[row.study]
    if order<2:return (order,0,str(row.unit) if order==0 else row.Morchella_removed_contrast)
    treatment,_,tail=row.Morchella_removed_contrast.partition(':')
    return (2,{'OF1':0,'OF2':1,'NF':2}[treatment],int(tail.split('_')[-1]))
br=br.loc[sorted(br.index,key=lambda idx:null_order(br.loc[idx]))]
ax=f.add_subplot(g[0,0]);label(ax,'a')
ds=[]
for k,r in enumerate(br.itertuples()):
    n=str(r.unit) if r.study=='local' else r.Morchella_removed_contrast.replace('OF1','C1').replace('OF2','C2').replace('NF','NC').replace('_to_','–').replace(':',' ')
    ds.append(cover_label(n))
    color=SYSTEM[('local','PRJNA1536759','Tan2021').index(r.study)]
    ax.barh(k,r.null95,color=NULL_FILL,height=.52)
    ax.vlines(r.null95,k-.28,k+.28,color=NULL_EDGE,lw=.75)
    ax.scatter(r.observed,k,color=color,s=19,marker='o' if r.study=='local' else 'D',edgecolors='white',lw=.35,zorder=3)
ax.set_yticks(range(len(ds)),ds);ax.invert_yaxis();ax.set(xlim=(0,1.02),xlabel='Residual Bray–Curtis',title='Conditional finite-read reference')
for y in [8.5,11.5]:ax.axhline(y,color=GREY,lw=.55)
ax.legend(handles=[Patch(color=NULL_FILL,label='Conditional 95% upper bound'),symbol('o',INK,'Local matched position'),symbol('D',INK,'Public stage centroids')],loc='lower center',bbox_to_anchor=(.48,-.29),ncol=1)
ax=f.add_subplot(g[0,1]);label(ax,'b')
pairs=read('Sample_Pair_Distances');pairs=pairs.query("branch=='Fungi' and scope=='residual'")
obs=effect.query("scope=='residual'")
ls=[]
for i,r in enumerate(obs.itertuples()):
    dat=pairs[(pairs.system==r.system)&(pairs.unit==r.unit)&(pairs.baseline==r.baseline)&(pairs.follow==r.follow)]
    typ='matched' if r.system.startswith('Green') else 'between'
    w=dat[dat.pair_type.str.startswith('within')].Bray_Curtis
    z=dat[dat.pair_type.eq(typ)].Bray_Curtis
    assert len(w)>0 and len(z)>0
    ls.append(simple_id(r.unit,r.baseline,r.follow))
    ax.scatter(w,i-.15+np.asarray(jitter(len(w),.065)),s=7,color=WITHIN,alpha=.35)
    ax.scatter(z,i+.15+np.asarray(jitter(len(z),.065)),s=7,color=ACROSS,alpha=.32)
    ax.plot([r.within_equal,r.observed_mean],[i-.15,i+.15],lw=.55,c=GREY,zorder=1)
    ax.scatter(r.within_equal,i-.15,s=24,facecolors='white',edgecolors=WITHIN,lw=.95,zorder=4,marker='D')
    ax.scatter(r.observed_mean,i+.15,s=25,c=ACROSS,edgecolors='white',lw=.45,zorder=4,marker='D')
ax.set_yticks(range(len(ls)),ls);ax.invert_yaxis();ax.set(xlim=(0,1.02),xlabel='Residual Bray–Curtis',title='Observed within-stage heterogeneity')
for y in [2.5,5.5]:ax.axhline(y,color=GREY,lw=.55)
ax.legend(handles=[symbol('o',WITHIN,'Within-stage distances'),symbol('o',ACROSS,'Across-stage distances'),symbol('D',WITHIN,'Equal-weight within mean',False),symbol('D',ACROSS,'Across mean')],loc='lower center',bbox_to_anchor=(.50,-.312),ncol=2,columnspacing=.9,handletextpad=.35)
ax=f.add_subplot(g[1,0]);label(ax,'c')
tab=effect.pivot(index=['system','unit','baseline','follow'],columns='scope',values='observed_minus_within').reset_index()
tab['difference']=tab.residual-tab.full
assert (tab.difference<0).sum()==13 and (tab.difference>0).sum()==1 and tab.residual.gt(0).all()
write(tab,'Figure4_full_residual_gap')
ax.plot([0,.9],[0,.9],c=GREY,lw=1,ls='--')
for i,system in enumerate(['Greenhouse soil','Covering soil','Tan substrate']):
    t=tab[tab.system.eq(system)]
    ax.scatter(t.full,t.residual,c=SYSTEM[i],marker=MARK[i],s=30,label=STUDIES[i],edgecolors='white',lw=.35)
u=tab[tab.difference.gt(0)].iloc[0]
ax.annotate('NC day 45–135',xy=(u.full,u.residual),xytext=(.22,.71),arrowprops={'arrowstyle':'-','lw':.6},fontsize=6.5)
ax.set(xlabel='Full gap (across minus within)',ylabel='Residual gap',xlim=(0,.95),ylim=(0,.95))
ax.legend(loc='lower right',fontsize=5.6)
ax=f.add_subplot(g[1,1]);label(ax,'d')
rob=[]
for system in ('local','PRJNA1536759','Tan2021'):
    for feature in ('Fungi','all'):
        for metric in ('Bray','Aitchison'):
            a=nu[(nu.study==system)&(nu.feature_set==feature)&(nu.metric==metric)]
            rob.append((system,feature,metric,len(a),int((a.observed>a.null95).sum())))
stab=pd.DataFrame(rob,columns=['study','feature_set','metric','available','above_null95'])
write(stab,'Figure4_reference_coverage')
matrix=stab.available.to_numpy().reshape(3,4)
ax.imshow(matrix>0,cmap=mpl.colors.ListedColormap(['#F6F7F7','#E8F0EE']),vmin=0,vmax=1,aspect='auto')
for i in range(3):
    for j in range(4):
        r=stab.iloc[i*4+j]
        ax.text(j,i,f'{r.above_null95}/{r.available}' if r.available else '—',ha='center',va='center',fontsize=8,color=INK)
ax.set_xticks(range(4),['Fungi\nBray','Fungi\nAitchison','All ITS\nBray','All ITS\nAitchison'])
ax.set_yticks(range(3),['Greenhouse','Covering soil','Tan substrate'])
ax.set_title('Observed above conditional upper bound')
ax.tick_params(length=0)
for sp in ax.spines.values():sp.set_visible(False)
f.get_layout_engine().set(hspace=.12)
save(f,'Figure_4')

# Figure 5 — unsupervised abundance selection plus explicit local effects and exploratory removals.
f=canvas(6.9);g=f.add_gridspec(2,1,height_ratios=[1,1.02]); top=g[0].subgridspec(1,3,width_ratios=[18,5,13],wspace=.035); bottom=g[1].subgridspec(1,2,width_ratios=[1,1.75],wspace=.10)
re=composition.query("scope=='Residual'")
non=re[re.genus.str.fullmatch(r'[A-Z][a-z]+') & ~re.genus.isin(['Unclassified'])]
genera=['Mortierella','Botryotrichum','Alternaria']
for system in STUDIES:
    a=non[non.system.eq(system)].groupby('genus').fraction.sum().sort_values(ascending=False,kind='stable')
    genera.extend(a.head(4).index)
genera=list(dict.fromkeys(genera))
heat=[]
from matplotlib.colors import PowerNorm
from matplotlib.cm import ScalarMappable
norm=PowerNorm(.42,vmin=0,vmax=100)
cmap=mpl.colormaps['GnBu'].with_extremes(bad='#D0D4D7')
for i,system in enumerate(STUDIES):
    ax=f.add_subplot(top[i]);label(ax,chr(97+i))
    dat=re[re.system.eq(system)]
    available=set(dat.genus)
    if i==0:
        positions=sorted(dat['sample'].str[1:].unique())
        subs=[('',stage,stage+pair) for pair in positions for stage in ('M','A')]
    else:
        subs=[(t,s,'') for t in ([''] if i==1 else TREAT) for s in STAGES[system]]
    m=np.full((len(genera),len(subs)),np.nan)
    missing=[]
    for j,(tr,st,sample) in enumerate(subs):
        v=dat[dat['sample'].eq(sample)] if sample else dat[(dat.treatment==tr)&(dat.stage==st)]
        if v.empty:missing.append(j)
        for k,name in enumerate(genera):
            result=v[v.genus.eq(name)]
            if not v.empty and name in available:
                m[k,j]=100*result.fraction.sum()/v['sample'].nunique()
            heat.append((system,tr,st,sample,name,m[k,j],v['sample'].nunique(),'missing_stage' if v.empty else ('no_genus_assignment' if name not in available else ('zero_assigned_reads' if m[k,j]==0 else 'observed'))))
    ax.imshow(m,aspect='auto',cmap=cmap,norm=norm,interpolation='nearest')
    for j in missing:
        ax.add_patch(Rectangle((j-.5,-.5),1,len(genera),facecolor='white',edgecolor='#818D94',hatch='///',lw=.3))
    if i==0:
        for h in range(3):
            ax.text(2.5+6*h,1.065,f'GH{h+2}',transform=ax.get_xaxis_transform(),ha='center',fontsize=6.6,weight='bold')
            ax.plot([6*h-.35,6*h+5.35],[1.038]*2,transform=ax.get_xaxis_transform(),c=SYSTEM[0],lw=.6,clip_on=False)
        xl=[st for _,st,_ in subs]
        for j,pair in enumerate(positions):
            ax.text(2*j+.5,-.18,pair,transform=ax.get_xaxis_transform(),ha='center',fontsize=5.6)
        for j in range(1,9):ax.axvline(2*j-.5,color='white',lw=1.25 if j in (3,6) else .45)
    else:
        xl=[st for _,st,_ in subs]
        if i==2:
            for j,tr in enumerate(TREAT):
                ax.text(4*j+1.5,-.18,tr,transform=ax.get_xaxis_transform(),ha='center',fontsize=6.1,fontweight='bold')
        for j in (range(1,4) if i==1 else (4,8)):ax.axvline(j-.5,color='white',lw=1.0)
    if i==1:xl=[COVER.get(x,x) for x in xl]
    ax.set_xticks(range(len(xl)),xl,fontsize=6.5)
    ax.set_xticks(np.arange(-.5,len(xl),1),minor=True)
    ax.set_yticks(np.arange(-.5,len(genera),1),minor=True)
    ax.grid(which='minor',color='white',lw=.20)
    ax.tick_params(which='minor',bottom=False,left=False)

    ax.set_yticks(range(len(genera)),[show_tax(n) if i==0 else '' for n in genera],fontsize=6.7)
    ax.tick_params(length=0);ax.set_title(system,pad=18 if i==0 else 10)
    if i==2:
        f.colorbar(ScalarMappable(cmap=cmap,norm=norm),ax=ax,pad=.025,shrink=.83,ticks=[0,1,5,20,50,100],label='% residual reads')
    for sp in ax.spines.values():sp.set_visible(False)
f.get_layout_engine().set(rect=(0,.045,1,.955),hspace=.08)
f.legend(handles=[Patch(facecolor=cmap(norm(0)),edgecolor='#aebcb9',label='0%'),Patch(facecolor='#D0D4D7',label='No genus assignment'),Patch(facecolor='white',edgecolor='#818D94',hatch='///',label='Missing library')],loc='lower center',ncol=3,fontsize=6.6)
write(pd.DataFrame(heat,columns=['system','treatment','stage','sample','genus','percent','libraries','cell_status']),'Figure5_residual_heatmap')
ax=f.add_subplot(bottom[0]);ax.text(-.35,1.08,'d',transform=ax.transAxes,fontsize=9,fontweight='bold')
a=read('Figure_5_Local_Residual_v52')
a['greenhouse']=a.pair.astype(str).str.split('-').str[0]
for j,(name,t) in enumerate(a.groupby('genus',sort=False)):
    for i,(gh,tt) in enumerate(t.groupby('greenhouse')):
        y=j+(i-1)*.19
        ax.scatter(tt.delta_pp,y+np.asarray(jitter(len(tt),.038)),c=SYSTEM[i],s=13,alpha=.54,marker=GH[f'GH{i+2}'])
        ax.scatter(tt.delta_pp.mean(),y,c=SYSTEM[i],s=34,marker=GH[f'GH{i+2}'],edgecolors='white',lw=.65)
ax.axvline(0,color='#96A5AB',lw=.7,ls='--');ax.invert_yaxis()
for boundary in (.5,1.5):ax.axhline(boundary,color=LIGHT,lw=.75)
ax.set_yticks(range(3),[show_tax(x) for x in a.genus.drop_duplicates()])
ax.set(xlabel='Paired change (percentage points)',title='Paired greenhouse effects')
ax.legend(handles=[Line2D([],[],color=SYSTEM[k],marker=GH[f'GH{k+2}'],lw=0,label=f'GH{k+2}',ms=4) for k in range(3)],loc='lower right',fontsize=6.5)
ax=f.add_subplot(bottom[1]);label(ax,'e')
a=read('Figure_5_Dominant_Removal').query("branch=='Fungi'").copy()
assert len(a)==12
assert a[['Morchella_removed_Bray','comparator_removed_Bray']].min().min()>=.65
for i,r in enumerate(a.itertuples()):
    ax.plot([r.Morchella_removed_Bray,r.comparator_removed_Bray],[i-.12,i+.12],lw=.75,c=GREY)
    ax.scatter(r.Morchella_removed_Bray,i-.12,s=23,facecolors='white',edgecolors=TAXON_MAIN,lw=.8,zorder=3)
    ax.scatter(r.comparator_removed_Bray,i+.12,s=17,c=ORANGE,marker='s',edgecolors='white',lw=.3,zorder=4)
ax.set_yticks(range(len(a)),[f'{simple_id(r.treatment,r.baseline,r.follow)} · {show_tax(r.comparator)}' for r in a.itertuples()],fontsize=6.5)
ax.invert_yaxis();ax.set(xlim=(.65,1.00),xlabel='Residual centroid Bray–Curtis (view: 0.65–1.00)',title='Alternative exclusions in Tan (exploratory)')
ax.legend(handles=[symbol('o',TAXON_MAIN,'$\\it{Morchella}$ removed',False),symbol('s',ORANGE,'Comparator removed')],loc='lower left',fontsize=6.5)
grid(ax,'x')
save(f,'Figure_5')

# Figure 6 — hierarchy and arithmetic contributions.
f=canvas(3.62,170);g=f.add_gridspec(1,2,width_ratios=[1.35,1])
a=read('Figure_5_Actinomycetota')
a['label']=a.label.str.replace('OF1','C1').str.replace('OF2','C2').str.replace('NF','NC').str.replace(' to ','–')
a=a.sort_values('label',key=lambda v:v.map(lambda x:('0 ' if x.startswith('Greenhouse') else '1 ' if x.startswith('C1') else '2 ' if x.startswith('C2') else '3 ')+x.split(':')[0]),kind='stable').reset_index(drop=True)
ax=f.add_subplot(g[0,0]);label(ax,'a')
cols=['phylum_delta','genus_delta','rest_renormalized_delta']
for i,(c,n,m) in enumerate(zip(cols,['Actinomycetota','$\\it{Pseudarthrobacter}$','Reclosed remainder'],MARK)):
    ax.scatter(a[c]*100,np.arange(len(a))+(i-1)*.18,c=COL[i],marker=m,s=19,label=n,zorder=3)
for i,row in enumerate(a.itertuples()):ax.plot([100*row.phylum_delta,100*row.rest_renormalized_delta],[i-.18,i+.18],c=GREY,lw=.55,zorder=1)
ax.axvline(0,color=GREY,lw=.65,ls='--')
ax.set_yticks(range(len(a)),a.label);ax.invert_yaxis();ax.set(xlabel='Change (percentage points)',title='Phylum, constituent genus and remainder')
ax.legend(loc='lower left',fontsize=6);grid(ax,'x')
ax=f.add_subplot(g[0,1]);label(ax,'b')
r=a.iloc[0]
decomp=[100*r.genus_delta,100*(r.phylum_delta-r.genus_delta)]
ax.barh(0,decomp[0],color=ORANGE,height=.46)
ax.barh(0,decomp[1],left=decomp[0],color=BLUE,height=.46)
ax.barh(1,100*r.rest_renormalized_delta,color=TEAL,height=.46)
ax.set_yticks([0,1],['Original phylum','Reclosed\nremainder'])
ax.invert_yaxis();ax.set_xlim(-18,0);ax.set_ylim(1.65,-.77)
ax.set(xlabel='Change (percentage points)',title='Greenhouse change decomposed')
ax.text(-17.7,-.53,f'Total {sum(decomp):.2f} pp  |  genus share {decomp[0]/sum(decomp)*100:.2f}%',fontsize=6.5,color=INK)
for x,n in zip([decomp[0]/2,decomp[0]+decomp[1]/2],decomp):
    ax.text(x,0,f'{n:.2f}',color='white',ha='center',va='center',fontsize=7,weight='bold')
ax.text(50*r.rest_renormalized_delta,1,f'{100*r.rest_renormalized_delta:.2f}',color='white',ha='center',va='center',fontsize=7,weight='bold')
ax.legend(handles=[Patch(color=ORANGE,label='$\\it{Pseudarthrobacter}$'),Patch(color=BLUE,label='Other Actinomycetota')],loc='lower left',fontsize=5.9)
write(pd.DataFrame([{'genus_delta_pp':decomp[0],'remainder_original_denominator_pp':decomp[1],'total_phylum_pp':sum(decomp),'reclosed_remainder_pp':100*r.rest_renormalized_delta}]),'Figure6_greenhouse_decomposition')
save(f,'Figure_S3',SUP)

exec(compile((Path(__file__).parent/'supplement.py').read_text(encoding='utf-8'),'supplement.py','exec'))
print(f'Python {sys.version.split()[0]}, matplotlib {mpl.__version__}, numpy {np.__version__}, pandas {pd.__version__}')







