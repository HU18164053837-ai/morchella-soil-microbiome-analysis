from common import *
import os
os.environ['MPLCONFIGDIR']=str(OUT/'.mpl-cache')
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import PercentFormatter
F=OUT/'Figures'
F.mkdir(exist_ok=True)
SRC=FIGURE_BASE/'Source_Data'
blue,green,orange,gray,light='#0072B2','#009E73','#D55E00','#6B7280','#E5E7EB'
colors=[blue,orange,green]
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','DejaVu Sans'],'font.size':7.2,'axes.spines.top':False,'axes.spines.right':False,
    'axes.linewidth':.65,'axes.titlesize':8.5,'legend.frameon':False,'pdf.fonttype':42,'svg.fonttype':'none'})
def export(fig,name,exact=False):
    for fmt in ['pdf','svg','tiff','png']:
        layout={} if exact else dict(bbox_inches='tight',pad_inches=.12)
        fig.savefig(F/f'{name}.{fmt}',dpi=600 if fmt=='tiff' else 220,**layout,**({'pil_kwargs':{'compression':'tiff_lzw'}} if fmt=='tiff' else {}))
    plt.close(fig)
def panel(ax,a,title):
    ax.set_title(title,loc='left',pad=8)
    ax.text(-.09,1.055,a,transform=ax.transAxes,weight='bold',fontsize=9,va='bottom')
def data(n):return read(OUT/f'{n}.tsv')
def fig4():
    path=FIGURE_BASE/'Plotting_Scripts/plot_figures.py'
    style=path.with_name('figure_style.py')
    old=path.read_text(encoding='utf-8-sig')
    ns=dict(pd=pd,np=np,mpl=mpl,plt=plt,Line2D=Line2D,Patch=Patch)
    exec(compile(style.read_text(encoding='utf-8-sig'),str(style),'exec'),ns)
    init=old[old.index("STAGES="):old.index("def read(")]
    init+=old[old.index('def label('):old.index('def save(')]
    init+=old[old.index("width_in="):old.index("dom=read")]
    init+=old[old.index("def simple_id("):old.index("# Figure 3")]
    main=old[old.index("# Figure 4"):old.index("# Figure 5")]
    i=main.index('rob=[]'); j=main.index('matrix=stab',i)
    main=main[:i]+"""stab=pd.read_csv(target/'Table_S2_updated.tsv',sep='\\t').rename(columns={'total':'available','above':'above_null95'})
assert len(stab)==12 and stab.available.gt(0).all()
"""+main[j:]
    main=main.replace("write(tab,'Figure4_full_residual_gap')","").replace("save(f,'Figure_4')","export(f,'Figure_4_updated',exact=True)")
    effect=read(SRC/'Within_Between_Community_Distance_Results.tsv').query("branch=='Fungi'").copy()
    ns.update(read=lambda n:read(SRC/f'{n}.tsv'),effect=effect,export=export,target=OUT)
    exec(compile(init+'\n'+main,str(path),'exec'),ns)
def ecology():
    fig,axs=plt.subplots(2,2,figsize=(7.2,7.5),layout='constrained')
    a,b,c,d=axs.flat
    hill=data('Alpha_Hill_EqualDepth')
    names=list(SYSTEM.values())
    short=['Greenhouse','Covering soil','Tan']
    for j,order in enumerate([0,1]):
        for i,system in enumerate(names):
            q=hill[(hill.system==system)&(hill.order==order)].pivot(index='sample',columns='scope',values='hill_mean')
            u=2.1*j+.62*i
            for k,(scope,col) in enumerate([('Full',gray),('Residual',colors[i])]):
                g=q[scope]
                pos=u+(k-.5)*.18
                a.vlines(pos,g.quantile(.25),g.quantile(.75),color=col,lw=.8)
                a.scatter(pos,g.median(),color=col,s=11)
    a.set_xticks([0,.62,1.24,2.1,2.72,3.34],['GH','Cover','Tan']*2);a.set_yscale('log')
    a.set_xlabel('q = 0                         q = 1')
    a.set_ylabel('Effective ASVs (log scale)')
    a.legend(handles=[Line2D([],[],color=gray,marker='o',lw=0,label='Full'),Line2D([],[],color=blue,marker='o',lw=0,label='Residual')],loc='upper right',fontsize=6)
    panel(a,'a','Hill diversity at 1,837 reads')
    q=data('Beta_Baselga_Decomposition').query("scale=='stage comparison'")
    y=np.arange(len(q))
    b.barh(y,q.beta_sim,color=blue,height=.63,label='Turnover')
    b.barh(y,q.beta_sne,left=q.beta_sim,color=light,height=.63,label='Nestedness')
    b.scatter(q.abundance_Bray_mean,y,marker='D',color=orange,s=10,label='Bray–Curtis')
    labs=[f'{x.unit} {x.contrast}'.replace('cover ','').replace('Day ','') if str(x.unit).startswith(('C','N')) else (x.unit if x.unit.startswith('GH') else x.contrast) for x in q.itertuples()]
    b.set_yticks(y,labs,fontsize=6);b.invert_yaxis();b.set_xlim(0,1.03);b.set_xlabel('Dissimilarity')
    b.legend(fontsize=5.8,ncol=3,loc='upper center',bbox_to_anchor=(.45,-.16),handletextpad=.3,columnspacing=.75)
    panel(b,'b','Residual presence–absence dissimilarity')
    g=data('Residual_FungalTraits_Guilds_BySample')
    w=g.groupby(['system','unit','stage','guild']).percentage.mean().unstack('guild').fillna(0)
    order={'M':0,'A':1,'Pre':0,'Myc':1,'Prim':2,'Fruit':3,'0':0,'45':1,'90':2,'135':3}
    w=w.reindex(sorted(w.index,key=lambda a:(names.index(a[0]),str(a[1]),order[str(a[2])])))
    unknown='Unassigned / unmapped'
    guilds=[x for x in w.drop(columns=[unknown]).mean().nlargest(5).index]+[unknown]
    im=c.imshow(w[guilds].T,aspect='auto',cmap='Blues',vmin=0,vmax=100)
    c.set_yticks(range(len(guilds)),[g.replace('_',' ').capitalize() for g in guilds],fontsize=6)
    c.set_xticks(range(len(w)),[f'{u} {s}' if u!='cover' else s for _,u,s in w.index],rotation=60,ha='right',fontsize=5.5)
    for i in [5.5,9.5,13.5,17.5]: c.axvline(i,color='white',lw=1.2)
    fig.colorbar(im,ax=c,shrink=.62,label='% residual reads')
    panel(c,'c','FungalTraits lifestyle composition')
    z=data('CrossKingdom_Procrustes_Mantel')
    z=z[(z.pcoa_axes==3)&(z.permutation_scheme=='unrestricted')]
    keys=[('Greenhouse soil','Overall'),('Greenhouse soil','M'),('Greenhouse soil','A'),('Tan substrate','Overall'),('Tan substrate','C1'),('Tan substrate','C2'),('Tan substrate','NC')]
    for i,(system,grp) in enumerate(keys):
        t=z[(z.system==system)&(z.stratum==grp)].set_index('scope')
        for k,(metric,marker) in enumerate([('mantel_r','o'),('procrustes_r','s')]):
            p=t.loc['Full',metric]; q=t.loc['Residual',metric]
            yy=i+(k-.5)*.26
            d.plot([p,q],[yy,yy],color=gray,lw=.6)
            d.scatter(p,yy,facecolors='white',edgecolors=colors[0 if system==names[0] else 2],marker=marker,s=20)
            d.scatter(q,yy,color=colors[0 if system==names[0] else 2],marker=marker,s=13)
    d.axvline(0,color=light,lw=.7)
    d.set_yticks(range(len(keys)),['Greenhouse overall','Greenhouse M','Greenhouse A','Tan overall','Tan C1','Tan C2','Tan NC'])
    d.invert_yaxis();d.set_xlabel('Correlation')
    d.legend(handles=[
        Line2D([], [], marker='o', color=gray, lw=0, label='Mantel'),
        Line2D([], [], marker='s', color=gray, lw=0, label='Procrustes'),
        Line2D([], [], marker='o', markerfacecolor='white', markeredgecolor=blue, lw=0, label='Full ITS'),
        Line2D([], [], marker='o', markerfacecolor=blue, markeredgecolor=blue, lw=0, label='Residual ITS'),
    ], ncol=2, fontsize=6.5, loc='upper center', bbox_to_anchor=(.5,-.17),
       handletextpad=.35, columnspacing=1.5, labelspacing=.5)
    panel(d,'d','Bacterial–fungal coupling')
    export(fig,'Figure_New_Ecology')
def benchmark():
    dm=data('DM_Overdispersion_Sensitivity')
    sim=data('Synthetic_Benchmark_Summary')
    fig=plt.figure(figsize=(7.2,5.75),layout='constrained')
    g=fig.add_gridspec(2,2)
    a=fig.add_subplot(g[0,:]);b=fig.add_subplot(g[1,0]);c=fig.add_subplot(g[1,1])
    levels=['1','2','5','10','25','50','calibrated']
    for i,(system,q) in enumerate(dm.groupby('system',sort=False)):
        q=q.assign(margin=q.observed-q.null95)
        mx=q.pivot(index=['unit','contrast'],columns='level',values='margin').reindex(columns=levels)
        for _,y in mx.iterrows():a.plot(range(7),y,color=colors[i],alpha=.2,lw=.65)
        a.plot(range(7),mx.median(),color=colors[i],marker='o',ms=3,lw=1.2,label=system)
    a.axhline(0,color=gray,ls='--',lw=.7);a.set_xticks(range(7),['1','2','5','10','25','50','Empirical'])
    a.set(ylabel='Observed Bray–Curtis minus upper bound',xlabel='Variance inflation factor or replicate calibration')
    a.legend(loc='best',ncol=3)
    panel(a,'a','Sensitivity to Dirichlet–multinomial variation')
    for i,(scenario,q) in enumerate(sim.groupby('scenario')):
        b.plot(q.depth,q.full_centroid_mean,color=colors[i],ls='--',marker='o',ms=3)
        b.plot(q.depth,q.residual_centroid_mean,color=colors[i],marker='o',ms=3,label=f'Scenario {scenario}')
        c.plot(q.depth,q.finite_exceed_rate,color=colors[i],marker='o',ms=3)
        c.plot(q.depth,q.empirical_exceed_rate,color=colors[i],ls='--',marker='s',ms=3)
    for ax in (b,c):
        ax.set_xscale('log');ax.set_xticks([5000,15000,50000],['5k','15k','50k'])
        ax.xaxis.set_minor_locator(mpl.ticker.NullLocator())
        ax.set_xlabel('Reads per library')
    b.set_ylabel('Mean Bray–Curtis centroid distance');b.legend(loc='center right',fontsize=6)
    b.text(.02,.69,'Dashed: full\\nSolid: residual'.replace('\\n','\n'),transform=b.transAxes,fontsize=6)
    c.set_ylabel('Repetitions above reference');c.yaxis.set_major_formatter(PercentFormatter(1))
    c.text(.5, .94, 'Scenarios B & C (both references) &\nScenario A (empirical): 100%',
           transform=c.transAxes, ha='center', va='top', fontsize=6.5, color='#24343D')
    c.text(.5, .11, 'Scenario A (conditional): 4.0%–8.0%',
           transform=c.transAxes, ha='center', va='bottom', fontsize=6.5, color=blue)
    c.legend(handles=[Line2D([],[],color=gray,marker='o',label='Conditional'),
                      Line2D([],[],color=gray,marker='s',ls='--',label='Empirical')],
             fontsize=6, loc='center right')
    panel(b,'b','Full and residual composition')
    panel(c,'c','Detection in the benchmark')
    export(fig,'Figure_S5_DM_and_Benchmark')
def soil():
    s=data('Soil_Verified_Input')
    q=data('Soil_Community_Associations')
    fig,axes=plt.subplots(2,3,figsize=(7.2,5.35),layout='constrained')
    for j,(ax,var) in enumerate(zip(axes.flat,['pH','Total K','Available P','Available K','Organic matter'])):
        for i,(gh,g) in enumerate(s.groupby('greenhouse')):
            g=g.pivot(index='pair',columns='stage',values=var)
            for _,row in g.iterrows():ax.plot([0,1],row[['M','A']],color=colors[i],alpha=.32,lw=.7)
            ax.plot([0,1],g[['M','A']].mean(),color=colors[i],marker='o',ms=3,label=gh)
        ax.set_xticks([0,1],['M','A'])
        ax.set_ylabel('Soil pH' if var=='pH' else data('Soil_Variable_Units').set_index('variable').loc[var,'unit'])
        panel(ax,chr(97+j),var)
    axes[0,0].legend(fontsize=6)
    ax=axes[1,2]
    w=q.query("method=='PCoA vector fit R2'").pivot(index='variable',columns='stratum',values='estimate')[['Overall','M','A']]
    im=ax.imshow(w,aspect='auto',vmin=0,vmax=1,cmap='Blues')
    ax.set_xticks(range(3),w.columns);ax.set_yticks(range(len(w)),w.index,fontsize=6)
    fig.colorbar(im,ax=ax,label='Vector-fit R²',shrink=.72)
    panel(ax,'f','Residual fungal ordination')
    export(fig,'Figure_S6_Soil_Physicochemistry')
if __name__=='__main__':
    for f in sys.argv[1:] or ['fig4','ecology','benchmark','soil']: globals()[f]()

