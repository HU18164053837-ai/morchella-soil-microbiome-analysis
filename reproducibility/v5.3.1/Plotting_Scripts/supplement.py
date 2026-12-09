# Executed by plot_figures.py using the common style and export function.
stages=['raw_pairs','primer_retained','filtered','merged','nonchim_reads']
stage_names=['Raw','Primer','Filtered','Merged','Nonchimeric']
f=canvas(2.9,155);g=f.add_gridspec(1,2)
qc_rows=[]
totals=[]
for i,marker in enumerate(['ITS','16S']):
    ax=f.add_subplot(g[0,i]); label(ax,chr(97+i))
    q=read(f'Tan_{marker}_Run_QC')
    assert len(q)==33 and q.raw_pairs.gt(0).all()
    pooled=100*q[stages].sum()/q.raw_pairs.sum()
    for _,r in q.iterrows():
        y=np.asarray([100*float(r[k])/r.raw_pairs for k in stages])
        ax.plot(range(5),y,color=MARKER[i],alpha=.17,lw=.55,zorder=1)
        for stage,value in zip(stages,y):qc_rows.append((marker,r.run,stage,value))
    for stage,pct in pooled.items():totals.append((marker,stage,pct))
    ax.plot(range(5),pooled,color=MARKER[i],lw=1.65,marker='o',ms=3.6,zorder=3)
    ax.annotate(f'{pooled.iloc[-1]:.1f}%',(4,pooled.iloc[-1]),xytext=(-4,-13),textcoords='offset points',ha='right',fontsize=6.9,weight='bold',color=INK)
    ax.set_xticks(range(5),stage_names,fontsize=5.6)
    ax.set(xlim=(-.25,4.34),ylim=(0,103),title=f'{marker} · 33 libraries')
    ax.set_ylabel('Raw pairs retained (%)')
    grid(ax)
f.get_layout_engine().set(rect=(0,.06,1,.94))
f.legend(handles=[Line2D([],[],color=MARKER[0],lw=.65,alpha=.5,label='Individual libraries'),Line2D([],[],color=INK,lw=1.5,marker='o',label='Pooled totals',ms=3)],loc='lower center',ncol=2)
write(pd.DataFrame(qc_rows,columns=['marker','run','stage','percent_raw_pairs']),'FigureS1_library_retention')
write(pd.DataFrame(totals,columns=['marker','stage','percent_raw_pairs']),'FigureS1_pooled_retention')
save(f,'Figure_S1',SUP)

f=canvas(3.3,137);ax=f.add_subplot()
q=read('Sample_Pair_Distances').query("system=='Greenhouse soil' and branch=='Fungi' and pair_type=='matched'").copy()
q['position']=q.sample_a.str[1:]
wide=q.pivot(index=['unit','position'],columns='scope',values='Bray_Curtis')
assert len(wide)==9
yy=[]; names=[]; data=[]
for h,(gh,g) in enumerate(wide.groupby(level=0)):
    for n,(k,r) in enumerate(g.iterrows()):
        y=h*4.65+n
        yy.append(y);names.append(k[1])
        c=SYSTEM[h]
        ax.plot([r.full,r.residual],[y,y],color=c,alpha=.42,lw=.6)
        ax.scatter(r.full,y,s=13,facecolors='white',edgecolors=c,lw=.65)
        ax.scatter(r.residual,y,s=7,facecolors=c,edgecolors='white',lw=.25)
        data.append((gh,k[1],'position',r.full,r.residual))
    m=g.mean()
    y=h*4.65+3
    yy.append(y);names.append(f'{gh} mean')
    dumbbell(ax,m.full,m.residual,y,SYSTEM[h])
    data.append((gh,'','greenhouse mean',m.full,m.residual))
    if h<2:ax.axhline(y+.82,color=LIGHT,lw=.65)
ax.set_yticks(yy,names)
ax.invert_yaxis();ax.set(xlim=(0,1),xlabel='Matched-position Bray–Curtis distance')
ax.legend(handles=[symbol('o',INK,'Full',False),symbol('o',INK,'Residual')],loc='upper left',ncol=2)
grid(ax,'x');write(pd.DataFrame(data,columns=['greenhouse','position','summary','full','residual']),'FigureS2_matched_distances')
save(f,'Figure_S2',SUP)

f=canvas(3.2,170);g=f.add_gridspec(1,3,width_ratios=[.88,1,1.45])
rows=[]
for j,system in enumerate(['Greenhouse soil','Covering soil','Tan substrate']):
    ax=f.add_subplot(g[0,j]); label(ax,chr(97+j))
    a=effect[effect.system.eq(system)].pivot(index=['unit','baseline','follow'],columns='scope',values=['baseline_dispersion','follow_dispersion'])
    keys=sorted(a.index,key=lambda k:contrast_key(*k))
    for i,k in enumerate(keys):
        for m,(metric,c) in enumerate([('baseline_dispersion',WITHIN),('follow_dispersion',ACROSS)]):
            r=a.loc[k,metric]
            dumbbell(ax,r['full'],r['residual'],i+(m-.5)*.30,c)
            rows.append([system,*k,metric,r['full'],r['residual']])
    ax.set_yticks(range(len(keys)),[simple_id(*k) for k in keys],fontsize=6)
    ax.invert_yaxis();ax.set(xlim=(0,.68),xlabel='Mean sample-to-centroid distance',title=system)
    grid(ax,'x')
f.get_layout_engine().set(rect=(0,.1,1,.9))
f.legend(handles=[symbol('o',WITHIN,'Baseline stage'),symbol('o',ACROSS,'Later stage'),symbol('o',INK,'Full',False),symbol('o',INK,'Residual')],loc='lower center',ncol=4)
write(pd.DataFrame(rows,columns=['system','unit','baseline','follow','statistic','full','residual']),'FigureS4_centroid_dispersion')
save(f,'Figure_S4',SUP)

