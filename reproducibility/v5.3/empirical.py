from pathlib import Path
from itertools import combinations, product
import numpy as np
import pandas as pd

out=Path(__file__).resolve().parent
root=out.parent
old=root/'Phase5B_Manuscript_Reconstruction'
src=out/'Source_Data'
src.mkdir(exist_ok=True)
inputs=out/'Analysis_Inputs'
def read(p,index=None): return pd.read_csv(p,sep='\t',index_col=index)
def br(a,b): return float(np.abs(a-b).sum()/2)
def props(x):
    assert (x.sum(axis=1)>0).all()
    return x.div(x.sum(axis=1),axis=0)
rows=[]
pairs=[]
def compare(system,unit,branch,mode,x,a,b,ma,mb,matched=None):
    u=props(x.loc[a]);v=props(x.loc[b])
    def sample_dist(i,j):
        return br(x.loc[i]/x.loc[i].sum(),x.loc[j]/x.loc[j].sum())
    ar=[]
    for scope,iterator in [('within_baseline',combinations(a,2)),('within_follow',combinations(b,2)),('between',product(a,b)),('matched',matched or [])]:
        vals=[]
        for i,j in iterator:
            d=sample_dist(i,j)
            vals.append(d)
            pairs.append([system,unit,branch,mode,ma,mb,scope,i,j,d])
        ar.append(np.mean(vals) if vals else np.nan)
    c1,c2=u.mean(),v.mean()
    within=(ar[0]+ar[1])/2
    observed=ar[3] if matched else ar[2]
    rows.append([system,unit,branch,mode,ma,mb,len(a),len(b),*ar,within,observed,observed-within,br(c1,c2),np.mean([br(z,c1) for z in u.values]),np.mean([br(z,c2) for z in v.values()]) if False else np.mean([br(z,c2) for z in v.values]),'paired_mean' if matched else 'between_mean'])
def run(system,unit,counts,mor,branches,groups,matches=None):
    labels=list(groups)
    for bn,mask in branches.items():
        for mode,keep in [('full',mask),('residual',mask & ~mor)]:
            x=counts.loc[:,keep]
            for b in labels[1:]:
                a=labels[0]
                compare(system,unit,bn,mode,x,groups[a],groups[b],a,b,matches)

def domain(s):
    return s.astype(str).str.replace(r'^[a-z]__','',regex=True)

def local():
    p=inputs/'local'
    meta=read(p/'metadata.tsv')
    meta=meta[meta.group.isin(['M','A'])]
    full=read(p/'all.tsv','ASV_ID').T
    fungal=read(p/'fungal.tsv','ASV_ID').T
    tax=read(p/'taxonomy.tsv','ASV_ID')
    for gh,g in meta.groupby('greenhouse'):
        if not gh.startswith('GH'): continue
        m=g[g.group=='M'].set_index('pair')['sample']
        a=g[g.group=='A'].set_index('pair')['sample'].reindex(m.index)
        mapping=list(zip(m,a)); assert len(mapping)==3 and a.notna().all()
        for bn,x in [('all',full),('Fungi',fungal)]:
            mor=domain(tax.Genus.reindex(x.columns)).eq('Morchella')
            run('Greenhouse soil',gh,x,mor,{bn:np.ones(len(mor),dtype=bool)},{'M':m.tolist(),'A':a.tolist()},mapping)

def public(system,p,meta,key,groups):
    c=read(p/'ASV_counts.tsv',0)
    t=read(p/'UNITE_taxonomy.tsv',0).reindex(c.columns)
    assert t.index.equals(c.columns)
    mor=domain(t.Genus).eq('Morchella')
    markers={'all':np.ones(len(mor),dtype=bool),'Fungi':domain(t.Kingdom).eq('Fungi')}
    for unit,stages in groups.items():
        subset=meta if unit=='cover' else meta[meta.treatment_code.eq(unit)]
        run(system,unit,c,mor,markers,{stage:subset.loc[subset[key].eq(stage),'run'].tolist() for stage in stages})

local()
cover=read(inputs/'Cover_Metadata.tsv')
cover=cover[cover.project.eq('PRJNA1536759')]
public('Covering soil',inputs/'cover',cover,'stage',{'cover':['ACK','AM','AP','AS']})
tan=read(inputs/'Tan_Metadata.tsv')
tan=tan[tan.marker.eq('ITS')]
public('Tan substrate',inputs/'tan',tan,'time_code',{'OF1':['A','B','C','D'],'OF2':['A','B','C','D'],'NF':['B','C','D']})
header='system unit branch scope baseline follow n_baseline n_follow within_baseline within_follow between_mean matched_mean within_equal observed_mean observed_minus_within centroid_distance baseline_dispersion follow_dispersion statistic'.split()
df=pd.DataFrame(rows,columns=header)
assert len(df)==56 and df.observed_minus_within.notna().all()
df.to_csv(out/'Within_Between_Community_Distance_Results.tsv',sep='\t',index=False)
df.to_csv(src/'Within_Between_Community_Distance_Results.tsv',sep='\t',index=False)
pd.DataFrame(pairs,columns='system unit branch scope baseline follow pair_type sample_a sample_b Bray_Curtis'.split()).to_csv(src/'Sample_Pair_Distances.tsv',sep='\t',index=False)
print(df[df.scope.eq('residual')].groupby(['system','branch']).observed_minus_within.agg(['min','max','size']))

