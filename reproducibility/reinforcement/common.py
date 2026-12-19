from pathlib import Path
import numpy as np
import pandas as pd
import sys, hashlib
OUT=Path(__file__).resolve().parent
ROOT=OUT.parent
BASE=ROOT/'v5.3'
FIGURE_BASE=ROOT/'v5.3.1'
I=BASE/'Analysis_Inputs'
SEED=20261126
SYSTEM={'local':'Greenhouse soil','cover':'Covering soil','tan':'Tan substrate'}
T={'OF1':'C1','OF2':'C2','NF':'NC'}
D=dict(zip('ABCD',[0,45,90,135]))
C=dict(zip(['ACK','AM','AP','AS'],['Pre','Myc','Prim','Fruit']))
def read(p,index=None): return pd.read_csv(p,sep='\t',index_col=index)
def save(x,n): pd.DataFrame(x).to_csv(OUT/f'{n}.tsv',sep='\t',index=False,float_format='%.17g')
def clean(x): return x.fillna('').astype(str).str.replace(r'^[a-z]__','',regex=True)
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def props(x):
    s=x.sum(axis=-1,keepdims=True)
    assert (s>0).all()
    return x/s
def br(u,v): return np.abs(u-v).sum(axis=-1)/2
def clr(x):
    z=np.log(x+.5)
    return z-z.mean(axis=-1,keepdims=True)
def cohort(k,branch='Fungi'):
    p=I/k
    if k=='local':
        m=read(p/'metadata.tsv').query("group in ['M','A']").set_index('sample')
        x=read(p/('fungal.tsv' if branch=='Fungi' else 'all.tsv'),0).T.loc[m.index]
        t=read(p/'taxonomy.tsv',0).reindex(x.columns)
        m=m.assign(treatment=m.greenhouse,stage=m.group)
    else:
        x=read(p/'ASV_counts.tsv',0)
        t=read(p/'UNITE_taxonomy.tsv',0).reindex(x.columns)
        if branch=='Fungi':
            keep=clean(t.Kingdom).eq('Fungi')
            x,t=x.loc[:,keep],t.loc[keep]
        if k=='cover':
            m=read(I/'Cover_Metadata.tsv').query("project=='PRJNA1536759'").set_index('run').loc[x.index]
            m=m.assign(treatment='cover',stage=m.stage.map(C))
        else:
            m=read(I/'Tan_Metadata.tsv').query("marker=='ITS'").set_index('run').loc[x.index]
            m=m.assign(treatment=m.treatment_code.map(T),stage=m.time_code.map(D))
    assert len(x)==dict(local=18,cover=24,tan=33)[k] and m.index.is_unique
    assert (x.to_numpy()>=0).all() and np.issubdtype(x.to_numpy().dtype,np.integer)
    return m,x,t
def residual(x,t): return x.loc[:,~clean(t.Genus).eq('Morchella')]
def contrasts(k,m,grouped=False):
    if k=='local':
        for key,g in m.groupby('greenhouse' if grouped else 'pair'):
            a=g[g.stage=='M'].sort_values('pair')
            b=g[g.stage=='A'].sort_values('pair')
            assert a.pair.tolist()==b.pair.tolist()
            yield key,'M','A',list(a.index),list(b.index)
    else:
        for key,g in m.groupby('treatment'):
            stages=list(C.values()) if k=='cover' else sorted(g.stage.unique())
            for s in stages[1:]:
                yield key,stages[0],s,list(g.index[g.stage==stages[0]]),list(g.index[g.stage==s])
def label(a,b): return ('Day ' if isinstance(a,(int,np.integer)) else '')+f'{a}–{b}'
def matrix(x):
    p=props(x)
    return np.array([br(row,p) for row in p])

