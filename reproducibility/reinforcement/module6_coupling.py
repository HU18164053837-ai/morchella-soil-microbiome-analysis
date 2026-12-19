from common import *
def bacteria(k,m):
    if k=='local':
        p=BASE/'local_processed/downstream/16S_v1_silva_diversity/objects'
        x=read(p/'16S_clean_asv_count_table.tsv',0).T.loc[m.index]
        t=read(p/'16S_clean_taxonomy_silva1382.tsv',0).reindex(x.columns)
    else:
        p=BASE/'Phase5A/Tan2021_16S_Ecological_Results'
        x=read(p/'ASV_counts.tsv',0)
        t=read(p/'SILVA_taxonomy.tsv',0).reindex(x.columns)
        allm=read(I/'Tan_Metadata.tsv').set_index('run')
        keys=['treatment_code','time_code','replicate_label']
        a=allm.loc[m.index].rename_axis('run').reset_index()
        b=allm.loc[x.index].rename_axis('run').reset_index()
        pairs=a.merge(b,on=keys,validate='one_to_one',suffixes=('_ITS','_16S'))
        assert len(pairs)==33
        ids=pairs.set_index('run_ITS').loc[m.index,'run_16S']
        x=x.loc[ids.values].set_axis(m.index)
        save(pairs[[*keys,'run_ITS','run_16S','biosample_ITS','biosample_16S']],'Tan_Marker_Pair_Map')
    keep=clean(t.Kingdom).eq('Bacteria')
    assert keep.any() and (x.loc[:,keep].sum(1)>0).all()
    return x.loc[:,keep],t.loc[keep]
def rank(x):
    return pd.Series(x).rank().to_numpy(copy=True)
def pear(a,b):
    a=a-a.mean(); b=b-b.mean()
    return a@b/(np.linalg.norm(a)*np.linalg.norm(b)) if (a@a)*(b@b)>0 else np.nan
def pcoa(d,k):
    d2=d*d
    Gram=-.5*(d2-d2.mean(0)-d2.mean(1)[:,None]+d2.mean())
    val,vec=np.linalg.eigh(Gram)
    pos=val>1e-12
    q=vec[:,-k:]*np.sqrt(np.clip(val[-k:],0,None))
    return q/np.linalg.norm(q),val[-k:].sum()/val[pos].sum(),-val[val<0].sum()/np.abs(val).sum()
def permutations(group,rng):
    n=len(group); p=np.tile(np.arange(n),(9999,1))
    for s in dict.fromkeys(group):
        j=np.flatnonzero(np.array(group)==s)
        p[:,j]=j[np.argsort(rng.random((9999,len(j))),axis=1)]
    return p
def compare(a,b,p,k):
    ix=np.triu_indices(len(a),1)
    ar=rank(a[ix]); ar-=ar.mean(); ar/=np.linalg.norm(ar)
    r=rank(b[ix]); r-=r.mean(); r/=np.linalg.norm(r)
    rb=np.zeros_like(b); rb[ix]=r; rb[(ix[1],ix[0])]=r
    obs=ar@r
    null=rb[p[:,ix[0]],p[:,ix[1]]]@ar
    Q,qe,qn=pcoa(a,k); R,re,rn=pcoa(b,k)
    proc=lambda m: np.linalg.svd(m,compute_uv=False).sum(-1)
    corr=proc(Q.T@R)
    nullp=proc(np.einsum('ij,pik->pjk',Q,R[p]))
    return dict(mantel_r=obs,mantel_p=(1+(null>=obs-1e-12).sum())/10000,
                procrustes_r=corr,procrustes_m2=max(0,1-corr*corr),procrustes_p=(1+(nullp>=corr-1e-12).sum())/10000,
                pcoa_axes=k,bacteria_positive_inertia_fraction=qe,fungi_positive_inertia_fraction=re,
                bacteria_negative_absolute_fraction=qn,fungi_negative_absolute_fraction=rn)
def main():
    rng=np.random.default_rng(SEED)
    out=[]
    for k in ('local','tan'):
        m,x,t=cohort(k); y,_=bacteria(k,m)
        assert x.index.equals(y.index)
        z=residual(x,t)
        sizes=[('Overall',m.index,['all']*len(m),'unrestricted')]
        if k=='local':
            sizes.extend([('Overall',m.index,m.greenhouse.tolist(),'within greenhouse'),
                          ('Overall',m.index,(m.greenhouse+'_'+m.stage).tolist(),'within greenhouse and stage')])
            for stage,g in m.groupby('stage'):
                sizes.extend([(stage,g.index,['all']*len(g),'unrestricted'),(stage,g.index,g.greenhouse.tolist(),'within greenhouse')])
        else:
            sizes.append(('Overall',m.index,(m.treatment+'_'+m.stage.astype(str)).tolist(),'within treatment and day'))
            for tr,g in m.groupby('treatment'):
                sizes.extend([(tr,g.index,['all']*len(g),'unrestricted'),(tr,g.index,g.stage.astype(str).tolist(),'within day')])
        for group,ids,blocks,design in sizes:
            P=permutations(blocks,rng)
            a=matrix(y.loc[ids].values)
            for mode,x0 in [('Full',x),('Residual',z)]:
                b=matrix(x0.loc[ids].values)
                for axes in (3,2):
                    out.append(dict(system=SYSTEM[k],stratum=group,scope=mode,permutation_scheme=design,n=len(ids),requested_permutations=len(P),
                                    distinct_random_permutations=len(np.unique(P,axis=0)),**compare(a,b,P,axes)))
    save(out,'CrossKingdom_Procrustes_Mantel')
if __name__=='__main__':main()



