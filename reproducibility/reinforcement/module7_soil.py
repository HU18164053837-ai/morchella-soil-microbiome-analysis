from common import *
from module6_coupling import bacteria,rank,pear
def main():
    m,x,t=cohort('local')
    y,bt=bacteria('local',m)
    z=residual(x,t)
    source=read(OUT/'Soil_Verified_Input.tsv').set_index('sample').loc[m.index]
    variables=read(OUT/'Soil_Variable_Units.tsv')
    co=read(FIGURE_BASE/'Source_Data/PCoA_coordinates.tsv').query("system=='Greenhouse' and scope=='Residual'").set_index('sample').loc[m.index]
    xy=co[['PCo1','PCo2']]
    v=source[variables.variable]
    metrics={}
    for genus in ['Mortierella','Botryotrichum','Alternaria']:
        metrics[genus]=props(z.values)[:,clean(t.Genus.loc[z.columns]).eq(genus)].sum(1)
    for key,level in [('Actinomycetota','Phylum'),('Pseudarthrobacter','Genus')]:
        metrics[key]=props(y.values)[:,clean(bt[level]).eq(key)].sum(1)
    metrics=pd.DataFrame(metrics,index=m.index)
    summary=[]; associations=[]
    M=m[m.stage=='M'].sort_values('pair'); A=m[m.stage=='A'].sort_values('pair')
    assert list(M.pair)==list(A.pair)
    vm=v.loc[M.index].set_axis(M.pair); va=v.loc[A.index].set_axis(A.pair)
    delta=va-vm
    md=metrics.loc[A.index].set_axis(A.pair)-metrics.loc[M.index].set_axis(M.pair)
    for group,ids in [('Overall',M.pair),*[(k,g.pair) for k,g in M.groupby('greenhouse')]]:
        for k,unit in variables[['variable','unit']].itertuples(index=False,name=None):
            a,b,d=(x.loc[ids,k] for x in (vm,va,delta))
            summary.append(dict(group=group,variable=k,unit=unit,pairs=len(ids),M_mean=a.mean(),M_sd=a.std(),A_mean=b.mean(),A_sd=b.std(),A_minus_M_mean=d.mean(),A_minus_M_sd=d.std()))
    groups=[('Overall',m.index),*[(s,g.index) for s,g in m.groupby('stage')]]
    for group,ids in groups:
        d=matrix(z.loc[ids].values)
        ix=np.triu_indices(len(ids),1)
        standardized=(v.loc[ids]-v.loc[ids].mean())/v.loc[ids].std()
        eu=np.linalg.norm(standardized.values[:,None,:]-standardized.values[None,:,:],axis=-1)
        associations.append(dict(stratum=group,n=len(ids),method='Mantel Spearman descriptive',variable='All 8 standardized soil variables',outcome='Residual fungi Bray–Curtis',estimate=pear(rank(d[ix]),rank(eu[ix]))))
        for name in v:
            pred=xy.loc[ids].to_numpy(); pred=np.c_[np.ones(len(pred)),pred]
            target=v.loc[ids,name].values
            coef=np.linalg.lstsq(pred,target,rcond=None)[0]
            ss=((target-target.mean())**2).sum()
            r2=1-((target-pred@coef)**2).sum()/ss
            associations.append(dict(stratum=group,n=len(ids),method='PCoA vector fit R2',variable=name,outcome='Frozen residual PCoA axes 1–2',estimate=r2,axis1_coef=coef[1],axis2_coef=coef[2]))
            for genus in metrics:
                associations.append(dict(stratum=group,n=len(ids),method='Spearman descriptive',variable=name,outcome=genus,estimate=pear(rank(target),rank(metrics.loc[ids,genus]))))
    for name in delta:
        for genus in md:
            associations.append(dict(stratum='Paired A–M',n=len(delta),method='Spearman descriptive',variable=name,outcome=genus,estimate=pear(rank(delta[name]),rank(md[genus]))))
    save(summary,'Greenhouse_Soil_Physicochemical_Summary')
    save(associations,'Soil_Community_Associations')
    save(delta.reset_index().assign(greenhouse=M.greenhouse.values),'Soil_Paired_Values')
if __name__=='__main__':main()

