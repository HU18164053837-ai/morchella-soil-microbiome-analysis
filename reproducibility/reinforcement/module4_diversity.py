from common import *
def main():
    rng=np.random.default_rng(SEED)
    cohorts={k:cohort(k) for k in SYSTEM}
    dep=min(int(residual(x,t).sum(1).min()) for m,x,t in cohorts.values())
    assert dep==1837
    rows=[]; beta=[]
    for k,(m,x,t) in cohorts.items():
        z=residual(x,t); pres=None
        for scope,arr in [('Full',x),('Residual',z)]:
            vals=arr.values
            draws=np.stack([rng.multivariate_hypergeometric(row,dep,size=100) for row in vals],axis=1)
            if scope=='Residual': pres=draws>0
            p=draws/dep
            h0=(draws>0).sum(-1)
            logs=np.zeros_like(p)
            np.log(p,out=logs,where=p>0)
            h1=np.exp(-(p*logs).sum(-1))
            h2=1/(p*p).sum(-1)
            for j,s in enumerate(arr.index):
                for order,h in enumerate([h0,h1,h2]):
                    rows.append(dict(system=SYSTEM[k],unit=m.loc[s,'treatment'],stage=m.loc[s,'stage'],scope=scope,
                                     sample=s,pair=m.loc[s,'pair'] if k=='local' else '',order=order,depth=dep,
                                     hill_mean=h[:,j].mean(),subsampling_sd=h[:,j].std(ddof=1)))
        inds={s:j for j,s in enumerate(z.index)}
        dist=matrix(z.values)
        for grouped in ([False,True] if k=='local' else [True]):
            for u,a,b,aa,bb in contrasts(k,m,grouped):
                if k=='local' and not grouped:
                    ij=list(zip(aa,bb))
                else: ij=[(i,j) for i in aa for j in bb]
                sor=[];sim=[];bray=[]
                for i,j in ij:
                    A,B=pres[:,inds[i]],pres[:,inds[j]]
                    joint=(A&B).sum(-1)
                    left,right=A.sum(-1)-joint,B.sum(-1)-joint
                    mn=np.minimum(left,right)
                    sor.append((left+right)/(2*joint+left+right))
                    sim.append(mn/(joint+mn))
                    bray.append(dist[inds[i],inds[j]])
                s,q=np.mean(sor),np.mean(sim)
                beta.append(dict(system=SYSTEM[k],unit=u,contrast=label(a,b),scale='position' if not grouped else 'stage comparison',
                                 pair_type='matched-position' if not grouped else 'all cross-stage pairs',pairs=len(ij),
                                 depth=dep,iterations=100,beta_sor=s,beta_sim=q,beta_sne=s-q,turnover_fraction=q/s if s else np.nan,
                                 abundance_Bray_mean=np.mean(bray)))
    a=pd.DataFrame(rows)
    assert len(a)==450 and len(beta)==23
    save(a,'Alpha_Hill_EqualDepth')
    gr=['system','unit','stage','scope','order']
    save(a.groupby(gr).hill_mean.agg(n='size',mean='mean',sd='std').reset_index(),'Alpha_Hill_Stage_Summary')
    g=a.query("system=='Greenhouse soil'").pivot(index=['unit','pair','scope','order'],columns='stage',values='hill_mean').reset_index()
    g['A_minus_M']=g.A-g.M
    save(g,'Alpha_Hill_Paired_Changes')
    save(g.groupby(['unit','scope','order']).A_minus_M.agg(n='size',mean_change='mean',sd_change='std').reset_index(),'Alpha_Hill_Paired_Greenhouse_Summary')
    assert all(b['beta_sne']>=-1e-12 for b in beta)
    save(beta,'Beta_Baselga_Decomposition')
if __name__=='__main__':main()


