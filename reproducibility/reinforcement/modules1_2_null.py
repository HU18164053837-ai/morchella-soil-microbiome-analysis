from common import *
def observed(z,na,metric):
    x=clr(z) if metric=='Aitchison' else props(z)
    a,b=x[:na].mean(0),x[na:].mean(0)
    return np.linalg.norm(a-b) if metric=='Aitchison' else br(a,b)
def simulate(z,na,metric,k,rng):
    n=z.sum(1)
    p=z.sum(0)/z.sum()
    result=[]
    k=np.broadcast_to(k,n.shape)
    for start in range(0,2000,100):
        a=np.zeros((100,len(p)))
        b=a.copy()
        for j,N in enumerate(n):
            if k[j]<=1:
                counts=rng.multinomial(int(N),p,size=100)
            else:
                concentration=max((N-k[j])/(k[j]-1),1e-6)
                prob=rng.dirichlet(concentration*p,size=100)
                counts=rng.multinomial(int(N),prob)
            dest=a if j<na else b
            dest+=clr(counts) if metric=='Aitchison' else counts/N
        u,v=a/na,b/(len(n)-na)
        result.extend(np.linalg.norm(u-v,axis=1) if metric=='Aitchison' else br(u,v))
    return np.asarray(result)
def calibrated(z):
    if len(z)<2:return np.nan
    depth=z.sum(1)
    q=props(z)
    p=q.mean(0)
    variance=q.var(0,ddof=1).sum()
    baseline=(1-(p*p).sum())*np.mean(1/depth)
    return max(1.,variance/baseline) if baseline>0 else np.nan

def main(mode):
    rng=np.random.default_rng(SEED)
    frozen=read(BASE/'Phase5A/Cross_Study_Compositional_Null_Results.tsv')
    lexemes=pd.read_csv(BASE/'Phase5A/Cross_Study_Compositional_Null_Results.tsv',sep='\t',dtype=str)
    spelling={(r.study,r.unit if r.study=='local' else r.Morchella_removed_contrast,r.feature_set,r.metric):r for r in lexemes.itertuples()}
    old={(r.study,r.unit if r.study=='local' else r.Morchella_removed_contrast,r.feature_set,r.metric):r for r in frozen.itertuples()}
    checks=[]; result=[]; calibration=[]
    for k,archive in [('local','local'),('cover','PRJNA1536759'),('tan','Tan2021')]:
        for branch in (['Fungi','all'] if mode=='ait' else ['Fungi']):
            m,x,t=cohort(k,branch)
            x=residual(x,t)
            if mode=='dm':
                keys=['stage'] if k=='local' else ['treatment','stage']
                for key,g in m.groupby(keys):
                    calibration.append(dict(system=SYSTEM[k],group=str(key),libraries=len(g),effective_vif=calibrated(x.loc[g.index].values),interpretation='observed replicate heterogeneity; aggregate biological/technical'))
            for u,a,b,ia,ib in contrasts(k,m):
                z=x.loc[ia+ib].values; z=z[:,z.sum(0)>0]
                if k=='local': key=u
                elif k=='cover': key=f'ACK_to_{next(v for v in C if C[v]==b)}'
                else: key=f'{next(v for v in T if T[v]==u)}:{a}_to_{b}'
                def metadata(metric):
                    return dict(system=SYSTEM[k],unit=(u if k=='local' else ('—' if k=='cover' else u)),contrast=label(a,b),feature_set=branch,metric=metric,
                                statistic='paired-position distance' if k=='local' else 'stage-centroid distance',n_baseline=len(ia),n_follow=len(ib),active_features=z.shape[1])
                tests=['Bray','Aitchison'] if mode=='ait' else ['Bray']
                for metric in tests:
                    obs=observed(z,len(ia),metric)
                    prior=old.get((archive,key,branch,metric))
                    if prior:
                        assert abs(prior.observed-obs)<1e-10,(archive,key,obs,prior.observed)
                        checks.append(dict(**metadata(metric),reconstructed=obs,frozen=prior.observed,absolute_error=abs(prior.observed-obs)))
                    if mode=='ait':
                        if prior:
                            q,tail,obs,origin=prior.null95,prior.MC_tail,prior.observed,'frozen v5.3'
                        else:
                            sampled=simulate(z,len(ia),metric,1,rng)
                            q,tail,origin=np.quantile(sampled,.95),(1+sum(sampled>=obs))/2001,'new Aitchison'
                        above=obs>q
                        if prior:
                            original=spelling[(archive,key,branch,metric)]
                            obs,q,tail=original.observed,original.null95,original.MC_tail
                        result.append(dict(**metadata(metric),observed=obs,null95=q,MC_tail=tail,above=above,source=origin))
                    else:
                        def est(ids,stage):
                            if k=='local': g=m.index[m.stage==stage]
                            else: g=m.index[(m.treatment==u)&(m.stage==stage)]
                            return calibrated(x.loc[g].values)
                        va,vb=est(ia,a),est(ib,b)
                        for lev in [1,2,5,10,25,50,'calibrated']:
                            vif=([va]*len(ia)+[vb]*len(ib)) if lev=='calibrated' else lev
                            v=simulate(z,len(ia),metric,vif,rng)
                            q=np.quantile(v,.95)
                            result.append(dict(**metadata(metric),level=lev,observed=obs,null95=q,above=obs>q,MC_tail=(1+sum(v>=obs))/2001,
                                               baseline_vif=va if lev=='calibrated' else lev,follow_vif=vb if lev=='calibrated' else lev,
                                               minimum_depth=int(z.sum(1).min()),frozen_multinomial_null95=prior.null95))
        print(mode,k,'complete',flush=True)
    df=pd.DataFrame(result)
    if mode=='ait':
        df.to_csv(OUT/'Table_S6_updated.tsv',sep='\t',index=False)
        ss=df.groupby(['system','feature_set','metric','statistic'],sort=False).above.agg(total='size',above='sum').reset_index()
        assert len(df)==80 and len(ss)==12 and len(checks)==56
        save(ss,'Table_S2_updated');save(checks,'Frozen_Null_Observed_Verification')
    else:
        assert len(df)==140 and df.query("level==1").above.all()
        save(df,'DM_Overdispersion_Sensitivity');save(calibration,'DM_Empirical_Calibration')
if __name__=='__main__': main(sys.argv[1])

