from common import *
from itertools import combinations
def main():
    rng=np.random.default_rng(SEED)
    m,x,t=cohort('cover')
    x=residual(x,t)
    # Estimate lognormal spread from 200 top ranks in mean residual covering-soil composition.
    p=np.sort(props(x.values).mean(0))[-200:]
    sigma=np.log(p).std(ddof=1)
    rows=[]
    inner=499
    for dep in [5000,15000,50000]:
        for scenario in ['A','B','C']:
            for rep in range(200):
                baseline=props(np.exp(rng.normal(0,sigma,200)))
                if scenario=='A':
                    follow=baseline
                elif scenario=='B':
                    effect=np.ones(200)
                    change=rng.choice(200,60,replace=False)
                    effect[change]=rng.uniform(2,5,60)**np.r_[np.ones(30),-np.ones(30)]
                    follow=props(baseline*effect)
                else:
                    follow=baseline[rng.permutation(200)]
                counts=np.vstack([rng.multinomial(dep,np.r_[.001,.999*baseline],size=6),
                                  rng.multinomial(dep,np.r_[.85,.15*follow],size=6)])
                zz=counts[:,1:]
                zz=zz[:,zz.sum(0)>0]
                qs=zz.sum(0)/zz.sum()
                ns=zz.sum(1)
                def measures(y):
                    a,b=y[:6],y[6:]
                    between=br(a[:,None],b).mean()
                    ix=np.triu_indices(6,1)
                    within=(br(a[ix[0]],a[ix[1]]).mean()+br(b[ix[0]],b[ix[1]]).mean())/2
                    return br(a.mean(0),b.mean(0)),between-within
                fa,fg=measures(props(counts))
                ra,rg=measures(props(zz))
                ref=sum((1 if i<6 else -1)*rng.multinomial(int(n),qs,size=inner)/(6*n) for i,n in enumerate(ns))
                bound=np.quantile(np.abs(ref).sum(1)/2,.95)
                rows.append(dict(scenario=scenario,depth=dep,replicate=rep+1,full_centroid=fa,full_gap=fg,
                                 residual_centroid=ra,residual_gap=rg,null95=bound,finite_exceed=ra>bound,
                                 empirical_exceed=rg>0,combined_exceed=(ra>bound and rg>0),
                                 truth_background_Bray=br(baseline,follow),lognormal_sigma=sigma,conditional_draws=inner))
            print(scenario,dep,'complete',flush=True)
    q=pd.DataFrame(rows)
    save(q,'Synthetic_Benchmark_Replicates')
    save(q.groupby(['scenario','depth']).agg(replicates=('replicate','size'),full_centroid_mean=('full_centroid','mean'),
        full_gap_mean=('full_gap','mean'),residual_centroid_mean=('residual_centroid','mean'),
        residual_gap_mean=('residual_gap','mean'),finite_exceed_rate=('finite_exceed','mean'),
        empirical_exceed_rate=('empirical_exceed','mean'),combined_exceed_rate=('combined_exceed','mean'),
        truth_background_Bray_mean=('truth_background_Bray','mean'),lognormal_sigma=('lognormal_sigma','first')).reset_index(),
         'Synthetic_Benchmark_Summary')
if __name__=='__main__':main()

