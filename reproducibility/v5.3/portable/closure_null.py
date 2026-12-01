from pathlib import Path
import csv
import numpy as np
root=Path(__file__).resolve().parents[1]
out=root/'Phase1C_Phase2C_Phase3B'
base=root
out.mkdir(exist_ok=True)
t=base/'local_processed/downstream/ITS_v2_taxonomy/tables'
def load(name):
    with (t/name).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f,delimiter='\t'))
tax={r['ASV_ID']:r['Genus'] for r in load('fungal_asv_taxonomy.tsv')}
c=load('fungal_asv_count_table.tsv')
ids=[s for s in c[0] if s.startswith('M')]
keep=np.array([tax[r['ASV_ID']]!='Morchella' for r in c])
rng=np.random.default_rng(20261126)
def dist(a,b):
    return np.abs(a-b).sum(axis=-1)/2
with (out/'Closure_Null_Paired.tsv').open('w',newline='') as f:
    w=csv.writer(f,delimiter='\t')
    w.writerow('pair greenhouse M_nonmorchella A_nonmorchella full_Bray residual_Bray full_null_median full_null_p95 residual_null_median residual_null_p95 residual_exceedance Mortierella_delta Botryotrichum_delta Alternaria_delta'.split())
    for s in ids:
        x,y=(np.array([int(r[k]) for r in c]) for k in (s,'A'+s[1:]))
        u,v=x[keep],y[keep]
        prob=(u+v)/(u+v).sum()
        sim_u=rng.multinomial(u.sum(),prob,2000)/u.sum()
        sim_v=rng.multinomial(v.sum(),prob,2000)/v.sum()
        null=dist(sim_u,sim_v); obs=dist(u/u.sum(),v/v.sum())
        f1,f2=u.sum()/x.sum(),v.sum()/y.sum()
        full_null=np.abs(sim_u*f1-sim_v*f2).sum(axis=1)/2+np.abs(x[~keep]/x.sum()-y[~keep]/y.sum()).sum()/2
        delta=v/v.sum()-u/u.sum()
        names=np.array([tax[r['ASV_ID']] for r in c])[keep]
        w.writerow([s[1:],s[1],u.sum(),v.sum(),dist(x/x.sum(),y/y.sum()),obs,*np.quantile(full_null,[.5,.95]),*np.quantile(null,[.5,.95]),(1+(null>=obs).sum())/2001,*[delta[names==g].sum() for g in ('Mortierella','Botryotrichum','Alternaria')]])
