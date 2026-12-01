from pathlib import Path
import csv
import numpy as np
root=Path(__file__).resolve().parents[1]
a=root/'local_processed'
def load(p):
    with p.open(encoding='utf-8-sig') as f:return list(csv.DictReader(f,delimiter='\t'))
tax=load(a/'downstream/ITS_v2_taxonomy/tables/fungal_asv_taxonomy.tsv')
mor={x['ASV_ID'] for x in tax if x['Genus']=='Morchella'}
c=load(a/'hpc_results/ITS_dada2_v1_corrected_v1/results/asv_count_table.tsv')
keep=np.array([r['ASV_ID'] not in mor for r in c])
rng=np.random.default_rng(20261126)
def br(a,b):return np.abs(a-b).sum(-1)/2
with (root/'Phase4B/Morchella_Compositional_Null_Model.tsv').open('w',newline='') as f:
    w=csv.writer(f,delimiter='\t')
    w.writerow('pair M_total A_total M_remaining A_remaining observed_full observed_remaining full_null95 remaining_null95 remaining_exceedances'.split())
    for s in c[0]:
        if not s.startswith('M'):continue
        x,y=(np.array([int(z[k]) for z in c]) for k in (s,'A'+s[1:]))
        u,v=x[keep],y[keep]
        positive=(u+v)>0;u,v=u[positive],v[positive]
        prob=(u+v)/(u+v).sum()
        a1=rng.multinomial(u.sum(),prob,2000)/u.sum()
        b1=rng.multinomial(v.sum(),prob,2000)/v.sum()
        residual=br(u/u.sum(),v/v.sum())
        full=br(a1*u.sum()/x.sum(),b1*v.sum()/y.sum())+br(x[~keep]/x.sum(),y[~keep]/y.sum())
        rn=br(a1,b1)
        w.writerow([s[1:],x.sum(),y.sum(),u.sum(),v.sum(),br(x/x.sum(),y/y.sum()),residual,np.quantile(full,.95),np.quantile(rn,.95),int((rn>=residual).sum())])
