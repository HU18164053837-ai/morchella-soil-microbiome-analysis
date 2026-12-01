import csv
from pathlib import Path
from collections import defaultdict
import numpy as np
r=Path(__file__).resolve().parents[1]
o=r/'Phase4B'
def matrix(name):
    with ((r/'Analysis_Inputs/cover')/name).open(encoding='utf-8-sig') as f:
        rows=list(csv.reader(f,delimiter='\t'))
    header=rows[0]
    assert len(set(x[0] for x in rows[1:]))==len(rows)-1
    return header,{x[0]:x[1:] for x in rows[1:]}
seq,c=matrix('ASV_counts.tsv')
ranks,t=matrix('UNITE_taxonomy.tsv')
if seq[0]=='':seq=seq[1:]
if ranks[0]=='':ranks=ranks[1:]
with (r/'Phase4A/Public_Run_Stage_Map.tsv').open(encoding='utf-8-sig') as f:
    stages={x['run']:x['stage'] for x in csv.DictReader(f,delimiter='\t') if x['project']=='PRJNA1536759'}
def save(name,header,rows):
    with (o/name).open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(header.split());w.writerows(rows)
samples=sorted(c)
x=np.array([c[s] for s in samples],dtype=int)
assert x.shape[1]==len(seq)
kingdom=np.array([t[k][ranks.index('Kingdom')].removeprefix('k__') for k in seq])
genus=np.array([t[k][ranks.index('Genus')].removeprefix('g__') for k in seq])
rng=np.random.default_rng(20261126)
alpha=[];beta=[];effects=[];nulls=[]
def br(u,v):return abs(u-v).sum(-1)/2
for branch,mask in [('Fungi',kingdom=='Fungi'),('all',np.ones(len(seq),bool))]:
    gen=genus[mask]; y=x[:,mask]
    mor=gen=='Morchella'
    total=y.sum(1); z=y[:,~mor]; residual=z.sum(1)
    valid=total>0; usable=residual>0
    rel=np.divide(y,total[:,None],where=valid[:,None],out=np.zeros_like(y,dtype=float))
    rem=np.divide(z,residual[:,None],where=usable[:,None],out=np.zeros_like(z,dtype=float))
    for i,s in enumerate(samples):
        frac=rel[i,mor].sum();count=y[i,mor].sum()
        alpha.append((branch,s,stages[s],total[i],count,frac,count>0,count>=10 and frac>=.001,(y[i]>0).sum(),-(rel[i]*np.log(np.maximum(rel[i],1e-300))).sum() if valid[i] else 'NA'))
        for j in range(i):
            beta.append((branch,s,samples[j],stages[s],stages[samples[j]],br(rel[i],rel[j]) if valid[i] and valid[j] else 'NA',br(rem[i],rem[j]) if usable[i] and usable[j] else 'NA'))
    gkeys=sorted(set(gen)); gc=np.array([y[:,gen==g].sum(1) for g in gkeys]).T
    gr=np.divide(gc,total[:,None],where=valid[:,None],out=np.zeros_like(gc,dtype=float))
    sc=np.array([stages[s] for s in samples]);base=(sc=='ACK')&valid
    for follow in ('AM','AP','AS'):
        other=(sc==follow)&valid
        if not base.any() or not other.any():continue
        observed=(gc>=10)&(gr>=.001);inc=(observed[base].mean(0)>=.2)|(observed[other].mean(0)>=.2)
        for pc in (.5,1):
            clr=np.log(gc+pc);clr-=clr.mean(1)[:,None]
            for j,g in enumerate(gkeys):
                if inc[j] and g not in ('NA','Unassigned',''):
                    effects.append((branch,follow,g,pc,gr[base,j].mean(),gr[other,j].mean(),clr[other,j].mean()-clr[base,j].mean()))
        ia=np.flatnonzero(base&usable);ib=np.flatnonzero(other&usable)
        if not len(ia) or not len(ib):continue
        pp=z[np.r_[ia,ib]].sum(0);pp=pp/pp.sum()
        def simulated_center(ix):
            return sum(rng.multinomial(int(residual[i]),pp,2000)/residual[i] for i in ix)/len(ix)
        sim=br(simulated_center(ia),simulated_center(ib))
        obs=br(rem[ia].mean(0),rem[ib].mean(0))
        nulls.append((branch,follow,len(ia),len(ib),obs,*np.quantile(sim,[.5,.95]),int((sim>=obs).sum())))
save('Public_Alpha_Morchella.tsv','branch run stage depth Morchella_reads fraction any_detected robust_detected richness Shannon',alpha)
save('Public_Beta.tsv','branch run1 run2 stage1 stage2 Bray_full Bray_minus_Morchella',beta)
save('Public_Genus_Effects.tsv','branch contrast_vs_ACK genus pseudocount mean_ACK mean_follow CLR_change',effects)
save('Public_Closure_Null.tsv','branch contrast_vs_ACK n_ACK n_follow observed_centroid_Bray null_median null95 exceedances_of_2000',nulls)
