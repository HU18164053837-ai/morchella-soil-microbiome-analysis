import csv
import sys
from pathlib import Path
from itertools import combinations
import numpy as np

root=Path(__file__).resolve().parents[1]
out=root/'Phase5A'
rng=np.random.default_rng(20261126)
def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f,delimiter='\t'))
def mat(p):
    with p.open(encoding='utf-8-sig',newline='') as f:
        x=list(csv.reader(f,delimiter='\t'))
    h=x[0][1:] if x[0][0]=='' else x[0]
    r={z[0]:z[1:] for z in x[1:]}
    assert len(r)==len(x)-1 and all(len(k)==len(h) for k in r.values()),p
    return h,r
def save(p,h,data):
    with p.open('w',encoding='utf-8',newline='') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(h.split());w.writerows(data)
metadata={x['run']:x for x in rows(root/'Phase4B/Tan2021_Run_Crosswalk.tsv')}
days=dict(A=0,B=45,C=90,D=135)
def relative(x):
    n=x.sum(1)
    return np.divide(x,n[:,None],where=n[:,None]>0,out=np.zeros_like(x,dtype=float))
def br(a,b):return np.abs(a-b).sum(-1)/2
def clr(x,pc=.5):
    z=np.log(x+pc);return z-z.mean(-1,keepdims=True)
def spread(x):return br(x,x.mean(0)).mean()
for marker in (sys.argv[1:] or ('ITS','16S')):
    p=out/f'Tan2021_{marker}_Ecological_Results'
    seq,counts=mat(p/'ASV_counts.tsv')
    ranks,tax=mat(p/('SILVA_taxonomy.tsv' if marker == '16S' else 'UNITE_taxonomy.tsv'))
    assert set(seq)<=set(tax)
    ids=sorted(k for k,v in metadata.items() if v['marker']==marker)
    assert len(ids)==33 and set(counts)<=set(ids)
    x=np.array([counts.get(s,[0]*len(seq)) for s in ids],dtype=np.int64)
    assert (x>=0).all()
    k=np.array([tax[s][ranks.index('Kingdom')].removeprefix('k__') for s in seq])
    g=np.array([tax[s][ranks.index('Genus')].removeprefix('g__') for s in seq])
    ph=np.array([tax[s][ranks.index('Phylum')].removeprefix('p__') for s in seq])
    tr=np.array([metadata[s]['treatment_code'] for s in ids])
    day=np.array([days[metadata[s]['time_code']] for s in ids])
    qc=rows(p/'primer_qc.tsv')
    merged={z['run']:z for z in rows(p/'merge_tracking.tsv')}
    # R write.table retains a row-name field without a corresponding header.
    with (p/'read_filter.tsv').open(newline='') as f:
        filtered={Path(z[0]).name.split('_')[0]:int(z[2]) for z in list(csv.reader(f,delimiter='\t'))[1:]}
    stages=[]
    for q in qc:
        s=q['file'].split('_')[0]
        i=ids.index(s); n=int(q['input_pairs']); trimmed=int(q['retained_pairs'])
        mg=int(merged.get(s,{}).get('merged',0))
        fin=int(x[i].sum())
        assert int(merged.get(s,{}).get('nonchim',0))==fin
        ff=filtered.get(s,0)
        assert n>=trimmed>=ff>=mg>=fin
        stages.append((s,tr[i],day[i],n,trimmed,ff,mg,fin,trimmed/n,ff/n,mg/n,fin/n))
    assert len(stages)==33
    save(p/'Run_QC.tsv','run treatment day raw_pairs primer_retained filtered merged nonchim_reads primer_fraction filtered_fraction merged_fraction final_fraction',stages)
    grouped=[]
    for treat,t in sorted({(z[1],z[2]) for z in stages}):
        v=[z for z in stages if z[1]==treat and z[2]==t]
        sums=np.sum([z[3:8] for z in v],axis=0)
        grouped.append((treat,t,len(v),*sums,*(sums[1:]/sums[0])))
    save(p/'Stage_QC.tsv','treatment day n raw_pairs primer_retained filtered merged nonchim_reads primer_fraction filtered_fraction merged_fraction final_fraction',grouped)
    save(p/'Annotation_QC.tsv','rank total_ASVs assigned_ASVs total_reads reads_in_assigned_ASVs',
        [(rank,len(seq),sum(ok),x.sum(),x[:,ok].sum()) for rank in ranks
        for ok in [np.array([tax[s][ranks.index(rank)] not in ('NA','','unidentified') for s in seq])]])
    tracks=[]; trajectories=[]; effects=[]; distances=[]; nulls=[]; controls=[]; act=[]; beta=[]
    for branch,mask in [('all',np.ones(len(seq),bool)),('Fungi' if marker=='ITS' else 'Bacteria',k==('Fungi' if marker=='ITS' else 'Bacteria'))]:
        y=x[:,mask]; gen=g[mask]; phy=ph[mask]
        d=y.sum(1); rel=relative(y); mor=gen=='Morchella'
        yc=y[:,~mor]; rc=relative(yc); nd=yc.sum(1)
        mc=y[:,mor].sum(1); mf=rel[:,mor].sum(1)
        keys=sorted(set(gen)); assert keys
        gc=np.stack([y[:,gen==z].sum(1) for z in keys],axis=1)
        gr=relative(gc)
        for i,s in enumerate(ids):
            tracks.append((branch,s,tr[i],day[i],metadata[s]['replicate_label'],d[i],mc[i],mf[i] if d[i] else 'NA',mc[i]>0,mc[i]>=10 and mf[i]>=.001,(y[i]>0).sum(),-(rel[i]*np.log(np.maximum(rel[i],1e-300))).sum() if d[i] else 'NA'))
            if not d[i]:continue
            for j in range(i):
                if d[j]:beta.append((branch,ids[j],s,br(rel[j],rel[i]),br(rc[j],rc[i]) if nd[i] and nd[j] else 'NA'))
        for treat in sorted(set(tr)):
            unique=sorted(set(day[tr==treat])); base=unique[0]
            for t in unique:
                ix=np.flatnonzero((tr==treat)&(day==t)&(d>0))
                if not len(ix):continue
                order=np.argsort(-gr[ix].mean(0))
                dominant=';'.join(f'{keys[j]}:{gr[ix,j].mean():.5f}' for j in order[:8])
                trajectories.append((branch,treat,t,len(ix),round(d[ix].mean(),3),mf[ix].mean(),mf[ix].std(ddof=1) if len(ix)>1 else 'NA',(mc[ix]>0).sum(),((mc[ix]>=10)&(mf[ix]>=.001)).sum(),spread(rel[ix]),dominant))
            for t in unique[1:]:
                i=np.flatnonzero((tr==treat)&(day==base)&(d>0))
                j=np.flatnonzero((tr==treat)&(day==t)&(d>0))
                if not len(i) or not len(j):continue
                keep=(gc>=10)&(gr>=.001)
                eligible=(keep[i].mean(0)>=.2)|(keep[j].mean(0)>=.2)
                feat=gc[np.r_[i,j]].sum(0)>0
                for pc in (.5,1):
                    z=clr(gc[:,feat],pc)
                    dz=dict(zip(np.array(keys)[feat],z[j].mean(0)-z[i].mean(0)))
                    for k1,key in enumerate(keys):
                        if eligible[k1] and key not in ('NA','','Unassigned','unidentified'):
                            effects.append((branch,treat,base,t,key,pc,gr[i,k1].mean(),gr[j,k1].mean(),dz[key]))
                if marker=='16S':
                    a=np.isin(phy,('Actinomycetota','Actinobacteriota','Actinobacteria'))
                    b=gen=='Pseudarthrobacter'
                    adequate=bool(b.any() and eligible[keys.index('Pseudarthrobacter')] and np.all(phy[b]==phy[np.flatnonzero(b)[0]]) and np.all(a[b]))
                    pa=rel[:,a].sum(1); pg=rel[:,b].sum(1)
                    rest=relative(y[:,~b])[:,a[~b]].sum(1)
                    delta=lambda v:float(v[j].mean()-v[i].mean())
                    a1,b1=delta(pa),delta(pg)
                    act.append((branch,treat,base,t,a1,b1 if adequate else 'NA',a1-b1 if adequate else 'NA',b1/a1 if adequate and a1 else 'NA',delta(rest) if adequate else 'NA','evaluated' if adequate else 'insufficient_or_unverified_genus'))
                for scope,arr in [('full',y),('minus_Morchella',yc)] if marker=='ITS' else [('full',y)]:
                    ii=i[arr[i].sum(1)>0];jj=j[arr[j].sum(1)>0]
                    if not len(ii) or not len(jj):continue
                    active=arr[np.r_[ii,jj]].sum(0)>0
                    zz=arr[:,active]; rr=relative(zz); cc=clr(zz)
                    br_ob=br(rr[ii].mean(0),rr[jj].mean(0))
                    ai_ob=np.linalg.norm(cc[ii].mean(0)-cc[jj].mean(0))
                    distances.append((branch,treat,base,t,scope,len(ii),len(jj),br_ob,ai_ob,spread(rr[ii]),spread(rr[jj]),np.linalg.norm(cc[ii]-cc[ii].mean(0),axis=1).mean(),np.linalg.norm(cc[jj]-cc[jj].mean(0),axis=1).mean()))
                    if scope!='minus_Morchella':continue
                    pp=zz[np.r_[ii,jj]].sum(0);pp=pp/pp.sum()
                    depth=zz.sum(1)
                    sims=[]
                    for ix in (ii,jj):
                        bs=0;cs=0
                        for h in ix:
                            v=rng.multinomial(int(depth[h]),pp,2000)
                            bs=bs+v/depth[h];cs=cs+clr(v)
                        sims.append((bs/len(ix),cs/len(ix)))
                    for metric,obs,v in [('Bray',br_ob,br(sims[0][0],sims[1][0])),('Aitchison',ai_ob,np.linalg.norm(sims[0][1]-sims[1][1],axis=1))]:
                        n=int((v>=obs).sum());nulls.append((branch,treat,base,t,metric,len(ii),len(jj),obs,np.quantile(v,.95),n,(n+1)/2001))
                if marker=='ITS' and mor.any():
                    avg=gr[np.r_[i,j]].mean(0); mavg=avg[keys.index('Morchella')]
                    options=[(abs(v-mavg),j1) for j1,v in enumerate(avg) if keys[j1] not in ('Morchella','NA','','unidentified') and v>0 and mavg/2<=v<=mavg*2]
                    for _,ix in sorted(options)[:3]:
                        z=y[:,gen!=keys[ix]]
                        if np.all(z[np.r_[i,j]].sum(1)>0):
                            v=relative(z);controls.append((branch,treat,base,t,keys[ix],mavg,avg[ix],br(v[i].mean(0),v[j].mean(0))))
    save(p/'Sample_Trajectories.tsv','branch run treatment day replicate depth Morchella_reads Morchella_fraction detected robust_detected richness Shannon',tracks)
    save(p/'Stage_Trajectories.tsv','branch treatment day n mean_depth mean_Morchella_fraction sd_Morchella_fraction detected_n robust_n centroid_Bray_dispersion dominant_genera',trajectories)
    save(p/'Taxon_Effects.tsv','branch treatment baseline follow genus pseudocount baseline_fraction follow_fraction CLR_delta',effects)
    save(p/'Centroid_Dispersion.tsv','branch treatment baseline follow scope n_base n_follow Bray Aitchison base_Bray_disp follow_Bray_disp base_Ait_disp follow_Ait_disp',distances)
    save(p/'Pairwise_Beta.tsv','branch run_a run_b Bray_full Bray_minus_Morchella',beta)
    if marker=='ITS':
        save(p/'Closure_Null.tsv','branch treatment baseline follow metric n_base n_follow observed null95 exceedances tail_MC',nulls)
        save(p/'Dominant_Genus_Removal_Exploratory.tsv','branch treatment baseline follow comparator Morchella_mean comparator_mean comparator_removed_Bray',controls)
    else:save(p/'Actinomycetota_Diagnostic.tsv','branch treatment baseline follow phylum_delta genus_delta rest_original_delta arithmetic_share rest_renormalized_delta eligibility',act)
    print(marker,len(seq),len(ids),int((x.sum(1)>0).sum()),int(x.sum()))
