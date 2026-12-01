import csv
import hashlib
import itertools
import json
import os
import re
import subprocess
import sys
import time
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

source = Path(sys.argv[1]).resolve()
work = Path.cwd()
chunks = work / 'chunks'
chunks.mkdir(exist_ok=True)
grid = list(itertools.product((90,95,97),(50,70,85),(200,300)))
baseline = grid.index((95,70,300))

def fasta(path):
    with path.open() as f:
        for h,s in zip(f,f):
            assert h.startswith('>')
            yield h[1:].strip(),s.strip()

def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''): h.update(b)
    return h.hexdigest()

def put(path,data):
    tmp=path.with_suffix(path.suffix+'.tmp')
    tmp.write_text(data)
    os.replace(tmp,path)

def table(name,header,rows):
    tmp=work/(name+'.tmp')
    with tmp.open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t')
        w.writerow(header.split())
        w.writerows(rows)
    os.replace(tmp,work/name)

def hits(path):
    with path.open() as f:
        for line in f:
            z=line.rstrip().split('\t')
            assert len(z)==12,(path,z)
            yield z

def eligible(z,i,c,l):
    return float(z[2])>=i and int(z[4])>=c and int(z[3])>=l

seen=set()
qualified=set()
for z in hits(source/'candidates.tsv'):
    seen.add(z[0])
    if eligible(z,90,50,200):qualified.add(z[0])
assert len(seen)==879651
sample=lambda q:q.rsplit('_',1)[0]
before=Counter(map(sample,seen))
after=Counter(map(sample,qualified))
table('Candidate_Filtering_Summary.tsv','sample candidates kept excluded reason',
      [(s,before[s],after[s],before[s]-after[s],'no_target_hit_meets_90_identity_50_qcov_200_alignment_nt') for s in sorted(before)])
del seen
targets=[s.encode() for _,s in fasta(source/'archived_targets.fa')]
assert len(targets)==14
tr=bytes.maketrans(b'ACGT',b'TGCA')
targets += [s.translate(tr)[::-1] for s in targets]
exact=set()
batches=[]
with (work/'chunk_map.tsv.tmp').open('w') as mp:
    writer=csv.writer(mp,delimiter='\t')
    writer.writerow(('query','chunk'))
    active=None
    handle=None
    written=0
    for q,s in fasta(source/'reads.fa'):
        key=sample(q)
        seq=s.encode()
        if any(t in seq for t in targets):exact.add(q)
        if q not in qualified:continue
        if active!=key or written==2000:
            if handle:handle.close()
            active=key;written=0
            stem=f'{key}_{len(batches):04}'
            batches.append(stem)
            handle=(chunks/(stem+'.fa.tmp')).open('w')
        handle.write(f'>{q}\n{s}\n')
        writer.writerow((q,stem));written+=1
    if handle:handle.close()
for stem in batches:
    tmp=chunks/(stem+'.fa.tmp')
    dest=chunks/(stem+'.fa')
    if dest.exists():
        assert sha(tmp)==sha(dest)
        tmp.unlink()
    else:os.replace(tmp,dest)
os.replace(work/'chunk_map.tsv.tmp',work/'chunk_map.tsv')
print('qualified',len(qualified),'exact',len(exact),'chunks',len(batches),flush=True)
db=['competition.'+x for x in ('ndb','nhr','nin','not','nsq','ntf','nto')]
dbhash=':'.join(sha(source/n) for n in db)

def run(stem):
    base=chunks/stem
    q=base.with_suffix('.fa')
    out=base.with_suffix('.tsv')
    done=base.with_suffix('.done.json')
    digest=sha(q)
    n=sum(1 for _ in fasta(q))
    if done.exists() and out.exists():
        info=json.loads(done.read_text())
        if info['input_sha']==digest and info['output_sha']==sha(out) and info['db_sha']==dbhash:return info
    st=time.monotonic()
    tmp=out.with_suffix('.tsv.tmp')
    with base.with_suffix('.log').open('a') as log:
        subprocess.run(['blastn','-task','blastn','-word_size','11','-query',str(q),'-db',str(source/'competition'),'-num_threads','1','-evalue','1e-15','-perc_identity','85','-max_target_seqs','25','-max_hsps','1','-outfmt','6 qseqid sseqid pident length qcovhsp qlen bitscore evalue qstart qend sstart send','-out',str(tmp)],check=True,stderr=log)
    os.replace(tmp,out)
    info=dict(chunk=stem,n=n,input_sha=digest,output_sha=sha(out),db_sha=dbhash,seconds=round(time.monotonic()-st,3))
    put(done,json.dumps(info))
    print('PASS',stem,info['seconds'],flush=True)
    return info

batches.sort(key=lambda b:(not b.startswith('A'),b))
def manifest():
    infos={}
    for b in batches:
        f=(chunks/b).with_suffix('.done.json')
        if f.exists():infos[b]=json.loads(f.read_text())
    table('Competition_Chunk_Manifest.tsv','chunk state query_count seconds input_sha256 output_sha256',
          [(b,'COMPLETE',infos[b]['n'],infos[b]['seconds'],infos[b]['input_sha'],infos[b]['output_sha']) if b in infos else (b,'INCOMPLETE',sum(1 for _ in fasta((chunks/b).with_suffix('.fa'))),'','','') for b in batches])
    return infos
manifest()
try:
    with ThreadPoolExecutor(max_workers=8) as pool:
        for _ in pool.map(run,batches): pass
finally:
    infos=manifest()

def best(z,by):
    score=float(z[6])
    identity,cov,length=float(z[2]),int(z[4]),int(z[3])
    for k,(i,c,l) in enumerate(grid):
        if identity>=i and cov>=c and length>=l and (by[k] is None or score>float(by[k][6])):
            by[k]=z

target={}
for z in hits(source/'candidates.tsv'):
    if z[0] in qualified:
        if z[0] not in target:target[z[0]]=[None]*len(grid)
        best(z,target[z[0]])
keys={}
with (source/'read_keys.tsv').open(newline='') as f:
    for row in csv.DictReader(f,delimiter='\t'):
        if row['id'] in qualified:keys[row['id']]=row['original_header'].split()[0]
summary=Counter()
target_exact=Counter(map(sample,exact))
with (work/'Competition_Classification_Results.tsv.tmp').open('w',newline='') as f:
    w=csv.writer(f,delimiter='\t')
    w.writerow('sample query original_header exact_archived baseline_call target_hit target_identity target_qcov target_length target_bits near_hit near_identity near_qcov near_bits'.split())
    for b in batches:
        near=defaultdict(lambda:[None]*len(grid))
        if b in infos:
            for z in hits((chunks/b).with_suffix('.tsv')):best(z,near[z[0]])
        for q,_ in fasta((chunks/b).with_suffix('.fa')):
            for k,t in enumerate(target[q]):
                s=sample(q)
                n=near[q][k]
                if t is None:call='target_below_threshold'
                elif b not in infos:call='incomplete'
                elif n is None:call='complete_no_qualified_competitor'
                else:
                    delta=float(t[6])-float(n[6])
                    call='Morchella_supported' if delta>=10 else 'near_preferred' if delta<=-10 else 'ambiguous'
                summary[s,k,call,'all']+=1
                if q in exact:summary[s,k,call,'exact']+=1
                if k==baseline:
                    w.writerow([s,q,keys[q],q in exact,call,*([t[1],t[2],t[4],t[3],t[6]] if t else ['']*5),*([n[1],n[2],n[4],n[6]] if n else ['']*4)])
os.replace(work/'Competition_Classification_Results.tsv.tmp',work/'Competition_Classification_Results.tsv')
table('Threshold_Sensitivity.tsv','sample identity qcov alignment_nt call stratum records',
      [(s,*grid[k],c,e,v) for (s,k,c,e),v in sorted(summary.items())])
calls=('Morchella_supported','near_preferred','ambiguous','complete_no_qualified_competitor','incomplete','target_below_threshold')
table('Sample_Level_Morchella_Detection.tsv','sample candidates screened exact_raw exact_retained '+ ' '.join(calls),
      [(s,before[s],after[s],target_exact[s],sum(q in qualified for q in exact if sample(q)==s),*(summary[s,baseline,c,'all'] for c in calls)) for s in sorted(before)])
