import gzip,re,csv
from pathlib import Path
from itertools import zip_longest

def records(p):
    with gzip.open(p,'rb') as f:
        for h in f:yield h,f.readline().strip(),f.readline(),f.readline().strip()
def rc(s):return s.translate(bytes.maketrans(b'ACGT',b'TGCA'))[::-1]
f,r=b'CTTGGTCATTTAGAGGAAGTAA',b'GCTGCGTTCTTCATCGATGC'
def trim(seq,q,prox,dist):
    starts=[(sum(a!=b for a,b in zip(seq[i:i+len(prox)],prox)),i) for i in range(13) if i+len(prox)<=len(seq)]
    if not starts:return None
    score,i=min(starts)
    if score>2:return None
    start=i+len(prox)
    end=seq.find(rc(dist),start+40)
    if end<0:end=len(seq)
    return seq[start:end],q[start:end]
Path('primer').mkdir(exist_ok=True)
files=sorted(Path('.').glob('SRR*_1.fastq.gz'))
assert len(files)==24
with open('primer_qc.tsv','w',newline='') as h:
    w=csv.writer(h,delimiter='\t');w.writerow(['file','input_pairs','retained_pairs'])
    for a in files:
        b=a.with_name(a.name.replace('_1.fastq.gz','_2.fastq.gz'))
        n=k=0
        with gzip.open(Path('primer')/a.name,'wb') as x,gzip.open(Path('primer')/b.name,'wb') as y:
            for p,t in zip_longest(records(a),records(b)):
                assert p and t and p[0].split()[0]==t[0].split()[0]
                n+=1
                u,v=trim(p[1],p[3],f,r),trim(t[1],t[3],r,f)
                if u and v:
                    for out,rec,z in ((x,p,u),(y,t,v)):out.write(rec[0]+z[0]+b'\n+\n'+z[1]+b'\n')
                    k+=1
        w.writerow([a.name,n,k])
