#!/usr/bin/env python3
"""Independent Python 3 standard-library implementation of MATLAB calling rules.
Generate reference calls for the supplied example and verify all ideal barcodes.
Not required to run the MATLAB pipeline; reference results are not biological truth.
"""
from pathlib import Path
from collections import Counter, defaultdict
import csv, re, statistics, itertools, math
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
DATA = ROOT / 'example_data' / 'pacbio'
SOURCE = (HERE.parent / 'decodePolytopeFastq.m').read_text()
CAS = [''.join(re.findall(r"'([ACGTacgt]+)'", m)).upper() for m in re.findall(r'cassettes\{\d+\}\s*=\s*upper\(\[(.*?)\]\);', SOURCE, re.S)]
LOX = re.search(r"loxP = upper\('([acgtACGT]+)'\)", SOURCE).group(1).upper()
assert len(CAS)==9 and all(len(c)==179 for c in CAS) and len(LOX)==34
OFFSETS = [(16,59,103,146),(16,59,84,103),(31,59,103,143),(16,59,103,131),(27,59,103,146),(16,59,84,103),(31,59,103,146),(16,59,103,134),(27,59,103,146)]
def rc(s): return s.translate(str.maketrans('ACGT','TGCA'))[::-1]
SEEDS = {}
for i,c in enumerate(CAS,1):
    for j,o in enumerate(OFFSETS[i-1],1):
        s=c[o-1:o+18]
        for k,seed,off in [(1,s,o),(-1,rc(s),179-o-19+2)]:
            assert seed not in SEEDS
            SEEDS[seed]=(i,k,j,off)
assert len(SEEDS)==72 and all(len(s)==19 for s in SEEDS)
PAT = re.compile('|'.join(SEEDS))
LOX_SEEDS = [(LOX[o-1:o+9],o) for o in (1,9,17,25)]
def positions(seq, seed):
    return [m.start()+1 for m in re.finditer('(?='+seed+')',seq)]
def best_mask(hits,tol):
    best=[]; key=(0,float('-inf'))
    for pos,_ in hits:
        m=[(p,i) for p,i in hits if abs(p-pos)<=tol]
        k=(len({i for p,i in m}),-(max(p for p,i in m)-min(p for p,i in m)))
        if k>key: key,best=k,m
    return best,key[0]
def representatives(hits):
    med=statistics.median(p for p,i in hits)
    return [min((p for p,j in hits if j==i),key=lambda p:abs(p-med)) for i in sorted({i for p,i in hits})]
def lox_sites(seq):
    hits=sorted([(p-o+1,j) for j,(s,o) in enumerate(LOX_SEEDS,1) for p in positions(seq,s)],key=lambda x:x[0])
    sites=[]
    while hits:
        m,n=best_mask(hits,3)
        if n>=2: sites.append((statistics.median(representatives(m)),n))
        hits=[h for h in hits if h not in m]
    return sorted(sites,key=lambda x:x[0])
def subset(cands,ori):
    c=sorted(cands,key=lambda x:x[1]); w=[n-.02*d for i,p,n,d in c]; dp=w.copy(); prev=[-1]*len(c)
    for i in range(len(c)):
        for j in range(i):
            if (c[i][0]-c[j][0])*ori>0 and dp[j]+w[i]>dp[i]: dp[i],prev[i]=dp[j]+w[i],j
    if not c: return [],0
    i=max(range(len(c)),key=dp.__getitem__); score=dp[i]; path=[]
    while i>=0: path.append(c[i]); i=prev[i]
    return path[::-1],score

def decode(seq):
    seq=seq.upper(); hits=defaultdict(list)
    for m in PAT.finditer(seq):
        i,k,j,o=SEEDS[m.group()]; hits[i,k].append((m.start()+2-o,j))
    cand={1:[],-1:[]}
    for k in (1,-1):
        for i in range(1,10):
            if hits[i,k]:
                mask,n=best_mask(hits[i,k],6); rep=representatives(mask)
                cand[k].append((i,statistics.median(rep),len(rep),max(rep)-min(rep)))
    plus,sp=subset(cand[1],1); minus,sm=subset(cand[-1],-1)
    nraw=(len(seq)-321)/213
    en=math.floor(nraw+.5) if nraw>=0 else math.ceil(nraw-.5)
    residual=len(seq)-(321+213*en); valid=0<=en<=9 and abs(residual)<=15
    orient='?'; bc='-'; status='UNRESOLVED'; ls=[]; chosen=[]; extra=0; support=[]
    if sp>sm: k=1; chosen=plus
    elif sm>sp: k=-1; chosen=minus
    elif sp>0 and sm>0:
        p=len(positions(seq,LOX[8:26])); m=len(positions(seq,rc(LOX)[8:26]))
        if p>m: k=1; chosen=plus
        elif m>p: k=-1; chosen=minus
        else: return orient,bc,'ORIENTATION_AMBIGUOUS',0,0,en if valid else -1,residual
    else: k=0
    if k: orient='+' if k==1 else '-'
    if not chosen:
        if valid and en==0:
            lp,lm=lox_sites(seq),lox_sites(rc(seq))
            if sum(n for p,n in lm)>sum(n for p,n in lp): orient,ls='-',lm
            else: orient,ls='+',lp
            bc='0'; status='PASS_ZERO' if len(ls)==1 else 'ZERO_LENGTH_ONLY'
        return orient,bc,status,len(ls),0,en if valid else -1,residual
    ids=sorted(i for i,p,n,d in chosen); bc=''.join(map(str,ids)); support=[n for i,p,n,d in chosen]
    extra=sum(n>=2 and i not in ids for i,p,n,d in cand[k]); ls=lox_sites(seq if k==1 else rc(seq))
    strong=min(support)>=2; order=extra==0; length=valid and en==len(ids); loxok=len(ls)==len(ids)+1
    if strong and order and length and loxok: status='PASS'
    elif not strong: status='LOW_SEED_SUPPORT'
    elif not order: status='ORDER_CONFLICT'
    elif not length and not loxok: status='LENGTH_AND_LOX_MISMATCH'
    elif not length: status='LENGTH_MISMATCH'
    else: status='LOX_MISMATCH'
    return orient,bc,status,len(ls),len(ids),en if valid else -1,residual

def read_fastq(path):
    with path.open() as f:
        while True:
            h=f.readline()
            if not h: return
            if not h.strip():
                assert not f.read().strip(); return
            s,p,q=(f.readline().rstrip('\r\n') for _ in range(3)); h=h.rstrip('\r\n')
            assert h.startswith('@') and p.startswith('+') and len(s)==len(q)>0
            assert all(33<=ord(c)<=126 for c in q)
            yield h[1:],s,q

def main():
    ideal=0
    for n in range(10):
        for ids in itertools.combinations(range(1,10),n):
            seq='A'*143+LOX+''.join(CAS[i-1]+LOX for i in ids)+'A'*144
            bc=''.join(map(str,ids)) or '0'
            for k,s in [(1,seq),(-1,rc(seq))]:
                o,b,st,l,nc,e,r=decode(s)
                assert (b,st,l,nc,e,r)==(bc,'PASS' if ids else 'PASS_ZERO',n+1,n,n,0),(bc,k,o,b,st,l,nc,e,r)
                if n: assert o==('+' if k==1 else '-')
                ideal+=1
    print('Ideal barcode/orientation tests:',ideal,flush=True)
    rows=[]; lengths=defaultdict(list); counts=Counter(); passed=Counter(); statuses=Counter(); orients=Counter()
    for name,s,q in read_fastq(DATA/'Polytope_PacBio_short_example.fastq'):
        o,b,st,l,n,e,r=decode(s); statuses[st]+=1; orients[o]+=1
        rows.append((name,len(s),o,b,st,l,n,e,r))
        if b!='-':
            counts[b]+=1; lengths[b].append(len(s))
            if st in ('PASS','PASS_ZERO'): passed[b]+=1
    with (DATA/'expected_read_calls.csv').open('w',newline='') as f:
        w=csv.writer(f); w.writerow(['ReadName','ReadLength','Orientation','Barcode','Status','LoxCount','NumCassettes','ExpectedCassettesByLength','LengthResidual']); w.writerows(rows)
    total=sum(passed.values())
    with (DATA/'expected_barcode_counts.csv').open('w',newline='') as f:
        w=csv.writer(f); w.writerow(['Barcode','CountAllCalls','CountPass','FractionOfPassReads','MedianReadLength'])
        for b in sorted(counts,key=lambda b:(-passed[b],-counts[b],b)):
            w.writerow([b,counts[b],passed[b],passed[b]/total if total else 0,statistics.median(lengths[b])])
    print('Reads:',len(rows),'statuses:',dict(statuses),'orientations:',dict(orients),'called barcodes:',len(counts),'pass barcodes:',len(passed),'pass reads:',total,'top:',passed.most_common(10),flush=True)
if __name__=='__main__': main()
