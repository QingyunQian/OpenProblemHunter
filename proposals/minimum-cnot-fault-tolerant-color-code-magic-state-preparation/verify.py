"""Independent Fig. 8 operation-level replay and finite cut bounds.
Gate data adapted from S. Simsek, C. Macpherson, C. N. Self, D. Amaro,
https://arxiv.org/abs/2611.04909v2 (Fig. 8), with boundary H gates
absorbed into preparations/readout and independent operations ordered.
Run with standard Python 3.12, assertions enabled.
"""
from collections import Counter
from functools import reduce,lru_cache
from itertools import combinations,product
from operator import xor
def parity(x):return x.bit_count()&1
def mask(s):return sum(1<<i for i in s)
def span(L):
    v={0}
    for a in L:v|={b^a for b in v}
    return v
plus=[1,2,3,4,6,9,10,11,13,17,18,19,21,24,27,29]
mx=[17,18,19,21,24,27,29]
mz=sorted(set(range(17,30))-set(mx))
CX_T=("""
D1 D4 D9 D11 T10 C2,0 C10,5 C1,8 C4,8 D8
C9,4 D4 C4,8 C1,4 D8 C1,12 C4,16 C11,4 D16 C16,14
D4 C8,4 C6,14 D4 C1,4 C8,11 C14,5 D4 C3,4 D11
C2,4 C5,15 C12,11 C1,15 D11 C8,11 C11,7 C29,4 C13,8 C29,15
D7 C6,7 C10,11 C13,12 C4,7 C8,26 C4,5 C11,14 T6 T7
C18,8 T5 C4,11 T14 C17,5 C16,4 C29,16 D5 T4 T11
C17,6 C17,10 D6 C15,5 C17,11 D10 C1,10 C17,14 D11 C1,2
C14,20 C3,1 C17,7 C10,22 D7 C17,4 C6,22 D4 C2,20 D14
C21,6 C5,20 C16,4 C3,20 C16,23 C19,4 C22,20 C19,7 C4,11 C15,23
C5,7 C9,20 C22,23 C19,2 C18,4 C21,7 C2,28 C19,1 C21,10 C19,13
C7,22 C21,11 C24,10 C13,9 C11,25 C18,9 C10,25 C11,22 C9,26 C24,11
C15,25 C5,26 C18,5 C24,15 C4,26 C19,24 C27,4 C24,14 C4,28 C27,2
C14,25 C27,0 C0,28 C5,28 C27,5
""").split()
ops=[(s[0],*map(int,s[1:].split(','))) for s in CX_T]
assert Counter(a[0] for a in ops)==Counter(C=97,T=7,D=21)
plaq=[[0,1,2,3],[0,2,4,5],[4,5,8,9],[6,7,10,11],[8,9,12,13],[10,11,14,15],[7,11,15,16],[2,3,5,6,9,10,13,14]]
stab=span(map(mask,plaq))
codewords=stab|{a^131071 for a in stab}
rows=[0]*30
for i,q in enumerate(plus):rows[q]=1<<i
phases=[]
for op in ops:
    if op[0]=='C': rows[op[2]]^=rows[op[1]]
    else: phases.append((rows[op[1]],1 if op[0]=='T' else -1))
print("Z outputs", [rows[i] for i in mz])
check={mask(i for i in range(17) if parity(rows[i]&a)) for a in range(1<<16)}
print("support",len(check),len(check&codewords),Counter(a[0] for a in ops))
projs=[(parity(a & reduce(xor,rows[:17])), sum(v*parity(p&a) for p,v in phases)%8) for a in range(65536)]
print(Counter(projs))
assert all(rows[i]==0 for i in mz) and len(span(rows))==65536
assert check==codewords and all(x==y for x,y in projs)
# For a single fault, keep the data/flag XOR, the mask of phase
# evaluations it toggles, and the Z character of the input variables.
# These three masks combine by XOR modulo an irrelevant global phase.
def faults():
    start=[0]*30
    for i,q in enumerate(plus):start[q]=1<<i
    prep=[(i,1 if i not in plus else 2) for i in range(30)]
    def add(loc,paulis):
        x=z=h=0
        for i,p in paulis:
            if p&1:x^=1<<i
            if p&2:z^=start[i]
        idx=j
        for op in ops[loc:]:
            if op[0]=='C':
                if (x>>op[1])&1:x^=1<<op[2]
            else:
                if (x>>op[1])&1:h^=1<<idx
                idx+=1
        return x&mask(mz),x&131071,h,z
    j=0
    for p in prep:yield [add(0,[p])]
    for loc,op in enumerate(ops,1):
        if op[0]=='C':start[op[2]]^=start[op[1]]
        else:j+=1
        yield [add(loc,zip(op[1:],ps)) for ps in product(range(4),repeat=len(op)-1) if any(ps)]
    for q in mz+mx:yield [add(len(ops),[(q,1 if q in mz else 2)])]
    assert rows==start and j==28

def corrections(s):
    xs={}
    zs=set()
    for j in range(s+1):
        for t in combinations(range(17),j):
            u=mask(t)
            zs.add(reduce(xor,(rows[q] for q in t),0))
            for d in codewords:
                assert (u^d) not in xs or xs[u^d]==parity(d)
                xs[u^d]=parity(d)
    return xs,zs
freq=span(rows[:17])
P=reduce(xor,rows[:17])
@lru_cache(None)
def spectrum(h,flip):
    # Numerators of Walsh coefficients. Multiplication by i^(v*bit)
    # contributes ((1+i^v)+(1-i^v)*character)/2.
    # Gaussian integer components stay within 2^29, exactly representable.
    w={0:1}
    factors=[(p,-v) for j,(p,v) in enumerate(phases) if h>>j&1]
    if flip:factors.append((P,1))
    for p,v in factors:
        nxt={}
        for a,c in w.items():
            nxt[a]=nxt.get(a,0)+c*(1+1j*v)
            nxt[a^p]=nxt.get(a^p,0)+c*(1-1j*v)
        w={a:c for a,c in nxt.items() if c}
    return tuple(w)
events=list(faults())
assert len(events)==30+125+13
def cases(s):
    if s==1:
        for loc in events:yield from loc
    else:
        for l,r in combinations(events,2):
            for (a,x,h,z),(b,y,g,t) in product(l,r):yield a^b,x^y,h^g,z^t
for s in (1,2):
    xs,zs=corrections(s)
    stats=Counter()
    for a,x,h,z in cases(s):
        if a:
            stats['Z flag']+=1
            continue
        # Logical parity shift in the ideal target adds i^p up to phase.
        # Fourier modes outside the data row space vanish on MX projection.
        flip=xs.get(x,0)
        accepted=False
        for f in spectrum(h,flip):
            if (f^z) in freq:
                assert x in xs and (f^z) in zs,(s,x,h,z,f)
                accepted=True
        stats['accepted' if accepted else 'X flag']+=1
    assert (sum(stats.values()),stats["accepted"])=={1:(1582,180),2:(1240302,32110)}[s]
    print("Faults",s,"total",sum(stats.values()),dict(stats))

def cuts(n,faces):
    S=span(map(mask,faces))
    r=len(faces)
    assert len(S)==2**r and all(parity(x&y)==0 for x in S for y in S)
    # Number of stabilizer check words supported within each set.
    cnt=[int(m in S) for m in range(1<<n)]
    for i in range(n):
        for m in range(1<<n):
            if m>>i&1:cnt[m]+=cnt[m^(1<<i)]
    lamb=[r+1-(cnt[m]*cnt[~m]).bit_length() for m in range(1<<n)]
    reach=[False]*(1<<n)
    reach[0]=True
    for m in range(1,1<<n):
        reach[m]=lamb[m]<=2 and any(reach[m^(1<<j)] for j in range(n) if m>>j&1)
    assert not reach[-1]
    low=[min(lamb[m] for m in range(1<<n) if m.bit_count()==j) for j in range(1+n//2)]
    assert min(low[1:])>=1 and low[2]==2
    if n==17:assert low[3]==3 and 2*3*(3-1)<17
    # XX on each pair: disjoint syndrome, or only a logical X mismatch.
    singles=[0]+[1<<j for j in range(n)]
    def synd(a):return tuple(parity(a&mask(f)) for f in faces)
    assert len(set(map(synd,singles)))==n+1
    matches=0
    for i,j in combinations(range(n),2):
        w=(1<<i)|(1<<j)
        for u in singles:
            if synd(w)==synd(u):
                assert w^u^((1<<n)-1) in S
                matches+=1
    assert matches==(21 if n==7 else 0)
    print("n",n,"minimum cut exponents",low,"width <= 2 possible?",reach[-1],"XX syndrome matches",matches)
cuts(7,[[0,1,2,3],[1,2,4,5],[2,3,5,6]])
cuts(17,plaq)
# Delay initialization to first gate and measure right after last gate.
intervals=[]
for q in range(17,30):
    ids=[i for i,op in enumerate(ops) if q in op[1:]]
    intervals.append((min(ids),max(ids),q))
peak=max(sum(l<=i<=r for l,r,q in intervals) for i in range(len(ops)))
assert peak==7
print("Ancilla intervals",sorted(intervals),"peak",peak)

# Check phase signs and Walsh support by direct evaluation on selected
# physical fault patterns (including coincident phase toggles).
def direct(errors,u):
    b=mask(q for i,q in enumerate(plus) if (u>>i)&1)
    p=0
    for i,op in enumerate(ops):
        k,q=op[:2]
        if k=='C':b^=((b>>q)&1)<<op[2]
        else:p+=(1 if k=='T' else -1)*((b>>q)&1)
        for wire,e in errors.get(i,[]):
            if e&2:p+=4*((b>>wire)&1)
            if e&1:b^=1<<wire
    return b,p%8
for i,j in [(0,5),(5,8),(13,66),(38,43),(26,70),(52,74)]:
    def loc(a):
        return [(q,3) for q in ops[a][1:]]
    x,y=events[i+30][-1],events[j+30][-1]
    a,d,h,z=[l^r for l,r in zip(x,y)]
    for u in [0,1,12,2345,65432,65535]:
        target,phase=direct({i:loc(i),j:loc(j)},u)
        orig,ref=direct({},u)
        assert (orig^target)&(mask(mz)|131071)==a|d
        pred=4*parity(z&u)+sum(v*(1-2*parity(t&u)) for k,(t,v) in enumerate(phases) if h>>k&1)
        if not u:delta=(phase-ref-pred)%8
        assert (phase-ref-pred)%8==delta
print("Direct two-fault bit and relative phase checks passed")
