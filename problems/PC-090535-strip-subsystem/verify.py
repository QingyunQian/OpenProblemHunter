"""Integer checks of the two reductions on small instances."""
from itertools import combinations,product
from collections import Counter
from fractions import Fraction as F
from random import Random
from math import comb

def bit(x):return 1<<x
def parity(x):return x.bit_count()%2
def span_basis(rows):
    d={}
    for v in rows:
        while v:
            k=v.bit_length()
            if k not in d:
                d[k]=v;break
            v^=d[k]
    return d
def member(d,v):
    while v:
        k=v.bit_length()
        if k not in d:return False
        v^=d[k]
    return True
def rect(L,W):
    ix={}
    star={}
    for i in range(L+1):
        for j in range(W+1):
            for v in [(i+1,j),(i,j+1)]:
                if v[0]>L or v[1]>W:continue
                e=bit(len(ix));ix[(i,j),v]=e
                for x in [(i,j),v]:star[x]=star.get(x,0)^e
    F=[]
    for i in range(L):
        for j in range(W):
            a=(i,j);b=(i+1,j);c=(i,j+1);d=(i+1,j+1)
            F.append(ix[a,b]^ix[b,d]^ix[c,d]^ix[a,c])
    path=sum(ix[(i,0),(i+1,0)] for i in range(L))
    return star,F,path
def test_strip(L,W):
    star,faces,path=rect(L,W)
    E=len(star)-1+len(faces)
    assert len(span_basis(faces))==L*W
    assert len(span_basis(star.values()))+len(faces)==E
    table={}
    fail=Counter()
    for weight in range(E+1):
        for flip in combinations(range(E),weight):
            f=sum(map(bit,flip))
            s=sum(bit(i) for i,c in enumerate(faces) if parity(c&f))
            delta=f^table.setdefault(s,f)
            if parity(delta&path):
                fail[weight]+=1
    assert len(table)==1<<len(faces) and fail[0]==0 and fail[1]>0
    # Independent check at one physical X-component probability.
    p=F(1,3600);r=F(1,10)
    prob=sum(t*p**j*(1-p)**(E-j) for j,t in fail.items())
    assert 0<prob<=2*r*r/(1-r)**2+L*r**(W+1)/(1-r)
    print('strip',L,W,'errors',2**E,'failure counts',sorted(fail.items()))
    return table

def test_code():
    # Five-qubit stabilizer on the original data.
    rows=['XZZXI','IXZZX','XIXZZ','ZXIXZ']
    star,faces,path=rect(2,1)
    E=7;wires=[]
    for a,row in enumerate(rows):
        for i,p in enumerate(row):
            if p!='I':wires.append((a,i,p))
    n=5+len(wires)*2*E
    def z(b):return b<<n
    def x(b):return b&((1<<n)-1)
    def swap(v):return z(x(v))^(v>>n)
    def anti(v,w):return parity(v&swap(w))
    def data(i,p):return (bit(i) if p in 'XY' else 0)^(z(bit(i)) if p in 'ZY' else 0)
    checks=[sum(data(i,p) for i,p in enumerate(row)) for row in rows]
    G=[z(bit(j)) for j in range(5,n)]
    cycles=[];roots=[0]*4;branches=[]
    for w,(a,i,p) in enumerate(wires):
        start=5+w*2*E
        shifts=(start,start+E)
        roots[a]^=star[0,0]<<start
        G.append((star[2,0]<<start)^(star[0,0]<<(start+E)))
        P=data(i,p)
        G.append((star[2,0]<<(start+E))^P)
        for b in shifts:
            G.extend(v<<b for k,v in star.items() if k not in [(0,0),(2,0)])
            cycles.extend(z(c<<b) for c in faces)
        branches.append((P,(path<<start)^(path<<(start+E))))
    G+=roots
    lifts=[s^z(sum(q for P,q in branches if anti(s,P))) for s in checks]
    S=lifts+cycles
    assert len(span_basis(S))==len(S)
    assert not any(anti(s,g) for s in S for g in G)
    g=span_basis(G)
    gram=span_basis(sum(bit(j) for j,w in enumerate(G) if anti(v,w)) for v in G)
    assert len(S)==len(g)-len(gram)
    assert 2*n-len(g)-len(S)==2
    assert len(g)==len(G)
    print("five-qubit lift",n,'gauge rank',len(g),'center rank',len(S),'logical qubits',1)
    # Compute the dressed distance directly by single and double syndromes.
    def syn(v,basis):return sum(bit(i) for i,s in enumerate(basis) if anti(v,s))
    one=[data(i,p) for i in range(n) for p in 'XYZ']
    facts={u:syn(u,S) for u in one}
    assert all(member(g,v) for v in one if not facts[v])
    assert all(member(g,v^u) for v,u in combinations(one,2) if facts[v]==facts[u])
    assert any(not member(g,u^v^w) and facts[u]^facts[v]^facts[w]==0
               for u,v,w in combinations(one[:15],3))
    correct={syn(a,checks):a for a in [0]+one[:15]}
    assert len(correct)==16
    table=test_strip(2,1)
    def decode(s):
        y=0
        for j in range(len(branches)*2):
            y^=table[(s>>(4+2*j))&3]<<(5+E*j)
        return y^correct[(s&15)^syn(y,lifts)]
    assert all(member(g,u^decode(t)) for u,t in facts.items())
    rng=Random(90535)
    for _ in range(512):
        v=rng.getrandbits(2*n)
        s=syn(v,S);out=v^decode(s)
        assert syn(out,S)==0
        red=out& (31|z(31))
        for P,q in branches:
            if parity(q&x(out)):red^=P
        assert member(g,out^red)
        assert member(g,out)==member(span_basis(checks),red)
    print('dressed distance 3, all',len(one),'single Paulis recovered, 512 quotient checks')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions required')
    test_strip(3,2)
    test_code()
