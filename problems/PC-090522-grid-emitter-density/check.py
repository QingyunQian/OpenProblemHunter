"""Finite lattice lemmas for PC-90522, exact binary ranks with no dependencies."""
from itertools import combinations,product
from functools import lru_cache
from collections import Counter

# Each increment by +/-1 is horizontal, +/-64 vertical. All sets below
# (including the queried exterior edges) stay strictly inside this box.
o=24*64+24
def nbr(v):
    return (v+1,v-1,v+64,v-64)
def cross(v):
    return frozenset((v,*nbr(v)))
@lru_cache(None)
def close(v):
    return frozenset(u for w in cross(v) for u in cross(w))
@lru_cache(None)
def row(v):
    assert 0<v%64<63 and 0<v//64<63
    return sum(1<<x for x in nbr(v))

def kappa(S):
    M=sum(1<<i for i in S)
    piv={}
    for v in S:
        x=row(v)&~M
        while x:
            j=x.bit_length()
            if j not in piv:
                piv[j]=x
                break
            x^=piv[j]
    return len(S)-len(piv)

def grow(level):
    return {S|{v} for S in level for v in set().union(*(close(u) for u in S))-S}

def single():
    family={cross(o)}
    for t,upper in enumerate([1,1,1,2,2]):
        if t: family=grow(family)
        tab=Counter(kappa(S) for S in family)
        assert max(tab)==upper
        if t==3:
            for S in family:
                if kappa(S)==2:
                    assert any(cross(v)<=S and len(cross(v)&cross(o))==2 for v in S-{o})
        print("single",t,sum(tab.values()),sorted(tab.items()))

def double():
    total=Counter()
    witness=Counter()
    for a in range(1,11):
        for b in range(min(a,10-a)+1):
            c=o+64*a+b
            U=cross(o)|cross(c)
            assert len(U) in (8,9,10)
            family={U}
            for t in range(4):
                if t:family=grow(family)
                for S in family:
                    h=kappa(S)
                    total[t,h]+=1
                    assert 2<=h<=2+t
                    if h==2+t and t>0:
                        assert (a,b,t) in {(2,1,1),(2,1,2),(2,2,1)}
                        assert len(U)==10
                        assert any(cross(v)<=S and len(cross(v)&cross(o))==2
                                   and len(cross(v)&cross(c))==2 for v in S-{o,c})
                        witness[a,b,t]+=1
    print("double",sorted(total.items()))
    print("nontrivial equality",sorted(witness.items()))
    assert witness=={(2,1,1):2,(2,1,2):1,(2,2,1):1}
    # Every allowed separation is an edge of a triangle-free graph.
    dirs={(i,j) for i,j in product(range(-2,3),repeat=2) if abs(i)+abs(j)>=3}
    assert all((i-k,j-l) not in dirs for (i,j),(k,l) in combinations(dirs,2))
    print("triangle test",len(dirs),"directions")

def charges():
    # Ports are numbered by two lifetimes. 0..2 are ordinary lengths,
    # -1 is a free end with zero photons, -2 a free end with one.
    cnt=Counter()
    for x in product(range(-2,3),repeat=4):
        f=sum(v<0 for v in x)
        s=sum(v if v>=0 else -v-1 for v in x)
        if f and s>4-f or not f and s>5:continue
        w=s+x.count(-2)
        if w==5:
            halves=[x[:2],x[2:]]
            if any(sum(u)>3 for u in halves):continue
            short=next(u for u in halves if sum(u)==2)
            assert min(short)<=1
            cnt['donor']+=1
            continue
        ports={j for j,v in enumerate(x) if 0<=v<=1}
        for r in range(len(ports)+1):
            for H in combinations(ports,r):
                if w==4 and H:continue
                if len(H)>1 and (f or s==3 and all(x[i]==0 for i in H)):continue
                if any(s>x[i]+x[j] and (x[i] or x[j]) for i,j in combinations(H,2)):continue
                if s and sum(x[i]==0 for i in H)>=3:continue
                assert w+len(H)<=4,(x,H)
                cnt['receiver']+=1
    print("charge cases",sorted(cnt.items()))

if __name__=='__main__':
    if not __debug__:raise SystemExit("Enable assertions")
    single()
    double()
    charges()
