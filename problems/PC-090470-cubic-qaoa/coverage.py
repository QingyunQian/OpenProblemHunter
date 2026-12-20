"""Independent labeled counts for the two stages of the cubic cone enumeration."""
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import factorial,prod
from collections import Counter
import sys
assert __debug__
def sorted_cap(v):return tuple(sorted(x for x in v if x))
@lru_cache(None)
def labeled(cap):
    # Remove one labeled vertex. At most two incident groups are possible.
    if not cap:return 1
    v=cap[:-1];m=len(v)
    groups=[(i,)for i in range(m)]+list(combinations(range(m),2))
    count=0
    for ne in range(cap[-1]+1):
        for direct in combinations(range(m),ne):
            for ns in range(cap[-1]-ne+1):
                for stars in combinations_with_replacement(groups,ns):
                    w=list(v)
                    for a in direct:w[a]-=1
                    for t in stars:
                        for a in t:w[a]-=1
                    if min(w,default=0)>=0:count+=labeled(sorted_cap(w))
    return count
@lru_cache(None)
def allocations(cap):
    # Ordered layer-two vertices covering all available branch incidences
    if not any(cap):return Counter({():1})
    hist=Counter()
    for j in (1,2,3):
        for take in combinations([i for i,c in enumerate(cap) if c],j):
            left=tuple(c-(i in take) for i,c in enumerate(cap))
            for sig,n in allocations(left).items():
                hist[tuple(sorted(sig+(3-j,)))]+=n
    return hist
def reference(t):
    # The labeled common branches come first, then left-only and right-only.
    cap=[1]*t+[2]*(4-2*t);total=Counter()
    for i in range(1<<(len(cap)*(len(cap)-1)//2)):
        c=cap.copy()
        for j,(a,b) in enumerate(combinations(range(len(c)),2)):
            if i>>j&1:c[a]-=1;c[b]-=1
        if min(c)>=0:total.update(allocations(tuple(c)))
    return total
def records():
    for line in open(sys.argv[1]):
        row=line.split()
        if len(row)==3 and all(w.isdigit()for w in row):yield tuple(map(int,row))
def unmask(k):return tuple(i for i in range(4)if k>>i&1)
seen=[Counter()for _ in range(3)]
unique=set()
runs=list(records())
skels=open(sys.argv[2]).readlines()
assert len(runs)==len(skels)==123
orbit=0
for s,(i,cnt,num) in zip(skels,runs):
    j,n,c,m,h,*val=map(int,s.split())
    assert j==i
    root=val[:n]
    joins=list(map(unmask,val[n:n+c]))
    targets=list(map(unmask,val[n+c:n+c+m]))
    t=root.count(3)
    assert root==[3]*t+[1]*(2-t)+[2]*(2-t)
    assert n==4-t and all(len(e)==2 for e in joins) and len(set(joins))==c
    assert all(1<=len(e)<=3 for e in targets) and all(sum(a in e for e in joins+targets)==(1 if a<t else 2) for a in range(n))
    assert all(0<=a<n for e in joins+targets for a in e)
    kinds=tuple(sorted(3-len(e) for e in targets))
    assert num==labeled(sorted_cap(kinds)),(i,num,labeled(sorted_cap(kinds)))
    def forms(p):
        return tuple(tuple(sorted(tuple(sorted(p[a]for a in e))for e in block))for block in (joins,targets))
    flips=set()
    for p in permutations(range(n)):
        if all(root[j]==root[p[j]]for j in range(n)) or all(root[p[j]]==(3 if root[j]==3 else 3-root[j])for j in range(n)):
            flips.add(forms(p))
    code=(t,min(flips));assert code not in unique;unique.add(code)
    multiplicity=len(flips)*factorial(m)//prod(factorial(s)for s in Counter(targets).values())
    seen[t][kinds]+=multiplicity
    orbit+=cnt
for t in (0,1,2):
    assert seen[t]==reference(t)
    print('common',t,'ordered skeletons',sum(seen[t].values()),'ordered extensions',sum(n*labeled(sorted_cap(sig)) for sig,n in seen[t].items()))
assert orbit==930449
print('All skeleton signatures and 123 independent extension counts agree.')
