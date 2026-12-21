"""Enumerate isomorphism classes by adding one minimum-degree vertex."""
from itertools import permutations, product
from collections import Counter
def canonical(g):
    n=len(g)
    color=[x.bit_count() for x in g]
    while True:
        sig=[(color[i],tuple(sorted(color[j] for j in range(n) if row>>j&1))) for i,row in enumerate(g)]
        idx={s:i for i,s in enumerate(sorted(set(sig)))}
        old=color
        color=[idx[s] for s in sig]
        if len(idx)==len(set(old)):break
    groups=[[i for i in range(n) if color[i]==k] for k in range(len(idx))]
    def orders(c):
        # A class of twins can be left in its present order.
        if all((g[i]^g[c[0]])&~((1<<i)|(1<<c[0]))==0 for i in c):return [tuple(c)]
        return permutations(c)
    best=None
    for blocks in product(*(orders(c) for c in groups)):
        p=sum(blocks,())
        ident=tuple(sum(((g[i]>>j)&1)<<b for b,j in enumerate(p)) for i in p)
        if best is None or ident<best:best=ident
    return best
def connected(g):
    mask=1
    while True:
        old=mask
        for i,x in enumerate(g):
            if mask>>i&1:mask|=x
        if old==mask:return mask==(1<<len(g))-1
def graphs(top):
    layer={(0,)}
    for n in range(1,top):
        new=set()
        for g in layer:
            deg=[r.bit_count() for r in g]
            for row in range(1<<n):
                d=row.bit_count()
                if any(c+(row>>i&1)<d for i,c in enumerate(deg)):continue
                h=tuple(r+((row>>i&1)<<n)for i,r in enumerate(g))+(row,)
                new.add(canonical(h))
        layer=new
        for h in sorted(layer):
            if n>=2 and connected(h):yield h
if __name__=='__main__':
    print(Counter(map(len,graphs(8))))
