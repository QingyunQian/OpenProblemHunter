"""Compactify the transverse module and check the charge quotient independently."""
from itertools import product
for p,n in ((3,3),(3,4),(5,2)):
    q=p*p
    def H(v):
        return tuple((v[i-1]+v[(i+1)%n])%q for i in range(n))
    def plus(a,b,scale=1):
        return tuple((x+scale*y)%q for x,y in zip(a,b))
    def dot(a,b):
        return sum(x*y for x,y in zip(a,b))%q
    def labels(a,b):
        return tuple(x%p for x in a),plus(b,H(a))
    F=list(product(range(p),repeat=n))
    seen=set()
    # Enumerate C-perp by choosing a freely and b = Ha + p t.
    for a in product(range(q),repeat=n):
        for t in F:
            b=plus(H(a),t,p)
            d,c=labels(a,b)
            assert all((x-2*y)%p==0 for x,y in zip(c,H(d)))
            seen.add((d,c))
            # Every lift reduces by a condensed element.
            s=tuple((x-y)//p for x,y in zip(a,d))
            assert labels(d,plus(b,H(s),p))==(d,c)
            assert dot(a,b)==dot(d,plus(b,H(s),p))
    assert len(seen)==p**(2*n)
    print(p,n,len(seen),'labels, equal-spin representatives verified')
