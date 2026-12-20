if not __debug__:
    raise SystemExit("Enable assertions")
from itertools import product
from collections import Counter
def sign(a,b):
    return (-1)**sum(x!=y for x,y in zip(a,b))
def check(d,k,S):
    W=list(product(range(d),repeat=k))
    s={b:sign(S[0],b) for b in S}
    assert all(s[b]*s[e]==sign(b,e) for b,e in product(S,repeat=2))
    for a,b,c,e in product(W,S,W,S):
        op=1
        moment=s[b]*s[e]
        for i,j,l,t in zip(a,b,c,e):
            op*=2*int((i,j)==(l,t))-int(i==j and l==t)
            if Counter([i,t])!=Counter([j,l]):
                moment=0
            elif i!=j:
                moment*=2
        assert op==moment
    print('scaled entries',d,k,len(S),(len(S)*len(W))**2)
def maxsize(d,k):
    W=list(product(range(d),repeat=k))
    # Coordinate permutations of the alphabet bring an anchor to zero.
    s={a:sign(W[0],a) for a in W}
    g={a:{b for b in W if a!=b and s[a]*s[b]==sign(a,b)} for a in W}
    def visit(S):
        t=0
        while len(S)>t:
            x=S.pop()
            t=max(t,1+visit(S & g[x]))
        return t
    return 1+visit(g[W[0]].copy())
for d,k in ((3,2),(4,2),(5,2),(3,3),(4,3)):
    v=maxsize(d,k)
    assert v==(max(4,d) if k==2 else 2**k)
    print('largest',d,k,v)
check(3,2,list(product(range(2),repeat=2)))
check(5,2,[(j,j) for j in range(5)])
check(3,3,[(j,j,h) for j in range(3) for h in range(2)])
