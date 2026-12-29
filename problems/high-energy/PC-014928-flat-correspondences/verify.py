"""Exact phases (additive mod 22) for a nontrivially twisted S3 example."""
from itertools import permutations, product
from functools import lru_cache

G=list(permutations(range(3)))
e=G[0]
p={g:sum(g[i]>g[j] for i in range(3) for j in range(i+1,3))%2 for g in G}
def m(a,b):
    return tuple(a[i] for i in b)
inv={a:next(b for b in G if m(a,b)==e) for a in G}
def c(x,g):
    return m(m(x,g),inv[x])
def co(a,b):
    return 2*((G.index(a)**2*G.index(b)+3*G.index(a)*G.index(b)**2)%11)
@lru_cache(None)
def w(a,b,d):
    return (11*p[a]*p[b]*p[d]+co(b,d)-co(m(a,b),d)+co(a,m(b,d))-co(a,b))%22
def A(g,x,y):
    return (w(x,y,g)+w(c(m(x,y),g),x,y)-w(x,c(y,g),y))%22
def B(x,g,h):
    return (w(c(x,g),x,h)-w(x,g,h)-w(c(x,g),c(x,h),x))%22
def mu(g,h,i):
    return (11*p[g]*p[h]*i-co(g,h))%22
def act(x,g,i):
    return (mu(x,g,i)-mu(c(x,g),x,i))%22
for g,h,x,y in product(G,repeat=4):
    assert (w(h,x,y)-w(m(g,h),x,y)+w(g,m(h,x),y)-w(g,h,m(x,y))+w(g,h,x))%22==0
    assert (A(g,m(h,x),y)+A(c(y,g),h,x)-A(g,h,m(x,y))-A(g,x,y))%22==0
    assert (B(m(x,y),g,h)+A(g,x,y)+A(h,x,y)-A(m(g,h),x,y)-
            B(x,c(y,g),c(y,h))-B(y,g,h))%22==0
    assert (w(g,h,x)+B(y,g,m(h,x))+B(y,h,x)-B(y,m(g,h),x)-
            B(y,g,h)-w(c(y,g),c(y,h),c(y,x)))%22==0
print("PASS pentagon, action, tensor and associator phases",len(G)**4)
for g,h,x in product(G,repeat=3):
    for i in (0,1):
        assert (mu(m(g,h),x,i)+mu(g,h,i^p[x])-w(g,h,x)-mu(g,m(h,x),i)-mu(h,x,i))%22==0
        if not p[g]:
            assert (act(m(x,h),g,i)-A(g,x,h)-act(h,g,i)-act(x,c(h,g),i^p[h]))%22==0
            if not p[h]:
                assert (mu(g,h,i)+act(x,m(g,h),i)-B(x,g,h)-act(x,g,i)-act(x,h,i)
                        -mu(c(x,g),c(x,h),i^p[x]))%22==0
                assert (mu(g,h,i)-act(g,h,i)-mu(c(g,h),g,i))%22==0
print("PASS transitive two-point boundary including conjugation and commutativity")
def modular(word,g,h):
    phase=0
    for letter in word:
        if letter=="T":
            phase-=A(g,g,h)
            h=m(g,h)
        else:
            phase+=A(h,g,inv[g])
            g,h=h,inv[g]
    return g,h,phase%22
count=0
for g,h in product(G,repeat=2):
    assert (B(m(g,h),g,h)+A(g,c(g,h),g)+A(h,g,h))%22==0
    if m(g,h)!=m(h,g):continue
    count+=1
    assert modular("SSSS",g,h)==(g,h,0)
    assert modular("STSTST",g,h)==modular("SS",g,h)
    for x in G:
        def gauge(g,h):
            return A(g,x,h)-A(g,c(x,h),x)
        for letter in "ST":
            u,v,z=modular(letter,g,h)
            l,r,t=modular(letter,c(x,g),c(x,h))
            assert (l,r)==(c(x,u),c(x,v))
            assert (t+gauge(u,v)-z-gauge(g,h))%22==0
print("PASS balancing and modular identities on",count,"commuting pairs")
print("PASS modular conjugation phases")
