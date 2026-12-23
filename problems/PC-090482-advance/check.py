"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
def necessary(N,n):
    return sum(comb(n,w) for w in range(max(0,4*N-4-2*n),n+1,2))>=2**(N-1)
for N,v in [(12,17),(20,28),(50,71),(100,142)]:
    check(necessary(N,v) and not any(necessary(N,n) for n in range(N,v)))
    print("N",N,"first not excluded",v)
def above(a,b):
    # c=a/b, x=(3a-4b)/a. Clear logs by exponentiating after multiplying by b.
    u=3*a-4*b
    return a**a>2**b*u**u*(a-u)**(a-u)
check(F(142371,100000)<F(32509,22834)<F(31212,21923)<F(1423711,1000000))
check(not above(32509,22834) and above(31212,21923))
# Direct Walsh transform with one marked word.
for N in range(4,8):
    D=1<<N
    hits=0
    for x,z in product(range(D),repeat=2):
        y=sum((-1)**((i==D-1)+((i^x)==D-1)+(i&z).bit_count()) for i in range(D))
        if y and (x or z):
            check(abs(y) in (4,D-4) and y%8==4)
            hits+=1
    check(hits==(D-1)*D//2)
print("Exact entropy bracket and target spectra through seven qubits checked")
# Exhaust small isotropic subgroups, with arbitrary X/Z overlap.
def symp(u,v,n):
    return (((u>>n)&v)^((v>>n)&u)).bit_count()%2
for n in (2,3):
    V=range(4**n)
    sub={frozenset([0])}
    for k in range(n):
        nxt=set()
        for H in sub:
            C=[v for v in V if all(not symp(u,v,n) for u in H)]
            cosets={min(v^h for h in H) for v in C}
            mask=lambda v:v%(2**n)
            images=[min(mask(v^h) for h in H) for v in cosets]
            check(len(cosets)==4**(n-k))
            check(len(set(images))==2**(n-k) and images.count(0)==2**(n-k))
            for v in C:
                if v not in H:nxt.add(H.union(u^v for u in H))
        sub=nxt
print("All stabilizer mask quotients on two and three qubits checked")
print("PC-90482 passed")
