"""Exact witnesses and a second count of each affine probability."""
from fractions import Fraction as F
from math import comb,prod,log
from itertools import combinations_with_replacement
from collections import defaultdict

def triples(s,low=1):
    return [t for t in combinations_with_replacement(range(low,s+1),3) if sum(t)==s]
def cost(t):
    n=sum(t)
    a,b,c=t
    return 2*sum(F(1,comb(n-i,j))-F(1,comb(n,i)) for i,j in [(a,b),(b,c),(c,a)])
def gram_lower(m,k):
    return F(4*k*m,9)
def diagonal(t):
    return F(sum(i*i for i in t),3)+F(sum(t)**2,9)
def slice(s,h,slope):
    return slope+h*max(sum((v-5)**2 for v in t)-slope*cost(t) for t in triples(s))

if not __debug__: raise SystemExit('Run with assertions enabled')
assert min(map(cost,triples(14)))*39>1
assert min(map(cost,triples(16)))*98>1
u=slice(15,39,384)
v=slice(16,39,519)
assert (u,v)==(F(4416,77),F(11175,44))
z=diagonal((15,15,16))+2*u+v-39*F(5,9)
print('46',u,v,z,gram_lower(46,40),gram_lower(46,40)-z)
assert z<gram_lower(46,40)

Q=sorted((cost(t),t) for t in triples(17))
assert [t for _,t in Q[:2]]==[(5,6,6),(5,5,7)]
x,y,w=[r for r,_ in Q[:3]]
assert 96*x+2*y>1 and 97*x+w>1
print('17 costs',x,y,w)
def cap(s):
    return 656*s//(529-s)
# We use the weaker rank <= s in the trace argument.
assert cap(53)<99
def row(s):
    base={54:0,55:F(2,3),56:F(8,3)}[s]
    charge=2*s-105
    for t in triples(s,17):
        assert sum(i*i for i in t)-F(s*s,3)<=base+charge*t.count(17)
    return 99*base+charge*cap(s)
for s in [53,54,55,56]:print('slice',s,cap(s),row(s) if s>=54 else '-')
for t in triples(164,54):
    upper=diagonal(t)+sum(row(i) for i in t)
    print(t,upper,gram_lower(164,100),gram_lower(164,100)-upper)
    assert upper<gram_lower(164,100)

def hit(k,m):
    # all unrestricted maps from dimension k to dimension m
    C=[1]
    for _ in range(m):
        nxt=[0]*(len(C)+1)
        for i,v in enumerate(C):
            nxt[i]+=v*3**i
            nxt[i+1]+=v*(3**k-3**i)
        C=nxt
    return sum(F(v*(3**i-1),3**m-1) for i,v in enumerate(C))
def miss(k,t):
    # inclusion-exclusion on forbidden zero forms
    h=sum((-1)**j*comb(t,j)*hit(k,k-j) for j in range(t+1))
    assert h.denominator==1
    return 1-h/(3**k-1)**k
def affine(k,t):
    # independent count by dimension of the current solution set
    N={k:1}
    for j in range(k):
        Y=defaultdict(int)
        for i,v in N.items():
            if i:Y[i-1]+=v*(3**k-3**(k-i))
            if j<t:Y[i]+=v*(3**(k-i)-1)
            if j>t:Y[i]+=v*3**(k-i-1)
        N=Y
    return 1-F(sum(N.values()),(3**k-1)**k)
for k,old in [(3,F(368,1521)),(4,F(237289,864000))]:
    P=[miss(k,t) for t in range(k)]
    assert P==[affine(k,t) for t in range(k)]
    worst=max((prod(P[j] for j in t),t) for t in triples(k,0) if max(t)<k)
    q=worst[0]
    assert q**(3**k)<old**(3*(3**k-1))
    print('strength',k,P,worst,'limsup (display)',-3*(3**k-1)*(k-1)/log(q))
