"""Exact arithmetic for all three exclusions in the text."""
from math import comb
from fractions import Fraction as Q
from itertools import product,permutations

def triples(s,m=0):
    for a in range(m,s+1):
        for b in range(m,s+1-a):
            if s-a-b>=m:
                yield a,b,s-a-b

def score(t):
    return 2*sum(Q(1,comb(t[i]+t[i-1],t[i]))-Q(1,comb(sum(t),t[i])) for i in range(3))

def norm(v):
    return sum(i*i for i in v)-Q(sum(v)**2,3)

t=5,6,6
F=score(t)
assert F==Q(1039,102102)
others=sorted(set(score(v) for v in triples(17,3) if sorted(v)!=list(t)))
assert 96*F+2*others[0]>1
# First position and two ordered positions.
assert 42*Q(109,10010)+55*Q(89,9009)>1
assert 90090-97*685+84*79==30281
loss=sum(a*b*comb(c,8-a) for a,b,c in permutations(t))
assert loss==2820

def switch(T):
    count=0
    for a,b,c in permutations(range(3)):
        for d,e,f in permutations(range(3)):
            if T[a][e]==T[b][d]==1:
                m=8-sum(T[a])-T[c][d]
                if 0<=m<=T[c][f]:
                    count+=comb(T[c][f],m)
    return count

found=set()
for T in product(*(triples(i,1) for i in t)):
    if tuple(map(sum,zip(*T)))!=t:
        continue
    w=sum((1579 if j==0 else 735)*comb(row[j],2) for row in T for j in range(3))
    g=switch(T)
    assert w>=7568+196*g
    found.add((g,w))
print('Possible (switch, agreement) pairs:',sorted(found))
h=97
A=8*9*comb(17,8)
lower=h*loss-(1-h*F)*A
upper=Q(h*(40*30281-37840-96*7568),196)
assert lower>upper
print('Incompatible directed switch bounds:',lower,upper)

q=Q(544544,397)
cost=q+98*max(norm(v)-q*score(v) for v in triples(18,3))
assert cost==Q(1943452,3573)
assert 2*54**2+27*cost<12*99*54
print('18-row cost:',cost,'trace gap:',Q(4*99*54,9)-Q(2*54*54,9)-3*cost)

def certificate(v,u):
    t=tuple(54+i for i in v)
    h=Q(sum(a*b for a,b in zip(t,u)),169)
    k=sum(a*a for a in u)
    d=sum(b*(a-h)**2 for a,b in zip(u,t))/k
    diag=norm([b*(a-h) for a,b in zip(u,t)])/k
    def off(T):
        return norm([sum((18+z)*(a-h) for a,z in zip(u,col)) for col in zip(*T)])/k
    worst=max(off(T) for T in product(*(triples(i) for i in v))
              if min(map(sum,zip(*T)))>=1)
    return d*d/(diag+99*worst)

for v in triples(7,1):
    if tuple(sorted(v))!=v:
        continue
    val=certificate(v,(1,-1,0))+certificate(v,(1,1,-2))
    print('169-row margin',v,'projector lower bound',val)
    assert val>Q(168,100)
