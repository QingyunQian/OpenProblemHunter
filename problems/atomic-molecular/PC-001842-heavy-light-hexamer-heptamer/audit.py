from math import factorial,prod
from fractions import Fraction as Q
from collections import Counter
def partitions(n,l=1):
 if n==0: yield ()
 for a in range(l,n+1):
    for b in partitions(n-a,a):yield (a,)+b
K=14
def times(p,d,m,inv=False):
 q=p.copy()
 for (k,j),x in p.items():
    for i in range(1,((K-k)//d if inv else min(1,(K-k)//d))+1):
        y=k+d*i,j+m*i
        q[y]=q.get(y,0)+(x if inv else -x)
 return q
for n in [4,5,6]:
 for light in [False, True]:
    p=Counter()
    for c in partitions(n):
        den=prod(a**i*factorial(i) for a,i in Counter(c).items())
        q={(0,0):Q((-1)**(n-len(c)),den)}
        for a in c:
            for m in [-1,0,1]: q=times(q,a,a*m,True)
        if not light:
            for m in [-1,0,1]:q=times(q,1,m)
        q=times(q,2,0)
        p.update(q)
    print("N, light",n,light)
    h={(l,k):p[k,l]-p[k,l+1] for l in range(K+1) for k in range(K+1)}
    assert all(x>=0 and x.denominator==1 for x in h.values())
    for l in range(5):
        for odd in [0,1]:
            a=[(k,int(h[l,k])) for k in range(odd,K+1,2) if h[l,k]]
            print(l,"-" if odd else "+",a[:2])
    assert min(k for (l,k),w in h.items() if w)==3+2*(n-4)
