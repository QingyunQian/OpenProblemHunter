"""Checks of the shape capacity test and the streamline bounds."""
from fractions import Fraction as Q
from math import exp,pi,sinh,sqrt
from itertools import combinations

def primitive(z,D):
    return D*D*z*z/2 - D*z**3/12

for i in range(1,8):
    D=Q(i,4)
    for j in range(1,101):
        u=Q(j,100)
        lo,hi=2*D*(1-u),2*D*(1+u)
        assert (primitive(hi,D)-primitive(lo,D))/(hi-lo)==D**3*(1-u*u/3)
        assert 3*u-u**3<=2
print("centered mean and triangular capacity checks",700)

# Three groups with normalized rates and budgets on eight equal durations.
# Check all cut inequalities against an independent augmenting-path solution.
def feasible(dem,rate,cap):
    n,m=len(dem),len(rate)
    t=n+m+1
    a=[[0]*(t+1) for _ in range(t+1)]
    for i,w in enumerate(dem):
        a[0][i+1]=w
        for j,r in enumerate(rate):
            a[i+1][n+j+1]=r
    for j,c in enumerate(cap):
        a[n+j+1][t]=c
    while True:
        prev={0:None}
        queue=[0]
        for v in queue:
            for u,c in enumerate(a[v]):
                if c>0 and u not in prev:
                    prev[u]=v
                    queue.append(u)
        if t not in prev: return sum(a[0])==0
        path=[]
        w=t
        while w:
            path.append((prev[w],w))
            w=prev[w]
        b=min(a[v][u] for v,u in path)
        for v,u in path:
            a[v][u]-=b
            a[u][v]+=b

tests=passed=0
for c1 in range(1,10):
    for c2 in range(1,10):
        for c3 in range(1,10):
            dem=[2,4,5,6,6,5,4,2]
            rate=[1,3,4]
            cap=[c1,2*c2,3*c3]
            ok=all(sum(sorted(dem,reverse=True)[:k])<=sum(min(k*r,c) for r,c in zip(rate,cap)) for k in range(1,9))
            assert feasible(dem,rate,cap)==ok
            passed+=int(ok)
            tests+=1
assert 0<passed<tests
print("capacity versus exact flow",tests,"feasible",passed)

k=0.44
grad=1.68/5*sqrt(k*k+(2*pi*sinh(k)+k*k/(2*pi))**2)
assert grad<0.99
assert exp(3.2)<25 and 0.75**0.6<0.85 and exp(2)*sqrt(0.75)>6.3
upper=1.5*(25*0.85*1.25/4)/1.7
assert upper<5.9
print("reference gradient bound %.7f, crossover direction factor below 5.9, maximum expansion above 6.3"%grad)
