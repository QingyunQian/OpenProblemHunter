from math import pi,log,exp,sqrt
from itertools import product
J=6/pi**2
def F(x,v):
    return 1-max(0,1-x)**v
def rows(q,n):
    law={frozenset([0]):1.}
    for _ in range(n):
        out={}
        for a,p in law.items():
            targets=sorted({i+j for i in a for j in (-1,1)})
            for bits in product((0,1),repeat=len(targets)):
                b=frozenset(i for i,v in zip(targets,bits) if v)
                out[b]=out.get(b,0)+p*q**len(b)*(1-q)**(len(targets)-len(b))
        if abs(sum(out.values())-1)>1e-11: raise ArithmeticError
        law=out
    return law
q=F(J,.5)
if q>=.5: raise ArithmeticError
law=rows(q,3)
p=0
for bits in product((0,1),repeat=9):
    a={0}
    k=0
    for g in (1,2,3):
        a={i for i in range(-g,g+1,2) if bits[k+(i+g)//2] and (i-1 in a or i+1 in a)}
        k+=g+1
    if a:p+=q**sum(bits)*(1-q)**(9-sum(bits))
if abs(p+law[frozenset()]-1)>1e-12:raise ArithmeticError
for n in (1,3,6,9):
    law=rows(q,n)
    s=1-law[frozenset()]
    if s>(2*q)**n+1e-12:raise ArithmeticError
    print("DP",n,round(s,9),round(sum(len(a)*v for a,v in law.items())/s,9))
for v in (.5,1,2):
    h=0
    t=0
    for k in range(1,100001):
        h+=J/k**2
        t-=log(F(h,v))
        if k in (1000,10000,100000):
            print("line",v,k,round(t,7))
    if abs((1-F(h,v))/(J/k)**v-1)>.001:raise ArithmeticError
    if v==.5 and abs(t/(2*sqrt(J*k))-1)>.03:raise ArithmeticError
    if v==1 and abs(t/(J*log(k))-1)>.08:raise ArithmeticError
    if v==2 and not (0<t<1):raise ArithmeticError
print("row and endpoint checks passed")

from fractions import Fraction as Fr
for m in (2,4,8):
    for b in (1,2,m):
        for s in (Fr(1,8),Fr(1,3),Fr(3,4)):
            law={}
            for row in product((0,1),repeat=m//b):
                j=sum(row)
                law[b*j]=law.get(b*j,0)+s**j*(1-s)**(m//b-j)
            mean=sum(x*y for x,y in law.items())
            var=sum((x-mean)**2*y for x,y in law.items())
            hit=1-law[0]
            if hit!=1-(1-s)**(m//b) or var>m*b*s:raise ArithmeticError
            if not mean==m*s or not 1/(1+var/mean**2)<=hit<=min(1,mean):
                raise ArithmeticError
print("27 exact corridor checks including lockstep and independence")
