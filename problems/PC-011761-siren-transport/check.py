from math import sqrt,log
def E(z,m):return sqrt(1+m*((1+z)**3-1))
def I(z,m,n=128):
    return z*(1+1/E(z,m)+sum((2+2*(i%2))/E(z*i/n,m) for i in range(1,n)))/(3*n)
def re(z,n):
    y=I(z,.30,n)*(1+z)*1.05
    l,r=0.,2*z+1
    for _ in range(56):
        u=(l+r)/2
        if (1+u)*I(u,.33,n)>y:r=u
        else:l=u
    return (l+r)/2
for z in (0,.2,.5,1,2,4,6):
    u=re(z,512)
    if abs(u-re(z,256))>1e-7:raise ArithmeticError
    drift=(1+u)/(1+z)-1
    bias=1.05*E(z,.33)/E(z,.3)-1
    print(z,"evolution percent",round(100*drift,4),"H bias percent",round(100*bias,4))
g=[]
for z in (.2,.5,1,2,4):
    v=I(z,.3)
    g.append(v/(v+(1+z)/E(z,.3)))
sd=.18/sqrt(20000*sum(x*x for x in g))
print("log H0 conditional standard error",round(sd,7),"anchored half",round(sqrt(2)*sd,7))

from itertools import product
from fractions import Fraction as Fr
selection=[Fr(1,5),Fr(1,2),Fr(1)]
for delta in product(range(-3,4),repeat=3):
    raw=sum(abs(x) for x in delta)
    selected=sum(abs(x)*s for x,s in zip(delta,selection))
    if not raw*min(selection)<=selected<=raw:raise ArithmeticError
print("343 signed count-measure selection bounds verified")
