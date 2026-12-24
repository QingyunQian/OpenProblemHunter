def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
g,k,r=F(10),F(2),F(1)
for h in (F(-3,4),F(0),F(1,2)):
    c=g-4*r*(1+abs(h))
    for i in range(11):
        for j in range(11):
            p,q=F(i,10),F(j,10)
            e=p-q
            for v in [-p,p]:
                z=-g*q+4*r*q*(1-q)*(e+h*v)
                check(z<=-c*q)
                for f in [-1,1]:
                    b=-g*p+k*q*f
                    d=2*((1-p-q)*e+h*(1-p)*v)
                    check(b+z<=-min(g,c-k)*(p+q))
                    check(2*e*(b-z)+d*d<=-(g-8*r)*e*e+2*k*k*q/g+(8*r+2*r*r/g)*h*h*p)
print("1452 rational generator comparisons including target and sector boundaries passed")
from math import sqrt
for xi in (0.01,0.13,0.44):
    for j in range(101):
        p=j/100
        mean=0
        for b in (xi,1-xi):
            prob=b*p+(1-b)*(1-p)
            q=min(b*p,(1-b)*(1-p))/prob
            check(0<=q<=.5+1e-15)
            mean+=prob*sqrt(q*(1-q))
        check(abs(mean-2*sqrt(xi*(1-xi)*p*(1-p)))<1e-13)
print("303 posterior contractions including pure initial sectors")
