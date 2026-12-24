def check(value):
    if not value: raise ArithmeticError("test failed")

from math import cosh,sinh,acosh
# Rapidity coordinates in a totally geodesic line, ambient metric (+,-).
def point(t,u):return t*cosh(u),t*sinh(u)
def distance(t,x,y):return t*acosh(max(1,(x[0]*y[0]-x[1]*y[1])/t**2))
for tau in (2,5,11):
    for boost in (-1.2,0,.83):
        X=[point(tau,.35*i+boost) for i in range(9)]
        for i in range(9):
            for j in range(i):
                check(abs(distance(tau,X[i],X[j])-tau*.35*(i-j))<1e-10)
for m in range(1,13):
    check(all(any(not mask>>i&1 for i in range(m)) for mask in range(2**m-1)))
print("324 boosted distances and all proper subsets up to 12 records passed")
from math import log
for age in (0.97,1.0,1.03):
    h=abs(log(age))
    R=.2/age
    check(.08<R-h and 2*(R+h+.08)<.8)
    for j in range(-30,31):
        for k in range(-30,31):
            old=abs(j)/100+abs(k)/100
            new=abs(j/100-log(age))+abs(k)/100
            check(abs(new-old)<=h+1e-14)
print("three ages and 11163 cross-age distance bounds")
