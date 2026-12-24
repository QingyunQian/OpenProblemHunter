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
