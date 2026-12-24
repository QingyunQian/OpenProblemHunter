def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
for m in [1,3]:
    for b in [2,4]:
        for x,y in [(1,0),(0,1),(1,1)]:
            k=F(1,100)
            s=k*k*(x*x+y*y)
            A=m*m+s;C=b*b*x*x*k*k+s*s/2
            det=A*C-(m*b*x*k)**2
            check(det==s*(b*b*x*x*k*k+A*s/2) and det>0)
print("12 exact longitudinal, transverse and mixed determinant tests")
from math import sqrt
for lam in (0.,.5,1.):
    b2=1+lam
    m2=4*b2
    for j,k in ((1,0),(0,1),(1,1),(1,2)):
        x,y=.001*j,.001*k
        s=x*x+y*y
        A=m2+s
        C=b2*s+s*s/2
        z=m2*b2*x*x
        hi=(A+C+sqrt((A-C)**2+4*z))/2
        lo=(A*C-z)/hi
        approx=b2*y*y+s*s/2+(s-b2*y*y)*x*x/4
        check(abs(lo-approx)<5*s**3)
        check(abs((hi-A)/(hi-lo)-x*x/4)<5*s*s)
print("12 hybrid stiffness and pole-weight comparisons")
