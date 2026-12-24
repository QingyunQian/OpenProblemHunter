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
