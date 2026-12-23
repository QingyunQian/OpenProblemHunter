def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from itertools import product
from math import pi, atan, log1p
# Cap-compatible birth/death square.
for a,b,c in product(range(-4,5),repeat=3):
    check(a*b+(a+c)*(b+c)-a*(b+c)-b*(a+c)==c*c)
# Cell formulas, including the label self term and the constant mode.
A=((4,1,2),(1,4,1),(2,1,4))
trials=0
for nu in range(1,11):
    for i in range(3*nu+1):
        for j in range(3*nu-i+1):
            x=[i,j,3*nu-i-j]
            direct=sum(A[r][s]*(x[r]*(x[s]-(r==s))-nu*x[r]-nu*x[s]+nu**2)
                       for r,s in product(range(3),repeat=2))
            quad=sum(A[r][s]*(x[r]-nu)*(x[s]-nu)
                     for r,s in product(range(3),repeat=2))
            check(direct==quad-12*nu)
            trials+=1
# Radial integral: antiderivative of 1-r^2 log(1+r^-2).
def primitive(r):
    return r/3-r**3*log1p(1/r**2)/3+2*atan(r)/3
check(abs(primitive(10000)/(4*pi*pi)-1/(12*pi))<2e-6)
# Conversion of the squared coefficient after removing beta^3 rho.
check(F(4**3,12**2)==F(4,3*3))
print("birth-death identity, cell-count cases",trials,"radial and scale normalization passed")
