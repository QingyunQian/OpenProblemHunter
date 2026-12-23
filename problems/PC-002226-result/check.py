def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
# Fourier coefficients of the first and second derivatives divided by the phase
for r in range(1,101):
    a={-1:-r,1:r}
    b={0:-2*r*r,-2:r*r,2:r*r}
    check(sum(x*x for x in a.values())==2*r*r)
    check(sum(x*x for x in b.values())+2*r*r==6*r**4+2*r*r)
    check(2*r*r-r*r-F(6*r**4+2*r*r,100*r*r)>=F(92,100)*r*r)
print("Fourier derivative norms and ballistic second-moment remainder checked")
