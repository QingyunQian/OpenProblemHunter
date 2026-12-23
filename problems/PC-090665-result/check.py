def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
t=F(1,8)
check(3*t*t/(1+t*t)-3*t/(4*(1+t*t))==-F(3,65))
d=F(1,10**7)
check(108**2*d*(1+d)<F(3,65)**2)
for twice in range(1,101):
    for n in range(twice+1):
        check(n*(twice-n+1)<=(twice+1)*n)
        check((n+1)*(twice-n)<=(twice+1)*(1+n))
print("Energy gain, depletion margin and ladder estimates through spin 50 verified")
