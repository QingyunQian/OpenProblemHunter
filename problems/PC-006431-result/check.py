def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as Q
for j in range(1,20):
    a=Q(j,20)
    r=Q(1)
    d=Q(1,10000)
    m=d*(1-a*a)/2
    check(2*m<d and 1-2*m/d==a*a)
    # At 3 mu the original cap mass is below the lower transition threshold
    check((3*m)**3*(1-a*a)/2<3*m/4)
    check(m/d>m)
print("Nineteen nested round data and transition clearances checked exactly")
