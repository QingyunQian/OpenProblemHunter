def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
# Test exact scalar subordination remainders for discrete shifted diagonals.
for j2 in [F(1,4),F(1,2),F(1)]:
    for xs in [(1,2,3),(2,4,7),(1,3,8)]:
        I=lambda p:sum(F(1,x**p) for x in xs)/3
        margin=1-j2*I(2)
        check(margin>0)
        for k in range(1,60):
            u=F(1,k)
            m=sum(1/(x+u) for x in xs)/3
            t=u-j2*(I(1)-m)
            rem=sum(u*u/(x*x*(x+u)) for x in xs)/3
            check(t>0 and m-I(1)+I(2)*t/margin==rem/margin)
print("531 exact negative-axis subordination remainder tests passed")
