"""Rational checks for the continuum annulus induction."""
from fractions import Fraction as F
def g(k):return F(6)-F(k,200) if k<=1173 else F(0)
drop=max(g(i)-g(i+1) for i in range(1175))
assert drop==F(27,200)
cost=-3+21*drop
assert cost==F(-33,200) and 1+8*cost<0
assert 21*(4-6)<-5*6
assert 2*F(1,10)<F(5,20)
gap=[]
for s in range(1174):
    u=g(s)
    def f(k):return max(-2,-4+F(k,200),-u)
    bound=20*f(0)+f(s)
    assert bound==-20*min(2,u)-min(2,u-2)
    gap.append(-5*u-bound)
assert min(gap)==F(4,25)
print('max one-line drop',drop)
print('shared-line exponent in R',cost,'in mu at base',1+8*cost)
print('prescribed-line counts verified',len(gap),'minimum spare exponent',min(gap))
print('vacant induction exponent',21*(4-6),'dyadic boundary exponent',4-6)
