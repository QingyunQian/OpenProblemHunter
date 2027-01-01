"""Rational checks of the constants in the endpoint estimate."""
from fractions import Fraction as F
from math import factorial
if not __debug__:
    raise RuntimeError("Run without -O so rational inequalities are checked")
def exp_lower(x):
    return sum(x**j/factorial(j) for j in range(9))
s=F('5.04')
assert (F(1,5)-F(1,5)**3/6)*s>1
assert exp_lower(F('2.32')) > s+5
assert exp_lower(F('1.63')) > s
assert 4*s+5-3+3*F('2.32')+2*F('1.63') < F('32.4')
assert F('1.41')**2 < 2 and F('3.17')**2 > 10
upper=F('3.17')/200+8*F('32.4')/(200*F('1.41')*F('3.14'))+1+F('0.80005')/F('3.14')
assert upper < F('1.565') < F('3.14')/2
print('upper =',upper, '< 1.565 < 1.57')
