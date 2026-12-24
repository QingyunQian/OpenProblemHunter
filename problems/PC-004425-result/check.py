def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as Q
from math import factorial
C=Q(151,100)
def D(t):
    return t**64-52*t**33+53*t**31-2
def h(t):
    return 53*t**62-4*t**31+104
for n in (987637637,1045525453):
    b,e=Q(n,10**9),Q(n+1,10**9)
    check(D(b)<0<D(e))
    check(53*b**31>2)
    check(h(b)**32>C*52**32*(e**64+2)**31)
    print(n,"root bracket and strict lower bound passed")
check(D(1)==0 and h(1)**32>C*52**32*3**31)
check(Q(54,52)**32>2*C and Q(53,52)**32>C)
check(Q(1,320)+Q(6,2000)<Q(1,151))
check(sum(Q(6**k,factorial(k)) for k in range(15))>321)
print("All counting and moment comparisons passed")
