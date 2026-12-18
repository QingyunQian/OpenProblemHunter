from fractions import Fraction as Q
from math import factorial as fac
# Bound exp(1/4) and log(200) by rational series.
a=sum(Q(1,4**i*fac(i)) for i in range(6))+2*Q(1,4**6*fac(6))
t=Q(27,5)
if not sum(t**j/fac(j) for j in range(16))>200:
    raise ArithmeticError
s=Q(24,1000)
b=Q(57,1000)
if not (s*s>2*t/20000 and a*(Q(1,50)+s)<b):
    raise ArithmeticError
if not Q(1,200)+b<Q(1,5)<Q(11,24)-b:
    raise ArithmeticError
print("audit radius below",b,"threshold",Q(1,5))
for n in (100,200,400):
    if Q(1,2*n)+b>=Q(1,5):
        raise ArithmeticError
    print("symmetric product, N",n,"second moment",Q(1,n))
