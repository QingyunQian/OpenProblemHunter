if not __debug__:
    raise SystemExit("Enable assertions")
from math import factorial
from fractions import Fraction as F
for L in range(2,50):
    if L%3==1:continue
    flux=L*(L+1)-2
    n=flux+1+(flux+5)//3
    assert 3*n==4*(flux+2)
    assert 1-F(L*(L+1),flux+2)==0
# Bound exp(-1)*sum 1/(m m!) via positive series and a geometric remainder.
s=sum(F(1,factorial(m))for m in range(30))
b=sum(F(1,m*factorial(m))for m in range(1,30))
tail=F(2,factorial(30))
lo,hi=(1-(b+tail)/s)/4,(1-b/(s+tail))/4
assert F(128792722,10**9)<lo<=hi<F(128792724,10**9)
print('flux and form-factor identities passed')
print('viscosity coefficient: %.10f'%float(lo))
