"""Rational Wallis-series bounds. Python 3.10+."""
from fractions import Fraction as F
c=F(1)
d=F(100,157) # 2/pi is smaller
upper=F()
for j in range(400):
    e=c*F(2*j+1,2*j+2)
    upper+=c*(d*d+e*e)/2
    c=e
    d*=F(2*j+2,2*j+3)
tail=F(1,50) # 2/(3 sqrt(3*400-2)) < .02
assert 4<9*(3*400-2)*tail**2
assert upper+tail<F(66,100)
a=F(124,1000)
assert F(3,8)-2*a <= F(103,100)*a
assert F(66,100)**2*F(103,100)<4*a*F(96,100)**2
print('Partial sum <',float(upper+F(1,10**10)), 'tail <=',float(tail))
print('Quantum cost below .96 of nearest-neighbor moment')
