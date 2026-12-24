def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from itertools import product
from math import exp,pi,sqrt
for d in range(1,4):
    check(F(2*(2**(d+1)-2),d+1)==[2,4,7][d-1])
for t,r in product(range(20),repeat=2):
    if r>t:check((r<=8+t and r<=8-t)==(r+t<=8))
for p,q in product([-1,1],repeat=2):
    vals=[]
    for z in [-1,1]:
        x=p+.7*z;y=q+.7*z
        vals.append(sum(exp(-((k/100-x)**2+(k/100-y)**2)/4) for k in range(-1500,1501))/(100*sqrt(2*pi)))
    check(all(abs(v-exp(-(p-q)**2/8))<1e-12 for v in vals))
print("3 exclusion volumes, arrow tests and reduced dephasing independent of spectator spin")
