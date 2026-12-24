def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
for i in range(1,81):
    t=F(i,13)
    for l in (2,6):
        if l==2:
            a,b=1+t*t,t*t+(1-t*t)**2
        else:
            a,b=(1-3*t*t)**2+9*t*t,(-3*t+6*t**3)**2+(-1+6*t*t)**2
        h=(b+(1-l*t*t)*a)/4
        check(h-(F(1,2)-l*t*t/4-l*l*t**4/16)==(0 if l==2 else -9*t**6/2))
from itertools import product
for n in (6,12,24):
    x=sum((a*a+b*b+c*c)**-2.5 for a,b,c in product(range(-n,n+1),repeat=3) if a or b or c)
    print('N',n,'sum %.7f tail <= %.7f'%(x,13/n**2))
