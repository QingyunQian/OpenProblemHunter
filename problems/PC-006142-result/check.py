def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from math import isqrt
from itertools import product
from collections import Counter
pi=F(3141592653589793238462643383279502884197169399375105820974944,10**60)
def atan(x):
    return sum(F((-1)**i,(2*i+1)*x**(2*i+1)) for i in range(65))
check(abs(16*atan(5)-4*atan(239)-pi)<F(1,10**60))
def root(x):
    return F(isqrt((x.numerator*10**80)//x.denominator),10**40)
def series(x,direct):
    # fixed rational argument, Taylor coefficients by recurrence
    z=F(1)
    s=0
    for i in range(151):
        s+=z/(2*i+1) if direct else z
        z=z*(-x)/(i+1)
    check(abs(z)<F(1,10**33))
    return s
def potential(cs):
    d=Counter()
    k=Counter()
    for p in product(range(-5,6),repeat=3):
        t=sum(x*x for x in p)
        if not 0<t<36:continue
        if all(x%2==0 for x in p):
            odd=(sum(p)//2)%2
            d[t]+=1 if cs else (-1)**odd
            if cs:k[t]+=2*odd
        if all(x%2 for x in p):
            if cs:d[t]-=1
            else:k[t]+=1
    x=F(-2)
    for t,c in d.items():x+=c*(root(F(4,t))-2*series(pi*t/4,True))
    for t,c in k.items():x+=c*series(pi*t/4,False)/(pi*t/4)
    if cs:x*=root(F(3,4))
    return -x
a=potential(False)
b=potential(True)
check(F(17475,10000)<a<F(17476,10000))
check(F(17626,10000)<b<F(17628,10000))
print('Madelung sums before tail correction',round(float(a),7),round(float(b),7))
