def check(value):
    if not value: raise ArithmeticError("test failed")

from math import cosh,log,exp
from itertools import product
# Noncommuting data projectors on a two-dimensional excited subspace of a qutrit
for beta in (.5,1.,2.):
    for R in (1,3,6):
        Z=E=0.
        for bits in product((-1,1),repeat=2*R):
            a,b=sum(bits[:R]),sum(bits[R:])
            Z+=exp(beta*(a+b))
            gap=(a*a+b*b)**.5
            for sign in (-1,1):
                weight=exp(beta*(a+b-sign*gap)/2)
                Z+=weight
                # P1=(I+X)/2 and P2=(I+Z)/2 on the excited doublet
                E+=weight*(1+(sign*(a+b)/(2*gap) if gap else 0))
        check(R*log(cosh(beta))*E/Z<=log(3)+1e-12)
        print(beta,R,round(E/Z,8))
