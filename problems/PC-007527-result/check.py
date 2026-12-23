"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
for k in range(1,201):
    u=k/5
    for t in [-.25,-.1,.1,.25]:
        check(exp(-u/2)*expm1(t*u/2)**2<=3*t*t)
# Products of partially entangled pairs with commuting rank-one-complement terms.
for p in [.02,.21,.49]:
    S=-p*log(p)-(1-p)*log(1-p)
    for n in [1,2,5,20,100]:
        for t in [-1/(4*sqrt(1+n)),1/(4*sqrt(1+n))]:
            m=n*(log(p**(1-t)+(1-p)**(1-t))-t*S)
            check(m<=12*n*t*t)
print("Tilt comparison and product-pair centered moments checked")
print("PC-7527 passed")
