"""Verify the entire length-11 identity column by column over the integers."""
from math import comb
from fractions import Fraction as Q

def kraw(i,j):
    return sum((-1)**k*3**(i-k)*comb(j,k)*comb(11-j,i-k) for k in range(i+1))

def coefficients(terms):
    for j in range(12):
        yield sum(v*kraw(i,j) for i,v in enumerate(terms))

u=[76,36,12,4]
v=[392,112,56]
cert=[(-7*a+(-1)**j*b+(u+[0]*8)[j]*2048) for j,(a,b) in
      enumerate(zip(coefficients(u),coefficients(v)))]
assert cert==[z*2048 for z in [6,-34,-16,-24,-7,-7,0,0,0,0,0,0]]
print('Identity coefficients:',[z//2048 for z in cert])
assert 4*6<=34*Q(3,4) and 2*6==16*Q(3,4)
assert Q(3,4)*Q(33,34)<Q(6,7)**2
for w in range(1,6):
    ratio=Q(3,8) if w<=3 else Q(6,7)
    lower=Q(2**w)/(1+ratio)
    print(w,'site reduced rank at least',-(-lower.numerator//lower.denominator))
