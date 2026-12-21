"""Integer-amplitude swaps and rational checks of the probability margins."""
from itertools import product
from math import factorial
from fractions import Fraction as F

for w in range(2,18,2):
    t=w//2
    # Odd-layer pairs (u_j,u_j) have common amplitude 2^(-t/2).
    # The internal Bell bras supply another factor 2^(-(t-1)/2).
    # Track all bras by the two monomial columns of the endpoint matrix.
    branches=[(1,0,0,1)]
    for j in range(t-1):
        nxt=[]
        for a,b,c,d in branches:
            for sign in (1,-1):
                nxt.extend([(a,sign*b,c,sign*d),(sign*b,a,sign*d,c)])
        branches=nxt
    assert len(branches)==4**(t-1)
    for a,b,c,d in branches:
        assert a*a+b*b==c*c+d*d==1 and a*c+b*d==0
    assert len(branches)*F(2,2**(2*t-1))==1
    print('width',w,'internal outcomes',len(branches),'probability per branch',F(1,len(branches)))

# Haar density on the 4-torus and the four one-variable integrations.
assert F(2**12, factorial(4))*2**4 < 2**12
for L in range(6,127,6):
    for D,k in product((1,2,10), range(1,L+1)):
        m=D*k*(2*L-1)
        assert D*L<=m and k*L<=m and k<=m
        # Markov exponent, in quarter bits
        assert (12+4)*4*m+4*D*L+k*L+k-160*m <= -40*m
        assert 320*m+2+2*D*L<=324*m
print('Verified swap normalizations, Haar constant and finite-size margins.')
