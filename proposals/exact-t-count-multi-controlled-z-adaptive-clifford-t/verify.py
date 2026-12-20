"""Exact arithmetic on stated bounds. No candidate unitary verification."""
from fractions import Fraction
for n in range(3,21):
    pauli=1-Fraction(4,2**n)
    low=max(n+1,(4*(n-1)+2)//3,n+2 if n>=4 else 0)
    if n>=4:assert pauli.numerator>1 and pauli.numerator%2==1
    print(n,"X expectation",pauli,"lower",low,"clean-chain upper",(4*n-10 if n>=4 else 4))
    if n==4:assert low==6
