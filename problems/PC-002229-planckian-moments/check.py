from fractions import Fraction as F
from math import comb,factorial
def require(b):
    if not b: raise ArithmeticError()
# Check the hull majorant by a recurrence counting words by last step.
for R,s,J in [(1,1,1),(3,2,4),(2,4,3)]:
    row=[1]
    for n in range(26):
        for j,w in enumerate(row):
            require(w<=comb(n,j)*(4*J*R)**j*(2*J*(s+2*R*j))**(n-j))
        nxt=[0]*(n+2)
        for j,w in enumerate(row):
            nxt[j]+=w*2*J*(s+2*R*j)
            nxt[j+1]+=w*4*J*R
        row=nxt
# Infinite-temperature reference. Count Pauli commutator coefficients.
for freq2 in [1,2]:
    x=1
    for n in range(0,10,2):
        c=F(x,factorial(n))
        if n==2: require((c==-1)==(freq2==2))
        if n==4: require(c!=1)
        x*=-freq2
# Verify the interpolation floor recipe with rational majorants.
# T=1, b=4, J=1/64, B=2, s=R=1. exp(.25) <= 4/3.
E=2/(1-F(1,8)-F(1,4)*F(4,3))
N=8
require(F(4,3)*(17*E+1)*F(1,2)**(N+1)<F(1,2))
ell=sum(F(3,2)**N*N**N/(factorial(j)*factorial(N-j)) for j in range(N+1))
print('word bounds through 25 and spin checks passed. Certified example floor >=',1/(4*ell))
