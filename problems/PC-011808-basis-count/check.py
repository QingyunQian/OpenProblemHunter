"""Exact auxiliary checks, not evaluation of the large formula."""
from fractions import Fraction as Q
from itertools import product
from math import comb


def prime(x):
    return x>=2 and all(x%i for i in range(2,x))


def phase_test(d,p):
    # For every ordered row pair and column pair test the two cyclic
    # character sums independently, without floating-point phases.
    hit = 0
    for j,k,r,s in product(range(d),repeat=4):
        a = j+k-r-s
        b = j*j+k*k-r*r-s*s
        per = a% d == 0 and (2*d*b+p*a)%(2*p*d)==0
        ref = ((j==r and k==s) + (j==s and k==r))
        assert int(per)+int(j==k==r==s)==ref
        hit += per
    assert hit==2*d*d-d


for d in (2,3,4,5,6,10,14,15,20,21,24):
    p = next(k for k in range(max(3,d),2*d+2,2) if prime(k)) if d%2 else \
        next(k for k in range(d+1,2*d+2,2) if prime(k))
    phase_test(d,p)
    print("phase",d,p,2*p+1)

# A tractable analogue of the moment threshold with the known exact
# gap 1 instead of the large height bound. Compare against direct
# parity integration of (B - x^2 - c)^K via two recurrences.
for c in (0,1):
    B,H = 4,1
    K = 2*B*(96*B-1).bit_length()
    C = sum(Q(comb(K,j)*(B-c)**(K-j)*(-1)**j,2*j+1) for j in range(K+1))
    v = Q(1)
    for j in range(1,K+1):
        v = ((B-c-1)**j+2*j*(B-c)*v)/(2*j+1)
    assert v==C
    assert (C*H**K <= (B*H-1)**K)==bool(c)
print("two moment comparisons",K)

# Rational coisometry defect using a unit vector in R^4. The 4x4
# Gram projection is tensored with the identity in the proof.
u = [Q(1,2)]*4
for i,j,l in product(range(4),repeat=3):
    if len({i,j,l})<3:
        continue
    def g(i,j):
        return -u[i]*u[j]
    assert g(i,j)*g(j,l) == -u[j]**2*g(i,l)
print("defect triple identities 24")
