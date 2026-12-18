"""Exact checks using exponents modulo three and rational arithmetic."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product


def check(b):
    if not b:
        raise ValueError("identity failed")


for d in range(2, 9):
    # Symmetric-square weights of the diagonal subgroup.
    labels = {tuple(int(k == i) + int(k == j) for k in range(1, d))
              for i, j in combinations_with_replacement(range(d), 2)}
    check(len(labels) == d*(d+1)//2)
    f = Q(2*d, d+1)
    check(f/d**2 == 2*(d-f)/(d*d*(d-1)) == Q(2, d*(d+1)))
    for m in range(2, d+2):
        v = Q(d*(d+1), 2)*(Q(1,d*d)+Q((d-1)**2,d*d*m*(d-1)))-1
        check(v == Q((d-1)*(d+1-m), 2*d*m))
print("monomial weights and frame variance identities through d=8")
for a, b, j, k in product(range(3), repeat=4):
    phases = [((a-b)*i*i+(j-k)*i) % 3 for i in range(3)]
    diffs = [(x-y) % 3 for x, y in product(phases, repeat=2)]
    check(diffs.count(1) == diffs.count(2))
    check(diffs.count(0)-diffs.count(1) == (3 if a!=b else 9*int(j==k)))
    if j != k:
        check(sorted(2*i*(j-k)%3 for i in range(3)) == [0,1,2])
print("qutrit chirps and squared Fourier orthogonality verified")
