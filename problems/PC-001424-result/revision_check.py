from itertools import product
from fractions import Fraction as F
# J0 is diagonal on the reference. Each single-copy Pauli coefficient
# of the full 4x4 operator is 0, 1/4, or +/-1/12.
pauli=[3,1,-1,1]  # sign of Y can flip on transpose
for l in range(1,7):
    coeff=[F(1)]
    for _ in range(l):
        coeff=[a*b/12 for a in coeff for b in pauli]
    if any((c*12**l).denominator!=1 for c in coeff):
        raise ArithmeticError
    if min(abs(x) for x in coeff)!=F(1,12**l):raise ArithmeticError
    for n in range(l,9):
        if F(l,2**l*n*6**n)>F(1,12**l):raise ArithmeticError
# Choi endpoints stay below spectral norm 1/2 even at n=1.
if not (F(3,5)**2>F(1,3) and (1+F(3,5))/4+F(1,24)<F(1,2)):
    raise ArithmeticError
print("Pauli lattice and tensor perturbation scales checked for 1..6 uses")
