def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as R
for z in range(-6,7):
    for e in range(1,15):
        check((z+e)**3-(z-e)**3==6*e*z*z+2*e**3)
print("182 kinetic commutator identities passed")
from itertools import product
for m in (1,2,3):
    costs=[R(i+1,3) for i in range(m)]
    for S in product((R(1,2),R(2,3),R(4,5)), repeat=m):
        norm=R(1)
        for s in S: norm*=s
        energy=R(0)
        for i in range(m):
            term=costs[i]
            for j,s in enumerate(S):
                if j!=i: term*=s
            energy+=term
        check(energy/norm==sum(a/s for a,s in zip(costs,S)))
print("Product diagonal and denominator checks passed")
