"""Rational checks of the canonical transformation and group-measure factors."""
from fractions import Fraction as Q
from itertools import product

for pu,pv in product(range(-4,5),range(-4,5)):
    pa,pb=pu+pv,pu-pv
    assert -pa**2+pb**2 == -4*pu*pv
    if pv:
        jac=4*abs(pv)
        for data in (Q(1,2),Q(7,3)):
            psi=data/jac
            assert jac*psi**2==data**2/jac
print("canonical identity and clock Jacobians passed")
# Three exclusive amplitudes with squared norms 9,16,144.
weights=[Q(k*k,169) for k in (3,4,12)]
assert sum(weights)==1
def power_two(v):
    return [k*k/sum(x*x for x in v) for k in v]
fine=power_two(weights)
coarse=power_two([sum(weights[:2]),weights[2]])
assert sum(fine[:2])!=coarse[0]
print("Born merged",sum(weights[:2]))
print("power-two after vs before weighting",sum(fine[:2]),coarse[0])
