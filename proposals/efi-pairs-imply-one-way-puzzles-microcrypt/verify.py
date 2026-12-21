"""Illustrate the difference between correctness and uniqueness only."""
from fractions import Fraction as Q
# Synthetic probability mass on two distinct accepted labels and a rejection.
# The example makes no computational security claim.
mass = (Q(3,8), Q(1,2), Q(1,8))
if sum(mass) != 1 or sum(mass[:2]) != Q(7,8):
    raise ArithmeticError
print("aggregate correctness for two accepted labels:",sum(mass[:2]))
print("illustration only, no security conclusion")
