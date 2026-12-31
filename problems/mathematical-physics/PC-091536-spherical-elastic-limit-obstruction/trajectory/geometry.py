"""Algebraic design of the low multiplicity test."""
from fractions import Fraction as Q
print("Twist knots. Miura's comparison gives sqrt(E) < 159/10. Triple points cost 3 sqrt(varpi) > 159/10.")
print("Try radial ambient velocities f(X) X. On a sphere: X.T=0, X.K=-1.")
print("First variation density on unit-length limit: 2 f K^2 - 2 f'' + (E-3 K^2) f.")
print("With strong compactness, this forces curvature magnitude sqrt(E) except possibly cancellations between visits. Coincident H2 graphs agree to order two a.e. on the coincidence set.")
print("A spherical arc then has only two curvature choices. Target: show a decomposition into closed circles, even for nonisolated double contacts.")
print("At isolated crossing, use arbitrary derivative of test field. At tangent double points, both curvature values can only be permuted.")
print("Compare Reiter and von der Mosel, Theorem 12.1, the planar case. Still need to justify no accumulation of switching events.")
print("2 < sqrt(E)/(2 pi) <", Q(159,10)/(2*Q(3,1)))
