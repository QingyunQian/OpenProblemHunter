"""Select a local counterexample with an ordinary Robin flow on both branches."""
from fractions import Fraction as Q
print("Two conformally coupled scalars on AdS4.")
print("UV label + carries Neumann/Dirichlet, label - Dirichlet/Neumann. Exchange symmetry.")
print("Local constraint on boundary cells enforces a constant sign. Sewing gives the sum of the sectors on connected S3.")
print("Give the fluctuating boundary value a positive Robin coupling, and shift the energy density only of label minus.")
print("Ratio on a sphere of radius R: Z_common(g,R) * (1 + exp(-2*pi^2*R^3*lambda)).")
print("Both scalar sectors flow to DD. Check that the shift is physical, and finite endpoint counterterms cannot renormalize the factor of two.")
assert Q(3,2)/(8*3**2)<Q(1,2)
print("Desired inequality: zeta(3)/(8*pi^2) < 1/2 < log(2)")
