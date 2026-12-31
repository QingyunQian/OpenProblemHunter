"""Record the proof plan and compare the response slopes in the two orientations."""
from fractions import Fraction as F
print("PC-91532. Use the signed-map convention of the pinned hyperuniformity manuscript.")
print("Aim to bound the record exponent by every standalone concentration power, even with arbitrary centering.")
print("Couple tree to left on a long prefix. Bound the last short interval by box control, and bracket the cut.")
print("Collapse total responses on all compact input boxes by translation and one-sided regularity.")
print("Then glue into a longer interval to remove the center. Subdivide to recover each separate response.")
print("For the converse use stationary endpoint counts and the Dirichlet Green tent at every possible unvisited point.")
for l in range(1,47):
 for r in range(1,47):
  for s in (-15,17):
   h=F(s,l+1)
   assert h+(s-h)/(r+1)==s*F(l+r+1,(l+1)*(r+1))
print("No-error cut slopes: exact for both signs.")
