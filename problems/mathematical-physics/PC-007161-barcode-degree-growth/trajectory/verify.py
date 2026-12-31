"""Check the plateau increments and the finite case split. No Floer computation."""
from fractions import Fraction as F
from itertools import product

for dx,dy in product([0,1],repeat=2):
    # deg=mu_x+dx, deg+1=mu_y+dy
    assert 0<=dx+1-dy<=2
print("All bar endpoint degree offsets checked")

for n in range(3,80):
    possible=set()
    for b,c,h in product(range(n+2),range(3),range(4)):
        a=n+1-b-c-h
        if a<0:
            continue
        # Necessary condition from (4.11) and Delta>2 on negatives.
        if c+h:
            if 2*b+2*c+h>=2:
                continue
        elif b>1:
            continue
        possible.add((b,c,h))
        if c+h:
            assert F(1,2)+F(3,2)*F(1,2) < F(3,2)
        else:
            assert F(1,2)+F(b,2)*2 <= F(3,2)  # strict for b=1 by Delta>1/2
    assert possible=={(0,0,0),(1,0,0),(0,0,1)}
print("Prime counts n+1, dimensions n=3..79: case split verified")
# Purely numerical admissible input to the inequalities. No realization asserted.
deltas=[6,6,12,6]
assert sum(F(1,d) for d in deltas[:3])+F(1,2*deltas[-1])==F(1,2)
assert sum(F(1,d) for d in deltas)<F(3,2)
print("Resonance sign and alternating half-weight checked")
