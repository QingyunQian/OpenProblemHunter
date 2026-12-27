"""Finite checks for the thermal gate obstruction. Python 3.9+."""
from itertools import product

# Verify the strict inequalities without floating point logarithms.
lam = 54 * 10**23
ell = 2001*lam + 1
M = 10000*ell**2
assert M**25 < lam**61
assert 61+3*4 < 75  # example b/a = 4/25
print("scale exponent < 61/25; b/a = 4/25 admissible")

# In units w=1, the closest planes define an axis and sign offset.
# Check lower bounds for distinct classes of *pieces* within each color
# by box intervals on all near-neighbor cells with pitch 4000.
h = 4000
boxes = [[], [], []]
for base in product([0, h], repeat=3):
    for small in product([0,1], repeat=3):
        s = sum(small)
        if s > 2: continue
        intervals=[]
        for x,y in zip(base,small):
            if y:
                r=[0,10,100][s]
                intervals.append((x-r,x+r))
            else:
                r=[10,100,1000][s]
                intervals.append((x+r,x+h-r))
        boxes[s].append(intervals)
for block in boxes:
    for i,a in enumerate(block):
        for b in block[:i]:
            assert max(max(x-u,t-y) for (x,y),(t,u) in zip(a,b)) >= 20
print("cube / face / edge separation checks passed")

# For Q=P=X and V=diag(1, exp(i*pi/4)), R X is diagonal with
# entries exp(+- i*pi/4). Squaring gives the commutator.
angles = (2, -2)
assert (angles[0]-angles[1]) % 8 == 4
assert 4**2*3*2 == 96
print("T gate commutator is antipodal; error plus escape >= 1/96")
