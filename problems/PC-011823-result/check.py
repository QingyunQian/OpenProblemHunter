def check(value):
    if not value:
        raise ArithmeticError("test failed")

from itertools import product

def space(a, b):
    return (a[0] - b[0]) * (a[1] - b[1]) < 0

def in_causal_future(p, q):
    # p in J^+(q) iff u_p >= u_q and v_p >= v_q
    return p[0] >= q[0] and p[1] >= q[1]

def in_causal_past(p, q):
    # p in J^-(q) iff u_p <= u_q and v_p <= v_q
    return p[0] <= q[0] and p[1] <= q[1]

def box_corners(c, hw=0.1):
    return [(c[0] + du, c[1] + dv) for du in (-hw, hw) for dv in (-hw, hw)]

# Verify both witness configurations for ALL points in the half-width 0.1 product boxes:
# 1st example: K1=(0,2) u-profile, K2=(2,0) v-profile, upstream X=(0,1), downstream Y=(3,0)
# 2nd example: K1=(2,0) u-profile, K2=(0,2) u-profile, upstream X=(2,-1), downstream Y=(0,3)
for name, K1, K2, X, Y in [
    ("opposite_chiral", (0, 2), (2, 0), (0, 1), (3, 0)),
    ("parallel_u", (2, 0), (0, 2), (2, -1), (0, 3)),
]:
    cK1, cK2, cX, cY = [box_corners(c) for c in (K1, K2, X, Y)]
    # Pairwise spacelike boxes: (K1,K2), (X,K2), (Y,K1), (X,Y)
    for b1, b2 in [(cK1, cK2), (cX, cK2), (cY, cK1), (cX, cY)]:
        check(all(space(p, q) for p, q in product(b1, b2)))
    # Required causal exclusions: X disjoint from J^+(K1 u K2), Y disjoint from J^-(K1 u K2)
    check(all(not in_causal_future(px, pk) for px in cX for pk in cK1 + cK2))
    check(all(not in_causal_past(py, pk) for py in cY for pk in cK1 + cK2))
    # Required causal couplings: X in J^-(K1) (for u-profile A) and Y in J^+(K2)
    check(in_causal_past(X, K1))
    check(in_causal_future(Y, K2))

for T in [4, 10, 100, 1000]:
    for u, t in product([0.49, 0, -T, -20 * T], [-T - 0.01, -T - 0.99]):
        check(space((u, 2 * t - u), (2, -4 * T)))

print("two witness configurations (all half-width 0.1 box exclusions) and four slab-separation scales")
