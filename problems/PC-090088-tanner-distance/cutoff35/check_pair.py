"""PC-90088 upper-bound audit. Run with python3 -IB check_pair.py /path/to/graph.py.
Supports from Xinglang Zhang and Zhiqing Cui, #1757, frozen data section:
https://github.com/DelicateNorman/pc-90088/blob/669199deccedcf5c9cceb9346b844e13f895d2e0/proof.md
The first is the published DistQLDPC GH-146 support. Indices are zero-based.
"""
from functools import reduce
from hashlib import sha256
from operator import xor
from pathlib import Path
from runpy import run_path
import sys

if not __debug__:
    raise SystemExit("Run with assertions enabled")
src = Path(sys.argv[1])
assert sha256(src.read_bytes()).hexdigest() == "d6209077726c84b09cbde1560803b84061c5ca6d0e30d741872b3d8b7757b39d"
g = run_path(str(src))
hx, hz = map(g["matrix"], "xz")
a = [
    74, 112, 160, 167, 178, 185, 220, 231, 234, 246,
    251, 254, 273, 279, 285, 288, 296, 299, 316, 320,
    337, 363, 381, 382, 389, 397, 398, 435, 450, 466,
    472, 477, 482, 503, 518, 574, 575, 579, 588, 593]
b = [
    0, 423, 526, 36, 442, 530, 561, 592, 37, 84,
    220, 236, 355, 490, 546, 593, 71, 207, 327, 342,
    463, 580, 55, 221, 253, 309, 492, 564, 286, 390,
    478, 17, 49, 424, 510, 206, 270, 310, 357, 476]
assert a == g["WITNESS"]
assert all(not ((r & s).bit_count() & 1) for r in hx for s in hz)

# Track row coefficients while eliminating MSB-first over GF(2).
pivots = {}
def eliminate(v):
    coeff = 0
    while (k := v.bit_length()-1) in pivots:
        w, bits = pivots[k]
        v ^= w
        coeff ^= bits
    return v, coeff

for i, r in enumerate(hz):
    v, bits = eliminate(r)
    if v:
        pivots[v.bit_length()-1] = v, bits ^ (1 << i)
assert len(pivots) == 305

def orbit(support):
    assert len(set(support)) == len(support) == 40 and min(support) >= 0 and max(support) < 612
    return [sum(1 << (17*(q//17)+(q+j)%17) for q in support) for j in range(17)]

A, B = orbit(a), orbit(b)
assert len(set(A+B)) == 34
for w in A+B:
    assert w.bit_count() == 40
    assert all((w & h).bit_count() % 2 == 0 for h in hx)
    assert eliminate(w)[0] != 0 and eliminate(w ^ A[0])[0] == 0
for name, w in (("GH-146", A[0]), ("#1757 second", B[0])):
    assert len(g["basis"](hz+[w])) == 306
    print(name, "weight=40, Hx syndrome=0, rank(Hz+w)=306")
assert len(g["basis"](hz + [A[0], B[0]])) == 306
delta = A[0] ^ B[0]
r, bits = eliminate(delta)
indices = [i for i in range(len(hz)) if bits >> i & 1]
assert r == 0 and reduce(xor, (hz[i] for i in indices), 0) == delta
print("Joint augmented rank=306. Two disjoint 17-element cyclic orbits in one nonzero Z coset.")
print("XOR weight =", delta.bit_count(), "zero-based Hz row indices whose XOR equals this difference:")
print(*indices)
print("PASS for d_Z <= 40 only. No lower bound or exact distance checked.")
