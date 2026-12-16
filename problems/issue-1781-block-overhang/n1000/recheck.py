"""Direct exact equilibrium and extension check on the two fixed witnesses."""
from fractions import Fraction as Q
from pathlib import Path
import json
import sys

if not __debug__:
    raise SystemExit("Assertions required.")
def inspect(path, count):
    data = json.loads(path.read_bytes())
    assert data["schema"] == 1 and data["n"] == len(data["blocks"]) == count
    blocks = [(Q(x), k) for x, k in data["blocks"]]
    assert all(type(k) is int and k >= 0 for _, k in blocks)
    for i, (x, k) in enumerate(blocks):
        assert all(abs(x-y) >= 1 for y, j in blocks[:i] if j == k)
    # Every block transmits the total weight and first moment it receives,
    # including its own weight. Use a common origin for all moment equations.
    loads = [[Q(1), x+Q(1,2)] for x, _ in blocks]
    reports = [[] for _ in blocks]
    seen = set()
    for i, j, L, R in data["forces"]:
        assert 0 <= i < count and (i, j) not in seen
        seen.add((i,j))
        reports[i].append((j, Q(L), Q(R)))
    reaction = moment = Q(0)
    for i in sorted(range(count), key=lambda u: -blocks[u][1]):
        x, level = blocks[i]
        force = torque = Q(0)
        for j, left, right in reports[i]:
            assert min(left, right) >= 0
            if j == "table":
                assert level == 0
                lo, hi = x, min(x+1, 0)
            else:
                assert 0 <= j < count
                y, lower = blocks[j]
                assert lower+1 == level
                lo, hi = max(x,y), min(x,y)+1
            assert lo < hi
            f, m = left+right, left*lo + right*hi
            if j == "table":
                reaction += f
                moment += m
            else:
                loads[j][0] += f
                loads[j][1] += m
            force += f
            torque += m
        assert [force, torque] == loads[i]
    assert reaction == count and moment == sum(x+Q(1,2) for x, _ in blocks)
    print("n", count, "all vertical and first moment balances exact, table resultant", reaction, "at", moment/count)
    return blocks, moment / count

task = Path(sys.argv[1])
m, n = 904, 1000
base, c = inspect(task / "reconstruction/internal-pilot-d18/stack.json", m)
full, cg = inspect(Path(__file__).resolve().parent / "submission/stack.json", n)
cap = sum(Q(1, 2*j) for j in range(m+1, n+1))
assert c == Q(-597, 113000000000000) and cg == 0
assert all(full[i] == (x + cap-c, lev+n-m) for i, (x,lev) in enumerate(base))
for k in range(m+1, n+1):
    top = full[:k-1]
    incoming = sum(x+Q(1,2) for x, _ in top)/(k-1)
    assert full[k-1] == (incoming-1, n-k)
reach = max(x+1 for x, _ in full)
assert reach == Q(74470489111, 8000000000)+cap-c
assert Q("9.359247558822") < reach < Q("9.359247558823")
assert cap-c > Q(1, 10**6)
print("All 96 single-support displacements attain their bounds. 9.359247558822 < reach < 9.359247558823.")
