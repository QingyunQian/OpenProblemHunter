"""Direct exact equilibrium and overhang check on the two fixed witnesses."""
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
base, _ = inspect(task/"reconstruction/internal-pilot-n100/stack.json", 100)
full, cg = inspect(Path(__file__).resolve().parent/"submission/stack.json", 100)
reach = max(x+1 for x, _ in full)
initial = max(x+1 for x, _ in base)
assert initial == Q(2068661857493,500000000000)
assert reach == Q(41393187337,10000000000) and full[69][0]+1 == reach
assert reach-initial == Q("0.001995018714") > Q(1,10**6)
print("Exact overhang",reach,"gain",reach-initial,"PASS")
