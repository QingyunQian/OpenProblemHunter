"""Extend the 904-block pilot with 96 active supporting levels.
Run with Python 3.9+ and the pinned task root as the first argument."""
from fractions import Fraction as Q
from pathlib import Path
from hashlib import sha256
import json
import sys

if not __debug__:
    raise SystemExit("Assertions required.")
source = Path(sys.argv[1]) / "reconstruction/internal-pilot-d18/stack.json"
raw = source.read_bytes()
assert sha256(raw).hexdigest() == "ab4b691cf013ce1233894a04062a725ebdf04329b1c4652c6a0ba80a9cd38f91"
data = json.loads(raw)
old = data["blocks"]
M, N = len(old), 1000
assert M == data["n"] == 904
assert [i for i, (_, level) in enumerate(old) if level == 0] == [0]
c = sum(Q(x) + Q(1, 2) for x, _ in old) / M
assert Q(old[0][0]) < c < Q(old[0][0]) + 1
overhang = max(Q(x) + 1 for x, _ in old)
assert overhang == Q(74470489111, 8000000000)
# s[k] is the desired center of mass of the top k blocks.
s = {N: Q(0)}
for k in range(N, M, -1):
    s[k - 1] = s[k] + Q(1, 2*k)
shift = s[M] - c
assert shift > Q(1, 10**6)
blocks = [[str(Q(x) + shift), level + N - M] for x, level in old]
forces = [row for row in data["forces"] if row[1] != "table"]
assert len(forces) == len(data["forces"]) - 1
# The shifted pilot's weight acts at the right end of its new support.
forces.append([0, M, "0", str(M)])
for k in range(M + 1, N + 1):
    blocks.append([str(s[k - 1] - 1), N - k])
    forces.append([k - 1, k if k < N else "table", "0", str(k)])
result = {"schema": 1, "n": N, "blocks": blocks, "forces": forces}
target = Path(__file__).resolve().parent / "submission" / "stack.json"
target.parent.mkdir(exist_ok=True)
target.write_bytes((json.dumps(result, separators=(",", ":")) + "\n").encode("ascii"))
print("Initial center of mass", c)
print("Shift", shift)
print("Overhang", overhang + shift)
print(f"Overhang approx {float(overhang + shift):.15f}, gain {float(shift):.15f}")
print("Submission SHA-256", sha256(target.read_bytes()).hexdigest())
