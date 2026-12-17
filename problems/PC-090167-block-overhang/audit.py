"""Check these two witnesses using exact arithmetic, without the task package."""
from fractions import Fraction as Q
from itertools import pairwise
from pathlib import Path
import json


def require(value, context):
    if not value:
        raise ValueError(context)


def audit(n, target):
    data = json.loads(Path(f"n{n}/stack.json").read_text())
    blocks = data["blocks"]
    require(data["schema"] == 1 and data["n"] == n == len(blocks), "size")
    x = [Q(a) for a, _ in blocks]
    h = [b for _, b in blocks]
    rows = {}
    for i, y in enumerate(h):
        require(type(y) is int and y >= 0, (i, "level"))
        rows.setdefault(y, []).append(i)
    for row in rows.values():
        for i, j in pairwise(sorted(row, key=x.__getitem__)):
            require(x[j] - x[i] >= 1, (i, j, "overlap"))

    # Construct every possible contact independently of the supplied forces.
    intervals = {}
    for i, t in enumerate(x):
        if h[i] == 0 and t < 0:
            intervals[i, "table"] = t, min(t + 1, 0)
        for j in rows.get(h[i] - 1, []):
            a, b = max(t, x[j]), min(t, x[j]) + 1
            if a < b:
                intervals[i, j] = a, b
    net = [-1] * n
    torque = [Q(0)] * n
    for i, j, left, right in data["forces"]:
        a, b = intervals.pop((i, j))
        l, r = Q(left), Q(right)
        require(l > 0 and r > 0, (i, j, "nonpositive endpoint"))
        for k, sign in ((i, 1), (j, -1)):
            if k != "table":
                center = x[k] + Q(1, 2)
                net[k] += sign * (l + r)
                torque[k] += sign * ((a - center)*l + (b - center)*r)
    require(not intervals, "unlisted contact")
    require(not any(net) and not any(torque), "unbalanced block")
    reach = max(x) + 1
    require(reach >= target, "missed threshold")
    print(n, "levels", len(rows), "contacts", len(data["forces"]),
          "reach", reach, "margin", reach - target, "PASS")


if __name__ == "__main__":
    audit(100, Q(10450364339557, 2500000000000))
    audit(1000, Q(48, 5))
