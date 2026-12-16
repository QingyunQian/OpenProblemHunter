"""Exact symbolic comparison to the pinned challenger, with no sampled inputs."""
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys

ONE = {(): 1}


def require(ok, label):
    if not ok:
        raise ValueError(label)


def var(x):
    return {(x,): 1}


def add(p, q, sign=1):
    z = dict(p)
    for m, a in q.items():
        z[m] = z.get(m, 0) + sign*a
    return {m: a for m, a in z.items() if a}


def mul(p, q):
    z = {}
    for i, a in p.items():
        for j, b in q.items():
            k = tuple(sorted(i+j))
            z[k] = z.get(k, 0) + a*b
    return {m: a for m, a in z.items() if a}


def scale(c, p):
    return {m: c*a for m, a in p.items()}


def d(i, j):
    i, j = sorted((i, j))
    return mul(var(f"ang_{i}_{j}"), var(f"sq_{i}_{j}"))


def triangle(i, j, k):
    return add(add(d(i, j), d(j, k)), d(i, k))


def row(i):
    out = {}
    for j in range(1, 7):
        if j != i:
            out = add(out, d(i, j))
    return out


def evaluate(slp, substitutions):
    values = []
    for i, node in enumerate(slp["nodes"]):
        op = node["op"]
        if op == "input":
            z = (var(node["name"]), ONE)
        elif op == "neg":
            a, b = values[node["args"][0]]
            z = (scale(-1, a), b)
        else:
            (a, b), (c, e) = [values[j] for j in node["args"]]
            if op == "mul":
                z = mul(a, c), mul(b, e)
            elif op == "div":
                require(c, "identically zero divisor")
                z = mul(a, e), mul(b, c)
            else:
                require(op in ("add", "sub"), "unexpected operation")
                z = add(mul(a, e), mul(b, c), 1 if op == "add" else -1), mul(b, e)
        if i in substitutions:
            expected, factor, letter = substitutions[i]
            require(z == (expected, ONE), f"wrong channel polynomial at node {i}")
            z = scale(factor, var(letter)), ONE
        values.append(z)
    out, = slp["outputs"]
    return values[out]


def audit(old, new):
    require(sha256(old).hexdigest() ==
            "e68e6c268d83ca3954ed7d1ca0fa6c1e29fdaac861ee3c1d8787b695850e2ee5",
            "challenger version")
    x, y = json.loads(old), json.loads(new)
    require(x["benchmark_id"] == y["benchmark_id"], "different tasks")
    t = "tier2_nmhv_123_124"
    require(x["submissions"][t] == y["submissions"][t], "tier two changed")
    t = "tier1_nmhv_135"
    u, v = x["submissions"][t], y["submissions"][t]
    a, b, c = triangle(1, 2, 3), triangle(1, 2, 6), triangle(5, 6, 1)
    delta = add(triangle(4, 5, 6), a, -1)
    require(scale(2, delta) == add(add(add(row(4), row(5)), row(6)),
                                  add(add(row(1), row(2)), row(3)), -1),
            "complement identity")
    p, q = evaluate(u, {25: (a, 1, "A"), 31: (b, 1, "B"), 37: (c, 1, "C")})
    r, s = evaluate(v, {
        51: (add(scale(2, a), delta), 2, "A"),
        54: (add(add(scale(2, b), delta), scale(-2, row(6))), 2, "B"),
        57: (add(add(scale(-2, c), delta), scale(2, row(1))), -2, "C")
    })
    require(q and s and mul(p, s) == mul(q, r), "cross product mismatch")
    print("Exact equality after momentum row identities. Tier two unchanged.")
    for dag in (u, v):
        ops = Counter(node["op"] for node in dag["nodes"])
        m = ops["mul"] + ops["div"]
        print(f"tier 1: mul_div={m}, total={m+ops['add']+ops['sub']}")


if __name__ == "__main__":
    audit(*(Path(path).read_bytes() for path in sys.argv[1:]))
