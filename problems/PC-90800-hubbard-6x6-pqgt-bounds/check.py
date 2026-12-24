"""Exact check of a certificate file: python check.py FILE.npz

Prints rational bounds  dual <= p* <= primal  on the optimum p* of the semidefinite program;
the first number is also a lower bound on the ground-state energy with N electrons.
All decisions use integers and fractions. Floating point only proposes Cholesky factors.
"""
import json
import sys
from fractions import Fraction

import numpy as np

from sdp import TIERS, Torus, common_denominator

BITS = 40
HALF = 21
TOLERANCE = Fraction(1, 10**4)


class Reject(Exception):
    pass


def require(condition, message):
    if not condition:
        raise Reject(message)


def exact_product(sparse, vector):
    """sparse integer matrix times a vector of 64-bit integers, as Python integers"""
    base = 1 << 24
    high, low = np.divmod(vector, base)
    row_sum = int(abs(sparse).sum(axis=1).max())
    require(row_sum * max(base, int(abs(high).max()) + 1) < 2**63, "entries too large")
    return (sparse @ high).astype(object) * base + (sparse @ low).astype(object)


def gram(low):
    """L L^T in exact integers for |L| < 2^42"""
    high, rest = np.divmod(low, 1 << HALF)
    require(int(abs(low).max()) < 2 ** (2 * HALF) and len(low) < 2**19, "Cholesky factor out of range")
    cross = high @ rest.T
    return ((high @ high.T).astype(object) << (2 * HALF)) + ((cross + cross.T).astype(object) << HALF) + (rest @ rest.T).astype(object)


def eigenvalue_bound(numerator, denominator):
    """Fraction l with A - l >= 0 for the symmetric matrix A = numerator / denominator.

    For any integer matrix L and any t, with R = A - t - L L^T / 4^s:  A >= t - max_i sum_j |R_ij|.
    """
    require((numerator == numerator.T).all(), "matrix is not symmetric")
    a = (numerator / denominator).astype(float)
    n = len(a)
    lam = np.linalg.eigvalsh(a)[0]
    norm = max(np.abs(a).sum(1).max(), 1e-6)
    shift = lam / 2 if lam > 1e-11 * norm else lam - 1e-11 * norm
    a[np.diag_indices(n)] -= shift
    s = 41 - int(np.ceil(np.log2(a.diagonal().max()) / 2))
    low = np.rint(np.linalg.cholesky(a) * 2.0**s).astype(np.int64)
    t = Fraction(round(shift * 2**80), 2**80)
    fine = 2 * s + 80
    rest = (numerator << fine) - gram(low) * (denominator << 80)
    rest[np.diag_indices(n)] -= int(t * (denominator << fine))
    return t - Fraction(int(abs(rest).sum(1).max()) + 1, denominator << fine)


def read_case(text, extra=()):
    case = json.loads(str(text))
    require(set(case) == {"lx", "ly", "n", "tp", "u", *extra}, "case fields")
    require(all(type(case[k]) is int for k in ("lx", "ly", "n")) and all(type(case[k]) is str for k in ("tp", "u")),
            "case values: lx, ly, n integers, tp and u strings")
    return case


def load(path):
    with np.load(path, allow_pickle=False) as f:
        data = {k: f[k] for k in f.files}
    case = read_case(data.pop("case"), ("tier", "bits"))
    require(case["bits"] == BITS and case["tier"] in TIERS, "case values")
    torus = Torus(case["lx"], case["ly"], case["n"], case["tp"], case["u"])
    require(torus.u >= 0 and 2 <= case["n"] < 2 * torus.m, "case values")
    for name, a in data.items():
        require(a.dtype == np.int64, f"{name}: 64-bit integers expected")
        require(int(a.max()) < 2**50 and int(a.min()) > -(2**50), f"{name}: entries too large")
    return case, torus, data


def blocks(torus, tier):
    for name in TIERS[tier]:
        for k in torus.k_reps:
            if torus.labels(name, k).shape[1]:
                yield name, k


def pair_split(torus, residual):
    """Matrices D with sum <D, P-blocks(F)> = residual . F"""
    m, orbit = torus.m, torus.orbit
    count = np.bincount(orbit.ravel())
    h = [r / int(c) for r, c in zip(residual, count)]
    out = {}
    for name in ("P0", "P1"):
        for k in torus.k_reps:
            lab = torus.labels(name, k).T
            if not len(lab):
                continue
            d = np.empty((len(lab), len(lab)), dtype=object)
            for i, (p, q) in enumerate(lab):
                for j, (r, s) in enumerate(lab):
                    if name == "P1":
                        d[i, j] = torus.k_size[k] * (h[orbit[p, q, r]] - h[orbit[p, q, s]])
                    else:
                        orders = [(a, b) for a in {(p, q), (q, p)} for b in {(r, s), (s, r)}]
                        d[i, j] = torus.k_size[k] * sum(h[orbit[a[0], a[1], b[0]]] for a, b in orders) / 4
            out[name, k] = d
    return out


def check_dual(torus, tier, data):
    y = Fraction(int(data["y"]), 2**BITS)
    residual = [e - y * int(t) for e, t in zip(torus.energy, torus.trace)]
    slack, maps, worst = {}, {}, Fraction(0)
    for name, k in blocks(torus, tier):
        key = f"{name}_{k}"
        n, scale, s = torus.block(name, k)
        require(key in data and data[key].shape == (n, n), f"{key}: missing or wrong shape")
        z = data[key].copy()
        require((z == z.T).all(), f"{key}: not symmetric")
        if name in ("P0", "P1"):
            slack[name, k], maps[name, k] = z, (scale, s)
        else:
            bound = eigenvalue_bound(z.astype(object), 2**BITS)
            worst = min(worst, bound)
            if bound < 0:
                z[np.diag_indices(n)] += int(-bound * 2**BITS) + 1
        part = exact_product(s.T.tocsr(), z.ravel())
        residual = [r - Fraction(int(v), scale * 2**BITS) for r, v in zip(residual, part)]
    # the residual is moved into the slacks of P, which can represent every two-particle operator
    split = pair_split(torus, residual)
    back, weight = [Fraction(0)] * torus.size, [Fraction(0)] * torus.size
    delta = Fraction(0)
    for (name, k), d in split.items():
        scale, s = maps[name, k]
        w = torus.pair_weight(name, k)
        s = s.tocoo()
        for f, o, v in zip(s.row, s.col, s.data):
            i, j = divmod(int(f), len(w))
            back[o] += d[i, j] * int(v) / scale
            if i == j:
                weight[o] += torus.k_size[k] * w[i] * int(v) / scale
        z = slack[name, k].astype(object) * Fraction(1, 2**BITS) + d
        den = common_denominator(z.ravel())
        num = np.array([[int(v * den) for v in row] for row in z], dtype=object)
        bound = eigenvalue_bound(num, den)
        delta = max(delta, -bound / (torus.k_size[k] * min(w)))
    require(back == residual, "residual not represented by the P slacks")
    require(weight == [Fraction(int(t), 2) for t in torus.trace], "trace identity")
    pairs = torus.n * (torus.n - 1)
    return {"stored_dual": y * pairs, "max_residual": max(map(abs, residual)), "lowest_slack_bound": worst,
            "trace_shift": delta * pairs / 2, "lower": y * pairs - delta * pairs / 2}


def check_primal(torus, tier, data):
    x = data["F"]
    require(x.shape == (torus.size,), "F: wrong shape")
    norm = sum(int(t) * int(v) for t, v in zip(torus.trace, x))
    require(norm > 0, "F: trace not positive")
    lowest = None
    for name, k in blocks(torus, tier):
        n, scale, s = torus.block(name, k)
        a = exact_product(s, x).reshape(n, n)
        bound = eigenvalue_bound(a, scale * 2**BITS)
        require(bound >= 0, f"F: {name}_{k} not shown to be positive")
        lowest = bound if lowest is None else min(lowest, bound)
    pairs = torus.n * (torus.n - 1)
    value = pairs * sum(e * int(v) for e, v in zip(torus.energy, x)) / norm
    return {"upper": value, "lowest_eigenvalue_bound": lowest}


def decimal(value, digits, up):
    scaled = value * 10**digits
    n = -((-scaled.numerator) // scaled.denominator) if up else scaled.numerator // scaled.denominator
    return f"{'-' if n < 0 else ''}{abs(n) // 10**digits}.{abs(n) % 10**digits:0{digits}d}"


def check(path):
    case, torus, data = load(path)
    names = {f"{n}_{k}" for n, k in blocks(torus, case["tier"])} | {"y", "F"}
    require(set(data) == names, "file must hold y, F and exactly the blocks of the tier")
    dual, primal = check_dual(torus, case["tier"], data), check_primal(torus, case["tier"], data)
    require(dual["lower"] <= primal["upper"], "bounds in the wrong order")
    m = torus.m
    return {"case": case,
            "optimum_per_site_at_least": decimal(dual["lower"] / m, 9, False),
            "optimum_per_site_at_most": decimal(primal["upper"] / m, 9, True),
            "width_per_site": float((primal["upper"] - dual["lower"]) / m),
            "width_within_tolerance": primal["upper"] - dual["lower"] <= TOLERANCE * m,
            "stored_dual_per_site": float(dual["stored_dual"] / m),
            "max_residual": float(dual["max_residual"]),
            "lowest_slack_bound": float(dual["lowest_slack_bound"]),
            "trace_shift_per_site": float(dual["trace_shift"] / m),
            "lowest_primal_eigenvalue_bound": float(primal["lowest_eigenvalue_bound"])}


if __name__ == "__main__":
    try:
        print(json.dumps(check(sys.argv[1]), indent=1))
    except Reject as err:
        print("REJECTED:", err)
        sys.exit(1)
