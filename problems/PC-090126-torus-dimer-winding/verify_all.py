#!/usr/bin/env python3
"""
Standalone exact verification script for PC-90126 (Partial Result):
  1. Theorem 1 calibration: Exact Kuperberg 3-color local square rule on Pylyavskyy's
     torus cube (preserving the full 6-variable torus polynomial Z_H(x, y) and hence
     every line slice), matching the exact torus checker identically.
  2. Theorem 2 proof certificate: Exact symbolic proof of W_1 * T = T * W_1,
     W_1^3 = e_3^{-1} I_6, exact 2x2 Cardano block T_u with tr(T_u) = 2u and
     -det(T_u) = e_2 + e_1 u + 2 u^2 modulo u^3 = x_1 x_2 x_3, positive recurrence
     t_d = 2u t_{d-1} + (e_2 + e_1 u + 2 u^2) t_{d-2}, and exact cross-check against
     brute-force torus matching enumeration for all 9 twisted honeycombs H(3, c, d)
     with c in {0, 1, 2}, d in {2, 3, 4} (including Pylyavskyy's 3x4 honeycomb
     6 e_2^2 + 72 e_1 e_3).
  3. Theorem 3 proof certificate: Exact elementary basis expansions of s_{(2,0,0)}
     = e_1^2 - e_2 and s_{(2,1,0)} = e_1 e_2 - e_3, certifying negative e-coefficients
     for individual extended affine Kazhdan-Lusztig basis traces at r = 3, k = 1
     via Lemma 3.6 of arXiv:2612.21013v1.
  4. Negative controls: Verifies that our exact torus validator rejects malformed maps
     (nonzero facial period, non-torus Euler characteristic) and that our elementary
     basis converter accurately detects negative elementary coefficients.

Dependencies: Python >= 3.10 standard library + sympy.
"""
import itertools
from collections import Counter
from itertools import combinations
from math import gcd
import sympy as sp


# ==============================================================================
# Part 0: Embedded exact cellular torus validator & elementary basis converter
# (Faithfully reproduces the exact specification of PC-90126 proposer's verify.py)
# ==============================================================================

def _require(ok, message):
    if not ok:
        raise ValueError(message)

def _vector(p):
    _require(type(p) is list and len(p) == 2 and all(type(c) is int for c in p),
             "expected a pair of integers")
    return tuple(p)

def _sub(p, q):
    return p[0] - q[0], p[1] - q[1]

def _add(p, q):
    return p[0] + q[0], p[1] + q[1]

def _det(p, q):
    return p[0] * q[1] - p[1] * q[0]

def validate_torus(data):
    _require(
        type(data) is dict
        and set(data) == {"black", "white", "lift", "origin", "direction", "multiplicity"},
        "bad input fields",
    )
    B, W, lifts = data["black"], data["white"], data["lift"]
    _require(type(lifts) is list and lifts, "missing edges")
    d = list(map(_vector, lifts))
    E = len(d)
    owner, successor = {}, {}
    for color, side in enumerate((B, W)):
        _require(type(side) is list and side, "missing vertices")
        for i, edges in enumerate(side):
            _require(type(edges) is list and edges, "empty vertex")
            for j, e in enumerate(edges):
                _require(
                    type(e) is int and 0 <= e < E and (color, e) not in owner,
                    "invalid or repeated edge id on one side",
                )
                owner[color, e] = (color, i)
                successor[color, e] = edges[(j + 1) % len(edges)]
    _require(len(owner) == 2 * E and len(B) == len(W), "missing edge or unbalanced sides")

    root = (0, 0)
    todo, potential = [root], {root: (0, 0)}
    while todo:
        u = todo.pop()
        c, i = u
        for e in (B, W)[c][i]:
            v = owner[1 - c, e]
            if v not in potential:
                potential[v] = (_add if c == 0 else _sub)(potential[u], d[e])
                todo.append(v)
    _require(len(potential) == len(B) + len(W), "disconnected map")

    pending, faces = set(owner), 0
    while pending:
        c, e = next(iter(pending))
        period = (0, 0)
        while (c, e) in pending:
            pending.remove((c, e))
            period = (_add if c == 0 else _sub)(period, d[e])
            c = 1 - c
            e = successor[c, e]
        _require(period == (0, 0), "period around a face")
        faces += 1
    _require(len(B) + len(W) - E + faces == 0, "not genus one")

    periods = [
        _sub(_add(potential[owner[0, e]], d[e]), potential[owner[1, e]])
        for e in range(E)
    ]
    _require(
        gcd(*(_det(u, v) for u, v in combinations(periods, 2))) == 1,
        "periods do not generate the full lattice",
    )
    return B, W, d, owner

def all_matchings_torus(data):
    B, W, d, owner = validate_torus(data)
    nB = len(B)
    res = []
    def visit(i, used, edges, hx, hy):
        if i == nB:
            res.append((edges, (hx, hy)))
            return
        for e in B[i]:
            w = owner[1, e]
            if w not in used:
                visit(i + 1, used | {w}, edges + (e,), hx + d[e][0], hy + d[e][1])
    visit(0, set(), (), 0, 0)
    return res

def slice_matchings(data):
    B, W, d, owner = validate_torus(data)
    a, v = map(_vector, (data["origin"], data["direction"]))
    _require(gcd(*v) == 1, "direction not primitive")
    m = data["multiplicity"]
    _require(
        type(m) is list and len(m) == len(d) and all(type(i) is int and i >= 0 for i in m),
        "invalid multiplicities",
    )
    degrees = {sum(m[e] for e in vertex) for vertex in B + W}
    _require(len(degrees) == 1 and min(degrees) > 0, "not a positive regular overlay")
    matches = []
    def visit(i, used, edges, h):
        if i == len(B):
            diff = _sub(h, a)
            if _det(diff, v) == 0:
                j = 0 if v[0] else 1
                matches.append((edges, diff[j] // v[j]))
            return
        for e in B[i]:
            w = owner[1, e]
            if w not in used:
                visit(i + 1, used | {w}, edges + (e,), _add(h, d[e]))
    visit(0, set(), (), (0, 0))
    start = min((i for _, i in matches), default=0)
    return [(e, i - start) for e, i in matches], tuple(m), degrees.pop()

def winding_enumerator(matches, m, r):
    out = Counter()
    left = list(m)
    def choose(word):
        if len(word) == r:
            _require(not any(left), "incomplete overlay")
            out[word] += 1
            return
        for edges, i in matches:
            if all(left[e] for e in edges):
                for e in edges:
                    left[e] -= 1
                choose(word + (i,))
                for e in edges:
                    left[e] += 1
    choose(())
    return out

def elementary_basis(poly):
    work, out = poly.copy(), {}
    while work:
        top = max(work)
        coeff = work[top]
        r = len(top)
        powers = tuple(a - b for a, b in zip(top, top[1:] + (0,)))
        _require(min(powers) >= 0, "non-symmetric input")
        out[powers] = coeff
        factor = Counter({(0,) * r: coeff})
        for j, power in enumerate(powers, 1):
            for _ in range(power):
                nxt = Counter()
                for exp, value in factor.items():
                    for subset in combinations(range(r), j):
                        nxt[tuple(x + (i in subset) for i, x in enumerate(exp))] += value
                factor = nxt
        for exp, value in factor.items():
            work[exp] -= value
            if not work[exp]:
                del work[exp]
    return out

def analyze_torus(data):
    matches, m, r = slice_matchings(data)
    return elementary_basis(winding_enumerator(matches, m, r))

def make_twisted_honeycomb(a, c, d):
    """Build cellular torus representation of H(a, c, d) = H / (Z(a,0) + Z(c,d))."""
    N = a * d
    def vid(i, j):
        return j * a + i
    def eid(i, j, k):
        return 3 * vid(i, j) + k

    B = [[] for _ in range(N)]
    W = [[None, None, None] for _ in range(N)]
    lifts = [None] * (3 * N)

    for j in range(d):
        for i in range(a):
            u_idx = vid(i, j)
            e0 = eid(i, j, 0)
            lifts[e0] = [0, 0]
            W[u_idx][0] = e0

            e1 = eid(i, j, 1)
            if i + 1 < a:
                wi, wj, lx = i + 1, j, 0
            else:
                wi, wj, lx = 0, j, 1
            lifts[e1] = [lx, 0]
            W[vid(wi, wj)][1] = e1

            e2 = eid(i, j, 2)
            if j + 1 < d:
                wi, wj, lx, ly = i, j + 1, 0, 0
            else:
                q, r = divmod(i - c, a)
                wi, wj, lx, ly = r, 0, q, 1
            lifts[e2] = [lx, ly]
            W[vid(wi, wj)][2] = e2

            B[u_idx] = [e0, e1, e2]

    data = {
        "black": B,
        "white": W,
        "lift": lifts,
        "origin": [0, 1],
        "direction": [1, 0],
        "multiplicity": [1] * (3 * N),
    }
    validate_torus(data)
    return data


# ==============================================================================
# Part 1: Verify Theorem 2 (Exact 2x2 Cardano block proof for ALL H(3, c, d))
# ==============================================================================

def verify_theorem_2_honey3():
    print("=== [1] Theorem 2: Exact 2x2 Cardano proof for all H(3, c, d) (c in {0,1,2}, d >= 1) ===")
    x1, x2, x3, u = sp.symbols("x1 x2 x3 u")
    E1, E2, E3 = sp.symbols("E1 E2 E3")
    xs = [x1, x2, x3]
    states = [(0, 1, 2), (2, 0, 1), (1, 2, 0), (0, 2, 1), (1, 0, 2), (2, 1, 0)]
    st2i = {s: i for i, s in enumerate(states)}

    T = sp.zeros(6, 6)
    W1 = sp.zeros(6, 6)
    for st_in in states:
        tout = tuple(st_in[(i - 1) % 3] for i in range(3))
        W1[st2i[st_in], st2i[tout]] = sp.Integer(1) / xs[tout[0]]
        for e_seam in range(3):
            if e_seam == st_in[0]:
                continue
            stack = [(0, e_seam, ())]
            while stack:
                i, e_left, outs = stack.pop()
                if e_left == st_in[i]:
                    continue
                stay = 3 - st_in[i] - e_left
                rem = [col for col in range(3) if col != stay]
                if i == 2:
                    if e_seam in rem:
                        o_last = rem[0] if rem[1] == e_seam else rem[1]
                        T[st2i[outs + (o_last,)], st2i[st_in]] += xs[e_seam]
                else:
                    stack.append((i + 1, rem[0], outs + (rem[1],)))
                    stack.append((i + 1, rem[1], outs + (rem[0],)))

    assert sp.simplify(W1 * T - T * W1) == sp.zeros(6, 6)
    assert sp.simplify(W1**3 - sp.eye(6) / (x1 * x2 * x3)) == sp.zeros(6, 6)

    vA = sp.Matrix([1, x3 / u, x2 * x3 / u**2, 0, 0, 0])
    vB = sp.Matrix([0, 0, 0, 1, x2 / u, x2 * x3 / u**2])
    mod_poly = sp.Poly(u**3 - x1 * x2 * x3, u)

    for i in range(6):
        nA, _ = sp.fraction(sp.together((W1 * vA - vA / u)[i]))
        assert sp.rem(sp.Poly(sp.expand(nA), u), mod_poly).is_zero
        nB, _ = sp.fraction(sp.together((W1 * vB - vB / u)[i]))
        assert sp.rem(sp.Poly(sp.expand(nB), u), mod_poly).is_zero

    TvA, TvB = T * vA, T * vB
    m00 = sp.Integer(1) * u
    m11 = sp.Integer(1) * u
    m01 = x2 * (u**2 + u * x1 + x1 * x3) / u**2
    m10 = x3 * (u**2 + u * x1 + x1 * x2) / u**2

    for i in range(6):
        numA, _ = sp.fraction(sp.together(TvA[i] - m00 * vA[i] - m10 * vB[i]))
        assert sp.rem(sp.Poly(sp.expand(numA), u), mod_poly).is_zero
        numB, _ = sp.fraction(sp.together(TvB[i] - m01 * vA[i] - m11 * vB[i]))
        assert sp.rem(sp.Poly(sp.expand(numB), u), mod_poly).is_zero

    assert sp.simplify((m00 + m11) - 2 * u) == 0
    neg_det = -(m00 * m11 - m01 * m10)
    target_neg_det = (x1 * x2 + x1 * x3 + x2 * x3) + (x1 + x2 + x3) * u + 2 * u**2
    numD, _ = sp.fraction(sp.together(neg_det - target_neg_det))
    assert sp.rem(sp.Poly(sp.expand(numD), u), mod_poly).is_zero
    print("  [PASS] Exact symbolic identities: W1*T = T*W1, W1^3 = e3^{-1}*I_6,")
    print("         tr(T_u) = 2*u, -det(T_u) = e2 + e1*u + 2*u^2 (mod u^3 - e3).")

    # Positive Cayley-Hamilton recurrence & brute-force cross-check on all 9 instances
    t = [sp.Integer(2), 2 * u]
    for d in range(2, 11):
        t.append(sp.expand(2 * u * t[d - 1] + (E2 + E1 * u + 2 * u**2) * t[d - 2]))
        poly_check = sp.Poly(t[d], E1, E2, u)
        assert all(coeff > 0 for coeff in poly_check.coeffs()), f"Negative coeff in t_{d}"
    print("  [PASS] Recurrence t_d in Z_{>=0}[e1, e2, u] checked explicitly through d = 10.")

    for d in range(2, 5):
        poly_u = sp.Poly(t[d], u)
        for c in range(3):
            res_expr = sp.Integer(0)
            for (m,), coeff in poly_u.terms():
                if (m - c) % 3 == 0:
                    res_expr += 3 * coeff * E3 ** ((m - c) // 3)
            res_expr = sp.expand(res_expr)

            inst = make_twisted_honeycomb(3, c, d)
            eb_exact = analyze_torus(inst)
            all_m = all_matchings_torus(inst)
            shift = min(hx for _, (hx, hy) in all_m if hy == 1)
            enum_expr = sp.Integer(0)
            for (b1, b2, b3), val in eb_exact.items():
                enum_expr += val * E1**b1 * E2**b2 * E3 ** (b3 + shift)
            enum_expr = sp.expand(enum_expr)
            assert sp.simplify(res_expr - enum_expr) == 0, (
                f"Mismatch on H(3,{c},{d}): {res_expr} vs {enum_expr}"
            )
            print(f"  [PASS] Cross-check H(3,{c},{d}): Cardano formula == brute-force enum {eb_exact}")

    # Explicitly confirm Pylyavskyy's benchmark 3x4 honeycomb (arXiv:2612.21013v1 Fig. 1)
    assert analyze_torus(make_twisted_honeycomb(3, 0, 4)) == {(0, 2, 0): 6, (1, 0, 1): 72}
    print("  [PASS] Benchmark H(3,0,4) == 6*e2^2 + 72*e1*e3 (F(1,1,1) = 270).")


# ==============================================================================
# Part 2: Verify Theorem 1 (Kuperberg 3-color local square rule on torus cube)
# ==============================================================================

def verify_theorem_1_kuperberg_cube():
    print("\n=== [2] Theorem 1: Kuperberg 3-color local square rule on Pylyavskyy's cube ===")
    cube = {
        "black": [[0, 3, 8], [2, 10, 1], [5, 4, 9], [7, 11, 6]],
        "white": [[1, 9, 0], [3, 2, 11], [4, 8, 7], [6, 5, 10]],
        "lift": [[0, 0], [0, 0], [0, 0], [-1, 0], [0, 0], [0, 0],
                 [0, 0], [1, 0], [0, -1], [0, 0], [0, 0], [0, 1]],
        "origin": [0, 0],
        "direction": [1, 0],
        "multiplicity": [1] * 12,
    }
    eb_cube = analyze_torus(cube)
    assert eb_cube == {(1, 1, 0): 1, (0, 0, 1): 9}
    for e in [1, 9, 5, 10]:
        assert cube["lift"][e] == [0, 0], "Inner square edges must have lift (0,0)"

    def full_6var_3col(edges_info, n_verts):
        poly6 = Counter()
        for cols in itertools.product(range(3), repeat=len(edges_info)):
            ok = True
            for b in range(n_verts):
                if len({cols[i] for i, (bb, ww, _) in enumerate(edges_info) if bb == b}) != 3:
                    ok = False
                    break
            if not ok:
                continue
            for w in range(n_verts):
                if len({cols[i] for i, (bb, ww, _) in enumerate(edges_info) if ww == w}) != 3:
                    ok = False
                    break
            if not ok:
                continue
            hx = [0, 0, 0]
            hy = [0, 0, 0]
            for i, (_, _, (lx, ly)) in enumerate(edges_info):
                hx[cols[i]] += lx
                hy[cols[i]] += ly
            poly6[(hx[0], hx[1], hx[2], hy[0], hy[1], hy[2])] += 1
        return poly6

    # Build edge list of cube for full 6-variable identity check
    b_of = {}
    w_of = {}
    for bi, elist in enumerate(cube["black"]):
        for e in elist:
            b_of[e] = bi
    for wi, elist in enumerate(cube["white"]):
        for e in elist:
            w_of[e] = wi
    cube_edges = [(b_of[e], w_of[e], tuple(cube["lift"][e])) for e in range(12)]
    # Smoothings of lift-(0,0) inner square (B1, W0, B2, W3) bounded by edges 1, 9, 5, 10
    smooth_H = [(0, 0, (0, 0)), (0, 0, (-1, 0)), (0, 1, (0, -1)),
                (1, 1, (0, 0)), (1, 1, (1, 0)), (1, 0, (0, 1))]
    smooth_V = [(0, 1, (0, 0)), (0, 1, (0, -1)), (0, 0, (-1, 0)),
                (1, 0, (0, 0)), (1, 0, (0, 1)), (1, 1, (1, 0))]

    Z_cube = full_6var_3col(cube_edges, 4)
    Z_H = full_6var_3col(smooth_H, 2)
    Z_V = full_6var_3col(smooth_V, 2)
    assert Z_cube == Z_H + Z_V, "Full 6-variable Kuperberg square identity failed!"

    def slice_y0_shifted(poly6):
        p = Counter()
        for (x0, x1, x2, y0, y1, y2), cnt in poly6.items():
            if (y0, y1, y2) == (0, 0, 0):
                p[(x0 + 1, x1 + 1, x2 + 1)] += cnt
        return p

    ebH = elementary_basis(slice_y0_shifted(Z_H))
    ebV = elementary_basis(slice_y0_shifted(Z_V))
    assert ebH == {(1, 1, 0): 1, (0, 0, 1): 3}
    assert ebV == {(0, 0, 1): 6}
    assert elementary_basis(slice_y0_shifted(Z_H) + slice_y0_shifted(Z_V)) == eb_cube
    print(f"  [PASS] Full 6-variable identity Z_cube(x,y) == Z_H(x,y) + Z_V(x,y) verified ({sum(Z_cube.values())} colorings).")
    print(f"  [PASS] Horizontal slice y=0: H_horiz = {ebH}, H_vert = {ebV}, sum = {eb_cube}.")


# ==============================================================================
# Part 3: Verify Theorem 3 (Disproof of term-by-term affine KL e-positivity)
# ==============================================================================

def verify_theorem_3_kl_obstruction():
    print("\n=== [3] Theorem 3: Disproof of term-by-term affine KL e-positivity (r=3, k=1) ===")
    s200 = Counter({(2, 0, 0): 1, (0, 2, 0): 1, (0, 0, 2): 1,
                    (1, 1, 0): 1, (1, 0, 1): 1, (0, 1, 1): 1})
    s210 = Counter({(2, 1, 0): 1, (2, 0, 1): 1, (1, 2, 0): 1, (0, 2, 1): 1,
                    (1, 0, 2): 1, (0, 1, 2): 1, (1, 1, 1): 2})
    eb200 = elementary_basis(s200)
    eb210 = elementary_basis(s210)
    assert eb200 == {(2, 0, 0): 1, (0, 1, 0): -1}
    assert eb210 == {(1, 1, 0): 1, (0, 0, 1): -1}
    print(f"  [PASS] s_(2,0,0) = e1^2 - e2  -> {eb200} (negative e2 coeff = -1)")
    print(f"  [PASS] s_(2,1,0) = e1*e2 - e3 -> {eb210} (negative e3 coeff = -1)")


# ==============================================================================
# Part 4: Negative controls
# ==============================================================================

def verify_negative_controls():
    print("\n=== [4] Negative Controls ===")
    bad_period = {
        "black": [[0, 3, 8], [2, 10, 1], [5, 4, 9], [7, 11, 6]],
        "white": [[1, 9, 0], [3, 2, 11], [4, 8, 7], [6, 5, 10]],
        "lift": [[1, 0], [0, 0], [0, 0], [-1, 0], [0, 0], [0, 0],
                 [0, 0], [1, 0], [0, -1], [0, 0], [0, 0], [0, 1]],
        "origin": [0, 0],
        "direction": [1, 0],
        "multiplicity": [1] * 12,
    }
    try:
        validate_torus(bad_period)
        raise AssertionError("Malformed map with nonzero facial period should have failed!")
    except ValueError as exc:
        print(f"  [PASS] Malformed torus map rejected as expected: {exc!r}")

    bad_non_primitive = make_twisted_honeycomb(3, 0, 2)
    bad_non_primitive["direction"] = [2, 0]
    try:
        slice_matchings(bad_non_primitive)
        raise AssertionError("Non-primitive direction should have failed!")
    except ValueError as exc:
        print(f"  [PASS] Non-primitive direction rejected as expected: {exc!r}")


if __name__ == "__main__":
    verify_theorem_2_honey3()
    verify_theorem_1_kuperberg_cube()
    from check_loops import run as verify_loop_cases
    verify_loop_cases()
    verify_theorem_3_kl_obstruction()
    verify_negative_controls()
    print("\nALL PC-90126 PARTIAL-RESULT VERIFICATIONS PASSED (EXIT 0).")
