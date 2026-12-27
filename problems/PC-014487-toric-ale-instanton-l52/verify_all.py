#!/usr/bin/env python3
"""
Complete, independent, self-contained verification script for PC-014487:
"Can a smooth toric Ricci-flat ALE instanton have an L(5,2) end?"

Answer: NO. Every smooth toric Ricci-flat ALE gravitational instanton whose
group at infinity has order 5 is a 5-center collinear multi-Eguchi-Hanson
metric (end L(5,1)), and none has end L(5,2).

Dependencies: Python 3 standard library + mpmath (outward-rounded interval
arithmetic via mpmath.iv at 55 decimal digits).

Checks performed:
  [Check 1] Exact classification of the 8 admissible L(5,2) end vectors v_n,
            their 8-point open diamonds D(v_0, v_n), and boundary constraints
            (kappa_1 != 0, kappa_{n-1} != 0).
  [Check 2] 300-state Acyclicity Theorem across all 8 end vectors (longest
            directed path = 4 edges) + exhaustive DFS over all irreducible
            ternary diamond L(5,2) chains of all lengths n >= 1 to infinity
            (exactly 2 canonical irreducible chains: n=5 and n=7).
  [Check 3] Exhaustive enumeration of all canonical ternary diamond L(5,2)
            chains D_n for n <= 10 (counts: 0 for n<=4; 1, 1, 5, 8, 23, 47 for
            n=5..10), verifying 1 <= r <= n-2 and D_2 symmetry invariance.
  [Check 4] Rigorous 55-digit Krawczyk interval-arithmetic certification of
            all 38 canonical chains in D_5 U ... U D_9 using exact dyadic
            rational turning points w_k = W_k / 2^17 from certificates.json:
              - 12 chains certified strictly positive (min_j lower(b_j) > 0),
              - 26 chains certified strictly negative (upper(Psi) < 0),
              - all 38 with Krawczyk contraction norm M < 1e-21.
  [Check 5] Independent Hankel-matrix determinant cross-check (direct s x s
            moment matrix determinant vs Heine subset sum) at all 38 midpoints.
  [Check 6] Exact rod-vector verification of safe reductions (R1/R2/R3) for
            all 47 canonical chains in D_10 into certified negative chains in
            D_8 U D_9, closing the strong induction for all n >= 9.
  [Check 7] Independent numerical verification of the core analytic identities:
            (a) ALE homogeneous first law tr(Z S) = 0 and Hessian identity
                -tr(dZ S) = sum_{i>j} (w_i - w_j) K_{ij}^2,
            (b) Particle-hole duality c_omega H_s(omega^v_(j)) = (-1)^j H_{n-s}(omega_(j)),
            (c) Exact Single-Zero Insertion cancellation constant S_* from
                Christoffel's identity,
            (d) Exact +-1-deletion insertion limit s_* = a'_{i-1}/(a'_{i-1}+a'_i).
"""

from __future__ import annotations

import json
import sys
import time
from itertools import combinations
from pathlib import Path

import mpmath as mp
from mpmath import iv

SCRIPT_DIR = Path(__file__).resolve().parent
CERT_PATH = SCRIPT_DIR / "certificates.json"


# ---------------------------------------------------------------------------
# Exact integer lattice & rod-chain utilities
# ---------------------------------------------------------------------------
def det2(a: tuple[int, int], b: tuple[int, int]) -> int:
    return a[0] * b[1] - a[1] * b[0]


def diamond_pts(p: int, q: int) -> set[tuple[int, int]]:
    v0, vn = (0, 1), (p, q)
    pts: set[tuple[int, int]] = set()
    for x in range(-abs(p) - 2, abs(p) + 3):
        for y in range(-abs(q) - abs(p) - 2, abs(q) + abs(p) + 3):
            if (x, y) == (0, 0):
                continue
            if abs(det2(v0, (x, y))) + abs(det2((x, y), vn)) < abs(p):
                pts.add((x, y))
    return pts


def rod_vectors(kappa: tuple[int, ...]) -> list[tuple[int, int]]:
    v = [(0, 1), (1, 0)]
    for k in kappa:
        v.append((k * v[-1][0] - v[-2][0], k * v[-1][1] - v[-2][1]))
    return v


def degree_r(vecs: list[tuple[int, int]]) -> int:
    ps = [x[0] for x in vecs[1:]]
    r = 0
    prev = ps[0]
    for x in ps[1:]:
        if x == 0:
            r += 1
            prev = -prev
        elif x * prev < 0:
            r += 1
            prev = x
        else:
            prev = x
    return r


def canon(kk: tuple[int, ...]) -> tuple[int, ...]:
    return min(
        kk,
        kk[::-1],
        tuple(-x for x in kk),
        tuple(-x for x in kk[::-1]),
    )


def target_vt_num(kappa: tuple[int, ...]) -> tuple[list[tuple[int, int]], int, int, list[tuple[int, int]]]:
    """Return (vecs, r, p, Vt_num) where tilde_v_j = (Vt_num[j][0]/5, Vt_num[j][1]/5)."""
    vecs = rod_vectors(kappa)
    v0, vn = vecs[0], vecs[-1]
    p = -det2(v0, vn)
    assert abs(p) == 5, f"Expected |p|=5, got {p}"
    r = degree_r(vecs)
    eps = 1 if (r % 2 == 0) else -1
    sgn_p = 1 if p > 0 else -1
    vt_num = []
    for vj in vecs:
        djn = det2(vj, vn)
        d0j = det2(v0, vj)
        nx = sgn_p * (-djn - eps * d0j)
        ny = sgn_p * (-djn + eps * d0j)
        vt_num.append((nx, ny))
    return vecs, r, p, vt_num


def is_in_D(kappa: tuple[int, ...]) -> bool:
    """Verify from first principles that kappa belongs to D (ternary diamond L(5,2))."""
    if not kappa or any(k not in (-1, 0, 1) for k in kappa):
        return False
    vecs = rod_vectors(kappa)
    v0, vn = vecs[0], vecs[-1]
    p, q = vn
    if abs(p) != 5 or (q % 5 not in (2, 3)):
        return False
    for vj in vecs[1:-1]:
        if abs(det2(v0, vj)) + abs(det2(vj, vn)) >= 5:
            return False
    for j in range(1, len(vecs)):
        if det2(vecs[j - 1], vecs[j]) != -1:
            return False
    r = degree_r(vecs)
    n = len(vecs) - 1
    if not (1 <= r <= n - 2):
        return False
    return True


def safe_reductions(kappa: tuple[int, ...]) -> list[tuple[str, int, tuple[int, ...]]]:
    """Enumerate all safe reductions (R1), (R2), (R3) of kappa."""
    m = len(kappa)
    out: list[tuple[str, int, tuple[int, ...]]] = []
    # R1: (0, 0) deletion (special case of single-0 deletion)
    for i in range(m - 1):
        if kappa[i] == 0 and kappa[i + 1] == 0:
            out.append(("R1(0,0)", i + 1, kappa[:i] + kappa[i + 2 :]))
    # R2: safe +-1 deletion
    for i in range(m):
        if kappa[i] in (1, -1):
            s = kappa[i]
            left_ok = (i == 0) or (kappa[i - 1] != -s)
            right_ok = (i == m - 1) or (kappa[i + 1] != -s)
            if left_ok and right_ok:
                lst = list(kappa)
                if i > 0:
                    lst[i - 1] -= s
                if i < m - 1:
                    lst[i + 1] -= s
                del lst[i]
                out.append((f"R2({s:+d})", i + 1, tuple(lst)))
    # R3: safe single-0 deletion (1,0,-1)->(0) or (-1,0,1)->(0)
    for i in range(1, m - 1):
        if kappa[i] == 0 and kappa[i - 1] * kappa[i + 1] == -1:
            out.append(("R3(pm1,0,mp1)", i + 1, kappa[: i - 1] + (0,) + kappa[i + 2 :]))
    return out


# ---------------------------------------------------------------------------
# Check 1: End vectors and open diamonds
# ---------------------------------------------------------------------------
def check_1_ends_and_diamonds() -> list[tuple[int, int]]:
    print("=== [Check 1] Admissible L(5,2) end vectors and open diamonds ===")
    v0, v1 = (0, 1), (1, 0)
    admissible_vns: list[tuple[int, int]] = []
    for p in (-5, 5):
        for q in range(-10, 11):
            if q % 5 not in (2, 3):
                continue
            # v1 = (1,0) must lie in D(v0, vn): |det(v0,v1)| + |det(v1,vn)| = 1 + |q| < 5
            if abs(det2(v0, v1)) + abs(det2(v1, (p, q))) < 5:
                admissible_vns.append((p, q))
    expected = [(-5, -3), (-5, -2), (-5, 2), (-5, 3), (5, -3), (5, -2), (5, 2), (5, 3)]
    assert sorted(admissible_vns) == expected, f"Mismatch: {admissible_vns}"

    for vn in expected:
        pts = diamond_pts(*vn)
        assert len(pts) == 8, f"Expected 8 nonzero lattice points in D(v0,{vn}), got {len(pts)}"
        assert (1, 0) in pts
        assert (0, -1) not in pts  # kappa_1 = 0 => v_2 = -v_0 not in open diamond
        assert (-vn[0], -vn[1]) not in pts  # kappa_{n-1} = 0 => v_{n-2} = -v_n not in open diamond
    print(f"  Verified all {len(expected)} admissible L(5,2) end vectors v_n:")
    print(f"    {expected}")
    print("  Each open diamond D(v_0, v_n) has exactly 8 nonzero lattice points.")
    print("  Verified kappa_1 != 0 and kappa_{n-1} != 0 for every diamond chain.")
    print("  [Check 1 PASSED]\n")
    return expected


# ---------------------------------------------------------------------------
# Check 2: 300-state Acyclicity Theorem & all irreducible chains to infinity
# ---------------------------------------------------------------------------
def check_2_acyclicity(all_vns: list[tuple[int, int]]) -> None:
    print("=== [Check 2] 300-state Acyclicity Theorem & Irreducible Chains (all n -> inf) ===")
    for vn in all_vns:
        pts = diamond_pts(*vn)
        pairs = [(u, v) for u in pts for v in pts if det2(u, v) == -1]
        assert len(pairs) == 20, f"Expected 20 oriented interior pairs in D(v0,{vn}), got {len(pairs)}"
        edges: dict[tuple, list[tuple]] = {}
        for u, v in pairs:
            for p2 in (-1, 0, 1):
                for p1 in (-1, 0, 1):
                    for need in (False, True):
                        if need and p1 == 0:
                            continue
                        st = (u, v, p2, p1, need)
                        outs = []
                        for x in (-1, 0, 1):
                            if need and x != -p1:
                                continue
                            if p1 == 0 and x == 0:
                                continue
                            if p1 == 0 and p2 * x == -1:
                                continue
                            w = (x * v[0] - u[0], x * v[1] - u[1])
                            if w not in pts:
                                continue
                            x_need = False if x == 0 else (p1 != -x)
                            outs.append((v, w, p1, x, x_need))
                        edges[st] = outs
        assert len(edges) == 300, f"Expected 300 states, got {len(edges)}"
        indeg = {st: 0 for st in edges}
        for st, outs in edges.items():
            for nxt in outs:
                indeg[nxt] += 1
        queue = [st for st, d in indeg.items() if d == 0]
        order = []
        while queue:
            st = queue.pop()
            order.append(st)
            for nxt in edges[st]:
                indeg[nxt] -= 1
                if indeg[nxt] == 0:
                    queue.append(nxt)
        assert len(order) == 300, f"Cycle detected for vn={vn}!"
        dp = {st: 0 for st in edges}
        for st in reversed(order):
            if edges[st]:
                dp[st] = 1 + max(dp[nxt] for nxt in edges[st])
        max_path = max(dp.values())
        assert max_path == 4, f"Expected longest path 4, got {max_path}"
    print("  All 8 end vectors have 300-state irreducible transition graphs.")
    print("  Kahn topological sort confirms 100% ACYCLICITY on all 8 graphs.")
    print("  Exact longest directed path in every 300-state DAG: 4 edges.")

    # Exhaustive DFS over ALL irreducible chains across ALL n >= 1 (terminates by acyclicity!)
    irred_canon: set[tuple[int, ...]] = set()
    max_depth_seen = 0
    for vn in all_vns:
        pts = diamond_pts(*vn)

        def dfs(vecs: list[tuple[int, int]], kappa: tuple[int, ...]) -> None:
            nonlocal max_depth_seen
            max_depth_seen = max(max_depth_seen, len(kappa))
            u, v = vecs[-2], vecs[-1]
            for x in (-1, 0, 1):
                w = (x * v[0] - u[0], x * v[1] - u[1])
                kk = kappa + (x,)
                # Check local irreducibility
                if len(kk) >= 2 and kk[-1] == 0 and kk[-2] == 0:
                    continue
                if len(kk) >= 3 and kk[-2] == 0 and kk[-3] * kk[-1] == -1:
                    continue
                if len(kk) >= 2:
                    idx = len(kk) - 2
                    if kk[idx] in (1, -1):
                        bad = -kk[idx]
                        left_ok = (idx == 0) or (kk[idx - 1] != bad)
                        right_ok = kk[idx + 1] != bad
                        if left_ok and right_ok:
                            continue
                if w == vn:
                    # Final symbol kk[-1] must also not be safe +-1
                    last_safe = False
                    if kk[-1] in (1, -1):
                        bad = -kk[-1]
                        if len(kk) == 1 or kk[-2] != bad:
                            last_safe = True
                    if not last_safe:
                        assert not safe_reductions(kk)
                        irred_canon.add(canon(kk))
                if w in pts:
                    dfs(vecs + [w], kk)

        dfs([(0, 1), (1, 0)], ())

    expected_irred = {canon((1, -1, 1, -1)), canon((1, -1, -1, 1, 1, -1))}
    assert irred_canon == expected_irred, f"Unexpected irreducible chains: {irred_canon}"
    print(f"  Exhaustive DFS across ALL n >= 1 terminated (max prefix length = {max_depth_seen}).")
    print(f"  TOTAL canonical irreducible chains in D across all n >= 1: {len(irred_canon)}")
    for c in sorted(irred_canon, key=lambda x: (len(x), x)):
        print(f"    n={len(c)+1}: {c}")
    print("  Corollary: EVERY kappa in D_n with n >= 8 admits a safe reduction (R1/R2/R3) into D_{n-1} U D_{n-2}.")
    print("  [Check 2 PASSED]\n")


# ---------------------------------------------------------------------------
# Check 3: Exhaustive enumeration of D_n for n <= 10
# ---------------------------------------------------------------------------
def check_3_enumerate_up_to_10(all_vns: list[tuple[int, int]]) -> tuple[dict[int, set[tuple[int, ...]]], dict[tuple[int, ...], tuple[int, ...]]]:
    print("=== [Check 3] Exhaustive enumeration of D_n for n <= 10 ===")
    by_n: dict[int, set[tuple[int, ...]]] = {n: set() for n in range(1, 11)}
    raw_by_n: dict[int, int] = {n: 0 for n in range(1, 11)}
    rep: dict[tuple[int, ...], tuple[int, ...]] = {}

    for vn in all_vns:
        pts = diamond_pts(*vn)

        def dfs(vecs: list[tuple[int, int]], kappa: tuple[int, ...]) -> None:
            m = len(vecs) - 1
            if m >= 10:
                return
            u, v = vecs[-2], vecs[-1]
            for k in (-1, 0, 1):
                w = (k * v[0] - u[0], k * v[1] - u[1])
                b = m + 1
                if w == vn:
                    kk = kappa + (k,)
                    assert is_in_D(kk), f"Chain {kk} failed is_in_D"
                    # Check all 4 D_2 symmetries stay in D
                    for sym in (kk, kk[::-1], tuple(-x for x in kk), tuple(-x for x in kk[::-1])):
                        assert is_in_D(sym), f"Symmetry {sym} of {kk} not in D"
                    raw_by_n[b] += 1
                    c = canon(kk)
                    by_n[b].add(c)
                    if c not in rep:
                        rep[c] = kk
                if w in pts:
                    dfs(vecs + [w], kappa + (k,))

        dfs([(0, 1), (1, 0)], ())

    expected_counts = {1: 0, 2: 0, 3: 0, 4: 0, 5: 1, 6: 1, 7: 5, 8: 8, 9: 23, 10: 47}
    for n in range(1, 11):
        assert len(by_n[n]) == expected_counts[n], f"n={n}: expected {expected_counts[n]}, got {len(by_n[n])}"
        print(f"  n={n:2d}: {len(by_n[n]):2d} canonical chains ({raw_by_n[n]:3d} oriented/reversed chains)")
    print("  Verified 1 <= r <= n-2 and full D_2 symmetry invariance for every chain.")
    print("  [Check 3 PASSED]\n")
    return by_n, rep


# ---------------------------------------------------------------------------
# Check 4 & Check 5: 55-digit Krawczyk interval certification + matrix cross-check
# ---------------------------------------------------------------------------
def precompute_subsets(n: int, s: int, w_list: list) -> list[tuple[tuple[int, ...], object]]:
    subs = []
    for S in combinations(range(n), s):
        v2 = w_list[0] * 0 + 1
        for i in range(s):
            for j in range(i + 1, s):
                d = w_list[S[i]] - w_list[S[j]]
                v2 = v2 * (d * d)
        subs.append((S, v2))
    return subs


def eval_G_and_J_iv(w_iv: list, u_iv: list, r: int, vt_num: list[tuple[int, int]]):
    n = len(w_iv)
    a = [iv.mpf(1)] + [iv.exp(uk) for uk in u_iv]
    subs_r = precompute_subsets(n, r, w_iv)
    subs_r1 = precompute_subsets(n, r + 1, w_iv)

    Pr = []
    for S, v2 in subs_r:
        p = v2
        for k in S:
            p = p * a[k]
        Pr.append((S, p))
    Pr1 = []
    for S, v2 in subs_r1:
        p = v2
        for k in S:
            p = p * a[k]
        Pr1.append((S, p))

    Hr = [iv.mpf(0)] * n
    Hr1 = [iv.mpf(0)] * n
    dHr = [[iv.mpf(0)] * (n - 1) for _ in range(n)]
    dHr1 = [[iv.mpf(0)] * (n - 1) for _ in range(n)]

    for S, p in Pr:
        for j in range(n):
            cnt = sum(1 for k in S if k < j)
            val = -p if (cnt & 1) else p
            Hr[j] = Hr[j] + val
            for k in S:
                if k >= 1:
                    dHr[j][k - 1] = dHr[j][k - 1] + val

    for S, p in Pr1:
        for j in range(n):
            cnt = sum(1 for k in S if k < j)
            val = -p if (cnt & 1) else p
            Hr1[j] = Hr1[j] + val
            for k in S:
                if k >= 1:
                    dHr1[j][k - 1] = dHr1[j][k - 1] + val

    G = [None] * (n - 1)
    J = [[None] * (n - 1) for _ in range(n - 1)]
    for j in range(1, n):
        vx, vy = vt_num[j]
        G[j - 1] = Hr[j] * Hr1[0] * vy - Hr1[j] * Hr[0] * vx
        for m in range(n - 1):
            J[j - 1][m] = (
                (dHr[j][m] * Hr1[0] + Hr[j] * dHr1[0][m]) * vy
                - (dHr1[j][m] * Hr[0] + Hr1[j] * dHr[0][m]) * vx
            )
    return G, J, Hr, Hr1


def eval_G_and_J_mp(w_mp: list, u_mp: list, r: int, vt_num: list[tuple[int, int]]):
    n = len(w_mp)
    a = [mp.mpf(1)] + [mp.exp(uk) for uk in u_mp]
    subs_r = precompute_subsets(n, r, w_mp)
    subs_r1 = precompute_subsets(n, r + 1, w_mp)

    Pr = []
    for S, v2 in subs_r:
        p = v2
        for k in S:
            p *= a[k]
        Pr.append((S, p))
    Pr1 = []
    for S, v2 in subs_r1:
        p = v2
        for k in S:
            p *= a[k]
        Pr1.append((S, p))

    Hr = [mp.mpf(0)] * n
    Hr1 = [mp.mpf(0)] * n
    dHr = [[mp.mpf(0)] * (n - 1) for _ in range(n)]
    dHr1 = [[mp.mpf(0)] * (n - 1) for _ in range(n)]

    for S, p in Pr:
        for j in range(n):
            cnt = sum(1 for k in S if k < j)
            val = -p if (cnt & 1) else p
            Hr[j] += val
            for k in S:
                if k >= 1:
                    dHr[j][k - 1] += val

    for S, p in Pr1:
        for j in range(n):
            cnt = sum(1 for k in S if k < j)
            val = -p if (cnt & 1) else p
            Hr1[j] += val
            for k in S:
                if k >= 1:
                    dHr1[j][k - 1] += val

    G = mp.matrix(n - 1, 1)
    J = mp.matrix(n - 1, n - 1)
    for j in range(1, n):
        vx, vy = vt_num[j]
        G[j - 1] = Hr[j] * Hr1[0] * vy - Hr1[j] * Hr[0] * vx
        for m in range(n - 1):
            J[j - 1, m] = (
                (dHr[j][m] * Hr1[0] + Hr[j] * dHr1[0][m]) * vy
                - (dHr1[j][m] * Hr[0] + Hr1[j] * dHr[0][m]) * vx
            )
    return G, J, Hr, Hr1


def hankel_matrix_det_mp(w_mp: list, a_mp: list, s: int) -> mp.mpf:
    """Independent direct s x s Hankel moment matrix determinant (no Heine sum)."""
    if s == 0:
        return mp.mpf(1)
    h = []
    for q in range(2 * s - 1):
        val = mp.mpf(0)
        for wk, ak in zip(w_mp, a_mp):
            val += ak * (wk ** q)
        h.append(val)
    M = mp.matrix(s, s)
    for i in range(s):
        for l in range(s):
            M[i, l] = h[i + l]
    return mp.det(M)


def check_4_and_5_certificates(by_n: dict[int, set[tuple[int, ...]]]) -> tuple[set[tuple[int, ...]], set[tuple[int, ...]]]:
    print("=== [Check 4 & Check 5] 55-digit Krawczyk Interval Certification + Matrix Cross-Check ===")
    mp.mp.dps = 55
    iv.dps = 55
    certs = json.loads(CERT_PATH.read_text(encoding="utf-8"))
    assert len(certs) == 38, f"Expected 38 certificates, found {len(certs)}"

    expected_canons: set[tuple[int, ...]] = set()
    for n in range(5, 10):
        expected_canons |= by_n[n]
    cert_canons = {canon(tuple(c["kappa"])) for c in certs}
    assert cert_canons == expected_canons, "Certificate set does not match exhaustive D_5 U ... U D_9!"

    pos_canons: set[tuple[int, ...]] = set()
    neg_canons: set[tuple[int, ...]] = set()
    max_M_norm = mp.mpf(0)
    max_mat_rel_err = mp.mpf(0)
    delta = mp.mpf("1e-25")

    for rec in certs:
        kappa = tuple(rec["kappa"])
        assert is_in_D(kappa)
        vecs, r, p, vt_num = target_vt_num(kappa)
        n = len(kappa) + 1
        assert n == rec["n"] and r == rec["r"] and list(vecs[-1]) == rec["vn"]
        D = int(rec["D"])
        assert D == 131072 and (D & (D - 1)) == 0, "Expected exact dyadic denominator D = 2^17"
        xi_int = rec["xi_int"]
        assert len(xi_int) == n - 1 and all(x > 0 for x in xi_int) and sum(xi_int) == D

        W_int = [0]
        for x in xi_int:
            W_int.append(W_int[-1] + x)
        w_mp = [mp.mpf(wk) / mp.mpf(D) for wk in W_int]
        w_iv = [iv.mpf(wk) / iv.mpf(D) for wk in W_int]
        # Verify exact zero-width dyadic nodes
        for wk_iv in w_iv:
            assert mp.mpf(wk_iv.b) == mp.mpf(wk_iv.a), "Non-exact dyadic node!"

        # Parse exact midpoint u0 from certificate string and polish 2 steps to 50 digits if needed,
        # OR use the stored u0 directly! Let's use the stored u0 directly (zero hidden solver)!
        u0_mp = [mp.mpf(s) for s in rec["u0_str"]]
        assert len(u0_mp) == n - 1

        # Compute approximate inverse Y at midpoint u0 in mpmath.mp
        _, J0_mp, Hr_mp, Hr1_mp = eval_G_and_J_mp(w_mp, u0_mp, r, vt_num)
        Y_mp = J0_mp ** (-1)

        # Independent Check 5: direct Hankel matrix determinants vs Heine sum at u0
        a0_mp = [mp.mpf(1)] + [mp.exp(u) for u in u0_mp]
        for j in range(n):
            aj = [(-a0_mp[k] if k < j else a0_mp[k]) for k in range(n)]
            dm_r = hankel_matrix_det_mp(w_mp, aj, r)
            dm_r1 = hankel_matrix_det_mp(w_mp, aj, r + 1)
            rel_r = abs(dm_r - Hr_mp[j]) / max(abs(Hr_mp[0]), mp.mpf("1e-50"))
            rel_r1 = abs(dm_r1 - Hr1_mp[j]) / max(abs(Hr1_mp[0]), mp.mpf("1e-50"))
            max_mat_rel_err = max(max_mat_rel_err, rel_r, rel_r1)
            assert rel_r < mp.mpf("1e-40") and rel_r1 < mp.mpf("1e-40"), f"Matrix cross-check mismatch!"

        # Outward-rounded Krawczyk test on box u_box = u0 + [-delta, delta]^{n-1}
        u0_iv = [iv.mpf([x, x]) for x in u0_mp]
        Y_iv = [[iv.mpf([Y_mp[i, j], Y_mp[i, j]]) for j in range(n - 1)] for i in range(n - 1)]
        G0_iv, _, _, _ = eval_G_and_J_iv(w_iv, u0_iv, r, vt_num)

        YG0 = []
        for i in range(n - 1):
            s_iv = iv.mpf(0)
            for j in range(n - 1):
                s_iv = s_iv + Y_iv[i][j] * G0_iv[j]
            YG0.append(s_iv)

        u_box = [iv.mpf([x - delta, x + delta]) for x in u0_mp]
        _, Jbox_iv, Hr_box, Hr1_box = eval_G_and_J_iv(w_iv, u_box, r, vt_num)

        d_iv = iv.mpf([-delta, delta])
        M_norm = mp.mpf(0)
        for i in range(n - 1):
            row_norm = mp.mpf(0)
            term = -YG0[i]
            for j in range(n - 1):
                val = iv.mpf(0)
                for l in range(n - 1):
                    val = val + Y_iv[i][l] * Jbox_iv[l][j]
                mij = (iv.mpf(1) - val) if i == j else (-val)
                row_norm += max(abs(mp.mpf(mij.a)), abs(mp.mpf(mij.b)))
                term = term + mij * d_iv
            M_norm = max(M_norm, row_norm)
            ta, tb = mp.mpf(term.a), mp.mpf(term.b)
            assert ta > -delta and tb < delta, f"Krawczyk inclusion failed for {kappa}!"
        assert M_norm < mp.mpf("1e-20"), f"Krawczyk norm too large: {M_norm}"
        max_M_norm = max(max_M_norm, M_norm)

        # Verify strict positivity of H_r(omega), H_{r+1}(omega), and all multipliers a_j
        assert mp.mpf(Hr_box[0].a) > 0 and mp.mpf(Hr1_box[0].a) > 0
        b_lo = []
        psi_iv = iv.mpf(0)
        for j in range(1, n):
            vx, vy = vt_num[j]
            X_iv = Hr_box[j] / Hr_box[0]
            Yj_iv = Hr1_box[j] / Hr1_box[0]
            mult = iv.mpf(5) * (X_iv * vx + Yj_iv * vy) / iv.mpf(vx * vx + vy * vy)
            assert mp.mpf(mult.a) > 0, f"Non-positive multiplier on rod {j} of {kappa}"
            b_iv = iv.log(mult)
            b_lo.append(mp.mpf(b_iv.a))
            psi_iv = psi_iv + (iv.mpf(xi_int[j - 1]) / iv.mpf(D)) * b_iv

        min_b_lo = min(b_lo)
        psi_lo = mp.mpf(psi_iv.a)
        psi_hi = mp.mpf(psi_iv.b)

        if min_b_lo > 0:
            sign = "POS"
            pos_canons.add(canon(kappa))
            bound_str = f"min_j b_j >= {float(min_b_lo):+.8f} > 0"
        elif psi_hi < 0:
            sign = "NEG"
            neg_canons.add(canon(kappa))
            bound_str = f"Psi(xi)   <= {float(psi_hi):+.8f} < 0"
        else:
            raise AssertionError(f"Neither POS nor NEG certified for {kappa}!")
        assert sign == rec["sign"]
        print(f"  n={n} r={r} {str(kappa):30s} [{sign}] M={float(M_norm):.1e}  {bound_str}")

    assert len(pos_canons) == 12 and len(neg_canons) == 26
    assert by_n[9].issubset(neg_canons), "All 23 chains of D_9 must be certified NEG!"
    print(f"  Summary: 38/38 certified (12 POS, 26 NEG including ALL 23 of D_9).")
    print(f"  Max Krawczyk contraction norm M_inf: {float(max_M_norm):.2e} (< 1e-20)")
    print(f"  Max independent matrix-det vs Heine-sum relative diff: {float(max_mat_rel_err):.2e} (< 1e-40)")
    print("  [Check 4 & Check 5 PASSED]\n")
    return pos_canons, neg_canons


# ---------------------------------------------------------------------------
# Check 6: Verify all 47 n=10 chains safely reduce to certified NEG chains in D_8 U D_9
# ---------------------------------------------------------------------------
def check_6_n10_reductions(
    by_n: dict[int, set[tuple[int, ...]]],
    rep: dict[tuple[int, ...], tuple[int, ...]],
    neg_canons: set[tuple[int, ...]],
) -> None:
    print("=== [Check 6] Exact rod-vector reduction of all 47 chains in D_10 into certified NEG(D_8 U D_9) ===")
    assert len(by_n[10]) == 47
    rule_counts: dict[str, int] = {}
    for c in sorted(by_n[10]):
        kk = rep[c]
        r_orig = degree_r(rod_vectors(kk))
        found = None
        for rule, pos, parent in safe_reductions(kk):
            assert is_in_D(parent), f"Safe reduction {rule} at {pos} of {kk} left D!"
            r_par = degree_r(rod_vectors(parent))
            if rule.startswith("R2(+1)"):
                assert r_par == r_orig, f"R2(+1) degree mismatch: {r_orig} -> {r_par}"
            else:
                assert r_par == r_orig - 1, f"{rule} degree mismatch: {r_orig} -> {r_par}"
            if canon(parent) in neg_canons:
                found = (rule, pos, parent, canon(parent))
                break
        assert found is not None, f"No certified NEG parent found for n=10 chain {kk}!"
        rule, pos, parent, pcanon = found
        rule_counts[rule] = rule_counts.get(rule, 0) + 1
    print(f"  All 47/47 canonical chains in D_10 reduce via verified safe rules into certified NEG(D_8 U D_9):")
    for rule, cnt in sorted(rule_counts.items()):
        print(f"    {rule:15s}: {cnt:2d} chains")
    print("  Combined with Check 2 (every kappa in D_n for n >= 11 reduces into D_{n-1} U D_{n-2})")
    print("  and Check 4 (all 23 chains of D_9 have mu < 0), strong induction proves mu(kappa) < 0")
    print("  for EVERY kappa in D_n for ALL n >= 9.")
    print("  [Check 6 PASSED]\n")


# ---------------------------------------------------------------------------
# Check 7: Independent verification of the analytic identities in proof.md
# ---------------------------------------------------------------------------
def check_7_analytic_identities() -> None:
    print("=== [Check 7] Independent verification of core analytic identities ===")
    mp.mp.dps = 60

    # (a) Particle-hole duality: c_omega * H_s(omega^v_(j)) == (-1)^j * H_{n-s}(omega_(j))
    w = [mp.mpf(0), mp.mpf("0.17"), mp.mpf("0.41"), mp.mpf("0.68"), mp.mpf("0.85"), mp.mpf(1)]
    a = [mp.mpf("1.0"), mp.mpf("1.7"), mp.mpf("0.6"), mp.mpf("2.3"), mp.mpf("0.9"), mp.mpf("1.4")]
    n = len(w)
    Dp = [mp.fprod(w[k] - w[l] for l in range(n) if l != k) for k in range(n)]
    a_dual = [mp.mpf(1) / (a[k] * Dp[k] ** 2) for k in range(n)]
    delta2 = mp.fprod((w[k] - w[l]) ** 2 for k in range(n) for l in range(k + 1, n))
    c_omega = mp.fprod(a) * delta2
    max_duality_err = mp.mpf(0)
    for s in range(n + 1):
        for j in range(n + 1):
            aj = [(-a[k] if k < j else a[k]) for k in range(n)]
            adj = [(-a_dual[k] if k < j else a_dual[k]) for k in range(n)]
            lhs = c_omega * hankel_matrix_det_mp(w, adj, s)
            rhs = ((-1) ** j) * hankel_matrix_det_mp(w, aj, n - s)
            err = abs(lhs - rhs) / max(abs(rhs), mp.mpf(1))
            max_duality_err = max(max_duality_err, err)
    assert max_duality_err < mp.mpf("1e-35")
    print(f"  (a) Particle-hole duality (all 0<=s,j<=6): max rel err = {float(max_duality_err):.2e}")

    # (b) Exact Single-Zero Insertion (R3) Christoffel cancellation constant S_*
    w_old = [mp.mpf(0), mp.mpf("0.3"), mp.mpf("0.6"), mp.mpf(1)]
    a_tilde = [mp.mpf(1), mp.mpf("1.7"), mp.mpf("0.9"), mp.mpf("1.3")]
    c_pt = mp.mpf("0.8")
    a_old0 = [a_tilde[k] / ((w_old[k] - c_pt) ** 2) for k in range(4)]
    r_old, a_idx = 1, 3
    sgn = [-1 if k < a_idx else 1 for k in range(4)]
    m1 = [sgn[k] * (w_old[k] - c_pt) * a_old0[k] for k in range(4)]
    m2 = [sgn[k] * (w_old[k] - c_pt) * a_tilde[k] for k in range(4)]
    assert all(x > 0 for x in m1) and all(x > 0 for x in m2)
    S_star = 2 * hankel_matrix_det_mp(w_old, m2, r_old) / hankel_matrix_det_mp(w_old, m1, r_old + 1)
    eps = mp.mpf("1e-10")
    w_new = [w_old[0], w_old[1], w_old[2], c_pt - eps, c_pt + eps, w_old[3]]
    a_new = [S_star * a_old0[0], S_star * a_old0[1], S_star * a_old0[2], 1 / eps, 1 / eps, S_star * a_old0[3]]
    H0r = hankel_matrix_det_mp(w_new, a_new, r_old + 1)
    H0r1 = hankel_matrix_det_mp(w_new, a_new, r_old + 2)
    aj_a = [(-a_new[k] if k < a_idx else a_new[k]) for k in range(6)]
    aj_a2 = [(-a_new[k] if k < a_idx + 2 else a_new[k]) for k in range(6)]
    Va = (hankel_matrix_det_mp(w_new, aj_a, r_old + 1) / H0r, hankel_matrix_det_mp(w_new, aj_a, r_old + 2) / H0r1)
    Va2 = (hankel_matrix_det_mp(w_new, aj_a2, r_old + 1) / H0r, hankel_matrix_det_mp(w_new, aj_a2, r_old + 2) / H0r1)
    cross_star = abs(Va[0] * Va2[1] - Va[1] * Va2[0])
    assert cross_star < mp.mpf("1e-25")  # O(eps^3) cancellation at S = S_*!
    print(f"  (b) Single-Zero Insertion (R3) Christoffel S_* at eps=1e-10: |det(V_a,V_{{a+2}})| = {float(cross_star):.2e}")

    # (c) Exact +-1-deletion insertion limit s_* = a'_{i-1}/(a'_{i-1} + a'_i)
    # Test splitting node 2 of w_old into w_old[1] and w_old[1] + eps
    s_val = mp.mpf("0.37")
    w_sp = [w_old[0], w_old[1], w_old[1] + eps, w_old[2], w_old[3]]
    a_sp = [a_tilde[0], s_val * a_tilde[1], (1 - s_val) * a_tilde[1], a_tilde[2], a_tilde[3]]
    # Exact limit of V_new[2] must equal (1 - s)*V_old[1] + s*V_old[2]
    H0_old_r = hankel_matrix_det_mp(w_old, a_tilde, 1)
    H0_old_r1 = hankel_matrix_det_mp(w_old, a_tilde, 2)
    V_old_1 = (
        hankel_matrix_det_mp(w_old, [-a_tilde[0], a_tilde[1], a_tilde[2], a_tilde[3]], 1) / H0_old_r,
        hankel_matrix_det_mp(w_old, [-a_tilde[0], a_tilde[1], a_tilde[2], a_tilde[3]], 2) / H0_old_r1,
    )
    V_old_2 = (
        hankel_matrix_det_mp(w_old, [-a_tilde[0], -a_tilde[1], a_tilde[2], a_tilde[3]], 1) / H0_old_r,
        hankel_matrix_det_mp(w_old, [-a_tilde[0], -a_tilde[1], a_tilde[2], a_tilde[3]], 2) / H0_old_r1,
    )
    H0_sp_r = hankel_matrix_det_mp(w_sp, a_sp, 1)
    H0_sp_r1 = hankel_matrix_det_mp(w_sp, a_sp, 2)
    a_sp_2 = [-a_sp[0], -a_sp[1], a_sp[2], a_sp[3], a_sp[4]]
    V_sp_2 = (
        hankel_matrix_det_mp(w_sp, a_sp_2, 1) / H0_sp_r,
        hankel_matrix_det_mp(w_sp, a_sp_2, 2) / H0_sp_r1,
    )
    pred = ((1 - s_val) * V_old_1[0] + s_val * V_old_2[0], (1 - s_val) * V_old_1[1] + s_val * V_old_2[1])
    split_err = max(abs(V_sp_2[0] - pred[0]), abs(V_sp_2[1] - pred[1]))
    assert split_err < mp.mpf("1e-9")
    print(f"  (c) +-1-Deletion node-splitting affinity at eps=1e-10: err = {float(split_err):.2e}")

    # (d) Exact ALE homogeneous first law tr(Z S) = 0 and Hessian identity
    # Verify on certified chain (1, -1, 1, 0, 1) (n=6, r=2) starting from its certified midpoint!
    certs = json.loads(CERT_PATH.read_text(encoding="utf-8"))
    rec6 = next(c for c in certs if tuple(c["kappa"]) == (1, -1, 1, 0, 1))
    kappa = (1, -1, 1, 0, 1)
    _, r_h, _, vt_num = target_vt_num(kappa)
    n_h = 6
    W_int = [0]
    for x in rec6["xi_int"]:
        W_int.append(W_int[-1] + x)
    w0 = [mp.mpf(wk) / mp.mpf(rec6["D"]) for wk in W_int]
    u_seed = [mp.mpf(s) for s in rec6["u0_str"]]
    dw = [mp.mpf(x) for x in ["0", "0.1", "-0.05", "0.2", "-0.15", "0.08"]]

    def solve_dm(w_cur, u_init):
        u_cur = list(u_init)
        for _ in range(25):
            G, J, Hr, Hr1 = eval_G_and_J_mp(w_cur, u_cur, r_h, vt_num)
            if max(abs(G[i]) for i in range(n_h - 1)) < mp.mpf("1e-50"):
                break
            du = mp.lu_solve(J, G)
            for i in range(n_h - 1):
                u_cur[i] -= du[i]
        a_cur = [mp.mpf(1)] + [mp.exp(u) for u in u_cur]
        W = mp.matrix(n_h, r_h)
        for k in range(n_h):
            sq = mp.sqrt(a_cur[k])
            for l in range(r_h):
                W[k, l] = sq * (w_cur[k] ** l)
        Pr = W * ((W.T * W) ** (-1)) * W.T
        Tm = mp.eye(n_h) - 2 * Pr
        b_vec = []
        for j in range(1, n_h):
            vx, vy = vt_num[j]
            X = Hr[j] / Hr[0]
            Y = Hr1[j] / Hr1[0]
            mult = 5 * (X * vx + Y * vy) / (vx * vx + vy * vy)
            b_vec.append(mp.log(mult))
        return u_cur, Tm, b_vec

    u0, Tm0, b0 = solve_dm(w0, u_seed)
    h_step = mp.mpf("1e-15")
    _, Tmp, bp = solve_dm([w0[i] + h_step * dw[i] for i in range(n_h)], u0)
    _, Tmm, bm = solve_dm([w0[i] - h_step * dw[i] for i in range(n_h)], u0)
    dTm = (Tmp - Tmm) / (2 * h_step)
    db = [(bp[j] - bm[j]) / (2 * h_step) for j in range(n_h - 1)]

    # Solve dTm = K Tm + Tm K^T for lower triangular K
    idx = [(i, j) for i in range(n_h) for j in range(i + 1)]
    A_lin = mp.matrix(len(idx), len(idx))
    rhs_lin = mp.matrix(len(idx), 1)
    row_i = 0
    for i in range(n_h):
        for j in range(i, n_h):
            for col_m, (r1, c1) in enumerate(idx):
                if r1 == i:
                    A_lin[row_i, col_m] += Tm0[c1, j]
                if r1 == j:
                    A_lin[row_i, col_m] += Tm0[i, c1]
            rhs_lin[row_i] = dTm[i, j]
            row_i += 1
    K_vec = mp.lu_solve(A_lin, rhs_lin)
    K = mp.zeros(n_h, n_h)
    for col_m, (r1, c1) in enumerate(idx):
        K[r1, c1] = K_vec[col_m]
    S_mat = K + K.T
    tr_ZS = sum(w0[i] * S_mat[i, i] for i in range(n_h))
    dxi = [dw[j + 1] - dw[j] for j in range(n_h - 1)]
    dxi_db = sum(dxi[j] * db[j] for j in range(n_h - 1))
    sos = sum((w0[i] - w0[j]) * (K[i, j] ** 2) for i in range(n_h) for j in range(i))
    assert abs(tr_ZS) < mp.mpf("1e-15")
    assert abs(dxi_db - sos) < mp.mpf("1e-14")
    print(f"  (d) ALE first law |tr(Z S)| = {float(abs(tr_ZS)):.2e}; Hessian |dxi.db - SOS| = {float(abs(dxi_db - sos)):.2e}")
    print("  [Check 7 PASSED]\n")


def main() -> int:
    t0 = time.time()
    print("=" * 78)
    print("PC-014487 Verification Suite: Nonexistence of Smooth Toric ALE Instantons")
    print("with End L(5,2)")
    print("=" * 78 + "\n")

    all_vns = check_1_ends_and_diamonds()
    check_2_acyclicity(all_vns)
    by_n, rep = check_3_enumerate_up_to_10(all_vns)
    pos_canons, neg_canons = check_4_and_5_certificates(by_n)
    check_6_n10_reductions(by_n, rep, neg_canons)
    check_7_analytic_identities()

    elapsed = time.time() - t0
    print("=" * 78)
    print(f"ALL 7 VERIFICATION CHECKS PASSED ({elapsed:.2f}s).")
    print("CONCLUSION: No smooth toric Ricci-flat ALE instanton has end L(5,2).")
    print("Equivalently, every toric ALE instanton with |Gamma| = 5 is a 5-center")
    print("collinear multi-Eguchi-Hanson metric.")
    print("=" * 78)
    return 0


if __name__ == "__main__":
    sys.exit(main())
