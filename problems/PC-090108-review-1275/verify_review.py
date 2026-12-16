#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Independent from-scratch audit and verification for Physics Commons #1275 (PC-90108).

Self-contained exact-rational (fractions.Fraction) and exact-integer verifier for:
  Xinglang Zhang & Zhiqing Cui, Physics Commons #1275
  "[PC-90108] Solution: A real qubit needs four classical messages, even with unlimited shared randomness"
  Pinned commit: https://github.com/DelicateNorman/pc-90108/tree/6e0ec83cd593c0168b4da587dd38d7da1676dddf

This script does NOT import or reuse any code from #1275. It independently:
  1. Constructs all 32 real-qubit density matrices and 48 real POVMs (16 binary projective,
     32 three-outcome rank-1) in exact rational arithmetic and checks symmetry, trace,
     Sylvester/trace+det PSD, and POVM completeness.
  2. Rebuilds the witness tensor W[x, y, b] verbatim from Eq. (1) of proof.md, computes
     all 4,096 exact Born probabilities Tr(rho_x E_{b|y}), and verifies the exact rational
     quantum score 1832846136/30525625 > 60 (plus the regular 32-gon radical bound).
  3. Certifies the exact classical trit maximum 60 via THREE independent methods directly on
     the raw weight tensor:
       (a) Raw-tensor structural identities (ternary monotonicity + antipodal pair -4 drop);
       (b) Completely UNPRUNED exhaustive enumeration of all 2^|P(d_B)| subsets (2,064,384
           subsets across all 1,376 decoders with positive sum > 20; zero pruning);
       (c) Independent bottom-up inclusion branch-and-bound (opposite traversal order);
       (d) Optional unrestricted MILP (scipy/HiGHS, if installed) over ALL 2^32 subsets
           with zero antipode-free constraint and zero deletion reduction.
  4. Performs sharpness, minimality, and robustness checks:
       - Exact attainment for 3-message (60) and 4-message (80) classical protocols;
       - Exact critical visibility and joint preparation/measurement noise region;
       - Exact indispensability of every single one of the 32 ternary measurements T_r and
         sharpness of ternary penalty beta = 2 on the FULL 3-message partition game;
       - Explicit perfect-cell 3-message strategies scoring 65 (beta=1) and 76 (beta=0);
       - Exact minimal binary diagonal penalty alpha_min = 8/3 (for beta=2, single-message <= 20).

Usage:
  python3 verify_review.py
  python3 verify_review.py --table path/to/table.csv   # optional cross-check against #1275 table.csv
  python3 verify_review.py --skip-milp                 # pure Python stdlib only (~5s)
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import math
import time
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

N = 32
OFFSETS = (-6, -5, 5, 6)
TRIPLE_SHIFTS = (0, 6, 18)
R_INT = 5525
SEEDS_OCTANT: Tuple[Tuple[int, int], ...] = (
    (5525, 0),
    (5427, 1036),
    (5100, 2125),
    (4557, 3124),
    (3952, 3861),
    (3124, 4557),
    (2125, 5100),
    (1036, 5427),
)

Mat2 = Tuple[Tuple[Q, Q], Tuple[Q, Q]]


def assert_true(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


# ---------------------------------------------------------------------------
# 1. Exact rational 2x2 matrix algebra & physical validity audit
# ---------------------------------------------------------------------------

def mat_add(A: Mat2, B: Mat2) -> Mat2:
    return (
        (A[0][0] + B[0][0], A[0][1] + B[0][1]),
        (A[1][0] + B[1][0], A[1][1] + B[1][1]),
    )


def mat_scale(c: Q, A: Mat2) -> Mat2:
    return (
        (c * A[0][0], c * A[0][1]),
        (c * A[1][0], c * A[1][1]),
    )


def mat_tr(A: Mat2) -> Q:
    return A[0][0] + A[1][1]


def mat_det(A: Mat2) -> Q:
    return A[0][0] * A[1][1] - A[0][1] * A[1][0]


def mat_mul_tr(A: Mat2, B: Mat2) -> Q:
    """Exact Tr(A @ B) for 2x2 Fraction matrices."""
    return (
        A[0][0] * B[0][0]
        + A[0][1] * B[1][0]
        + A[1][0] * B[0][1]
        + A[1][1] * B[1][1]
    )


def verify_real_symmetric_psd(M: Mat2, label: str, require_rank1: bool = False) -> None:
    assert_true(M[0][1] == M[1][0], f"{label}: not symmetric")
    tr = mat_tr(M)
    det = mat_det(M)
    assert_true(M[0][0] >= 0 and M[1][1] >= 0, f"{label}: negative diagonal entry")
    assert_true(tr >= 0, f"{label}: negative trace")
    assert_true(det >= 0, f"{label}: negative determinant (not PSD)")
    if require_rank1:
        assert_true(det == 0 and tr > 0, f"{label}: expected nonzero rank-1 PSD")


def projector_from_bloch(z: Q, x: Q) -> Mat2:
    half = Q(1, 2)
    return (
        (half * (1 + z), half * x),
        (half * x, half * (1 - z)),
    )


def build_and_audit_quantum_objects() -> Tuple[
    List[Tuple[int, int]],
    List[Mat2],
    List[Dict[int, Mat2]],
    int,
]:
    """Independently construct and audit all 32 states and 48 real POVMs."""
    pts: List[Tuple[int, int]] = list(SEEDS_OCTANT)
    for _ in range(3):
        pts.extend([(-b, a) for a, b in pts[-8:]])
    assert_true(len(pts) == N, "expected 32 Bloch vectors")

    R2 = R_INT * R_INT
    assert_true(R2 == 30525625, "R^2 mismatch")
    for i, (a, b) in enumerate(pts):
        assert_true(a * a + b * b == R2, f"state {i}: not unit norm")
    for i in range(16):
        assert_true(
            pts[i][0] == -pts[i + 16][0] and pts[i][1] == -pts[i + 16][1],
            f"pair {i}: not antipodal",
        )

    # 32 pure real-qubit states
    states: List[Mat2] = []
    for i, (a, b) in enumerate(pts):
        z, x = Q(a, R_INT), Q(b, R_INT)
        assert_true(z * z + x * x == 1, f"rational Bloch norm failed at {i}")
        rho = projector_from_bloch(z, x)
        verify_real_symmetric_psd(rho, f"rho[{i}]", require_rank1=True)
        assert_true(mat_tr(rho) == 1, f"rho[{i}]: trace != 1")
        states.append(rho)

    I2: Mat2 = ((Q(1), Q(0)), (Q(0), Q(1)))
    Z2: Mat2 = ((Q(0), Q(0)), (Q(0), Q(0)))

    # 16 binary projective measurements B_y (y = 0..15)
    povms: List[Dict[int, Mat2]] = []
    for y in range(16):
        E0 = states[y]
        E1 = states[y + 16]
        verify_real_symmetric_psd(E0, f"B[{y}][{y}]", require_rank1=True)
        verify_real_symmetric_psd(E1, f"B[{y}][{y+16}]", require_rank1=True)
        assert_true(mat_add(E0, E1) == I2, f"B[{y}]: effects do not sum to I")
        povms.append({y: E0, y + 16: E1})

    # 32 three-outcome rank-1 POVMs T_r (y = 16..47, r = y - 16)
    min_int_det = None
    for r in range(N):
        lbls = tuple((r + s) % N for s in TRIPLE_SHIFTS)
        i, j, k = lbls
        # 2D column determinants det(p_b, p_c)
        det_i = pts[j][0] * pts[k][1] - pts[j][1] * pts[k][0]
        det_j = pts[k][0] * pts[i][1] - pts[k][1] * pts[i][0]
        det_k = pts[i][0] * pts[j][1] - pts[i][1] * pts[j][0]
        dets = (det_i, det_j, det_k)
        for d in dets:
            assert_true(d > 0, f"T[{r}]: non-positive determinant {d}")
            if min_int_det is None or d < min_int_det:
                min_int_det = d
        # Verify vector closure identity sum_a w_a p_a = 0
        for coord in (0, 1):
            assert_true(
                det_i * pts[i][coord] + det_j * pts[j][coord] + det_k * pts[k][coord] == 0,
                f"T[{r}]: closure identity failed",
            )
        w_sum = det_i + det_j + det_k
        effects: Dict[int, Mat2] = {}
        total_mat = Z2
        for lbl, d in zip(lbls, dets):
            coeff = Q(2 * d, w_sum)
            E = mat_scale(coeff, states[(lbl + 16) % N])  # P(-v_lbl) = states[lbl + 16]
            verify_real_symmetric_psd(E, f"T[{r}][{lbl}]", require_rank1=True)
            assert_true(
                mat_mul_tr(states[lbl], E) == 0,
                f"T[{r}][{lbl}]: does not annihilate rho[{lbl}]",
            )
            effects[lbl] = E
            total_mat = mat_add(total_mat, E)
        assert_true(total_mat == I2, f"T[{r}]: effects do not sum to I")
        povms.append(effects)

    assert_true(min_int_det == 11006873, f"unexpected min_int_det: {min_int_det}")
    return pts, states, povms, min_int_det


# ---------------------------------------------------------------------------
# 2. Independent raw witness tensor (Eq. (1)) & exact Born score
# ---------------------------------------------------------------------------

def build_raw_witness_tensor() -> Tuple[
    List[List[Tuple[int, ...]]],
    List[List[List[int]]],
]:
    """Build outcome labels and raw integer weights W[x][y][idx] directly from Eq. (1)."""
    outcomes: List[Tuple[int, ...]] = []
    for y in range(16):
        outcomes.append((y, y + 16))
    for r in range(N):
        outcomes.append(tuple((r + s) % N for s in TRIPLE_SHIFTS))

    # W[x][y][b_idx] for x in 0..31, y in 0..47
    W: List[List[List[int]]] = [
        [[0] * len(outcomes[y]) for y in range(48)] for _ in range(N)
    ]

    # Term 1: sum_{x=0..31} sum_{a in D} E_{x, x+a}
    # where E_{x, j} = p(j | x, B_{j mod 16}) - p(j+16 | x, B_{j mod 16})
    for x in range(N):
        for a in OFFSETS:
            j = (x + a) % N
            y = j % 16
            if j == y:
                W[x][y][0] += 1
                W[x][y][1] -= 1
            else:
                W[x][y][1] += 1
                W[x][y][0] -= 1

    # Term 2: -4 sum_{x=0..31} p(x+16 | x, B_{x mod 16})
    for x in range(N):
        y = x % 16
        bad_lbl = (x + 16) % N
        bad_idx = outcomes[y].index(bad_lbl)
        W[x][y][bad_idx] -= 4

    # Term 3: -2 sum_{r=0..31} sum_{x in L_r} p(x | x, T_r)
    for r in range(N):
        y = 16 + r
        for b_idx, lbl in enumerate(outcomes[y]):
            W[lbl][y][b_idx] -= 2

    return outcomes, W


def audit_born_table_and_score(
    states: Sequence[Mat2],
    povms: Sequence[Dict[int, Mat2]],
    outcomes: Sequence[Tuple[int, ...]],
    W: Sequence[Sequence[Sequence[int]]],
    table_csv_path: Path | None = None,
) -> Tuple[Q, Dict[Tuple[int, int, int], Tuple[int, Q]]]:
    """Compute all 4,096 exact Born probabilities and exact quantum score."""
    total_score = Q(0)
    entries: Dict[Tuple[int, int, int], Tuple[int, Q]] = {}
    forbidden_zeros = 0
    row_count = 0

    for x in range(N):
        rho = states[x]
        for y in range(48):
            prob_sum = Q(0)
            for b_idx, lbl in enumerate(outcomes[y]):
                E = povms[y][lbl]
                p = mat_mul_tr(rho, E)
                w = W[x][y][b_idx]
                assert_true(0 <= p <= 1, f"prob out of [0,1] at ({x},{y},{lbl}): {p}")
                if w in (-4, -2):
                    assert_true(p == 0, f"penalized cell nonzero at ({x},{y},{lbl}): {p}")
                    forbidden_zeros += 1
                prob_sum += p
                total_score += w * p
                entries[(x, y, lbl)] = (w, p)
                row_count += 1
            assert_true(prob_sum == 1, f"distribution unnormalized at ({x},{y}): {prob_sum}")

    assert_true(row_count == 4096, f"expected 4096 entries, got {row_count}")
    assert_true(forbidden_zeros == 128, f"expected 128 forbidden zeros, got {forbidden_zeros}")
    expected_score = Q(1832846136, 30525625)
    assert_true(math.gcd(1832846136, 30525625) == 1, "fraction not reduced")
    assert_true(total_score == expected_score, f"score mismatch: {total_score} != {expected_score}")
    assert_true(total_score > 60, "quantum score does not beat 60")

    if table_csv_path is not None:
        raw_bytes = table_csv_path.read_bytes()
        sha = hashlib.sha256(raw_bytes).hexdigest()
        seen = 0
        with table_csv_path.open("r", newline="") as f:
            reader = csv.reader(f)
            header = next(reader)
            assert_true(
                header == ["x", "y", "b", "weight", "probability"],
                f"unexpected CSV header: {header}",
            )
            for row in reader:
                x_i, y_i, b_i, w_i = int(row[0]), int(row[1]), int(row[2]), int(row[3])
                p_q = Q(row[4])
                key = (x_i, y_i, b_i)
                assert_true(key in entries, f"unexpected key in CSV: {key}")
                assert_true(entries[key] == (w_i, p_q), f"CSV mismatch at {key}")
                seen += 1
        assert_true(seen == 4096, f"CSV row count {seen} != 4096")
        print(f"  table.csv cross-check: EXACT match on all 4,096 rows (sha256={sha})")

    return total_score, entries


def verify_regular_32gon_radical_bound() -> Tuple[Q, Q, Q]:
    """Verify #1275 Section 4 radical lower bound on 64*(cos(5pi/16) + cos(3pi/8)) in exact Q."""
    s2_lo, s2_hi = Q(1414213, 10**6), Q(1414214, 10**6)
    assert_true(0 < s2_lo < s2_hi and s2_lo * s2_lo < 2 < s2_hi * s2_hi, "sqrt(2) bracket failed")

    # cos(3pi/8) = sqrt(2 - sqrt(2)) / 2
    c38_lo, c38_hi = Q(38268, 10**5), Q(38269, 10**5)
    assert_true(
        0 < c38_lo < c38_hi and 4 * c38_lo * c38_lo < 2 - s2_hi and 4 * c38_hi * c38_hi > 2 - s2_lo,
        "cos(3pi/8) bracket failed",
    )

    # cos(5pi/16) = sqrt((1 + cos(5pi/8))/2) = sqrt((1 - cos(3pi/8))/2)
    c516_lo, c516_hi = Q(55556, 10**5), Q(55558, 10**5)
    assert_true(
        0 < c516_lo < c516_hi and 2 * c516_lo * c516_lo < 1 - c38_hi and 2 * c516_hi * c516_hi > 1 - c38_lo,
        "cos(5pi/16) bracket failed",
    )

    lo = 64 * (c38_lo + c516_lo)
    hi = 64 * (c38_hi + c516_hi)
    assert_true(lo - 60 == Q(148, 3125), f"expected gap 148/3125, got {lo - 60}")
    return lo, hi, lo - 60


# ---------------------------------------------------------------------------
# 3. Independent exact classical trit bound certification
# ---------------------------------------------------------------------------

def eval_raw_ternary(S_mask: int, outcomes: Sequence[Tuple[int, ...]], W: Sequence[Sequence[Sequence[int]]]) -> int:
    """Directly compute sum_{y=16..47} max_b sum_{x in S} W[x][y][b] from raw tensor."""
    total = 0
    for y in range(16, 48):
        best_b = None
        for b_idx, lbl in enumerate(outcomes[y]):
            # Sum over all x in S (here only x == lbl can be nonzero, checked explicitly)
            val = W[lbl][y][b_idx] if ((S_mask >> lbl) & 1) else 0
            if best_b is None or val > best_b:
                best_b = val
        total += best_b
    return total


def eval_raw_single_class(
    S_mask: int,
    outcomes: Sequence[Tuple[int, ...]],
    W: Sequence[Sequence[Sequence[int]]],
) -> int:
    """Directly compute Phi(S) = sum_{y=0..47} max_b sum_{x in S} W[x][y][b] from raw tensor."""
    total = 0
    xs = [x for x in range(N) if (S_mask >> x) & 1]
    for y in range(48):
        m = len(outcomes[y])
        best_b = None
        for b_idx in range(m):
            s = sum(W[x][y][b_idx] for x in xs)
            if best_b is None or s > best_b:
                best_b = s
        total += best_b
    return total


def certify_classical_bound_independent(
    outcomes: Sequence[Tuple[int, ...]],
    W: Sequence[Sequence[Sequence[int]]],
    run_milp: bool = True,
) -> Dict[str, object]:
    """Certify max_{S subset Z/32} Phi(S) = 20 by multiple independent exact algorithms."""
    # --- 3A. Programmatic raw-tensor structural checks ---
    # (i) Verify every ternary entry is <= 0 and only diagonal x==lbl is nonzero
    for y in range(16, 48):
        for x in range(N):
            for b_idx, lbl in enumerate(outcomes[y]):
                w = W[x][y][b_idx]
                assert_true(w <= 0, f"positive ternary weight at ({x},{y},{b_idx})")
                if x != lbl:
                    assert_true(w == 0, f"off-diagonal ternary weight at ({x},{y},{b_idx})")

    # Precompute bitmasks for the 32 ternary questions directly from raw W
    triple_masks: List[int] = []
    for y in range(16, 48):
        m = 0
        for b_idx, lbl in enumerate(outcomes[y]):
            assert_true(W[lbl][y][b_idx] == -2, "expected -2 ternary penalty")
            m |= 1 << lbl
        triple_masks.append(m)

    # --- 3B. Certifier 1: Completely UNPRUNED 2^|P(d_B)| raw-tensor enumeration ---
    t0 = time.perf_counter()
    decoders_gt_20 = 0
    max_pos_len = 0
    total_subsets_unpruned = 0
    max_val_unpruned = -10**9
    joint_hist: Counter[Tuple[int, int]] = Counter()
    u_counts: Counter[int] = Counter()
    u_min_n: Dict[int, int] = {}
    unique_triple_hits: Counter[int] = Counter()

    # Track per-decoder raw positive sets for Certifier 2 as well
    high_decoders: List[Tuple[int, List[int], List[int]]] = []

    for mask in range(1 << 16):
        # Compute raw binary payoff c[x] = sum_{y=0..15} W[x][y][d_B(y)]
        c = [0] * N
        for x in range(N):
            s = 0
            for y in range(16):
                s += W[x][y][(mask >> y) & 1]
            c[x] = s

        # Structural check (ii): exact antipodal-pair sum identity c[i] + c[i+16] == -4
        for i in range(16):
            assert_true(
                c[i] + c[i + 16] == -4,
                f"antipodal sum identity failed at mask={mask}, i={i}: {c[i]}+{c[i+16]}",
            )
            # Also confirm: whichever of i, i+16 is penalized on B_i has c <= 0
            out_i = (mask >> i) & 1
            if out_i == 1:
                assert_true(c[i] <= 0, f"penalized site {i} has positive payoff {c[i]}")
            else:
                assert_true(c[i + 16] <= 0, f"penalized site {i+16} has positive payoff {c[i+16]}")

        pos = [x for x in range(N) if c[x] > 0]
        pos_sum = sum(c[x] for x in pos)
        if pos_sum <= 20:
            if pos_sum > max_val_unpruned:
                max_val_unpruned = pos_sum
            continue

        decoders_gt_20 += 1
        k = len(pos)
        if k > max_pos_len:
            max_pos_len = k
        high_decoders.append((mask, pos, [c[x] for x in pos]))
        total_subsets_unpruned += 1 << k

        # UNPRUNED exhaustive loop over ALL 2^k subsets via Gray-code/bitmask DP
        # Compute u[sub] and S_mask[sub] for every sub in 0 .. (1<<k)-1
        u_arr = [0] * (1 << k)
        m_arr = [0] * (1 << k)
        for bit_idx in range(k):
            step = 1 << bit_idx
            x_val = pos[bit_idx]
            cx = c[x_val]
            x_bit = 1 << x_val
            for prev in range(step):
                u_arr[prev | step] = u_arr[prev] + cx
                m_arr[prev | step] = m_arr[prev] | x_bit

        for sub in range(1 << k):
            u = u_arr[sub]
            if u <= 20:
                if u > max_val_unpruned:
                    max_val_unpruned = u
                continue
            S_mask = m_arr[sub]
            # Evaluate ternary penalty directly (and cross-check bitmask count == raw eval)
            bad_list = [r for r, tm in enumerate(triple_masks) if (S_mask & tm) == tm]
            n_bad = len(bad_list)
            val = u - 2 * n_bad
            assert_true(val <= 20, f"BOUND VIOLATED: mask={mask}, S={S_mask}, u={u}, n={n_bad}")
            if val > max_val_unpruned:
                max_val_unpruned = val
            joint_hist[(u, n_bad)] += 1
            u_counts[u] += 1
            u_min_n[u] = min(u_min_n.get(u, N), n_bad)
            if u == 22 and n_bad == 1:
                unique_triple_hits[bad_list[0]] += 1

    t_unpruned = time.perf_counter() - t0
    assert_true(max_val_unpruned == 20, f"expected max 20, got {max_val_unpruned}")
    assert_true(
        [(u, u_counts[u], u_min_n[u]) for u in sorted(u_counts)]
        == [(22, 27904, 1), (24, 7648, 2), (26, 1408, 4), (28, 128, 6)],
        "above-threshold summary mismatch with #1275",
    )
    assert_true(
        len(unique_triple_hits) == 32 and set(unique_triple_hits.values()) == {89},
        "expected exactly 89 critical (u=22, n=1) pairs per ternary test T_r",
    )

    # --- 3C. Certifier 2: Independent Bottom-Up Inclusion Branch-and-Bound ---
    t1 = time.perf_counter()
    bnb_nodes = 0
    bnb_max = 0
    for mask, pos, weights in high_decoders:
        # Sort elements in descending order of c[x] (opposite of #1275's top-down index-order deletion)
        order = sorted(zip(weights, pos), reverse=True)
        k = len(order)
        suf = [0] * (k + 1)
        for i in range(k - 1, -1, -1):
            suf[i] = suf[i + 1] + order[i][0]

        def dfs_include(idx: int, S_mask: int, cur_u: int) -> None:
            nonlocal bnb_nodes, bnb_max
            bnb_nodes += 1
            # Definite penalty of already-included elements (monotone non-decreasing under inclusion)
            cur_bad = sum(1 for tm in triple_masks if (S_mask & tm) == tm)
            # Optimistic upper bound: credit ALL remaining undecided positive elements, charge ONLY fixed penalty
            ub = cur_u + suf[idx] - 2 * cur_bad
            if ub <= 20:
                return
            if idx == k:
                # Exact leaf evaluation via raw tensor
                tau = eval_raw_ternary(S_mask, outcomes, W)
                exact_val = cur_u + tau
                assert_true(exact_val == cur_u - 2 * cur_bad, "raw ternary vs bitmask mismatch")
                assert_true(exact_val <= 20, f"BnB leaf exceeded 20: {exact_val}")
                if exact_val > bnb_max:
                    bnb_max = exact_val
                return
            w_i, x_i = order[idx]
            dfs_include(idx + 1, S_mask | (1 << x_i), cur_u + w_i)
            dfs_include(idx + 1, S_mask, cur_u)

        dfs_include(0, 0, 0)
    t_bnb = time.perf_counter() - t1

    # --- 3D. Certifier 3: Unrestricted MILP over ALL 2^32 subsets (no antipode-free constraint) ---
    milp_result = None
    if run_milp:
        try:
            import numpy as np
            from scipy.optimize import Bounds, LinearConstraint, milp

            t2 = time.perf_counter()
            n_vars = 32 + 16 + 32 + 16  # s(32), d(16), t(32), v(16)
            c_obj = np.zeros(n_vars)
            c_obj[80:96] = -1.0  # maximize sum v_y - 2 sum t_r
            c_obj[48:80] = 2.0
            integrality = np.zeros(n_vars)
            integrality[:80] = 1
            lb = np.full(n_vars, -np.inf)
            ub = np.full(n_vars, np.inf)
            lb[:80] = 0.0
            ub[:80] = 1.0

            M_big = 100.0
            rows_m, lhs_m, rhs_m = [], [], []
            for y in range(16):
                r0 = np.zeros(n_vars)
                r0[80 + y] = 1.0
                r0[32 + y] = -M_big
                for x in range(N):
                    r0[x] = -W[x][y][0]
                rows_m.append(r0)
                lhs_m.append(-np.inf)
                rhs_m.append(0.0)

                r1 = np.zeros(n_vars)
                r1[80 + y] = 1.0
                r1[32 + y] = M_big
                for x in range(N):
                    r1[x] = -W[x][y][1]
                rows_m.append(r1)
                lhs_m.append(-np.inf)
                rhs_m.append(M_big)

            for r in range(N):
                rr = np.zeros(n_vars)
                for lbl in outcomes[16 + r]:
                    rr[lbl] = 1.0
                rr[48 + r] = -1.0
                rows_m.append(rr)
                lhs_m.append(-np.inf)
                rhs_m.append(2.0)

            A_mat = np.array(rows_m)
            res = milp(
                c=c_obj,
                integrality=integrality,
                bounds=Bounds(lb, ub),
                constraints=LinearConstraint(A_mat, lhs_m, rhs_m),
            )
            assert_true(res.status == 0, f"unrestricted MILP failed: {res.message}")
            opt_unres = round(-float(res.fun))
            assert_true(
                abs(-float(res.fun) - 20.0) < 1e-9 and opt_unres == 20,
                f"unrestricted MILP opt mismatch: {-res.fun}",
            )

            # Also solve with forced antipodal pair {0, 16} in S -> must equal 16 = 20 - 4
            r_anti = np.zeros(n_vars)
            r_anti[0] = 1.0
            r_anti[16] = 1.0
            res_anti = milp(
                c=c_obj,
                integrality=integrality,
                bounds=Bounds(lb, ub),
                constraints=LinearConstraint(
                    np.vstack([A_mat, r_anti]), lhs_m + [2.0], rhs_m + [2.0]
                ),
            )
            assert_true(res_anti.status == 0, f"forced-antipode MILP failed: {res_anti.message}")
            opt_anti = round(-float(res_anti.fun))
            assert_true(
                abs(-float(res_anti.fun) - 16.0) < 1e-9 and opt_anti == 16,
                f"forced-antipode MILP opt mismatch: {-res_anti.fun}",
            )
            t_milp = time.perf_counter() - t2
            milp_result = dict(
                unrestricted_opt=opt_unres,
                forced_antipode_opt=opt_anti,
                elapsed_s=t_milp,
            )
        except ImportError:
            milp_result = dict(skipped="scipy/numpy not installed")

    return dict(
        decoders_gt_20=decoders_gt_20,
        max_pos_len=max_pos_len,
        total_subsets_unpruned=total_subsets_unpruned,
        unpruned_max=max_val_unpruned,
        unpruned_s=t_unpruned,
        above_20_summary=[(u, u_counts[u], u_min_n[u]) for u in sorted(u_counts)],
        joint_hist=sorted(joint_hist.items()),
        bnb_nodes=bnb_nodes,
        bnb_s=t_bnb,
        milp=milp_result,
    )


# ---------------------------------------------------------------------------
# 4. Exact attainment, minimality, penalty sharpness, and noise robustness
# ---------------------------------------------------------------------------

def partition_mask(elems: Sequence[int]) -> int:
    m = 0
    for x in elems:
        m |= 1 << x
    return m


def verify_partition(blocks: Sequence[Sequence[int]]) -> None:
    flat = [x for blk in blocks for x in blk]
    assert_true(len(flat) == N and set(flat) == set(range(N)), "not a partition of Z/32")


def cyclic_changes(blocks: Sequence[Sequence[int]]) -> int:
    owner = {}
    for m, blk in enumerate(blocks):
        for x in blk:
            owner[x] = m
    return sum(1 for x in range(N) if owner[x] != owner[(x + 1) % N])


def audit_attainment_and_minimality(
    outcomes: Sequence[Tuple[int, ...]],
    W: Sequence[Sequence[Sequence[int]]],
) -> Dict[str, object]:
    # 4A. #1275's 3-message attainment ([0..9], [10..20], [21..31])
    p_1275 = [list(range(0, 10)), list(range(10, 21)), list(range(21, 32))]
    verify_partition(p_1275)
    sc_1275 = [eval_raw_single_class(partition_mask(b), outcomes, W) for b in p_1275]
    assert_true(sc_1275 == [20, 20, 20] and sum(sc_1275) == 60, f"#1275 attainment failed: {sc_1275}")

    # 4B. 4-message exact attainment ([0..7], [8..15], [16..23], [24..31]) -> 80 = 4 * 20
    p_4msg = [list(range(8 * k, 8 * (k + 1))) for k in range(4)]
    verify_partition(p_4msg)
    sc_4msg = [eval_raw_single_class(partition_mask(b), outcomes, W) for b in p_4msg]
    assert_true(sc_4msg == [20, 20, 20, 20] and sum(sc_4msg) == 80, f"4-msg attainment failed: {sc_4msg}")

    # 4C. Explicit 11-change perfect-cell partition proving:
    #     - ALL 32 ternary tests T_r are individually indispensable for the 3-message separation;
    #     - beta >= 2 is sharp on the FULL 3-message partition game (not just single-message!).
    S0 = [0, 6, 11, 17, 18, 19, 24, 25, 26]
    S1 = [7, 8, 9, 10, 12, 13, 14, 15, 16, 20, 21, 22]
    S2 = [1, 2, 3, 4, 5, 23, 27, 28, 29, 30, 31]
    p_drop = [S0, S1, S2]
    verify_partition(p_drop)
    sc_full_drop = [eval_raw_single_class(partition_mask(b), outcomes, W) for b in p_drop]
    assert_true(sc_full_drop == [20, 20, 20], f"11-change full score mismatch: {sc_full_drop}")

    # Check every single rotation r = 0..31: omitting T_r raises the 3-message score to 62!
    for r in range(N):
        rot_blocks = [[(x + r) % N for x in blk] for blk in p_drop]
        verify_partition(rot_blocks)
        tot_omit_r = 0
        for blk in rot_blocks:
            xs = blk
            for y in range(48):
                if y == 16 + r:
                    continue
                tot_omit_r += max(sum(W[x][y][b_idx] for x in xs) for b_idx in range(len(outcomes[y])))
        assert_true(tot_omit_r == 62, f"omitting T_{r} expected 62, got {tot_omit_r}")

    # 4D. Explicit full 3-class perfect-cell partitions at beta=1 (score 65) and beta=0 (score 76)
    def score_3class_beta(blocks: Sequence[Sequence[int]], beta: int) -> Tuple[int, List[int], int]:
        verify_partition(blocks)
        per_cls = []
        tot_triples = 0
        for blk in blocks:
            S_set = set(blk)
            # Verify antipode-free
            assert_true(all(not (i in S_set and (i + 16) in S_set) for i in range(16)), "not antipode-free")
            bin_sc = sum(
                max(sum(W[x][y][b_idx] for x in blk) for b_idx in range(2))
                for y in range(16)
            )
            triples = sum(1 for r in range(N) if set(outcomes[16 + r]).issubset(S_set))
            tot_triples += triples
            per_cls.append(bin_sc - beta * triples)
        return sum(per_cls), per_cls, tot_triples

    p_beta1 = [
        [0, 1, 6, 7, 12, 13, 18, 19, 20],
        [4, 5, 10, 11, 16, 17, 22, 23, 24, 25, 30, 31],
        [2, 3, 8, 9, 14, 15, 21, 26, 27, 28, 29],
    ]
    sc_b1, cls_b1, tr_b1 = score_3class_beta(p_beta1, beta=1)
    assert_true(sc_b1 == 65 and cls_b1 == [22, 22, 21], f"beta=1 partition mismatch: {sc_b1}, {cls_b1}")

    p_beta0 = [
        [0, 1, 6, 7, 12, 13, 18, 19, 26, 27],
        [2, 3, 8, 9, 14, 15, 20, 21, 28, 29],
        [4, 5, 10, 11, 16, 17, 22, 23, 24, 25, 30, 31],
    ]
    sc_b0, cls_b0, tr_b0 = score_3class_beta(p_beta0, beta=0)
    assert_true(sc_b0 == 76 and cls_b0 == [24, 24, 28], f"beta=0 partition mismatch: {sc_b0}, {cls_b0}")

    # 4E. Exact minimal binary diagonal penalty alpha_min (keeping beta=2 and single-message <= 20)
    triple_masks = [partition_mask(outcomes[16 + r]) for r in range(N)]
    alpha_min = Q(0)
    alpha_wit = None
    for mask in range(1 << 16):
        g = [1 if (mask >> j) & 1 else -1 for j in range(16)]
        g = g + [-v for v in g]
        h = [sum(g[(x + a) % N] for a in OFFSETS) for x in range(N)]
        A = [x for x in range(N) if g[x] == 1 and h[x] > 0]
        B = [x for x in range(N) if g[x] == -1 and h[x] == 4]
        if not B:
            continue
        if sum(h[x] for x in A) + 2 * len(B) <= 20:
            continue
        pts = A + B
        w2 = [h[x] if g[x] == 1 else 2 for x in pts]
        is_B = [1 if g[x] == -1 else 0 for x in pts]
        full_m = partition_mask(pts)

        def dfs_alpha(idx: int, S_m: int, cur_w2: int, cur_u4: int, cur_m: int) -> None:
            nonlocal alpha_min, alpha_wit
            if cur_w2 <= 20 or cur_m == 0:
                return
            bad = sum(1 for tm in triple_masks if (S_m & tm) == tm)
            req = Q(cur_u4 - 2 * bad - 20, cur_m)
            if req > alpha_min:
                alpha_min = req
                alpha_wit = ([x for x in range(N) if (S_m >> x) & 1], cur_u4, cur_m, bad)
            for j in range(idx, len(pts)):
                x = pts[j]
                dfs_alpha(j + 1, S_m ^ (1 << x), cur_w2 - w2[j], cur_u4 - h[x], cur_m - is_B[j])

        dfs_alpha(0, full_m, sum(w2), sum(h[x] for x in pts), len(B))

    assert_true(alpha_min == Q(8, 3), f"expected alpha_min = 8/3, got {alpha_min}")

    return dict(
        att_1275_scores=sc_1275,
        att_4msg_scores=sc_4msg,
        drop_any_Tr_score=62,
        drop_partition_changes=cyclic_changes(p_drop),
        beta1_score=sc_b1,
        beta1_cls=cls_b1,
        beta0_score=sc_b0,
        beta0_cls=cls_b0,
        beta0_changes=cyclic_changes(p_beta0),
        alpha_min=alpha_min,
        alpha_wit=alpha_wit,
    )


def audit_noise_robustness(
    povms: Sequence[Dict[int, Mat2]],
    outcomes: Sequence[Tuple[int, ...]],
    W: Sequence[Sequence[Sequence[int]]],
    W_rat: Q,
) -> Dict[str, object]:
    """Verify exact scores under preparation noise, unpadded & padded measurement noise, and exact v_crit."""
    I_half: Mat2 = ((Q(1, 2), Q(0)), (Q(0), Q(1, 2)))

    # 1. Maximally mixed state I/2 score (preparation white noise)
    score_I2 = Q(0)
    for x in range(N):
        for y in range(48):
            for b_idx, lbl in enumerate(outcomes[y]):
                score_I2 += W[x][y][b_idx] * mat_mul_tr(I_half, povms[y][lbl])
    assert_true(score_I2 == -128, f"I/2 score expected -128, got {score_I2}")

    # 2. Unpadded uniform POVM score (1/2 on B_y, 1/3 on T_r)
    score_unpad_meas = Q(0)
    for x in range(N):
        for y in range(48):
            m = len(outcomes[y])
            for b_idx in range(m):
                score_unpad_meas += Q(W[x][y][b_idx], m)
    assert_true(score_unpad_meas == -128, f"unpadded meas noise score expected -128, got {score_unpad_meas}")

    # 3. Padded common 3-symbol uniform POVM score (1/3 on all 3 outcomes, with dummy 3rd binary outcome = 2nd weight)
    score_pad_meas = Q(0)
    for x in range(N):
        for y in range(16):
            score_pad_meas += Q(W[x][y][0] + W[x][y][1] + W[x][y][1], 3)
        for y in range(16, 48):
            score_pad_meas += Q(sum(W[x][y]), 3)
    assert_true(score_pad_meas == -128, f"padded meas noise score expected -128, got {score_pad_meas}")

    # 4. Verify #1275's v = 4999/5000 margin
    v_1275 = Q(4999, 5000)
    margin_1275 = v_1275 * W_rat + (1 - v_1275) * score_I2 - 60
    assert_true(
        margin_1275 == Q(100381733, 19078515625),
        f"#1275 noisy margin mismatch: {margin_1275}",
    )

    # 5. Exact critical visibility v_crit where v*W_rat + (1-v)*(-128) == 60
    v_crit_rat = Q(60 - (-128)) / (W_rat - (-128))
    eta_crit_rat = 1 - v_crit_rat
    assert_true(v_crit_rat == Q(1434704375, 1435031534), f"unexpected v_crit_rat: {v_crit_rat}")
    assert_true(eta_crit_rat == Q(327159, 1435031534), f"unexpected eta_crit_rat: {eta_crit_rat}")
    assert_true(v_crit_rat * W_rat + eta_crit_rat * score_I2 == 60, "critical visibility check failed")

    # 6. Regular 32-gon critical visibility (float diagnostic)
    W_reg = 64.0 * (math.cos(5.0 * math.pi / 16.0) + math.cos(3.0 * math.pi / 8.0))
    v_crit_reg = 188.0 / (W_reg + 128.0)
    eta_crit_reg = 1.0 - v_crit_reg

    return dict(
        score_I2=score_I2,
        score_unpad_meas=score_unpad_meas,
        score_pad_meas=score_pad_meas,
        margin_1275=margin_1275,
        v_crit_rat=v_crit_rat,
        eta_crit_rat=eta_crit_rat,
        W_reg=W_reg,
        v_crit_reg=v_crit_reg,
        eta_crit_reg=eta_crit_reg,
    )


def main() -> None:
    parser = argparse.ArgumentParser(description="Independent exact verification of PC-90108 solution #1275")
    parser.add_argument("--table", type=Path, default=None, help="Optional path to #1275 table.csv for cross-check")
    parser.add_argument("--skip-milp", action="store_true", help="Skip optional scipy/HiGHS unrestricted MILP check")
    args = parser.parse_args()

    t_start = time.perf_counter()
    print("=== Physics Commons #1275 (PC-90108) Independent From-Scratch Verification ===")

    # 1. States & POVMs
    pts, states, povms, min_det = build_and_audit_quantum_objects()
    print(f"[1] Quantum objects audit: PASS")
    print(f"    32 pure real states (Tr=1, det=0, PSD) at R={R_INT} (R^2={R_INT**2})")
    print(f"    48 real POVMs (16 binary projective + 32 3-outcome rank-1, sum=I, PSD)")
    print(f"    Minimum integer triple determinant: {min_det} > 0")

    # 2. Witness tensor, Born table, exact score, and regular 32-gon radical bound
    outcomes, W = build_raw_witness_tensor()
    W_rat, _ = audit_born_table_and_score(states, povms, outcomes, W, args.table)
    reg_lo, reg_hi, reg_gap = verify_regular_32gon_radical_bound()
    print(f"[2] Exact Born probabilities & quantum score: PASS")
    print(f"    4,096 Born entries in 1,536 normalized distributions; 128 penalized cells == 0")
    print(f"    Rational quantum score: {W_rat} = 60 + {W_rat - 60} (~ {float(W_rat):.12f})")
    print(f"    Regular 32-gon certified bracket: ({reg_lo}, {reg_hi}), gap > {reg_gap}")

    # 3. Independent classical trit bound certification
    cls_info = certify_classical_bound_independent(outcomes, W, run_milp=not args.skip_milp)
    print(f"[3] Exact classical trit bound certification: PASS (max = 3 * 20 = 60)")
    print(f"    Raw-tensor antipodal identity c[i] + c[i+16] == -4 verified across all 65,536 decoders")
    print(f"    (implies any subset S with k antipodal pairs satisfies Phi(S) <= 20 - 4k)")
    print(
        f"    Certifier 1 (UNPRUNED 2^|P| raw-tensor enum): {cls_info['decoders_gt_20']} decoders > 20, "
        f"max |P|={cls_info['max_pos_len']}, {cls_info['total_subsets_unpruned']:,} subsets tested, "
        f"max={cls_info['unpruned_max']} ({cls_info['unpruned_s']:.2f}s)"
    )
    print(f"    Above-20 (u, count, min_n): {cls_info['above_20_summary']}")
    print(f"    Full (u, n) histogram: {cls_info['joint_hist']}")
    print(
        f"    Certifier 2 (bottom-up inclusion BnB): {cls_info['bnb_nodes']:,} nodes, "
        f"max<=20 certified ({cls_info['bnb_s']:.2f}s)"
    )
    milp_info = cls_info["milp"]
    if milp_info is None:
        print("    Certifier 3 (unrestricted 2^32-subset MILP): skipped (--skip-milp)")
    elif "skipped" in milp_info:
        print(f"    Certifier 3 (unrestricted 2^32-subset MILP): skipped ({milp_info['skipped']})")
    else:
        print(
            f"    Certifier 3 (unrestricted 2^32-subset HiGHS MILP, NO antipode constraint): "
            f"opt={milp_info['unrestricted_opt']}, forced antipodal pair {{0,16}} opt={milp_info['forced_antipode_opt']} "
            f"({milp_info['elapsed_s']:.2f}s)"
        )

    # 4. Attainment, minimality, penalty sharpness, noise robustness
    att_info = audit_attainment_and_minimality(outcomes, W)
    noise_info = audit_noise_robustness(povms, outcomes, W, W_rat)
    print(f"[4] Attainment, minimality & sharpness audit: PASS")
    print(f"    3-message attainment (#1275 partition): {att_info['att_1275_scores']} -> sum = 60")
    print(f"    4-message attainment (four 8-arcs):     {att_info['att_4msg_scores']} -> sum = 80 (exact 4-msg max)")
    print(
        f"    Ternary indispensability: omitting ANY single T_r (all 32 rotations checked) raises the full "
        f"3-message classical max to >= {att_info['drop_any_Tr_score']} > 60.048235 "
        f"(11-change perfect-cell partition)"
    )
    print(
        f"    Full 3-message ternary penalty sharpness: beta=2 is sharp (general partition scores 62-beta; "
        f"at beta=1 attains {att_info['beta1_score']}={att_info['beta1_cls']}; "
        f"at beta=0 binary-only attains {att_info['beta0_score']}={att_info['beta0_cls']} with "
        f"{att_info['beta0_changes']} changes, 0 diagonal errors)"
    )
    wit_S, wit_u4, wit_m4, wit_bad = att_info["alpha_wit"]
    print(
        f"    Exact minimal binary diagonal penalty (beta=2, single-msg <= 20): "
        f"alpha_min = {att_info['alpha_min']} (tight witness |S|={len(wit_S)}, u4={wit_u4}, m4={wit_m4}, n={wit_bad}, S={wit_S})"
    )
    print(f"[5] Exact noise robustness audit: PASS")
    print(
        f"    Uniform-noise scores: I/2 prep = {noise_info['score_I2']}, "
        f"unpadded meas = {noise_info['score_unpad_meas']}, "
        f"padded 3-out meas = {noise_info['score_pad_meas']}"
    )
    print(f"    #1275 check at v=4999/5000: W - 60 = {noise_info['margin_1275']} > 0")
    print(
        f"    Exact rational critical visibility: v_crit = {noise_info['v_crit_rat']} "
        f"(~ {float(noise_info['v_crit_rat']):.12f})"
    )
    print(
        f"    Exact rational noise tolerance: eta_crit = {noise_info['eta_crit_rat']} "
        f"(~ {float(noise_info['eta_crit_rat']):.10e}, 1/eta_crit ~ {float(1/noise_info['eta_crit_rat']):.2f})"
    )
    print(
        f"    Joint prep (s) + meas (t) noise region: (1-s)(1-t) > {noise_info['v_crit_rat']} "
        f"(exact for both unpadded and 3-outcome padded POVMs)"
    )
    print(
        f"    Regular 32-gon: W_reg = {noise_info['W_reg']:.12f}, "
        f"v_crit_reg = {noise_info['v_crit_reg']:.12f}, "
        f"eta_crit_reg = {noise_info['eta_crit_reg']:.10e} (1/eta ~ {1/noise_info['eta_crit_reg']:.2f})"
    )
    print(f"ALL CHECKS PASSED in {time.perf_counter() - t_start:.2f}s.")


if __name__ == "__main__":
    main()
