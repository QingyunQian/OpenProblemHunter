#!/usr/bin/env python3
"""Deterministic calibration and verification suite for QIQCOP op_c1fa4d3631c33896:
PPT entanglement cost of two-qubit Bell-diagonal states.

Pure Python 3 standard library implementation (zero external dependencies).

Checks performed:
  1. Exact 4x4 Bell-projector algebra, partial-transpose diagonalization in the Bell
     basis, Peres-Horodecki separability threshold (F <= 1/2), logarithmic negativity
     E_N(rho_p) = log2(max(1, 2F)), and Ishizaka's zero-binegativity identity
     |rho_p^Gamma|^Gamma >= 0 certifying E_{C,PPT}^{exact}(rho_p) = log2(max(1, 2F)).
  2. Explicit single-qubit Clifford twirling group generating all S_3 permutations of
     (B_X, B_Y, B_Z) while fixing B_I, verifying the universal LOCC monotonicity chain
       1 - h2(F) <= E_{C,PPT}(iota_2(F)) <= E_{C,PPT}(rho_p) <= E_{C,PPT}(rho_2(F))
                 <= E_{C,LOCC}(rho_p) = h2((1 + sqrt(1 - (2F - 1)^2)) / 2).
  3. Exact Rains / PPT relative-entropy lower bound 1 - h2(F) via primal separable
     comparator tau = (B_I + sigma)/2 and dual score G_* = 2F B_I + 2(1-F)(I - B_I),
     compared against Fang's LOCC cost and exact PPT cost across F in [0.5, 1.0].
  4. Parentin-Ganardi (arXiv:2612.27193v1, Dec 2026) broadcast-regularization LP
     (Lemma S5.1) and boundary-window identity (Lemma S5.2) in exact rational
     arithmetic (fractions.Fraction):
       - Verifies the d=2 twirl matrix T^{-1} directly against 4x4 partial transposes;
       - Verifies Lemma S5.2 for m = 1..5 inside and outside F <= 1/2 + 1/(2*(3^m - 1));
       - Certifies exact rational primal solutions (x, y) for:
           * m = 2,  F = 3/4:   E_kappa^(2)  = 0.500000 < log2(3/2) = 0.584963 (exact PPT)
           * m = 10, F = 9/10:  E_kappa^(10) <= 0.713467 < 0.721928 = E_{C,LOCC}(9/10)
           * m = 12, F = 17/20: E_kappa^(12) <= 0.578129 < 0.591857 = E_{C,LOCC}(17/20)
           * m = 18, F = 4/5:   E_kappa^(18) <= 0.455848 < 0.468996 = E_{C,LOCC}(4/5)
           * m = 18, F = 17/20: E_kappa^(18) <= 0.572935 < 0.591857 = E_{C,LOCC}(17/20)
           * m = 18, F = 9/10:  E_kappa^(18) <= 0.698277 < 0.721928 = E_{C,LOCC}(9/10)
         establishing strict separation E_{C,PPT}(iota_2(F)) < E_{C,LOCC}(iota_2(F))
         with zero floating-point tolerance.
  5. Positive/negative controls and --check-json candidate verification mode.
"""

import argparse
from fractions import Fraction
import json
import math
import sys
import time


# ---------------------------------------------------------------------------
# Basic complex 4x4 matrix utilities (pure Python 3 stdlib)
# ---------------------------------------------------------------------------

def mat_zeros(n):
    return [[0j for _ in range(n)] for _ in range(n)]


def mat_eye(n):
    M = mat_zeros(n)
    for i in range(n):
        M[i][i] = 1.0 + 0j
    return M


def mat_add(A, B):
    n = len(A)
    return [[A[i][j] + B[i][j] for j in range(n)] for i in range(n)]


def mat_sub(A, B):
    n = len(A)
    return [[A[i][j] - B[i][j] for j in range(n)] for i in range(n)]


def mat_scale(c, A):
    return [[c * x for x in row] for row in A]


def mat_mul(A, B):
    n = len(A)
    C = mat_zeros(n)
    for i in range(n):
        for k in range(n):
            aik = A[i][k]
            if aik == 0j:
                continue
            for j in range(n):
                C[i][j] += aik * B[k][j]
    return C


def mat_dag(A):
    n = len(A)
    return [[A[j][i].conjugate() for j in range(n)] for i in range(n)]


def mat_conj(A):
    return [[x.conjugate() for x in row] for row in A]


def mat_kron(A, B):
    na, nb = len(A), len(B)
    out = mat_zeros(na * nb)
    for ia in range(na):
        for ja in range(na):
            a = A[ia][ja]
            if a == 0j:
                continue
            for ib in range(nb):
                for jb in range(nb):
                    out[ia * nb + ib][ja * nb + jb] = a * B[ib][jb]
    return out


def mat_trace(A):
    return sum(A[i][i] for i in range(len(A)))


def mat_frob_norm(A):
    return math.sqrt(sum((x.real * x.real + x.imag * x.imag) for row in A for x in row))


def partial_transpose_bob_2x2(M):
    """Partial transpose on Bob's qubit for a 4x4 matrix in computational basis |ab>."""
    out = mat_zeros(4)
    for a in range(2):
        for b in range(2):
            for ap in range(2):
                for bp in range(2):
                    out[2 * a + bp][2 * ap + b] = M[2 * a + b][2 * ap + bp]
    return out


def outer_ket(v):
    n = len(v)
    return [[v[i] * v[j].conjugate() for j in range(n)] for i in range(n)]


# ---------------------------------------------------------------------------
# Scalar information-theoretic functions
# ---------------------------------------------------------------------------

def h2(x):
    if x <= 0.0 or x >= 1.0:
        return 0.0
    return -x * math.log2(x) - (1.0 - x) * math.log2(1.0 - x)


def rains_lower_bound(F):
    if F <= 0.5:
        return 0.0
    return 1.0 - h2(F)


def fang_locc_cost(F):
    if F <= 0.5:
        return 0.0
    c = 2.0 * F - 1.0
    return h2(0.5 * (1.0 + math.sqrt(max(0.0, 1.0 - c * c))))


def exact_ppt_cost(F):
    if F <= 0.5:
        return 0.0
    return math.log2(2.0 * F)


# ---------------------------------------------------------------------------
# Bell projectors and partial transpose identities
# ---------------------------------------------------------------------------

def build_bell_projectors():
    s = 1.0 / math.sqrt(2.0)
    phi_p = [s, 0.0, 0.0, s]          # (I x I) |Phi_2>
    psi_p = [0.0, s, s, 0.0]          # (I x X) |Phi_2>
    psi_m = [0.0, -1j * s, 1j * s, 0.0]  # (I x Y) |Phi_2>
    phi_m = [s, 0.0, 0.0, -s]         # (I x Z) |Phi_2>
    labels = ["I", "X", "Y", "Z"]
    projs = {
        "I": outer_ket(phi_p),
        "X": outer_ket(psi_p),
        "Y": outer_ket(psi_m),
        "Z": outer_ket(phi_m),
    }
    return labels, projs


def bell_state_from_probs(p_dict, projs):
    M = mat_zeros(4)
    for k, pk in p_dict.items():
        if pk != 0.0:
            M = mat_add(M, mat_scale(pk, projs[k]))
    return M


# ---------------------------------------------------------------------------
# Exact rational polynomial algebra for Parentin-Ganardi Lemma S5.1
# ---------------------------------------------------------------------------

def poly_mul_exact(a, b):
    res = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x == 0:
            continue
        for j, y in enumerate(b):
            if y != 0:
                res[i + j] += x * y
    return res


def poly_pow_exact(a, k):
    res = [Fraction(1)]
    for _ in range(k):
        res = poly_mul_exact(res, a)
    return res


def build_Tinv_exact(d, m):
    """Exact rational matrix (T^{-1})_{ij} = [z^i] ((1+z)/2)^{m-j} ((d+1-(d-1)z)/2)^j."""
    p1 = [Fraction(1, 2), Fraction(1, 2)]
    p2 = [Fraction(d + 1, 2), Fraction(-(d - 1), 2)]
    B = [[Fraction(0)] * (m + 1) for _ in range(m + 1)]
    for j in range(m + 1):
        poly = poly_mul_exact(poly_pow_exact(p1, m - j), poly_pow_exact(p2, j))
        for i in range(m + 1):
            B[i][j] = poly[i]
    return B


def verify_exact_broadcast_cert(m, F_frac, x_dict, y_dict, d=2):
    """Verify an exact rational primal certificate (x, y) for Lemma S5.1 at level m."""
    B = build_Tinv_exact(d, m)
    n = m + 1
    x = [Fraction(0)] * n
    y = [Fraction(0)] * n
    for j, val in x_dict.items():
        x[j] = Fraction(val[0], val[1]) if isinstance(val, tuple) else Fraction(val)
    for j, val in y_dict.items():
        y[j] = Fraction(val[0], val[1]) if isinstance(val, tuple) else Fraction(val)

    nonneg_x = all(v >= 0 for v in x)
    nonneg_y = all(v >= 0 for v in y)
    sum_x = sum(x)
    mean_x = sum(j * x[j] for j in range(n))
    marginal_ok = (sum_x == Fraction(1)) and (mean_x == m * F_frac)

    min_slack = None
    pt_ok = True
    for i in range(n):
        bxi = sum(B[i][j] * x[j] for j in range(n))
        byi = sum(B[i][j] * y[j] for j in range(n))
        slack = byi - abs(bxi)
        if min_slack is None or slack < min_slack:
            min_slack = slack
        if slack < 0:
            pt_ok = False

    sum_y = sum(y)
    upper_bound = math.log2(float(sum_y)) / m if sum_y > 0 else float("inf")
    return {
        "feasible": nonneg_x and nonneg_y and marginal_ok and pt_ok,
        "nonneg_x": nonneg_x,
        "nonneg_y": nonneg_y,
        "marginal_ok": marginal_ok,
        "pt_ok": pt_ok,
        "min_slack": min_slack,
        "sum_y": sum_y,
        "upper_bound": upper_bound,
    }


# Exact rational primal certificates (x_j, y_j) for d=2 isotropic Bell-diagonal states
# Verified with zero floating-point slack against Parentin-Ganardi (arXiv:2612.27193v1) Lemma S5.1.
EXACT_CERTIFICATES = [
    {
        "label": "m=2, F=3/4 (below exact PPT cost)",
        "m": 2,
        "F": Fraction(3, 4),
        "x": {1: (1, 2), 2: (1, 2)},
        "y": {0: (3, 4), 1: (1, 1), 2: (1, 4)},
        "must_beat_locc": False,
    },
    {
        "label": "m=10, F=9/10 (strictly below LOCC cost)",
        "m": 10,
        "F": Fraction(9, 10),
        "x": {8: (38, 625), 9: (549, 625), 10: (38, 625)},
        "y": {
            0: (9441011, 500000),
            1: (18982581, 1000000),
            2: (7284031, 250000),
            3: (5391049, 250000),
            4: (6711959, 500000),
            5: (26207343, 1000000),
            6: (574011, 62500),
            7: (3125567, 1000000),
            10: (8983, 500000),
        },
        "must_beat_locc": True,
    },
    {
        "label": "m=12, F=17/20 (strictly below LOCC cost)",
        "m": 12,
        "F": Fraction(17, 20),
        "x": {10: (33, 40), 11: (3, 20), 12: (1, 40)},
        "y": {
            0: (14255923, 1000000),
            1: (11348963, 1000000),
            3: (6110351, 500000),
            4: (25622997, 1000000),
            5: (6011279, 250000),
            6: (9412487, 500000),
            7: (2408239, 200000),
            8: (2937541, 1000000),
            9: (637509, 500000),
            12: (4719, 1000000),
        },
        "must_beat_locc": True,
    },
    {
        "label": "m=18, F=4/5 (strictly below LOCC cost)",
        "m": 18,
        "F": Fraction(4, 5),
        "x": {
            14: (703, 1000),
            15: (2069, 10000),
            16: (781, 10000),
            17: (111, 10000),
            18: (9, 10000),
        },
        "y": {
            0: (8171410649, 500000000),
            2: (8275794637, 1000000000),
            3: (6310498679, 1000000000),
            4: (1866573519, 500000000),
            5: (27141238107, 500000000),
            6: (1803570419, 62500000),
            7: (40664907321, 1000000000),
            8: (55061434161, 1000000000),
            9: (33362493889, 1000000000),
            10: (29620038117, 1000000000),
            11: (5689402367, 500000000),
            12: (5753794097, 1000000000),
            13: (1228178239, 1000000000),
            14: (253102553, 1000000000),
            15: (17000237, 1000000000),
            17: (262, 1953125),
            18: (209417, 1000000000),
        },
        "must_beat_locc": True,
    },
    {
        "label": "m=18, F=17/20 (strictly below LOCC cost)",
        "m": 18,
        "F": Fraction(17, 20),
        "x": {
            15: (149, 200),
            16: (213, 1000),
            17: (39, 1000),
            18: (3, 1000),
        },
        "y": {
            0: (1744401, 25000),
            2: (61106647, 1000000),
            3: (49976397, 1000000),
            4: (15488423, 200000),
            5: (268135117, 1000000),
            6: (5998933, 62500),
            7: (3790287, 20000),
            8: (46301229, 200000),
            9: (17901061, 200000),
            10: (95945307, 1000000),
            11: (27389171, 1000000),
            12: (12191599, 1000000),
            13: (3465711, 1000000),
            16: (77, 6250),
            17: (633, 200000),
            18: (1, 500000),
        },
        "must_beat_locc": True,
    },
    {
        "label": "m=18, F=9/10 (strictly below LOCC cost)",
        "m": 18,
        "F": Fraction(9, 10),
        "x": {16: (8169, 10000), 17: (831, 5000), 18: (169, 10000)},
        "y": {
            0: (178339827, 1000000),
            1: (98334231, 500000),
            2: (89658301, 500000),
            3: (29994103, 62500),
            4: (19842547, 40000),
            5: (768997531, 1000000),
            6: (559322241, 500000),
            7: (244419511, 250000),
            8: (815567087, 1000000),
            9: (49973163, 100000),
            10: (122908631, 500000),
            11: (107658533, 1000000),
            12: (242517, 50000),
            13: (3308313, 500000),
            15: (121919, 250000),
            16: (4387, 1000000),
        },
        "must_beat_locc": True,
    },
]


# ---------------------------------------------------------------------------
# Verification sections
# ---------------------------------------------------------------------------

def section_1_bell_algebra_and_exact_ppt():
    print("=" * 78)
    print("SECTION 1: Bell-Diagonal Partial Transpose & Zero-Binegativity Check")
    print("=" * 78)
    labels, projs = build_bell_projectors()

    # Check orthonormality and completeness
    max_ortho_err = 0.0
    total = mat_zeros(4)
    for a in labels:
        total = mat_add(total, projs[a])
        for b in labels:
            val = mat_trace(mat_mul(projs[a], projs[b]))
            target = 1.0 if a == b else 0.0
            max_ortho_err = max(max_ortho_err, abs(val - target))
    comp_err = mat_frob_norm(mat_sub(total, mat_eye(4)))
    assert max_ortho_err < 1e-14 and comp_err < 1e-14
    print(f"  Bell basis orthonormality error: {max_ortho_err:.3e}, completeness error: {comp_err:.3e}")

    # Check exact Bell-basis partial transpose action:
    # (B_sigma)^Gamma = (1/2) * sum_tau M_{tau, sigma} B_tau
    # Order I, X, Y, Z:
    #   B_I^Gamma = 1/2 (B_I + B_X - B_Y + B_Z)
    #   B_X^Gamma = 1/2 (B_I + B_X + B_Y - B_Z)
    #   B_Y^Gamma = 1/2 (-B_I + B_X + B_Y + B_Z)
    #   B_Z^Gamma = 1/2 (B_I - B_X + B_Y + B_Z)
    # Hence for rho_p = sum p_sigma B_sigma:
    #   eig(rho_p^Gamma) on (B_I, B_X, B_Y, B_Z) = (1/2 - p_Y, 1/2 - p_Z, 1/2 - p_I, 1/2 - p_X).
    pt_table = {
        "I": {"I": 0.5, "X": 0.5, "Y": -0.5, "Z": 0.5},
        "X": {"I": 0.5, "X": 0.5, "Y": 0.5, "Z": -0.5},
        "Y": {"I": -0.5, "X": 0.5, "Y": 0.5, "Z": 0.5},
        "Z": {"I": 0.5, "X": -0.5, "Y": 0.5, "Z": 0.5},
    }
    max_pt_err = 0.0
    for s in labels:
        lhs = partial_transpose_bob_2x2(projs[s])
        rhs = bell_state_from_probs(pt_table[s], projs)
        max_pt_err = max(max_pt_err, mat_frob_norm(mat_sub(lhs, rhs)))
    assert max_pt_err < 1e-14
    print(f"  Bell-basis partial-transpose identity max error: {max_pt_err:.3e}")

    # Check Ishizaka zero-binegativity |rho^Gamma|^Gamma >= 0 and E_N = log2(max(1, 2F))
    # across rank-1, rank-2, rank-3, full-rank, and separable Bell-diagonal states.
    test_states = [
        ("Separable boundary (1/2, 1/2, 0, 0)", (0.5, 0.5, 0.0, 0.0)),
        ("Separable interior (1/2, 1/6, 1/6, 1/6)", (0.5, 1.0 / 6.0, 1.0 / 6.0, 1.0 / 6.0)),
        ("Rank-2 entangled (3/4, 0, 0, 1/4)", (0.75, 0.0, 0.0, 0.25)),
        ("Rank-3 entangled (3/4, 1/8, 1/8, 0)", (0.75, 0.125, 0.125, 0.0)),
        ("Isotropic entangled (3/4, 1/12, 1/12, 1/12)", (0.75, 1.0 / 12.0, 1.0 / 12.0, 1.0 / 12.0)),
        ("Full-rank skewed (4/5, 1/10, 3/40, 1/40)", (0.8, 0.1, 0.075, 0.025)),
        ("Pure Bell state (1, 0, 0, 0)", (1.0, 0.0, 0.0, 0.0)),
    ]
    for name, (pI, pX, pY, pZ) in test_states:
        p_map = {"I": pI, "X": pX, "Y": pY, "Z": pZ}
        rho = bell_state_from_probs(p_map, projs)
        rho_pt = partial_transpose_bob_2x2(rho)
        # Because rho_pt is Bell-diagonal, its eigenvalues in (B_I, B_X, B_Y, B_Z) are:
        eigs = {
            "I": 0.5 - pY,
            "X": 0.5 - pZ,
            "Y": 0.5 - pI,
            "Z": 0.5 - pX,
        }
        rec = bell_state_from_probs(eigs, projs)
        assert mat_frob_norm(mat_sub(rho_pt, rec)) < 1e-14

        abs_eigs = {k: abs(v) for k, v in eigs.items()}
        abs_rho_pt = bell_state_from_probs(abs_eigs, projs)
        bineg_mat = partial_transpose_bob_2x2(abs_rho_pt)
        # Binegativity matrix is also Bell-diagonal; extract its eigenvalues directly:
        bineg_eigs = [mat_trace(mat_mul(bineg_mat, projs[k])).real for k in labels]
        assert min(bineg_eigs) >= -1e-14
        trace_norm = sum(abs_eigs.values())
        F = max(pI, pX, pY, pZ)
        expected_tn = max(1.0, 2.0 * F)
        assert abs(trace_norm - expected_tn) < 1e-14
        print(
            f"  {name:44s} | ||rho^PT||_1={trace_norm:.6f} | "
            f"min_eig(|rho^PT|^PT)={min(bineg_eigs):.6f} | E_N={math.log2(trace_norm):.6f}"
        )
    print("  PASS: Zero binegativity & exact PPT cost E_{C,PPT}^{exact} = log2(max(1, 2F)) verified.\n")


def section_2_locc_clifford_chain():
    print("=" * 78)
    print("SECTION 2: Local Clifford S_3 Permutation Group & Monotonicity Chain")
    print("=" * 78)
    labels, projs = build_bell_projectors()

    # Single-qubit Clifford gates U such that (U x U^*) fixes B_I and generates S_3 on {B_X, B_Y, B_Z}.
    # Recall (U x U^*)|Phi_2> = |Phi_2>, and (U x U^*)(I x sigma)(U^dag x U^T) = I x (U^* sigma U^T).
    s2 = 1.0 / math.sqrt(2.0)
    I2 = [[1.0 + 0j, 0j], [0j, 1.0 + 0j]]
    H = [[s2 + 0j, s2 + 0j], [s2 + 0j, -s2 + 0j]]              # swaps X <-> Z, Y -> -Y
    S = [[1.0 + 0j, 0j], [0j, 1j]]                             # swaps X <-> Y (up to sign), fixes Z
    HS = mat_mul(H, S)
    SH = mat_mul(S, H)
    HSH = mat_mul(H, SH)
    cliffords = [("I", I2), ("H", H), ("S", S), ("HS", HS), ("SH", SH), ("HSH", HSH)]

    seen_perms = set()
    for name, U in cliffords:
        V = mat_kron(U, mat_conj(U))
        Vd = mat_dag(V)
        # Check B_I is fixed
        img_I = mat_mul(mat_mul(V, projs["I"]), Vd)
        assert mat_frob_norm(mat_sub(img_I, projs["I"])) < 1e-14
        perm = []
        for s in ["X", "Y", "Z"]:
            img = mat_mul(mat_mul(V, projs[s]), Vd)
            found = None
            for t in ["X", "Y", "Z"]:
                if mat_frob_norm(mat_sub(img, projs[t])) < 1e-14:
                    found = t
                    break
            assert found is not None
            perm.append(found)
        seen_perms.add(tuple(perm))
        print(f"  U={name:3s}: (X, Y, Z) -> {tuple(perm)}  (B_I fixed to <1e-14)")

    assert len(seen_perms) == 6
    print(f"  Verified all {len(seen_perms)}/6 permutations of S_3 realized via local Cliffords U x U^*.")

    # Verify explicit LOCC conversion rho_2(F) -> rho_p -> iota_2(F) at F = 3/4, p = (3/4, 1/8, 1/12, 1/24)
    F = 0.75
    p_target = {"I": 0.75, "X": 0.125, "Y": 1.0 / 12.0, "Z": 1.0 / 24.0}
    rho_2 = bell_state_from_probs({"I": F, "X": 0.0, "Y": 0.0, "Z": 1.0 - F}, projs)
    # Apply I (Z->Z) with weight p_Z/(1-F), H (Z->X) with weight p_X/(1-F), SH (Z->Y) with weight p_Y/(1-F)
    # First check which U sends Z to X and Y:
    map_Z = {}
    for name, U in cliffords:
        V = mat_kron(U, mat_conj(U))
        img = mat_mul(mat_mul(V, projs["Z"]), mat_dag(V))
        for t in ["X", "Y", "Z"]:
            if mat_frob_norm(mat_sub(img, projs[t])) < 1e-14:
                map_Z[t] = (name, V)
    rho_from_r2 = mat_zeros(4)
    for t in ["X", "Y", "Z"]:
        w = p_target[t] / (1.0 - F)
        _, V = map_Z[t]
        rho_from_r2 = mat_add(rho_from_r2, mat_scale(w, mat_mul(mat_mul(V, rho_2), mat_dag(V))))
    err1 = mat_frob_norm(mat_sub(rho_from_r2, bell_state_from_probs(p_target, projs)))
    assert err1 < 1e-14

    # Uniform S_3 twirl maps rho_p -> iota_2(F)
    rho_twirled = mat_zeros(4)
    rho_p = bell_state_from_probs(p_target, projs)
    for _, U in cliffords:
        V = mat_kron(U, mat_conj(U))
        rho_twirled = mat_add(rho_twirled, mat_scale(1.0 / 6.0, mat_mul(mat_mul(V, rho_p), mat_dag(V))))
    iota = bell_state_from_probs({"I": F, "X": (1 - F) / 3, "Y": (1 - F) / 3, "Z": (1 - F) / 3}, projs)
    err2 = mat_frob_norm(mat_sub(rho_twirled, iota))
    assert err2 < 1e-14
    print(f"  LOCC conversion errors: rho_2 -> rho_p ({err1:.3e}), rho_p -> iota_2 ({err2:.3e})")
    print("  PASS: Universal LOCC ordering E_{C,PPT}(iota_2(F)) <= E_{C,PPT}(rho_p) <= E_{C,PPT}(rho_2(F)) verified.\n")


def section_3_rains_and_locc_benchmarks():
    print("=" * 78)
    print("SECTION 3: Rains Lower Bound (1 - h2(F)), Fang LOCC Cost, & Exact PPT Cost")
    print("=" * 78)
    labels, projs = build_bell_projectors()

    # Check primal separable comparator tau = (B_I + sigma)/2 and dual score G_* at F = 3/4
    for name, p in [
        ("rank-2", (0.75, 0.0, 0.0, 0.25)),
        ("rank-3", (0.75, 0.125, 0.125, 0.0)),
        ("isotropic", (0.75, 1.0 / 12.0, 1.0 / 12.0, 1.0 / 12.0)),
    ]:
        F = p[0]
        e = 1.0 - F
        tau_probs = {"I": 0.5, "X": 0.5 * p[1] / e, "Y": 0.5 * p[2] / e, "Z": 0.5 * p[3] / e}
        # Verify tau is PPT (hence separable): all 0.5 - tau_k >= 0
        assert max(tau_probs.values()) <= 0.5 + 1e-15
        # Relative entropy D(rho || tau) in bits (both Bell-diagonal)
        p_map = {"I": p[0], "X": p[1], "Y": p[2], "Z": p[3]}
        rel_ent = sum(p_map[k] * math.log2(p_map[k] / tau_probs[k]) for k in labels if p_map[k] > 0.0)
        assert abs(rel_ent - rains_lower_bound(F)) < 1e-14
        # Dual operator G_* = 2F B_I + 2(1-F)(I - B_I) has PT eigenvalues:
        #   on B_I, B_X, B_Z: 0.5*(2F + 2e + 2e - 2e) = F + e = 1; on B_Y: 0.5*(6e - 2F) = 3 - 4F in [-1, 1]
        g_map = {"I": 2.0 * F, "X": 2.0 * e, "Y": 2.0 * e, "Z": 2.0 * e}
        G_star = bell_state_from_probs(g_map, projs)
        G_pt = partial_transpose_bob_2x2(G_star)
        g_pt_eigs = [mat_trace(mat_mul(G_pt, projs[k])).real for k in labels]
        assert abs(max(abs(ev) for ev in g_pt_eigs) - 1.0) < 1e-14
        print(f"  F=3/4 {name:10s}: D(rho||tau)={rel_ent:.9f}, 1-h2(F)={rains_lower_bound(F):.9f}, ||G_*^PT||_inf={max(abs(ev) for ev in g_pt_eigs):.6f}")

    print("\n  F     | 1 - h2(F) [LB] | E_{C,LOCC} [Fang] | E_{C,PPT}^{exact} | LOCC - LB Gap")
    print("  ------+----------------+-------------------+-------------------+--------------")
    for F in [0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 1.00]:
        lb = rains_lower_bound(F)
        locc = fang_locc_cost(F)
        ex = exact_ppt_cost(F)
        assert lb <= locc + 1e-15 and locc <= ex + 1e-15
        print(f"  {F:5.2f} | {lb:14.6f} | {locc:17.6f} | {ex:17.6f} | {locc - lb:13.6f}")
    print("  PASS: Analytic Rains lower bound, Fang LOCC cost, and exact PPT cost calibrated.\n")


def section_4_parentin_ganardi_broadcast_certs():
    print("=" * 78)
    print("SECTION 4: Parentin-Ganardi (arXiv:2612.27193v1) Broadcast LP Exact Certificates")
    print("=" * 78)
    labels, projs = build_bell_projectors()

    # 4a. Verify Lemma S5.1 twirl matrix T^{-1} at d=2, m=1 against 4x4 partial transposes
    Phi = projs["I"]
    Phi_perp = mat_scale(1.0 / 3.0, mat_sub(mat_eye(4), Phi))
    F_swap = [
        [1, 0, 0, 0],
        [0, 0, 1, 0],
        [0, 1, 0, 0],
        [0, 0, 0, 1],
    ]
    sigma2 = mat_scale(1.0 / 6.0, mat_add(mat_eye(4), F_swap))
    alpha2 = mat_scale(1.0 / 2.0, mat_sub(mat_eye(4), F_swap))
    B1 = build_Tinv_exact(2, 1)
    assert B1 == [[Fraction(1, 2), Fraction(3, 2)], [Fraction(1, 2), Fraction(-1, 2)]]
    err_perp = mat_frob_norm(
        mat_sub(
            partial_transpose_bob_2x2(Phi_perp),
            mat_add(mat_scale(float(B1[0][0]), sigma2), mat_scale(float(B1[1][0]), alpha2)),
        )
    )
    err_phi = mat_frob_norm(
        mat_sub(
            partial_transpose_bob_2x2(Phi),
            mat_add(mat_scale(float(B1[0][1]), sigma2), mat_scale(float(B1[1][1]), alpha2)),
        )
    )
    assert err_perp < 1e-14 and err_phi < 1e-14
    print(f"  Lemma S5.1 d=2, m=1 twirl matrix T^-1 verified against 4x4 PT (errors {err_perp:.2e}, {err_phi:.2e}).")

    # 4b. Verify Lemma S5.2 exact boundary-window formula:
    # For d=2 isotropic states, u = F - 1/2, D = 3, and
    #   m * E_kappa^(m)(iota_2(F)) = E_N(iota_2(F)) = log2(2F)  <=>  u <= 1/(3^m - 1).
    # Construct the explicit Lemma S5.2 state z_0 = 1 + u, z_m = -u (with y = T |z|, x = T z).
    print("  Lemma S5.2 boundary window checks (u = F - 1/2 <= 1/(3^m - 1)):")
    for m in range(1, 6):
        u_max = Fraction(1, 3**m - 1)
        F_edge = Fraction(1, 2) + u_max
        # Build T = (T^{-1})^{-1}: T_{ij} = [z^i] ((1+z)/2)^{m-j} ((3-z)/2)^j for d=2!
        # Wait: from Lemma S5.1, T_{ij} = [z^i] ((d-1+z)/d)^{m-j} ((d+1-z)/d)^j
        p1 = [Fraction(1, 2), Fraction(1, 2)]
        p2 = [Fraction(3, 2), Fraction(-1, 2)]
        # Verify T * T^{-1} = I exactly!
        T = [[Fraction(0)] * (m + 1) for _ in range(m + 1)]
        for j in range(m + 1):
            poly = poly_mul_exact(poly_pow_exact(p1, m - j), poly_pow_exact(p2, j))
            for i in range(m + 1):
                T[i][j] = poly[i]
        B = build_Tinv_exact(2, m)
        for i in range(m + 1):
            for j in range(m + 1):
                s = sum(T[i][k] * B[k][j] for k in range(m + 1))
                assert s == (Fraction(1) if i == j else Fraction(0))
        # At boundary u = u_max: z = (1+u, 0, ..., 0, -u), |z| = (1+u, 0, ..., 0, +u)
        x = [T[i][0] * (1 + u_max) - T[i][m] * u_max for i in range(m + 1)]
        y = [T[i][0] * (1 + u_max) + T[i][m] * u_max for i in range(m + 1)]
        assert all(v >= 0 for v in x) and all(v >= 0 for v in y)
        assert min(x) == Fraction(0)  # tight at boundary!
        assert sum(x) == Fraction(1) and sum(j * x[j] for j in range(m + 1)) == m * F_edge
        assert sum(y) == 1 + 2 * u_max == 2 * F_edge
        # Strictly beyond u_max (u_over = u_max + 1/1000), the same ansatz violates x >= 0:
        u_over = u_max + Fraction(1, 1000)
        x_over = [T[i][0] * (1 + u_over) - T[i][m] * u_over for i in range(m + 1)]
        assert min(x_over) < 0
        print(
            f"    m={m}: F_edge = {F_edge} ({float(F_edge):.6f}), "
            f"E_kappa^({m}) = (1/{m})*log2(2F) = {math.log2(float(2*F_edge))/m:.6f} "
            f"(LOCC={fang_locc_cost(float(F_edge)):.6f}, over-edge min x={float(min(x_over)):.2e} < 0)"
        )

    # 4c. Verify all exact rational primal certificates (zero-float Fraction arithmetic!)
    print("\n  Exact rational primal certificates for d=2 isotropic Bell-diagonal states iota_2(F):")
    for cert in EXACT_CERTIFICATES:
        m = cert["m"]
        F_frac = cert["F"]
        res = verify_exact_broadcast_cert(m, F_frac, cert["x"], cert["y"], d=2)
        assert res["feasible"], f"Certificate failed: {cert['label']}"
        F_f = float(F_frac)
        lb = rains_lower_bound(F_f)
        locc = fang_locc_cost(F_f)
        ex = exact_ppt_cost(F_f)
        ub = res["upper_bound"]
        assert lb <= ub <= ex + 1e-12
        if cert["must_beat_locc"]:
            assert ub < locc, f"Expected ub < locc for {cert['label']}"
        print(
            f"    [{cert['label']}]\n"
            f"      Exact Fraction check: feasible={res['feasible']}, min_slack={float(res['min_slack']):.3e} >= 0\n"
            f"      Bounds: R_inf={lb:.6f} <= E_{{C,PPT}} <= {ub:.6f} "
            f"(vs E_LOCC={locc:.6f}, gap={locc - ub:+.6f}; E_exact={ex:.6f})"
        )

    # 4d. Negative control: perturb y_0 downward to verify infeasible certificates are rejected
    bad_y = dict(EXACT_CERTIFICATES[2]["y"])
    bad_y[0] = (bad_y[0][0] - 100000, bad_y[0][1])
    bad_res = verify_exact_broadcast_cert(12, Fraction(17, 20), EXACT_CERTIFICATES[2]["x"], bad_y, d=2)
    assert not bad_res["feasible"] and not bad_res["pt_ok"]
    print(f"\n  Negative control (perturbed m=12 certificate): feasible={bad_res['feasible']}, "
          f"min_slack={float(bad_res['min_slack']):.3e} < 0 (correctly rejected).")
    print("  PASS: All Parentin-Ganardi exact rational certificates and controls verified.\n")


def check_json_candidate(path):
    with open(path, "r", encoding="utf-8") as f:
        data = json.load(f)

    if "p" in data:
        p = [float(v) for v in data["p"]]
        if len(p) != 4 or any(v < -1e-12 for v in p) or abs(sum(p) - 1.0) > 1e-9:
            print("INVALID probability vector p (must have 4 nonnegative entries summing to 1).")
            return 1
        F = max(p)
        rank = sum(1 for v in p if v > 1e-12)
        lb = rains_lower_bound(F)
        locc = fang_locc_cost(F)
        ex = exact_ppt_cost(F)
        print(f"Bell-diagonal state p={p} (rank={rank}, F={F:.9f}):")
        print(f"  Regularized Rains / PPT relative-entropy lower bound: {lb:.9f}")
        print(f"  Fang vanishing-error LOCC upper bound:                {locc:.9f}")
        print(f"  Exact (zero-error) PPT cost E_N = log2(max(1, 2F)):   {ex:.9f}")
        if "claimed_cost" in data:
            c = float(data["claimed_cost"])
            ok = (lb - 1e-9 <= c <= locc + 1e-9)
            print(f"  Claimed E_{{C,PPT}} = {c:.9f} -> within [LB, E_LOCC]: {ok}")
            return 0 if ok else 1
        return 0

    if all(k in data for k in ("m", "F", "x", "y")):
        m = int(data["m"])
        F_raw = data["F"]
        F_frac = Fraction(F_raw[0], F_raw[1]) if isinstance(F_raw, list) else Fraction(str(F_raw))
        x_dict = {int(k): (tuple(v) if isinstance(v, list) else Fraction(str(v))) for k, v in data["x"].items()}
        y_dict = {int(k): (tuple(v) if isinstance(v, list) else Fraction(str(v))) for k, v in data["y"].items()}
        res = verify_exact_broadcast_cert(m, F_frac, x_dict, y_dict, d=int(data.get("d", 2)))
        print(f"Exact broadcast certificate check (d={data.get('d',2)}, m={m}, F={F_frac}):")
        print(f"  feasible={res['feasible']}, marginal_ok={res['marginal_ok']}, pt_ok={res['pt_ok']}")
        print(f"  min_slack={res['min_slack']}, upper_bound={res['upper_bound']:.9f}")
        return 0 if res["feasible"] else 1

    print("JSON must contain either {'p': [p0,p1,p2,p3]} or {'m': ..., 'F': ..., 'x': {...}, 'y': {...}}.")
    return 1


def main():
    parser = argparse.ArgumentParser(description="Calibration suite for PPT entanglement cost of two-qubit Bell-diagonal states.")
    parser.add_argument("--check-json", type=str, default=None, help="Path to JSON candidate state or broadcast certificate.")
    args = parser.parse_args()

    if args.check_json is not None:
        sys.exit(check_json_candidate(args.check_json))

    t0 = time.perf_counter()
    section_1_bell_algebra_and_exact_ppt()
    section_2_locc_clifford_chain()
    section_3_rains_and_locc_benchmarks()
    section_4_parentin_ganardi_broadcast_certs()
    dt = time.perf_counter() - t0
    print("=" * 78)
    print(f"ALL CHECKS PASSED in {dt:.4f} s (pure Python 3 standard library).")
    print("=" * 78)


if __name__ == "__main__":
    main()
