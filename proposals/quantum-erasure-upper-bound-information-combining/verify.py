#!/usr/bin/env python3
"""Deterministic calibration and candidate-checking suite for:
Quantum erasure-channel upper bound for binary information combining
(Hirche & Reeb, IEEE Trans. Inf. Theory 64(7), 4739-4757, 2018, Conjecture VII.2;
QIQCOP op_d2e499b973f792e7).

Pure Python 3 standard library implementation (no third-party dependencies).
Runs in < 1 second and supports `--check-json <path>` to verify candidate
finite-dimensional binary classical-quantum ensembles.
"""

from __future__ import annotations

import argparse
import cmath
import json
import math
import random
import sys
import time
from typing import List, Sequence, Tuple

Matrix = List[List[complex]]


# ---------------------------------------------------------------------------
# Basic complex linear algebra and Hermitian Jacobi eigensolver (pure stdlib)
# ---------------------------------------------------------------------------

def mat_zero(n: int) -> Matrix:
    return [[0j for _ in range(n)] for _ in range(n)]


def mat_eye(n: int) -> Matrix:
    m = mat_zero(n)
    for i in range(n):
        m[i][i] = 1.0 + 0j
    return m


def mat_add(A: Matrix, B: Matrix) -> Matrix:
    n = len(A)
    return [[A[i][j] + B[i][j] for j in range(n)] for i in range(n)]


def mat_scale(c: complex, A: Matrix) -> Matrix:
    return [[c * x for x in row] for row in A]


def mat_mul(A: Matrix, B: Matrix) -> Matrix:
    n = len(A)
    m = len(B[0])
    k = len(B)
    out = [[0j for _ in range(m)] for _ in range(n)]
    for i in range(n):
        row_a = A[i]
        row_o = out[i]
        for t in range(k):
            a = row_a[t]
            if a != 0j:
                row_b = B[t]
                for j in range(m):
                    row_o[j] += a * row_b[j]
    return out


def mat_dag(A: Matrix) -> Matrix:
    r = len(A)
    c = len(A[0])
    return [[A[i][j].conjugate() for i in range(r)] for j in range(c)]


def mat_kron(A: Matrix, B: Matrix) -> Matrix:
    ra, ca = len(A), len(A[0])
    rb, cb = len(B), len(B[0])
    out = [[0j for _ in range(ca * cb)] for _ in range(ra * rb)]
    for ia in range(ra):
        for ja in range(ca):
            a = A[ia][ja]
            if a == 0j:
                continue
            r0 = ia * rb
            c0 = ja * cb
            for ib in range(rb):
                row_b = B[ib]
                row_o = out[r0 + ib]
                for jb in range(cb):
                    row_o[c0 + jb] = a * row_b[jb]
    return out


def mat_trace(A: Matrix) -> complex:
    return sum(A[i][i] for i in range(len(A)))


def hermitian_error(A: Matrix) -> float:
    n = len(A)
    err = 0.0
    for i in range(n):
        for j in range(i, n):
            d = abs(A[i][j] - A[j][i].conjugate())
            if d > err:
                err = d
    return err


def hermitian_eigh(A: Matrix, tol: float = 1e-14, max_sweeps: int = 80) -> Tuple[List[float], Matrix]:
    """Jacobi eigendecomposition of an n x n Hermitian matrix A.
    Returns (eigenvalues_sorted_asc, U) with A ≈ U diag(eigs) U^dag.
    """
    n = len(A)
    H = [[0.5 * (A[i][j] + A[j][i].conjugate()) for j in range(n)] for i in range(n)]
    U = mat_eye(n)
    if n <= 1:
        return ([H[0][0].real] if n == 1 else []), U

    for _ in range(max_sweeps):
        max_off = 0.0
        for p in range(n - 1):
            for q in range(p + 1, n):
                apq = H[p][q]
                mag = abs(apq)
                if mag > max_off:
                    max_off = mag
                if mag <= tol:
                    continue
                app = H[p][p].real
                aqq = H[q][q].real
                # Phase factor so e^{-i phi} apq = |apq| > 0
                phase = apq / mag
                tau = (aqq - app) / (2.0 * mag)
                if tau >= 0.0:
                    t = 1.0 / (tau + math.hypot(1.0, tau))
                else:
                    t = -1.0 / (-tau + math.hypot(1.0, tau))
                c = 1.0 / math.hypot(1.0, t)
                s = t * c
                # Unitary Givens rotation G on (p, q):
                # G_pp = c, G_pq = s * phase, G_qp = -s * phase*, G_qq = c
                # Update H <- G^dag H G
                sp = s * phase
                spc = s * phase.conjugate()
                for k in range(n):
                    if k != p and k != q:
                        hkp = H[k][p]
                        hkq = H[k][q]
                        new_kp = c * hkp - spc * hkq
                        new_kq = sp * hkp + c * hkq
                        H[k][p] = new_kp
                        H[p][k] = new_kp.conjugate()
                        H[k][q] = new_kq
                        H[q][k] = new_kq.conjugate()
                H[p][p] = complex(app - t * mag, 0.0)
                H[q][q] = complex(aqq + t * mag, 0.0)
                H[p][q] = 0j
                H[q][p] = 0j
                for k in range(n):
                    ukp = U[k][p]
                    ukq = U[k][q]
                    U[k][p] = c * ukp - spc * ukq
                    U[k][q] = sp * ukp + c * ukq
        if max_off <= tol:
            break

    eigs = [H[i][i].real for i in range(n)]
    order = sorted(range(n), key=lambda idx: eigs[idx])
    eigs_sorted = [eigs[i] for i in order]
    U_sorted = [[U[r][c] for c in order] for r in range(n)]
    return eigs_sorted, U_sorted


def hermitian_eigenvalues(A: Matrix) -> List[float]:
    eigs, _ = hermitian_eigh(A)
    return eigs


def von_neumann_entropy_bits(rho: Matrix) -> float:
    eigs = hermitian_eigenvalues(rho)
    s = 0.0
    for lam in eigs:
        if lam > 1e-15:
            s -= lam * math.log2(lam)
    return s


def binary_entropy_bits(p: float) -> float:
    if p <= 0.0 or p >= 1.0:
        return 0.0
    return -p * math.log2(p) - (1.0 - p) * math.log2(1.0 - p)


def inv_binary_entropy_bits(s: float) -> float:
    """Inverse of h_2 on [0, 1/2]."""
    if s <= 0.0:
        return 0.0
    if s >= 1.0:
        return 0.5
    lo, hi = 0.0, 0.5
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if binary_entropy_bits(mid) < s:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def binary_conv(p: float, q: float) -> float:
    return p * (1.0 - q) + (1.0 - p) * q


# ---------------------------------------------------------------------------
# Binary CQ channel information combining helpers
# ---------------------------------------------------------------------------

def cond_entropy_bits(rho0: Matrix, rho1: Matrix) -> float:
    """H(X | B) in bits for uniform X and conditional states (rho0, rho1)."""
    avg = mat_scale(0.5, mat_add(rho0, rho1))
    s_avg = von_neumann_entropy_bits(avg)
    s0 = von_neumann_entropy_bits(rho0)
    s1 = von_neumann_entropy_bits(rho1)
    # H(X | B) = 1 - chi = 1 - (S(avg) - (S(rho0) + S(rho1))/2)
    return 1.0 - s_avg + 0.5 * (s0 + s1)


def combine_check_node(
    rho0_1: Matrix, rho1_1: Matrix, rho0_2: Matrix, rho1_2: Matrix
) -> Tuple[Matrix, Matrix]:
    """Outputs (sigma_0, sigma_1) of W_1 boxast W_2 (Z = X_1 xor X_2)."""
    s0 = mat_scale(0.5, mat_add(mat_kron(rho0_1, rho0_2), mat_kron(rho1_1, rho1_2)))
    s1 = mat_scale(0.5, mat_add(mat_kron(rho0_1, rho1_2), mat_kron(rho1_1, rho0_2)))
    return s0, s1


def combine_variable_node(
    rho0_1: Matrix, rho1_1: Matrix, rho0_2: Matrix, rho1_2: Matrix
) -> Tuple[Matrix, Matrix]:
    """Outputs (tau_0, tau_1) of W_1 varoast W_2 (X_2 | X_1 xor X_2, B_1 B_2)."""
    return mat_kron(rho0_1, rho0_2), mat_kron(rho1_1, rho1_2)


def renyi2_sandwiched_down_bits(rho0: Matrix, rho1: Matrix) -> float:
    """Order-2 sandwiched Renyi conditional entropy H~_2^downarrow(X | B) in bits
    (Hirche-Guan-Tomamichel, arXiv:2305.02589, Section V, Eq. (V.12)-(V.13)):
      2^{-H~_2^downarrow(X | B)} = (1/4) sum_{x=0}^1 Tr[rho_x rho_B^{-1/2} rho_x rho_B^{-1/2}]
    computed on the support of rho_B = (rho0 + rho1)/2.
    """
    rhoB = mat_scale(0.5, mat_add(rho0, rho1))
    eigs, U = hermitian_eigh(rhoB)
    n = len(eigs)
    inv_sqrt = mat_zero(n)
    for i, lam in enumerate(eigs):
        if lam > 1e-13:
            inv_sqrt[i][i] = complex(1.0 / math.sqrt(lam), 0.0)
    rhoB_mhalf = mat_mul(mat_mul(U, inv_sqrt), mat_dag(U))
    t0 = mat_trace(mat_mul(mat_mul(rho0, rhoB_mhalf), mat_mul(rho0, rhoB_mhalf))).real
    t1 = mat_trace(mat_mul(mat_mul(rho1, rhoB_mhalf), mat_mul(rho1, rhoB_mhalf))).real
    val = 0.25 * (t0 + t1)
    return -math.log2(val)


# ---------------------------------------------------------------------------
# Standard channel constructors and seeded random state generator
# ---------------------------------------------------------------------------

def bec_states(eps: float) -> Tuple[Matrix, Matrix]:
    """Binary erasure channel BEC(eps) embedded in C^3."""
    rho0 = [
        [complex(1.0 - eps), 0j, 0j],
        [0j, 0j, 0j],
        [0j, 0j, complex(eps)],
    ]
    rho1 = [
        [0j, 0j, 0j],
        [0j, complex(1.0 - eps), 0j],
        [0j, 0j, complex(eps)],
    ]
    return rho0, rho1


def bsc_states(p: float) -> Tuple[Matrix, Matrix]:
    """Binary symmetric channel BSC(p) embedded in C^2."""
    rho0 = [[complex(1.0 - p), 0j], [0j, complex(p)]]
    rho1 = [[complex(p), 0j], [0j, complex(1.0 - p)]]
    return rho0, rho1


def pure_state_channel(overlap: float) -> Tuple[Matrix, Matrix]:
    """Pure-state binary CQ channel with |<psi_0|psi_1>| = overlap in [0, 1].
    Dual of BSC(p) with 1 - 2p = overlap.
    """
    c = overlap
    s = math.sqrt(max(0.0, 1.0 - c * c))
    rho0 = [[1.0 + 0j, 0j], [0j, 0j]]
    rho1 = [[complex(c * c), complex(c * s)], [complex(c * s), complex(s * s)]]
    return rho0, rho1


def random_density_matrix(d: int, rank: int, rng: random.Random) -> Matrix:
    """Seeded Wishart-like complex density matrix of dimension d and target rank."""
    G = [
        [complex(rng.gauss(0.0, 1.0), rng.gauss(0.0, 1.0)) for _ in range(rank)]
        for _ in range(d)
    ]
    W = mat_mul(G, mat_dag(G))
    tr = mat_trace(W).real
    return mat_scale(1.0 / tr, W)


def validate_density_matrix(rho: Matrix, name: str, tol: float = 1e-9) -> Tuple[bool, str]:
    if not rho or not isinstance(rho, list):
        return False, f"{name}: empty or non-matrix"
    d = len(rho)
    for row in rho:
        if len(row) != d:
            return False, f"{name}: non-square matrix"
    herr = hermitian_error(rho)
    if herr > tol:
        return False, f"{name}: not Hermitian (max |A - A^dag| = {herr:.3e} > {tol})"
    tr = mat_trace(rho)
    if abs(tr - 1.0) > tol:
        return False, f"{name}: trace != 1 (Tr = {tr.real:.12f} + {tr.imag:.3e}i)"
    eigs = hermitian_eigenvalues(rho)
    if eigs[0] < -tol:
        return False, f"{name}: not positive semidefinite (min eig = {eigs[0]:.3e})"
    return True, "ok"


def parse_matrix_json(raw: Sequence[Sequence]) -> Matrix:
    out: Matrix = []
    for row in raw:
        prow: List[complex] = []
        for entry in row:
            if isinstance(entry, (int, float)):
                prow.append(complex(float(entry), 0.0))
            elif isinstance(entry, list) and len(entry) == 2:
                prow.append(complex(float(entry[0]), float(entry[1])))
            elif isinstance(entry, dict) and "re" in entry and "im" in entry:
                prow.append(complex(float(entry["re"]), float(entry["im"])))
            else:
                raise ValueError(f"Unsupported matrix entry: {entry!r}")
        out.append(prow)
    return out


def check_candidate_dict(data: dict, tol: float = 1e-9) -> Tuple[str, dict]:
    """Validate and evaluate a candidate tuple (rho0_1, rho1_1, rho0_2, rho1_2)."""
    required = ["rho0_1", "rho1_1", "rho0_2", "rho1_2"]
    for key in required:
        if key not in data:
            return "INVALID", {"reason": f"Missing key {key!r}"}
    mats = {k: parse_matrix_json(data[k]) for k in required}
    if len(mats["rho0_1"]) != len(mats["rho1_1"]):
        return "INVALID", {"reason": "Dimension mismatch in system B_1"}
    if len(mats["rho0_2"]) != len(mats["rho1_2"]):
        return "INVALID", {"reason": "Dimension mismatch in system B_2"}
    for k, m in mats.items():
        ok, msg = validate_density_matrix(m, k, tol=tol)
        if not ok:
            return "INVALID", {"reason": msg}

    s1 = cond_entropy_bits(mats["rho0_1"], mats["rho1_1"])
    s2 = cond_entropy_bits(mats["rho0_2"], mats["rho1_2"])
    sig0, sig1 = combine_check_node(
        mats["rho0_1"], mats["rho1_1"], mats["rho0_2"], mats["rho1_2"]
    )
    hz = cond_entropy_bits(sig0, sig1)
    upper = s1 + s2 - s1 * s2
    margin = upper - hz
    status = "COUNTEREXAMPLE_FOUND" if margin < -tol else "SATISFIES_BOUND"
    return status, {
        "d1": len(mats["rho0_1"]),
        "d2": len(mats["rho0_2"]),
        "s1": s1,
        "s2": s2,
        "H_Z_given_B1B2": hz,
        "erasure_upper_bound": upper,
        "margin_upper_minus_H": margin,
    }


# ---------------------------------------------------------------------------
# Calibration suite
# ---------------------------------------------------------------------------

def run_calibration() -> int:
    t0 = time.perf_counter()
    print("=== Calibration: Quantum Erasure-Channel Upper Bound for Information Combining ===")
    print("Problem: Hirche & Reeb (IEEE TIT 2018, Conjecture VII.2; QIQCOP op_d2e499b973f792e7)")
    print("Conjecture: H(X_1 xor X_2 | B_1 B_2) <= s_1 + s_2 - s_1 s_2  (base-2 bits)\n")

    # 1. Exact BEC saturation & equivalent Holevo / variable-node identities
    eps_grid = [0.0, 0.1, 0.25, 0.5, 0.73, 0.9, 1.0]
    max_bec_err = 0.0
    max_var_err = 0.0
    max_cons_err = 0.0
    for e1 in eps_grid:
        r0_1, r1_1 = bec_states(e1)
        s1 = cond_entropy_bits(r0_1, r1_1)
        assert abs(s1 - e1) < 1e-13
        for e2 in eps_grid:
            r0_2, r1_2 = bec_states(e2)
            s2 = cond_entropy_bits(r0_2, r1_2)
            assert abs(s2 - e2) < 1e-13
            sig0, sig1 = combine_check_node(r0_1, r1_1, r0_2, r1_2)
            tau0, tau1 = combine_variable_node(r0_1, r1_1, r0_2, r1_2)
            hz = cond_entropy_bits(sig0, sig1)
            hv = cond_entropy_bits(tau0, tau1)
            upper = s1 + s2 - s1 * s2
            max_bec_err = max(max_bec_err, abs(hz - upper))
            max_var_err = max(max_var_err, abs(hv - s1 * s2))
            max_cons_err = max(max_cons_err, abs((hz + hv) - (s1 + s2)))
    assert max_bec_err < 1e-13
    assert max_var_err < 1e-13
    assert max_cons_err < 1e-13
    print(f"[PASS] 1. Exact BEC(e1) x BEC(e2) saturation across {len(eps_grid)**2} pairs:")
    print(f"          max |H(Z|B1B2) - (s1+s2-s1*s2)| = {max_bec_err:.3e}")
    print(f"          max |H(X2|Z,B1B2) - s1*s2|      = {max_var_err:.3e}")
    print(f"          max |H_check + H_var - (s1+s2)| = {max_cons_err:.3e}")

    # 2. Symmetric benchmark at s1 = s2 = 0.5: BEC vs BSC vs Pure-State vs Trivial bound
    p_half = inv_binary_entropy_bits(0.5)
    bsc0, bsc1 = bsc_states(p_half)
    s_bsc = cond_entropy_bits(bsc0, bsc1)
    hz_bsc = cond_entropy_bits(*combine_check_node(bsc0, bsc1, bsc0, bsc1))
    hz_bsc_exact = binary_entropy_bits(binary_conv(p_half, p_half))
    assert abs(s_bsc - 0.5) < 1e-13
    assert abs(hz_bsc - hz_bsc_exact) < 1e-13

    # Pure state with s = 0.5 has overlap c = 1 - 2*h_2^{-1}(0.5)
    c_half = 1.0 - 2.0 * p_half
    ps0, ps1 = pure_state_channel(c_half)
    s_ps = cond_entropy_bits(ps0, ps1)
    hz_ps = cond_entropy_bits(*combine_check_node(ps0, ps1, ps0, ps1))
    assert abs(s_ps - 0.5) < 1e-13
    assert abs(hz_ps - hz_bsc_exact) < 1e-13  # equality on seam s1 + s2 = 1

    bec0, bec1 = bec_states(0.5)
    hz_bec = cond_entropy_bits(*combine_check_node(bec0, bec1, bec0, bec1))
    trivial_upper = min(1.0, 0.5 + 0.5)
    assert abs(hz_bec - 0.75) < 1e-14
    print("\n[PASS] 2. Symmetric benchmark at s1 = s2 = 0.500000 bits:")
    print(f"          Trivial bound min(1, s1+s2)  = {trivial_upper:.6f} bits (gap to BEC: {trivial_upper - hz_bec:.6f})")
    print(f"          Conjectured BEC upper bound  = {hz_bec:.6f} bits (Holevo I = {1.0 - hz_bec:.6f} = I1*I2)")
    print(f"          BSC(p={p_half:.6f}) value    = {hz_bsc:.6f} bits (margin below BEC: {hz_bec - hz_bsc:.6f})")
    print(f"          Pure-state (c={c_half:.6f})   = {hz_ps:.6f} bits (matches BSC at s1+s2=1 seam)")

    # 3. Channel-duality self-duality check (Hirche-Reeb Remark VII.4) & noncommuting pure-state interior
    # Dual of BSC(p) is pure-state channel with overlap c = 1 - 2p and entropy 1 - h_2(p).
    max_dual_err = 0.0
    max_ps_violation = -1.0
    for p1, p2 in [(0.05, 0.12), (0.1, 0.2), (0.15, 0.25), (0.2, 0.3), (0.25, 0.35)]:
        b0_1, b1_1 = bsc_states(p1)
        b0_2, b1_2 = bsc_states(p2)
        q0_1, q1_1 = pure_state_channel(1.0 - 2.0 * p1)
        q0_2, q1_2 = pure_state_channel(1.0 - 2.0 * p2)
        s_b1, s_b2 = cond_entropy_bits(b0_1, b1_1), cond_entropy_bits(b0_2, b1_2)
        s_q1, s_q2 = cond_entropy_bits(q0_1, q1_1), cond_entropy_bits(q0_2, q1_2)
        assert abs((s_b1 + s_q1) - 1.0) < 1e-13
        assert abs((s_b2 + s_q2) - 1.0) < 1e-13
        hz_b = cond_entropy_bits(*combine_check_node(b0_1, b1_1, b0_2, b1_2))
        hv_q = cond_entropy_bits(*combine_variable_node(q0_1, q1_1, q0_2, q1_2))
        hz_q = cond_entropy_bits(*combine_check_node(q0_1, q1_1, q0_2, q1_2))
        # Duality identity: H(W1 boxast W2) + H(W1^perp varoast W2^perp) = 1
        max_dual_err = max(max_dual_err, abs((hz_b + hv_q) - 1.0))
        # Self-duality of erasure gap: (s_q1+s_q2-s_q1*s_q2) - H(W1^perp boxast W2^perp)
        # equals (s_b1+s_b2-s_b1*s_b2) - H(W1 boxast W2)!
        gap_b = (s_b1 + s_b2 - s_b1 * s_b2) - hz_b
        gap_q = (s_q1 + s_q2 - s_q1 * s_q2) - hz_q
        max_dual_err = max(max_dual_err, abs(gap_b - gap_q))
        max_ps_violation = max(max_ps_violation, -gap_q)
    assert max_dual_err < 1e-12
    assert max_ps_violation < 0.0
    print("\n[PASS] 3. Channel-duality self-duality verification (BSC <-> Pure-State duals):")
    print(f"          max |H(W1[*]W2) + H(W1^perp(o)W2^perp) - 1| & gap invariance = {max_dual_err:.3e}")
    print(f"          Pure-state interior strictly below BEC bound (worst gap = {-max_ps_violation:.6f} bits)")

    # 4. Exact order-2 sandwiched Renyi identity (Hirche-Guan-Tomamichel 2023, Prop. V.3)
    rng = random.Random(20261219)
    max_renyi2_err = 0.0
    for d1, d2 in [(2, 2), (2, 3), (3, 3), (2, 2), (3, 2)]:
        r0_1 = random_density_matrix(d1, d1, rng)
        r1_1 = random_density_matrix(d1, d1, rng)
        r0_2 = random_density_matrix(d2, d2, rng)
        r1_2 = random_density_matrix(d2, d2, rng)
        h1 = renyi2_sandwiched_down_bits(r0_1, r1_1)
        h2 = renyi2_sandwiched_down_bits(r0_2, r1_2)
        hz2 = renyi2_sandwiched_down_bits(*combine_check_node(r0_1, r1_1, r0_2, r1_2))
        rhs = -math.log2(2.0 * (0.5 - 2.0 ** (-h1)) * (0.5 - 2.0 ** (-h2)) + 0.5)
        max_renyi2_err = max(max_renyi2_err, abs(hz2 - rhs))
    assert max_renyi2_err < 1e-12
    print("\n[PASS] 4. Order-2 sandwiched Renyi identity (arXiv:2305.02589, Proposition V.3):")
    print(f"          max |H~_2^downarrow(Z|B1B2) - RHS_PropV3| across 5 noncommuting pairs = {max_renyi2_err:.3e}")

    # 5. Seeded random noncommuting stress tests (full-rank, rank-deficient, near-erasure)
    min_gap = float("inf")
    min_gap_info = ""
    n_tests = 0
    configs = [
        (2, 2, 2, 2, 40),
        (2, 1, 2, 2, 25),
        (3, 3, 2, 2, 25),
        (3, 2, 3, 2, 25),
        (4, 2, 2, 2, 20),
        (3, 3, 3, 3, 15),
    ]
    for d1, rk1, d2, rk2, count in configs:
        for _ in range(count):
            r0_1 = random_density_matrix(d1, rk1, rng)
            r1_1 = random_density_matrix(d1, rk1, rng)
            r0_2 = random_density_matrix(d2, rk2, rng)
            r1_2 = random_density_matrix(d2, rk2, rng)
            s1 = cond_entropy_bits(r0_1, r1_1)
            s2 = cond_entropy_bits(r0_2, r1_2)
            hz = cond_entropy_bits(*combine_check_node(r0_1, r1_1, r0_2, r1_2))
            gap = (s1 + s2 - s1 * s2) - hz
            assert gap >= -1e-12, f"Unexpected violation: gap={gap}"
            if gap < min_gap:
                min_gap = gap
                min_gap_info = f"d=({d1},{d2}), rk=({rk1},{rk2}), s=({s1:.4f},{s2:.4f}), H={hz:.4f}"
            n_tests += 1

    # Also test 10 near-erasure noncommuting perturbations in d = 3
    for trial in range(10):
        eps = 0.2 + 0.06 * trial
        e0, e1 = bec_states(eps)
        p0 = random_density_matrix(3, 3, rng)
        p1 = random_density_matrix(3, 3, rng)
        lam = 0.05
        r0_1 = mat_add(mat_scale(1.0 - lam, e0), mat_scale(lam, p0))
        r1_1 = mat_add(mat_scale(1.0 - lam, e1), mat_scale(lam, p1))
        r0_2 = random_density_matrix(3, 2, rng)
        r1_2 = random_density_matrix(3, 2, rng)
        s1 = cond_entropy_bits(r0_1, r1_1)
        s2 = cond_entropy_bits(r0_2, r1_2)
        hz = cond_entropy_bits(*combine_check_node(r0_1, r1_1, r0_2, r1_2))
        gap = (s1 + s2 - s1 * s2) - hz
        assert gap >= -1e-12
        if gap < min_gap:
            min_gap = gap
            min_gap_info = f"near-BEC(eps={eps:.2f}) x d=3, s=({s1:.4f},{s2:.4f}), H={hz:.4f}"
        n_tests += 1

    print(f"\n[PASS] 5. Noncommuting stress suite ({n_tests} seeded full-rank/low-rank/near-BEC pairs):")
    print(f"          0 violations; smallest observed margin = {min_gap:.6e} bits ({min_gap_info})")

    # 6. Candidate validator positive & negative controls
    pos_bec = {
        "rho0_1": [[0.6, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.4]],
        "rho1_1": [[0.0, 0.0, 0.0], [0.0, 0.6, 0.0], [0.0, 0.0, 0.4]],
        "rho0_2": [[0.7, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.3]],
        "rho1_2": [[0.0, 0.0, 0.0], [0.0, 0.7, 0.0], [0.0, 0.0, 0.3]],
    }
    st_pos, info_pos = check_candidate_dict(pos_bec)
    assert st_pos == "SATISFIES_BOUND" and abs(info_pos["margin_upper_minus_H"]) < 1e-13

    neg_nonpsd = {
        "rho0_1": [[1.2, 0.0], [0.0, -0.2]],
        "rho1_1": [[0.5, 0.0], [0.0, 0.5]],
        "rho0_2": [[1.0, 0.0], [0.0, 0.0]],
        "rho1_2": [[0.0, 0.0], [0.0, 1.0]],
    }
    st_neg, info_neg = check_candidate_dict(neg_nonpsd)
    assert st_neg == "INVALID" and "not positive semidefinite" in info_neg["reason"]

    neg_nonherm = {
        "rho0_1": [[0.5, [0.1, 0.2]], [[0.1, 0.2], 0.5]],
        "rho1_1": [[0.5, 0.0], [0.0, 0.5]],
        "rho0_2": [[1.0, 0.0], [0.0, 0.0]],
        "rho1_2": [[0.0, 0.0], [0.0, 1.0]],
    }
    st_nh, info_nh = check_candidate_dict(neg_nonherm)
    assert st_nh == "INVALID" and "not Hermitian" in info_nh["reason"]

    elapsed = time.perf_counter() - t0
    print("\n[PASS] 6. Candidate validator controls:")
    print(f"          BEC(0.4) x BEC(0.3) -> {st_pos} (margin = {info_pos['margin_upper_minus_H']:.3e})")
    print(f"          Non-PSD control     -> {st_neg} ({info_neg['reason']})")
    print(f"          Non-Hermitian ctrl  -> {st_nh} ({info_nh['reason']})")
    print(f"\nALL CHECKS PASSED in {elapsed:.4f} s.")
    return 0


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Calibration and candidate verifier for Hirche-Reeb Conjecture VII.2."
    )
    parser.add_argument(
        "--check-json",
        type=str,
        default=None,
        help="Path to JSON file containing density matrices rho0_1, rho1_1, rho0_2, rho1_2.",
    )
    parser.add_argument("--tol", type=float, default=1e-9, help="Tolerance for checks.")
    args = parser.parse_args(argv)

    if args.check_json is not None:
        with open(args.check_json, "r", encoding="utf-8") as fh:
            data = json.load(fh)
        status, details = check_candidate_dict(data, tol=args.tol)
        print(json.dumps({"status": status, **details}, indent=2))
        return 0 if status != "INVALID" else 2

    return run_calibration()


if __name__ == "__main__":
    sys.exit(main())
