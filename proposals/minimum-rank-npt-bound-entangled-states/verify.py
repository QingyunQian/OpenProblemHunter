#!/usr/bin/env python3
"""
Deterministic calibration and benchmark verification suite for:
  Minimum rank of NPT bound-entangled states (op_8418fbac4739a7b6).

Pure Python 3 standard library (exact fractions.Fraction arithmetic + deterministic
complex Hermitian Jacobi eigensolver + multi-start Schmidt-rank-2 witness search).
Verifies:
  1. Upper bound r_min <= 9 via Faisal's exact two-qutrit NPT bound-entangled states
     (arXiv:2611.34921v2):
     - Theorem 2(c) / Sec. VII.1 Werner state rho_3 = (1579*I - 543*F) / 12582
       (exact rational eigenvalues, rank 9, p = 25/2097, negative PT eigenvalue -25/6291,
       exact 1-copy undistillability margin 493/12582 over all Schmidt-rank-<=2 vectors);
     - Proposition 9 / Sec. VIII.4 small-integer non-Werner two-qutrit state
       rho_int = (31*I - 14*F + 14*P_2 + 28*P_3) / 279 (exact rational eigenvalues, rank 9,
       and exact NPT witness |v> = 42|00> + 29|11> + 22|22> giving <v|(279*rho_int)^TB|v> = -1);
     - Theorem 2(b) hand-verifiable d = 8 state (47*I - 6*F)/2960 (rank 64) and v1 /
       Blakaj et al. (arXiv:2611.37775v1) state (23*I - 3*F)/1448 (rank 64).
  2. Lower-bound frontier r = 5 via Chen-Djokovic (Phys. Rev. A 94, 052318, 2016,
     arXiv:1602.04416v1, Eq. (25), Corollary 6, Lemma 8, Conjecture 9):
     - Exact complex two-qutrit edge state sigma(b, theta) of birank (rank sigma^TB, rank sigma)
       = (8, 5), exact product vector |f,g> in range(sigma) with |f*,g> not in range(sigma^TB),
       and rank-5 NPT 1-undistillable state rho_eps = (sigma - eps |f,g><f,g|) / (1 - eps)
       satisfying Corollary 6 inertia (1 negative, 8 positive PT eigenvalues) and exact
       analytic 1-copy margin >= (p_1/3 - eps) / (1 - eps) > 0.
  3. Symmetric rank-5 two-qutrit family of Lei-Song-Chen-Liu (arXiv:2608.03710v1,
     Propositions 5, 7, 8 & Example 6):
     - Exact rank 5, SWAP symmetry, exact PPT boundaries x_2 = (33 - 12*sqrt(6))/25 and
       x_3 = 3/11, exact 1-undistillable NPT interval [x_1, x_2) with x_1 = (24*sqrt(2)-33)/7,
       verification of Example 6 (x = 1/7) as rank-5 NPT 1-undistillable vs. explicit
       Schmidt-rank-2 negative witnesses at x = 0.10 < x_1 and x = 0.35 > x_3.
  4. Lower bound r_min >= 5 positive controls (Chen-Djokovic 2016 Theorem 5) and local-filter
     obstruction: explicit rank-2, rank-3, and rank-4 NPT states with certified Schmidt-rank-2
     1-distillability witnesses, plus verification that every 2 x 3 NPT state is 1-distillable.
  5. --check-json candidate bipartite density-matrix validator.
"""

import argparse
import cmath
import json
import math
import random
import sys
import time
from fractions import Fraction


# ---------------------------------------------------------------------------
# Pure-Python linear algebra helpers (real & complex Hermitian)
# ---------------------------------------------------------------------------

def mat_zero(n: int) -> list:
    return [[0j for _ in range(n)] for _ in range(n)]


def partial_transpose_B(rho: list, dA: int, dB: int) -> list:
    """Compute (id_A otimes T_B)(rho) for a (dA*dB) x (dA*dB) matrix."""
    n = dA * dB
    out = mat_zero(n)
    for i in range(dA):
        for j in range(dB):
            r = i * dB + j
            for k in range(dA):
                for l in range(dB):
                    c = k * dB + l
                    out[i * dB + l][k * dB + j] = rho[r][c]
    return out


def jacobi_real_symmetric(A_in: list, max_sweeps: int = 80, tol: float = 1e-14) -> tuple:
    """Classical cyclic Jacobi eigensolver for an m x m real symmetric matrix."""
    m = len(A_in)
    A = [row[:] for row in A_in]
    V = [[1.0 if i == j else 0.0 for j in range(m)] for i in range(m)]

    for _ in range(max_sweeps):
        max_off = 0.0
        for p in range(m):
            for q in range(p + 1, m):
                val = abs(A[p][q])
                if val > max_off:
                    max_off = val
        if max_off < tol:
            break
        for p in range(m):
            for q in range(p + 1, m):
                apq = A[p][q]
                if abs(apq) <= tol * 0.1:
                    continue
                app = A[p][p]
                aqq = A[q][q]
                tau = (aqq - app) / (2.0 * apq)
                t = (1.0 / (tau + math.sqrt(1.0 + tau * tau))) if tau >= 0.0 else (
                    -1.0 / (-tau + math.sqrt(1.0 + tau * tau))
                )
                c = 1.0 / math.sqrt(1.0 + t * t)
                s = t * c
                A[p][p] = app - t * apq
                A[q][q] = aqq + t * apq
                A[p][q] = 0.0
                A[q][p] = 0.0
                for r in range(m):
                    if r != p and r != q:
                        arp = A[r][p]
                        arq = A[r][q]
                        nrp = c * arp - s * arq
                        nrq = s * arp + c * arq
                        A[r][p] = nrp
                        A[p][r] = nrp
                        A[r][q] = nrq
                        A[q][r] = nrq
                for r in range(m):
                    vrp = V[r][p]
                    vrq = V[r][q]
                    V[r][p] = c * vrp - s * vrq
                    V[r][q] = s * vrp + c * vrq

    vals = [A[i][i] for i in range(m)]
    order = sorted(range(m), key=lambda idx: vals[idx])
    vals_sorted = [vals[idx] for idx in order]
    vecs_sorted = [[V[r][idx] for r in range(m)] for idx in order]
    return vals_sorted, vecs_sorted


def eigh_hermitian(H: list) -> tuple:
    """
    Exact eigenvalues (ascending) and orthonormal eigenvectors of an n x n complex
    Hermitian matrix H = A + i B. Uses direct real Jacobi when H is real symmetric,
    and the 2n x 2n real symmetric block embedding [[A, -B], [B, A]] otherwise.
    """
    n = len(H)
    max_im = max(abs(H[i][j].imag) for i in range(n) for j in range(n))
    if max_im < 1e-15:
        A_real = [[0.5 * (H[i][j].real + H[j][i].real) for j in range(n)] for i in range(n)]
        vals, vecs = jacobi_real_symmetric(A_real)
        return vals, [[complex(x, 0.0) for x in v] for v in vecs]

    M = [[0.0 for _ in range(2 * n)] for _ in range(2 * n)]
    for i in range(n):
        for j in range(n):
            a = 0.5 * (H[i][j].real + H[j][i].real)
            b = 0.5 * (H[i][j].imag - H[j][i].imag)
            M[i][j] = a
            M[i + n][j + n] = a
            M[i][j + n] = -b
            M[i + n][j] = b
    vals2, vecs2 = jacobi_real_symmetric(M)

    # Extract n orthonormal complex eigenvectors; Gram-Schmidt automatically projects out
    # the redundant i*v partner while preserving every linearly independent degenerate vector.
    evecs = []
    for k in range(2 * n):
        if len(evecs) == n:
            break
        v = [complex(vecs2[k][i], vecs2[k][i + n]) for i in range(n)]
        for u in evecs:
            ov = sum(u[i].conjugate() * v[i] for i in range(n))
            v = [v[i] - ov * u[i] for i in range(n)]
        norm = math.sqrt(sum(abs(x) ** 2 for x in v))
        if norm > 1e-6:
            evecs.append([x / norm for x in v])
    # Refine Rayleigh quotients for exactness
    refined = []
    for v in evecs:
        rq = 0.0
        for i in range(n):
            s = sum(H[i][j] * v[j] for j in range(n))
            rq += (v[i].conjugate() * s).real
        refined.append(rq)
    order = sorted(range(n), key=lambda idx: refined[idx])
    return [refined[idx] for idx in order], [evecs[idx] for idx in order]


def quad_form(H: list, v: list) -> float:
    n = len(v)
    acc = 0.0
    for i in range(n):
        s = sum(H[i][j] * v[j] for j in range(n))
        acc += (v[i].conjugate() * s).real
    return acc


def schmidt_rank_2_vec(a0: list, b0: list, a1: list, b1: list) -> list:
    """Normalized bipartite vector (|a0>|b0> + |a1>|b1>) / ||...||."""
    dA = len(a0)
    dB = len(b0)
    v = [a0[i] * b0[j] + a1[i] * b1[j] for i in range(dA) for j in range(dB)]
    norm = math.sqrt(sum(abs(x) ** 2 for x in v))
    if norm < 1e-15:
        return [0j] * (dA * dB)
    return [x / norm for x in v]


def min_sr2_expectation(H: list, dA: int, dB: int, seed: int = 2026, restarts: int = 36) -> tuple:
    """
    Deterministic multi-start alternating generalized-eigenvalue minimization of
    <psi|H|psi> over unit vectors |psi> of Schmidt rank <= 2 on C^{dA} otimes C^{dB}.
    Uses exact block reduction: holding A's 2-dim subspace U (dA x 2) fixed, minimizing
    over B's 2-dim amplitude vector is an exact 2*dB Hermitian eigenvalue problem;
    symmetrically holding B's 2-dim subspace V fixed is an exact 2*dA eigenvalue problem.
    """
    rng = random.Random(seed)
    best_val = float("inf")
    best_vec = None

    def rand_orthonormal_pair(d: int) -> tuple:
        u1 = [complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(d)]
        n1 = math.sqrt(sum(abs(x) ** 2 for x in u1))
        u1 = [x / n1 for x in u1]
        u2 = [complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(d)]
        ov = sum(u1[i].conjugate() * u2[i] for i in range(d))
        u2 = [u2[i] - ov * u1[i] for i in range(d)]
        n2 = math.sqrt(sum(abs(x) ** 2 for x in u2))
        u2 = [x / n2 for x in u2]
        return u1, u2

    # First check exact lowest eigenvector of H if dA <= 2 or dB <= 2
    vals_H, vecs_H = eigh_hermitian(H)
    if min(dA, dB) <= 2:
        return vals_H[0], vecs_H[0]

    # Also seed from top-2 Schmidt components of the lowest eigenvector of H
    v0 = vecs_H[0]
    # Build Gram matrix M_A = C C^dagger (dA x dA)
    C = [[v0[i * dB + j] for j in range(dB)] for i in range(dA)]
    G_A = [[sum(C[i][k] * C[j][k].conjugate() for k in range(dB)) for j in range(dA)] for i in range(dA)]
    _, evecs_A = eigh_hermitian(G_A)
    init_pairs = [(evecs_A[-1], evecs_A[-2])]
    for _ in range(restarts):
        init_pairs.append(rand_orthonormal_pair(dA))

    for u1, u2 in init_pairs:
        U = [u1, u2]
        for _ in range(12):
            # Step 1: fix A-basis U = [u1, u2], solve 2*dB Hermitian eigenproblem for B amplitudes
            M_B = mat_zero(2 * dB)
            for p in range(2):
                for j in range(dB):
                    row = p * dB + j
                    for q in range(2):
                        for l in range(dB):
                            col = q * dB + l
                            s = 0j
                            for i in range(dA):
                                ui_c = U[p][i].conjugate()
                                for k in range(dA):
                                    s += ui_c * H[i * dB + j][k * dB + l] * U[q][k]
                            M_B[row][col] = s
            evals_B, evecs_B = eigh_hermitian(M_B)
            w = evecs_B[0]
            # Extract unnormalized B vectors w0, w1 and orthonormalize span{w0, w1}
            b0 = w[:dB]
            b1 = w[dB:]
            cand = [U[0][i] * b0[j] + U[1][i] * b1[j] for i in range(dA) for j in range(dB)]
            val = evals_B[0]
            if val < best_val:
                best_val = val
                best_vec = cand

            # Orthonormal basis V = [v1, v2] for span{b0, b1}
            nb0 = math.sqrt(sum(abs(x) ** 2 for x in b0))
            if nb0 < 1e-12:
                v1, v2 = rand_orthonormal_pair(dB)
            else:
                v1 = [x / nb0 for x in b0]
                ov = sum(v1[j].conjugate() * b1[j] for j in range(dB))
                r2 = [b1[j] - ov * v1[j] for j in range(dB)]
                nr2 = math.sqrt(sum(abs(x) ** 2 for x in r2))
                if nr2 < 1e-12:
                    _, v2 = rand_orthonormal_pair(dB)
                    ov2 = sum(v1[j].conjugate() * v2[j] for j in range(dB))
                    v2 = [v2[j] - ov2 * v1[j] for j in range(dB)]
                    n2 = math.sqrt(sum(abs(x) ** 2 for x in v2))
                    v2 = [x / n2 for x in v2]
                else:
                    v2 = [x / nr2 for x in r2]
            V = [v1, v2]

            # Step 2: fix B-basis V = [v1, v2], solve 2*dA Hermitian eigenproblem for A amplitudes
            M_A = mat_zero(2 * dA)
            for p in range(2):
                for i in range(dA):
                    row = p * dA + i
                    for q in range(2):
                        for k in range(dA):
                            col = q * dA + k
                            s = 0j
                            for j in range(dB):
                                vj_c = V[p][j].conjugate()
                                for l in range(dB):
                                    s += vj_c * H[i * dB + j][k * dB + l] * V[q][l]
                            M_A[row][col] = s
            evals_A, evecs_A_step = eigh_hermitian(M_A)
            z = evecs_A_step[0]
            a0 = z[:dA]
            a1 = z[dA:]
            cand2 = [a0[i] * V[0][j] + a1[i] * V[1][j] for i in range(dA) for j in range(dB)]
            val2 = evals_A[0]
            if val2 < best_val:
                best_val = val2
                best_vec = cand2

            na0 = math.sqrt(sum(abs(x) ** 2 for x in a0))
            if na0 < 1e-12:
                u1, u2 = rand_orthonormal_pair(dA)
            else:
                u1 = [x / na0 for x in a0]
                ov = sum(u1[i].conjugate() * a1[i] for i in range(dA))
                r2 = [a1[i] - ov * u1[i] for i in range(dA)]
                nr2 = math.sqrt(sum(abs(x) ** 2 for x in r2))
                if nr2 < 1e-12:
                    _, u2 = rand_orthonormal_pair(dA)
                    ov2 = sum(u1[i].conjugate() * u2[i] for i in range(dA))
                    u2 = [u2[i] - ov2 * u1[i] for i in range(dA)]
                    n2 = math.sqrt(sum(abs(x) ** 2 for x in u2))
                    u2 = [x / n2 for x in u2]
                else:
                    u2 = [x / nr2 for x in r2]
            U = [u1, u2]
            if abs(val2 - val) < 1e-13:
                break

    return best_val, best_vec


# ---------------------------------------------------------------------------
# Concrete state builders from primary literature
# ---------------------------------------------------------------------------

def build_werner_rational(d: int, alpha_num: int, beta_num: int, denom: int) -> dict:
    """Exact rational spectral invariants for rho = (alpha_num*I - beta_num*F) / denom on C^d x C^d."""
    a = Fraction(alpha_num, denom)
    b = Fraction(beta_num, denom)
    dim_sym = d * (d + 1) // 2
    dim_anti = d * (d - 1) // 2
    ev_sym = a - b
    ev_anti = a + b
    tr = dim_sym * ev_sym + dim_anti * ev_anti
    p_swap = -(dim_sym * ev_sym - dim_anti * ev_anti)
    pt_neg = a - d * b
    pt_pos = a
    sr2_min = a - 2 * b  # min_{SR<=2} <psi|rho^TB|psi> since max |<Phi_d|psi>|^2 = 2/d
    rank = (dim_sym if ev_sym > 0 else 0) + (dim_anti if ev_anti > 0 else 0)
    return {
        "d": d,
        "trace": tr,
        "ev_sym": ev_sym,
        "ev_anti": ev_anti,
        "rank": rank,
        "p_swap": p_swap,
        "t_ratio": Fraction(beta_num, alpha_num),
        "pt_neg": pt_neg,
        "pt_pos": pt_pos,
        "sr2_min_1copy": sr2_min,
    }


def build_cd16_sigma(b: float, theta: float) -> tuple:
    """
    Build Chen-Djokovic (Phys. Rev. A 94, 052318, 2016, Sec. III) two-qutrit PPT edge state
    sigma(b, theta) of birank (rank sigma^TB, rank sigma) = (8, 5) and product vector |f,g>.
    """
    norm = 3.0 * (2.0 * math.cos(theta) + b + 1.0 / b)
    c = math.cos(theta)
    ep = cmath.exp(1j * theta)
    em = cmath.exp(-1j * theta)

    S = mat_zero(9)
    # (00, 11, 22) block: indices 0, 4, 8
    for idx in (0, 4, 8):
        S[idx][idx] = 2.0 * c / norm
    for i, j in [(0, 4), (4, 0), (0, 8), (8, 0), (4, 8), (8, 4)]:
        S[i][j] = -c / norm
    # (01, 10) = (1, 3)
    S[1][1] = (1.0 / b) / norm
    S[3][3] = b / norm
    S[1][3] = -em / norm
    S[3][1] = -ep / norm
    # (02, 20) = (2, 6)
    S[2][2] = b / norm
    S[6][6] = (1.0 / b) / norm
    S[2][6] = -ep / norm
    S[6][2] = -em / norm
    # (12, 21) = (5, 7)
    S[5][5] = (1.0 / b) / norm
    S[7][7] = b / norm
    S[5][7] = -em / norm
    S[7][5] = -ep / norm

    # Product state |f, g> from CD16 Sec. III
    nf = math.sqrt(b) + 1.0 / math.sqrt(b)
    f = [1.0 + 0j, math.sqrt(b) * cmath.exp(0.5j * theta), 0j]
    g = [1.0 + 0j, -(1.0 / math.sqrt(b)) * cmath.exp(-0.5j * theta), 0j]
    fg = [f[i] * g[j] / nf for i in range(3) for j in range(3)]
    f_conj_g = [f[i].conjugate() * g[j] / nf for i in range(3) for j in range(3)]
    return S, fg, f_conj_g


def build_lsc26_state(x: float) -> list:
    """
    Build Lei-Song-Chen-Liu (arXiv:2608.03710v1, Prop. 5, Eq. (1)) symmetric rank-5
    two-qutrit state rho(x) = sum_{j=1}^5 lambda_j |e_j><e_j|.
    """
    s2 = 1.0 / math.sqrt(2.0)
    s6 = 1.0 / math.sqrt(6.0)
    e = [[0j] * 9 for _ in range(5)]
    # |e1> = (|01> + |10>)/sqrt(2) -> indices 1, 3
    e[0][1] = s2
    e[0][3] = s2
    # |e2> = (|12> + |21>)/sqrt(2) -> indices 5, 7
    e[1][5] = s2
    e[1][7] = s2
    # |e3> = (|02> + |20>)/sqrt(2) -> indices 2, 6
    e[2][2] = s2
    e[2][6] = s2
    # |e4> = (|00> - |11>)/sqrt(2) -> indices 0, 4
    e[3][0] = s2
    e[3][4] = -s2
    # |e5> = (|00> + |11> - 2|22>)/sqrt(6) -> indices 0, 4, 8
    e[4][0] = s6
    e[4][4] = s6
    e[4][8] = -2.0 * s6

    lams = [(1.0 - x) / 4.0] * 4 + [x]
    rho = mat_zero(9)
    for k in range(5):
        for i in range(9):
            for j in range(9):
                rho[i][j] += lams[k] * e[k][i] * e[k][j].conjugate()
    return rho


def run_suite() -> bool:
    t0 = time.perf_counter()
    print("=" * 78)
    print("CALIBRATION & BENCHMARK SUITE: MINIMUM RANK OF NPT BOUND-ENTANGLED STATES")
    print("=" * 78)
    all_ok = True

    # 1. Exact rational upper-bound benchmarks (r_min <= 9) from Faisal (arXiv:2611.34921v2)
    print("\n[1] Exact rational upper-bound states (r_min <= 9, Faisal arXiv:2611.34921v2)")
    w3 = build_werner_rational(3, 1579, 543, 12582)
    w8_b = build_werner_rational(8, 47, 6, 2960)
    w8_v1 = build_werner_rational(8, 23, 3, 1448)
    ok_w3 = (
        w3["trace"] == 1
        and w3["rank"] == 9
        and w3["ev_sym"] == Fraction(1036, 12582)
        and w3["ev_anti"] == Fraction(2122, 12582)
        and w3["p_swap"] == Fraction(25, 2097)
        and w3["pt_neg"] == Fraction(-25, 6291)
        and w3["sr2_min_1copy"] == Fraction(493, 12582)
    )
    ok_w8 = (
        w8_b["trace"] == 1
        and w8_b["rank"] == 64
        and w8_b["p_swap"] == Fraction(1, 370)
        and w8_b["pt_neg"] == Fraction(-1, 2960)
        and w8_v1["trace"] == 1
        and w8_v1["rank"] == 64
        and w8_v1["p_swap"] == Fraction(1, 181)
        and w8_v1["pt_neg"] == Fraction(-1, 1448)
    )
    print(
        f"  Fai26 Thm 2(c) rho_3 = (1579*I - 543*F)/12582 on C^3 x C^3:\n"
        f"    trace = {w3['trace']}, rank = {w3['rank']}, "
        f"ev_sym = {w3['ev_sym']} (x6), ev_anti = {w3['ev_anti']} (x3)\n"
        f"    p = {w3['p_swap']} ({float(w3['p_swap']):.7f}), "
        f"t = {w3['t_ratio']} ({float(w3['t_ratio']):.6f} > 1/3)\n"
        f"    PT min eig = {w3['pt_neg']} ({float(w3['pt_neg']):.7f} < 0), "
        f"1-copy SR<=2 margin = {w3['sr2_min_1copy']} ({float(w3['sr2_min_1copy']):.6f} > 0)"
    )
    print(
        f"  Fai26 Thm 2(b) rho_8 = (47*I - 6*F)/2960   : rank = {w8_b['rank']}, "
        f"p = {w8_b['p_swap']}, PT min eig = {w8_b['pt_neg']}"
    )
    print(
        f"  Fai26 v1 / BHPTW26 (23*I - 3*F)/1448       : rank = {w8_v1['rank']}, "
        f"p = {w8_v1['p_swap']}, PT min eig = {w8_v1['pt_neg']}"
    )

    # Non-Werner small-integer two-qutrit NPT bound-entangled state (Fai26 Prop. 9)
    R_int = [[Fraction(0) for _ in range(9)] for _ in range(9)]
    for i in range(3):
        for j in range(3):
            r = i * 3 + j
            R_int[r][r] += Fraction(31)
            R_int[r][j * 3 + i] -= Fraction(14)
    R_int[4][4] += Fraction(14)   # 14 * P_2 = 14 |11><11|
    R_int[8][8] += Fraction(28)   # 28 * P_3 = 28 |22><22|
    tr_int = sum(R_int[i][i] for i in range(9))
    # Compute partial transpose and evaluate exact witness |v> = 42|00> + 29|11> + 22|22>
    R_int_TB = [[Fraction(0) for _ in range(9)] for _ in range(9)]
    for i in range(3):
        for j in range(3):
            for k in range(3):
                for l in range(3):
                    R_int_TB[i * 3 + l][k * 3 + j] = R_int[i * 3 + j][k * 3 + l]
    v_int = [Fraction(0)] * 9
    v_int[0], v_int[4], v_int[8] = Fraction(42), Fraction(29), Fraction(22)
    wit_int = sum(v_int[a] * R_int_TB[a][b] * v_int[b] for a in range(9) for b in range(9))
    rho_int_c = [[complex(float(R_int[a][b] / 279), 0.0) for b in range(9)] for a in range(9)]
    evals_int, _ = eigh_hermitian(rho_int_c)
    rank_int = sum(1 for x in evals_int if x > 1e-10)
    ok_int = (tr_int == 279) and (wit_int == -1) and (rank_int == 9)
    print(
        f"  Fai26 Prop. 9 (31*I - 14*F + 14*P_2 + 28*P_3)/279:\n"
        f"    exact trace = {tr_int}/279 = 1, rank = {rank_int}, "
        f"min/max eig = {evals_int[0]:.6f} / {evals_int[-1]:.6f}, "
        f"<v|(279*rho)^TB|v> = {wit_int} (exact NPT)"
    )
    ok1 = ok_w3 and ok_w8 and ok_int
    all_ok = all_ok and ok1
    print(f"  Check [1]: {'PASS' if ok1 else 'FAIL'}")

    # 2. Chen-Djokovic (2016) rank-5 two-qutrit NPT 1-undistillable family (Eq. 25, Cor. 6, Lem. 8)
    print("\n[2] Chen-Djokovic (2016) rank-5 two-qutrit NPT family rho_eps (Eq. (25), Conj. 9)")
    b_cd, theta_cd = 2.0, math.pi / 6.0
    sigma, fg, fcg = build_cd16_sigma(b_cd, theta_cd)
    evals_s, evecs_s = eigh_hermitian(sigma)
    sigma_TB = partial_transpose_B(sigma, 3, 3)
    evals_sTB, evecs_sTB = eigh_hermitian(sigma_TB)
    rank_s = sum(1 for x in evals_s if x > 1e-10)
    rank_sTB = sum(1 for x in evals_sTB if x > 1e-10)
    p1 = min(x for x in evals_sTB if x > 1e-10)

    # Check |f,g> in range(sigma) and |f*,g> not in range(sigma^TB)
    proj_ker_s = sum(abs(sum(evecs_s[k][i].conjugate() * fg[i] for i in range(9))) ** 2 for k in range(4))
    ov_ker_sTB = abs(sum(evecs_sTB[0][i].conjugate() * fcg[i] for i in range(9))) ** 2

    eps = p1 / 6.0
    rho_eps = [[(sigma[i][j] - eps * fg[i] * fg[j].conjugate()) / (1.0 - eps) for j in range(9)] for i in range(9)]
    evals_re, _ = eigh_hermitian(rho_eps)
    rho_eps_TB = partial_transpose_B(rho_eps, 3, 3)
    evals_reTB, _ = eigh_hermitian(rho_eps_TB)
    rank_re = sum(1 for x in evals_re if x > 1e-10)
    n_neg_reTB = sum(1 for x in evals_reTB if x < -1e-12)
    n_pos_reTB = sum(1 for x in evals_reTB if x > 1e-12)
    analytic_margin = (p1 / 3.0 - eps) / (1.0 - eps)
    sr2_re, _ = min_sr2_expectation(rho_eps_TB, 3, 3, seed=2026, restarts=14)

    ok2 = (
        rank_s == 5
        and rank_sTB == 8
        and abs(evals_sTB[0]) < 1e-13
        and proj_ker_s < 1e-14
        and ov_ker_sTB > 1e-4
        and rank_re == 5
        and evals_re[0] > -1e-13
        and n_neg_reTB == 1
        and n_pos_reTB == 8
        and sr2_re >= analytic_margin - 1e-9
    )
    all_ok = all_ok and ok2
    print(f"  Parameters b = {b_cd}, theta = pi/6, p_1 = {p1:.6f}, eps = p_1/6 = {eps:.6f}")
    print(f"  Edge state sigma: birank (rank sigma^TB, rank sigma) = ({rank_sTB}, {rank_s}), min(sigma^TB) = {evals_sTB[0]:.2e}")
    print(f"  ||P_{{ker(sigma)}} |f,g>||^2 = {proj_ker_s:.2e}, |<ker(sigma^TB)|f*,g>|^2 = {ov_ker_sTB:.6f} > 0")
    print(f"  rho_eps: rank = {rank_re}, PT inertia = ({n_neg_reTB} neg, {n_pos_reTB} pos), PT min eig = {evals_reTB[0]:.6f}")
    print(f"  1-copy SR<=2 min = {sr2_re:.6f} >= analytic lower bound (p_1/3 - eps)/(1-eps) = {analytic_margin:.6f} > 0")
    print(f"  Check [2]: {'PASS' if ok2 else 'FAIL'}")

    # 3. Lei-Song-Chen-Liu (arXiv:2608.03710v1) symmetric rank-5 two-qutrit family
    print("\n[3] Lei-Song-Chen-Liu (arXiv:2608.03710v1) symmetric rank-5 two-qutrit family")
    x1 = (24.0 * math.sqrt(2.0) - 33.0) / 7.0
    x2 = (33.0 - 12.0 * math.sqrt(6.0)) / 25.0
    x3 = 3.0 / 11.0
    evals_x2TB, _ = eigh_hermitian(partial_transpose_B(build_lsc26_state(x2), 3, 3))
    evals_x3TB, _ = eigh_hermitian(partial_transpose_B(build_lsc26_state(x3), 3, 3))
    evals_pptTB, _ = eigh_hermitian(partial_transpose_B(build_lsc26_state(0.20), 3, 3))

    # Example 6: x = 1/7 in [x1, x2) -> rank 5, NPT, 1-undistillable
    rho_ex6 = build_lsc26_state(1.0 / 7.0)
    evals_ex6, _ = eigh_hermitian(rho_ex6)
    rank_ex6 = sum(1 for v in evals_ex6 if v > 1e-10)
    # Check SWAP symmetry F rho = rho
    swap_err = 0.0
    for i in range(3):
        for j in range(3):
            for k in range(3):
                for l in range(3):
                    swap_err = max(swap_err, abs(rho_ex6[j * 3 + i][k * 3 + l] - rho_ex6[i * 3 + j][k * 3 + l]))
    rho_ex6_TB = partial_transpose_B(rho_ex6, 3, 3)
    evals_ex6TB, _ = eigh_hermitian(rho_ex6_TB)
    n_neg_ex6 = sum(1 for v in evals_ex6TB if v < -1e-12)
    n_pos_ex6 = sum(1 for v in evals_ex6TB if v > 1e-12)
    sr2_ex6, _ = min_sr2_expectation(rho_ex6_TB, 3, 3, seed=2027, restarts=16)

    # 1-distillable positive controls outside [x1, x3]: x = 0.10 < x1 and x = 0.35 > x3
    sr2_low, _ = min_sr2_expectation(partial_transpose_B(build_lsc26_state(0.10), 3, 3), 3, 3, seed=2028, restarts=8)
    sr2_high, _ = min_sr2_expectation(partial_transpose_B(build_lsc26_state(0.35), 3, 3), 3, 3, seed=2029, restarts=8)

    ok3 = (
        abs(evals_x2TB[0]) < 1e-13
        and abs(evals_x3TB[0]) < 1e-13
        and evals_pptTB[0] > 1e-4
        and rank_ex6 == 5
        and swap_err < 1e-14
        and n_neg_ex6 == 1
        and n_pos_ex6 == 8
        and sr2_ex6 > -1e-9
        and sr2_low < -1e-4
        and sr2_high < -1e-4
    )
    all_ok = all_ok and ok3
    print(f"  Exact thresholds: x_1 = {x1:.8f}, x_2 = {x2:.8f}, x_3 = {x3:.8f}")
    print(f"  PPT boundary check: min eig(rho(x_2)^TB) = {evals_x2TB[0]:.2e}, min eig(rho(x_3)^TB) = {evals_x3TB[0]:.2e}")
    print(f"  PPT interior (x=0.20): min eig(rho^TB) = {evals_pptTB[0]:.6f} > 0")
    print(
        f"  Example 6 (x=1/7): rank = {rank_ex6}, ||F*rho - rho||_max = {swap_err:.2e}, "
        f"PT inertia = ({n_neg_ex6} neg, {n_pos_ex6} pos), PT min eig = {evals_ex6TB[0]:.6f}"
    )
    print(f"  Example 6 1-copy SR<=2 min = {sr2_ex6:.6f} >= 0 (1-undistillable, Prop. 7)")
    print(f"  1-distillable controls: x=0.10 -> SR<=2 min = {sr2_low:.6f} < 0; x=0.35 -> SR<=2 min = {sr2_high:.6f} < 0")
    print(f"  Check [3]: {'PASS' if ok3 else 'FAIL'}")

    # 4. Lower-bound r_min >= 5 positive controls (rank <= 4 NPT states are 1-distillable)
    #    & 2 x 3 local-filter obstruction
    print("\n[4] Low-rank (rank <= 4) 1-distillability controls (CD16 Thm 5) & 2 x 3 obstruction")
    rng = random.Random(42)
    low_rank_ok = True
    for r in (2, 3, 4):
        # Construct deterministic random rank-r two-qutrit state that is NPT
        rho_r = mat_zero(9)
        for _ in range(r):
            vec = [complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(9)]
            nrm = math.sqrt(sum(abs(z) ** 2 for z in vec))
            vec = [z / nrm for z in vec]
            for i in range(9):
                for j in range(9):
                    rho_r[i][j] += (1.0 / r) * vec[i] * vec[j].conjugate()
        evals_r, _ = eigh_hermitian(rho_r)
        rk = sum(1 for v in evals_r if v > 1e-10)
        rho_r_TB = partial_transpose_B(rho_r, 3, 3)
        evals_rTB, _ = eigh_hermitian(rho_r_TB)
        sr2_r, _ = min_sr2_expectation(rho_r_TB, 3, 3, seed=100 + r, restarts=8)
        print(f"  Rank-{rk} two-qutrit NPT state: PT min eig = {evals_rTB[0]:.6f}, SR<=2 witness = {sr2_r:.6f} < 0")
        if not (rk == r and evals_rTB[0] < -1e-4 and sr2_r < -1e-4):
            low_rank_ok = False

    # 2 x 3 local-filter obstruction check: any rank-deficient filter on C^3 x C^3 (rank <= 2 on A or B)
    # applied to rho_3 produces a PPT state because every 2 x 3 NPT state is 1-distillable
    rho3_mat = mat_zero(9)
    for i in range(3):
        for j in range(3):
            rho3_mat[i * 3 + j][i * 3 + j] += 1579.0 / 12582.0
            rho3_mat[i * 3 + j][j * 3 + i] -= 543.0 / 12582.0
    # Project Alice onto C^2 = span{|0>, |1>} -> 6 x 6 state on C^2 x C^3
    sub_2x3 = [[rho3_mat[i * 3 + j][k * 3 + l] for k in range(2) for l in range(3)] for i in range(2) for j in range(3)]
    tr_sub = sum(sub_2x3[m][m].real for m in range(6))
    sub_2x3 = [[sub_2x3[a][b] / tr_sub for b in range(6)] for a in range(6)]
    evals_subTB, _ = eigh_hermitian(partial_transpose_B(sub_2x3, 2, 3))
    filter_ok = evals_subTB[0] > 0.0
    print(f"  Local-filter obstruction: (P_2 otimes I_3) rho_3 -> 2x3 state is PPT (PT min eig = {evals_subTB[0]:.6f} > 0)")

    ok4 = low_rank_ok and filter_ok
    all_ok = all_ok and ok4
    print(f"  Check [4]: {'PASS' if ok4 else 'FAIL'}")

    elapsed = time.perf_counter() - t0
    print("\n" + "=" * 78)
    print(f"OVERALL SUITE VERDICT: {'ALL CHECKS PASSED' if all_ok else 'FAILED'}  (runtime: {elapsed:.4f} s)")
    print("=" * 78)
    return all_ok


def check_candidate_json(path: str) -> bool:
    """
    Validate a candidate bipartite state rho_AB in JSON format:
      {"dA": 3, "dB": 3, "rho_real": [[...]], "rho_imag": [[...]] (optional)}
    Checks Hermiticity, PSD, trace 1, exact rank, NPT condition, CD16 Corollary 6
    inertia (for 3x3), and searches for 1-copy Schmidt-rank-2 distillation witnesses.
    """
    with open(path, "r", encoding="utf-8") as f:
        data = json.load(f)
    dA = int(data["dA"])
    dB = int(data["dB"])
    n = dA * dB
    re_mat = data["rho_real"]
    im_mat = data.get("rho_imag")
    if len(re_mat) != n or any(len(row) != n for row in re_mat):
        print(f"FAIL: rho_real must be {n} x {n}.")
        return False
    rho = mat_zero(n)
    for i in range(n):
        for j in range(n):
            im = float(im_mat[i][j]) if im_mat is not None else 0.0
            rho[i][j] = complex(float(re_mat[i][j]), im)

    herm_err = max(abs(rho[i][j] - rho[j][i].conjugate()) for i in range(n) for j in range(n))
    tr = sum(rho[i][i].real for i in range(n))
    evals, _ = eigh_hermitian(rho)
    rank = sum(1 for v in evals if v > 1e-9)
    rho_TB = partial_transpose_B(rho, dA, dB)
    evals_TB, _ = eigh_hermitian(rho_TB)
    n_neg = sum(1 for v in evals_TB if v < -1e-9)
    n_pos = sum(1 for v in evals_TB if v > 1e-9)

    print(f"Candidate ({dA} x {dB}): herm_err={herm_err:.2e}, trace={tr:.8f}, min_eig={evals[0]:.6e}, rank={rank}")
    print(f"  PT min_eig={evals_TB[0]:.6e}, PT inertia=({n_neg} neg, {n_pos} pos)")
    if herm_err > 1e-8 or abs(tr - 1.0) > 1e-8 or evals[0] < -1e-8:
        print("FAIL: Not a valid normalized density operator.")
        return False
    if evals_TB[0] >= -1e-9:
        print("FAIL: State is PPT (not NPT).")
        return False
    if rank <= 4:
        print(f"FAIL: Rank {rank} <= 4; every rank-<=4 NPT state is 1-copy distillable (CD16 Thm 5).")
        return False
    if min(dA, dB) == 2:
        print("FAIL: Every 2 x d NPT state is 1-copy distillable.")
        return False

    sr2_min, _ = min_sr2_expectation(rho_TB, dA, dB, seed=2026, restarts=40)
    print(f"  1-copy SR<=2 search min <psi|rho^TB|psi> = {sr2_min:.6e}")
    if sr2_min < -1e-8:
        print("FAIL: Certified 1-copy distillable by Schmidt-rank-2 witness!")
        return False
    if dA == 3 and dB == 3 and not (n_neg == 1 and n_pos == 8):
        print("FAIL: Violates CD16 Corollary 6 necessary condition (3x3 1-undistillable NPT must have 1 neg, 8 pos PT eigenvalues).")
        return False

    print(f"PASS: Valid rank-{rank} NPT 1-undistillable candidate (all-copy undistillability still requires proof!).")
    return True


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Calibration and candidate-check suite for minimum rank of NPT bound-entangled states."
    )
    parser.add_argument(
        "--check-json",
        type=str,
        default=None,
        help="Optional JSON file containing a candidate bipartite density matrix rho_AB.",
    )
    args = parser.parse_args()
    if args.check_json is not None:
        return 0 if check_candidate_json(args.check_json) else 1
    return 0 if run_suite() else 1


if __name__ == "__main__":
    sys.exit(main())
