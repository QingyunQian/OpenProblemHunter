#!/usr/bin/env python3
"""Deterministic calibration and verification suite for:
Uniformly efficient HSW pretty-good decoding (QIQCOP op_2c9c3abb0983004c).

Pure Python 3 standard library implementation (no external dependencies).
Verifies:
  1. Single-letter Holevo information chi(N, p) vs. single-copy accessible
     information I_acc(N, p) on canonical non-commuting pure-state and
     mixed-state classical-quantum channel ensembles.
  2. Exact finite-blocklength (n = 2, 3, 4) HSW typical-projector detection
     operators Gamma_{m,n} = Pi_bar Pi_{m} Pi_bar, aggregate operator G_n,
     Moore-Penrose square-root (pretty-good) POVM Lambda_{m,n}, POVM
     positivity/completeness, support rank deficiency, Hayashi-Nagaoka
     operator inequality, and Barnum-Knill optimality benchmark.
  3. Asymptotic complexity barrier of generic Petz/PGM algorithms
     (Gilyen-Lloyd-Marvian-Quek-Wilde 2022, PRL 128, 220502, Thm. 1 & Eq. 21)
     versus the succinct poly(n, log M_n, log(1/eps)) target.
  4. Threshold-regularized pseudoinverse approximation error Delta_n(tau)
     (calibrating Behera-Granda Arango-Sergioli-Giuntini 2026, arXiv:2606.13150v1).
  5. Deterministic candidate verifier (--check-json) with positive and
     negative controls.
"""

from __future__ import annotations

import argparse
import cmath
import json
import math
import sys
import time
from typing import Dict, List, Sequence, Tuple

Complex = complex
Matrix = List[List[Complex]]


# ---------------------------------------------------------------------------
# Exact dense complex matrix primitives (pure standard library)
# ---------------------------------------------------------------------------

def mat_zeros(n: int) -> Matrix:
    return [[0j for _ in range(n)] for _ in range(n)]


def mat_eye(n: int) -> Matrix:
    m = mat_zeros(n)
    for i in range(n):
        m[i][i] = 1.0 + 0j
    return m


def mat_add(a: Matrix, b: Matrix, alpha: Complex = 1.0, beta: Complex = 1.0) -> Matrix:
    n = len(a)
    return [[alpha * a[i][j] + beta * b[i][j] for j in range(n)] for i in range(n)]


def mat_scale(a: Matrix, s: Complex) -> Matrix:
    n = len(a)
    return [[s * a[i][j] for j in range(n)] for i in range(n)]


def mat_mul(a: Matrix, b: Matrix) -> Matrix:
    n = len(a)
    out = mat_zeros(n)
    for i in range(n):
        ai = a[i]
        oi = out[i]
        for k in range(n):
            aik = ai[k]
            if aik == 0j:
                continue
            bk = b[k]
            for j in range(n):
                oi[j] += aik * bk[j]
    return out


def mat_dag(a: Matrix) -> Matrix:
    n = len(a)
    return [[a[j][i].conjugate() for j in range(n)] for i in range(n)]


def mat_trace(a: Matrix) -> Complex:
    return sum(a[i][i] for i in range(len(a)))


def mat_tr_prod(a: Matrix, b: Matrix) -> Complex:
    n = len(a)
    total = 0j
    for i in range(n):
        ai = a[i]
        for j in range(n):
            total += ai[j] * b[j][i]
    return total


def mat_frob_norm(a: Matrix) -> float:
    return math.sqrt(sum((x.real * x.real + x.imag * x.imag) for row in a for x in row))


def mat_kron(a: Matrix, b: Matrix) -> Matrix:
    na, nb = len(a), len(b)
    out = mat_zeros(na * nb)
    for ia in range(na):
        for ja in range(na):
            val = a[ia][ja]
            if val == 0j:
                continue
            r0, c0 = ia * nb, ja * nb
            for ib in range(nb):
                for jb in range(nb):
                    out[r0 + ib][c0 + jb] = val * b[ib][jb]
    return out


def mat_kron_list(mats: Sequence[Matrix]) -> Matrix:
    res = mats[0]
    for m in mats[1:]:
        res = mat_kron(res, m)
    return res


def outer_ket(ket: Sequence[Complex]) -> Matrix:
    n = len(ket)
    return [[ket[i] * ket[j].conjugate() for j in range(n)] for i in range(n)]


def hermitian_eigh(a: Matrix, tol: float = 1e-14, max_sweeps: int = 80) -> Tuple[List[float], Matrix]:
    """Jacobi eigensolver for small Hermitian matrices.

    Returns (eigenvalues_ascending, U) such that A = U diag(evals) U^dag.
    """
    n = len(a)
    h = [[0.5 * (a[i][j] + a[j][i].conjugate()) for j in range(n)] for i in range(n)]
    u = mat_eye(n)
    for _ in range(max_sweeps):
        max_off = 0.0
        for p in range(n):
            for q in range(p + 1, n):
                hpq = h[p][q]
                mag = abs(hpq)
                if mag > max_off:
                    max_off = mag
                if mag <= tol:
                    continue
                phase = hpq / mag  # |phase| = 1
                hpp = h[p][p].real
                hqq = h[q][q].real
                tau = (hqq - hpp) / (2.0 * mag)
                if tau >= 0.0:
                    t = 1.0 / (tau + math.sqrt(1.0 + tau * tau))
                else:
                    t = -1.0 / (-tau + math.sqrt(1.0 + tau * tau))
                c = 1.0 / math.sqrt(1.0 + t * t)
                s = t * c
                # Similarity transform with G acting on (p, q):
                # G_{pp}=c, G_{qq}=c, G_{pq}=s*phase, G_{qp}=-s*conj(phase)
                sp = s * phase
                spc = s * phase.conjugate()
                for k in range(n):
                    if k == p or k == q:
                        continue
                    hkp = h[k][p]
                    hkq = h[k][q]
                    new_kp = c * hkp - spc * hkq
                    new_kq = sp * hkp + c * hkq
                    h[k][p] = new_kp
                    h[p][k] = new_kp.conjugate()
                    h[k][q] = new_kq
                    h[q][k] = new_kq.conjugate()
                h[p][p] = complex(hpp - t * mag, 0.0)
                h[q][q] = complex(hqq + t * mag, 0.0)
                h[p][q] = 0j
                h[q][p] = 0j
                for k in range(n):
                    ukp = u[k][p]
                    ukq = u[k][q]
                    u[k][p] = c * ukp - spc * ukq
                    u[k][q] = sp * ukp + c * ukq
        if max_off <= tol:
            break
    evals = [h[i][i].real for i in range(n)]
    order = sorted(range(n), key=lambda i: evals[i])
    evals_sorted = [evals[i] for i in order]
    u_sorted = [[u[r][order[c]] for c in range(n)] for r in range(n)]
    return evals_sorted, u_sorted


def mat_func_hermitian(a: Matrix, fn) -> Matrix:
    evals, u = hermitian_eigh(a)
    n = len(a)
    fvals = [fn(ev) for ev in evals]
    out = mat_zeros(n)
    for k in range(n):
        fk = fvals[k]
        if fk == 0.0:
            continue
        for i in range(n):
            uik = u[i][k] * fk
            if uik == 0j:
                continue
            for j in range(n):
                out[i][j] += uik * u[j][k].conjugate()
    return out


def h2(p: float) -> float:
    if p <= 0.0 or p >= 1.0:
        return 0.0
    return -p * math.log2(p) - (1.0 - p) * math.log2(1.0 - p)


def vn_entropy(rho: Matrix) -> float:
    evals, _ = hermitian_eigh(rho)
    return -sum(ev * math.log2(ev) for ev in evals if ev > 1e-15)


# ---------------------------------------------------------------------------
# Typicality projectors and HSW square-root measurement
# ---------------------------------------------------------------------------

def weak_typical_projector(rho: Matrix, n_copies: int, delta: float) -> Tuple[Matrix, float, int]:
    """Weakly delta-typical projector Pi_{rho, delta}^{(n)} of rho^{otimes n}."""
    evals, u = hermitian_eigh(rho)
    d = len(rho)
    s_rho = -sum(ev * math.log2(ev) for ev in evals if ev > 1e-15)
    low = 2.0 ** (-n_copies * (s_rho + delta))
    high = 2.0 ** (-n_copies * (s_rho - delta))
    dim = d ** n_copies

    # Eigenvalues and eigenvectors of rho^{otimes n} are tensor products
    u_n = mat_kron_list([u] * n_copies)
    diag_mask = [0.0] * dim
    rank = 0
    for idx in range(dim):
        tmp = idx
        prod = 1.0
        for _ in range(n_copies):
            prod *= evals[tmp % d]
            tmp //= d
        if prod > 0.0 and (low - 1e-15 <= prod <= high + 1e-15):
            diag_mask[idx] = 1.0
            rank += 1

    proj = mat_zeros(dim)
    for k in range(dim):
        if diag_mask[k] == 0.0:
            continue
        for i in range(dim):
            uik = u_n[i][k]
            if uik == 0j:
                continue
            for j in range(dim):
                proj[i][j] += uik * u_n[j][k].conjugate()
    return proj, s_rho, rank


def cond_typical_projector(
    word: Sequence[int],
    letter_states: Sequence[Matrix],
    delta: float,
) -> Tuple[Matrix, int]:
    """Conditionally delta-typical projector for product state bigotimes_i sigma_{x_i}.

    Uses eigenvalue window | -1/n log2(prod_i lambda_{k_i|x_i}) - 1/n sum_i S(sigma_{x_i}) | <= delta.
    For pure-state outputs (S = 0), this reduces exactly to the rank-1 codeword projector.
    """
    n_copies = len(word)
    d = len(letter_states[0])
    eigs_per_pos = [hermitian_eigh(letter_states[x]) for x in word]
    entropies = [
        -sum(ev * math.log2(ev) for ev in evs if ev > 1e-15)
        for evs, _ in eigs_per_pos
    ]
    avg_s = sum(entropies) / n_copies
    low = 2.0 ** (-n_copies * (avg_s + delta))
    high = 2.0 ** (-n_copies * (avg_s - delta))
    dim = d ** n_copies

    u_n = mat_kron_list([u for _, u in eigs_per_pos])
    diag_mask = [0.0] * dim
    rank = 0
    for idx in range(dim):
        tmp = idx
        prod = 1.0
        # Match mat_kron_list order: rightmost factor varies fastest
        digits = [0] * n_copies
        for pos in range(n_copies - 1, -1, -1):
            digits[pos] = tmp % d
            tmp //= d
        for pos in range(n_copies):
            prod *= eigs_per_pos[pos][0][digits[pos]]
        if prod > 0.0 and (low - 1e-15 <= prod <= high + 1e-15):
            diag_mask[idx] = 1.0
            rank += 1

    proj = mat_zeros(dim)
    for k in range(dim):
        if diag_mask[k] == 0.0:
            continue
        for i in range(dim):
            uik = u_n[i][k]
            if uik == 0j:
                continue
            for j in range(dim):
                proj[i][j] += uik * u_n[j][k].conjugate()
    return proj, rank


def build_hsw_pgm(
    gammas: Sequence[Matrix],
    tau: float = 1e-12,
) -> Tuple[List[Matrix], Matrix, List[float]]:
    """Build threshold-regularized HSW square-root POVM {Lambda_0, Lambda_1, ..., Lambda_M}."""
    dim = len(gammas[0])
    g_mat = mat_zeros(dim)
    for gm in gammas:
        g_mat = mat_add(g_mat, gm)
    evals, _ = hermitian_eigh(g_mat)
    g_inv_half = mat_func_hermitian(g_mat, lambda ev: (ev ** -0.5) if ev > tau else 0.0)
    povm_m: List[Matrix] = []
    sum_m = mat_zeros(dim)
    for gm in gammas:
        lam = mat_mul(mat_mul(g_inv_half, gm), g_inv_half)
        povm_m.append(lam)
        sum_m = mat_add(sum_m, lam)
    lam_0 = mat_add(mat_eye(dim), sum_m, 1.0, -1.0)
    return [lam_0] + povm_m, g_mat, evals


def eval_avg_error_and_tvd(
    rhos: Sequence[Matrix],
    povm_ideal: Sequence[Matrix],
    povm_approx: Sequence[Matrix],
) -> Tuple[float, float, float]:
    """Compute ideal avg error, approx avg error, and average TVD Delta_n."""
    m_cnt = len(rhos)
    err_ideal = 0.0
    err_approx = 0.0
    delta_n = 0.0
    for m_idx in range(m_cnt):
        rho = rhos[m_idx]
        p_ok_ideal = mat_tr_prod(povm_ideal[m_idx + 1], rho).real
        p_ok_approx = mat_tr_prod(povm_approx[m_idx + 1], rho).real
        err_ideal += 1.0 - p_ok_ideal
        err_approx += 1.0 - p_ok_approx
        tvd_m = 0.0
        for j in range(m_cnt + 1):
            p1 = mat_tr_prod(povm_ideal[j], rho).real
            p2 = mat_tr_prod(povm_approx[j], rho).real
            tvd_m += abs(p2 - p1)
        delta_n += 0.5 * tvd_m
    return err_ideal / m_cnt, err_approx / m_cnt, delta_n / m_cnt


# ---------------------------------------------------------------------------
# Calibration benchmarks
# ---------------------------------------------------------------------------

def run_benchmark_1() -> None:
    print("[1] Single-letter Holevo information vs. single-copy accessible information")
    for label, theta in [("pi/6", math.pi / 6), ("pi/4", math.pi / 4), ("pi/3", math.pi / 3), ("2pi/5", 2 * math.pi / 5)]:
        ket0 = [complex(math.cos(theta / 2.0), 0.0), complex(math.sin(theta / 2.0), 0.0)]
        ket1 = [complex(math.cos(theta / 2.0), 0.0), complex(-math.sin(theta / 2.0), 0.0)]
        r0, r1 = outer_ket(ket0), outer_ket(ket1)
        rbar = mat_add(r0, r1, 0.5, 0.5)
        chi_num = vn_entropy(rbar) - 0.5 * (vn_entropy(r0) + vn_entropy(r1))
        chi_exact = h2(0.5 * (1.0 + math.cos(theta)))
        i_acc = 1.0 - h2(0.5 * (1.0 - math.sin(theta)))
        assert abs(chi_num - chi_exact) < 1e-13
        assert chi_exact > i_acc + 1e-6
        print(
            f"  Pure binary cq (theta={label:5s}, overlap={math.cos(theta):.4f}): "
            f"chi={chi_exact:.6f} bits, I_acc={i_acc:.6f} bits, collective gap={chi_exact - i_acc:.6f} bits"
        )

    # Mixed-state qubit depolarizing channel D_p(rho) = (1-p)rho + p I/2 on non-orthogonal {|0>, |+>}
    p_dep = 0.20
    s0 = [[1.0 - p_dep / 2.0, 0j], [0j, p_dep / 2.0]]
    sp = [[0.5, 0.5 * (1.0 - p_dep)], [0.5 * (1.0 - p_dep), 0.5]]
    sbar = mat_add(s0, sp, 0.5, 0.5)
    chi_mix = vn_entropy(sbar) - 0.5 * (vn_entropy(s0) + vn_entropy(sp))
    # Helstrom discrimination error for equiprobable s0, sp
    diff = mat_add(s0, sp, 0.5, -0.5)
    deigs, _ = hermitian_eigh(diff)
    p_err_hel = 0.5 * (1.0 - sum(abs(ev) for ev in deigs))
    i_acc_hel = 1.0 - h2(p_err_hel)
    assert chi_mix > i_acc_hel
    print(
        f"  Depolarizing (p=0.20) on {{|0>,|+>}}: "
        f"chi={chi_mix:.6f} bits, S(rho_bar)={vn_entropy(sbar):.6f}, "
        f"Helstrom p_err={p_err_hel:.6f}, I_acc(Helstrom)={i_acc_hel:.6f} bits"
    )
    print("  PASS: strict collective-decoding advantage calibrated across pure and mixed ensembles.\n")


def run_benchmark_2() -> Tuple[List[Matrix], List[Matrix], List[Matrix], List[float]]:
    print("[2] Exact finite-blocklength HSW typical-projector square-root POVM & Hayashi-Nagaoka check")
    theta = math.pi / 3.0  # overlap = 0.5, chi = h2(3/4) = 0.811278 bits
    ket0 = [complex(math.cos(theta / 2.0), 0.0), complex(math.sin(theta / 2.0), 0.0)]
    ket1 = [complex(math.cos(theta / 2.0), 0.0), complex(-math.sin(theta / 2.0), 0.0)]
    letter_states = [outer_ket(ket0), outer_ket(ket1)]
    rbar = mat_add(letter_states[0], letter_states[1], 0.5, 0.5)

    configs = [
        (2, [(0, 0), (1, 1)], 0.55),
        (3, [(0, 0, 0), (0, 1, 1), (1, 0, 1), (1, 1, 0)], 0.55),
        (4, [(0, 0, 0, 0), (0, 1, 1, 0), (1, 0, 1, 0), (1, 1, 0, 0), (0, 0, 1, 1), (1, 1, 1, 1)], 0.45),
    ]

    last_bundle = None
    for n_copies, codebook, delta in configs:
        pi_bar, s_bar, r_bar = weak_typical_projector(rbar, n_copies, delta)
        rhos = [mat_kron_list([letter_states[x] for x in w]) for w in codebook]
        gammas = []
        for w in codebook:
            pi_m, _ = cond_typical_projector(w, letter_states, delta)
            gammas.append(mat_mul(mat_mul(pi_bar, pi_m), pi_bar))
        povm, g_mat, g_evals = build_hsw_pgm(gammas, tau=1e-12)
        dim = 2 ** n_copies

        # Verify completeness and PSD
        s_all = mat_zeros(dim)
        min_ev = 1e9
        for op in povm:
            s_all = mat_add(s_all, op)
            evs, _ = hermitian_eigh(op)
            min_ev = min(min_ev, evs[0])
        comp_err = mat_frob_norm(mat_add(s_all, mat_eye(dim), 1.0, -1.0))
        assert comp_err < 1e-12, f"POVM completeness error {comp_err}"
        assert min_ev > -1e-12, f"POVM min eigenvalue {min_ev}"

        # Verify Jacobi spectral reconstruction accuracy on G_n
        evals_chk, u_chk = hermitian_eigh(g_mat)
        recon = mat_zeros(dim)
        for k_i in range(dim):
            ev_k = evals_chk[k_i]
            for r_i in range(dim):
                urk = u_chk[r_i][k_i] * ev_k
                for c_i in range(dim):
                    recon[r_i][c_i] += urk * u_chk[c_i][k_i].conjugate()
        recon_err = mat_frob_norm(mat_add(recon, g_mat, 1.0, -1.0))
        assert recon_err < 1e-12, f"Spectral reconstruction error {recon_err}"

        # Rank deficiency and smallest nonzero eigenvalue of G_n
        nz_evals = [ev for ev in g_evals if ev > 1e-12]
        rank_g = len(nz_evals)
        lmin_nz = min(nz_evals)
        lmax = max(nz_evals)
        kappa_g = 1.0 / lmin_nz

        # Verify Hayashi-Nagaoka inequality for c in {0.5, 1.0, 2.0}
        # I - (S+T)^{-1/2} S (S+T)^{-1/2} <= (1+c)(I - S) + (2 + c + 1/c) T on supp(G_n)
        g_inv_half = mat_func_hermitian(g_mat, lambda ev: (ev ** -0.5) if ev > 1e-12 else 0.0)
        p_supp = mat_func_hermitian(g_mat, lambda ev: 1.0 if ev > 1e-12 else 0.0)
        hn_min_margin = 1e9
        hn_err_bound = 0.0
        for m_idx, gm in enumerate(gammas):
            t_mat = mat_add(g_mat, gm, 1.0, -1.0)
            lhs = mat_add(p_supp, povm[m_idx + 1], 1.0, -1.0)
            for c_val in (0.5, 1.0, 2.0):
                rhs = mat_add(
                    mat_add(mat_eye(dim), gm, 1.0, -1.0),
                    t_mat,
                    1.0 + c_val,
                    2.0 + c_val + 1.0 / c_val,
                )
                slack = mat_add(rhs, lhs, 1.0, -1.0)
                evs_s, _ = hermitian_eigh(slack)
                hn_min_margin = min(hn_min_margin, evs_s[0])
            # c = 1 Hayashi-Nagaoka error bound: 2 Tr[(I - Gamma_m) rho_m] + 4 sum_{m'!=m} Tr[Gamma_{m'} rho_m]
            b_m = 2.0 * mat_tr_prod(mat_add(mat_eye(dim), gm, 1.0, -1.0), rhos[m_idx]).real
            b_m += 4.0 * mat_tr_prod(t_mat, rhos[m_idx]).real
            hn_err_bound += b_m
        hn_err_bound /= len(codebook)
        assert hn_min_margin > -1e-11, f"HN violation {hn_min_margin}"

        avg_err, _, _ = eval_avg_error_and_tvd(rhos, povm, povm)
        p_succ = 1.0 - avg_err
        # Check Barnum-Knill sanity bound on the unprojected raw-state PGM as well
        raw_povm, _, _ = build_hsw_pgm(rhos, tau=1e-12)
        raw_err, _, _ = eval_avg_error_and_tvd(rhos, raw_povm, raw_povm)
        rate_n = math.log2(len(codebook)) / n_copies
        print(
            f"  n={n_copies}, M={len(codebook)} (R={rate_n:.3f}), dim={dim}, rank(Pi_bar)={r_bar}, "
            f"rank(G_n)={rank_g}/{dim}, lam_min^+(G_n)={lmin_nz:.6f}, lam_max={lmax:.6f}, "
            f"kappa={kappa_g:.4f}"
        )
        print(
            f"    avg_err(HSW-PGM)={avg_err:.6f} (p_succ={p_succ:.6f}), "
            f"HN_bound(c=1)={hn_err_bound:.6f}, raw_PGM_err={raw_err:.6f}, "
            f"POVM_comp_err={comp_err:.2e}, HN_min_eig={hn_min_margin:.2e}"
        )
        assert avg_err <= hn_err_bound + 1e-12
        last_bundle = (rhos, gammas, povm, g_evals)

    print("  PASS: exact HSW square-root POVM, completeness, rank deficiency, and Hayashi-Nagaoka verified.\n")
    assert last_bundle is not None
    return last_bundle


def run_benchmark_3() -> None:
    print("[3] Asymptotic complexity barrier: Gilyen et al. (PRL 128, 220502, Thm. 1) vs. succinct target")
    theta = math.pi / 3.0
    s_bar = h2(0.5 * (1.0 + math.cos(theta)))  # 0.8112781244591328
    rate = 0.50
    delta = 0.05
    eps = 1e-3
    assert rate < s_bar - 2 * delta
    print(f"  Ensemble: binary pure-state (theta=pi/3), chi=S(rho_bar)={s_bar:.6f} bits, R={rate:.2f}, delta={delta:.2f}")
    for n in (10, 20, 40, 80, 100):
        m_n = int(2 ** (n * rate))
        d_typ = 2.0 ** (n * (s_bar + delta))
        # Gilyen et al. (2022) Eq. (21): d_E = |X| = M_n, typical eigenvalue scale ~ 2^{n(S+delta)} / M_n or >= 1
        d_e = float(m_n)
        sqrt_de = math.sqrt(d_e)
        # In the generic PGM specialization of Theorem 1, query cost scales at least as sqrt(d_E)
        # (and black-box search lower bound gives Omega(d_E^{1/2-alpha} kappa^alpha) for alpha in [0, 1/2])
        poly_input_len = n + math.log2(m_n) + math.log2(1.0 / eps)
        ratio = sqrt_de / poly_input_len
        print(
            f"  n={n:3d}: M_n=2^{n*rate:4.1f} ({m_n:.3e}), dim(Pi_bar)~{d_typ:.3e}, "
            f"sqrt(d_E)={sqrt_de:.3e}, succinct_len={poly_input_len:6.2f}, "
            f"sqrt(d_E)/len={ratio:.3e}"
        )
    assert math.sqrt(2 ** (100 * rate)) > 1e7
    print("  PASS: exponential gap between generic Petz/PGM sqrt(M_n) scaling and poly(n, log M_n, log(1/eps)) calibrated.\n")


def run_benchmark_4(
    rhos: Sequence[Matrix],
    gammas: Sequence[Matrix],
    povm_ideal: Sequence[Matrix],
    g_evals: Sequence[float],
) -> None:
    print("[4] Threshold-regularized pseudoinverse approximation error Delta_n(tau) (n=4, M=6 instance)")
    nz_evals = sorted(ev for ev in g_evals if ev > 1e-12)
    print(f"  Nonzero eigenvalues of G_4: {[round(ev, 6) for ev in nz_evals]}")
    thresholds = [1e-12, 0.50, 0.60, 0.75, 0.90, 2.50]
    prev_delta = -1.0
    for tau in thresholds:
        povm_tau, _, _ = build_hsw_pgm(gammas, tau=tau)
        err_id, err_ap, delta_n = eval_avg_error_and_tvd(rhos, povm_ideal, povm_tau)
        kept = sum(1 for ev in nz_evals if ev > tau)
        fail_prob = sum(mat_tr_prod(povm_tau[0], rho).real for rho in rhos) / len(rhos)
        print(
            f"  tau={tau:7.4g}: kept_eigs={kept}/{len(nz_evals)}, "
            f"Delta_n={delta_n:.6f}, avg_err={err_ap:.6f} (ideal={err_id:.6f}), avg_fail={fail_prob:.6f}"
        )
        if tau <= 1e-12:
            assert delta_n < 1e-13
        if tau > max(nz_evals):
            assert abs(fail_prob - 1.0) < 1e-12
        prev_delta = delta_n
    assert prev_delta > 0.5
    print("  PASS: exact support-aware recovery at tau->0 and threshold-induced TVD breakdown verified.\n")


def verify_candidate_payload(payload: Dict) -> Tuple[bool, str]:
    """Validate a candidate decoder POVM against exact HSW square-root measurement."""
    def parse_mat(raw) -> Matrix:
        return [[complex(x[0], x[1]) if isinstance(x, list) else complex(x, 0.0) for x in row] for row in raw]

    rhos = [parse_mat(m) for m in payload["rhos"]]
    gammas = [parse_mat(m) for m in payload["gammas"]]
    cand = [parse_mat(m) for m in payload["candidate_povm"]]
    eps = float(payload["epsilon"])
    m_cnt = len(rhos)
    dim = len(rhos[0])
    if len(gammas) != m_cnt or len(cand) != m_cnt + 1:
        return False, "Mismatched number of codewords, detection operators, or POVM elements."
    # Check POVM positivity and completeness
    s_all = mat_zeros(dim)
    for j, op in enumerate(cand):
        herm_err = mat_frob_norm(mat_add(op, mat_dag(op), 1.0, -1.0))
        if herm_err > 1e-9:
            return False, f"POVM element {j} is not Hermitian (err={herm_err:.2e})."
        evs, _ = hermitian_eigh(op)
        if evs[0] < -1e-9:
            return False, f"POVM element {j} is not PSD (min_eig={evs[0]:.2e})."
        s_all = mat_add(s_all, op)
    comp_err = mat_frob_norm(mat_add(s_all, mat_eye(dim), 1.0, -1.0))
    if comp_err > 1e-9:
        return False, f"POVM does not sum to identity (err={comp_err:.2e})."
    povm_ideal, _, _ = build_hsw_pgm(gammas, tau=1e-12)
    err_id, err_ap, delta_n = eval_avg_error_and_tvd(rhos, povm_ideal, cand)
    ok = delta_n <= eps + 1e-12
    msg = f"Delta_n={delta_n:.6e} (eps={eps:.6e}), ideal_err={err_id:.6f}, cand_err={err_ap:.6f}"
    return ok, msg


def run_benchmark_5(rhos: Sequence[Matrix], gammas: Sequence[Matrix], povm_ideal: Sequence[Matrix]) -> None:
    print("[5] Candidate verifier self-tests (positive and negative controls)")
    def encode_mat(m: Matrix):
        return [[[x.real, x.imag] for x in row] for row in m]

    # Positive control: exact HSW square-root POVM
    pos = {
        "rhos": [encode_mat(m) for m in rhos],
        "gammas": [encode_mat(m) for m in gammas],
        "candidate_povm": [encode_mat(m) for m in povm_ideal],
        "epsilon": 1e-6,
    }
    ok_pos, msg_pos = verify_candidate_payload(pos)
    assert ok_pos, f"Positive control failed: {msg_pos}"
    print(f"  Positive control (exact HSW-PGM): PASS ({msg_pos})")

    # Negative control 1: trivial failure POVM (Lambda_0 = I, others = 0)
    dim = len(rhos[0])
    triv = [mat_eye(dim)] + [mat_zeros(dim) for _ in rhos]
    neg1 = {
        "rhos": pos["rhos"],
        "gammas": pos["gammas"],
        "candidate_povm": [encode_mat(m) for m in triv],
        "epsilon": 0.05,
    }
    ok_neg1, msg_neg1 = verify_candidate_payload(neg1)
    assert not ok_neg1, f"Negative control 1 unexpectedly passed: {msg_neg1}"
    print(f"  Negative control 1 (trivial fail POVM): REJECTED as expected ({msg_neg1})")

    # Negative control 2: invalid non-complete POVM
    bad = [mat_scale(op, 0.5) for op in povm_ideal]
    neg2 = {
        "rhos": pos["rhos"],
        "gammas": pos["gammas"],
        "candidate_povm": [encode_mat(m) for m in bad],
        "epsilon": 0.5,
    }
    ok_neg2, msg_neg2 = verify_candidate_payload(neg2)
    assert not ok_neg2, f"Negative control 2 unexpectedly passed: {msg_neg2}"
    print(f"  Negative control 2 (incomplete POVM): REJECTED as expected ({msg_neg2})\n")


def main() -> int:
    parser = argparse.ArgumentParser(description="HSW pretty-good decoding calibration and verifier.")
    parser.add_argument("--check-json", type=str, default=None, help="Path to candidate JSON file.")
    args = parser.parse_args()

    t0 = time.perf_counter()
    if args.check_json is not None:
        with open(args.check_json, "r", encoding="utf-8") as fh:
            payload = json.load(fh)
        ok, msg = verify_candidate_payload(payload)
        print(("PASS: " if ok else "FAIL: ") + msg)
        return 0 if ok else 1

    print("=== Uniformly Efficient HSW Pretty-Good Decoding: Calibration Suite ===\n")
    run_benchmark_1()
    rhos, gammas, povm_ideal, g_evals = run_benchmark_2()
    run_benchmark_3()
    run_benchmark_4(rhos, gammas, povm_ideal, g_evals)
    run_benchmark_5(rhos, gammas, povm_ideal)
    elapsed = time.perf_counter() - t0
    print(f"ALL 5 CALIBRATION CHECKS PASSED in {elapsed:.4f} s.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
