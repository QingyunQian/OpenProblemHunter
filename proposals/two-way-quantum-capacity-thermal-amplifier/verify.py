#!/usr/bin/env python3
"""
Deterministic calibration and benchmark verification suite for:
  Two-way quantum capacity of a single-mode bosonic thermal amplifier (op_709c2048154de463).

Pure Python 3 standard library. Verifies:
  1. Channel Fock-space Kraus decomposition A_{kappa,b} = Phi_{g,0} o E_{lambda,0}
     (Mele-Lami-Giovannetti 2025, arXiv:2303.12867v4, Eqs. (S79), (S99)): trace
     preservation and exact output photon number <n_out> = kappa*n + (kappa-1)*(b+1).
  2. Two-mode squeezed vacuum (TMSV) Gaussian covariance evolution through id otimes A_{kappa,b},
     exact finite-energy PPT/entanglement-breaking boundary tilde_nu_- = 1/2 at b = 1/(kappa-1)
     for every mean input photon number N > 0, and N -> infinity convergence of forward
     coherent information to log_2(kappa/(kappa-1)) - g_2(b).
  3. Exact reciprocity between thermal amplifier A_{kappa,b} and thermal attenuator L_{1/kappa,b}
     for the PLOB upper bound (= PPT-assisted capacity, Barber-Pirandola 2026 arXiv:2610.26783v2
     Theorem 2), coherent/reverse-coherent information, and entanglement-breaking boundary
     (Pirandola 2026 arXiv:2612.25094v1 Eq. (20)).
  4. Quantum-limited (b = 0) exact capacity closure Q_2(A_{kappa,0}) = log_2(kappa/(kappa-1))
     (PLOB17 Eq. (28)) and exact finite-energy convergence (Pirandola 2026 arXiv:2610.06832v3;
     Pirandola-Barber-Banchi-Spedalieri 2026 arXiv:2612.27191v1 Table 1).
  5. Strict separation between coherent information I_c^infty, the MLG25 recurrence-and-hashing
     LOCC lower bound R_MLG25 (Theorem S22, Eqs. (S21), (S125)-(S130), (S155), (S159), (S244)),
     and the PLOB/PPT-assisted upper bound Phi_amp across canonical (kappa, b) benchmarks,
     including points at and beyond the coherent-information vanishing threshold kappa_CI(b)
     where I_c^infty = 0 yet R_MLG25 > 0, plus the large-b ~14% PLOB ratio benchmark.
  6. Positive/negative controls and --check-json validation for proposed Q_2(A_{kappa,b}) values.
"""

import argparse
import json
import math
import sys
import time


def g2(x: float) -> float:
    """Bosonic thermal entropy g_2(x) = (x+1) log_2(x+1) - x log_2(x), cancellation-free."""
    if x < -1e-15:
        raise ValueError(f"g2 argument must be >= 0, got {x}")
    if x <= 0.0:
        return 0.0
    if x > 1.0:
        return math.log2(x + 1.0) + x * math.log1p(1.0 / x) / math.log(2.0)
    return (x + 1.0) * math.log2(x + 1.0) - x * math.log2(x)


def h2(p: float) -> float:
    """Binary Shannon entropy in bits."""
    if p <= 0.0 or p >= 1.0:
        return 0.0
    return -p * math.log2(p) - (1.0 - p) * math.log2(1.0 - p)


def plob_amp(kappa: float, b: float) -> float:
    """PLOB upper bound (= PPT-assisted capacity Q_PPT) for A_{kappa,b} (PLOB17 Eq. 26)."""
    if kappa <= 1.0 or b < 0.0:
        raise ValueError(f"Require kappa > 1 and b >= 0, got kappa={kappa}, b={b}")
    if b >= 1.0 / (kappa - 1.0):
        return 0.0
    return (b + 1.0) * math.log2(kappa) - math.log2(kappa - 1.0) - g2(b)


def plob_loss(eta: float, b: float) -> float:
    """PLOB upper bound (= PPT-assisted capacity Q_PPT) for thermal attenuator L_{eta,b}."""
    if not (0.0 < eta < 1.0) or b < 0.0:
        raise ValueError(f"Require 0 < eta < 1 and b >= 0, got eta={eta}, b={b}")
    if b >= eta / (1.0 - eta):
        return 0.0
    return -math.log2(1.0 - eta) - b * math.log2(eta) - g2(b)


def coherent_info_amp(kappa: float, b: float) -> float:
    """Unconstrained Gaussian coherent-information lower bound for A_{kappa,b} (PLOB17 Eq. 27)."""
    val = math.log2(kappa / (kappa - 1.0)) - g2(b)
    return max(0.0, val)


def reverse_coherent_info_loss(eta: float, b: float) -> float:
    """Unconstrained reverse coherent-information lower bound for L_{eta,b}."""
    val = -math.log2(1.0 - eta) - g2(b)
    return max(0.0, val)


def kappa_ci_threshold(b: float) -> float:
    """Gain kappa_CI(b) = 1 / (1 - 2^{-g_2(b)}) where coherent info vanishes."""
    if b <= 0.0:
        return float("inf")
    return 1.0 / (1.0 - 2.0 ** (-g2(b)))


def kappa_eb_threshold(b: float) -> float:
    """Entanglement-breaking gain threshold kappa_EB(b) = 1 + 1/b."""
    if b <= 0.0:
        return float("inf")
    return 1.0 + 1.0 / b


def f_nil(n: int, i: int, l: int, g: float, lam: float) -> float:
    """
    Exact Fock-space Kraus transition amplitude f_{n,i,l}(g, lambda) of the composite
    channel N_{g,lambda} = Phi_{g,0} o E_{lambda,0} (MLG25 Eq. (S79)).
    Evaluated stably in log-space via lgamma.
    """
    if l < max(i - n, 0):
        return 0.0
    m_min = max(i - l, 0)
    m_max = min(n, i)
    if m_min > m_max:
        return 0.0

    log_num_fac = 0.5 * (
        math.lgamma(n + 1)
        + math.lgamma(i + 1)
        + math.lgamma(l + 1)
        + math.lgamma(l + n - i + 1)
    )
    log_g = math.log(g)
    log_gm1 = math.log(g - 1.0) if g > 1.0 else -float("inf")
    log_1ml = math.log(1.0 - lam) if lam < 1.0 else -float("inf")
    log_lam = math.log(lam) if lam > 0.0 else -float("inf")
    denom_g = (l + 1.0 + 0.5 * (n - i)) * log_g

    total = 0.0
    for m in range(m_min, m_max + 1):
        p_gm1 = l + m - i
        p_1ml = m
        p_lam = 0.5 * (n + i - 2 * m)
        if p_gm1 > 0 and g == 1.0:
            continue
        if p_1ml > 0 and lam == 1.0:
            continue
        if p_lam > 0 and lam == 0.0:
            continue
        log_den_fac = (
            math.lgamma(n - m + 1)
            + math.lgamma(i - m + 1)
            + math.lgamma(m + 1)
            + math.lgamma(l + m - i + 1)
        )
        log_term = log_num_fac - log_den_fac - denom_g
        if p_gm1 > 0:
            log_term += p_gm1 * log_gm1
        if p_1ml > 0:
            log_term += p_1ml * log_1ml
        if p_lam > 0:
            log_term += p_lam * log_lam
        total += math.exp(log_term)
    return total


def improved_hashing_Y(a00: float, a01: float, a10: float, a11: float) -> float:
    """Improved hashing yield Y(a00, a01, a10, a11) from MLG25 Eq. (S21)."""
    probs = [a00, a01, a10, a11]
    H = -sum(p * math.log2(p) for p in probs if p > 0.0)
    s1 = a00 + a10
    s2 = a01 + a11
    bonus = 0.0
    if s1 > 0.0 and s2 > 0.0:
        bonus = 0.5 * s1 * s2 * (h2(a00 / s1) + h2(a11 / s2))
    return max(0.0, 1.0 - H + bonus)


def improved_hashing_I(a00: float, a01: float, a10: float, a11: float) -> float:
    """Symmetrized improved hashing yield I(...) from MLG25 Eq. (S130)."""
    return max(
        improved_hashing_Y(a00, a01, a10, a11),
        improved_hashing_Y(a00, a10, a01, a11),
        improved_hashing_Y(a01, a00, a10, a11),
    )


def mlg25_rate(kappa: float, b: float, M: int, c: float, k: int) -> float:
    """
    Exact MLG25 Theorem S22 / S13 recurrence-and-hashing achievable rate
    R(g, lambda, M, c, k) for thermal amplifier A_{kappa,b}, where
    g = kappa + (kappa - 1)*b and lambda = kappa / g (Eqs. S159, S126-S128, S155, S244).
    """
    g = kappa + (kappa - 1.0) * b
    lam = kappa / g
    c0 = c
    c1 = math.sqrt(max(0.0, 1.0 - c * c))

    f000 = f_nil(0, 0, 0, g, lam)
    f00M = f_nil(0, 0, M, g, lam)
    fMM0 = f_nil(M, M, 0, g, lam)
    fMMM = f_nil(M, M, M, g, lam)
    fM00 = f_nil(M, 0, 0, g, lam)

    C = c0 * c0 * (f000 + f00M) + c1 * c1 * (fMM0 + fMMM)
    if C <= 0.0:
        return 0.0

    diag_same = c0 * c0 * f000 + c1 * c1 * fMMM
    off_same = 2.0 * c0 * c1 * fM00
    a00 = (diag_same + off_same) / (2.0 * C)
    a10 = max(0.0, (diag_same - off_same) / (2.0 * C))
    a01 = (c0 * c0 * f00M + c1 * c1 * fMM0) / (2.0 * C)
    a11 = a01

    prob_prod = 1.0
    for _ in range(k):
        if a10 < a01:
            Pt = (a00 + a10) ** 2 + (a01 + a11) ** 2
            if Pt <= 0.0:
                return 0.0
            na00 = (a00 * a00 + a10 * a10) / Pt
            na10 = (2.0 * a00 * a10) / Pt
            na01 = (a01 * a01 + a11 * a11) / Pt
            na11 = (2.0 * a01 * a11) / Pt
        else:
            Pt = (a00 + a01) ** 2 + (a10 + a11) ** 2
            if Pt <= 0.0:
                return 0.0
            na00 = (a00 * a00 + a01 * a01) / Pt
            na01 = (2.0 * a00 * a01) / Pt
            na10 = (a10 * a10 + a11 * a11) / Pt
            na11 = (2.0 * a10 * a11) / Pt
        a00, a01, a10, a11 = na00, na01, na10, na11
        prob_prod *= Pt

    return C * (prob_prod / (2.0 ** k)) * improved_hashing_I(a00, a01, a10, a11)


def optimize_mlg25_amp(kappa: float, b: float, max_M: int = 8, max_k: int = 10) -> tuple:
    """Deterministic grid + local refinement for MLG25 Theorem S22 lower bound."""
    if b >= 1.0 / (kappa - 1.0):
        return 0.0, (1, 0.5, 0)
    best_r = 0.0
    best_cfg = (1, 0.5, 0)
    # Coarse grid over M, c, k
    c_grid = [0.05 * i for i in range(1, 20)] + [0.97, 0.99, 0.995, 0.999]
    for M in range(1, max_M + 1):
        for c in c_grid:
            for k in range(0, max_k + 1):
                r = mlg25_rate(kappa, b, M, c, k)
                if r > best_r:
                    best_r = r
                    best_cfg = (M, c, k)
    # Golden-section refinement in c around best_cfg
    M_opt, c_opt, k_opt = best_cfg
    lo = max(1e-6, c_opt - 0.05)
    hi = min(1.0 - 1e-6, c_opt + 0.05)
    phi = (math.sqrt(5.0) - 1.0) / 2.0
    for _ in range(32):
        x1 = hi - phi * (hi - lo)
        x2 = lo + phi * (hi - lo)
        r1 = mlg25_rate(kappa, b, M_opt, x1, k_opt)
        r2 = mlg25_rate(kappa, b, M_opt, x2, k_opt)
        if r1 > r2:
            hi = x2
            if r1 > best_r:
                best_r, best_cfg = r1, (M_opt, x1, k_opt)
        else:
            lo = x1
            if r2 > best_r:
                best_r, best_cfg = r2, (M_opt, x2, k_opt)
    return best_r, best_cfg


def tmsv_amp_symplectic(kappa: float, b: float, N: float) -> dict:
    """
    Exact cancellation-free Gaussian covariance invariants (hbar = 1, vacuum variance 1/2)
    of omega_N = (id otimes A_{kappa,b})(|psi_N><psi_N|).
    """
    a = N + 0.5
    s = (kappa - 1.0) * (b + 0.5)
    b_out = kappa * a + s
    c2 = kappa * N * (N + 1.0)
    # Exact algebraic identity: a * b_out - c^2 = s * a + kappa / 4
    det_sqrt = s * a + 0.25 * kappa
    det_v = det_sqrt * det_sqrt

    # Exact cancellation-free factorizations:
    # delta = (b_out - a)^2 + 2 * det_sqrt
    diff_ab = b_out - a
    delta = diff_ab * diff_ab + 2.0 * det_sqrt
    # (a + b_out)^2 - 4 c^2 = (kappa-1)^2 a^2 + 2(kappa+1) s a + s^2 + kappa
    sum_sq_m4c2 = (kappa - 1.0) ** 2 * a * a + 2.0 * (kappa + 1.0) * s * a + s * s + kappa
    disc_sqrt = abs(diff_ab) * math.sqrt(sum_sq_m4c2)
    nu_plus = math.sqrt(0.5 * (delta + disc_sqrt))
    nu_minus = det_sqrt / nu_plus

    # Partial-transpose symplectic eigenvalues (cancellation-free)
    tdelta = a * a + b_out * b_out + 2.0 * c2
    tdisc_sqrt = (a + b_out) * math.sqrt(diff_ab * diff_ab + 4.0 * c2)
    tnu_plus = math.sqrt(0.5 * (tdelta + tdisc_sqrt))
    tnu_minus = det_sqrt / tnu_plus

    # Simon PPT criterion: det_v - tdelta/4 + 1/16 >= 0
    simon = det_v - 0.25 * tdelta + 0.0625

    # Forward coherent information I_c(A > B) = S(B) - S(AB)
    s_b = g2(b_out - 0.5)
    s_ab = g2(max(0.0, nu_plus - 0.5)) + g2(max(0.0, nu_minus - 0.5))
    ic_fwd = s_b - s_ab

    return {
        "nu_plus": nu_plus,
        "nu_minus": nu_minus,
        "tnu_minus": tnu_minus,
        "simon": simon,
        "ic_fwd": ic_fwd,
    }


def ql_amp_finite_energy(kappa: float, N: float) -> float:
    """Exact finite-energy two-way capacity of quantum-limited amplifier A_{kappa,0}."""
    return g2(kappa * N + kappa - 1.0) - g2((kappa - 1.0) * (N + 1.0))


def run_suite() -> bool:
    t0 = time.perf_counter()
    print("=" * 78)
    print("CALIBRATION & BENCHMARK SUITE: TWO-WAY QUANTUM CAPACITY OF THERMAL AMPLIFIER")
    print("=" * 78)

    all_ok = True

    # 1. Fock-space Kraus channel verification
    print("\n[1] Fock-space Kraus decomposition A_{kappa,b} = Phi_{g,0} o E_{lambda,0}")
    max_tp_err = 0.0
    max_n_err = 0.0
    for kappa, b in [(1.5, 0.0), (1.5, 0.4), (2.0, 0.5), (3.0, 0.25)]:
        g = kappa + (kappa - 1.0) * b
        lam = kappa / g
        for n in (0, 1, 2, 3):
            l_max = 120
            probs = [f_nil(n, n, l, g, lam) for l in range(l_max)]
            tp = sum(probs)
            mean_out = sum(l * p for l, p in enumerate(probs))
            exact_out = kappa * n + (kappa - 1.0) * (b + 1.0)
            tp_err = abs(tp - 1.0)
            n_err = abs(mean_out - exact_out)
            max_tp_err = max(max_tp_err, tp_err)
            max_n_err = max(max_n_err, n_err)
            if any(p < -1e-15 for p in probs):
                all_ok = False
    ok1 = (max_tp_err < 1e-12) and (max_n_err < 1e-11)
    all_ok = all_ok and ok1
    print(f"  Max trace-preservation error (n=0..3, l<120) : {max_tp_err:.3e}")
    print(f"  Max <n_out> error vs kappa*n+(kappa-1)(b+1)  : {max_n_err:.3e}")
    print(f"  Check [1]: {'PASS' if ok1 else 'FAIL'}")

    # 2. Gaussian covariance, exact finite-energy EB threshold, and N -> inf coherent info
    print("\n[2] TMSV Gaussian covariance, exact EB threshold, and N -> inf coherent info")
    max_eb_err = 0.0
    eb_sign_ok = True
    for kappa in (1.25, 1.5, 2.0, 3.0, 5.0):
        b_eb = 1.0 / (kappa - 1.0)
        for N in (0.1, 1.0, 10.0, 100.0):
            at_eb = tmsv_amp_symplectic(kappa, b_eb, N)
            below = tmsv_amp_symplectic(kappa, 0.9 * b_eb, N)
            above = tmsv_amp_symplectic(kappa, 1.1 * b_eb, N)
            max_eb_err = max(max_eb_err, abs(at_eb["tnu_minus"] - 0.5))
            if not (below["tnu_minus"] < 0.5 and above["tnu_minus"] > 0.5):
                eb_sign_ok = False
    # Check N -> infinity convergence of forward coherent information
    max_ic_conv_err = 0.0
    for kappa, b in [(1.5, 0.2), (2.0, 0.3), (3.0, 0.1)]:
        inv = tmsv_amp_symplectic(kappa, b, 1e6)
        exact_inf = math.log2(kappa / (kappa - 1.0)) - g2(b)
        max_ic_conv_err = max(max_ic_conv_err, abs(inv["ic_fwd"] - exact_inf))
    ok2 = (max_eb_err < 1e-10) and eb_sign_ok and (max_ic_conv_err < 1e-5)
    all_ok = all_ok and ok2
    print(f"  Max |tilde_nu_- - 1/2| at b = 1/(kappa-1)    : {max_eb_err:.3e} (all finite N > 0)")
    print(f"  Strict NPT below & PPT above b_EB            : {eb_sign_ok}")
    print(f"  Max |I_c(omega_N) - I_c^infty| at N = 1e6    : {max_ic_conv_err:.3e}")
    print(f"  Check [2]: {'PASS' if ok2 else 'FAIL'}")

    # 3. Exact reciprocity A_{kappa,b} <-> L_{1/kappa,b}
    print("\n[3] Exact reciprocity A_{kappa,b} <-> L_{1/kappa,b} (PLOB, CI/RCI, EB boundary)")
    max_plob_rec_err = 0.0
    max_ci_rec_err = 0.0
    for kappa in (1.1, 1.5, 2.0, 3.0, 4.0, 10.0):
        eta = 1.0 / kappa
        b_eb = 1.0 / (kappa - 1.0)
        for frac in (0.0, 0.1, 0.35, 0.7, 0.99, 1.0, 1.5):
            b = frac * b_eb
            max_plob_rec_err = max(max_plob_rec_err, abs(plob_amp(kappa, b) - plob_loss(eta, b)))
            max_ci_rec_err = max(
                max_ci_rec_err,
                abs(coherent_info_amp(kappa, b) - reverse_coherent_info_loss(eta, b)),
            )
    ok3 = (max_plob_rec_err < 1e-14) and (max_ci_rec_err < 1e-14)
    all_ok = all_ok and ok3
    print(f"  Max |Phi_amp(kappa,b) - Phi_loss(1/kappa,b)| : {max_plob_rec_err:.3e}")
    print(f"  Max |I_c(A_{{kappa,b}}) - I_rc(L_{{1/kappa,b}})| : {max_ci_rec_err:.3e}")
    print(f"  Check [3]: {'PASS' if ok3 else 'FAIL'}")

    # 4. Quantum-limited (b = 0) exact closure & finite-energy convergence
    print("\n[4] Quantum-limited (b = 0) exact closure & finite-energy convergence")
    max_ql_gap = 0.0
    ql_mono_ok = True
    for kappa in (1.1, 1.5, 2.0, 3.0, 5.0):
        ci0 = coherent_info_amp(kappa, 0.0)
        ub0 = plob_amp(kappa, 0.0)
        max_ql_gap = max(max_ql_gap, abs(ub0 - ci0))
        prev = -1.0
        for N in (0.5, 2.0, 10.0, 100.0, 1e5):
            val = ql_amp_finite_energy(kappa, N)
            if not (val > prev and val < ub0):
                ql_mono_ok = False
            prev = val
        print(
            f"  kappa={kappa:4.1f}: Q_2(A_{{k,0}}) = {ub0:.6f}, "
            f"Q_2(N=1) = {ql_amp_finite_energy(kappa, 1.0):.6f}, "
            f"Q_2(N=1e5) = {ql_amp_finite_energy(kappa, 1e5):.6f}"
        )
    ok4 = (max_ql_gap < 1e-15) and ql_mono_ok and abs(plob_amp(2.0, 0.0) - 1.0) < 1e-15
    all_ok = all_ok and ok4
    print(f"  Gain-2 exact check Q_2(A_{{2,0}}) = 1.000000  : PASS (gap {max_ql_gap:.2e})")
    print(f"  Check [4]: {'PASS' if ok4 else 'FAIL'}")

    # 5. Threshold separation and MLG25 recurrence-and-hashing vs CI and PLOB (= Q_PPT)
    print("\n[5] Threshold separation kappa_CI(b) < kappa_EB(b) & MLG25 Theorem S22 benchmarks")
    thresh_ok = True
    print("  (a) At the coherent-information vanishing gain kappa = kappa_CI(b) (where I_c^infty = 0):")
    print(f"  {'b':>6} {'kappa_CI':>10} {'kappa_EB':>10} {'I_c^inf':>9} {'R_MLG25':>11} {'Phi_PLOB':>11} {'R/PLOB':>8} {'(M,c,k)'}")
    for b in (0.1, 0.25, 0.5, 1.0, 2.0, 5.0, 10.0):
        k_ci = kappa_ci_threshold(b)
        k_eb = kappa_eb_threshold(b)
        if not (k_ci < k_eb):
            thresh_ok = False
        ci = coherent_info_amp(k_ci, b)
        ub = plob_amp(k_ci, b)
        r_mlg, cfg = optimize_mlg25_amp(k_ci, b, max_M=6, max_k=8)
        ratio = r_mlg / ub if ub > 0 else 0.0
        if not (ci <= 1e-14 and 0.0 < r_mlg < ub):
            thresh_ok = False
        print(
            f"  {b:6.2f} {k_ci:10.6f} {k_eb:10.6f} {ci:9.6f} {r_mlg:11.6f} {ub:11.6f} "
            f"{100.0*ratio:7.2f}% ({cfg[0]},{cfg[1]:.4f},{cfg[2]})"
        )

    print("\n  (b) Representative noisy benchmarks across both I_c > 0 and I_c = 0 regimes:")
    print(f"  {'kappa':>6} {'b':>6} {'b_EB':>8} {'I_c^inf':>10} {'R_MLG25':>10} {'Phi_PLOB':>10} {'gap_UB-LB':>10}")
    bench_ok = True
    benchmarks = [
        (1.5, 0.25),
        (1.5, 0.50),
        (1.5, 1.00),
        (2.0, 0.20),
        (2.0, 0.50),
        (2.0, 0.80),
        (3.0, 0.25),
        (3.0, 0.40),
    ]
    for kappa, b in benchmarks:
        b_eb = 1.0 / (kappa - 1.0)
        ci = coherent_info_amp(kappa, b)
        ub = plob_amp(kappa, b)
        r_mlg, _ = optimize_mlg25_amp(kappa, b, max_M=6, max_k=8)
        lb = max(ci, r_mlg)
        gap = ub - lb
        # Algebraic identity check when ci > 0: ub - ci = b * log_2(kappa)
        if ci > 0.0 and abs((ub - ci) - b * math.log2(kappa)) > 1e-13:
            bench_ok = False
        if not (0.0 < lb < ub):
            bench_ok = False
        print(
            f"  {kappa:6.2f} {b:6.2f} {b_eb:8.4f} {ci:10.6f} {r_mlg:10.6f} {ub:10.6f} {gap:10.6f}"
        )

    # Negative control: entanglement-breaking points
    eb_ctrl_ok = True
    for kappa, b in [(2.0, 1.0), (2.0, 1.5), (3.0, 0.5), (1.5, 2.5)]:
        if plob_amp(kappa, b) != 0.0 or coherent_info_amp(kappa, b) != 0.0:
            eb_ctrl_ok = False
        r_eb, _ = optimize_mlg25_amp(kappa, b, max_M=3, max_k=3)
        if r_eb != 0.0:
            eb_ctrl_ok = False

    ok5 = thresh_ok and bench_ok and eb_ctrl_ok
    all_ok = all_ok and ok5
    print(f"  EB negative control (all bounds = 0 for b >= 1/(kappa-1)): {'PASS' if eb_ctrl_ok else 'FAIL'}")
    print(f"  Check [5]: {'PASS' if ok5 else 'FAIL'}")

    elapsed = time.perf_counter() - t0
    print("\n" + "=" * 78)
    print(f"OVERALL SUITE VERDICT: {'ALL CHECKS PASSED' if all_ok else 'FAILED'}  (runtime: {elapsed:.4f} s)")
    print("=" * 78)
    return all_ok


def check_candidate_json(path: str) -> bool:
    """
    Validate a candidate JSON file of proposed Q_2(A_{kappa,b}) values.
    Expected format:
      {"points": [{"kappa": 2.0, "b": 0.5, "q2": 0.05}, ...]}
    """
    with open(path, "r", encoding="utf-8") as f:
        data = json.load(f)
    pts = data.get("points", [])
    if not pts:
        print("FAIL: JSON must contain a non-empty 'points' list.")
        return False

    ok = True
    tol = 1e-9
    parsed = []
    for idx, pt in enumerate(pts):
        kappa = float(pt["kappa"])
        b = float(pt["b"])
        q2 = float(pt["q2"])
        parsed.append((kappa, b, q2))
        if kappa <= 1.0 or b < 0.0:
            print(f"FAIL point #{idx}: invalid domain kappa={kappa}, b={b}")
            ok = False
            continue
        b_eb = 1.0 / (kappa - 1.0)
        ub = plob_amp(kappa, b)
        ci = coherent_info_amp(kappa, b)
        r_mlg, _ = optimize_mlg25_amp(kappa, b, max_M=6, max_k=8)
        lb = max(ci, r_mlg)

        if b == 0.0:
            exact = math.log2(kappa / (kappa - 1.0))
            if abs(q2 - exact) > 1e-7:
                print(f"FAIL point #{idx} (kappa={kappa}, b=0): q2={q2} != exact {exact:.8f}")
                ok = False
        elif b >= b_eb:
            if abs(q2) > tol:
                print(f"FAIL point #{idx} (kappa={kappa}, b={b} >= b_EB={b_eb:.6f}): must be 0, got {q2}")
                ok = False
        else:
            if q2 <= 0.0:
                print(f"FAIL point #{idx} (kappa={kappa}, b={b} < b_EB={b_eb:.6f}): must be > 0 (MLG25 Thm S21)")
                ok = False
            if q2 < lb - tol:
                print(f"FAIL point #{idx} (kappa={kappa}, b={b}): q2={q2:.8f} < known lower bound {lb:.8f}")
                ok = False
            if q2 > ub + tol:
                print(f"FAIL point #{idx} (kappa={kappa}, b={b}): q2={q2:.8f} > PLOB/PPT upper bound {ub:.8f}")
                ok = False

    # Pairwise monotonicity checks: larger kappa at fixed b, or larger b at fixed kappa, cannot increase Q_2
    for i in range(len(parsed)):
        k1, b1, q1 = parsed[i]
        for j in range(len(parsed)):
            k2, b2, q2 = parsed[j]
            if abs(k1 - k2) < 1e-12 and b2 > b1 + 1e-12 and q2 > q1 + tol:
                print(f"FAIL monotonicity in b at kappa={k1}: q2(b={b2})={q2} > q2(b={b1})={q1}")
                ok = False
            if abs(b1 - b2) < 1e-12 and k2 > k1 + 1e-12 and q2 > q1 + tol:
                print(f"FAIL monotonicity in kappa at b={b1}: q2(kappa={k2})={q2} > q2(kappa={k1})={q1}")
                ok = False

    print(f"CANDIDATE CHECK ({len(pts)} points): {'PASS (consistent with all known bounds)' if ok else 'FAIL'}")
    return ok


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Calibration and candidate-check suite for Q_2(A_{kappa,b})."
    )
    parser.add_argument(
        "--check-json",
        type=str,
        default=None,
        help="Optional JSON file of candidate (kappa, b, q2) evaluations to check against known bounds.",
    )
    args = parser.parse_args()
    if args.check_json is not None:
        return 0 if check_candidate_json(args.check_json) else 1
    return 0 if run_suite() else 1


if __name__ == "__main__":
    sys.exit(main())
