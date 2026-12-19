#!/usr/bin/env python3
"""Deterministic calibration and candidate-verification suite for:
Unassisted quantum capacity of a bosonic thermal amplifier (QIQCOP op_9966229e2ac69eee).

Pure Python 3 standard library only (no external packages).
Verifies:
  1. Exact Fock-space Kraus decomposition A_{kappa,b} = A_{g,0} o E_{lambda,0} (g = kappa + (kappa-1)b,
     lambda = kappa/g): trace preservation and exact output photon number <n_out> = kappa*n + (kappa-1)(b+1),
     plus exact Gaussian additive-noise decomposition A_{kappa,b} = N_{sqrt(t)} o A_{kappa,0} (t = (kappa-1)b).
  2. Exact boundary values and December 2026 regime threshold hierarchy:
     1 < kappa_SL(MCFGL26) < kappa_SL(Pir26) < kappa_th(b) < kappa_AD(b) < kappa_EB(b),
     including exact algebraic verification of Pirandola's B_infty <= 1 test (arXiv:2612.25094v1 Cor. 2(b)),
     exact b = 0 closure, and cancellation-free finite-energy convergence J(N) -> log_2(kappa/(kappa-1)) - g_2(b).
  3. Comprehensive upper-bound calibration across 0 < t = (kappa-1)b < 1/2 comparing PLOB17 (Q_AmPLOB),
     NAJ19 (Q_NAJ), FKG21 (Q_FKG), and Lin26's probe degradable-extension bound (B_probe via data processing),
     including the exact FKG/B_probe crossover t_* = 0.1324000138 (sigma_* = 0.3638681269), strict dominance
     B_probe < Q_NAJ on (0, 1/2), the 1/3 vanishing-slope ratio as t -> 1/2^-, and open-gap benchmarks.
  4. Positive and negative controls plus --check-json candidate verification for proposed capacity tables.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from typing import Dict, List, Tuple


# ============================================================================
# Bosonic Entropy, Thresholds, and Capacity Bounds
# ============================================================================
def g2(x: float) -> float:
    """Von Neumann entropy (in bits) of a single-mode thermal state of mean photon number x >= 0."""
    if x <= 0.0:
        return 0.0
    return (x + 1.0) * math.log2(x + 1.0) - x * math.log2(x)


def I_thermal_unconstrained(kappa: float, b: float) -> float:
    """Unconstrained multimode Gaussian optimum = single-use thermal coherent information."""
    if kappa <= 1.0:
        raise ValueError("Gain kappa must satisfy kappa > 1")
    return max(0.0, math.log2(kappa / (kappa - 1.0)) - g2(b))


def J_finite_energy(kappa: float, b: float, N: float) -> float:
    """Cancellation-free finite-energy thermal coherent information J(N) (Pir26 Eqs. (2)-(4))."""
    tau = kappa
    v = (kappa - 1.0) * (b + 1.0)
    y = tau * N + v
    # Delta = (N + y + 1)^2 - 4 * tau * N * (N + 1)
    #       = ((tau - 1)*N + v + 1)^2 + 4 * N * (v + 1 - tau)
    # Since v + 1 - tau = (kappa - 1) * b >= 0, both terms are nonnegative (zero cancellation!).
    a_term = (tau - 1.0) * N + v + 1.0
    b_term = 4.0 * N * ((kappa - 1.0) * b)
    sqrt_delta = math.hypot(a_term, math.sqrt(max(0.0, b_term)))
    # u = (sqrt_delta - 1 + N - y)/2; since y - N = (tau - 1)*N + v = a_term - 1,
    # sqrt_delta - 1 + N - y = sqrt_delta - a_term = b_term / (sqrt_delta + a_term) (cancellation-free!)
    u = 0.5 * b_term / (sqrt_delta + a_term)
    # w = (sqrt_delta - 1 - N + y)/2 = 0.5 * (sqrt_delta + a_term - 2)
    w = 0.5 * (sqrt_delta + a_term - 2.0)
    return g2(y) - g2(u) - g2(w)


def Q_AmPLOB(kappa: float, b: float) -> float:
    """PLOB relative-entropy upper bound (PLOB17 Eq. (27)) for 0 <= b < 1/(kappa - 1)."""
    if b >= 1.0 / (kappa - 1.0):
        return 0.0
    return math.log2((kappa ** (b + 1.0)) / (kappa - 1.0)) - g2(b)


def Q_NAJ(t: float) -> float:
    """Additive-noise data-processing upper bound log_2((1 - t)/t) (NAJ19 / FKG21 Eq. (23))."""
    if t <= 0.0:
        return float("inf")
    if t >= 0.5:
        return 0.0
    return math.log2((1.0 - t) / t)


def Q_FKG(t: float) -> float:
    """Degradable-extension upper bound via additive noise (FKG21 Eqs. (21)-(22))."""
    if t <= 0.0:
        return float("inf")
    if t >= 0.5:
        return 0.0
    return -math.log2(math.e * t) + 2.0 * g2(0.5 * (math.sqrt(1.0 + t * t) - 1.0))


def B_probe(t: float) -> float:
    """Improved Gaussian probe degradable-extension bound (Lin26 Eq. (17)) composed via A_{k,b} = N_{sqrt(t)} o A_{k,0}."""
    if t <= 0.0:
        return float("inf")
    if t >= 0.5:
        return 0.0
    M = 1.0 / math.sqrt(1.0 - 4.0 * t * t)
    return g2(0.5 * (M - 1.0)) - math.log2(math.e * t * M)


def best_known_upper_bound(kappa: float, b: float) -> Tuple[float, str]:
    """Tightest known closed-form upper bound on Q(A_{kappa, b}) across all regimes."""
    t = (kappa - 1.0) * b
    if b == 0.0:
        return math.log2(kappa / (kappa - 1.0)), "exact_b0"
    if t >= 0.5:
        return 0.0, "antidegradable"
    if is_pirandola_low_noise(kappa, b):
        return math.log2(kappa / (kappa - 1.0)) - g2(b), "Pir26_exact"
    candidates = [
        (Q_AmPLOB(kappa, b), "PLOB17"),
        (Q_FKG(t), "FKG21"),
        (B_probe(t), "Lin26_Bprobe"),
        (Q_NAJ(t), "NAJ19"),
    ]
    return min(candidates, key=lambda pair: pair[0])


def c_bath(b: float) -> float:
    """Cancellation-free evaluation of c_b = (sqrt(b + 1) - sqrt(b))^2 = (sqrt(b + 1) + sqrt(b))^{-2}."""
    s = math.sqrt(b + 1.0) + math.sqrt(b)
    return 1.0 / (s * s)


def B_infty_pirandola(kappa: float, b: float) -> float:
    """Pirandola's high-energy sufficient-condition parameter B_infty (arXiv:2612.25094v1 Eq. (5))."""
    tau = kappa
    v = (kappa - 1.0) * (b + 1.0)
    delta = 1.0 - tau + v  # = (kappa - 1) * b
    return (((math.sqrt(delta) + math.sqrt(v)) ** 2) / (tau * tau)) * (1.0 + 3.0 * (delta + v))


def is_pirandola_low_noise(kappa: float, b: float) -> bool:
    """Sufficient exact-capacity condition d + (6b + 2) d^2 <= c_b (Pir26 Cor. 2(b) Eq. (13))."""
    if b == 0.0:
        return True
    d = 1.0 - 1.0 / kappa
    return d + (6.0 * b + 2.0) * d * d <= c_bath(b) + 1e-15


def kappa_SL_Pirandola(b: float) -> float:
    """Maximum gain certified by Pir26 Cor. 2(b): d + (6b + 2) d^2 = c_b."""
    if b == 0.0:
        return float("inf")
    cb = c_bath(b)
    a = 6.0 * b + 2.0
    d = (2.0 * cb) / (1.0 + math.sqrt(1.0 + 4.0 * a * cb))
    return 1.0 / (1.0 - d)


def kappa_SL_MCFGL(b: float) -> float:
    """Maximum gain certified by MCFGL26 Thm. S12 (s = 0): d + (6b + 6) d^2 = c_b."""
    if b == 0.0:
        return float("inf")
    cb = c_bath(b)
    a = 6.0 * b + 6.0
    d = (2.0 * cb) / (1.0 + math.sqrt(1.0 + 4.0 * a * cb))
    return 1.0 / (1.0 - d)


def kappa_th(b: float) -> float:
    """Multimode Gaussian / thermal threshold kappa_th(b) = (1 - 2^{-g_2(b)})^{-1}."""
    if b == 0.0:
        return float("inf")
    return 1.0 / (1.0 - (2.0 ** (-g2(b))))


def kappa_AD(b: float) -> float:
    """Exact antidegradability / positivity threshold kappa_AD(b) = 1 + 1/(2b)."""
    if b == 0.0:
        return float("inf")
    return 1.0 + 1.0 / (2.0 * b)


def kappa_EB(b: float) -> float:
    """Entanglement-breaking (two-way zero) threshold kappa_EB(b) = 1 + 1/b."""
    if b == 0.0:
        return float("inf")
    return 1.0 + 1.0 / b


# ============================================================================
# Check 1: Exact Fock-Space Kraus & Gaussian Decomposition Verification
# ============================================================================
def log_comb(n: int, k: int) -> float:
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def fock_output_diagonal(n_in: int, kappa: float, b: float, n_cut: int = 160) -> List[float]:
    """Compute diagonal Fock distribution of A_{kappa,b}(|n_in><n_in|) via A_{g,0} o E_{lambda,0}."""
    g = kappa + (kappa - 1.0) * b
    lam = kappa / g
    # Step 1: pure-loss E_{lambda,0}(|n_in><n_in|) -> binomial distribution on k = 0..n_in
    p_mid = [0.0] * (n_in + 1)
    if lam == 1.0:
        p_mid[n_in] = 1.0
    else:
        log_lam = math.log(lam)
        log_1ml = math.log(1.0 - lam)
        for k in range(n_in + 1):
            p_mid[k] = math.exp(log_comb(n_in, k) + k * log_lam + (n_in - k) * log_1ml)
    # Step 2: quantum-limited amplifier A_{g,0}(|k><k|) -> negative binomial on m = k + r
    log_invg = -math.log(g)
    log_1mg = math.log(1.0 - 1.0 / g)
    p_out = [0.0] * n_cut
    for k, pk in enumerate(p_mid):
        if pk == 0.0:
            continue
        for m in range(k, n_cut):
            r = m - k
            p_out[m] += pk * math.exp(log_comb(m, k) + (k + 1) * log_invg + r * log_1mg)
    return p_out


def check_kraus_and_gaussian() -> Dict[str, float]:
    max_tp_err = 0.0
    max_n_err = 0.0
    max_cov_err = 0.0
    test_pairs = [(1.2, 0.0), (1.2, 1.0), (1.4, 1.0), (1.1441, 2.7), (2.0, 0.25)]
    for kappa, b in test_pairs:
        for n_in in (0, 1, 2, 3):
            p_out = fock_output_diagonal(n_in, kappa, b, n_cut=180)
            tr_val = sum(p_out)
            n_mean = sum(m * pm for m, pm in enumerate(p_out))
            n_exact = kappa * n_in + (kappa - 1.0) * (b + 1.0)
            max_tp_err = max(max_tp_err, abs(tr_val - 1.0))
            max_n_err = max(max_n_err, abs(n_mean - n_exact))
        # Verify Gaussian composition A_{kappa,b} = N_{sqrt(t)} o A_{kappa,0} with t = (kappa-1)*b
        t = (kappa - 1.0) * b
        for v_in in (1.0, 3.5, 11.0):
            v_direct = kappa * v_in + (kappa - 1.0) * (2.0 * b + 1.0)
            v_composed = (kappa * v_in + (kappa - 1.0)) + 2.0 * t
            max_cov_err = max(max_cov_err, abs(v_direct - v_composed))

    assert max_tp_err < 1e-12, f"Trace preservation error too large: {max_tp_err}"
    assert max_n_err < 1e-10, f"Output mean photon error too large: {max_n_err}"
    assert max_cov_err < 1e-14, f"Gaussian composition error: {max_cov_err}"
    return {
        "max_trace_err": max_tp_err,
        "max_mean_photon_err": max_n_err,
        "max_gaussian_comp_err": max_cov_err,
    }


# ============================================================================
# Check 2: Boundary Closures, Dec 2026 Low-Noise Thresholds, and Finite-Energy Limit
# ============================================================================
def check_thresholds_and_limits() -> Dict[str, object]:
    # 2a. Quantum-limited endpoint b = 0 exact closure
    max_b0_gap = 0.0
    for kappa in (1.05, 1.5, 2.0, 4.0, 10.0):
        gap = abs(I_thermal_unconstrained(kappa, 0.0) - Q_AmPLOB(kappa, 0.0))
        max_b0_gap = max(max_b0_gap, gap)
    assert max_b0_gap < 1e-15
    assert abs(I_thermal_unconstrained(2.0, 0.0) - 1.0) < 1e-15

    # 2b. Verify Pirandola B_infty algebraic equivalence: B_infty(kappa, b) == (d + (6b + 2)d^2) / c_b
    max_binfty_err = 0.0
    for b in (0.05, 0.25, 1.0, 2.7, 10.0):
        cb = c_bath(b)
        for kappa in (1.01, 1.05, 1.15, 1.4, 2.0):
            d = 1.0 - 1.0 / kappa
            b_inf = B_infty_pirandola(kappa, b)
            b_poly = (d + (6.0 * b + 2.0) * d * d) / cb
            rel_err = abs(b_inf - b_poly) / max(1.0, abs(b_poly))
            max_binfty_err = max(max_binfty_err, rel_err)
    assert max_binfty_err < 1e-14

    # 2c. Strict threshold ordering across b > 0
    b_grid = [0.05, 0.1, 0.25, 0.5, 1.0, 2.0, 2.7, 5.0, 10.0]
    rows = []
    for b in b_grid:
        k_m = kappa_SL_MCFGL(b)
        k_p = kappa_SL_Pirandola(b)
        k_t = kappa_th(b)
        k_a = kappa_AD(b)
        k_e = kappa_EB(b)
        assert 1.0 < k_m < k_p < k_t < k_a < k_e, f"Ordering failed at b={b}"
        assert abs(B_infty_pirandola(k_p, b) - 1.0) < 1e-12
        rows.append((b, k_m, k_p, k_t, k_a, k_e))

    # 2d. Finite-energy thermal coherent information J(N) convergence to unconstrained limit
    max_fe_err = 0.0
    for kappa, b in ((1.05, 1.0), (1.2, 1.0), (1.5, 0.25), (2.0, 0.0)):
        j_big = J_finite_energy(kappa, b, 1e7)
        j_inf = math.log2(kappa / (kappa - 1.0)) - g2(b)
        max_fe_err = max(max_fe_err, abs(j_big - j_inf))
    assert max_fe_err < 1e-5

    return {
        "max_b0_gap": max_b0_gap,
        "max_binfty_identity_err": max_binfty_err,
        "max_finite_energy_err_at_1e7": max_fe_err,
        "threshold_rows": rows,
    }


# ============================================================================
# Check 3: Upper-Bound Comparison & Open-Gap Benchmarks
# ============================================================================
def check_upper_bounds_and_gaps() -> Dict[str, object]:
    # 3a. Exact crossover t_* where B_probe(t_*) == Q_FKG(t_*)
    lo, hi = 0.05, 0.45
    for _ in range(70):
        mid = 0.5 * (lo + hi)
        if B_probe(mid) > Q_FKG(mid):
            lo = mid
        else:
            hi = mid
    t_cross = 0.5 * (lo + hi)
    sigma_cross = math.sqrt(t_cross)
    assert abs(B_probe(t_cross) - Q_FKG(t_cross)) < 1e-14

    # 3b. Strict dominance B_probe(t) < Q_NAJ(t) across all 0 < t < 0.5
    min_naj_minus_bprobe = float("inf")
    for k in range(1, 5000):
        t = 0.5 * k / 5000.0
        diff = Q_NAJ(t) - B_probe(t)
        if diff < min_naj_minus_bprobe:
            min_naj_minus_bprobe = diff
    assert min_naj_minus_bprobe > 0.0

    # 3c. Vanishing-slope ratio near t = 1/2^- (expected 1/3)
    eps = 1e-6
    sig = 1.0 / math.sqrt(2.0) - eps
    t_near = sig * sig
    slope_ratio = B_probe(t_near) / Q_NAJ(t_near)
    assert abs(slope_ratio - (1.0 / 3.0)) < 1e-5

    # 3d. Benchmark table across all regimes
    benchmarks = [
        (1.05, 1.0, "Low-noise SOLVED (Pir26 Cor. 2b)"),
        (1.20, 1.0, "Intermediate open (I_th > 0)"),
        (4.0 / 3.0, 1.0, "Thermal threshold kappa_th(1) = 4/3"),
        (1.40, 1.0, "Super-threshold open (I_G = 0, Q > 0)"),
        (1.1441, 2.7, "MCFGL26 certified Fock-comb point"),
        (1.04, 10.0, "High-temp super-threshold (t = 0.40)"),
        (1.045, 10.0, "High-temp super-threshold (t = 0.45)"),
        (1.50, 1.0, "Antidegradable boundary (t = 0.50, Q = 0)"),
    ]
    table = []
    for kappa, b, label in benchmarks:
        t = (kappa - 1.0) * b
        lb = I_thermal_unconstrained(kappa, b)
        u_plob = Q_AmPLOB(kappa, b)
        u_fkg = Q_FKG(t)
        u_bp = B_probe(t)
        u_naj = Q_NAJ(t)
        u_best, u_src = best_known_upper_bound(kappa, b)
        assert lb <= u_best + 1e-12
        table.append({
            "kappa": kappa,
            "b": b,
            "t": t,
            "I_th": lb,
            "PLOB": u_plob,
            "FKG": u_fkg,
            "B_probe": u_bp,
            "NAJ": u_naj,
            "best_UB": u_best,
            "best_src": u_src,
            "label": label,
        })

    return {
        "t_cross": t_cross,
        "sigma_cross": sigma_cross,
        "min_naj_minus_bprobe": min_naj_minus_bprobe,
        "near_ad_slope_ratio": slope_ratio,
        "table": table,
    }


# ============================================================================
# Candidate Checker (--check-json) & Internal Controls
# ============================================================================
def verify_candidate_points(points: List[Dict[str, float]], tol: float = 1e-9) -> Tuple[bool, str]:
    """Validate proposed Q(A_{kappa,b}) values against all exact regimes, bounds, and monotonicity."""
    if not isinstance(points, list) or not points:
        return False, "Expected non-empty JSON list of {'kappa': ..., 'b': ..., 'Q': ...} records"
    parsed: List[Tuple[float, float, float]] = []
    for idx, rec in enumerate(points):
        kappa = float(rec["kappa"])
        b = float(rec["b"])
        q = float(rec["Q"])
        if not (kappa > 1.0 and b >= 0.0):
            return False, f"Record {idx}: require kappa > 1 and b >= 0"
        if q < -tol:
            return False, f"Record {idx}: negative capacity Q = {q}"
        t = (kappa - 1.0) * b
        if b == 0.0:
            exact = math.log2(kappa / (kappa - 1.0))
            if abs(q - exact) > tol:
                return False, f"Record {idx} (b=0): Q={q:.6f} != exact {exact:.6f}"
        elif t >= 0.5 - 1e-15:
            if abs(q) > tol:
                return False, f"Record {idx} (antidegradable t={t:.6f} >= 0.5): Q={q:.6f} != 0"
        else:
            if q <= 0.0:
                return False, f"Record {idx} (non-antidegradable t={t:.6f} < 0.5): violates MCFGL26 Theorem 4 (Q > 0)"
            lb = I_thermal_unconstrained(kappa, b)
            ub, ub_src = best_known_upper_bound(kappa, b)
            if is_pirandola_low_noise(kappa, b):
                if abs(q - lb) > tol:
                    return False, f"Record {idx} (Pir26 low-noise region): Q={q:.6f} != exact {lb:.6f}"
            else:
                if q < lb - tol:
                    return False, f"Record {idx}: Q={q:.6f} below thermal lower bound {lb:.6f}"
                if q > ub + tol:
                    return False, f"Record {idx}: Q={q:.6f} exceeds {ub_src} upper bound {ub:.6f}"
        parsed.append((kappa, b, q))

    # Monotonicity check: if k1 <= k2 and b1 <= b2, then Q(k1, b1) >= Q(k2, b2)
    for i in range(len(parsed)):
        k1, b1, q1 = parsed[i]
        for j in range(len(parsed)):
            if i == j:
                continue
            k2, b2, q2 = parsed[j]
            if k1 <= k2 + 1e-12 and b1 <= b2 + 1e-12 and q1 < q2 - tol:
                return False, f"Monotonicity violated: Q({k1},{b1})={q1:.6f} < Q({k2},{b2})={q2:.6f}"

    return True, f"All {len(parsed)} candidate values satisfy exact boundaries, low-noise exactness, positivity, upper bounds, and monotonicity"


def run_controls() -> Dict[str, str]:
    # Positive control: consistent points spanning all four regimes
    pos_pts = [
        {"kappa": 2.0, "b": 0.0, "Q": 1.0},
        {"kappa": 1.05, "b": 1.0, "Q": I_thermal_unconstrained(1.05, 1.0)},
        {"kappa": 1.20, "b": 1.0, "Q": 0.65},
        {"kappa": 1.40, "b": 1.0, "Q": 0.05},
        {"kappa": 1.50, "b": 1.0, "Q": 0.0},
    ]
    ok_pos, msg_pos = verify_candidate_points(pos_pts)
    assert ok_pos, f"Positive control failed: {msg_pos}"

    # Negative control 1: Q = 0 inside super-threshold non-antidegradable band (violates MCFGL26 Thm. 4)
    ok_neg1, msg_neg1 = verify_candidate_points([{"kappa": 1.40, "b": 1.0, "Q": 0.0}])
    assert not ok_neg1

    # Negative control 2: violates Lin26 B_probe upper bound while staying below PLOB17 & FKG21!
    ok_neg2, msg_neg2 = verify_candidate_points([{"kappa": 1.40, "b": 1.0, "Q": 0.25}])
    assert not ok_neg2

    # Negative control 3: non-zero Q at antidegradable boundary t = 0.5
    ok_neg3, msg_neg3 = verify_candidate_points([{"kappa": 1.50, "b": 1.0, "Q": 0.01}])
    assert not ok_neg3

    return {
        "positive_all_regimes": msg_pos,
        "negative_superthreshold_zero": msg_neg1,
        "negative_exceeds_Bprobe": msg_neg2,
        "negative_nonzero_antidegradable": msg_neg3,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Calibrate bounds and verify candidates for Q(A_{kappa, b}).")
    parser.add_argument("--check-json", type=str, default=None, help="Path to JSON candidate file.")
    args = parser.parse_args()

    if args.check_json:
        with open(args.check_json, "r", encoding="utf-8") as fh:
            data = json.load(fh)
        ok, msg = verify_candidate_points(data)
        print(f"CANDIDATE_CHECK: {'PASS' if ok else 'FAIL'} — {msg}")
        return 0 if ok else 1

    t0 = time.perf_counter()
    print("=== Calibration Suite: Unassisted Quantum Capacity of a Bosonic Thermal Amplifier ===")
    print()

    kr = check_kraus_and_gaussian()
    print("[1] Exact Fock-Space Kraus & Gaussian Decomposition Verification")
    print(f"    A_{{k,b}} = A_{{g,0}} o E_{{lambda,0}} trace-preservation max error: {kr['max_trace_err']:.3e}")
    print(f"    Exact <n_out> = kappa*n + (kappa-1)(b+1) max error:            {kr['max_mean_photon_err']:.3e}")
    print(f"    Gaussian composition A_{{k,b}} = N_{{sqrt(t)}} o A_{{k,0}} error:    {kr['max_gaussian_comp_err']:.3e}")
    print()

    th = check_thresholds_and_limits()
    print("[2] Boundary Closures, Dec 2026 Low-Noise Exact Regimes, and Threshold Hierarchy")
    print(f"    Quantum-limited b = 0 exact closure max gap:    {th['max_b0_gap']:.3e} (Q(A_{{2,0}}) = 1.000000)")
    print(f"    Pir26 B_infty algebraic equivalence max error:  {th['max_binfty_identity_err']:.3e}")
    print(f"    Finite-energy J(10^7) -> I_th max residual:     {th['max_finite_energy_err_at_1e7']:.3e}")
    print(f"    {'b':>6} {'k_SL(MCFGL)':>12} {'k_SL(Pir26)':>12} {'k_th(Gauss)':>12} {'k_AD(Q>0)':>12} {'k_EB(Q2>0)':>12}")
    for b, k_m, k_p, k_t, k_a, k_e in th["threshold_rows"]:
        print(f"    {b:6.2f} {k_m:12.6f} {k_p:12.6f} {k_t:12.6f} {k_a:12.6f} {k_e:12.6f}")
    print()

    ub = check_upper_bounds_and_gaps()
    print("[3] Upper-Bound Hierarchy and Open-Gap Benchmarks (t = (kappa - 1) b)")
    print(f"    Exact FKG21 / Lin26 B_probe crossover: t_* = {ub['t_cross']:.10f} (sigma_* = {ub['sigma_cross']:.10f})")
    print(f"    Strict dominance min_{{t in (0,0.5)}} (Q_NAJ - B_probe) = {ub['min_naj_minus_bprobe']:.6e} > 0")
    print(f"    Vanishing-slope ratio B_probe / Q_NAJ near t = 1/2^-:  {ub['near_ad_slope_ratio']:.8f} (exact limit 1/3)")
    print()
    print(f"    {'kappa':>8} {'b':>5} {'t':>7} {'I_th':>9} {'PLOB':>9} {'FKG21':>9} {'B_probe':>9} {'NAJ19':>9} {'minUB':>9}  Regime")
    for r in ub["table"]:
        print(
            f"    {r['kappa']:8.4f} {r['b']:5.2f} {r['t']:7.4f} {r['I_th']:9.6f} "
            f"{r['PLOB']:9.6f} {r['FKG']:9.6f} {r['B_probe']:9.6f} {r['NAJ']:9.6f} "
            f"{r['best_UB']:9.6f}  [{r['best_src']}] {r['label']}"
        )
    print()

    ctrl = run_controls()
    print("[4] Positive & Negative Controls (--check-json Engine)")
    for k, v in ctrl.items():
        print(f"    {k}: {v}")

    dt = time.perf_counter() - t0
    print()
    print(f"ALL CHECKS PASSED in {dt:.4f} s (pure Python 3 stdlib).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
