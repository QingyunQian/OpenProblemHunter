#!/usr/bin/env python3
"""
Deterministic calibration and benchmark verification suite for:
  Secret-key capacity of bosonic thermal attenuators and amplifiers (op_2e91f2de9c41103f).

Pure Python 3 standard library. Verifies:
  1. Exact cancellation-free Gaussian TMSV covariance evolution for both the thermal attenuator
     L_{eta,b} (0 < eta < 1, b >= 0) and reciprocal thermal amplifier A_{kappa,b} (kappa = 1/eta > 1),
     certifying the exact partial-transpose symplectic threshold tilde_nu_- = 1/2 at
     b_EB^{att} = eta/(1-eta) and b_EB^{amp} = 1/(kappa-1) for every finite photon budget N > 0,
     and N -> infinity convergence of reverse/forward coherent information.
  2. Exact mutual channel simulation via reverse-direction Braunstein-Kimble teleportation
     (Laurenza et al. 2018, Sec. 6; op_2e91f2de9c41103f Eqs. (3)-(4)):
     L_{eta,b} simulates A_{1/eta, b + eps_mu} and A_{kappa,b} simulates L_{1/kappa, b + eps'_mu},
     with exact thermal trace-distance error ||tau_{b+eps} - tau_b||_1 -> 0 as mu -> infinity,
     calibrating the unconstrained operational identity K(A_{kappa,b}) = K(L_{1/kappa,b}).
  3. Exact quantum-limited (b = 0) secret-key capacity closure (PLOB17 Eqs. (23)-(28);
     Pirandola 2026 arXiv:2610.06832v3; Pirandola-Barber-Banchi-Spedalieri 2026
     arXiv:2612.27191v1 Table 1) and exact PLOB/PPT-assisted upper bound vs. reverse/forward
     coherent-information baseline gap (-b log_2 eta = b log_2 kappa).
  4. Exact MLG25 (Nature Photonics 19, 329-334, 2025; arXiv:2303.12867v4) Theorems S20 & S22
     non-Gaussian Fock-projection recurrence-and-hashing lower bounds for both L_{eta,b} and
     A_{1/eta,b}. RCI and CI are baselines. The noisy-homodyne calculation is separate.
  5. Entanglement-breaking negative controls and --check-json candidate verification.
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


def plob_att(eta: float, b: float) -> float:
    """PLOB upper bound on K(L_{eta,b}) (PLOB17 Eq. 24)."""
    if not (0.0 < eta < 1.0) or b < 0.0:
        raise ValueError(f"Require 0 < eta < 1 and b >= 0, got eta={eta}, b={b}")
    if b >= eta / (1.0 - eta):
        return 0.0
    return -math.log2(1.0 - eta) - b * math.log2(eta) - g2(b)


def plob_amp(kappa: float, b: float) -> float:
    """PLOB upper bound on K(A_{kappa,b}) (PLOB17 Eq. 26)."""
    if kappa <= 1.0 or b < 0.0:
        raise ValueError(f"Require kappa > 1 and b >= 0, got kappa={kappa}, b={b}")
    if b >= 1.0 / (kappa - 1.0):
        return 0.0
    return (b + 1.0) * math.log2(kappa) - math.log2(kappa - 1.0) - g2(b)


def rci_att(eta: float, b: float) -> float:
    """Unconstrained reverse coherent information for L_{eta,b}."""
    return max(0.0, -math.log2(1.0 - eta) - g2(b))


def ci_amp(kappa: float, b: float) -> float:
    """Unconstrained forward coherent information for A_{kappa,b}."""
    return max(0.0, math.log2(kappa / (kappa - 1.0)) - g2(b))


def b_rci_threshold(eta: float) -> float:
    """Thermal photon number b where RCI = -log_2(1 - eta) - g_2(b) hits zero."""
    target = -math.log2(1.0 - eta)
    lo, hi = 0.0, max(1.0, eta / (1.0 - eta))
    while g2(hi) < target:
        hi *= 2.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if g2(mid) < target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# ---------------------------------------------------------------------------
# Cancellation-free TMSV Gaussian covariance invariants (hbar = 1, vac = 1/2)
# ---------------------------------------------------------------------------

def tmsv_att_invariants(eta: float, b: float, N: float) -> dict:
    """Exact invariants of omega_N = (id otimes L_{eta,b})(|psi_N><psi_N|)."""
    a = N + 0.5
    s = (1.0 - eta) * (b + 0.5)
    b_out = eta * a + s
    c2 = eta * N * (N + 1.0)
    # Exact identity: a * b_out - c^2 = s * a + eta / 4
    det_sqrt = s * a + 0.25 * eta
    diff_ab = b_out - a
    delta = diff_ab * diff_ab + 2.0 * det_sqrt
    # (a + b_out)^2 - 4 c^2 = (1 - eta)^2 a^2 + 2(1 + eta) s a + s^2 + eta
    sum_sq_m4c2 = (1.0 - eta) ** 2 * a * a + 2.0 * (1.0 + eta) * s * a + s * s + eta
    disc_sqrt = abs(diff_ab) * math.sqrt(sum_sq_m4c2)
    nu_plus = math.sqrt(0.5 * (delta + disc_sqrt))
    nu_minus = det_sqrt / nu_plus

    tdelta = a * a + b_out * b_out + 2.0 * c2
    tdisc_sqrt = (a + b_out) * math.sqrt(diff_ab * diff_ab + 4.0 * c2)
    tnu_plus = math.sqrt(0.5 * (tdelta + tdisc_sqrt))
    tnu_minus = det_sqrt / tnu_plus

    # Reverse coherent information I_RC(B > A) = S(A) - S(AB)
    s_a = g2(N)
    s_ab = g2(max(0.0, nu_plus - 0.5)) + g2(max(0.0, nu_minus - 0.5))
    return {
        "nu_plus": nu_plus,
        "nu_minus": nu_minus,
        "tnu_minus": tnu_minus,
        "rci_N": s_a - s_ab,
    }


def tmsv_amp_invariants(kappa: float, b: float, N: float) -> dict:
    """Exact invariants of omega_N = (id otimes A_{kappa,b})(|psi_N><psi_N|)."""
    a = N + 0.5
    s = (kappa - 1.0) * (b + 0.5)
    b_out = kappa * a + s
    c2 = kappa * N * (N + 1.0)
    det_sqrt = s * a + 0.25 * kappa
    diff_ab = b_out - a
    delta = diff_ab * diff_ab + 2.0 * det_sqrt
    sum_sq_m4c2 = (kappa - 1.0) ** 2 * a * a + 2.0 * (kappa + 1.0) * s * a + s * s + kappa
    disc_sqrt = abs(diff_ab) * math.sqrt(sum_sq_m4c2)
    nu_plus = math.sqrt(0.5 * (delta + disc_sqrt))
    nu_minus = det_sqrt / nu_plus

    tdelta = a * a + b_out * b_out + 2.0 * c2
    tdisc_sqrt = (a + b_out) * math.sqrt(diff_ab * diff_ab + 4.0 * c2)
    tnu_plus = math.sqrt(0.5 * (tdelta + tdisc_sqrt))
    tnu_minus = det_sqrt / tnu_plus

    s_b = g2(b_out - 0.5)
    s_ab = g2(max(0.0, nu_plus - 0.5)) + g2(max(0.0, nu_minus - 0.5))
    return {
        "nu_plus": nu_plus,
        "nu_minus": nu_minus,
        "tnu_minus": tnu_minus,
        "ci_N": s_b - s_ab,
    }


def thermal_trace_distance(b1: float, b2: float) -> float:
    """
    Exact trace distance ||tau_{b1} - tau_{b2}||_1 between two single-mode thermal states
    using the exact crossing index n* of the two geometric Fock distributions.
    """
    if abs(b1 - b2) <= 1e-18:
        return 0.0
    if b1 > b2:
        b1, b2 = b2, b1
    # b1 < b2: p1(n) = (1-q1) q1^n, p2(n) = (1-q2) q2^n with q = b/(b+1), q1 < q2.
    # For b1 = 0: p1(0)=1, p2(0)=1/(b2+1), so ||tau_0 - tau_{b2}||_1 = 2 * (1 - 1/(b2+1)) = 2 b2/(b2+1).
    if b1 == 0.0:
        return 2.0 * b2 / (b2 + 1.0)
    q1 = b1 / (b1 + 1.0)
    q2 = b2 / (b2 + 1.0)
    # p1(n) >= p2(n) <=> n <= log((1-q1)/(1-q2)) / log(q2/q1)
    n_star = int(math.floor(math.log((b2 + 1.0) / (b1 + 1.0)) / math.log(q2 / q1)))
    # Sum_{n=0}^{n*} (p1(n) - p2(n)) = (1 - q1^{n*+1}) - (1 - q2^{n*+1}) = q2^{n*+1} - q1^{n*+1}
    # Trace distance = 2 * (q2^{n*+1} - q1^{n*+1})
    return 2.0 * (q2 ** (n_star + 1) - q1 ** (n_star + 1))


# ---------------------------------------------------------------------------
# MLG25 Fock-projection recurrence-and-hashing achievable rates (Theorems S20 & S22)
# ---------------------------------------------------------------------------

def f_nil(n: int, i: int, l: int, g: float, lam: float) -> float:
    """Exact Kraus amplitude f_{n,i,l}(g, lambda) of Phi_{g,0} o E_{lambda,0} (MLG25 Eq. S79)."""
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
    probs = [a00, a01, a10, a11]
    H = -sum(p * math.log2(p) for p in probs if p > 0.0)
    s1 = a00 + a10
    s2 = a01 + a11
    bonus = 0.0
    if s1 > 0.0 and s2 > 0.0:
        bonus = 0.5 * s1 * s2 * (h2(a00 / s1) + h2(a11 / s2))
    return max(0.0, 1.0 - H + bonus)


def improved_hashing_I(a00: float, a01: float, a10: float, a11: float) -> float:
    return max(
        improved_hashing_Y(a00, a01, a10, a11),
        improved_hashing_Y(a00, a10, a01, a11),
        improved_hashing_Y(a01, a00, a10, a11),
    )


def mlg25_rate_glam(g: float, lam: float, M: int, c: float, k: int) -> float:
    """Exact MLG25 recurrence-and-hashing rate R(g, lambda, M, c, k)."""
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


def optimize_mlg25_glam(g: float, lam: float, max_M: int = 7, max_k: int = 10) -> tuple:
    best_r = 0.0
    best_cfg = (1, 0.5, 0)
    c_grid = [0.05 * i for i in range(1, 20)] + [0.97, 0.99, 0.995, 0.999]
    for M in range(1, max_M + 1):
        for c in c_grid:
            for k in range(0, max_k + 1):
                r = mlg25_rate_glam(g, lam, M, c, k)
                if r > best_r:
                    best_r, best_cfg = r, (M, c, k)
    M_opt, c_opt, k_opt = best_cfg
    lo, hi = max(1e-6, c_opt - 0.05), min(1.0 - 1e-6, c_opt + 0.05)
    phi = (math.sqrt(5.0) - 1.0) / 2.0
    for _ in range(30):
        x1 = hi - phi * (hi - lo)
        x2 = lo + phi * (hi - lo)
        r1 = mlg25_rate_glam(g, lam, M_opt, x1, k_opt)
        r2 = mlg25_rate_glam(g, lam, M_opt, x2, k_opt)
        if r1 > r2:
            hi = x2
            if r1 > best_r:
                best_r, best_cfg = r1, (M_opt, x1, k_opt)
        else:
            lo = x1
            if r2 > best_r:
                best_r, best_cfg = r2, (M_opt, x2, k_opt)
    return best_r, best_cfg


def mlg25_att_bound(eta: float, b: float) -> tuple:
    """MLG25 Theorem S20 direct lower bound on K(L_{eta,b})."""
    if b >= eta / (1.0 - eta):
        return 0.0, (1, 0.5, 0)
    g = 1.0 + (1.0 - eta) * b
    lam = eta / g
    return optimize_mlg25_glam(g, lam)


def mlg25_amp_bound(kappa: float, b: float) -> tuple:
    """MLG25 Theorem S22 direct lower bound on K(A_{kappa,b})."""
    if b >= 1.0 / (kappa - 1.0):
        return 0.0, (1, 0.5, 0)
    g = kappa + (kappa - 1.0) * b
    lam = kappa / g
    return optimize_mlg25_glam(g, lam)


# ---------------------------------------------------------------------------
# Candidate JSON checker
# ---------------------------------------------------------------------------

def check_candidate_json(path: str) -> int:
    with open(path, "r", encoding="utf-8") as f:
        obj = json.load(f)
    items = obj if isinstance(obj, list) else [obj]
    all_ok = True
    for idx, rec in enumerate(items):
        if "eta" in rec:
            eta = float(rec["eta"])
            kappa = 1.0 / eta
        elif "kappa" in rec:
            kappa = float(rec["kappa"])
            eta = 1.0 / kappa
        else:
            raise ValueError(f"Record {idx} must specify 'eta' or 'kappa'")
        b = float(rec["b"])
        proposed = float(rec["K"])
        ub = plob_att(eta, b)
        rci = rci_att(eta, b)
        r_att, _ = mlg25_att_bound(eta, b)
        r_amp, _ = mlg25_amp_bound(kappa, b)
        lb = max(rci, r_att, r_amp)
        is_eb = b >= eta / (1.0 - eta) - 1e-15
        ok = True
        reasons = []
        if is_eb:
            if abs(proposed) > 1e-12:
                ok = False
                reasons.append(f"EB regime requires K = 0, got {proposed}")
        else:
            if proposed < lb - 1e-9:
                ok = False
                reasons.append(f"proposed K={proposed:.8f} < certified lower bound {lb:.8f}")
            if proposed > ub + 1e-9:
                ok = False
                reasons.append(f"proposed K={proposed:.8f} > PLOB upper bound {ub:.8f}")
            if proposed <= 0.0:
                ok = False
                reasons.append("strict positivity K > 0 required below EB threshold")
        status = "CONSISTENT" if ok else "VIOLATION: " + "; ".join(reasons)
        print(f"Record {idx} (eta={eta:.6f}, kappa={kappa:.6f}, b={b:.6f}): "
              f"K_proposed={proposed:.6f} vs [{lb:.6f}, {ub:.6f}] -> {status}")
        all_ok = all_ok and ok
    return 0 if all_ok else 1


# ---------------------------------------------------------------------------
# Main deterministic calibration suite
# ---------------------------------------------------------------------------

def main() -> int:
    parser = argparse.ArgumentParser(description="Calibration suite for secret-key capacity of thermal attenuators & amplifiers.")
    parser.add_argument("--check-json", type=str, default=None, help="Validate candidate K(L_{eta,b}) / K(A_{kappa,b}) values.")
    args = parser.parse_args()
    if args.check_json:
        return check_candidate_json(args.check_json)

    t0 = time.perf_counter()
    print("=== Secret-Key Capacity of Thermal Attenuators & Amplifiers Calibration Suite ===")

    # Trusted-noise homodyne Gaussian lower bound, arXiv:1609.02169.
    # eta=3/4, omega=3, detection variance=1. Grid provides a lower estimate.
    def noisy(x):
        y=(1-x)*.25
        nu=math.sqrt(3*(x+3*y)/(3*x+y))
        return .5*math.log2((3*x+y)/(.25*(.75*x+1-x)))+g2(max(0.,(nu-1)*.5))-g2(1)
    best,x=max((noisy(i/100000),i/100000) for i in range(1,100000))
    print("Gaussian achievable benchmark",best,"eta_d",x,"RCI",rci_att(.75,1))
    print("eta_d=.8",noisy(.8))
    assert .0485<noisy(.8)<.0486 and .0514<best<.0515
    # 1. Exact Gaussian TMSV covariance invariants and EB thresholds across finite photon budgets
    print("\n[1] TMSV covariance invariants & exact finite-energy EB threshold (tilde_nu_- = 1/2):")
    max_eb_err = 0.0
    for eta in (0.25, 0.5, 0.75):
        kappa = 1.0 / eta
        b_eb = eta / (1.0 - eta)
        assert abs(b_eb - 1.0 / (kappa - 1.0)) < 1e-15
        for N in (0.1, 1.0, 10.0, 100.0):
            inv_att = tmsv_att_invariants(eta, b_eb, N)
            inv_amp = tmsv_amp_invariants(kappa, b_eb, N)
            err = max(abs(inv_att["tnu_minus"] - 0.5), abs(inv_amp["tnu_minus"] - 0.5))
            max_eb_err = max(max_eb_err, err)
            assert err < 1e-14
            # Verify strict NPT below and PPT above
            assert tmsv_att_invariants(eta, 0.9 * b_eb, N)["tnu_minus"] < 0.5
            assert tmsv_att_invariants(eta, 1.1 * b_eb, N)["tnu_minus"] > 0.5
            assert tmsv_amp_invariants(kappa, 0.9 * b_eb, N)["tnu_minus"] < 0.5
            assert tmsv_amp_invariants(kappa, 1.1 * b_eb, N)["tnu_minus"] > 0.5
        # High-energy convergence of RCI / CI
        rci_lim = -math.log2(1.0 - eta) - g2(0.5 * b_eb)
        rci_1e6 = tmsv_att_invariants(eta, 0.5 * b_eb, 1e6)["rci_N"]
        ci_1e6 = tmsv_amp_invariants(kappa, 0.5 * b_eb, 1e6)["ci_N"]
        assert abs(rci_1e6 - rci_lim) < 2e-6
        assert abs(ci_1e6 - rci_lim) < 2e-6
        print(f"  eta={eta:.2f} (kappa={kappa:.4f}), b_EB={b_eb:.6f}: max|tilde_nu_- - 1/2|={max_eb_err:.2e}; "
              f"at b=0.5*b_EB, N=1e6: |I_RC - lim|={abs(rci_1e6 - rci_lim):.2e}, |I_c - lim|={abs(ci_1e6 - rci_lim):.2e}")

    # 2. Exact mutual simulation via reverse Braunstein-Kimble teleportation (K(A_{kappa,b}) = K(L_{1/kappa,b}))
    print("\n[2] Exact reciprocal Braunstein-Kimble simulation (Laurenza et al. 2018 Sec. 6):")
    eta_test, b_test = 0.5, 0.3
    kappa_test = 1.0 / eta_test
    max_bk_err = 0.0
    for mu in (2.0, 10.0, 100.0, 1000.0):
        # Forward attenuator resource -> reverse teleport with g = 1/sqrt(eta) -> amplifier A_{1/eta, b + eps_mu}
        a_mu = mu
        d_mu = eta_test * mu + (1.0 - eta_test) * (2.0 * b_test + 1.0)
        c_mu = math.sqrt(eta_test * (mu * mu - 1.0))
        g_bk = 1.0 / math.sqrt(eta_test)
        # Cancellation-free excess thermal photon number:
        eps_mu = (1.0 / (mu + math.sqrt(mu * mu - 1.0))) / (1.0 / eta_test - 1.0)
        v_noise_sim = g_bk * g_bk * d_mu + a_mu - 2.0 * g_bk * c_mu
        v_noise_target = (kappa_test - 1.0) * (2.0 * (b_test + eps_mu) + 1.0)
        err_fwd = abs(v_noise_sim - v_noise_target)

        # Reverse: amplifier resource -> reverse teleport with g' = 1/sqrt(kappa) -> attenuator L_{1/kappa, b + eps'_mu}
        d_amp = kappa_test * mu + (kappa_test - 1.0) * (2.0 * b_test + 1.0)
        c_amp = math.sqrt(kappa_test * (mu * mu - 1.0))
        g_rev = 1.0 / math.sqrt(kappa_test)
        eps_rev = (1.0 / (mu + math.sqrt(mu * mu - 1.0))) / (1.0 - eta_test)
        v_noise_sim_rev = g_rev * g_rev * d_amp + a_mu - 2.0 * g_rev * c_amp
        v_noise_target_rev = (1.0 - eta_test) * (2.0 * (b_test + eps_rev) + 1.0)
        err_rev = abs(v_noise_sim_rev - v_noise_target_rev)
        max_bk_err = max(max_bk_err, err_fwd, err_rev)
        assert err_fwd < 1e-11 and err_rev < 1e-11

        td_fwd = thermal_trace_distance(b_test, b_test + eps_mu)
        td_rev = thermal_trace_distance(b_test, b_test + eps_rev)
        print(f"  mu={mu:6.1f}: att->amp eps={eps_mu:.3e} (||tau||_1={td_fwd:.3e}, err={err_fwd:.2e}); "
              f"amp->att eps'={eps_rev:.3e} (||tau||_1={td_rev:.3e}, err={err_rev:.2e})")

    # 3. Quantum-limited closure (b = 0) and finite-energy convergence (PLOB17 & arXiv:2612.27191v1 Table 1)
    print("\n[3] Quantum-limited (b = 0) exact closure & finite-energy convergence:")
    for eta in (0.25, 0.5, 0.75):
        kappa = 1.0 / eta
        k_att_0 = plob_att(eta, 0.0)
        k_amp_0 = plob_amp(kappa, 0.0)
        assert abs(k_att_0 - k_amp_0) < 1e-15
        assert abs(k_att_0 - rci_att(eta, 0.0)) < 1e-15
        assert abs(k_amp_0 - ci_amp(kappa, 0.0)) < 1e-15
        # Finite-energy exact K_2(L_{eta,0}, N) = g_2(N) - g_2((1-eta)N) and K_2(A_{kappa,0}, N)
        k_att_N1 = g2(1.0) - g2((1.0 - eta) * 1.0)
        k_att_N1e4 = g2(1e4) - g2((1.0 - eta) * 1e4)
        k_amp_N1 = g2(kappa * 1.0 + kappa - 1.0) - g2((kappa - 1.0) * 2.0)
        k_amp_N1e4 = g2(kappa * 1e4 + kappa - 1.0) - g2((kappa - 1.0) * (1e4 + 1.0))
        assert k_att_N1 < k_att_N1e4 < k_att_0
        assert k_amp_N1 < k_amp_N1e4 < k_amp_0
        print(f"  eta={eta:.2f} (kappa={kappa:.4f}): K(b=0)={k_att_0:.6f} bits; "
              f"K_att(N=1)={k_att_N1:.6f}, K_att(N=1e4)={k_att_N1e4:.6f}; "
              f"K_amp(N=1)={k_amp_N1:.6f}, K_amp(N=1e4)={k_amp_N1e4:.6f}")

    # 4. Noisy non-EB benchmarks: RCI baseline vs MLG25 non-Gaussian lower bounds vs PLOB upper bound
    print("\n[4] Noisy non-EB benchmarks (0 < b < eta/(1-eta)): RCI baseline vs MLG25 vs PLOB:")
    b_rci_half = b_rci_threshold(0.5)
    eta_rci_b10 = 1.0 - 2.0 ** (-g2(10.0))  # exact transmissivity where RCI vanishes at b = 10
    benchmarks = [
        (0.50, 0.05),
        (0.50, b_rci_half), # exact RCI vanishing point for eta=0.5 (RCI = 0)
        (0.50, 0.50),       # deep zero-RCI region (b_EB = 1.0)
        (0.50, 0.80),       # near EB boundary (b_EB = 1.0)
        (0.75, 0.25),       # positive RCI region
        (0.75, 1.00),       # zero-RCI region (b_EB = 3.0)
        (0.90, 2.00),       # high transmissivity, positive RCI (b_EB = 9.0)
        (eta_rci_b10, 10.0),# exact RCI vanishing point at b=10 (reciprocal of kappa_CI(10) ~ 1.036322)
    ]
    print(f"  At eta=0.50: RCI baseline vanishes at b_RCI = {b_rci_half:.6f} vs b_EB = 1.000000")
    print(f"  At b=10.00:  RCI baseline vanishes at eta_RCI = {eta_rci_b10:.6f} (kappa_CI = {1.0/eta_rci_b10:.6f})")
    for eta, b in benchmarks:
        kappa = 1.0 / eta
        ub = plob_att(eta, b)
        assert abs(ub - plob_amp(kappa, b)) < 1e-14
        g_lb = rci_att(eta, b)
        assert abs(g_lb - ci_amp(kappa, b)) < 1e-14
        r_att, cfg_att = mlg25_att_bound(eta, b)
        r_amp, cfg_amp = mlg25_amp_bound(kappa, b)
        best_lb = max(g_lb, r_att, r_amp)
        assert best_lb > 0.0
        assert best_lb <= ub + 1e-12
        gap_plob = ub - best_lb
        print(
            f"  (eta={eta:.4f}, b={b:6.3f}): RCI={g_lb:.6f}, "
            f"MLG_att={r_att:.6f} {cfg_att[0],round(cfg_att[1],3),cfg_att[2]}, "
            f"MLG_amp={r_amp:.6f}, PLOB={ub:.6f}, gap={gap_plob:.6f}"
        )

    # 5. Entanglement-breaking negative controls
    print("\n[5] Entanglement-breaking negative controls (K = 0):")
    for eta, b in ((0.5, 1.0), (0.5, 1.5), (0.75, 3.0), (0.25, 0.5)):
        ub = plob_att(eta, b)
        r_att, _ = mlg25_att_bound(eta, b)
        r_amp, _ = mlg25_amp_bound(1.0 / eta, b)
        tnu = tmsv_att_invariants(eta, b, 10.0)["tnu_minus"]
        assert ub == 0.0 and r_att == 0.0 and r_amp == 0.0 and tnu >= 0.5 - 1e-14
        print(f"  (eta={eta:.2f}, b={b:.2f} >= b_EB={eta/(1-eta):.4f}): PLOB={ub:.6f}, MLG={r_att:.6f}, tilde_nu_-(N=10)={tnu:.6f} >= 0.5")

    elapsed = time.perf_counter() - t0
    print(f"\nALL CHECKS PASSED (elapsed: {elapsed:.4f} s)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
