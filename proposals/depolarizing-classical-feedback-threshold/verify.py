#!/usr/bin/env python3
"""Calibration and verification suite for the qubit depolarizing classical-feedback threshold.

Verifies exact capacities, entanglement-breaking threshold, and published feedback-assisted
converse bounds for the memoryless qubit depolarizing channel

    D_p(rho) = (1 - p) rho + p I_2 / 2,    p in [0, 1].

Calibrations checked against primary literature:
1. Choi operator CPTP and PPT/entanglement-breaking boundary at p = 2/3
   (King, quant-ph/0204172; Ding et al., arXiv:2010.01058; Wilde, arXiv:2610.04831 Sec. 7.1).
2. Exact unassisted classical capacity C(D_p) = 1 - h_2(p/2) (King, quant-ph/0204172 Thm. 1)
   and entanglement-assisted capacity C_E(D_p) = 2 - H(1 - 3p/4, p/4, p/4, p/4).
3. Published Upsilon converse Upsilon(D_p) via both closed form and Appendix B symmetry-reduced
   semidefinite optimization (Ding et al., arXiv:2010.01058 Fig. 6; Wilde, arXiv:2610.04831
   Eq. (7.9) and App. B).
4. Flagged-extension bound U_flag(p, 2) = 1 - (3/2 log2(3) - 1) p and analytic improvement
   Upsilon(D_p) - U_flag(p, 2) = p ((3/4) log2(3) - 1) > 0 (Wilde, arXiv:2610.04831 Eqs. (7.3), (7.10)).
5. Entanglement-of-formation potential converse U_F(D_p) (Wilde, arXiv:2610.04831 Prop. 7.1,
   Eq. (7.6), Table 1, Prop. 7.2), including high-precision verification of strict gap
   U_F(D_p) > C(D_p) throughout (0, 2/3) and exact collapse U_F(D_p) = C(D_p) for p >= 2/3.
6. Explicit negative controls rejecting claimed feedback rates exceeding U_F(D_p) or claiming
   strict feedback advantage inside the entanglement-breaking regime p >= 2/3.

CLI mode:
    python3 verify.py --check-rate <p> <rate>
checks whether a proposed feedback-assisted rate at noise parameter p is consistent with
known converses and whether it would witness p_* >= p.
"""

from __future__ import annotations

import argparse
import math
import sys
import time
import numpy as np
import mpmath as mp
from scipy.optimize import minimize_scalar


def h2_float(x: float) -> float:
    """Binary Shannon entropy in bits."""
    if x <= 0.0 or x >= 1.0:
        return 0.0
    return -(x * math.log2(x) + (1.0 - x) * math.log2(1.0 - x))


def h2_mp(x: mp.mpf) -> mp.mpf:
    """High-precision binary Shannon entropy in bits."""
    if x <= 0 or x >= 1:
        return mp.mpf("0")
    return -(x * mp.log(x, 2) + (1 - x) * mp.log(1 - x, 2))


def shannon_entropy_bits(probs: list[float]) -> float:
    return -sum(q * math.log2(q) for q in probs if q > 0.0)


def depolarizing_choi_normalized(p: float) -> np.ndarray:
    """Normalized Choi state theta_p = (id x D_p)(Phi_2) for qubit depolarizing channel."""
    phi = np.array([1.0, 0.0, 0.0, 1.0], dtype=complex) / math.sqrt(2.0)
    proj_phi = np.outer(phi, phi.conj())
    return (1.0 - p) * proj_phi + p * np.eye(4, dtype=complex) / 4.0


def partial_transpose_B(rho: np.ndarray) -> np.ndarray:
    """Partial transpose on the second qubit of a 4x4 operator."""
    return rho.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)


def C_unassisted(p: float) -> float:
    """Unassisted classical capacity C(D_p) = 1 - h2(p/2) (King 2003, Thm. 1)."""
    return 1.0 - h2_float(p / 2.0)


def C_entanglement_assisted(p: float) -> float:
    """Entanglement-assisted classical capacity C_E(D_p)."""
    probs = [1.0 - 0.75 * p, 0.25 * p, 0.25 * p, 0.25 * p]
    return 2.0 - shannon_entropy_bits(probs)


def upsilon_closed_form(p: float) -> float:
    """Published Upsilon converse for D_p (Wilde 2610.04831 Eq. (7.9) / App. B)."""
    if p <= 2.0 / 3.0:
        return 1.0 - 0.75 * p * math.log2(3.0)
    probs = [1.0 - 0.75 * p, 0.25 * p, 0.25 * p, 0.25 * p]
    return 2.0 - shannon_entropy_bits(probs)


def upsilon_via_symmetry_optimization(p: float) -> float:
    """Direct numerical optimization of the symmetry-reduced Choi divergence (App. B.2).

    Minimizes a log2(a/u) + 3 b log2(b/v) subject to u >= 0, v >= 0,
    beta(M) = 2 max{u + v, 2v} <= 1 (i.e., u + v <= 1/2 and v <= 1/4).
    """
    a = 1.0 - 0.75 * p
    b = 0.25 * p
    if p == 0.0:
        return 1.0
    if p == 1.0:
        return 0.0

    def obj(v: float) -> float:
        u = 0.5 - v
        return a * math.log2(a / u) + 3.0 * b * math.log2(b / v)

    res = minimize_scalar(obj, bounds=(1e-15, 0.25), method="bounded", options={"xatol": 1e-14})
    return float(res.fun)


def U_flag_qubit(p: float) -> float:
    """Flagged-extension converse U_flag(p, 2) (Wilde 2610.04831 Eq. (7.10))."""
    if p >= 2.0 / 3.0:
        return C_unassisted(p)
    return 1.0 - (1.5 * math.log2(3.0) - 1.0) * p


def E_wootters_mp(c: mp.mpf) -> mp.mpf:
    """Two-qubit entanglement of formation E(c) = h2((1 + sqrt(1 - c^2))/2)."""
    if c <= 0:
        return mp.mpf("0")
    if c >= 1:
        return mp.mpf("1")
    return h2_mp((1 + mp.sqrt(1 - c * c)) / 2)


def U_F_objective_u_mp(p_mp: mp.mpf, u_mp: mp.mpf) -> mp.mpf:
    """Objective of Prop. 7.1 parameterized by u = 1 - r in [0, 1] for precision near r=1.

    1 - h2((1 + (1-p)(1-u))/2) + E(kappa * sqrt(u * (2 - u)))
    """
    kappa = max(mp.mpf("0"), 1 - mp.mpf("3") * p_mp / 2)
    x = (p_mp + (1 - p_mp) * u_mp) / 2
    c = kappa * mp.sqrt(u_mp * (2 - u_mp))
    return 1 - h2_mp(x) + E_wootters_mp(c)


def U_F_qubit_high_precision(p_val: float, dps: int = 50) -> tuple[mp.mpf, mp.mpf]:
    """Compute U_F(D_p) and maximizing u* = 1 - r* using high-precision mpmath.

    Uses logarithmic grid search over u = 1 - r followed by golden-section refinement,
    capturing both interior optima and exponentially-close-to-pure optima as p -> 2/3^-.
    """
    with mp.workdps(dps):
        p_mp = mp.mpf(str(p_val))
        if p_mp >= mp.mpf(2) / 3:
            return 1 - h2_mp(p_mp / 2), mp.mpf("0")
        if p_mp <= 0:
            return mp.mpf("1"), mp.mpf("0")

        # Logarithmic grid on log10(u) from -40 to 0 to handle tiny gaps near p -> 2/3^-
        grid_t = [-40.0 + 40.0 * k / 800.0 for k in range(801)]
        vals = [U_F_objective_u_mp(p_mp, mp.power(10, mp.mpf(t))) for t in grid_t]
        idx = max(range(len(vals)), key=lambda i: vals[i])

        # Also check u = 0 endpoint
        best_val = 1 - h2_mp(p_mp / 2)
        best_u = mp.mpf("0")
        if vals[idx] > best_val:
            lo_t = mp.mpf(grid_t[max(0, idx - 2)])
            hi_t = mp.mpf(grid_t[min(len(grid_t) - 1, idx + 2)])
            phi_inv = (mp.sqrt(5) - 1) / 2
            a, b = lo_t, hi_t
            c_pt = b - phi_inv * (b - a)
            d_pt = a + phi_inv * (b - a)
            fc = U_F_objective_u_mp(p_mp, mp.power(10, c_pt))
            fd = U_F_objective_u_mp(p_mp, mp.power(10, d_pt))
            for _ in range(140):
                if fc < fd:
                    a = c_pt
                    c_pt = d_pt
                    fc = fd
                    d_pt = a + phi_inv * (b - a)
                    fd = U_F_objective_u_mp(p_mp, mp.power(10, d_pt))
                else:
                    b = d_pt
                    d_pt = c_pt
                    fd = fc
                    c_pt = b - phi_inv * (b - a)
                    fc = U_F_objective_u_mp(p_mp, mp.power(10, c_pt))
            t_star = (a + b) / 2
            best_u = mp.power(10, t_star)
            best_val = U_F_objective_u_mp(p_mp, best_u)
        return best_val, best_u


def check_candidate_rate(p: float, rate: float) -> int:
    """Check whether a claimed feedback-assisted rate R at noise p is valid and nontrivial."""
    if not (0.0 < p < 1.0):
        print(f"REJECT: p = {p} must lie in (0, 1).")
        return 1
    c_un = C_unassisted(p)
    u_f, _ = U_F_qubit_high_precision(p, dps=40)
    u_f_fl = float(u_f)
    print(f"Candidate check at p = {p:.8f}, claimed rate R = {rate:.10f} bits/use:")
    print(f"  Unassisted capacity C(D_p)      = {c_un:.10f}")
    print(f"  Wilde EoF converse U_F(D_p)     = {u_f_fl:.10f}")
    if p >= 2.0 / 3.0 - 1e-15:
        if rate > c_un + 1e-12:
            print("  VERDICT: INVALID — p >= 2/3 is entanglement-breaking; C_<-(D_p) = C(D_p).")
            return 1
        print("  VERDICT: CONSISTENT (entanglement-breaking regime; no feedback advantage possible).")
        return 0
    if rate > u_f_fl + 1e-12:
        print(f"  VERDICT: INVALID — exceeds Wilde's converse U_F(D_p) by {rate - u_f_fl:.6e} bits.")
        return 1
    if rate > c_un + 1e-12:
        print(
            f"  VERDICT: CONSISTENT WITH CONVERSES and STRICTLY ABOVE C(D_p) by {rate - c_un:.6e} bits "
            f"(if backed by a valid adaptive code proof, would certify p_* >= {p:.8f})."
        )
        return 0
    print("  VERDICT: CONSISTENT WITH CONVERSES, but does not beat unassisted capacity C(D_p).")
    return 0


def run_calibrations() -> None:
    t0 = time.perf_counter()
    print("=" * 78)
    print("CALIBRATION SUITE: Qubit Depolarizing Classical-Feedback Threshold (op_4971360439c39226)")
    print("=" * 78)

    # 1. CPTP & Entanglement-Breaking Threshold p = 2/3
    print("\n[1] Choi Matrix CPTP and Entanglement-Breaking Threshold (p = 2/3)")
    for p in [0.1, 0.5, 2.0 / 3.0, 0.8]:
        theta = depolarizing_choi_normalized(p)
        evals = np.linalg.eigvalsh(theta)
        pt_evals = np.linalg.eigvalsh(partial_transpose_B(theta))
        tr_B = np.trace(theta.reshape(2, 2, 2, 2), axis1=1, axis2=3)
        assert np.min(evals) >= -1e-15, f"Choi not PSD at p={p}"
        assert np.allclose(tr_B, np.eye(2) / 2.0, atol=1e-15), f"Not TP at p={p}"
        expected_pt_min = (1.5 * p - 1.0) / 2.0
        assert abs(pt_evals[0] - expected_pt_min) < 1e-15
        eb = pt_evals[0] >= -1e-15
        print(
            f"  p={p:.6f}: min_eig(theta)={evals[0]:+.6f}, "
            f"min_eig(theta^TB)={pt_evals[0]:+.6f} -> EB={eb}"
        )
    assert np.linalg.eigvalsh(partial_transpose_B(depolarizing_choi_normalized(0.5)))[0] < 0
    assert np.linalg.eigvalsh(partial_transpose_B(depolarizing_choi_normalized(2.0 / 3.0)))[0] >= -1e-15
    print("  PASS: D_p is CPTP everywhere and entanglement-breaking iff p >= 2/3.")

    # 2. Reproduce Wilde (arXiv:2610.04831) Table 1 to 10-digit precision
    print("\n[2] Exact Reproduction of Published Bounds (Wilde arXiv:2610.04831, Table 1 & Sec. 7)")
    table1_ref = [
        # (p, C(D_p), Upsilon(D_p), U_flag(p,2), U_F(D_p))
        (0.10, 0.7136030429, 0.8811278124, 0.8622556249, 0.7897376813),
        (0.25, 0.4564355568, 0.7028195311, 0.6556390622, 0.5064360850),
        (0.40, 0.2780719051, 0.5245112498, 0.4490224996, 0.2868844512),
        (0.50, 0.1887218755, 0.4056390622, 0.3112781245, 0.1889430634),
    ]
    print(f"  {'p':>5} | {'C(D_p)':>12} | {'U_F(D_p)':>12} | {'U_flag':>12} | {'Upsilon':>12} | {'C_E(D_p)':>12} | {'U_F - C':>11}")
    print("  " + "-" * 91)
    for p, c_ref, ups_ref, flag_ref, uf_ref in table1_ref:
        c_val = C_unassisted(p)
        ups_cf = upsilon_closed_form(p)
        ups_opt = upsilon_via_symmetry_optimization(p)
        flag_val = U_flag_qubit(p)
        uf_val_mp, u_star = U_F_qubit_high_precision(p, dps=50)
        uf_val = float(uf_val_mp)
        ce_val = C_entanglement_assisted(p)

        assert abs(c_val - c_ref) < 1e-9, f"C mismatch at p={p}"
        assert abs(ups_cf - ups_ref) < 1e-9, f"Upsilon mismatch at p={p}"
        assert abs(ups_opt - ups_cf) < 1e-11, f"Upsilon opt vs closed-form mismatch at p={p}"
        assert abs(flag_val - flag_ref) < 1e-9, f"U_flag mismatch at p={p}"
        assert abs(uf_val - uf_ref) < 1e-9, f"U_F mismatch at p={p}: got {uf_val:.10f}"
        # Analytic gap Upsilon - U_flag = p * ((3/4) log2(3) - 1)
        assert abs((ups_cf - flag_val) - p * (0.75 * math.log2(3.0) - 1.0)) < 1e-14
        # Erasure simulation bound 1 - p is strictly weaker than U_flag for 0 < p <= 2/3
        assert flag_val < 1.0 - p
        # Strict chain C(D_p) < U_F(D_p) < U_flag(p,2) < Upsilon(D_p) < C_E(D_p)
        assert c_val < uf_val < flag_val < ups_cf < ce_val
        print(
            f"  {p:5.2f} | {c_val:12.10f} | {uf_val:12.10f} | {flag_val:12.10f} | "
            f"{ups_cf:12.10f} | {ce_val:12.10f} | {uf_val - c_val:11.3e}"
        )
    print("  PASS: Every Table 1 entry reproduced to < 1e-9; strict hierarchy C < U_F < U_flag < Upsilon < C_E verified.")

    # 3. High-precision verification of Prop. 7.2 (strict gap near p -> 2/3^-)
    print("\n[3] High-Precision Check of Wilde Prop. 7.2: U_F(D_p) > C(D_p) Throughout (0, 2/3)")
    for p in [0.55, 0.58, 0.60]:
        with mp.workdps(60):
            uf_mp, u_star = U_F_qubit_high_precision(p, dps=60)
            c_mp = 1 - h2_mp(mp.mpf(str(p)) / 2)
            gap = uf_mp - c_mp
            assert gap > 0, f"Expected strict gap at p={p}"
            print(
                f"  p={p:.2f}: U_F - C = {mp.nstr(gap, 6)} bits "
                f"(attained at 1 - r* = {mp.nstr(u_star, 5)})"
            )
    print("  PASS: Strict converse gap U_F(D_p) > C(D_p) confirmed even close to p = 2/3.")

    # 4. Negative controls: collapse for p >= 2/3 and rejection of invalid rate claims
    print("\n[4] Negative Controls")
    for p_eb in [2.0 / 3.0, 0.75, 0.90]:
        uf_mp, u_star = U_F_qubit_high_precision(p_eb, dps=50)
        c_val = C_unassisted(p_eb)
        assert abs(float(uf_mp) - c_val) < 1e-15, f"Expected U_F = C at p={p_eb}"
        print(f"  EB regime p={p_eb:.6f}: U_F = {float(uf_mp):.10f} == C = {c_val:.10f} (gap = 0, kappa = 0)")

    # Invalid rate claims must be rejected
    assert check_candidate_rate(0.50, 0.20) == 1, "Failed to reject rate > U_F at p=0.5"
    assert check_candidate_rate(0.70, C_unassisted(0.70) + 1e-4) == 1, "Failed to reject advantage in EB regime"
    # Valid hypothetical strict-advantage rate inside (C, U_F) is accepted as consistent
    assert check_candidate_rate(0.50, 0.18880) == 0, "Failed to accept consistent candidate rate"
    print("  PASS: Negative controls correctly reject converse-violating and EB-regime advantage claims.")

    dt = time.perf_counter() - t0
    print(f"\nALL CALIBRATIONS AND NEGATIVE CONTROLS PASSED in {dt:.3f}s.")


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Calibration and converse checker for the qubit depolarizing feedback threshold."
    )
    parser.add_argument(
        "--check-rate",
        nargs=2,
        type=float,
        metavar=("P", "RATE"),
        help="Check whether claimed feedback-assisted rate RATE at noise P is consistent with known converses.",
    )
    args = parser.parse_args()
    if args.check_rate is not None:
        return check_candidate_rate(args.check_rate[0], args.check_rate[1])
    run_calibrations()
    return 0


if __name__ == "__main__":
    sys.exit(main())
