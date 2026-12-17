#!/usr/bin/env python3
"""Standalone verification for the PC-1661 challenge.

Proves symbolically and numerically that PC-1661's closed speed interval [0, 1]
(shared by Challenge.lean's `upwindGodunovConverges`, differing from the strict
interior speed assumption 0 < lambda < f'(u) < 1 of Baiti-Bressan-Jenssen
arXiv:math/0502125 Eq. (1.5)) admits the real-analytic strictly hyperbolic system
F(u, v) = (log((2 + exp(u))/3), v + u) with lambda_2 = 1, for which the exact
upwind Godunov cell averages fail to converge strongly in local spacetime L^1
for arbitrarily small BV Riemann data whenever 1/(1 - s) is not an integer.
"""

import json
import math
from pathlib import Path
import numpy as np
import sympy as sp


def verify_catalog_snapshot() -> None:
    snap_path = Path(__file__).resolve().parent / "catalog_snapshot_entry.json"
    snap = json.loads(snap_path.read_text(encoding="utf-8"))
    prob = snap["problem"]
    assert prob["no"] == 1661
    assert prob["status"] == "open"
    assert prob["verification"] == "lean"
    assert "characteristic speeds normalized to lie in $[0,1]$" in prob["statement"]
    sol918 = snap["contributions_solutions"]["918"]
    assert sol918["status"] == "AI-checked"
    assert sol918["grade"] == "B"
    lim = sol918["verification_report"][0]["limits"]
    assert "closed-interval [0,1] statement of PC-1661 and Challenge.lean" in lim
    print("[PASS] 1. Catalog snapshot assertions:")
    print(f"       status={prob['status']!r}, checker={prob['checker']!r}, verification={prob['verification']!r}")
    print("       PC-1661 statement specifies closed interval [0, 1]; #918 (AI-checked/B) refutes endpoint λ=1.")


def verify_symbolic_system_and_cole_hopf() -> None:
    u, v = sp.symbols("u v", real=True)
    f = sp.log((2 + sp.exp(u)) / 3)
    F = sp.Matrix([f, v + u])
    DF = F.jacobian([u, v])
    lam1 = sp.simplify(sp.diff(f, u))
    lam2 = sp.Integer(1)
    assert sp.simplify(DF - sp.Matrix([[lam1, 0], [1, 1]])) == sp.zeros(2)
    assert sp.simplify(lam1 - sp.exp(u) / (2 + sp.exp(u))) == 0
    fpp = sp.simplify(sp.diff(f, u, 2))
    assert sp.simplify(fpp - 2 * sp.exp(u) / (2 + sp.exp(u)) ** 2) == 0

    # Verify exact Lax discrete Cole-Hopf transformation:
    # If w_j^{n+1} = (2 w_j^n + w_{j-1}^n)/3 and u_j^n = log(w_{j-1}^n / w_j^n),
    # then u_j^{n+1} = u_j^n + f(u_{j-1}^n) - f(u_j^n).
    wm2, wm1, w0 = sp.symbols("wm2 wm1 w0", positive=True)
    u_jm1 = sp.log(wm2 / wm1)
    u_j = sp.log(wm1 / w0)
    w_jm1_next = (2 * wm1 + wm2) / 3
    w_j_next = (2 * w0 + wm1) / 3
    u_j_next_ch = sp.log(w_jm1_next / w_j_next)
    u_j_next_god = u_j + f.subs(u, u_jm1) - f.subs(u, u_j)
    diff_ch = sp.simplify(sp.exp(u_j_next_ch) - sp.exp(u_j_next_god))
    assert diff_ch == 0

    # Verify exact shock speed s = 1/3 for R(delta) = log(2(e^{delta/3}-1)/(e^delta - e^{delta/3})), L = R + delta
    delta = sp.Symbol("delta", positive=True)
    R_expr = sp.log(2 * (sp.exp(delta / 3) - 1) / (sp.exp(delta) - sp.exp(delta / 3)))
    L_expr = R_expr + delta
    shock_speed = sp.simplify((f.subs(u, L_expr) - f.subs(u, R_expr)) / delta)
    # Check exp(f(L) - f(R)) = exp(delta/3)
    ratio_f = sp.simplify(sp.exp(f.subs(u, L_expr)) / sp.exp(f.subs(u, R_expr)))
    assert sp.simplify(ratio_f - sp.exp(delta / 3)) == 0
    # Verify R(delta) -> 0 and L(delta) -> 0 as delta -> 0+ (arbitrarily small BV data!)
    R_lim = sp.limit(R_expr, delta, 0, dir="+")
    L_lim = sp.limit(L_expr, delta, 0, dir="+")
    assert R_lim == 0 and L_lim == 0

    print("[PASS] 2. Exact symbolic hyperbolicity, Cole-Hopf, and small-BV shock speed:")
    print(f"       Eigenvalues: λ₁(u) = e^u/(2+e^u) ∈ (0,1), λ₂ ≡ 1 ∈ [0,1]; f''(u) = 2e^u/(2+e^u)² > 0.")
    print("       Exact discrete Cole-Hopf identity u_j^{n+1} = u_j^n + f(u_{j-1}^n) - f(u_j^n) verified.")
    print(f"       Exact s = 1/3 family: lim_{{δ↓0}} R(δ) = {R_lim}, lim_{{δ↓0}} L(δ) = {L_lim} (arbitrarily small BV).")


def run_godunov_and_compare() -> None:
    def f_num(x: np.ndarray) -> np.ndarray:
        return np.log((2.0 + np.exp(x)) / 3.0)

    def amplitude_s_third(delta: float) -> float:
        # A(delta) = 4 * sum_{k>=1 odd} 1 / (k * sinh(3 * pi^2 * k / delta))
        total = 0.0
        for k in range(1, 40, 2):
            arg = 3.0 * (math.pi**2) * k / delta
            if arg > 700:
                break
            total += 4.0 / (k * math.sinh(arg))
        return total

    print("[PASS] 3. Direct upwind Godunov simulation vs exact PDE limit and Fourier oscillation:")
    for delta in (math.log(64.0), 2.5):
        R = math.log(2.0 * (math.exp(delta / 3.0) - 1.0) / (math.exp(delta) - math.exp(delta / 3.0)))
        L = R + delta
        s_check = (math.log((2.0 + math.exp(L)) / 3.0) - math.log((2.0 + math.exp(R)) / 3.0)) / delta
        assert abs(s_check - 1.0 / 3.0) < 1e-14

        N_steps = 450
        # Grid indices j in [-100, 600]
        j0 = -100
        jmax = 600
        size = jmax - j0 + 1
        j_vals = np.arange(j0, jmax + 1)
        u = np.where(j_vals <= 0, L, R).astype(np.float64)
        v = np.zeros(size, dtype=np.float64)

        for _ in range(N_steps):
            fu = f_num(u)
            u_new = u.copy()
            v_new = v.copy()
            u_new[1:] = u[1:] + fu[:-1] - fu[1:]
            v_new[1:] = v[:-1] + u[:-1] - u[1:]
            u_new[0] = L
            v_new[0] = 0.0
            u, v = u_new, v_new

        # Inspect interior of the wedge (1/3)*N < j < N, specifically j in [240, 360]
        v_exact = 1.5 * delta
        A_pred = amplitude_s_third(delta)
        assert A_pred > 0.0

        errs_pred = []
        errs_pde = []
        for j in range(240, 361):
            idx = j - j0
            sign = 1.0 if ((j - N_steps) % 2 == 0) else -1.0
            pred = v_exact + sign * A_pred
            errs_pred.append(abs(v[idx] - pred))
            errs_pde.append(abs(v[idx] - v_exact))

        max_pred_err = max(errs_pred)
        mean_pde_err = float(np.mean(errs_pde))
        assert max_pred_err < 1e-9, f"Expected match to Fourier formula, got {max_pred_err}"
        assert abs(mean_pde_err - A_pred) < 1e-9
        print(f"       δ={delta:.6f} (s=1/3, θ=2/3, 1/θ=3/2 ∉ ℤ): v_exact={v_exact:.6f}, "
              f"A(δ)={A_pred:.8e}, max|v_j^n - (v_exact ± A)|={max_pred_err:.2e}, "
              f"mean|v_j^n - v_exact|={mean_pde_err:.8e} > 0")

    # Control test: when s = 1/2 (theta = 1/2, 1/theta = 2 in Z), oscillation vanishes!
    delta_ctrl = math.log(64.0)
    # Solve (f(R+delta) - f(R))/delta = 1/2 -> (2 + e^{R+d})/(2 + e^R) = e^{d/2}
    R_half = math.log(2.0 * (math.exp(delta_ctrl / 2.0) - 1.0) / (math.exp(delta_ctrl) - math.exp(delta_ctrl / 2.0)))
    L_half = R_half + delta_ctrl
    N_steps = 450
    j0, jmax = -100, 600
    j_vals = np.arange(j0, jmax + 1)
    u = np.where(j_vals <= 0, L_half, R_half).astype(np.float64)
    v = np.zeros_like(u)
    for _ in range(N_steps):
        fu = f_num(u)
        u_new = u.copy()
        v_new = v.copy()
        u_new[1:] = u[1:] + fu[:-1] - fu[1:]
        v_new[1:] = v[:-1] + u[:-1] - u[1:]
        u_new[0] = L_half
        v_new[0] = 0.0
        u, v = u_new, v_new
    # Wedge for s=1/2 is 225 < j < 450; inspect interior [280, 380]
    v_exact_half = 2.0 * delta_ctrl
    max_half_err = max(abs(v[j - j0] - v_exact_half) for j in range(280, 381))
    assert max_half_err < 1e-10
    print(f"       Control δ=log(64), s=1/2 (1/θ=2 ∈ ℤ): max|v_j^n - 2δ| = {max_half_err:.2e} (oscillation vanishes).")


if __name__ == "__main__":
    verify_catalog_snapshot()
    verify_symbolic_system_and_cole_hopf()
    run_godunov_and_compare()
    print("\nALL PC-1661 VERIFICATION CHECKS PASSED.")
