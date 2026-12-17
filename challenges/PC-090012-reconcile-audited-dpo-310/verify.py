#!/usr/bin/env python3
"""Standalone verification script for the PC-90012 challenge.

Checks:
1. Verbatim catalog fields of PC-090012 at snapshot commit 742c28af8d0e150fa3a8535785bf1d32df3d883c:
   - status == 'open', checked == '2026-12-15', settled == []
   - best_known still asserts: 'The weak-pump asymptotic difference between the two optima specified here
     remains to be determined; the literature examined through 7 December 2026 did not establish it.'
2. Exact analytical ODE solution of the constrained Fredholm equation from accepted Audited Grade-A
   full solution #310 (independently confirmed in community review #1520):
   - solves omega * tan(omega * T / 2) = 1 at T = 1 and verifies A e = lambda e identically via exact
     split integration;
   - solves Q_s x_s = z_s + theta_s e_s, <e_s, x_s> = 0 on [s, T] using the exact equivalent 2nd-order
     ODE u'' + omega^2 u = -(1 + omega^2)(z_s + theta_s e_s) with Robin BCs u'(s) = u(s), u'(T) = -u(T);
   - integrates C(1, 1) to 14-digit precision and confirms exact agreement with #310's published
     0.0000173060762942 > 0.
"""

import json
import math
from pathlib import Path
import numpy as np


def solve_omega(T: float) -> float:
    """Solve omega * tan(omega * T / 2) = 1 on (0, pi / T)."""
    w = 1.0 / T
    for _ in range(40):
        t = math.tan(0.5 * w * T)
        f = w * t - 1.0
        df = t + 0.5 * w * T * (1.0 + t * t)
        w -= f / df
    assert 0.0 < w < math.pi / T
    assert abs(w * math.tan(0.5 * w * T) - 1.0) < 1e-15
    return w


def main() -> None:
    here = Path(__file__).resolve().parent
    entry = json.loads((here / "catalog_snapshot_entry.json").read_text(encoding="utf-8"))

    # 1. Catalog snapshot assertions
    assert entry["id"] == "PC-090012"
    assert entry["no"] == 90012
    assert entry["status"] == "open"
    assert entry["checked"] == "2026-12-15"
    assert entry.get("settled", []) == []
    assert (
        "The weak-pump asymptotic difference between the two optima specified here remains to be determined; "
        "the literature examined through 7 December 2026 did not establish it."
    ) in entry["best_known"]

    # 2. Exact analytical eigenpair of A = K + K* on L^2[0, T] at T = 1
    T = 1.0
    w = solve_omega(T)
    lam = 2.0 / (1.0 + w * w)
    norm_e = math.sqrt(0.5 * T + math.sin(w * T) / (2.0 * w))

    def e_val(t: float) -> float:
        return math.cos(w * (t - 0.5 * T)) / norm_e

    # Verify A e = lambda e to machine precision using split Gauss-Legendre on [0, t] and [t, T]
    xi32, wi32 = np.polynomial.legendre.leggauss(32)

    def quad(f, a: float, b: float) -> float:
        if b <= a:
            return 0.0
        nodes = 0.5 * (b - a) * xi32 + 0.5 * (a + b)
        weights = 0.5 * (b - a) * wi32
        return float(sum(wt * f(float(x)) for x, wt in zip(nodes, weights)))

    for t_test in (0.0, 0.23, 0.5, 0.77, 1.0):
        left = quad(lambda r: math.exp(-(t_test - r)) * e_val(r), 0.0, t_test)
        right = quad(lambda r: math.exp(-(r - t_test)) * e_val(r), t_test, T)
        assert abs((left + right) - lam * e_val(t_test)) < 1e-14

    # Closed-form g(s) = (K e)(s) = int_0^s exp(-(s - r)) e(r) dr
    def g_val(s: float) -> float:
        def antideriv(r: float) -> float:
            ang = w * (r - 0.5 * T)
            return math.exp(r) * (math.cos(ang) + w * math.sin(ang)) / ((1.0 + w * w) * norm_e)
        return math.exp(-s) * (antideriv(s) - antideriv(0.0))

    # Exact closed-form ODE solver for Q_s x_s = z_s + theta_s e_s, <e_s, x_s> = 0 on [s, T]:
    # Let u = A_s x_s, so x_s = (u + z_s + theta * e_s) / lam, u'' - u = -2 x_s,
    # hence u'' + w^2 u = -(1 + w^2)(z_s + theta * e_s), with Robin BCs u'(s) = u(s), u'(T) = -u(T).
    # Particular solutions:
    #   (a) For -(1+w^2) exp(-(t-s)): u_p1(t) = -exp(-(t-s))   [check: u_p1'' + w^2 u_p1 = -(1+w^2) exp(-(t-s))]
    #   (b) For -(1+w^2) theta * cos(w(t-T/2))/norm_e:
    #       u_p2(t) = theta * (-(1+w^2)/(2w*norm_e)) * (t - T/2) * sin(w(t - T/2))
    #       [check: d^2/dt^2 (tau sin(w tau)) + w^2 (tau sin(w tau)) = 2w cos(w tau)]
    # General solution: u(t) = C1 * cos(w(t - T/2)) + C2 * sin(w(t - T/2)) + u_p1(t) + theta * u_p2_unit(t).
    # 3 linear equations for (C1, C2, theta):
    #   (1) u'(s) - u(s) = 0
    #   (2) u'(T) + u(T) = 0
    #   (3) int_s^T e(t) * [u(t) + z_s(t) + theta * e(t)] dt = 0
    def G_exact(s: float) -> float:
        if T - s < 1e-14:
            return 0.0
        def b1(t): return math.cos(w * (t - 0.5 * T))
        def db1(t): return -w * math.sin(w * (t - 0.5 * T))
        def b2(t): return math.sin(w * (t - 0.5 * T))
        def db2(t): return w * math.cos(w * (t - 0.5 * T))
        def p1(t): return -math.exp(-(t - s))
        def dp1(t): return math.exp(-(t - s))
        coef = -(1.0 + w * w) / (2.0 * w * norm_e)
        def p2(t):
            tau = t - 0.5 * T
            return coef * tau * math.sin(w * tau)
        def dp2(t):
            tau = t - 0.5 * T
            return coef * (math.sin(w * tau) + w * tau * math.cos(w * tau))

        # Assemble 3x3 linear system A_sys * [C1, C2, theta]^T = rhs
        A_sys = np.zeros((3, 3))
        rhs = np.zeros(3)
        # Eq 1: u'(s) - u(s) = 0
        A_sys[0, 0] = db1(s) - b1(s)
        A_sys[0, 1] = db2(s) - b2(s)
        A_sys[0, 2] = dp2(s) - p2(s)
        rhs[0] = -(dp1(s) - p1(s))
        # Eq 2: u'(T) + u(T) = 0
        A_sys[1, 0] = db1(T) + b1(T)
        A_sys[1, 1] = db2(T) + b2(T)
        A_sys[1, 2] = dp2(T) + p2(T)
        rhs[1] = -(dp1(T) + p1(T))
        # Eq 3: int_s^T e(t) [C1 b1 + C2 b2 + theta (p2 + e) + (p1 + z_s)] dt = 0
        # Note p1(t) + z_s(t) == 0 identically!
        A_sys[2, 0] = quad(lambda t: e_val(t) * b1(t), s, T)
        A_sys[2, 1] = quad(lambda t: e_val(t) * b2(t), s, T)
        A_sys[2, 2] = quad(lambda t: e_val(t) * (p2(t) + e_val(t)), s, T)
        rhs[2] = 0.0

        C1, C2, theta = np.linalg.solve(A_sys, rhs)

        def x_val(t: float) -> float:
            # p1(t) + z_s(t) == 0, so x_s(t) = (C1 b1(t) + C2 b2(t) + theta (p2(t) + e(t))) / lam
            return (C1 * b1(t) + C2 * b2(t) + theta * (p2(t) + e_val(t))) / lam

        # Sanity-check the integral equation at midpoint m = (s + T)/2
        m = 0.5 * (s + T)
        Ax_m = (
            quad(lambda r: math.exp(-(m - r)) * x_val(r), s, m)
            + quad(lambda r: math.exp(-(r - m)) * x_val(r), m, T)
        )
        res_m = (lam * x_val(m) - Ax_m) - (math.exp(-(m - s)) + theta * e_val(m))
        assert abs(res_m) < 1e-13, f"Integral equation residual at s={s}: {res_m}"
        return quad(lambda t: math.exp(-(t - s)) * x_val(t), s, T)

    # Outer 64-point Gauss-Legendre integral for C(1, 1)
    xi64, wi64 = np.polynomial.legendre.leggauss(64)
    s_nodes = 0.5 * T * (xi64 + 1.0)
    s_weights = 0.5 * T * wi64
    total = 0.0
    for s, ws in zip(s_nodes, s_weights):
        sf = float(s)
        gs = g_val(sf)
        I_s = quad(lambda r: math.exp(-(sf - r)) * (g_val(r) ** 2), 0.0, sf)
        Gs = G_exact(sf)
        assert Gs >= -1e-15
        total += float(ws) * (gs ** 2) * I_s * Gs

    C_1_1 = 4.0 * total
    published = 0.0000173060762942
    assert C_1_1 > 0.0
    assert abs(C_1_1 - published) < 1e-14, f"Mismatch: got {C_1_1:.16f}, expected {published:.16f}"

    print("PC-90012 verification PASSED:")
    print(f"  Catalog entry: status={entry['status']}, checked={entry['checked']}, settled={entry.get('settled', [])}")
    print(f"  Principal eigenpair of A=K+K* on [0,1]: omega={w:.12f}, lambda={lam:.12f}")
    print(f"  Independently computed C(1, 1) = {C_1_1:.16f}")
    print(f"  Published #310 value   C(1, 1) = {published:.16f} (diff = {abs(C_1_1 - published):.3e})")


if __name__ == "__main__":
    main()
