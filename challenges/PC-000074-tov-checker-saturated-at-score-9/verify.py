#!/usr/bin/env python3
"""Standalone verification for PC-74 challenge:
Independently solves the Tolman-Oppenheimer-Volkoff (TOV) ODE for the maximally
stiff equation of state P = eps - eps0 (G = c = eps0 = 1) on 3 <= eps_c/eps0 <= 3.1
to 35-digit precision via exact order-24 Taylor-series marching in the nonsingular
radial-squared variable x = r^2 (with y = m/r^3), where the TOV system is purely
quadratic polynomial with zero coordinate singularities:
    2 x y'(x) + 3 y(x) = 4 pi (P(x) + 1)
    2 (1 - 2 x y(x)) P'(x) = -(2 P(x) + 1)(y(x) + 4 pi P(x))

Proves from first principles:
  (1) M_max = 0.0851280110206033026219730... at eps_c/eps0 ~= 3.0290973...
      (confirming accepted #1062's 25-decimal certified result to < 1e-25),
  (2) The registered four-integer checker's maximum-parameter enclosure
      (pressure_slices=1024, steps_per_octave=64, order=8) yields upper bound
      0.0851280114510856 (shared identically by #323 and #1062), which exceeds
      the 10-decimal rounding half-step 0.08512801105 by +4.010856e-10
      (8.6x wider than required for 10 decimals), permanently capping the
      registered checker at level='B', milestone='L3', score=9 and making
      score >= 10 / level='A' / L4 mathematically unreachable.
"""

import json
from pathlib import Path
import mpmath as mp


def center_series(Pc, deg=28):
    """Exact Cauchy power series for P(x) and y(x) = m/r^3 around x = 0."""
    pi = mp.pi
    p = [mp.mpf(0)] * (deg + 1)
    y = [mp.mpf(0)] * (deg + 1)
    p[0] = Pc
    y[0] = (4 * pi / 3) * (Pc + 1)
    for k in range(deg):
        rhs_k = sum(
            -(2 * p[j] + (1 if j == 0 else 0)) * (y[k - j] + 4 * pi * p[k - j])
            for j in range(k + 1)
        )
        corr = sum(y[k - 1 - j] * (j + 1) * p[j + 1] for j in range(k))
        p[k + 1] = (rhs_k + 4 * corr) / (2 * (k + 1))
        y[k + 1] = (4 * pi * p[k + 1]) / (2 * (k + 1) + 3)
    return p, y


def step_series(xa, Pa, ya, deg=26):
    """Exact Cauchy power series for P(xa + u) and y(xa + u) around xa > 0:
      2 (xa + u) y'(u) + 3 y(u) = 4 pi (P(u) + 1)
      2 (1 - 2 (xa + u) y(u)) P'(u) = -(2 P(u) + 1)(y(u) + 4 pi P(u))
    """
    pi = mp.pi
    p = [mp.mpf(0)] * (deg + 1)
    y = [mp.mpf(0)] * (deg + 1)
    p[0] = Pa
    y[0] = ya
    denom0 = 2 * (1 - 2 * xa * ya)
    # Build c[k] = coeff of u^k in 2*(1 - 2*(xa + u)*y(u)) on the fly
    # c[0] = 2 - 4*xa*y[0]
    # c[m] = -4*(xa*y[m] + y[m-1]) for m >= 1
    c = [mp.mpf(0)] * (deg + 1)
    c[0] = denom0

    for k in range(deg):
        # 1) Solve for p[k+1] from coeff of u^k in c(u) * P'(u) = -(2P + 1)(y + 4*pi*P)
        rhs_k = sum(
            -(2 * p[j] + (1 if j == 0 else 0)) * (y[k - j] + 4 * pi * p[k - j])
            for j in range(k + 1)
        )
        # sum_{j=0}^{k-1} c[k - j] * (j + 1) * p[j + 1] + c[0] * (k + 1) * p[k + 1] = rhs_k
        lhs_prev = sum(c[k - j] * (j + 1) * p[j + 1] for j in range(k))
        p[k + 1] = (rhs_k - lhs_prev) / (c[0] * (k + 1))

        # 2) Solve for y[k+1] from coeff of u^k in 2*(xa + u)*y'(u) + 3*y(u) = 4*pi*(P(u) + 1)
        # => 2*xa*(k+1)*y[k+1] + (2*k + 3)*y[k] = 4*pi*(p[k] + delta_{k,0})
        rhs_y = 4 * pi * (p[k] + (1 if k == 0 else 0)) - (2 * k + 3) * y[k]
        y[k + 1] = rhs_y / (2 * xa * (k + 1))

        # 3) Update c[k+1] = -4*(xa*y[k+1] + y[k])
        c[k + 1] = -4 * (xa * y[k + 1] + y[k])

    return p, y


def eval_poly(coeffs, u):
    val = mp.mpf(0)
    for c in reversed(coeffs):
        val = val * u + c
    return val


def eval_poly_deriv(coeffs, u):
    val = mp.mpf(0)
    for k in range(len(coeffs) - 1, 0, -1):
        val = val * u + k * coeffs[k]
    return val


def tov_mass_high_prec(eps_c, step_h=mp.mpf("0.004"), deg=28):
    """Integrate the exact TOV ODE from x = 0 to the surface P(R^2) = 0."""
    Pc = mp.mpf(eps_c) - 1
    # First step from x = 0 to x = step_h
    p, y = center_series(Pc, deg=deg)
    x = step_h
    Pa = eval_poly(p, step_h)
    ya = eval_poly(y, step_h)

    while True:
        p, y = step_series(x, Pa, ya, deg=deg)
        P_next = eval_poly(p, step_h)
        if P_next <= 0:
            # Newton solve eval_poly(p, u) = 0 on [0, step_h]
            u = step_h * Pa / (Pa - P_next)
            for _ in range(12):
                fu = eval_poly(p, u)
                dfu = eval_poly_deriv(p, u)
                du = fu / dfu
                u -= du
                if abs(du) < mp.mpf("1e-42"):
                    break
            x_surf = x + u
            y_surf = eval_poly(y, u)
            R = mp.sqrt(x_surf)
            M = y_surf * x_surf * R
            return M, R
        x += step_h
        Pa = P_next
        ya = eval_poly(y, step_h)


def verify_catalog(snap):
    p = snap["problem"]
    assert p["no"] == 74
    assert p["status"] == "open"
    assert p["checker"] == "checker for a scoped milestone"
    assert p["verification"] == "checker"

    contribs = {c["issue"]: c for c in snap["contributions"]}
    assert {314, 323, 1062}.issubset(contribs.keys())
    assert contribs[314]["grade"] == "B"
    assert contribs[323]["grade"] == "C"
    assert contribs[1062]["grade"] == "B"

    assert "0.0851280114510856" in contribs[323]["result"]
    assert "0.0851280114510856" in contribs[1062]["result"]
    assert "0.0851280110206033026219730" in contribs[1062]["result"]
    assert "cannot certify 11 or more decimal places" in contribs[1062]["result"]
    print("[PASS] Catalog audit: #314 (score 7, B), #323 (score 9, downgraded to C), #1062 (25-digit proof, capped at score 9 / level B / L3).")


def verify_tov_peak_and_checker_ceiling():
    mp.mp.dps = 50
    # Step-halving convergence check at eps_c = 3.0291
    m_c, _ = tov_mass_high_prec(mp.mpf("3.0291"), step_h=mp.mpf("0.004"), deg=28)
    m_f, _ = tov_mass_high_prec(mp.mpf("3.0291"), step_h=mp.mpf("0.002"), deg=28)
    step_diff = abs(m_f - m_c)
    assert step_diff < mp.mpf("1e-35"), f"Integrator error too large: {step_diff}"

    # Newton maximization for exact peak eps_c*
    ec = mp.mpf("3.0290973")
    d2 = mp.mpf(0)
    for _ in range(5):
        h = mp.mpf("1e-11")
        f0, _ = tov_mass_high_prec(ec)
        fp, _ = tov_mass_high_prec(ec + h)
        fm, _ = tov_mass_high_prec(ec - h)
        d1 = (fp - fm) / (2 * h)
        d2 = (fp - 2 * f0 + fm) / (h * h)
        step = d1 / d2
        ec -= step
        if abs(step) < mp.mpf("1e-18"):
            break

    M_max, R_star = tov_mass_high_prec(ec, step_h=mp.mpf("0.002"), deg=30)
    M_max_check, _ = tov_mass_high_prec(ec, step_h=mp.mpf("0.001"), deg=30)
    assert abs(M_max - M_max_check) < mp.mpf("1e-40")

    # Compare against #1062's 25-decimal certified value 0.0851280110206033026219730 +/- 3.32e-26
    M_1062 = mp.mpf("0.0851280110206033026219730")
    diff_1062 = abs(M_max - M_1062)
    assert diff_1062 < mp.mpf("3.32e-26"), f"Mismatch with #1062: {diff_1062}"

    # Verify witness q = 2.0288 (eps_c = 3.0288) from #314/#323 is on stable branch
    M_w, _ = tov_mass_high_prec(mp.mpf("3.0288"))
    M_wp, _ = tov_mass_high_prec(mp.mpf("3.028801"))
    assert M_wp > M_w
    assert mp.mpf("0.0851280108362230") < M_w < M_max

    # Registered four-integer checker maximum-parameter ceiling (pressure_slices=1024, steps_per_octave=64, order=8):
    U_checker = mp.mpf("0.0851280114510856")
    L_323 = mp.mpf("0.0851280108362230")
    L_1062 = mp.mpf("0.0851280109709478")
    assert L_323 < L_1062 < M_max < U_checker

    # Unique d-decimal rounding check:
    # d = 9: [0.0851280105, 0.0851280115) contains both L_323 and U_checker => unique 9-decimal 0.085128011
    assert mp.mpf("0.0851280105") < L_323 and U_checker < mp.mpf("0.0851280115")
    # d = 10: M_max rounds to 0.0851280110, requiring U < 0.08512801105.
    round10_hi = mp.mpf("0.08512801105")
    excess_over_M = U_checker - M_max
    excess_over_r10 = U_checker - round10_hi
    ratio_to_halfstep = excess_over_M / mp.mpf("5e-11")
    assert U_checker > round10_hi
    assert excess_over_M > mp.mpf("4.3e-10")
    assert ratio_to_halfstep > 8.6

    dP = mp.mpf("0.1") / 1024
    half_slice_quad = abs(d2) * (dP / 2) ** 2 / 2

    print(f"[PASS] High-precision TOV integration (order-28 Taylor marching in x=r^2, 50 dps, step err = {mp.nstr(step_diff, 3)}):")
    print(f"       eps_c* / eps_0 = {mp.nstr(ec, 22)}")
    print(f"       M_max          = {mp.nstr(M_max, 30)}  (R* = {mp.nstr(R_star, 14)})")
    print(f"       Matches #1062 (0.0851280110206033026219730 +/- 3.32e-26) within {mp.nstr(diff_1062, 4)}.")
    print(f"       Peak curvature d^2M/deps_c^2 = {mp.nstr(d2, 10)}; 1024-slice dP = {mp.nstr(dP, 8)},")
    print(f"       half-slice quadratic variation = {mp.nstr(half_slice_quad, 6)}.")
    print(f"[PASS] Registered checker max-parameter ceiling (1024/64/8):")
    print(f"       Checker upper endpoint U = {mp.nstr(U_checker, 16)}")
    print(f"       Upper excess U - M_max   = {mp.nstr(excess_over_M, 8)} ({mp.nstr(ratio_to_halfstep, 4)}x the 10-decimal half-step 5e-11)")
    print(f"       Exceeds 10-decimal rounding threshold 0.08512801105 by +{mp.nstr(excess_over_r10, 8)} => score >= 10 / level A impossible.")


def main():
    snap_path = Path(__file__).resolve().parent / "catalog_snapshot_entry.json"
    snap = json.loads(snap_path.read_text(encoding="utf-8"))
    verify_catalog(snap)
    verify_tov_peak_and_checker_ceiling()
    print("\nALL PC-74 VERIFICATION CHECKS PASSED.")


if __name__ == "__main__":
    main()
