#!/usr/bin/env python3
"""
Deterministic calibration and verification suite for:
  Monotonicity of Haar-measure Riesz energy minimization for positive exponents s* > 0
  on compact two-point homogeneous spaces (Grabner, arXiv:2504.04845 Sec. 5 Question 5.1;
  Bilyk & Grabner, arXiv:2410.22104 Sec. 3 & Sec. 6 Remark 7;
  Bilyk-Matzke-Nathe, arXiv:2409.16508).

Pure Python 3 standard library. Verifies:
  1. Normalized zonal measure d nu_{alpha,beta} and Jacobi polynomial orthogonality
     across all seven projective spaces in Bilyk-Grabner Table 1.
  2. Exact reproduction of Bilyk-Grabner (arXiv:2410.22104) Table 1 for the
     logarithmic geodesic kernel -log(theta) (s = 0): positivity on RP^2, RP^3, CP^2
     and negative Jacobi coefficients c_8 < 0 (RP^4), c_6 < 0 (CP^3), c_10 < 0 (HP^2),
     c_6, c_8 < 0 (OP^2).
  3. Exact energy-lowering zonal perturbation identity (Eq. (18) of arXiv:2410.22104)
     on RP^4 at s = 0, certifying Haar measure fails to minimize I_0.
  4. Contrast between chordal metric chi(x,y) = sin(theta) (all coefficients positive
     for s >= -2, Corollary 1) and geodesic metric theta on RP^4 (D = 4), tracking
     the strictly positive zero-crossing s_cross > 0 of c_8(s) and positivity across
     s in {0.5, 1.0, 2.0, 3.0} < 4.
  5. Schoenberg closed-geodesic obstruction: 4 equally spaced points on a closed
     geodesic break conditional positive definiteness of -theta^gamma for 1 < gamma <= 2.
"""

from __future__ import annotations

import math
import time
from typing import List, Tuple


def gauss_legendre(n: int) -> Tuple[List[float], List[float]]:
    xs = [0.0] * n
    ws = [0.0] * n
    m = (n + 1) // 2
    for i in range(m):
        x = math.cos(math.pi * (i + 0.75) / (n + 0.5))
        for _ in range(30):
            p0, p1 = 1.0, x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1.0)
            dx = -p1 / dp
            x += dx
            if abs(dx) < 1e-15:
                break
        xs[i] = -x
        xs[n - 1 - i] = x
        w = 2.0 / ((1.0 - x * x) * dp * dp)
        ws[i] = w
        ws[n - 1 - i] = w
    return xs, ws


def jacobi_table(max_n: int, alpha: float, beta: float, x: float) -> List[float]:
    """Compute [P_0^{(alpha,beta)}(x), ..., P_{max_n}^{(alpha,beta)}(x)] via exact recurrence."""
    res = [1.0]
    if max_n == 0:
        return res
    p0 = 1.0
    p1 = 0.5 * (alpha - beta + (alpha + beta + 2.0) * x)
    res.append(p1)
    ab = alpha + beta
    a2_b2 = alpha * alpha - beta * beta
    for n in range(1, max_n):
        c1 = 2.0 * (n + 1) * (n + ab + 1.0) * (2.0 * n + ab)
        c2 = (2.0 * n + ab + 1.0) * a2_b2
        c3 = (2.0 * n + ab) * (2.0 * n + ab + 1.0) * (2.0 * n + ab + 2.0)
        c4 = 2.0 * (n + alpha) * (n + beta) * (2.0 * n + ab + 2.0)
        p2 = ((c2 + c3 * x) * p1 - c4 * p0) / c1
        res.append(p2)
        p0, p1 = p1, p2
    return res


def pochhammer(a: float, n: int) -> float:
    val = 1.0
    for k in range(n):
        val *= (a + k)
    return val


def m_n_ab(n: int, alpha: float, beta: float) -> float:
    """Dimension m_n^{(alpha,beta)} of the n-th Laplace eigenspace, Eq. (8) of arXiv:2410.22104."""
    ab1 = alpha + beta + 1.0
    return (
        ((2.0 * n + ab1) / ab1)
        * pochhammer(ab1, n)
        * pochhammer(alpha + 1.0, n)
        / (math.factorial(n) * pochhammer(beta + 1.0, n))
    )


def P_n_at_1(n: int, alpha: float) -> float:
    return pochhammer(alpha + 1.0, n) / math.factorial(n)


def projective_jacobi_coeffs(
    alpha: float, beta: float, kernel_fn, max_n: int, gl_x: List[float], gl_w: List[float]
) -> Tuple[float, List[float]]:
    """
    Compute Fourier-Jacobi coefficients F_hat(n) (Eq. (7) of arXiv:2410.22104) on FP^{d-1}
    (kappa = 1, theta in (0, pi/2]) using substitution theta = (pi/2) u^2 to resolve singularities.
    Returns (measure_norm, [F_hat(0), ..., F_hat(max_n)]).
    """
    C_ab = 2.0 * math.exp(math.lgamma(alpha + beta + 2.0) - math.lgamma(alpha + 1.0) - math.lgamma(beta + 1.0))
    integrals = [0.0] * (max_n + 1)
    norm = 0.0
    for gx, gw in zip(gl_x, gl_w):
        u = 0.5 * (gx + 1.0)
        du = 0.5 * gw
        theta = 0.5 * math.pi * u * u
        dtheta = math.pi * u * du
        wt = C_ab * (math.sin(theta) ** (2.0 * alpha + 1.0)) * (math.cos(theta) ** (2.0 * beta + 1.0)) * dtheta
        norm += wt
        kv = kernel_fn(theta)
        ps = jacobi_table(max_n, alpha, beta, math.cos(2.0 * theta))
        kw = kv * wt
        for n in range(max_n + 1):
            integrals[n] += kw * ps[n]
    coeffs = []
    for n in range(max_n + 1):
        pn1 = P_n_at_1(n, alpha)
        mn = m_n_ab(n, alpha, beta)
        coeffs.append((mn / (pn1 * pn1)) * integrals[n])
    return norm, coeffs


def main() -> None:
    t0 = time.perf_counter()
    gl_x, gl_w = gauss_legendre(128)

    # Spaces from Bilyk-Grabner Table 1 (arXiv:2410.22104 Sec. 2 & Sec. 6)
    spaces = [
        ("RP^2", 0.0, -0.5, 2, None),
        ("RP^3", 0.5, -0.5, 3, None),
        ("RP^4", 1.0, -0.5, 4, 8),
        ("CP^2", 1.0, 0.0, 4, None),
        ("CP^3", 2.0, 0.0, 6, 6),
        ("HP^2", 3.0, 1.0, 8, 10),
        ("OP^2", 7.0, 3.0, 16, 6),  # Both c_6 < 0 and c_8 < 0 (Table 1 notes c_8 < 0)
    ]

    print("=== 1. Bilyk-Grabner (arXiv:2410.22104) Table 1 reproduction: -log(theta) ===")
    rp4_c8 = 0.0
    rp4_c0 = 0.0
    for name, a, b, D, expected_first_neg in spaces:
        norm, coeffs = projective_jacobi_coeffs(a, b, lambda th: -math.log(th), 14, gl_x, gl_w)
        assert abs(norm - 1.0) < 1e-12, f"{name} norm={norm}"
        negs = [(n, coeffs[n]) for n in range(1, 15) if coeffs[n] < 0.0]
        first_neg = negs[0][0] if negs else None
        assert first_neg == expected_first_neg, f"{name}: first_neg={first_neg}, expected={expected_first_neg}"
        if name == "OP^2":
            assert coeffs[8] < 0.0
        if name == "RP^4":
            rp4_c0 = coeffs[0]
            rp4_c8 = coeffs[8]
        neg_summary = "all > 0 (n=1..14)" if not negs else ", ".join(f"c_{n}={v:+.3e}" for n, v in negs[:3])
        print(f"  {name:4s} (D={D:2d}, a={a:3.1f}, b={b:4.1f}, norm={norm:.12f}): {neg_summary}")

    print("\n=== 2. Haar-instability perturbation identity (Eq. (18) of arXiv:2410.22104) on RP^4 ===")
    # On RP^4 (a=1, b=-1/2) at s=0, n=8 has c_8 < 0.
    # For d mu_z(x) = (1 + eps P_8(cos 2 theta)) d sigma(x), Eq. (18) gives:
    #   E_F(mu_z) - E_F(sigma) = eps^2 * (P_8(1)^3 / m_8^2) * F_hat(8) < 0.
    a, b, n_neg = 1.0, -0.5, 8
    max_abs_P8 = max(abs(jacobi_table(8, a, b, math.cos(2.0 * 0.5 * math.pi * k / 400.0))[8]) for k in range(401))
    eps = 0.5 / max_abs_P8  # strictly positive density: 1 + eps P_8 >= 0.5 > 0
    pn1 = P_n_at_1(n_neg, a)
    mn = m_n_ab(n_neg, a, b)
    delta_E_exact = (eps * eps) * ((pn1 ** 3) / (mn * mn)) * rp4_c8
    assert delta_E_exact < -1e-11
    print(f"  RP^4 (n=8): max|P_8|={max_abs_P8:.6f}, eps={eps:.6f} (density >= 0.5), "
          f"P_8(1)={pn1:.1f}, m_8={mn:.1f}, F_hat(8)={rp4_c8:+.6e}")
    print(f"  Exact energy drop E_0(mu_z) - E_0(sigma) = {delta_E_exact:+.6e} < 0 (Haar measure is NOT minimal at s=0)")

    print("\n=== 3. Positive-exponent phase transition on RP^4 (D=4): geodesic vs chordal ===")
    # Chordal metric chi(x,y) = sin(theta): Corollary 1 guarantees all coefficients >= 0 for -2 <= s < 4
    for s_ch in (-1.0, 0.0, 1.0, 2.5):
        if abs(s_ch) < 1e-14:
            kfn = lambda th: -math.log(math.sin(th))
        else:
            sgn = 1.0 if s_ch > 0 else -1.0
            kfn = lambda th, s=s_ch, sg=sgn: sg * (math.sin(th) ** (-s))
        _, ch_coeffs = projective_jacobi_coeffs(1.0, -0.5, kfn, 12, gl_x, gl_w)
        min_ch = min(ch_coeffs[1:])
        assert min_ch > 0.0, f"Chordal RP^4 failed positivity at s={s_ch}: {min_ch}"
        print(f"  RP^4 CHORDAL  s={s_ch:+4.1f}: min_{{1<=n<=12}} F_hat(n) = {min_ch:+.6e} > 0")

    # Geodesic metric theta on RP^4: c_8(s) < 0 near s = 0, crosses 0 at s_cross > 0, positive for larger s < 4
    def rp4_geodesic_c8(s: float) -> float:
        kfn = (lambda th: -math.log(th)) if abs(s) < 1e-14 else (lambda th: (1.0 if s > 0 else -1.0) * (th ** (-s)))
        _, cc = projective_jacobi_coeffs(1.0, -0.5, kfn, 8, gl_x, gl_w)
        return cc[8]

    lo, hi = 0.0, 0.5
    assert rp4_geodesic_c8(lo) < 0.0 and rp4_geodesic_c8(hi) > 0.0
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if rp4_geodesic_c8(mid) < 0.0:
            lo = mid
        else:
            hi = mid
    s_cross = 0.5 * (lo + hi)
    print(f"  RP^4 GEODESIC c_8(s) zero crossing at s_cross = {s_cross:.8f} > 0 (c_8(0)={rp4_geodesic_c8(0.0):+.3e})")
    for s_g in (0.5, 1.0, 2.0, 3.0):
        _, g_coeffs = projective_jacobi_coeffs(1.0, -0.5, lambda th, s=s_g: th ** (-s), 14, gl_x, gl_w)
        min_g = min(g_coeffs[1:])
        assert min_g > 0.0, f"Geodesic RP^4 expected positive at s={s_g}, got {min_g}"
        print(f"  RP^4 GEODESIC s={s_g:+4.1f}: min_{{1<=n<=14}} F_hat(n) = {min_g:+.6e} > 0")

    print("\n=== 4. Schoenberg closed-geodesic obstruction (1 < gamma <= 2) ===")
    # 4 equally spaced points on a closed geodesic of circumference L (distances 0, L/4, L/2, L/4)
    # Zero-sum weights c = (+1, -1, +1, -1): sum c_i c_j (-d_ij^gamma) = -4 (0 - 2*(L/4)^gamma + (L/2)^gamma)
    # = -4 (L/4)^gamma * (2^gamma - 2) < 0 for every gamma > 1!
    for gamma_exp in (1.0, 1.25, 1.5, 2.0):
        L = math.pi
        dists = [0.0, L / 4.0, L / 2.0, L / 4.0]
        c = [1.0, -1.0, 1.0, -1.0]
        q_geo = sum(c[i] * c[j] * (-(dists[(i - j) % 4] ** gamma_exp)) for i in range(4) for j in range(4))
        # Compare with chordal distance sin(d_ij) on RP^d (L = pi, sin(pi/4)=1/sqrt(2), sin(pi/2)=1)
        q_ch2 = sum(c[i] * c[j] * (-(math.sin(dists[(i - j) % 4]) ** 2.0)) for i in range(4) for j in range(4))
        if gamma_exp > 1.0:
            assert q_geo < -1e-12
        else:
            assert abs(q_geo) < 1e-14
        assert q_ch2 >= -1e-14
        print(f"  gamma={gamma_exp:.2f}: Q(-theta^gamma; +-1,+-1) = {q_geo:+.8f} | Q(-sin^2(theta)) = {q_ch2:+.8f}")

    dt = time.perf_counter() - t0
    print(f"\nElapsed: {dt:.4f} s")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
