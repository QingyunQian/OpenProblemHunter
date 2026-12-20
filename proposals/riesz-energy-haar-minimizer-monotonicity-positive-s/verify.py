"""Numerical geodesic coefficient calibration, plus an exact circle sign check."""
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

    from fractions import Fraction as F
    # Normalized integral of cos(x)^3 cos(3x) is 1/8.
    cubic=-F(1,16)*F(1,16)**3*F(1,8)
    assert cubic==-F(1,2**19) and cubic+12*F(1,2**30)<0
    print("Reviewer circle example, upper bound for c3",cubic+12*F(1,2**30))
    print("Finite Jacobi prefixes are numerical calibration only.")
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

    for nodes in (96,160):
        xs,ws=gauss_legendre(nodes)
        for s in (0.01,0.5,2.0):
            norm,c=projective_jacobi_coeffs(1.0,-0.5,lambda t:t**(-s),14,xs,ws)
            assert abs(norm-1)<1e-11
            assert (c[8]<0 if s==0.01 else min(c[1:])>0)
            print("RP4 nodes",nodes,"s",s,"mode 8",c[8],"minimum through 14",min(c[1:]))
    print("A negative mode at the smaller exponent does not contradict propagation.")

if __name__=="__main__":
    main()
