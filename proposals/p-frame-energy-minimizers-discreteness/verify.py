#!/usr/bin/env python3
"""
Deterministic calibration and verification suite for:
  Discreteness of all minimizers of the p-frame energy on spheres for non-even p > 2
  (Bilyk, arXiv:2504.04845 Sec. 4 Conjecture 4.1; Bilyk-Glazyrin-Matzke-Park-Vlasiuk,
   J. Funct. Anal. 280 (2021) & Rev. Mat. Iberoam. 38 (2022); Park, arXiv:2609.32973v1).

Pure Python 3 standard library. Verifies:
  1. Exact uniform-measure p-frame energy I_p(sigma_{S^{d-1}}) via Beta/Gamma formula
     against direct Gauss-Legendre quadrature across d in {2, 3, 4, 8}.
  2. Exact tight-design / Welch-Sidelnikov attainment at even integers p = 2, 4, 6:
     orthonormal bases, Mercedes-Benz 3-frame (S^1), 6 icosahedral lines (S^2),
     12 D_4 root lines (S^3), and 60 600-cell lines (S^3, projective 5-design!).
  3. Strict sub-uniform energy I_p(mu_discrete) < I_p(sigma) at odd/non-even p > 2:
     p = 3 on S^1, S^2, S^3 and p = 5 on S^3 (600-cell).
  4. Exact Gegenbauer expansion sign flip on S^2: first negative even Legendre
     coefficient occurs at degree 2*floor(p/2) + 4, proving sigma is not a minimizer.
  5. Park (arXiv:2609.32973v1) Lemma 2.1 PSD centered Gram matrix on the icosahedron
     at p = 3, plus Theorem 1.1 denominator threshold b >= d and lift bound R_{d,a}.
"""

from __future__ import annotations

import itertools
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


def uniform_p_frame_energy(d: int, p: float) -> float:
    """Exact I_p(sigma_{S^{d-1}}) = Gamma(d/2) Gamma((p+1)/2) / (sqrt(pi) Gamma((d+p)/2))."""
    log_val = (
        math.lgamma(d / 2.0)
        + math.lgamma((p + 1.0) / 2.0)
        - 0.5 * math.log(math.pi)
        - math.lgamma((d + p) / 2.0)
    )
    return math.exp(log_val)


def uniform_p_frame_quad(d: int, p: float, gl_x: List[float], gl_w: List[float]) -> float:
    """Direct quadrature of int_0^1 t^p (1 - t^2)^{(d-3)/2} dt / int_0^1 (1 - t^2)^{(d-3)/2} dt."""
    # Substitute t = sin(theta), theta in [0, pi/2], dt = cos(theta) d theta
    # Integrand becomes sin(theta)^p cos(theta)^{d-2} d theta (smooth everywhere!)
    num = 0.0
    den = 0.0
    for gx, gw in zip(gl_x, gl_w):
        th = 0.25 * math.pi * (gx + 1.0)
        w = 0.25 * math.pi * gw
        c_pow = math.cos(th) ** (d - 2)
        num += w * (math.sin(th) ** p) * c_pow
        den += w * c_pow
    return num / den


def discrete_p_frame_energy(pts: List[Tuple[float, ...]], p: float) -> float:
    """Uniform atomic measure on given unit vectors."""
    n = len(pts)
    acc = 0.0
    for i in range(n):
        xi = pts[i]
        acc += 1.0  # diagonal |<xi, xi>|^p = 1
        for j in range(i + 1, n):
            xj = pts[j]
            ip = abs(sum(a * b for a, b in zip(xi, xj)))
            acc += 2.0 * (ip ** p)
    return acc / (n * n)


def icosahedron_lines() -> List[Tuple[float, float, float]]:
    """6 antipodal line representatives of the regular icosahedron on S^2."""
    phi = (1.0 + math.sqrt(5.0)) / 2.0
    nrm = math.sqrt(1.0 + phi * phi)
    raw = [
        (0.0, 1.0, phi),
        (0.0, 1.0, -phi),
        (1.0, phi, 0.0),
        (1.0, -phi, 0.0),
        (phi, 0.0, 1.0),
        (-phi, 0.0, 1.0),
    ]
    return [(x / nrm, y / nrm, z / nrm) for x, y, z in raw]


def d4_lines() -> List[Tuple[float, float, float, float]]:
    """12 antipodal line representatives of the D_4 root system on S^3."""
    s = 1.0 / math.sqrt(2.0)
    lines = []
    for i in range(4):
        for j in range(i + 1, 4):
            for sgn in (1.0, -1.0):
                v = [0.0, 0.0, 0.0, 0.0]
                v[i] = s
                v[j] = sgn * s
                lines.append(tuple(v))
    return lines


def six_hundred_cell_lines() -> List[Tuple[float, float, float, float]]:
    """60 antipodal line representatives of the 120-vertex 600-cell on S^3 (projective 5-design)."""
    phi = (1.0 + math.sqrt(5.0)) / 2.0
    inv_phi = 1.0 / phi
    verts = set()
    # 8 axis vertices -> 4 lines
    for i in range(4):
        for s in (-1.0, 1.0):
            v = [0.0, 0.0, 0.0, 0.0]
            v[i] = s
            verts.add(tuple(round(c, 12) for c in v))
    # 16 half-integer vertices -> 8 lines
    for signs in itertools.product((-0.5, 0.5), repeat=4):
        verts.add(tuple(round(c, 12) for c in signs))
    # 96 even permutations of (0, +/-1/2, +/-phi/2, +/-1/(2 phi)) -> 48 lines
    base = [0.0, 0.5, 0.5 * phi, 0.5 * inv_phi]
    even_perms = []
    for p in itertools.permutations(range(4)):
        inv = sum(1 for a in range(4) for b in range(a + 1, 4) if p[a] > p[b])
        if inv % 2 == 0:
            even_perms.append(p)
    for perm in even_perms:
        for s1, s2, s3 in itertools.product((-1.0, 1.0), repeat=3):
            vals = [0.0, s1 * base[1], s2 * base[2], s3 * base[3]]
            v = tuple(round(vals[perm[k]], 12) for k in range(4))
            verts.add(v)
    assert len(verts) == 120, f"Expected 120 vertices, got {len(verts)}"
    # Deduplicate antipodal pairs by canonical sign of first nonzero coordinate
    lines_map = {}
    for v in verts:
        for c in v:
            if abs(c) > 1e-9:
                key = v if c > 0 else tuple(-x for x in v)
                break
        lines_map[key] = key
    lines = sorted(lines_map.values())
    assert len(lines) == 60
    for v in lines:
        assert abs(sum(c * c for c in v) - 1.0) < 1e-10
    return lines


def jacobi_min_eig(A: List[List[float]]) -> float:
    """Exact minimum eigenvalue of a small real symmetric matrix via Jacobi rotations."""
    n = len(A)
    M = [row[:] for row in A]
    for _ in range(100 * n * n):
        p, q, mx = 0, 1, 0.0
        for i in range(n):
            for j in range(i + 1, n):
                v = abs(M[i][j])
                if v > mx:
                    mx, p, q = v, i, j
        if mx < 1e-14:
            break
        diff = M[q][q] - M[p][p]
        if abs(diff) < 1e-15:
            t = 1.0
        else:
            tau = diff / (2.0 * M[p][q])
            t = math.copysign(1.0 / (abs(tau) + math.sqrt(1.0 + tau * tau)), tau)
        c = 1.0 / math.sqrt(1.0 + t * t)
        s = t * c
        app, aqq, apq = M[p][p], M[q][q], M[p][q]
        M[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq
        M[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq
        M[p][q] = M[q][p] = 0.0
        for k in range(n):
            if k != p and k != q:
                akp, akq = M[k][p], M[k][q]
                M[k][p] = M[p][k] = c * akp - s * akq
                M[k][q] = M[q][k] = s * akp + c * akq
    return min(M[i][i] for i in range(n))


def legendre_P(n: int, x: float) -> float:
    if n == 0:
        return 1.0
    p0, p1 = 1.0, x
    for k in range(2, n + 1):
        p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
    return p1


def main() -> None:
    t0 = time.perf_counter()
    gl_x, gl_w = gauss_legendre(128)

    print("=== 1. Uniform-measure p-frame energy: Gamma formula vs quadrature ===")
    max_err = 0.0
    for d in (2, 3, 4, 8):
        for p in (1.0, 2.0, 3.0, 3.5, 4.0, 5.0, 6.0):
            exact = uniform_p_frame_energy(d, p)
            quad = uniform_p_frame_quad(d, p, gl_x, gl_w)
            err = abs(exact - quad)
            max_err = max(max_err, err)
        print(f"  d={d}: I_2(sigma)={uniform_p_frame_energy(d,2):.8f}, "
              f"I_3(sigma)={uniform_p_frame_energy(d,3):.8f}, "
              f"I_4(sigma)={uniform_p_frame_energy(d,4):.8f}, "
              f"I_6(sigma)={uniform_p_frame_energy(d,6):.8f}")
    assert max_err < 1e-12, f"Quadrature mismatch {max_err}"
    print(f"  Max quadrature error across all 28 (d,p) pairs: {max_err:.2e}")

    print("\n=== 2. Exact even-integer tight-design / Welch-Sidelnikov attainment ===")
    mb3 = [(math.cos(k * math.pi / 3.0), math.sin(k * math.pi / 3.0)) for k in range(3)]
    ico6 = icosahedron_lines()
    d4_12 = d4_lines()
    cell60 = six_hundred_cell_lines()

    assert abs(discrete_p_frame_energy(mb3, 2.0) - uniform_p_frame_energy(2, 2.0)) < 1e-14
    assert abs(discrete_p_frame_energy(ico6, 2.0) - uniform_p_frame_energy(3, 2.0)) < 1e-14
    assert abs(discrete_p_frame_energy(ico6, 4.0) - uniform_p_frame_energy(3, 4.0)) < 1e-14
    assert abs(discrete_p_frame_energy(d4_12, 2.0) - uniform_p_frame_energy(4, 2.0)) < 1e-14
    assert abs(discrete_p_frame_energy(d4_12, 4.0) - uniform_p_frame_energy(4, 4.0)) < 1e-14
    for even_p in (2, 4, 6, 8, 10):
        e_cell = discrete_p_frame_energy(cell60, float(even_p))
        e_sig = uniform_p_frame_energy(4, float(even_p))
        assert abs(e_cell - e_sig) < 1e-11, f"600-cell mismatch at p={even_p}: {e_cell} vs {e_sig}"
    print(f"  S^1 Mercedes-Benz (3 lines):  I_2 = {discrete_p_frame_energy(mb3,2):.12f} == 1/2")
    print(f"  S^2 Icosahedron   (6 lines):  I_4 = {discrete_p_frame_energy(ico6,4):.12f} == 1/5")
    print(f"  S^3 D_4 roots    (12 lines):  I_4 = {discrete_p_frame_energy(d4_12,4):.12f} == 1/8")
    print(f"  S^3 600-cell     (60 lines):  exact projective 5-design (matches I_{{2k}}(sigma) for k=1..5; I_6={discrete_p_frame_energy(cell60,6):.12f} == 5/64)")

    print("\n=== 3. Strict sub-uniform energy at non-even p > 2 ===")
    cases = [
        ("S^1 (d=2), p=3, Mercedes-Benz (3 lines)", 2, 3.0, mb3, 5.0 / 12.0),
        ("S^2 (d=3), p=3, Icosahedron (6 lines)", 3, 3.0, ico6, (1.0 + 1.0 / math.sqrt(5.0)) / 6.0),
        ("S^3 (d=4), p=3, D_4 roots (12 lines)", 4, 3.0, d4_12, 1.0 / 6.0),
        ("S^3 (d=4), p=5, 600-cell (60 lines)", 4, 5.0, cell60, None),
        ("S^3 (d=4), p=9, 600-cell (60 lines)", 4, 9.0, cell60, None),
    ]
    for label, d, p, pts, closed in cases:
        e_disc = discrete_p_frame_energy(pts, p)
        e_sig = uniform_p_frame_energy(d, p)
        if closed is not None:
            assert abs(e_disc - closed) < 1e-13
        assert e_disc < e_sig - 1e-7, f"Expected strict drop for {label}: {e_disc} vs {e_sig}"
        print(f"  {label:42s}: I_p(disc)={e_disc:.10f} < I_p(sigma)={e_sig:.10f} (gap={e_sig - e_disc:.3e})")
    # Also check alternating sign for 600-cell at p=7 (between 6 and 8: degree-12 Gegenbauer term is positive)
    e_c7 = discrete_p_frame_energy(cell60, 7.0)
    e_s7 = uniform_p_frame_energy(4, 7.0)
    assert e_c7 > e_s7
    print(f"  S^3 (d=4), p=7, 600-cell (alternating!)   : I_7(600-cell)={e_c7:.10f} > I_7(sigma)={e_s7:.10f} (diff={e_c7 - e_s7:+.3e})")

    print("\n=== 4. Exact Legendre/Gegenbauer sign flip on S^2 (d=3) for non-even p > 2 ===")
    # For |t|^p on S^2, c_{2k}(p) = (4k+1) * int_0^1 t^p P_{2k}(t) dt has sign matching
    # prod_{j=0}^{k-1} (p - 2j), so c_{2k}(p) > 0 for 2k <= 2*floor(p/2) + 2 and
    # first turns strictly negative at 2k = 2*floor(p/2) + 4!
    for p, expected_first_neg in [(3.0, 6), (3.5, 6), (5.0, 8), (7.25, 10)]:
        first_neg = None
        coeffs = []
        for k in range(1, 7):
            deg = 2 * k
            c_deg = (2 * deg + 1) * sum(
                0.5 * gw * ((0.5 * (gx + 1.0)) ** p) * legendre_P(deg, 0.5 * (gx + 1.0))
                for gx, gw in zip(gl_x, gl_w)
            )
            coeffs.append((deg, c_deg))
            if first_neg is None and c_deg < -1e-12:
                first_neg = deg
        assert first_neg == expected_first_neg, f"p={p}: got {first_neg}, expected {expected_first_neg}"
        c_str = ", ".join(f"c_{deg}={val:+.3e}" for deg, val in coeffs)
        print(f"  p={p:4.2f} (first neg deg={first_neg:2d}): {c_str}")

    print("\n=== 5. Park (arXiv:2609.32973v1) Lemma 2.1 PSD test & Theorem 1.1 regime map ===")
    E_ico3 = discrete_p_frame_energy(ico6, 3.0)
    G_centered = [
        [abs(sum(a * b for a, b in zip(ico6[i], ico6[j]))) ** 3.0 - E_ico3 for j in range(6)]
        for i in range(6)
    ]
    lam_min = jacobi_min_eig(G_centered)
    assert lam_min >= -1e-13
    print(f"  Icosahedron p=3 centered Gram (|x_i.x_j|^3 - E): min_eig = {lam_min:+.3e} >= 0 (Lemma 2.1 PSD verified)")
    for d, a, b in [(3, 3, 1), (3, 7, 2), (3, 10, 3), (4, 5, 1), (4, 13, 4)]:
        assert math.gcd(a, b) == 1
        D_m = math.comb(d + a - 1, a) if a % 2 == 0 else math.comb(d + 2 * a - 1, 2 * a)
        status = "SOLVED by Park Thm 1.1(2) (b >= d)" if b >= d else "OPEN (b < d)"
        print(f"  d={d}, p={a}/{b}: R_{{d,a}}={D_m:5d} | {status}")

    dt = time.perf_counter() - t0
    print(f"\nElapsed: {dt:.4f} s")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
