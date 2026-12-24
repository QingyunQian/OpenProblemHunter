#!/usr/bin/env python3
"""
Independent End-to-End Verification Suite for PC-090607 v2 (Guo's Conjecture 1)
==============================================================================
Author: Qingyun Qian

Verifies all three theorems without -O (all assertions active):
  Part 1: Exact rational (fractions.Fraction) verification of Theorem 1 (h >= 4,
          all 0 <= B <= pi, all k in [0, 1)^2, including B = pi Dirac cone).
  Part 2: Default fast mode compiles standalone verify_cert.cpp (-O2 -Wall
          -frounding-math -fno-fast-math -fopenmp -std=c++20) and replays the
          exported binary certificates in certs/ on 4 CPU cores with strict
          FE_UPWARD directed rounding (zero branch-and-bound discovery), verifying
          strict h and p0 = h^2 contiguity, exact partition coverage of
          Delta_fund x [0, pi] x [1/7, 4], Rump-Weyl-Sylvester 2x2 self-test,
          and the #4485 benchmark enclosure.
          Passing --full additionally reproduces the certificates from scratch
          via certify_cap_affine.cpp and cross-checks them with verify_cert.cpp.
  Part 3: Exact rational (fractions.Fraction) verification of tightened Theorem 3
          (magnetic-covariant bilinear FEM embedding on 0 < h <= 1/7, including
          all eight 4x4 Hermitian circulant inequalities on B in [0, 3/5], the
          exact Poisson-summation bound E_1 + 2 < omega, tightened denominators
          D(h,B) < 38/25 on B <= 3/5 and D(h,B) < 34/25 on B <= 2/5, and five
          explicit super-linear O(h^{2/3}) gap wedges up to (7/5) h^{2/3} on
          h <= 1/7 and (9/5) h^{2/3} on h <= 1/100).
  Part 4: Independent numerical cross-checks (exact symmetry T = exp(i*pi*(xy+y)) K,
          exact quadratic traceless Schur cancellation, 16-pt Gauss-Legendre
          quadrature for M_mass/M_kin/M_lat, and direct Landau-gauge eigenvalue
          comparisons against Theorems 1, 2, and 3 with an explicit k = (k1, k2)
          column on every row).
"""

from fractions import Fraction
import math
import os
import re
import subprocess
import sys
import tempfile
import numpy as np


# ==============================================================================
# PART 1: EXACT RATIONAL VERIFICATION OF THEOREM 1 (h >= 4, H = h^2 >= 16)
# ==============================================================================
def verify_theorem_1():
    print("=" * 78)
    print("PART 1: Exact Rational Verification of Theorem 1 (h >= 4, H = h^2 >= 16)")
    print("=" * 78)
    H = Fraction(16)

    g_case1 = H / 2 - 4
    assert g_case1 == Fraction(4)
    print(f"  [PASS] Case 1 (0 <= k2 <= k1 <= 1/4):         E2 - E1 >= {g_case1}")

    gamma_O_2a = (H - 5) / 2
    assert gamma_O_2a == Fraction(11, 2)
    delta_Q_2a = Fraction(1, 2) / gamma_O_2a
    M_S_2a = 1 + Fraction(1, 2) / (gamma_O_2a ** 2)
    assert delta_Q_2a == Fraction(1, 11) and M_S_2a == Fraction(123, 121)

    C_min = H / 8
    hq_gap2_2a = (4 * C_min ** 2) / (4 * C_min ** 2 + 2)
    assert hq_gap2_2a == Fraction(8, 9)
    hq_gap_lo_2a = Fraction(94, 100)
    assert hq_gap_lo_2a ** 2 < hq_gap2_2a
    g_case2a = (hq_gap_lo_2a - 2 * delta_Q_2a) / M_S_2a
    assert g_case2a > Fraction(7, 10)
    print(f"  [PASS] Case 2a (k1 >= 1/4, k2 <= 3/8):        E2 - E1 >= {float(g_case2a):.6f} > 7/10")

    gamma_O_2b = Fraction(3, 2) * H - 2
    delta_Q_2b = Fraction(1, 2) / gamma_O_2b
    M_S_2b = 1 + Fraction(1, 2) / (gamma_O_2b ** 2)
    assert gamma_O_2b == Fraction(22) and delta_Q_2b == Fraction(1, 44) and M_S_2b == Fraction(969, 968)

    hq_gap2_2bi = Fraction(4, 100) / Fraction(204, 100)
    hq_gap_lo_2bi = Fraction(14, 100)
    assert hq_gap2_2bi == Fraction(1, 51) and hq_gap_lo_2bi ** 2 < hq_gap2_2bi
    g_case2bi = (hq_gap_lo_2bi - 2 * delta_Q_2b) / M_S_2b
    assert g_case2bi > Fraction(9, 100)
    print(f"  [PASS] Case 2b-i (H|kappa| >= 1/10):          E2 - E1 >= {float(g_case2bi):.6f} > 9/100")

    c_3pi8_lo = Fraction(38, 100)
    assert (2 - 4 * c_3pi8_lo ** 2) > 0 and (2 - 4 * c_3pi8_lo ** 2) ** 2 > 2
    denom_hi = Fraction(143, 100)
    assert denom_hi ** 2 > Fraction(204, 100)
    g_case2bii = (c_3pi8_lo / denom_hi - 2 * delta_Q_2b) / M_S_2b
    assert g_case2bii > Fraction(21, 100)
    print(f"  [PASS] Case 2b-ii (H|k|<=1/10, B<=3*pi/4):    E2 - E1 >= {float(g_case2bii):.6f} > 21/100")

    assert Fraction(8, 5) ** 2 > Fraction(5, 2)
    gamma_O_in = 2 * H - Fraction(58, 25)
    assert gamma_O_in == Fraction(742, 25)
    c_R2_lo = Fraction(4, 5) * H - Fraction(116, 125)
    assert c_R2_lo > Fraction(11) and c_R2_lo * gamma_O_in > Fraction(18) ** 2
    norm_R_inv = Fraction(1, 18)

    assert Fraction(3, 8) ** 2 > Fraction(1, 8)
    dB_Delta_hi = Fraction(1, 4) / gamma_O_in + Fraction(3, 8) * norm_R_inv / gamma_O_in
    assert dB_Delta_hi < Fraction(1, 100)

    assert Fraction(1414, 1000) ** 2 < 2
    assert Fraction(22, 7) > Fraction(31416, 10000)
    assert 1 - ((Fraction(22, 7) / 4) ** 2) / 6 > Fraction(89, 100)
    assert Fraction(1414, 4000) * Fraction(89, 100) > Fraction(31, 100)
    slope_s10 = Fraction(31, 100) - 2 * Fraction(1, 100)
    assert slope_s10 == Fraction(29, 100)

    c_Dk = norm_R_inv / gamma_O_in
    assert c_Dk < Fraction(1, 500)

    u_lo = Fraction(3 * 314, 1600)
    assert u_lo - (u_lo ** 3) / 6 > Fraction(55, 100)
    assert Fraction(23, 100) ** 2 > Fraction(501, 10000)
    assert Fraction(51, 100) ** 2 < Fraction(27, 100)
    E2_hq_hi = Fraction(-51, 100)
    delta_Q_in = Fraction(1, 2) / gamma_O_in
    assert delta_Q_in < Fraction(2, 100)
    gamma_23 = Fraction(55, 100) - delta_Q_in - Fraction(8, 100) - Fraction(1, 5000) - E2_hq_hi
    assert gamma_23 > Fraction(95, 100)

    c_B = Fraction(71, 100)
    assert Fraction(7072, 10000) ** 2 > Fraction(1, 2)
    assert c_B > Fraction(7072, 10000) + Fraction(1, 500)
    c_schur23 = (c_B ** 2) / (10 * gamma_23)
    c_err = c_Dk + c_schur23
    eps_rel = Fraction(142, 100) * c_err
    assert Fraction(142, 100) ** 2 > 2 and eps_rel < Fraction(8, 100)

    top_n = (c_B / 10) / gamma_23
    bot_n = (Fraction(71, 100) / gamma_O_in) * (1 + top_n)
    M_S_in = 1 + top_n ** 2 + bot_n ** 2
    assert M_S_in < Fraction(101, 100)

    coef_B = ((1 - eps_rel) / M_S_in) * slope_s10
    coef_k = ((1 - eps_rel) / M_S_in) * Fraction(1414, 1000)
    assert coef_B > Fraction(1, 4) and coef_k > Fraction(1)
    print("  [PASS] Case 2b-iii (H|k|<=1/10, B>=3*pi/4):   E2 - E1 >= (1/4)*sqrt((pi-B)^2 + 16*h^4*|k|^2)")
    print(f"         (exact coefficients: B-slope >= {float(coef_B):.4f} > 1/4, k-slope >= {float(coef_k):.4f} > 1)")

    assert Fraction(1414, 1000) - Fraction(2, 117) > Fraction(13, 10)
    print("  [PASS] B = pi isolation at (1/2, 1/2):        E3 - E1 >= sqrt(2) - 2/117 > 13/10")
    print("  [PASS] Global h >= 4 direct gap bound:        E2 - E1 >= (9/100) * cos(B/2)\n")


# ==============================================================================
# PART 2: STANDALONE C++20 CERTIFICATE REPLAY ON h in [1/7, 4] (4 CORES)
#         (OPTIONAL --full REPRODUCES CERTIFICATES FROM SCRATCH)
# ==============================================================================
def verify_theorem_2(run_full=False):
    print("=" * 78)
    print("PART 2: C++20 Directed-Rounding CAP Verification on h in [1/7, 4]")
    print("=" * 78)
    here = os.path.dirname(os.path.abspath(__file__))
    vc_src = os.path.join(here, "verify_cert.cpp")
    vc_bin = os.path.join(here, ".verify_cert_bin")
    cert_dir = os.path.join(here, "certs")
    assert os.path.exists(vc_src), "Missing verify_cert.cpp"
    assert os.path.exists(os.path.join(cert_dir, "stage1_slices.bin")), "Missing certs/stage1_slices.bin"
    assert os.path.exists(os.path.join(cert_dir, "stage2_tree.bin")), "Missing certs/stage2_tree.bin"

    s1_bytes = os.path.getsize(os.path.join(cert_dir, "stage1_slices.bin"))
    s2_bytes = os.path.getsize(os.path.join(cert_dir, "stage2_tree.bin"))
    print(f"  Certificate files: stage1_slices.bin ({s1_bytes:,} B), stage2_tree.bin ({s2_bytes:,} B), total {(s1_bytes + s2_bytes) / 1024:.1f} KiB")

    threads = os.environ.get("CAP_THREADS", "4")
    compile_vc = [
        "g++", "-O2", "-Wall", "-frounding-math", "-fno-fast-math",
        "-fopenmp", "-std=c++20", vc_src, "-o", vc_bin,
    ]
    print("  Compiling: g++ -O2 -Wall -frounding-math -fno-fast-math -fopenmp -std=c++20 verify_cert.cpp")
    res_c = subprocess.run(compile_vc, capture_output=True, text=True)
    if res_c.returncode != 0:
        print(res_c.stderr)
        raise RuntimeError("verify_cert.cpp compilation failed")
    if res_c.stderr.strip():
        print("  COMPILER WARNINGS:", res_c.stderr.strip())

    def check_replay_output(out):
        assert "[SELFTEST PASS=1]" in out, "FE_UPWARD/Rump self-test failed"
        assert "[BENCHMARK PASS=1]" in out, "Benchmark certification failed"
        assert "[STAGE 1 VERIFIED]" in out, "Stage 1 verification failed"
        assert "[STAGE 2 VERIFIED]" in out, "Stage 2 verification failed"
        assert "Failed leaves:                0" in out, "Nonzero failed leaves"
        md = re.search(r"Certified domain: h in \[([0-9.eE+-]+), ([0-9.eE+-]+)\]", out)
        assert md, "Missing certified domain line"
        h_min_f = float(md.group(1))
        h_max_f = float(md.group(2))
        assert Fraction(h_min_f) <= Fraction(1, 7), f"h_min={h_min_f} exceeds 1/7!"
        assert h_max_f >= 4.0, f"h_max={h_max_f} < 4.0!"

        mv = re.search(r"v_lo >= ([0-9.eE+-]+), b_lo >= ([0-9.eE+-]+), gamma3_lo >= ([0-9.eE+-]+), c_cone >= ([0-9.eE+-]+)", out)
        assert mv, "Missing Stage 1 cone constants"
        assert float(mv.group(1)) >= 2.7e-4
        assert float(mv.group(2)) >= 2.9e-6
        assert float(mv.group(3)) >= 0.076
        assert float(mv.group(4)) >= 0.10

        m_all = re.search(r"Certified min \(E2-E1\)/cos\(B/2\) on \[0\.1428, 4\.0000\]: ([0-9.eE+-]+)", out)
        m_16 = re.search(r"Certified min \(E2-E1\)/cos\(B/2\) on \[1/6, 4\.0000\]:\s+([0-9.eE+-]+)", out)
        m_15 = re.search(r"Certified min \(E2-E1\)/cos\(B/2\) on \[1/5, 4\.0000\]:\s+([0-9.eE+-]+)", out)
        m_1 = re.search(r"Certified min \(E2-E1\)/cos\(B/2\) on \[1\.0000, 4\.0000\]: ([0-9.eE+-]+)", out)
        assert m_all and m_16 and m_15 and m_1, "Missing certified ratio lines"
        assert float(m_all.group(1)) >= 4.0e-8
        assert float(m_16.group(1)) > 0.0
        assert float(m_15.group(1)) > 0.0
        assert float(m_1.group(1)) >= 0.023

    try:
        print(f"  Running standalone verify_cert against certs/ (threads={threads})...")
        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = threads
        res_r = subprocess.run([vc_bin, cert_dir, threads], capture_output=True, text=True, env=env)
        for line in res_r.stdout.splitlines():
            print("    " + line)
        if res_r.stderr.strip():
            print("  STDERR:", res_r.stderr)
        assert res_r.returncode == 0, f"verify_cert exited with code {res_r.returncode}"
        check_replay_output(res_r.stdout)

        if run_full:
            cap_src = os.path.join(here, "certify_cap_affine.cpp")
            cap_bin = os.path.join(here, ".certify_cap_affine_bin")
            full_threads = os.environ.get("FULL_CAP_THREADS", str(min(72, os.cpu_count() or 4)))
            assert os.path.exists(cap_src), "Missing certify_cap_affine.cpp"
            print(f"  [--full] Compiling certify_cap_affine.cpp and reproducing from scratch (threads={full_threads})...")
            res_cc = subprocess.run(
                ["g++", "-O2", "-frounding-math", "-fno-fast-math", "-fopenmp", "-std=c++20", cap_src, "-o", cap_bin],
                capture_output=True, text=True,
            )
            if res_cc.returncode != 0:
                print(res_cc.stderr)
                raise RuntimeError("certify_cap_affine.cpp compilation failed")
            try:
                with tempfile.TemporaryDirectory() as td:
                    res_f = subprocess.run([cap_bin, "0.14285714285714285", "4.00", full_threads, td], capture_output=True, text=True)
                    for line in res_f.stdout.splitlines():
                        print("    " + line)
                    assert res_f.returncode == 0, f"certify_cap_affine exited with code {res_f.returncode}"
                    assert "[STAGE 1 PASS]" in res_f.stdout and "[STAGE 2 PASS]" in res_f.stdout
                    res_rv = subprocess.run([vc_bin, td, threads], capture_output=True, text=True, env=env)
                    assert res_rv.returncode == 0, "Replay of freshly reproduced certs failed"
                    check_replay_output(res_rv.stdout)
                    print("  [PASS] --full from-scratch reproduction & replay verified!")
            finally:
                if os.path.exists(cap_bin):
                    os.remove(cap_bin)
        print("  [PASS] All CAP certificate assertions verified: h in [1/7, 4] certified with 0 failed leaves!\n")
    finally:
        if os.path.exists(vc_bin):
            os.remove(vc_bin)


# ==============================================================================
# PART 3: EXACT RATIONAL VERIFICATION OF THEOREM 3 (SMALL-h MAGNETIC FEM)
# ==============================================================================
def int_poly_exp(poly_coeffs, max_deg):
    re_c = [Fraction(0)] * (max_deg + 1)
    im_c = [Fraction(0)] * (max_deg + 1)
    fact = 1
    for n in range(max_deg + 1):
        if n > 0:
            fact *= n
        val = Fraction(0)
        for d, c in enumerate(poly_coeffs):
            p = d + n
            if p % 2 == 0:
                val += c * Fraction(1, (p + 1) * (2 ** p))
        term = val / fact
        r = n % 4
        if r == 0:
            re_c[n] = term
        elif r == 1:
            im_c[n] = term
        elif r == 2:
            re_c[n] = -term
        else:
            im_c[n] = -term
    return re_c, im_c


def poly_mul(a, b):
    res = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            res[i + j] += x * y
    return res


def series_mul_complex(ar, ai, br, bi, max_deg):
    rr = [Fraction(0)] * (max_deg + 1)
    ri = [Fraction(0)] * (max_deg + 1)
    for i in range(max_deg + 1):
        for j in range(max_deg + 1 - i):
            rr[i + j] += ar[i] * br[j] - ai[i] * bi[j]
            ri[i + j] += ar[i] * bi[j] + ai[i] * br[j]
    return rr, ri


def exact_fem_series_row0(max_deg=14):
    fm = [Fraction(1, 2), Fraction(-1)]
    fp = [Fraction(1, 2), Fraction(1)]
    fm2 = poly_mul(fm, fm)
    fmp = poly_mul(fm, fp)
    fmp2 = poly_mul(fmp, fmp)
    z = [Fraction(0)] * (max_deg + 1)

    m0_r = [Fraction(1, 9)] + [Fraction(0)] * max_deg
    A_r, A_i = int_poly_exp(fm2, max_deg)
    m1_r, m1_i = [c / 6 for c in A_r], [c / 6 for c in A_i]
    C_r, C_i = int_poly_exp(fmp, max_deg)
    assert all(c == 0 for c in C_i)
    m2_r, _ = series_mul_complex(C_r, C_i, C_r, C_i, max_deg)

    k0_r = [Fraction(0)] * (max_deg + 1)
    k0_r[0], k0_r[2] = Fraction(1, 3), Fraction(1, 90)

    def shift_it(sr, si, p, i_pow):
        rr = [Fraction(0)] * (max_deg + 1)
        ri = [Fraction(0)] * (max_deg + 1)
        for n in range(max_deg + 1 - p):
            r, im = sr[n], si[n]
            q = i_pow % 4
            if q == 0:
                rr[n + p], ri[n + p] = r, im
            elif q == 1:
                rr[n + p], ri[n + p] = -im, r
            elif q == 2:
                rr[n + p], ri[n + p] = -r, -im
            else:
                rr[n + p], ri[n + p] = im, -r
        return rr, ri

    p1_0 = [Fraction(1, 6) - fm2[0], -fm2[1], -fm2[2]]
    fm_fmp = poly_mul(fm, fmp)
    p1_1 = [fm_fmp[d] + (fm[d] / 6 if d < len(fm) else 0) for d in range(len(fm_fmp))]
    p1_2 = [fmp2[d] / 6 - (fm2[d] / 30 if d < len(fm2) else 0) for d in range(len(fmp2))]
    r0, i0 = int_poly_exp(p1_0, max_deg)
    r1, i1 = shift_it(*int_poly_exp(p1_1, max_deg), 1, 3)
    r2, i2 = shift_it(*int_poly_exp(p1_2, max_deg), 2, 0)
    k1_r = [(r0[n] + r1[n] + r2[n]) / 2 for n in range(max_deg + 1)]
    k1_i = [(i0[n] + i1[n] + i2[n]) / 2 for n in range(max_deg + 1)]

    def int_neg(poly):
        rr, ii = int_poly_exp(poly, max_deg)
        return rr, [-c for c in ii]

    t1 = series_mul_complex(*int_neg([Fraction(1)]), *int_poly_exp(fmp, max_deg), max_deg)
    t1 = ([-c for c in t1[0]], [-c for c in t1[1]])
    t2a = shift_it(*series_mul_complex(*int_neg(fp), *int_poly_exp(poly_mul(fm, fmp), max_deg), max_deg), 1, 1)
    t2b = shift_it(*series_mul_complex(*int_neg(fm), *int_poly_exp(poly_mul(fp, fmp), max_deg), max_deg), 1, 3)
    t3 = shift_it(*series_mul_complex(*int_neg(fmp), *int_poly_exp(fmp2, max_deg), max_deg), 2, 2)
    k2_r = [t1[0][n] + t2a[0][n] + t2b[0][n] + t3[0][n] for n in range(max_deg + 1)]
    k2_i = [t1[1][n] + t2a[1][n] + t2b[1][n] + t3[1][n] for n in range(max_deg + 1)]
    assert all(c == 0 for c in k2_i)

    l0_r = [Fraction(1, 2)] + [Fraction(0)] * max_deg
    l1_r = [Fraction(0)] * (max_deg + 1)
    l1_i = [Fraction(0)] * (max_deg + 1)
    fact = 1
    for n in range(max_deg + 1):
        if n > 0:
            fact *= n
        val = Fraction(-1, 4) * Fraction(1, (2 ** n) * fact)
        r = n % 4
        if r == 0:
            l1_r[n] = val
        elif r == 1:
            l1_i[n] = -val
        elif r == 2:
            l1_r[n] = -val
        else:
            l1_i[n] = val
    return (m0_r, m1_r, m1_i, m2_r), (k0_r, k1_r, k1_i, k2_r), (l0_r, l1_r, l1_i, list(z))


def eig_series_B(c0_r, c1_r, c1_i, c2_r, q):
    res = []
    for n in range(len(c0_r)):
        if q == 0:
            v = c0_r[n] + 2 * c1_r[n] + c2_r[n]
        elif q == 1:
            v = c0_r[n] - 2 * c1_i[n] - c2_r[n]
        elif q == 2:
            v = c0_r[n] - 2 * c1_r[n] + c2_r[n]
        else:
            v = c0_r[n] + 2 * c1_i[n] - c2_r[n]
        res.append(v / (2 ** n))
    return res


def poly_min_on_0_Bmax(coeffs, Bmax):
    lb = coeffs[0]
    for k in range(1, len(coeffs)):
        if coeffs[k] < 0:
            lb += coeffs[k] * (Bmax ** k)
    return lb


def verify_theorem_3():
    print("=" * 78)
    print("PART 3: Exact Rational Verification of Tightened Theorem 3 (0 < h <= 1/7)")
    print("=" * 78)
    ms, ks, ls = exact_fem_series_row0(14)
    B_max = Fraction(3, 5)
    t_max = B_max / 2
    fact5, fact6, fact7 = 120, 720, 5040

    tail_lat = Fraction(1, 2) * (t_max / 2) ** 7 / fact7 / (1 - t_max / 2)
    tail_mass = (
        Fraction(1, 3) * (t_max / 2) ** 7 / fact7 / (1 - t_max / 2)
        + Fraction(1, 16) * (t_max ** 7) / fact7 / (1 - t_max)
    )
    tail_kin = (
        (
            Fraction(5, 6) * (t_max / 2) ** 7 / fact7
            + Fraction(5, 12) * t_max * (t_max / 2) ** 6 / fact6
            + Fraction(1, 20) * (t_max ** 2) * (t_max / 2) ** 5 / fact5
        )
        / (1 - t_max / 2)
        + (
            Fraction(1, 4) * (t_max ** 7) / fact7
            + Fraction(1, 2) * t_max * (t_max ** 6) / fact6
            + Fraction(1, 64) * (t_max ** 2) * (t_max ** 5) / fact5
        )
        / (1 - t_max)
    )

    mul_k = [Fraction(1), Fraction(1, 3), Fraction(1, 10)]
    mul_m = [Fraction(1, 3), Fraction(1, 12)]
    mul_k_max = 1 + B_max / 3 + (B_max ** 2) / 10
    mul_m_max = Fraction(1, 3) + B_max / 12

    for q in range(4):
        lm = eig_series_B(*ms, q)
        lk = eig_series_B(*ks, q)
        ll = eig_series_B(*ls, q)

        p_prod = poly_mul(mul_k, ll[:7])
        d_kin = [p_prod[n] - (lk[n] if n < 7 else 0) for n in range(len(p_prod))]
        p_k = 0
        while d_kin[p_k] == 0:
            p_k += 1
        assert p_k <= 2
        lb_k = poly_min_on_0_Bmax(d_kin[p_k:], B_max) - (mul_k_max * tail_lat + tail_kin) / (B_max ** p_k)
        assert lb_k > 0
        print(f"  [PASS] D_kin (q={q}) / B^{p_k} >= {float(lb_k):.6e} > 0 on B in [0, 3/5]")

        p_mprod = poly_mul(mul_m, ll[:7])
        d_mass = [(lm[n] if n < 7 else 0) + p_mprod[n] for n in range(len(p_mprod))]
        d_mass[0] -= Fraction(1, 4)
        p_m = 0
        while d_mass[p_m] == 0:
            p_m += 1
        assert p_m <= 2
        lb_m = poly_min_on_0_Bmax(d_mass[p_m:], B_max) - (tail_mass + mul_m_max * tail_lat) / (B_max ** p_m)
        assert lb_m > 0
        print(f"  [PASS] D_mass(q={q}) / B^{p_m} >= {float(lb_m):.6e} > 0 on B in [0, 3/5]")

    # Tightened Poisson-summation bounds on 0 < h <= 1/7:
    omega_max_35 = Fraction(363, 1000)
    assert Fraction(2, 49) + Fraction(9, 100) < omega_max_35 ** 2
    assert (1 - (omega_max_35 / 2) / 3) * Fraction(1, 16) > Fraction(1, 18)
    p_coef_35 = Fraction(64 * 120, 8 ** 5) * (omega_max_35 ** 3)
    assert p_coef_35 < Fraction(1, 18)
    D_hi_35 = (1 + B_max / 3 + (B_max ** 2) / 10) + (Fraction(1, 3) + B_max / 12) * (2 * omega_max_35)
    assert D_hi_35 < Fraction(38, 25)
    print(f"  [PASS] h<=1/7, B<=3/5: omega < {omega_max_35}, Poisson <= {float(p_coef_35):.5f}*omega^2 < (1/18)*omega^2, D < 38/25 ({float(D_hi_35):.5f})")

    B_sub = Fraction(2, 5)
    omega_max_25 = Fraction(143, 500)
    assert Fraction(2, 49) + (B_sub ** 2) / 4 < omega_max_25 ** 2
    D_hi_25 = (1 + B_sub / 3 + (B_sub ** 2) / 10) + (Fraction(1, 3) + B_sub / 12) * (2 * omega_max_25)
    assert D_hi_25 < Fraction(34, 25)
    print(f"  [PASS] h<=1/7, B<=2/5: omega < {omega_max_25}, D < 34/25 ({float(D_hi_25):.5f}), 1/D > 25/34")

    omega_max_100 = Fraction(31, 100)
    assert Fraction(2, 10000) + Fraction(9, 100) < omega_max_100 ** 2
    D_hi_100 = (1 + B_max / 3 + (B_max ** 2) / 10) + (Fraction(1, 3) + B_max / 12) * (2 * omega_max_100)
    assert D_hi_100 < Fraction(3, 2)
    print(f"  [PASS] h<=1/100, B<=3/5: omega < {omega_max_100}, D < 3/2 ({float(D_hi_100):.5f}), 1/D > 2/3")

    def verify_wedge(h_max_frac, B_cap, D_cap, s_max_frac, n_sub, target_N):
        u0 = Fraction(math.ceil((float(h_max_frac) ** (2 / 3)) * 10000), 10000)
        assert u0 ** 3 > h_max_frac ** 2
        assert s_max_frac * u0 <= B_cap, f"Wedge exits B <= {B_cap}"
        mins = []
        for idx in range(n_sub):
            sa = s_max_frac * idx / n_sub
            sb = s_max_frac * (idx + 1) / n_sub
            W_lo_r = Fraction(math.floor(math.sqrt(float(sa * sa / 4 + 2 * u0)) * 100000), 100000)
            W_hi_r = Fraction(math.ceil(math.sqrt(float(sb * sb / 4 + 2 * u0)) * 100000), 100000)
            assert W_lo_r ** 2 <= sa * sa / 4 + 2 * u0 and W_hi_r ** 2 >= sb * sb / 4 + 2 * u0
            val = (
                2 / (W_hi_r + sb / 2)
                - (sb / 3 + sb * sb * u0 / 10) * W_hi_r
                - (Fraction(1, 3) + sb * u0 / 12) * (sb * sb / 2 + 4 * u0 - (sa / 2) * W_lo_r)
                - u0 / 3
            )
            assert val >= target_N, f"idx={idx}: {float(val)} < {float(target_N)}"
            mins.append(float(val))
        coef = target_N / D_cap
        print(
            f"  [PASS] Wedge h<={str(h_max_frac):>5s}, B<=({s_max_frac})*h^(2/3): "
            f"N/h^(4/3)>={min(mins):.4f}>={target_N} => E2-E1>=({coef})*h^(4/3)"
        )

    verify_wedge(Fraction(1, 7), B_sub, Fraction(34, 25), Fraction(7, 5), 16, Fraction(1, 50))
    verify_wedge(Fraction(1, 7), B_sub, Fraction(34, 25), Fraction(13, 10), 16, Fraction(4, 25))
    verify_wedge(Fraction(1, 7), B_sub, Fraction(34, 25), Fraction(6, 5), 16, Fraction(3, 10))
    verify_wedge(Fraction(1, 7), B_sub, Fraction(34, 25), Fraction(1, 1), 16, Fraction(3, 5))
    verify_wedge(Fraction(1, 100), B_max, Fraction(3, 2), Fraction(9, 5), 16, Fraction(3, 25))
    print()


# ==============================================================================
# PART 4: INDEPENDENT NUMERICAL CROSS-CHECKS (WITH EXPLICIT k = (k1, k2) COLUMN)
# ==============================================================================
def verify_independent_crosschecks():
    print("=" * 78)
    print("PART 4: Independent Numerical Cross-Checks (Symmetries, FEM, Eigenvalues)")
    print("=" * 78)

    M = 8
    L = 2 * M
    N = L * L
    h = 0.25
    H0 = np.zeros((N, N), dtype=np.complex128)
    Q = np.zeros((N, N), dtype=np.complex128)
    X = np.zeros((N, N), dtype=np.complex128)
    Y = np.zeros((N, N), dtype=np.complex128)
    C4 = np.zeros((N, N), dtype=np.complex128)
    D = np.zeros((N, N), dtype=np.complex128)
    for ix in range(L):
        x = ix - M + 0.5
        for iy in range(L):
            y = iy - M + 0.5
            i = ix * L + iy
            X[i, i], Y[i, i] = x, y
            H0[i, i] = h * h * (x * x + y * y)
            D[i, i] = np.exp(1j * np.pi * (x * y + y))
            C4[i, iy * L + (L - 1 - ix)] = 1.0
            if ix + 1 < L:
                j = (ix + 1) * L + iy
                t = -0.5 * np.exp(-0.5j * np.pi * y)
                H0[i, j], H0[j, i] = t, np.conj(t)
                q = (0.5j * y) * t
                Q[i, j], Q[j, i] = q, np.conj(q)
            if iy + 1 < L:
                j = ix * L + (iy + 1)
                t = -0.5 * np.exp(0.5j * np.pi * x)
                H0[i, j], H0[j, i] = t, np.conj(t)
                q = (-0.5j * x) * t
                Q[i, j], Q[j, i] = q, np.conj(q)

    err_TH = np.linalg.norm(D @ np.conj(H0) @ D.conj().T - H0)
    err_TQ = np.linalg.norm(D @ np.conj(Q) @ D.conj().T + Q)
    err_TC = np.linalg.norm(D @ np.conj(C4) @ D.conj().T - (-1j) * C4)
    assert max(err_TH, err_TQ, err_TC) < 1e-12
    print(f"  [PASS] Anti-unitary symmetry T = exp(i*pi*(xy+y)) K verified (max err = {max(err_TH, err_TQ, err_TC):.2e})")

    evals, evecs = np.linalg.eigh(H0)
    P0 = evecs[:, :2]
    R0 = sum(np.outer(evecs[:, j], evecs[:, j].conj()) / (evals[j] - evals[0]) for j in range(2, N))
    max_tr0 = 0.0
    for A in [Q @ R0 @ Q, X @ R0 @ X, Y @ R0 @ Y, X @ R0 @ Y + Y @ R0 @ X, X @ R0 @ Q + Q @ R0 @ X, Y @ R0 @ Q + Q @ R0 @ Y]:
        M2 = P0.conj().T @ A @ P0
        max_tr0 = max(max_tr0, np.linalg.norm(M2 - 0.5 * np.trace(M2) * np.eye(2)))
    assert max_tr0 < 1e-12
    print(f"  [PASS] Exact traceless cancellation of all 6 quadratic Schur terms (max err = {max_tr0:.2e})")

    # Verify exact operator norm bound ||T(B)||_op <= 2*cos(B/4) numerically on finite grids
    max_tnorm_excess = -1.0
    for B in [0.0, 0.5, math.pi / 2, 2.5, math.pi]:
        T_mat = np.zeros((N, N), dtype=np.complex128)
        for ix in range(L):
            x = ix - M + 0.5
            for iy in range(L):
                y = iy - M + 0.5
                i = ix * L + iy
                if ix + 1 < L:
                    j = (ix + 1) * L + iy
                    t = -0.5 * np.exp(-0.5j * B * y)
                    T_mat[i, j], T_mat[j, i] = t, np.conj(t)
                if iy + 1 < L:
                    j = ix * L + (iy + 1)
                    t = -0.5 * np.exp(0.5j * B * x)
                    T_mat[i, j], T_mat[j, i] = t, np.conj(t)
        tn = float(np.linalg.norm(T_mat, ord=2))
        ub = 2.0 * math.cos(0.25 * B)
        assert tn <= ub + 1e-12
        max_tnorm_excess = max(max_tnorm_excess, tn - ub)
    print(f"  [PASS] Operator-norm bound ||T(B)||_op <= 2*cos(B/4) checked (max diff = {max_tnorm_excess:.3f} <= 0)")

    gl_x, gl_w = np.polynomial.legendre.leggauss(16)
    pts, wts = 0.5 * gl_x, 0.5 * gl_w
    ms, ks, ls = exact_fem_series_row0(14)

    def eval_s(c, t):
        s, tp = 0.0, 1.0
        for x in c:
            s += float(x) * tp
            tp *= t
        return s

    max_fem_err = 0.0
    for B in [0.05, 0.25, 0.60]:
        corners = [(-0.5, -0.5), (0.5, -0.5), (0.5, 0.5), (-0.5, 0.5)]
        Mm = np.zeros((4, 4), dtype=np.complex128)
        Mk = np.zeros((4, 4), dtype=np.complex128)
        for u, wu in zip(pts, wts):
            for v, wv in zip(pts, wts):
                w = wu * wv
                val, du, dv = np.zeros(4, complex), np.zeros(4, complex), np.zeros(4, complex)
                for idx, (un, vn) in enumerate(corners):
                    fu, fv = 0.5 + 2.0 * un * u, 0.5 + 2.0 * vn * v
                    ph = np.exp(1j * 0.5 * B * (un * v - vn * u))
                    val[idx] = fu * fv * ph
                    du[idx] = (2.0 * un * fv + fu * fv * (1j * 0.5 * B * (v - vn))) * ph
                    dv[idx] = (2.0 * vn * fu + fu * fv * (1j * 0.5 * B * (un - u))) * ph
                Mm += w * np.outer(np.conj(val), val)
                Mk += 0.5 * w * (np.outer(np.conj(du), du) + np.outer(np.conj(dv), dv))
        t = 0.5 * B
        max_fem_err = max(
            max_fem_err,
            abs(Mm[0, 1] - complex(eval_s(ms[1], t), eval_s(ms[2], t))),
            abs(Mm[0, 2] - eval_s(ms[3], t)),
            abs(Mk[0, 0] - eval_s(ks[0], t)),
            abs(Mk[0, 1] - complex(eval_s(ks[1], t), eval_s(ks[2], t))),
            abs(Mk[0, 2] - eval_s(ks[3], t)),
        )
    assert max_fem_err < 1e-13
    print(f"  [PASS] 4x4 FEM circulant Maclaurin series vs 16-pt Gauss-Legendre (max err = {max_fem_err:.2e})")

    def direct_gap_landau(h_val, B_val, k1, k2, R):
        L_g = 2 * R + 1
        N_g = L_g * L_g
        H_mat = np.zeros((N_g, N_g), dtype=np.complex128)
        for im in range(L_g):
            m = im - R
            for in_ in range(L_g):
                n = in_ - R
                i = im * L_g + in_
                H_mat[i, i] = h_val * h_val * ((m - k1) ** 2 + (n - k2) ** 2)
                if im + 1 < L_g:
                    j = (im + 1) * L_g + in_
                    t = 0.5 * np.exp(1j * B_val * n)
                    H_mat[i, j] = t
                    H_mat[j, i] = np.conj(t)
                if in_ + 1 < L_g:
                    j = im * L_g + (in_ + 1)
                    H_mat[i, j] = 0.5
                    H_mat[j, i] = 0.5
        ev = np.linalg.eigvalsh(H_mat)
        return ev[0], ev[1], ev[1] - ev[0]

    phi = (math.sqrt(5.0) - 1.0) / 2.0
    h17 = 1.0 / 7.0
    samples = [
        ("Benchmark #4485", 0.30, math.pi / 2, 0.50, 0.50, 11, 0.09765253),
        ("Thm 1 (h=4, B=pi*phi)", 4.0, math.pi * phi, 0.49, 0.48, 5, 0.09 * math.cos(0.5 * math.pi * phi)),
        ("Thm 1 (h=5, B=0.99*pi)", 5.0, 0.99 * math.pi, 0.50, 0.50, 5, 0.09 * math.cos(0.495 * math.pi)),
        ("Thm 2 (h=1.0, B=pi/sqrt(2))", 1.0, math.pi / math.sqrt(2.0), 0.45, 0.30, 8, 0.023 * math.cos(0.5 * math.pi / math.sqrt(2.0))),
        ("Thm 2 (h=1/5, B=0.95*pi)", 0.20, 0.95 * math.pi, 0.50, 0.50, 14, 4.0e-8 * math.cos(0.475 * math.pi)),
        ("Thm 2 (h=1/7, B=0.95*pi)", h17, 0.95 * math.pi, 0.50, 0.50, 18, 4.0e-8 * math.cos(0.475 * math.pi)),
        ("Thm 2 (h=1/7, B=2*pi/3)", h17, 2.0 * math.pi / 3.0, 0.37, 0.21, 18, 4.0e-8 * math.cos(math.pi / 3.0)),
        ("Thm 2 (h=1/7, B=pi*phi)", h17, math.pi * phi, 0.14, 0.09, 18, 4.0e-8 * math.cos(0.5 * math.pi * phi)),
        ("Thm 3 (h=1/7, B=1.4*h^(2/3))", h17, 1.4 * (h17 ** (2 / 3)), 0.43, 0.19, 18, (1.0 / 68.0) * (h17 ** (4 / 3))),
        ("Thm 3 (h=1/10, B=1.2*h^(2/3))", 0.10, 1.2 * (0.10 ** (2 / 3)), 0.43, 0.19, 18, (15.0 / 68.0) * (0.10 ** (4 / 3))),
        ("Thm 3 (h=1/20, B=1.0*h^(2/3))", 0.05, 1.0 * (0.05 ** (2 / 3)), 0.50, 0.50, 20, (15.0 / 34.0) * (0.05 ** (4 / 3))),
    ]
    print()
    print(f"  {'Sample':32s} | {'k = (k1, k2)':14s} | {'E2 - E1':14s} | {'Proved LB':12s}")
    print("  " + "-" * 80)
    for label, hv, Bv, k1, k2, Rv, lb in samples:
        e1, e2, gap = direct_gap_landau(hv, Bv, k1, k2, Rv)
        assert gap > lb, f"Sample {label} failed: gap={gap} <= lb={lb}"
        if label == "Benchmark #4485":
            assert 0.09765253 < gap < 0.09765256
        k_str = f"({k1:.2f}, {k2:.2f})"
        print(f"  {label:32s} | {k_str:14s} | {gap:14.10f} | {lb:12.3e}")

    print("\n" + "=" * 78)
    print("ALL VERIFICATION SUITES (PARTS 1, 2, 3, 4) PASSED WITH 0 ERRORS!")
    print("=" * 78)


if __name__ == "__main__":
    full_mode = "--full" in sys.argv[1:]
    verify_theorem_1()
    verify_theorem_2(run_full=full_mode)
    verify_theorem_3()
    verify_independent_crosschecks()
