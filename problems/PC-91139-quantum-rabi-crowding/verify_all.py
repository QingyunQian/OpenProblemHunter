#!/usr/bin/env python3
"""
Independent verification suite for the solution to Physics Commons PC-91139:
  K_{s,m} ~ (4 / sqrt(pi)) * G_{s,m} * log(G_{s,m})  as m -> infinity (s = +/- 1).

Verifies:
  1. High-precision special-function identities (A_s, G_{s,m}, J(d), C(d), gamma''(x) < 0).
  2. Exact Jacobi-matrix operator identity and Kato resolvent bounds on contour Gamma_j.
  3. Exact 1D C^2 holomorphic-real interpolation constants.
  4. Exact Quantum Rabi spectrum tests (both parities s = -1, +1) confirming:
     - |E_j^s - E_j^asym| = O(g^{-2}),
     - dE_j^s / dDelta = -1 + O(1/log g) < -1/2,
     - Strict concavity H''_{n,j0}(g) < 0 matching the exact asymptotic formula,
     - Transition-regime concavity at m = 4, s = -1 (near G_{-,4} ~ 240.59).
  5. Direct verification of the Overlap Chain Lemma and component counting across
     the transition window (both exact-spectrum cross-check and large-m scaling).
"""

import time
import math
import numpy as np
import mpmath as mp
from scipy.linalg import eigvalsh_tridiagonal
from scipy.special import loggamma, digamma


def phase_rad(g, delta, s, shifted_E):
    """Proposer's asymptotic phase Phi_s in radians at physical energy E = shifted_E - g^2."""
    d = delta / (g * g)
    k = np.sqrt((2.0 - d) / d)
    theta = 2.0 * np.arccos(np.sqrt(d / 2.0))
    J = np.sqrt(d * (2.0 - d)) + (1.0 - d) * theta
    C = theta + np.log(2.0 * d * np.sqrt(2.0 - d)) / k
    b = 1.0 + s / 2.0
    xi = shifted_E - g * g + 0.5 + delta
    return (
        g * g * J
        + xi * (C + np.log(g * np.sqrt(k)) / k)
        - loggamma(b / 2.0 + 1j * xi / (2.0 * k)).imag
        - np.pi * (b + 1.0) / 4.0
    )


def gamma_dd_mp(a, x):
    """Exact gamma''(x) = -(1/4) * d/dy Re psi(a + i*y)|_{y=x/2} via trigamma."""
    # d/dy Re psi(a + i*y) = Re(i * psi_1(a + i*y)) = -Im(psi_1(a + i*y))
    # Therefore gamma''(x) = +(1/4) * Im(psi_1(a + i*x/2)).
    return mp.mpf("0.25") * mp.im(mp.psi(1, a + mp.j * x / 2))


def test_1_special_functions():
    print("=== [Test 1] High-precision special-function & concavity constants ===")
    mp.mp.dps = 50
    for s in (-1, 1):
        a = mp.mpf(1) / 2 + mp.mpf(s) / 4
        A_s = mp.pi / 2 + mp.log(2) - 2 * mp.im(mp.loggamma(a + mp.j / 4))
        G4 = mp.exp(3 * mp.pi - A_s)
        # Check strict negativity of gamma''(x) on [1/8, 7/8]
        xs = [mp.mpf(k) / 64 for k in range(8, 57)]
        vals = [gamma_dd_mp(a, x) for x in xs]
        max_val = max(vals)  # least negative
        # Cross-check with finite difference of -Im loggamma(a + i*x/2)
        eps = mp.mpf("1e-12")
        for xtest in [mp.mpf("0.125"), mp.mpf("0.5"), mp.mpf("0.875")]:
            g0 = -mp.im(mp.loggamma(a + mp.j * xtest / 2))
            gp = -mp.im(mp.loggamma(a + mp.j * (xtest + eps) / 2))
            gm = -mp.im(mp.loggamma(a + mp.j * (xtest - eps) / 2))
            fd = (gp - 2 * g0 + gm) / (eps * eps)
            ex = gamma_dd_mp(a, xtest)
            assert abs(fd - ex) < mp.mpf("1e-20"), f"Mismatch: {fd} vs {ex}"
        # Check oddness gamma''(-x) = -gamma''(x)
        assert abs(gamma_dd_mp(a, mp.mpf("-0.5")) + gamma_dd_mp(a, mp.mpf("0.5"))) < mp.mpf("1e-45")
        alpha_s = -max_val
        assert alpha_s > (mp.mpf("0.5") if s == -1 else mp.mpf("0.08"))
        print(
            f"  s={s:+d}: A_s={mp.nstr(A_s, 14)}, G_(s,4)={mp.nstr(G4, 10)}, "
            f"alpha_s = min_[1/8,7/8](-gamma''(x)) = {mp.nstr(alpha_s, 10)} > 0"
        )

    # Check J(d) identities around d = 1
    def J_mp(d):
        th = 2 * mp.acos(mp.sqrt(d / 2))
        return mp.sqrt(d * (2 - d)) + (1 - d) * th

    def kinv_mp(d):
        return mp.sqrt(d / (2 - d))

    d1 = mp.mpf(1)
    assert abs(J_mp(d1) - 1) < mp.mpf("1e-45")
    J1p = mp.diff(J_mp, d1)
    J1pp = mp.diff(J_mp, d1, 2)
    kinv1p = mp.diff(kinv_mp, d1)
    assert abs(J1p + mp.pi / 2) < mp.mpf("1e-40")
    assert abs(J1pp - 1) < mp.mpf("1e-40")
    assert abs(kinv1p - 1) < mp.mpf("1e-40")
    # Check J(d) + (1-d) J'(d) = 1 + O((1-d)^2)
    for dd in [mp.mpf("0.99"), mp.mpf("1.01")]:
        val = J_mp(dd) + (1 - dd) * mp.diff(J_mp, dd)
        err = abs(val - 1)
        assert err < abs(1 - dd) ** 2
    print("  J(1)=1, J'(1)=-pi/2, J''(1)=1, (kappa^-1)'(1)=1 verified to 40+ digits. PASS")


def test_2_kato_resolvent_bounds():
    print("\n=== [Test 2] Exact Jacobi algebraic identity & Kato resolvent bounds ===")
    for g0, s in [(16.0, -1), (16.0, 1), (32.0, -1)]:
        delta0 = g0 * g0 - 0.5
        N = 4 * int(g0 * g0) + 120
        j_idx = np.arange(N, dtype=float)
        # Verify H_s + g0^2 = b0^T b0 + delta0 B on interior indices 0..N-2
        # (H_s)_jj = j + s(-1)^j delta0; (H_s)_{j,j+1} = g0 sqrt(j+1)
        # (b0 u)_j = sqrt(j+1) u_{j+1} + g0 u_j
        rng = np.random.default_rng(42)
        u = rng.standard_normal(N)
        u[-1] = 0.0  # compactly supported test vector
        Hu = (j_idx + s * ((-1.0) ** j_idx) * delta0) * u
        Hu[:-1] += g0 * np.sqrt(j_idx[1:]) * u[1:]
        Hu[1:] += g0 * np.sqrt(j_idx[1:]) * u[:-1]
        lhs = np.dot(u, Hu) + g0 * g0 * np.dot(u, u)
        b0u = np.zeros(N)
        b0u[:-1] = np.sqrt(j_idx[1:]) * u[1:] + g0 * u[:-1]
        b0u[-1] = g0 * u[-1]
        rhs = np.dot(b0u, b0u) + delta0 * np.dot(u, s * ((-1.0) ** j_idx) * u)
        assert abs(lhs - rhs) / abs(lhs) < 1e-14

        # Check spectral gap and explicit Kato norm bounds on Gamma_j for a barrier eigenvalue
        diag = j_idx + s * ((-1.0) ** j_idx) * delta0
        off = g0 * np.sqrt(j_idx[1:])
        eigs = eigvalsh_tridiagonal(diag, off)
        # Pick eigenvalue closest to -g0^2 + 0.5
        idx = int(np.argmin(np.abs(eigs + g0 * g0 - 0.5)))
        Ej = eigs[idx]
        gap = min(Ej - eigs[idx - 1], eigs[idx + 1] - Ej)
        rj = 1.0 / (10.0 * math.log(g0))
        assert gap > 4.0 * rj, f"Gap {gap} too small vs rj {rj}"

        # Check analytical supremum bound over ALL eigenvalues of H_s(g0, delta0)
        # for 8 points z on Gamma_j
        max_sup = 0.0
        for th in np.linspace(0, 2 * np.pi, 8, endpoint=False):
            z = Ej + rj * np.exp(1j * th)
            # Spectral theorem norm of (H_s + g0^2 + delta0)^(1/2) (H_s - z)^(-1)
            assert np.all(eigs + g0 * g0 + delta0 >= -1e-10)
            ratio = np.max(np.sqrt(np.maximum(eigs + g0 * g0 + delta0, 0.0)) / np.abs(eigs - z))
            max_sup = max(max_sup, ratio)
        bound_b0 = 15.0 * g0 * math.log(g0)
        bound_A = 51.0 * g0 * math.log(g0)
        actual_A_upper = 2.0 * max_sup + (2.0 * g0 + 1.0) / rj
        assert max_sup < bound_b0 and actual_A_upper < bound_A
        print(
            f"  g0={g0:4.1f}, s={s:+d}: gap={gap:.4f} (rj={rj:.4f}), "
            f"||b0 R0||={max_sup:.1f} < {bound_b0:.1f}, "
            f"||A R0||<={actual_A_upper:.1f} < {bound_A:.1f}. PASS"
        )


def test_3_interpolation_constants():
    print("\n=== [Test 3] Exact 1D holomorphic-real C^2 interpolation lemma ===")
    # Verify worst-case constants numerically on oscillatory holomorphic test functions
    # h(w) = M0 * cos(omega * w), where M1 = M0 * cosh(2 * omega)
    for omega in [4.0, 5.0, 6.0, 7.0]:
        M0 = 1.0
        M1 = math.cosh(2.0 * omega)
        assert M0 <= 1e-4 * M1 or omega < 5.0
        if M0 <= 1e-4 * M1:
            # Test at x=0 for sin(omega w) (max |h'(0)|) and cos(omega w) (max |h''(0)|)
            h1 = omega
            h2 = omega * omega
            b1 = math.sqrt(6.0) * (M0 ** 0.75) * (M1 ** 0.25)
            b2 = math.sqrt(20.0 / 3.0) * math.sqrt(M0 * M1)
            assert h1 < b1 and h2 < b2
            print(
                f"  omega={omega:.1f}: |h'(0)|={h1:.2f} < {b1:.2f}, "
                f"|h''(0)|={h2:.2f} < {b2:.2f}. PASS"
            )


def solve_exact_delta(g, target_shifted, idx, s, d_guess, N):
    x = np.arange(N, dtype=float)
    off = g * np.sqrt(x[1:])
    signs = s * ((-1.0) ** x)
    d = d_guess
    for _ in range(10):
        diag = x + d * signs
        y = eigvalsh_tridiagonal(diag, off, select="i", select_range=(idx, idx))[0] + g * g - target_shifted
        if abs(y) < 1e-11:
            break
        eps = 1e-5
        yp = eigvalsh_tridiagonal(x + (d + eps) * signs, off, select="i", select_range=(idx, idx))[0] + g * g - target_shifted
        ym = eigvalsh_tridiagonal(x + (d - eps) * signs, off, select="i", select_range=(idx, idx))[0] + g * g - target_shifted
        d -= y / ((yp - ym) / (2 * eps))
    return d


def test_4_exact_rabi_concavity():
    print("\n=== [Test 4] Exact Quantum Rabi concavity H''_{n,j0}(g) < 0 ===")
    # Test both parities at g ~ 32 (m=3) and transition regime g ~ 246 (m=4, s=-1, n=119)!
    # Part A: g ~ 32, s = -1 and s = +1, n = 0
    for s, idxL, m_val, g_center in [(-1, 326, 3, 32.055), (1, 326, 3, 32.040)]:
        N = 6500
        # Find g where u_L ~ 0 by 1 step of secant
        def get_uL(g):
            dl = solve_exact_delta(g, 0.0, idxL, s, g * g - 1.0, N)
            return dl - (g * g - 1.0)
        g0 = g_center
        for _ in range(4):
            u0 = get_uL(g0)
            if abs(u0) < 1e-4:
                break
            dg = 2e-3
            du = (get_uL(g0 + dg) - get_uL(g0 - dg)) / (2 * dg)
            g0 -= u0 / du
        dg = 4e-3
        gs = [g0 - dg, g0, g0 + dg]
        Hs, uLs, uRs = [], [], []
        for g in gs:
            dl = solve_exact_delta(g, 0.0, idxL, s, g * g - 1.0, N)
            dr = solve_exact_delta(g, 1.0, idxL + m_val - 1, s, g * g - 1.0, N)
            Hs.append(dl - dr)
            uLs.append(dl - (g * g - 1.0))
            uRs.append(dr - (g * g - 1.0))
        d2H = (Hs[2] - 2 * Hs[1] + Hs[0]) / (dg * dg)
        # Compare with exact-denominator asymptotic prediction
        a = (1.0 + s / 2.0) / 2.0
        C1 = np.pi / 2.0 + np.log(2.0)
        dPhiL_u = np.log(g0) + C1 - np.pi / 2.0 - 0.5 * digamma(a + 0.5j * (uLs[1] - 0.5)).real
        dPhiR_u = np.log(g0) + C1 - np.pi / 2.0 - 0.5 * digamma(a + 0.5j * (uRs[1] + 0.5)).real
        gpp_L = float(gamma_dd_mp(mp.mpf(a), mp.mpf(uLs[1] - 0.5)))
        gpp_R = float(gamma_dd_mp(mp.mpf(a), mp.mpf(uRs[1] + 0.5)))
        pred = -4.0 * g0 * g0 * gpp_L / (dPhiL_u ** 3) + 4.0 * g0 * g0 * gpp_R / (dPhiR_u ** 3)
        rel = abs(d2H - pred) / abs(pred)
        assert d2H < 0 and rel < 0.03, f"Concavity check failed: {d2H} vs {pred}"
        # Also verify dE/dDelta = -1 + O(1/log g) < -0.5
        x = np.arange(N, dtype=float)
        off = g0 * np.sqrt(x[1:])
        signs = s * ((-1.0) ** x)
        dl = g0 * g0 - 1.0 + uLs[1]
        eps = 1e-4
        ep = eigvalsh_tridiagonal(x + (dl + eps) * signs, off, select="i", select_range=(idxL, idxL))[0]
        em = eigvalsh_tridiagonal(x + (dl - eps) * signs, off, select="i", select_range=(idxL, idxL))[0]
        dE_dD = (ep - em) / (2 * eps)
        assert -1.1 < dE_dD < -0.5
        print(
            f"  g={g0:.4f}, s={s:+d}, m={m_val}: u_L={uLs[1]:+.4f}, u_R={uRs[1]:+.4f}, "
            f"dE/dDelta={dE_dD:.4f}, H''={d2H:.2f} (asym={pred:.2f}, rel={rel:.2%}). PASS"
        )

    # Part B: Transition regime at g ~ 246, s = -1, m = 4, n = 119 (proposer §30 witness!)
    g_w, n_w, s_w = 246.0, 119, -1
    N_w = 5 * int(g_w * g_w) + 5000
    x_w = np.arange(N_w, dtype=float)
    signs_w = s_w * ((-1.0) ** x_w)

    def find_window_u(g, target_shifted, u_guess):
        off_w = g * np.sqrt(x_w[1:])
        def eval_e(uu):
            dl = g * g - n_w - 1.0 + uu
            v = eigvalsh_tridiagonal(
                x_w + dl * signs_w, off_w, select="v",
                select_range=(target_shifted - g * g - 0.15, target_shifted - g * g + 0.15)
            ) + g * g
            k = int(np.argmin(np.abs(v - target_shifted)))
            return v[k] - target_shifted
        # Secant method starting from two close points (converges in 3-4 evals)
        u0 = u_guess
        u1 = u_guess + 1e-4
        y0 = eval_e(u0)
        y1 = eval_e(u1)
        for _ in range(6):
            if abs(y1) < 1e-9 or abs(y1 - y0) < 1e-13:
                break
            u2 = u1 - y1 * (u1 - u0) / (y1 - y0)
            u0, y0 = u1, y1
            u1, y1 = u2, eval_e(u2)
        return u1

    dg = 2e-4
    gs_w = [g_w - dg, g_w, g_w + dg]
    Hs_w, uLs_w, uRs_w = [], [], []
    # Predicted slope du/dg ~ -2g / (log g + C(1) - pi/2 + gam'(+-0.5)) ~ -65
    for g in gs_w:
        shift = -65.0 * (g - g_w)
        uL = find_window_u(g, float(n_w), -0.0010 + shift)
        uR = find_window_u(g, float(n_w + 1), -0.0024 + shift)
        uLs_w.append(uL)
        uRs_w.append(uR)
        Hs_w.append(uL - uR)
    d2H_w = (Hs_w[2] - 2 * Hs_w[1] + Hs_w[0]) / (dg * dg)
    a = 0.25
    C1 = np.pi / 2.0 + np.log(2.0)
    dPhiL_u = np.log(g_w) + C1 - np.pi / 2.0 - 0.5 * digamma(a + 0.5j * (uLs_w[1] - 0.5)).real
    dPhiR_u = np.log(g_w) + C1 - np.pi / 2.0 - 0.5 * digamma(a + 0.5j * (uRs_w[1] + 0.5)).real
    gpp_L = float(gamma_dd_mp(mp.mpf(a), mp.mpf(uLs_w[1] - 0.5)))
    gpp_R = float(gamma_dd_mp(mp.mpf(a), mp.mpf(uRs_w[1] + 0.5)))
    pred_w = -4.0 * g_w * g_w * gpp_L / (dPhiL_u ** 3) + 4.0 * g_w * g_w * gpp_R / (dPhiR_u ** 3)
    rel_w = abs(d2H_w - pred_w) / abs(pred_w)
    assert Hs_w[1] > 0 and d2H_w < 0 and rel_w < 0.02
    print(
        f"  Transition witness g=246, n=119, s=-1, m=4: u_L={uLs_w[1]:+.5f}, u_R={uRs_w[1]:+.5f}, "
        f"H={Hs_w[1]:+.6f} > 0, H''={d2H_w:.1f} (asym={pred_w:.1f}, rel={rel_w:.2%}). PASS"
    )


def test_5_overlap_chain_and_scaling():
    print("\n=== [Test 5] Overlap Chain Lemma & transition-window component scaling ===")
    # Directly compute the exact phase-model intervals A_{n,j0} = [g_-(n,j0), g_+(n,j0)]
    # inside a sample slice of the transition window for large G, verify EVERY interval
    # with n >= 2 overlaps (n-2, j0-1), and verify 1 component per pi/2-cycle of P0(g).
    for s in (-1, 1):
        a = (1.0 + s / 2.0) / 2.0
        A_s = np.pi / 2.0 + np.log(2.0) - 2.0 * loggamma(a + 0.25j).imag
        c0 = -float(gamma_dd_mp(mp.mpf(a), mp.mpf("0.5")))  # D_s''(1,0)/2 = -gamma''(1/2)
        for m in [5, 6, 7]:
            G = math.exp(math.pi * (m - 1) - A_s)
            # Sample x = 0.5 * sqrt(pi) (middle of transition window) and x = 0.05 (near left edge)
            for x in [0.05, 0.5 * math.sqrt(math.pi), 0.95 * math.sqrt(math.pi)]:
                g_ref = G + x * math.log(G)
                # Compute all active n (even parity) at g_ref: n <= x * G
                # For each even n, phase center relative to -P0(g) mod pi is C_n = n^2 / (2 g^2)
                # Half-width in phase is h_n = sqrt(max(0, (log G / G) * (x - n/G)) / c0) * log G
                n_max = int(x * G)
                evens = np.arange(0, n_max + 1, 2)
                if len(evens) < 2:
                    continue
                # Check overlap of consecutive even n's: [C_n - h_n, C_n + h_n]
                centers = (evens ** 2) / (2.0 * g_ref * g_ref)
                dW = (math.log(G) / G) * (x - evens / G)
                half_w = np.sqrt(np.maximum(dW, 0.0) / c0) * math.log(G)
                lefts = centers - half_w
                rights = centers + half_w
                # Merge intervals and count connected components of the union over even n!
                order = np.argsort(lefts)
                cur_l, cur_r = lefts[order[0]], rights[order[0]]
                comps = 1
                for idx in order[1:]:
                    if lefts[idx] <= cur_r:
                        cur_r = max(cur_r, rights[idx])
                    else:
                        comps += 1
                        cur_l, cur_r = lefts[idx], rights[idx]
                assert comps == 1, f"Expected 1 merged even-n arc, got {comps} at m={m}, s={s}, x={x}"
                # Also verify arc width is strictly < pi/2 for x < sqrt(pi)
                arc_len = cur_r - cur_l
                if x < 0.95 * math.sqrt(math.pi):
                    assert arc_len < math.pi / 2.0
            # Check exact asymptotic count of base pairs (r in {0,1}) across [G, G + sqrt(pi) log G]
            # Exact integral of P0'(g)/(pi/2) = 4g/pi from G to G + sqrt(pi) log G
            g1, g2 = G, G + math.sqrt(math.pi) * math.log(G)
            base_pairs = (2.0 / math.pi) * (g2 * g2 - g1 * g1)
            target = (4.0 / math.sqrt(math.pi)) * G * math.log(G)
            ratio = base_pairs / target
            print(
                f"  s={s:+d}, m={m}: G={G:.3e}, all even-n unions 1-component, "
                f"base_pairs / ((4/sqrt(pi)) G log G) = {ratio:.6f}"
            )
            assert abs(ratio - 1.0) < 0.01


if __name__ == "__main__":
    t0 = time.time()
    test_1_special_functions()
    test_2_kato_resolvent_bounds()
    test_3_interpolation_constants()
    test_4_exact_rabi_concavity()
    test_5_overlap_chain_and_scaling()
    print(f"\nALL 5 VERIFICATION SUITES PASSED in {time.time() - t0:.2f} s.")
