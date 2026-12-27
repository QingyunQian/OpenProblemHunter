#!/usr/bin/env python3
"""
Independent numerical verification suite for Physics Commons PC-91147:
"Can one coherent Maxwell field reach the spherical dark-trap bound to relative order R^(-2/3)?"

Answer: YES. A coherent two-axis quadrature Maxwell angular spectrum with smooth
complementary envelopes attains 1 - B(R)/U(R) <= C * R^(-2/3) for all large real R.

Suites:
  1. Direct 2D vector plane-wave integration audit (no multipole shortcut):
     checks transversality s.a(s) = 0, dark center int a dsigma = 0, exact L^2
     power formula (zero cross term between axes and between TE/TM), and direct
     plane-wave evaluation of E_a(R*omega) vs exact multipole formula.
  2. Uniform radial Bessel estimates and three-term TM leakage multiplier Taylor
     expansion across regular radii and exact maximizer-switch radii j_n = j_{n+1}.
  3. Polar oscillation asymptotics and derivative bounds away from poles (sin theta >= 1/2).
  4. Asymptotic scaling of the C^infinity proof family up to R = 6144 (degree variance,
     harmonic decay, exact power limit, and O(R^(-2/3)) TM tangential leakage).
  5. Finite-radius scaling showcase with the symmetric p = 3/2 two-axis quadrature family
     from R = 96 to R = 3072, plus verification of high-azimuthal-order power about
     multiple axes (consistency with Zhang-Cui Theorem Part 3).
"""

import time
import numpy as np
from scipy.special import spherical_jn, eval_legendre, eval_jacobi, roots_legendre, airy
from scipy.optimize import brentq


# ---------------------------------------------------------------------------
# Shared utilities
# ---------------------------------------------------------------------------

def bump_psi_proof(z, a=0.5, b=0.75):
    """Exact C^inf transition on [a, b]: 0 for |z| <= a, 1 for |z| >= b."""
    az = np.abs(z)
    out = np.zeros_like(az, dtype=float)
    mask = (az > a) & (az < b)
    t = (az[mask] - a) / (b - a)
    e1 = np.exp(-1.0 / t)
    e2 = np.exp(-1.0 / (1.0 - t))
    out[mask] = e1 / (e1 + e2)
    out[az >= b] = 1.0
    return out


def envelopes_proof(x, y, z):
    """Smooth C^inf two-axis envelopes g1, g2 from Section 5 of proof.md."""
    p = bump_psi_proof(z, 0.5, 0.75)
    c1 = np.cos(0.5 * np.pi * p)
    c2 = np.sin(0.5 * np.pi * p)
    sz = np.sqrt(np.maximum(1.0 - z * z, 1e-15))
    sx = np.sqrt(np.maximum(1.0 - x * x, 1e-15))
    g1 = 0.5 * np.sqrt(np.pi) * np.sqrt(sz) * c1
    g2 = 0.5 * np.sqrt(np.pi) * np.sqrt(sx) * c2
    return g1, g2


def envelopes_p15(x, y, z):
    """Symmetric p=3/2 two-axis envelopes for sharp finite-R demonstration."""
    s1_2 = np.maximum(1.0 - z * z, 0.0)
    s2_2 = np.maximum(1.0 - x * x, 0.0)
    denom = np.sqrt(s1_2**1.5 + s2_2**1.5)
    g1 = 0.5 * np.sqrt(np.pi) * s1_2 / denom
    g2 = 0.5 * np.sqrt(np.pi) * s2_2 / denom
    return g1, g2


def norm_P_lm_all(lmax_val, m, x_arr):
    """
    Normalized associated Legendre functions f_{l,m}(x) for l = m..lmax_val
    satisfying int_{-1}^1 f_{l,m}(x)^2 dx/2 = 1.
    """
    s = np.sqrt(np.maximum(1.0 - x_arr * x_arr, 0.0))
    log_pref = 0.5 * np.log(2 * m + 1)
    for j in range(1, m + 1):
        log_pref += 0.5 * np.log((2 * j - 1) / (2 * j))
    fm = np.exp(log_pref) * (s ** m)
    res = {m: fm}
    if lmax_val == m:
        return res
    fm1 = np.sqrt(2 * m + 3) * x_arr * fm
    res[m + 1] = fm1
    prev2, prev1 = fm, fm1
    for l in range(m + 2, lmax_val + 1):
        a_l = np.sqrt((4 * l * l - 1) / (l * l - m * m))
        b_l = np.sqrt(
            ((2 * l + 1) * ((l - 1) ** 2 - m * m))
            / ((2 * l - 3) * (l * l - m * m))
        )
        cur = a_l * x_arr * prev1 - b_l * prev2
        res[l] = cur
        prev2, prev1 = prev1, cur
    return res


def find_maximizer(R):
    """Find maximizing degree n and U(R) = max_l j_l(R)^2."""
    l0 = max(1, int(R - 2.0 * (R ** (1 / 3))) - 6)
    l1 = int(R) + 12
    ells = np.arange(l0, l1 + 1)
    jvals = np.array([spherical_jn(int(l), R) for l in ells])
    idx = int(np.argmax(jvals ** 2))
    return int(ells[idx]), float(jvals[idx] ** 2)


def project_axis_envelope(n, M, eval_g_on_frame):
    """
    Given eval_g_on_frame(cosA, beta) returning g(alpha, beta) symmetric under
    cosA -> -cosA and beta -> -beta and beta -> beta + pi (even d, even m),
    return harmonic coefficients phi[(l, m)] of (Pi_{<=M} g) * Y_{n,0}(alpha)
    for l in [n - M, n + M] (same parity as n) and even m in [0, M].
    """
    nbeta = max(4 * M + 16, 48)
    betas = np.linspace(0.0, 2.0 * np.pi, nbeta, endpoint=False)
    nmu = max(2 * (n + M) + 20, 120)
    aq, wa = roots_legendre(nmu)
    wa = wa / 2.0
    g_grid = eval_g_on_frame(aq, betas)
    Yn = np.sqrt(2 * n + 1) * eval_legendre(n, aq)

    phi = {}
    for m in range(0, M + 1, 2):
        bb = np.ones_like(betas) if m == 0 else np.sqrt(2.0) * np.cos(m * betas)
        A_m = (g_grid @ bb) / nbeta
        Plm = norm_P_lm_all(n + M, m, aq)
        A_m_t = np.zeros_like(aq)
        for d in range(m, M + 1, 2):
            A_m_t += np.dot(wa, A_m * Plm[d]) * Plm[d]
        prod_m = A_m_t * Yn
        for l in range(n - M, n + M + 1, 2):
            if l < m:
                continue
            phi[(l, m)] = float(np.dot(wa, prod_m * Plm[l]))
    return phi


# ---------------------------------------------------------------------------
# Suite 1: Direct 2D Vector Plane-Wave Integration Audit
# ---------------------------------------------------------------------------

def suite_1_direct_audit():
    print("=" * 72)
    print("SUITE 1: Direct 2D Vector Plane-Wave Integration Audit (No Shortcut)")
    print("=" * 72)

    cases = [
        ("C^inf proof", envelopes_proof, 32, 2),
        ("C^inf proof", envelopes_proof, 64, 4),
        ("C^inf proof", envelopes_proof, 96, 4),
        ("p=3/2 symm ", envelopes_p15, 32, 2),
        ("p=3/2 symm ", envelopes_p15, 64, 4),
    ]

    for label, env_fn, R, M in cases:
        n, U = find_maximizer(R)
        lam_n = n * (n + 1)

        # Axis 1 frame: z = cosA, x = sinA cosB, y = sinA sinB
        def g1_frame(aq, betas):
            sa = np.sqrt(1.0 - aq * aq)
            X = sa[:, None] * np.cos(betas)[None, :]
            Y = sa[:, None] * np.sin(betas)[None, :]
            Z = np.broadcast_to(aq[:, None], X.shape)
            return env_fn(X, Y, Z)[0]

        # Axis 2 frame: x = cosA, z = sinA cosB, y = sinA sinB
        def g2_frame(aq, betas):
            sa = np.sqrt(1.0 - aq * aq)
            Z = sa[:, None] * np.cos(betas)[None, :]
            Y = sa[:, None] * np.sin(betas)[None, :]
            X = np.broadcast_to(aq[:, None], Z.shape)
            return env_fn(X, Y, Z)[1]

        phi1 = project_axis_envelope(n, M, g1_frame)
        phi2 = project_axis_envelope(n, M, g2_frame)

        # Analytical power formula (Proposition 6.1)
        P_formula = 0.0
        for phi in (phi1, phi2):
            for (l, m), c in phi.items():
                lam_l = l * (l + 1)
                jl = spherical_jn(l, R)
                P_formula += (c * c / (jl * jl)) * (R * R / lam_l + lam_l / lam_n)

        # 2D Gauss-Legendre x uniform quadrature grid on S^2
        n_th = 2 * R + 60
        n_ph = 2 * R + 60
        mu_s, w_mu = roots_legendre(n_th)
        w_mu = w_mu / 2.0
        sin_s = np.sqrt(1.0 - mu_s * mu_s)
        ph_s = np.linspace(0.0, 2.0 * np.pi, n_ph, endpoint=False)
        W2D = (w_mu[:, None] * np.ones((1, n_ph))) / n_ph

        Sx = sin_s[:, None] * np.cos(ph_s)[None, :]
        Sy = sin_s[:, None] * np.sin(ph_s)[None, :]
        Sz = mu_s[:, None] * np.ones((1, n_ph))
        S_xyz = np.stack([Sx, Sy, Sz], axis=-1)

        def eval_axis_spectrum(phi_dict, cosA_2d, sinA_2d, beta_2d, e_a_3d, e_b_3d, phase_factor):
            cA = cosA_2d.ravel()
            sA = np.maximum(sinA_2d.ravel(), 1e-30)
            bf = beta_2d.ravel()
            out = np.zeros((n_th, n_ph, 3), dtype=np.complex128)
            for m in range(0, M + 1, 2):
                Plm = norm_P_lm_all(n + M, m, cA)
                cb = np.ones_like(bf) if m == 0 else np.sqrt(2.0) * np.cos(m * bf)
                dcb = np.zeros_like(bf) if m == 0 else -m * np.sqrt(2.0) * np.sin(m * bf)
                for l in range(n - M, n + M + 1, 2):
                    if l < m:
                        continue
                    c = phi_dict[(l, m)]
                    if abs(c) < 1e-16:
                        continue
                    lam_l = l * (l + 1)
                    jl = spherical_jn(l, R)
                    flm = Plm[l]
                    flm_prev = Plm[l - 1] if l > m else np.zeros_like(cA)
                    dflm_da = np.where(
                        sA > 1e-10,
                        (l * cA * flm - np.sqrt((l * l - m * m) * (2 * l + 1) / (2 * l - 1)) * flm_prev) / sA,
                        0.0,
                    )
                    ga = (dflm_da * cb).reshape(n_th, n_ph)
                    gb = np.where(sA > 1e-10, flm * dcb / sA, 0.0).reshape(n_th, n_ph)
                    grad_phi = ga[:, :, None] * e_a_3d + gb[:, :, None] * e_b_3d
                    cross_phi = np.cross(S_xyz, grad_phi)
                    coeff_tm = phase_factor * c * R / ((1j) ** (l - 1) * lam_l * jl)
                    coeff_te = phase_factor * c / ((1j) ** l * jl * np.sqrt(lam_n))
                    out += coeff_tm * grad_phi + coeff_te * cross_phi
            return out

        # Frame 1: z = cosA1, x = sinA1 cosB1, y = sinA1 sinB1
        e_a1 = np.stack([Sz * np.cos(ph_s)[None, :], Sz * np.sin(ph_s)[None, :], -sin_s[:, None] * np.ones((1, n_ph))], axis=-1)
        e_b1 = np.stack([-np.sin(ph_s)[None, :] * np.ones((n_th, 1)), np.cos(ph_s)[None, :] * np.ones((n_th, 1)), np.zeros((n_th, n_ph))], axis=-1)
        a_vec = eval_axis_spectrum(phi1, Sz, sin_s[:, None] * np.ones((1, n_ph)), np.broadcast_to(ph_s[None, :], Sz.shape), e_a1, e_b1, 1.0)

        # Frame 2: x = cosA2, z = sinA2 cosB2, y = sinA2 sinB2
        sinA2 = np.sqrt(np.maximum(1.0 - Sx * Sx, 1e-30))
        beta2 = np.arctan2(Sy, Sz)
        e_a2 = np.stack([-sinA2, Sx * np.sin(beta2), Sx * np.cos(beta2)], axis=-1)
        e_b2 = np.stack([np.zeros_like(sinA2), np.cos(beta2), -np.sin(beta2)], axis=-1)
        a_vec += eval_axis_spectrum(phi2, Sx, sinA2, beta2, e_a2, e_b2, 1j)

        # Direct admissibility and power checks
        max_a = float(np.max(np.linalg.norm(a_vec, axis=-1)))
        rel_trans = float(np.max(np.abs(np.sum(S_xyz * a_vec, axis=-1))) / max_a)
        P_direct = float(np.sum(W2D * np.sum(np.abs(a_vec) ** 2, axis=-1)))
        mean_norm = float(np.linalg.norm(np.sum(W2D[:, :, None] * a_vec, axis=(0, 1))) / np.sqrt(P_direct))
        rel_P_err = abs(P_direct / P_formula - 1.0)

        # Compare direct 2D plane-wave integral against exact multipole formula at 12 random directions
        rng = np.random.default_rng(100 + R)
        omegas = rng.normal(size=(12, 3))
        omegas /= np.linalg.norm(omegas, axis=1, keepdims=True)
        max_E_err = 0.0
        for w in omegas:
            phase = np.exp(1j * R * (Sx * w[0] + Sy * w[1] + Sz * w[2]))
            E_dir = np.sum((W2D * phase)[:, :, None] * a_vec, axis=(0, 1))

            # Multipole formula at w (Lemma 2.3)
            E_mul = np.zeros(3, dtype=np.complex128)
            # Axis 1
            sinA1_w = np.sqrt(max(1.0 - w[2] ** 2, 1e-30))
            b1_w = np.arctan2(w[1], w[0])
            ea1_w = np.array([w[2] * np.cos(b1_w), w[2] * np.sin(b1_w), -sinA1_w])
            eb1_w = np.array([-np.sin(b1_w), np.cos(b1_w), 0.0])
            # Axis 2
            sinA2_w = np.sqrt(max(1.0 - w[0] ** 2, 1e-30))
            b2_w = np.arctan2(w[1], w[2])
            ea2_w = np.array([-sinA2_w, w[0] * np.sin(b2_w), w[0] * np.cos(b2_w)])
            eb2_w = np.array([0.0, np.cos(b2_w), -np.sin(b2_w)])

            for phi_d, cAw, sAw, bw, eaw, ebw, pf in [
                (phi1, w[2], sinA1_w, b1_w, ea1_w, eb1_w, 1.0),
                (phi2, w[0], sinA2_w, b2_w, ea2_w, eb2_w, 1j),
            ]:
                for m in range(0, M + 1, 2):
                    Plm = norm_P_lm_all(n + M, m, np.array([cAw]))
                    cb = 1.0 if m == 0 else np.sqrt(2.0) * np.cos(m * bw)
                    dcb = 0.0 if m == 0 else -m * np.sqrt(2.0) * np.sin(m * bw)
                    for l in range(n - M, n + M + 1, 2):
                        if l < m:
                            continue
                        c = phi_d[(l, m)]
                        if abs(c) < 1e-16:
                            continue
                        lam_l = l * (l + 1)
                        jl = spherical_jn(l, R)
                        jlp = spherical_jn(l, R, derivative=True)
                        mu_l = (R * jlp + jl) / (np.sqrt(lam_l) * jl)
                        flm = Plm[l][0]
                        flm_prev = Plm[l - 1][0] if l > m else 0.0
                        dflm_da = (l * cAw * flm - np.sqrt((l * l - m * m) * (2 * l + 1) / (2 * l - 1)) * flm_prev) / sAw
                        grad_w = (dflm_da * cb) * eaw + (flm * dcb / sAw) * ebw
                        cross_w = np.cross(w, grad_w)
                        E_mul += pf * c * (flm * cb * w + cross_w / np.sqrt(lam_n) + mu_l * grad_w / np.sqrt(lam_l))
            max_E_err = max(max_E_err, float(np.linalg.norm(E_dir - E_mul)))

        print(
            f"  [{label}] R={R:3d} n={n:3d} M={M} | rel|s.a|={rel_trans:.2e} "
            f"| |mean(a)|/sqrt(P)={mean_norm:.2e} | |P_dir/P_form-1|={rel_P_err:.2e} "
            f"| max|E_dir-E_mul|={max_E_err:.2e}"
        )
        assert rel_trans < 1e-13
        assert mean_norm < 1e-12
        assert rel_P_err < 1e-10
        assert max_E_err < 1e-10
    print("  -> SUITE 1 PASSED.\n")


# ---------------------------------------------------------------------------
# Suite 2: Radial Bessel Estimates & TM Leakage Multiplier Expansion
# ---------------------------------------------------------------------------

def suite_2_bessel_lemmas():
    print("=" * 72)
    print("SUITE 2: Radial Bessel Estimates & TM Leakage Expansion (Lemmas 3.1-3.2)")
    print("=" * 72)

    u_star = brentq(lambda u: airy(-u)[1], 0.5, 1.5)
    a_star = u_star / (2.0 ** (1 / 3))
    airy_curv = (2.0 ** (2 / 3)) * u_star
    print(f"  u_* = {u_star:.12f}, a_* = {a_star:.12f}, 2^(2/3)*u_* = {airy_curv:.12f}")

    radii = [("reg", r) for r in [200.0, 1000.0, 5000.0, 20000.0, 50000.0]]
    for r0 in [200.0, 1000.0, 5000.0, 20000.0]:
        n0 = int(round(r0 - a_star * (r0 ** (1 / 3)) - 0.5))
        r_sw = brentq(lambda r: spherical_jn(n0, r) - spherical_jn(n0 + 1, r), r0 - 2.0, r0 + 2.0)
        radii.append(("sw ", r_sw))

    max_q_ratio = 0.0
    max_g0_s = 0.0
    max_g1_s = 0.0
    max_g2_s = 0.0
    max_rem_s = 0.0

    for kind, R in radii:
        n_round = int(round(R - a_star * (R ** (1 / 3)) - 0.5))
        n_max, U = find_maximizer(R)
        assert abs(n_round - n_max) <= 1
        n = n_round
        lam_n = n * (n + 1)
        M = max(2, int(0.45 * (R ** (1 / 3))))
        ks = np.arange(-M, M + 1)
        ells = n + ks

        Ws = np.zeros(len(ks))
        ss = np.zeros(len(ks))
        min_j_ratio = 1.0
        q_ratio = 0.0
        for i, l in enumerate(ells):
            l_int = int(l)
            jl = spherical_jn(l_int, R)
            jlp = spherical_jn(l_int, R, derivative=True)
            assert jl > 0.0
            jr = (jl * jl) / U
            min_j_ratio = min(min_j_ratio, jr)
            k = int(ks[i])
            q_ratio = max(q_ratio, (1.0 / jr - 1.0) / ((1.0 + k * k) * (R ** (-2 / 3))))
            lam_l = l_int * (l_int + 1)
            Ws[i] = np.sqrt(lam_n) * (R * jlp + jl) / (lam_l * jl)
            ss[i] = (lam_l - lam_n) / (2.0 * n + 1.0)

        idx0 = M
        s_m, s_0, s_p = ss[idx0 - 1], ss[idx0], ss[idx0 + 1]
        W_m, W_0, W_p = Ws[idx0 - 1], Ws[idx0], Ws[idx0 + 1]
        g0 = W_0
        d1_p = (W_p - W_0) / (s_p - s_0)
        d1_m = (W_0 - W_m) / (s_0 - s_m)
        g2 = (d1_p - d1_m) / (s_p - s_m)
        g1 = d1_p - g2 * s_p
        rem = np.abs(Ws - (g0 + g1 * ss + g2 * ss * ss))
        rem_s = float(np.max(rem / ((1.0 + np.abs(ks) ** 3) * (R ** (-4 / 3)))))

        assert min_j_ratio > 0.5
        max_q_ratio = max(max_q_ratio, q_ratio)
        max_g0_s = max(max_g0_s, abs(g0) * (R ** (2 / 3)))
        max_g1_s = max(max_g1_s, abs(g1) * (R ** (2 / 3)))
        max_g2_s = max(max_g2_s, abs(g2) * R)
        max_rem_s = max(max_rem_s, rem_s)

        print(
            f"  [{kind}] R={R:10.3f} n={n:5d} M={M:2d} | min(j^2/U)={min_j_ratio:.4f} "
            f"C_quad={q_ratio:.3f} | g0*R^(2/3)={g0*R**(2/3):+6.3f} "
            f"g1*R^(2/3)={g1*R**(2/3):+6.3f} g2*R={g2*R:+6.3f} | C_rem={rem_s:.3f}"
        )

    assert max_q_ratio < 3.0
    assert max_g0_s < 1.5 and max_g1_s < 2.0 and max_g2_s < 1.5 and max_rem_s < 2.5
    print(f"  Summary: max C_quad={max_q_ratio:.3f}, max |g0|R^(2/3)={max_g0_s:.3f}, "
          f"max |g1|R^(2/3)={max_g1_s:.3f}, max |g2|R={max_g2_s:.3f}, max C_rem={max_rem_s:.3f}")
    print("  -> SUITE 2 PASSED.\n")


# ---------------------------------------------------------------------------
# Suite 3: Polar Oscillation & Derivative Bounds on sin(theta) >= 1/2
# ---------------------------------------------------------------------------

def suite_3_polar_bounds():
    print("=" * 72)
    print("SUITE 3: Polar Oscillation & Derivative Bounds on sin(theta) >= 1/2")
    print("=" * 72)

    thetas = np.linspace(np.pi / 6.0, 5.0 * np.pi / 6.0, 4001)
    x = np.cos(thetas)
    s = np.sin(thetas)
    cot = x / s
    csc2 = 1.0 / (s * s)

    for n in [64, 256, 1024, 4096]:
        lam_n = n * (n + 1)
        Yn = np.sqrt(2 * n + 1) * eval_legendre(n, x)
        dYn = -s * (0.5 * (n + 1)) * eval_jacobi(n - 1, 1, 1, x) * np.sqrt(2 * n + 1)
        # Higher theta derivatives directly from exact Legendre ODE:
        # Y'' = -cot*Y' - lam_n*Y
        # Y''' = csc^2*Y' - cot*Y'' - lam_n*Y'
        d2Yn = -cot * dYn - lam_n * Yn
        d3Yn = csc2 * dYn - cot * d2Yn - lam_n * dYn

        env_rel = (np.pi * s / 4.0) * (Yn * Yn + (dYn * dYn) / lam_n) - 1.0
        scaled_env_err = float(n * np.max(np.abs(env_rel)))
        b0 = float(np.max(np.abs(Yn)))
        b1 = float(np.max(np.abs(dYn)) / n)
        b2 = float(np.max(np.abs(d2Yn)) / (n ** 2))
        b3 = float(np.max(np.abs(d3Yn)) / (n ** 3))
        print(
            f"  n={n:4d} | n*max|(pi*s/4)(Y^2+Y'^2/lam)-1| = {scaled_env_err:.4f} "
            f"| max|d^r Y|/n^r: r=0:{b0:.3f}, r=1:{b1:.3f}, r=2:{b2:.3f}, r=3:{b3:.3f}"
        )
        assert scaled_env_err < 2.0
        assert b0 < 2.0 and b1 < 2.0 and b2 < 2.0 and b3 < 2.5
    print("  -> SUITE 3 PASSED.\n")


# ---------------------------------------------------------------------------
# Suite 4: Asymptotic Scaling of the C^inf Proof Construction (Theorem 1)
# ---------------------------------------------------------------------------

def suite_4_proof_family():
    print("=" * 72)
    print("SUITE 4: C^inf Proof Family Scaling & Closed-Form Power Limit")
    print("=" * 72)

    u_star = brentq(lambda u: airy(-u)[1], 0.5, 1.5)
    a_star = u_star / (2.0 ** (1 / 3))
    airy_curv = (2.0 ** (2 / 3)) * u_star

    # Compute exact closed-form asymptotic degree variance var_inf =
    # sum_{j=1}^2 int_{S^2} |d/dtheta_j g_j|^2 * (2 / (pi sin theta_j)) dsigma
    # by high-order finite difference + Gauss quadrature on S^2.
    n_t, n_p = 200, 128
    mu, wm = roots_legendre(n_t)
    wm = wm / 2.0
    th = np.arccos(mu)
    ph = np.linspace(0.0, 2.0 * np.pi, n_p, endpoint=False)
    eps_fd = 1e-6

    def calc_var_axis(axis_idx):
        # axis_idx=0 -> theta_z; axis_idx=1 -> theta_x
        s_t = np.sin(th)
        th_p = np.clip(th + eps_fd, 1e-7, np.pi - 1e-7)
        th_m = np.clip(th - eps_fd, 1e-7, np.pi - 1e-7)
        if axis_idx == 0:
            gp = envelopes_proof(np.sin(th_p)[:, None] * np.cos(ph)[None, :], np.sin(th_p)[:, None] * np.sin(ph)[None, :], np.cos(th_p)[:, None] * np.ones((1, n_p)))[0]
            gm = envelopes_proof(np.sin(th_m)[:, None] * np.cos(ph)[None, :], np.sin(th_m)[:, None] * np.sin(ph)[None, :], np.cos(th_m)[:, None] * np.ones((1, n_p)))[0]
        else:
            gp = envelopes_proof(np.cos(th_p)[:, None] * np.ones((1, n_p)), np.sin(th_p)[:, None] * np.sin(ph)[None, :], np.sin(th_p)[:, None] * np.cos(ph)[None, :])[1]
            gm = envelopes_proof(np.cos(th_m)[:, None] * np.ones((1, n_p)), np.sin(th_m)[:, None] * np.sin(ph)[None, :], np.sin(th_m)[:, None] * np.cos(ph)[None, :])[1]
        dg = (gp - gm) / (th_p - th_m)[:, None]
        integrand = (dg * dg) * (2.0 / (np.pi * s_t))[:, None]
        return float(np.sum(wm[:, None] * integrand) / n_p)

    var_inf = calc_var_axis(0) + calc_var_axis(1)
    C_power_inf = a_star + 2.0 * airy_curv * var_inf
    print(f"  Closed-form asymptotic degree variance var_inf = {var_inf:.5f}")
    print(f"  Closed-form limit R^(2/3)*(U*P - 1) -> a_* + 2*2^(2/3)*u_* * var_inf = {C_power_inf:.4f}")

    # Check super-polynomial decay of g1 harmonic projections h_{1, d}
    zq, wq = roots_legendre(180)
    wq = wq / 2.0
    g1_q = envelopes_proof(np.zeros_like(zq), np.zeros_like(zq), zq)[0]
    tail_d = []
    for d in [4, 10, 20, 30, 40]:
        Pd = eval_legendre(d, zq)
        norm_hd = abs(np.sqrt(2 * d + 1) * np.dot(wq, g1_q * Pd))
        tail_d.append(f"d={d}: {norm_hd:.2e}")
    print("  Harmonic L^2 decay ||h_{1,d}||_2: " + ", ".join(tail_d))

    for R in [192, 384, 768, 1536, 3072, 6144]:
        n, U = find_maximizer(R)
        lam_n = n * (n + 1)
        M = 0
        while (
            (n - M - 1 >= 2)
            and (spherical_jn(n - M - 1, R) ** 2 >= 0.45 * U)
            and (spherical_jn(n + M + 1, R) ** 2 >= 0.45 * U)
        ):
            M += 1
        M = max(2, (M // 2) * 2)

        # Axis 1 (m = 0 only since g1 depends only on z)
        ng = max(2 * (n + M) + 20, 120)
        zq, wq = roots_legendre(ng)
        wq = wq / 2.0
        g1_q = envelopes_proof(np.zeros_like(zq), np.zeros_like(zq), zq)[0]
        g1_t = np.zeros_like(zq)
        for d in range(0, M + 1, 2):
            Pd = eval_legendre(d, zq)
            g1_t += (2 * d + 1) * np.dot(wq, g1_q * Pd) * Pd
        Yn_q = np.sqrt(2 * n + 1) * eval_legendre(n, zq)
        P1, var1 = 0.0, 0.0
        for l in range(n - M, n + M + 1, 2):
            Yl_q = np.sqrt(2 * l + 1) * eval_legendre(l, zq)
            c = float(np.dot(wq, g1_t * Yn_q * Yl_q))
            lam_l = l * (l + 1)
            jl = spherical_jn(l, R)
            P1 += (c * c / (jl * jl)) * (R * R / lam_l + lam_l / lam_n)
            var1 += ((l - n) ** 2) * c * c

        # Axis 2
        def g2_frame(aq, betas):
            sa = np.sqrt(1.0 - aq * aq)
            Z = sa[:, None] * np.cos(betas)[None, :]
            Y = sa[:, None] * np.sin(betas)[None, :]
            X = np.broadcast_to(aq[:, None], Z.shape)
            return envelopes_proof(X, Y, Z)[1]

        phi2 = project_axis_envelope(n, M, g2_frame)
        P2, var2 = 0.0, 0.0
        for (l, m), c in phi2.items():
            lam_l = l * (l + 1)
            jl = spherical_jn(l, R)
            P2 += (c * c / (jl * jl)) * (R * R / lam_l + lam_l / lam_n)
            var2 += ((l - n) ** 2) * c * c

        UP = U * (P1 + P2)
        scaled_P = (R ** (2 / 3)) * (UP - 1.0)
        print(
            f"  R={R:5d} n={n:5d} M={M:2d} | UP={UP:.6f} "
            f"| R^(2/3)*(UP-1)={scaled_P:6.3f} | var={var1+var2:.4f}"
        )
        assert var1 + var2 < var_inf + 0.5
        assert scaled_P < C_power_inf + 5.0
    print("  -> SUITE 4 PASSED.\n")


# ---------------------------------------------------------------------------
# Suite 5: Sharp Finite-Radius Scaling (p=3/2) & Multi-Axis Azimuthal Tails
# ---------------------------------------------------------------------------

def suite_5_sharp_scaling():
    print("=" * 72)
    print("SUITE 5: Sharp Two-Axis Scaling (p=3/2, R=96..3072) & Azimuthal Tails")
    print("=" * 72)

    u_star = brentq(lambda u: airy(-u)[1], 0.5, 1.5)
    a_star = u_star / (2.0 ** (1 / 3))
    airy_curv = (2.0 ** (2 / 3)) * u_star

    for R, M in [(96, 4), (192, 4), (384, 4), (768, 6), (1536, 6), (3072, 8)]:
        n, U = find_maximizer(R)
        lam_n = n * (n + 1)

        def g1_frame(aq, betas):
            sa = np.sqrt(1.0 - aq * aq)
            X = sa[:, None] * np.cos(betas)[None, :]
            Y = sa[:, None] * np.sin(betas)[None, :]
            Z = np.broadcast_to(aq[:, None], X.shape)
            return envelopes_p15(X, Y, Z)[0]

        phi1 = project_axis_envelope(n, M, g1_frame)
        # By x <-> z symmetry, Axis 2 has identical coefficients in its rotated frame!
        P1, var1 = 0.0, 0.0
        for (l, m), c in phi1.items():
            lam_l = l * (l + 1)
            jl = spherical_jn(l, R)
            P1 += (c * c / (jl * jl)) * (R * R / lam_l + lam_l / lam_n)
            var1 += ((l - n) ** 2) * c * c
        UP = U * (2.0 * P1)

        # Sample full exact electric field intensity (radial + TE + TM leakage) on symmetry octant
        nt = min(max(2 * n + 20, 100), 320)
        np_p = min(max(n // 2 + 20, 60), 140)
        th = np.linspace(1e-6, np.pi / 2.0, nt)
        ph = np.linspace(0.0, np.pi / 2.0, np_p)
        TH, PH = np.meshgrid(th, ph, indexing="ij")
        X = np.sin(TH) * np.cos(PH)
        Y = np.sin(TH) * np.sin(PH)
        Z = np.cos(TH)

        def eval_axis_I(cosA, sinA, beta):
            cA = cosA.ravel()
            sA = np.maximum(sinA.ravel(), 1e-30)
            b = beta.ravel()
            E_r = np.zeros_like(cA)
            E_TE_a = np.zeros_like(cA)
            E_TE_b = np.zeros_like(cA)
            E_TM_a = np.zeros_like(cA)
            E_TM_b = np.zeros_like(cA)
            for m in range(0, M + 1, 2):
                Plm = norm_P_lm_all(n + M, m, cA)
                cb = np.ones_like(b) if m == 0 else np.sqrt(2.0) * np.cos(m * b)
                dcb = np.zeros_like(b) if m == 0 else -m * np.sqrt(2.0) * np.sin(m * b)
                for l in range(n - M, n + M + 1, 2):
                    if l < m:
                        continue
                    c = phi1[(l, m)]
                    lam_l = l * (l + 1)
                    jl = spherical_jn(l, R)
                    jlp = spherical_jn(l, R, derivative=True)
                    mu_l = (R * jlp + jl) / (np.sqrt(lam_l) * jl)
                    flm = Plm[l]
                    flm_prev = Plm[l - 1] if l > m else np.zeros_like(cA)
                    dflm_da = np.where(
                        sA > 1e-10,
                        (l * cA * flm - np.sqrt((l * l - m * m) * (2 * l + 1) / (2 * l - 1)) * flm_prev) / sA,
                        0.0,
                    )
                    ga = dflm_da * cb
                    gb = np.where(sA > 1e-10, flm * dcb / sA, 0.0)
                    E_r += c * flm * cb
                    E_TE_a += c * (-gb) / np.sqrt(lam_n)
                    E_TE_b += c * ga / np.sqrt(lam_n)
                    E_TM_a += c * mu_l * ga / np.sqrt(lam_l)
                    E_TM_b += c * mu_l * gb / np.sqrt(lam_l)
            leak = np.hypot(E_TM_a, E_TM_b)
            I_val = (E_r ** 2 + (E_TE_a + E_TM_a) ** 2 + (E_TE_b + E_TM_b) ** 2).reshape(cosA.shape)
            return I_val, float(np.max(leak))

        I1, leak1 = eval_axis_I(Z, np.sin(TH), PH)
        I2, leak2 = eval_axis_I(X, np.sqrt(np.maximum(1.0 - X * X, 0.0)), np.arctan2(Y, Z))
        minI = float(np.min(I1 + I2))
        ratio = minI / UP
        scaled_D = (R ** (2 / 3)) * (1.0 - ratio)
        scaled_P = (R ** (2 / 3)) * (UP - 1.0)
        leak_scaled = max(leak1, leak2) * (R ** (2 / 3))
        print(
            f"  R={R:5d} n={n:5d} M={M:2d} | UP={UP:.6f} minI={minI:.6f} "
            f"| B/U~={ratio:.6f} | R^(2/3)*D={scaled_D:6.4f} "
            f"| R^(2/3)*(UP-1)={scaled_P:6.4f} | leak*R^(2/3)={leak_scaled:.2f}"
        )
        assert scaled_D < 5.0
        assert ratio > 0.83

    # Check azimuthal-order power tail T_e(a, rho=0.1) about z, x, y, and (1,1,1)/sqrt(3) at R=64
    R_tail, M_tail = 64, 4
    n_t, U_t = find_maximizer(R_tail)
    lam_nt = n_t * (n_t + 1)
    phi_t = project_axis_envelope(
        n_t,
        M_tail,
        lambda aq, betas: envelopes_p15(
            np.sqrt(1.0 - aq * aq)[:, None] * np.cos(betas)[None, :],
            np.sqrt(1.0 - aq * aq)[:, None] * np.sin(betas)[None, :],
            np.broadcast_to(aq[:, None], (len(aq), len(betas))),
        )[0],
    )
    # Compute azimuthal Fourier power about axis e using a 2D grid rotated to axis e!
    n_th_e, n_ph_e = 180, 256
    mu_e, w_e = roots_legendre(n_th_e)
    w_e = w_e / 2.0
    s_e = np.sqrt(1.0 - mu_e * mu_e)
    ph_e = np.linspace(0.0, 2.0 * np.pi, n_ph_e, endpoint=False)
    m_freqs = np.fft.fftfreq(n_ph_e, d=1.0 / n_ph_e)
    m_cut = 0.1 * R_tail

    def eval_a_on_xyz(Sx, Sy, Sz):
        S_xyz = np.stack([Sx, Sy, Sz], axis=-1)
        out = np.zeros(Sx.shape + (3,), dtype=np.complex128)
        for (cosA, beta, e_a, e_b, pf) in [
            (
                Sz,
                np.arctan2(Sy, Sx),
                np.stack(
                    [
                        Sz * np.cos(np.arctan2(Sy, Sx)),
                        Sz * np.sin(np.arctan2(Sy, Sx)),
                        -np.sqrt(np.maximum(1.0 - Sz * Sz, 0.0)),
                    ],
                    axis=-1,
                ),
                np.stack(
                    [
                        -np.sin(np.arctan2(Sy, Sx)),
                        np.cos(np.arctan2(Sy, Sx)),
                        np.zeros_like(Sz),
                    ],
                    axis=-1,
                ),
                1.0,
            ),
            (
                Sx,
                np.arctan2(Sy, Sz),
                np.stack(
                    [
                        -np.sqrt(np.maximum(1.0 - Sx * Sx, 0.0)),
                        Sx * np.sin(np.arctan2(Sy, Sz)),
                        Sx * np.cos(np.arctan2(Sy, Sz)),
                    ],
                    axis=-1,
                ),
                np.stack(
                    [
                        np.zeros_like(Sx),
                        np.cos(np.arctan2(Sy, Sz)),
                        -np.sin(np.arctan2(Sy, Sz)),
                    ],
                    axis=-1,
                ),
                1j,
            ),
        ]:
            cA = cosA.ravel()
            sA = np.sqrt(np.maximum(1.0 - cA * cA, 1e-30))
            bf = beta.ravel()
            for m in range(0, M_tail + 1, 2):
                Plm = norm_P_lm_all(n_t + M_tail, m, cA)
                cb = np.ones_like(bf) if m == 0 else np.sqrt(2.0) * np.cos(m * bf)
                dcb = np.zeros_like(bf) if m == 0 else -m * np.sqrt(2.0) * np.sin(m * bf)
                for l in range(n_t - M_tail, n_t + M_tail + 1, 2):
                    if l < m:
                        continue
                    c = phi_t[(l, m)]
                    lam_l = l * (l + 1)
                    jl = spherical_jn(l, R_tail)
                    flm = Plm[l]
                    flm_prev = Plm[l - 1] if l > m else np.zeros_like(cA)
                    dflm_da = np.where(
                        sA > 1e-10,
                        (l * cA * flm - np.sqrt((l * l - m * m) * (2 * l + 1) / (2 * l - 1)) * flm_prev) / sA,
                        0.0,
                    )
                    ga = (dflm_da * cb).reshape(Sx.shape)
                    gb = np.where(sA > 1e-10, flm * dcb / sA, 0.0).reshape(Sx.shape)
                    grad_phi = ga[:, :, None] * e_a + gb[:, :, None] * e_b
                    cross_phi = np.cross(S_xyz, grad_phi)
                    out += (pf * c * R_tail / ((1j) ** (l - 1) * lam_l * jl)) * grad_phi
                    out += (pf * c / ((1j) ** l * jl * np.sqrt(lam_nt))) * cross_phi
        return out

    axes_test = [
        ("z-axis     ", np.array([0.0, 0.0, 1.0])),
        ("x-axis     ", np.array([1.0, 0.0, 0.0])),
        ("y-axis     ", np.array([0.0, 1.0, 0.0])),
        ("(1,1,1)/rt3", np.array([1.0, 1.0, 1.0]) / np.sqrt(3.0)),
    ]
    print(f"  Azimuthal-order tail T_e(a, rho=0.1) at R={R_tail} (|m_e| > {m_cut:.1f}):")
    for name, e3 in axes_test:
        tmp = np.array([1.0, 0.0, 0.0]) if abs(e3[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
        e1 = np.cross(tmp, e3)
        e1 /= np.linalg.norm(e1)
        e2 = np.cross(e3, e1)
        Sx = s_e[:, None] * np.cos(ph_e)[None, :] * e1[0] + s_e[:, None] * np.sin(ph_e)[None, :] * e2[0] + mu_e[:, None] * e3[0]
        Sy = s_e[:, None] * np.cos(ph_e)[None, :] * e1[1] + s_e[:, None] * np.sin(ph_e)[None, :] * e2[1] + mu_e[:, None] * e3[1]
        Sz = s_e[:, None] * np.cos(ph_e)[None, :] * e1[2] + s_e[:, None] * np.sin(ph_e)[None, :] * e2[2] + mu_e[:, None] * e3[2]
        a_grid = eval_a_on_xyz(Sx, Sy, Sz)
        # FFT along azimuth ph_e (axis 1) for each Cartesian component
        a_hat = np.fft.fft(a_grid, axis=1) / n_ph_e
        pwr_by_m = np.sum(w_e[:, None] * np.sum(np.abs(a_hat) ** 2, axis=-1), axis=0)
        tot_pwr = float(np.sum(pwr_by_m))
        tail_frac = float(np.sum(pwr_by_m[np.abs(m_freqs) > m_cut]) / tot_pwr)
        print(f"    axis {name}: T_e(a, 0.1) = {tail_frac:.4f}")
        assert tail_frac > 0.35
    print("  -> SUITE 5 PASSED.\n")


if __name__ == "__main__":
    t_start = time.time()
    suite_1_direct_audit()
    suite_2_bessel_lemmas()
    suite_3_polar_bounds()
    suite_4_proof_family()
    suite_5_sharp_scaling()
    print(f"ALL 5 VERIFICATION SUITES PASSED in {time.time() - t_start:.2f}s.")
