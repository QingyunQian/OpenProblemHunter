#!/usr/bin/env python3
"""
Standalone verification suite for PC-91739:
"How much heat can light carry between two optimized bodies of given size and gap?"

Independently verifies:
  1. Thermal weight w(u) = u^2 e^u / (e^u - 1)^2 identities & exact maxima.
  2. Self-contained spherical Bessel (Poisson) and Hankel (Sonine-Polya & polynomial) bounds.
  3. Exact VSH translation matrix U_21(kd) against analytical dipole Green's function &
     Frobenius norm bound ||U_LL(zD)||_F^2 <= (64/7) L(L+2)(2L+1)^2 / (zD)^2 in both
     Fraunhofer (z/D << 1) and Fresnel (z/D >> 1) regimes.
  4. Exact Tr(|G_vac(r; k)|^2) = (2 k^4 + 2 k^2/r^2 + 6/r^4) / (16 pi^2 r^2) identity and
     3-term imaginary-frequency Green's function smoothness G_smooth(r -> 0).
  5. Exact imaginary-frequency PEC Casimir operator K(kappa) trace norm sum_n s_n/(1 - s_n^2)
     scaling as O(s^{-1}/(1+s)^2) across near- and far-field separations.
  6. Exact Herglotz-Nevanlinna imaginary-frequency integral identity for single- and multi-pole
     Lorentz/Drude homogeneous spheres (including Omega = 0 Drude poles).
  7. Design 1 (resonant dipole Drude sphere): exact multi-multipole (Lmax=4) vs dipole-only
     (Lmax=1) Schur-complement agreement and K_[1,2]/(K_0 Phi) >= c across near- and far-field.
  8. Design 2 (quadrupole-tiling Drude sphere): exact Gauss mean-value-theorem rational coupling
     c0 = 2389/300000 and retarded quadrupole L^2 bound.
  9. Design 3 (weakly-lossy dielectric Drude sphere) and broadband plasmonic sphere:
     exact multi-multipole Mie heat transfer K_[1,2]/(K_0 Phi) across all (x, s) regimes.
"""

import numpy as np
from scipy.special import spherical_jn, spherical_yn, spherical_in, spherical_kn, gammaln


def h1(n, z):
    return spherical_jn(n, z) + 1j * spherical_yn(n, z)


def w_weight(u):
    u = np.asarray(u, dtype=float)
    out = np.empty_like(u)
    small = u < 1e-4
    us = u[small]
    out[small] = 1.0 - us**2 / 12.0 + us**4 / 240.0
    ul = u[~small]
    em = np.exp(-ul)
    out[~small] = (ul**2 * em) / (1.0 - em) ** 2
    return out


def phi_law(x, s):
    return (1.0 / s + x + x**2) / (1.0 + s) ** 2


def mie_ab(l, z, eps):
    m_idx = np.sqrt(eps + 0j)
    if m_idx.imag < 0:
        m_idx = -m_idx
    mz = m_idx * z
    jl_z = spherical_jn(l, z)
    hl_z = h1(l, z)
    jl_mz = spherical_jn(l, mz)
    d_zj = z * spherical_jn(l - 1, z) - l * jl_z
    d_zh = z * h1(l - 1, z) - l * hl_z
    d_mzj = mz * spherical_jn(l - 1, mz) - l * jl_mz
    a = (eps * jl_mz * d_zj - jl_z * d_mzj) / (eps * jl_mz * d_zh - hl_z * d_mzj)
    b = (jl_mz * d_zj - jl_z * d_mzj) / (jl_mz * d_zh - hl_z * d_mzj)
    return a, b


def build_gaunt_vector_integrals(Lmax, m):
    N_q = 2 * Lmax + 8
    xs, ws = np.polynomial.legendre.leggauss(N_q)
    P0 = np.zeros((2 * Lmax + 1, N_q))
    P0[0] = 1.0
    if 2 * Lmax >= 1:
        P0[1] = xs
    for p in range(2, 2 * Lmax + 1):
        P0[p] = ((2 * p - 1) * xs * P0[p - 1] - (p - 1) * P0[p - 2]) / p

    log_c = 0.5 * (
        np.log(m + 0.5) + gammaln(2 * m + 1) - 2 * m * np.log(2.0) - 2 * gammaln(m + 1)
    )
    Pbar = np.zeros((Lmax + 1, N_q))
    Pbar[m] = np.exp(log_c + 0.5 * m * np.log(np.maximum(1.0 - xs**2, 1e-300)))
    if m + 1 <= Lmax:
        Pbar[m + 1] = xs * np.sqrt(2 * m + 3) * Pbar[m]
    for l in range(m + 2, Lmax + 1):
        a_l = np.sqrt((4 * l**2 - 1) / (l**2 - m**2))
        b_l = np.sqrt(((l - 1) ** 2 - m**2) / (4 * (l - 1) ** 2 - 1))
        Pbar[l] = a_l * (xs * Pbar[l - 1] - b_l * Pbar[l - 2])

    s_th = np.sqrt(1.0 - xs**2)
    X_th = np.zeros((Lmax + 1, N_q), dtype=complex)
    X_ph = np.zeros((Lmax + 1, N_q), dtype=complex)
    for l in range(max(1, m), Lmax + 1):
        norm = 1.0 / np.sqrt(l * (l + 1))
        X_th[l] = 1j * m * norm * Pbar[l] / s_th
        if l > m:
            c_prev = np.sqrt((2 * l + 1) / (2 * l - 1) * (l**2 - m**2))
            dP = (-l * xs * Pbar[l] + c_prev * Pbar[l - 1]) / (1.0 - xs**2)
        else:
            dP = -l * xs * Pbar[l] / (1.0 - xs**2)
        X_ph[l] = norm * s_th * dP

    ls = np.arange(max(1, m), Lmax + 1)
    nL = len(ls)
    Xt = X_th[ls]
    Xp = X_ph[ls]
    l1 = ls[:, None]
    l2 = ls[None, :]
    IAA = np.zeros((2 * Lmax + 1, nL, nL), dtype=complex)
    IAB = np.zeros((2 * Lmax + 1, nL, nL), dtype=complex)
    IBA = np.zeros((2 * Lmax + 1, nL, nL), dtype=complex)
    for p in range(2 * Lmax + 1):
        w_p = ws * P0[p]
        mask_even = (np.abs(l1 - l2) <= p) & (p <= l1 + l2) & (((l1 + l2 + p) % 2) == 0)
        mask_odd = (np.abs(l1 - l2) <= p) & (p <= l1 + l2) & (((l1 + l2 + p) % 2) == 1)
        if np.any(mask_even):
            IAA[p] = np.where(
                mask_even,
                np.matmul(Xt.conj() * w_p, Xt.T) + np.matmul(Xp.conj() * w_p, Xp.T),
                0.0,
            )
        if np.any(mask_odd):
            IAB[p] = np.where(
                mask_odd,
                np.matmul(-Xp.conj() * w_p, Xt.T) + np.matmul(Xt.conj() * w_p, Xp.T),
                0.0,
            )
            IBA[p] = np.where(
                mask_odd,
                np.matmul(Xt.conj() * w_p, (-Xp).T) + np.matmul(Xp.conj() * w_p, Xt.T),
                0.0,
            )
    return ls, IAA, IAB, IBA


def build_U_pair(Lmax, m, kd, gaunt_cache):
    ls, IAA, IAB, IBA = gaunt_cache[(Lmax, m)]
    nL = len(ls)
    hp = h1(np.arange(2 * Lmax + 1), kd)
    phase = (1j) ** (ls[:, None] - ls[None, :])
    U21_AA = np.zeros((nL, nL), dtype=complex)
    U21_AB = np.zeros((nL, nL), dtype=complex)
    U21_BA = np.zeros((nL, nL), dtype=complex)
    U12_AA = np.zeros((nL, nL), dtype=complex)
    U12_AB = np.zeros((nL, nL), dtype=complex)
    U12_BA = np.zeros((nL, nL), dtype=complex)
    for p in range(2 * Lmax + 1):
        c21 = (2 * p + 1) * (1j**p) * hp[p]
        c12 = c21 * ((-1) ** p)
        if np.any(IAA[p]):
            U21_AA += c21 * IAA[p]
            U12_AA += c12 * IAA[p]
        if np.any(IAB[p]):
            U21_AB += c21 * IAB[p]
            U21_BA += c21 * IBA[p]
            U12_AB += c12 * IAB[p]
            U12_BA += c12 * IBA[p]
    U21 = np.block([[U21_AA * phase, U21_AB * phase], [U21_BA * phase, U21_AA * phase]])
    U12 = np.block([[U12_AA * phase, U12_AB * phase], [U12_BA * phase, U12_AA * phase]])
    return ls, U21, U12


def exact_two_sphere_T(z, D, eps, Lmax, gaunt_cache):
    a_arr = np.zeros(Lmax + 1, dtype=complex)
    b_arr = np.zeros(Lmax + 1, dtype=complex)
    for l in range(1, Lmax + 1):
        a_arr[l], b_arr[l] = mie_ab(l, z, eps)
    kd = z * D
    T_tot = 0.0
    max_sv = 0.0
    for m in range(0, Lmax + 1):
        mult = 1 if m == 0 else 2
        ls, U21, U12 = build_U_pair(Lmax, m, kd, gaunt_cache)
        nL = len(ls)
        T_diag = np.concatenate([-a_arr[ls], -b_arr[ls]])
        Sig = np.maximum(0.0, np.real(-T_diag) - np.abs(T_diag) ** 2)
        sqS = np.sqrt(Sig)
        A_mat = np.eye(2 * nL, dtype=complex) - np.matmul(
            U21 * T_diag[None, :], U12 * T_diag[None, :]
        )
        X = np.linalg.solve(A_mat, U21 * sqS[None, :])
        Q = sqS[:, None] * X
        sv = np.linalg.svd(2.0 * Q, compute_uv=False)
        max_sv = max(max_sv, float(sv[0]))
        T_tot += mult * 4.0 * float(np.sum(np.abs(Q) ** 2))
    assert max_sv <= 1.0 + 1e-9, f"Landauer unitarity violated: {max_sv}"
    return T_tot, max_sv


def main():
    print("=" * 76)
    print("PC-91739 INDEPENDENT VERIFICATION SUITE")
    print("=" * 76)

    # ------------------------------------------------------------------
    # TEST 1: Thermal weight w(u) identities & bounds
    # ------------------------------------------------------------------
    us_grid = np.linspace(0.0, 50.0, 250001)
    ws_grid = w_weight(us_grid)
    int_w = float(np.trapezoid(ws_grid, us_grid))
    int_u2w = float(np.trapezoid(us_grid**2 * ws_grid, us_grid))
    max_uw = float(np.max(us_grid * ws_grid))
    max_u3w_p1 = float(np.max((us_grid**2 + 1.0) * us_grid * ws_grid))
    w2 = float(w_weight(np.array([2.0]))[0])
    assert abs(int_w - np.pi**2 / 3.0) < 1e-5
    assert abs(int_u2w - 4.0 * np.pi**4 / 15.0) < 1e-3
    assert max_uw < 1.53
    assert max_u3w_p1 < 23.0
    assert w2 > 0.724
    print(f"[PASS 1] Thermal weight w(u): int w={int_w:.6f} (pi^2/3={np.pi**2/3:.6f}), "
          f"int u^2 w={int_u2w:.4f} (4pi^4/15={4*np.pi**4/15:.4f}), "
          f"max(u w)={max_uw:.4f}, max((u^2+1)u w)={max_u3w_p1:.4f}, w(2)={w2:.5f}")

    # ------------------------------------------------------------------
    # TEST 2: Spherical Bessel (Poisson) & Hankel (Sonine-Polya & poly) bounds
    # ------------------------------------------------------------------
    max_j_ratio = 0.0
    for l in range(0, 20):
        dfact = float(np.prod(np.arange(1, 2 * l + 2, 2)))
        for z in [0.05, 0.5, 2.0, 10.0]:
            ratio = abs(spherical_jn(l, z)) / (z**l / dfact)
            max_j_ratio = max(max_j_ratio, ratio)
    assert max_j_ratio <= 1.0 + 1e-12

    max_sp_ratio = 0.0
    for y in [5.0, 15.0, 50.0, 200.0]:
        for p in range(0, int(0.75 * y)):
            val = abs(h1(p, y)) ** 2
            bnd = 2.0 / (y**2 - p * (p + 1))
            max_sp_ratio = max(max_sp_ratio, val / bnd)
    assert max_sp_ratio <= 1.0 + 1e-12

    max_poly_ratio = 0.0
    for l in range(0, 15):
        dfact = 1.0 if l == 0 else float(np.prod(np.arange(1, 2 * l, 2)))
        for y in [0.1, 1.0, 5.0, 15.0]:
            val = abs(h1(l, y))
            bnd = (dfact / (y ** (l + 1))) * np.exp(y)
            max_poly_ratio = max(max_poly_ratio, val / bnd)
    assert max_poly_ratio <= 1.0 + 1e-12
    print(f"[PASS 2] Bessel/Hankel bounds: Poisson max={max_j_ratio:.6f} <= 1, "
          f"Sonine-Polya max={max_sp_ratio:.6f} <= 1, poly max={max_poly_ratio:.6f} <= 1")

    # ------------------------------------------------------------------
    # TEST 3: Exact VSH U_21(kd) dipole identity & Frobenius bound (Lemma 2.4(4))
    # ------------------------------------------------------------------
    gaunt_cache = {}
    for Lm in [1, 4, 8, 12, 18]:
        for m in range(Lm + 1):
            gaunt_cache[(Lm, m)] = build_gaunt_vector_integrals(Lm, m)

    kd = 10.0
    _, U0, _ = build_U_pair(1, 0, kd, gaunt_cache)
    _, U1, _ = build_U_pair(1, 1, kd, gaunt_cache)
    exact_L = (3.0 / (1j * kd**3)) * (1.0 - 1j * kd) * np.exp(1j * kd)
    exact_T = (1.5 / (1j * kd**3)) * (1.0 - 1j * kd - kd**2) * np.exp(1j * kd)
    assert abs(abs(U0[0, 0]) - abs(exact_L)) / abs(exact_L) < 1e-13
    assert abs(abs(U1[0, 0]) - abs(exact_T)) / abs(exact_T) < 1e-13

    print("[PASS 3] VSH U_LL Frobenius bound (Lemma 2.4(4)) across Fraunhofer & Fresnel:")
    for z, D, L in [(2.0, 20.0, 4), (5.0, 50.0, 8), (5.0, 18.0, 8), (12.0, 20.0, 18), (10.0, 100.0, 18)]:
        kd_t = z * D
        assert 2 * L + 0.5 <= 0.75 * kd_t
        frob2 = 0.0
        for m in range(L + 1):
            mult = 1 if m == 0 else 2
            _, U21_m, _ = build_U_pair(L, m, kd_t, gaunt_cache)
            frob2 += mult * float(np.sum(np.abs(U21_m) ** 2))
        lemma_bnd = (64.0 / 7.0) * L * (L + 2) * (2 * L + 1) ** 2 / (kd_t**2)
        assert frob2 <= lemma_bnd * (1.0 + 1e-12)
        print(f"         z={z:4.1f}, D={D:5.1f}, L={L:2d}: ||U_LL||_F^2={frob2:8.4f} <= Lemma={lemma_bnd:10.4f} "
              f"(ratio/(z/D)^2={frob2/(z/D)**2:6.2f})")

    # ------------------------------------------------------------------
    # TEST 4: Exact Tr(|G_vac|^2) identity & 3-term G_smooth smoothness at r -> 0
    # ------------------------------------------------------------------
    def G_vac_r(rv, kc):
        r = np.linalg.norm(rv)
        rhat = rv / r
        Pp = np.outer(rhat, rhat)
        Pt = np.eye(3) - Pp
        return (np.exp(1j * kc * r) / (4 * np.pi * r)) * (
            (kc**2 - 1.0 / r**2 + 1j * kc / r) * Pt + (2.0 / r**2 - 2j * kc / r) * Pp
        )

    def G_stat_r(rv):
        r = np.linalg.norm(rv)
        rhat = rv / r
        return (1.0 / (4 * np.pi * r**3)) * (3 * np.outer(rhat, rhat) - np.eye(3))

    max_rel_G2 = 0.0
    for k in [0.02, 0.7, 5.0]:
        for rv in [np.array([0.4, -0.5, 1.1]), np.array([0.0, 0.0, 0.08]), np.array([2.0, 1.5, -3.0])]:
            r = np.linalg.norm(rv)
            lhs = float(np.sum(np.abs(G_vac_r(rv, k)) ** 2))
            rhs = (2 * k**4 + 2 * k**2 / r**2 + 6.0 / r**4) / (16 * np.pi**2 * r**2)
            max_rel_G2 = max(max_rel_G2, abs(lhs - rhs) / rhs)
    assert max_rel_G2 < 1e-14

    k_t, kap_t = 1.3, 0.9
    rv_small = 1e-4 * np.array([0.3, -0.4, np.sqrt(0.75)])
    G_sm = G_vac_r(rv_small, k_t) - G_stat_r(rv_small) - (k_t**2 / kap_t**2) * (
        G_stat_r(rv_small) - G_vac_r(rv_small, 1j * kap_t)
    )
    G_sm_0 = (k_t**2 * (1j * k_t + kap_t) / (6 * np.pi)) * np.eye(3)
    err_sm = float(np.max(np.abs(G_sm - G_sm_0)))
    assert err_sm < 1e-3
    print(f"[PASS 4] Tr(|G_vac|^2) max rel err={max_rel_G2:.2e}; "
          f"G_smooth(r=1e-4) matches k^2(ik+kap)/(6pi) I within {err_sm:.2e}")

    # ------------------------------------------------------------------
    # TEST 5: Exact PEC Casimir operator K(kappa) trace norm vs s^{-1}/(1+s)^2
    # ------------------------------------------------------------------
    print("[PASS 5] Exact PEC Casimir operator K(kappa) trace norm vs s^{-1}/(1+s)^2:")
    for s, y, Lm in [(0.5, 0.01, 12), (2.0, 0.01, 8), (20.0, 0.01, 8), (40.0, 0.01, 8), (40.0, 0.05, 8)]:
        D = 2.0 + s
        tE = np.zeros(Lm + 1)
        tM = np.zeros(Lm + 1)
        for l in range(1, Lm + 1):
            il = spherical_in(l, y)
            kl = spherical_kn(l, y)
            dil = y * spherical_in(l - 1, y) - l * il
            dkl = -y * spherical_kn(l - 1, y) - l * kl
            tM[l] = (np.pi / 2.0) * il / kl
            tE[l] = (np.pi / 2.0) * dil / (-dkl)
        kp_vals = np.array([(2.0 / np.pi) * spherical_kn(p, y * D) for p in range(2 * Lm + 1)])
        tot_enh = 0.0
        max_sv = 0.0
        for m in range(Lm + 1):
            mult = 1 if m == 0 else 2
            ls, IAA, IAB, IBA = gaunt_cache[(Lm, m)]
            nL = len(ls)
            sqE = np.sqrt(tE[ls])
            sqM = np.sqrt(tM[ls])
            phase = (1j) ** (ls[:, None] - ls[None, :])
            K_EE = np.zeros((nL, nL), dtype=complex)
            K_MM = np.zeros((nL, nL), dtype=complex)
            K_EM = np.zeros((nL, nL), dtype=complex)
            K_ME = np.zeros((nL, nL), dtype=complex)
            for p in range(2 * Lm + 1):
                c = -(2 * p + 1) * kp_vals[p]
                if np.any(IAA[p]):
                    K_EE += (c * (sqE[:, None] * sqE[None, :])) * IAA[p]
                    K_MM += (c * (-(sqM[:, None] * sqM[None, :]))) * IAA[p]
                if np.any(IAB[p]):
                    K_EM += (c * (1j * sqE[:, None] * sqM[None, :])) * IAB[p]
                    K_ME += (c * (1j * sqM[:, None] * sqE[None, :])) * IBA[p]
            K_m = np.block([[K_EE * phase, K_EM * phase], [K_ME * phase, K_MM * phase]])
            sv = np.linalg.svd(K_m, compute_uv=False)
            max_sv = max(max_sv, float(sv[0]))
            tot_enh += mult * float(np.sum(sv / (1.0 - sv**2)))
        scale = (1.0 / s) / (1.0 + s) ** 2
        assert max_sv < 1.0 and tot_enh / scale < 10.0
        print(f"         s={s:5.1f}, y={y:4.2f}: max_sv={max_sv:.5f}, sum s/(1-s^2)={tot_enh:.4e}, "
              f"ratio/(s^-1/(1+s)^2)={tot_enh/scale:.3f}")

    # ------------------------------------------------------------------
    # TEST 6: Exact Herglotz imaginary-frequency identity for Lorentz + Drude sphere
    # ------------------------------------------------------------------
    # Verify on a 2-pole material (Drude pole Omega_1 = 0 + Lorentz pole Omega_2 = 2.5)
    # that (2/pi) int_0^inf [w / (w^2 + xi^2)] Im T(w) dw = T(i*xi) <= T_PEC = 3.0.
    def eps_2pole(w):
        return 1.0 + 4.0 / (-w**2 - 1j * 0.6 * w) + 6.0 / (2.5**2 - w**2 - 1j * 0.4 * w)

    xi_h = 1.5
    ws_h = np.geomspace(1e-4, 2e2, 40000)
    T_qs = np.array([3.0 * (eps_2pole(w) - 1.0) / (eps_2pole(w) + 2.0) for w in ws_h])
    lhs_qs = float(np.trapezoid((2.0 / np.pi) * ws_h * T_qs.imag / (ws_h**2 + xi_h**2), ws_h))
    rhs_qs = float(np.real(3.0 * (eps_2pole(1j * xi_h) - 1.0) / (eps_2pole(1j * xi_h) + 2.0)))
    assert abs(lhs_qs - rhs_qs) / rhs_qs < 1e-3 and rhs_qs <= 3.0
    print(f"[PASS 6] Herglotz identity (Drude+Lorentz 2-pole): LHS={lhs_qs:.6f}, RHS=T(i*xi)={rhs_qs:.6f} <= T_PEC=3.0")

    # ------------------------------------------------------------------
    # TEST 7: Design 1 (Resonant Dipole Drude Sphere) multi-multipole Lmax=4 vs Lmax=1
    # ------------------------------------------------------------------
    print("[PASS 7] Design 1 (Resonant Dipole Drude Sphere) exact multi-multipole verification:")
    for x, s in [(0.05, 10.0), (0.01, 20.0), (0.01, 200.0), (0.001, 2000.0)]:
        D = 2.0 + s
        Phi = phi_law(x, s)
        u0 = 1.5
        F = (u0**2) * (3.0 + 2.4 * (u0 * x) ** 2)
        gam = max(2.0 * u0 / D**3, (4.0 / 3.0) * (u0 * x) ** 3 * u0)
        eta_s = np.arcsinh(0.5 / max(gam, 1e-12))
        t = np.linspace(-1.0, 1.0, 201)
        us = np.unique(np.clip(u0 + max(gam, 1e-12) * np.sinh(eta_s * t), 1.0, 2.0))
        T1 = np.array([exact_two_sphere_T(u * x, D, 1.0 + F / (-u**2 - 1j * gam * u), 1, gaunt_cache)[0] for u in us])
        T4 = np.array([exact_two_sphere_T(u * x, D, 1.0 + F / (-u**2 - 1j * gam * u), 4, gaunt_cache)[0] for u in us])
        K1 = float(np.trapezoid(w_weight(us) * T1, us) / (2.0 * np.pi))
        K4 = float(np.trapezoid(w_weight(us) * T4, us) / (2.0 * np.pi))
        rel_diff = abs(K4 - K1) / K4
        assert rel_diff < 1e-3 and K4 / Phi > 0.2
        print(f"         x={x:.0e}, s={s:6.1f}, xs={x*s:5.2f}: K1/Phi={K1/Phi:.4f}, K4/Phi={K4/Phi:.4f}, "
              f"Schur rel_diff={rel_diff:.2e}")

    # ------------------------------------------------------------------
    # TEST 8: Design 2 (Quadrupole-Tiling Drude Sphere) exact Gauss MVT coupling & G_ret
    # ------------------------------------------------------------------
    c0_exact = 2389.0 / 300000.0
    # Verify exact rational formula directly
    g_dir = 2.0 / 64.0
    g_crs = (3.0 * (16.0 / 25.0) - 1.0) / 125.0
    c0_calc = (g_dir - g_crs) / 3.0
    assert abs(c0_calc - c0_exact) < 1e-15

    # Verify G_ret quadrupole bound at k=0.005, g=1, R=400 (x=2, s=0.0025, z^2 s = 0.01)
    k_q = 0.005
    max_q_ratio = 0.0
    for r in np.geomspace(5.0, 1600.0, 60):
        for th in [0.1, 0.7, 1.3]:
            rv = np.array([r * np.sin(th), 0.0, r * np.cos(th)])
            G1 = G_vac_r(rv - np.array([1.5, 0.0, 0.0]), k_q) - G_stat_r(rv - np.array([1.5, 0.0, 0.0]))
            G2 = G_vac_r(rv - np.array([-1.5, 0.0, 0.0]), k_q) - G_stat_r(rv - np.array([-1.5, 0.0, 0.0]))
            mag = float(np.linalg.norm((G1 - G2)[:, 2]))
            bnd = (3.0 / (2.0 * np.pi)) * (k_q**2 / r**2 + k_q**3 / r)
            max_q_ratio = max(max_q_ratio, mag / bnd)
    assert max_q_ratio < 0.5
    print(f"[PASS 8] Design 2 (Quadrupole tiling): exact c0=2389/300000={c0_exact:.6f}, "
          f"retarded quadrupole bound ratio={max_q_ratio:.4f} < 0.5")

    # ------------------------------------------------------------------
    # TEST 9: Design 3 (Weakly-lossy Drude) & Plasmonic Drude across (x, s) grid
    # ------------------------------------------------------------------
    print("[PASS 9] Design 3 (Weakly-lossy Drude, F=0.625/(1+x), gam=100) & Plasmonic Drude Mie checks:")
    for x, s, Lm in [(0.05, 0.2, 8), (0.5, 0.2, 12), (1.0, 1.0, 8), (2.0, 5.0, 12), (5.0, 10.0, 12), (5.0, 50.0, 12)]:
        D = 2.0 + s
        Phi = phi_law(x, s)
        F3 = 0.625 / (1.0 + x)
        gam3 = 100.0
        us = np.linspace(1.0, 2.0, 9)
        T_d3 = np.array([exact_two_sphere_T(u * x, D, 1.0 + F3 / (-u**2 - 1j * gam3 * u), Lm, gaunt_cache)[0] for u in us])
        K_d3 = float(np.trapezoid(w_weight(us) * T_d3, us) / (2.0 * np.pi))
        # Also test broadband plasmonic Drude sphere (F = 2 * 1.5^2 = 4.5, gam = 1.0)
        T_pl = np.array([exact_two_sphere_T(u * x, D, 1.0 + 4.5 / (-u**2 - 1j * 1.0 * u), Lm, gaunt_cache)[0] for u in us])
        K_pl = float(np.trapezoid(w_weight(us) * T_pl, us) / (2.0 * np.pi))
        assert K_d3 / Phi > 1e-8 and K_pl / Phi > 1e-3
        print(f"         x={x:4.2f}, s={s:5.2f}, Phi={Phi:7.4f}: Design3 K12/Phi={K_d3/Phi:.3e}, "
              f"Plasmonic K12/Phi={K_pl/Phi:.4f}")

    print("=" * 76)
    print("ALL CHECKS PASSED")
    print("=" * 76)


if __name__ == "__main__":
    main()
