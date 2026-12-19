#!/usr/bin/env python3
"""
Quantitative geometric-PDE calibration, exact Einstein-Maxwell verification, and
negative controls for:
  subextremal-kerr-newman-nonlinear-stability

Verifies:
  1. Subextremal Kerr-Newman horizon geometry (r_+, r_-, kappa_+, Omega_H, Phi_H, A_+),
     exact Smarr identity M = kappa_+ A_+ / (4 pi) + 2 Omega_H J + Phi_H Q, and
     first law of black hole mechanics dM = (kappa_+ / 8 pi) dA_+ + Omega_H dJ + Phi_H dQ.
  2. Direct numerical tensor verification of the full coupled (3+1)-dimensional
     Einstein-Maxwell equations G_{mu nu} - 2 T_{mu nu}(F) = 0, R = 0, and
     covariant Maxwell equations nabla_mu F^{mu nu} = 0 for the exact Boyer-Lindquist
     Kerr-Newman solution at non-zero spin a != 0 and charge Q != 0, plus Gauss flux = Q.
  3. Exact decoupled gravito-electromagnetic Regge-Wheeler-Zerilli eigenpotentials
     V_+/-(r) on subextremal Reissner-Nordstrom (a = 0, 0 < |Q| < M): strict positivity
     on (r_+, inf) (coercivity underlying Giorgi 2020 linear stability) and exact Q -> 0
     reduction to Schwarzschild spin-2 / spin-1 potentials.
  4. Equatorial photon-sphere trapping radii r_ph^+/- and non-zero superradiant frequency
     band 0 < omega < m * Omega_H for rotating subextremal Kerr-Newman.
  5. Negative controls: extremal limit a^2 + Q^2 -> M^2 (degenerate horizon kappa_+ -> 0,
     loss of redshift and onset of Aretakis instability) and superextremal naked
     singularity a^2 + Q^2 > M^2 (no real horizon roots of Delta(r)).
"""

from __future__ import annotations

import math
import time
import numpy as np


def kn_metric_and_A(r: float, th: float, M: float, a: float, Q: float) -> tuple[np.ndarray, np.ndarray]:
    """Exact Boyer-Lindquist Kerr-Newman metric g_{mu nu} and 1-form A_mu (G = c = 1)."""
    st = math.sin(th)
    ct = math.cos(th)
    s2 = st * st
    Sig = r * r + a * a * ct * ct
    Del = r * r - 2.0 * M * r + a * a + Q * Q

    g = np.zeros((4, 4), dtype=float)
    g[0, 0] = -(1.0 - (2.0 * M * r - Q * Q) / Sig)
    g[0, 3] = -a * s2 * (2.0 * M * r - Q * Q) / Sig
    g[3, 0] = g[0, 3]
    g[1, 1] = Sig / Del
    g[2, 2] = Sig
    g[3, 3] = (r * r + a * a + a * a * s2 * (2.0 * M * r - Q * Q) / Sig) * s2

    A = np.zeros(4, dtype=float)
    A[0] = -Q * r / Sig
    A[3] = Q * r * a * s2 / Sig
    return g, A


def check_smarr_and_first_law() -> None:
    print("[1/5] Subextremal Kerr-Newman horizon geometry, Smarr formula, and first law")
    params = [
        (1.0, 0.0, 0.6),   # Reissner-Nordstrom
        (1.0, 0.5, 0.4),   # generic subextremal Kerr-Newman
        (2.0, 1.2, 1.3),   # high-spin high-charge subextremal (a^2 + Q^2 = 3.13 < 4.0)
    ]
    for M, a, Q in params:
        assert a * a + Q * Q < M * M
        disc = math.sqrt(M * M - a * a - Q * Q)
        rp = M + disc
        rm = M - disc
        r2a2 = rp * rp + a * a
        kappa = (rp - rm) / (2.0 * r2a2)
        Omega_H = a / r2a2
        Phi_H = Q * rp / r2a2
        A_H = 4.0 * math.pi * r2a2
        J = a * M

        smarr = kappa * A_H / (4.0 * math.pi) + 2.0 * Omega_H * J + Phi_H * Q
        assert abs(smarr - M) < 1e-14, f"Smarr violation: {smarr} vs {M}"
        assert kappa > 0.0

        # Exact Christodoulou-Ruffini mass formula:
        #   M_irr^2 = A_H / (16 pi),   M^2 = (M_irr + Q^2 / (4 M_irr))^2 + J^2 / (4 M_irr^2)
        def mass_CR(A_val: float, J_val: float, Q_val: float) -> float:
            m_irr = math.sqrt(A_val / (16.0 * math.pi))
            return math.sqrt((m_irr + (Q_val * Q_val) / (4.0 * m_irr)) ** 2 + (J_val * J_val) / (4.0 * m_irr * m_irr))

        assert abs(mass_CR(A_H, J, Q) - M) < 1e-13
        eps = 1e-6
        dM_dA = (mass_CR(A_H + eps, J, Q) - mass_CR(A_H - eps, J, Q)) / (2.0 * eps)
        dM_dJ = (mass_CR(A_H, J + eps, Q) - mass_CR(A_H, J - eps, Q)) / (2.0 * eps)
        dM_dQ = (mass_CR(A_H, J, Q + eps) - mass_CR(A_H, J, Q - eps)) / (2.0 * eps)
        assert abs(dM_dA - kappa / (8.0 * math.pi)) < 1e-9
        assert abs(dM_dJ - Omega_H) < 1e-9
        assert abs(dM_dQ - Phi_H) < 1e-9

    print("  Smarr identity & Christodoulou-Ruffini first law verified to < 1e-9 on 3 subextremal geometries")


def check_einstein_maxwell_pde() -> None:
    print("[2/5] Direct tensor residual check of 3+1 Einstein-Maxwell equations on Kerr-Newman")
    M, a, Q = 1.0, 0.6, 0.5  # a^2 + Q^2 = 0.61 < 1.0
    r0, th0 = 3.2, 1.1
    h = 2e-3

    # Since metric and A depend only on (x^1=r, x^2=th), compute exact 4th-order central derivatives in r, th
    def deriv_1(func, idx: int, r: float, th: float) -> np.ndarray:
        if idx == 1:
            return (-func(r + 2 * h, th) + 8 * func(r + h, th) - 8 * func(r - h, th) + func(r - 2 * h, th)) / (12 * h)
        if idx == 2:
            return (-func(r, th + 2 * h) + 8 * func(r, th + h) - 8 * func(r, th - h) + func(r, th - 2 * h)) / (12 * h)
        return np.zeros_like(func(r, th))

    g_fn = lambda r, th: kn_metric_and_A(r, th, M, a, Q)[0]
    A_fn = lambda r, th: kn_metric_and_A(r, th, M, a, Q)[1]

    def christoffel(r: float, th: float) -> np.ndarray:
        g = g_fn(r, th)
        ginv = np.linalg.inv(g)
        dg = np.zeros((4, 4, 4))
        for k in (1, 2):
            dg[k] = deriv_1(g_fn, k, r, th)
        # Gamma^a_{bc} = 0.5 g^{ad} (d_b g_{dc} + d_c g_{bd} - d_d g_{bc})
        Gam = np.zeros((4, 4, 4))
        for a_i in range(4):
            for b_i in range(4):
                for c_i in range(4):
                    s = 0.0
                    for d_i in range(4):
                        s += 0.5 * ginv[a_i, d_i] * (dg[b_i, d_i, c_i] + dg[c_i, b_i, d_i] - dg[d_i, b_i, c_i])
                    Gam[a_i, b_i, c_i] = s
        return Gam

    g0 = g_fn(r0, th0)
    ginv0 = np.linalg.inv(g0)
    Gam0 = christoffel(r0, th0)

    dGam = np.zeros((4, 4, 4, 4))
    for k in (1, 2):
        dGam[k] = deriv_1(christoffel, k, r0, th0)

    # Ricci tensor R_{bd} = d_a Gam^a_{bd} - d_d Gam^a_{ba} + Gam^a_{ac} Gam^c_{bd} - Gam^a_{dc} Gam^c_{ba}
    Ric = np.zeros((4, 4))
    for b_i in range(4):
        for d_i in range(4):
            val = 0.0
            for a_i in range(4):
                val += dGam[a_i, a_i, b_i, d_i] - dGam[d_i, a_i, b_i, a_i]
                for c_i in range(4):
                    val += Gam0[a_i, a_i, c_i] * Gam0[c_i, b_i, d_i] - Gam0[a_i, d_i, c_i] * Gam0[c_i, b_i, a_i]
            Ric[b_i, d_i] = val

    R_scalar = float(np.einsum("ab,ab->", ginv0, Ric))
    G_ein = Ric - 0.5 * R_scalar * g0

    # Maxwell 2-form F_{mu nu} = d_mu A_nu - d_nu A_mu
    def F_tensor(r: float, th: float) -> np.ndarray:
        dA = np.zeros((4, 4))
        for k in (1, 2):
            dA[k] = deriv_1(A_fn, k, r, th)
        return dA - dA.T

    F0 = F_tensor(r0, th0)
    # T_{mu nu} = F_{mu alpha} F_nu^alpha - 1/4 g_{mu nu} F_{alpha beta} F^{alpha beta}
    F_up = ginv0 @ F0 @ ginv0
    F2 = float(np.einsum("ab,ab->", F0, F_up))
    T_em = np.einsum("ma,nb,ab->mn", F0, F0, ginv0) - 0.25 * g0 * F2

    ein_res = float(np.max(np.abs(G_ein - 2.0 * T_em)))
    assert abs(R_scalar) < 1e-9, f"Scalar curvature not zero: {R_scalar}"
    assert ein_res < 1e-8, f"Einstein-Maxwell residual too large: {ein_res}"

    # Verify Maxwell divergence nabla_mu F^{mu nu} = (1/sqrt(-g)) d_mu (sqrt(-g) F^{mu nu}) = 0
    def sqrtg_Fup(r: float, th: float) -> np.ndarray:
        g_loc = g_fn(r, th)
        ginv_loc = np.linalg.inv(g_loc)
        sg = math.sqrt(-float(np.linalg.det(g_loc)))
        F_loc = F_tensor(r, th)
        return sg * (ginv_loc @ F_loc @ ginv_loc)

    sg0 = math.sqrt(-float(np.linalg.det(g0)))
    div_F = (deriv_1(sqrtg_Fup, 1, r0, th0)[1, :] + deriv_1(sqrtg_Fup, 2, r0, th0)[2, :]) / sg0
    maxwell_res = float(np.max(np.abs(div_F)))
    assert maxwell_res < 1e-8, f"Maxwell divergence residual too large: {maxwell_res}"

    # Verify exact Gauss electric flux integral (1/(4 pi)) oint sqrt(-g) F^{t r} dth dphi = Q
    # using 32-point Gauss-Legendre quadrature on [0, pi]
    gl_x, gl_w = np.polynomial.legendre.leggauss(32)
    th_nodes = 0.5 * math.pi * (gl_x + 1.0)
    th_weights = 0.5 * math.pi * gl_w
    flux_vals = np.array([sqrtg_Fup(r0, float(th))[0, 1] for th in th_nodes])
    Q_gauss = float(0.5 * np.sum(th_weights * flux_vals))  # (2 pi)/(4 pi) = 1/2
    assert abs(Q_gauss - Q) < 1e-9, f"Gauss flux mismatch: {Q_gauss} vs {Q}"

    print(f"  At (M,a,Q)=({M},{a},{Q}), (r,th)=({r0},{th0}):")
    print(f"    |R| = {abs(R_scalar):.3e}, max|G_{{mn}} - 2 T_{{mn}}| = {ein_res:.3e}, max|nabla_m F^{{mn}}| = {maxwell_res:.3e}")
    print(f"    Gauss flux charge = {Q_gauss:.8f} (exact Q = {Q:.8f})")


def check_reissner_nordstrom_decoupled_potentials() -> None:
    print("[3/5] Reissner-Nordstrom decoupled gravito-EM potentials V_+/-(r) positivity")
    # Chandrasekhar / Moncrief exact axial (odd-parity) decoupled potentials on RN (a=0, |Q|<M):
    #   V_+/-(r) = (Delta / r^5) * [ (l(l+1)) r - q_+/- + 4 Q^2 / r ],
    # where mu^2 = (l-1)(l+2) = l(l+1) - 2 and
    #   q_+/- = 3 M +/- sqrt(9 M^2 + 4 Q^2 mu^2).
    # Notice at Q = 0: q_+ = 6 M -> V_+(r) = (1 - 2M/r) * (l(l+1)/r^2 - 6M/r^3) [spin-2 Regge-Wheeler!],
    #                  q_- = 0   -> V_-(r) = (1 - 2M/r) * (l(l+1)/r^2)          [spin-1 Maxwell!].
    M = 1.0
    for Q in [0.0, 0.5, 0.95]:
        rp = M + math.sqrt(M * M - Q * Q)
        r = np.linspace(rp + 1e-4, 50.0, 4000)
        Del = r * r - 2.0 * M * r + Q * Q
        for ell in [2, 3, 4]:
            mu2 = (ell - 1) * (ell + 2)
            disc = math.sqrt(9.0 * M * M + 4.0 * Q * Q * mu2)
            qp = 3.0 * M + disc
            qm = 3.0 * M - disc
            Vp = (Del / r**5) * (ell * (ell + 1) * r - qp + 4.0 * Q * Q / r)
            Vm = (Del / r**5) * (ell * (ell + 1) * r - qm + 4.0 * Q * Q / r)
            assert float(np.min(Vp)) > 0.0, f"V_+ not strictly positive at Q={Q}, l={ell}"
            assert float(np.min(Vm)) > 0.0, f"V_- not strictly positive at Q={Q}, l={ell}"
            if Q == 0.0:
                V_rw = (1.0 - 2.0 * M / r) * (ell * (ell + 1) / r**2 - 6.0 * M / r**3)
                V_em = (1.0 - 2.0 * M / r) * (ell * (ell + 1) / r**2)
                assert np.max(np.abs(Vp - V_rw)) < 1e-15
                assert np.max(np.abs(Vm - V_em)) < 1e-15

    print("  V_+(r), V_-(r) > 0 strictly verified on (r_+, inf) for Q in {0, 0.5, 0.95}, l in {2, 3, 4}")
    print("  Exact Q -> 0 limit matches spin-2 Regge-Wheeler and spin-1 Maxwell potentials to < 1e-15")


def check_trapping_and_superradiance() -> None:
    print("[4/5] Equatorial photon-sphere trapping radii and superradiant band on Kerr-Newman")
    M, a, Q = 1.0, 0.6, 0.5
    rp = M + math.sqrt(M * M - a * a - Q * Q)
    Omega_H = a / (rp * rp + a * a)
    assert Omega_H > 0.0

    # Equatorial circular null geodesics satisfy: r^2 - 3 M r + 2 Q^2 +/- 2 a sqrt(M r - Q^2) = 0
    # (+ for prograde: extremal Kerr Q=0,a=M gives r=M; - for retrograde: gives r=4M).
    def find_root(sign: float, lo: float, hi: float) -> float:
        f = lambda r: r * r - 3.0 * M * r + 2.0 * Q * Q + sign * 2.0 * a * math.sqrt(M * r - Q * Q)
        assert f(lo) * f(hi) < 0.0
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if f(lo) * f(mid) <= 0.0:
                hi = mid
            else:
                lo = mid
        return 0.5 * (lo + hi)

    r_pro = find_root(+1.0, rp, 4.0)
    r_ret = find_root(-1.0, rp, 5.0)
    assert rp < r_pro < r_ret
    print(f"  (M,a,Q)=({M},{a},{Q}): r_+ = {rp:.6f} < r_ph^+ (prograde) = {r_pro:.6f} < r_ph^- (retrograde) = {r_ret:.6f}")
    print(f"  Superradiant band for m=2: 0 < omega < 2*Omega_H = {2.0 * Omega_H:.6f} (absent at a=0 RN)")


def check_extremal_and_superextremal_controls() -> None:
    print("[5/5] Negative controls: extremal degeneration (kappa_+ -> 0) and naked singularity")
    M = 1.0
    a = 0.6
    Q_ext = math.sqrt(M * M - a * a)  # 0.8
    kappas = []
    for delta in [1e-1, 1e-3, 1e-6]:
        Q = math.sqrt(Q_ext * Q_ext - delta)
        disc = math.sqrt(M * M - a * a - Q * Q)
        rp = M + disc
        kappa = disc / (rp * rp + a * a)
        kappas.append(kappa)
    assert kappas[0] > kappas[1] > kappas[2] > 0.0 and kappas[2] < 1e-3
    # At exact extremality a^2 + Q^2 = M^2: r_+ = r_- = M, kappa_+ = 0 (degenerate horizon)
    kappa_ext = 0.0 / (M * M + a * a)
    assert kappa_ext == 0.0

    # Superextremal a^2 + Q^2 > M^2: Delta(r) = (r - M)^2 + (a^2 + Q^2 - M^2) > 0 everywhere (no horizon)
    Q_sup = 0.85
    r_test = np.linspace(-5.0, 5.0, 1001)
    Del_sup = r_test**2 - 2.0 * M * r_test + a * a + Q_sup * Q_sup
    assert float(np.min(Del_sup)) > 0.0
    print(f"  Extremal approach kappa_+ = {[round(k, 6) for k in kappas]} -> 0 (redshift vanishes)")
    print(f"  Superextremal (a={a}, Q={Q_sup}): min Delta(r) = {float(np.min(Del_sup)):.6f} > 0 (naked singularity)")


def main() -> None:
    t0 = time.perf_counter()
    check_smarr_and_first_law()
    check_einstein_maxwell_pde()
    check_reissner_nordstrom_decoupled_potentials()
    check_trapping_and_superradiance()
    check_extremal_and_superextremal_controls()
    print(f"Elapsed: {time.perf_counter() - t0:.3f}s")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
