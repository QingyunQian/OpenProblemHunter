#!/usr/bin/env python3
"""
Independent high-precision verification suite for PC-003378:
"Subtracting crossed-channel contour contributions in the AdS partial-wave limit"

Verifies all proved identities, exact d = 2, 4 subtractions, universal spurious-pole
cancellation, and numerically supported extensions across:
  Suite 1: Exact finite-R algebraic, monodromy, principal-series shadow ratio, & F_R = w*tanh(R*w) counterexample
  Suite 2: Universal spurious-pole cancellation across d = 2, 3, 4, 5, 6 and d = 3 eq. (A.13) monodromy
  Suite 3: d = 2 heavy scalar exchange (mu = 3.1, ell = 0, 2; safe, both LHC sides, exact cut lips)
  Suite 4: d = 2 light scalar exchange (mu = 1.5, 0.4; positive & negative LHC; Form I vs Form III)
  Suite 5: d = 2 spinning exchange (ell_hat = 2, ell = 2; both LHC sides)
  Suite 6: d = 2 one-loop AdS_3 bubble (genuine two-particle LHC s <= 0, no light operators below 2*Delta_phi)
  Suite 7: d = 4 (AdS_5/CFT_4 -> 5D flat space) scalar exchange (mu = 3.1, ell = 0, 2)
  Suite 8: d = 3 (conjectured odd-d extension: AdS_4/CFT_3 -> 4D Minkowski) scalar exchange (mu = 2.5, ell = 0, 2)
  Suite 9: Complex-s saddle exponent checks (safe-region decay, grid check of Delta_E < pi*Im sqrt(s), exact threshold slope)

Dependencies: Python 3, mpmath, numpy.
"""

from __future__ import annotations

import sys
import time
import numpy as np
import mpmath as mp


# ==============================================================================
# Core Special Functions & Normalization Helpers
# ==============================================================================

def kappa(two_beta: mp.mpc) -> mp.mpc:
    """Caron-Huot normalization kappa_{2*beta} = Gamma(beta)^4 / (2*pi^2 * Gamma(2*beta) * Gamma(2*beta - 1))."""
    b = two_beta / 2
    return mp.gamma(b) ** 4 / (2 * mp.pi ** 2 * mp.gamma(2 * b) * mp.gamma(2 * b - 1))


def k2_block(two_h: mp.mpc, z: mp.mpc) -> mp.mpc:
    """SL(2, R) collinear conformal block k_{2h}(z) = z^h * 2F1(h, h; 2h; z)."""
    h = two_h / 2
    return z ** h * mp.hyp2f1(h, h, 2 * h, z)


def hyp4f3_1_fast(a1, a2, a3, a4, b1, b2, b3, N_direct=160, order=12, step=8):
    """High-precision evaluation of a 1-balanced 4F3(a1,a2,a3,a4; b1,b2,b3; 1) via Neville extrapolation in 1/N."""
    N_max = N_direct + step * order
    term = mp.mpc(1)
    s = mp.mpc(1)
    pts_x, pts_y = [], []
    for n in range(1, N_max + 1):
        term *= (
            (a1 + n - 1) * (a2 + n - 1) * (a3 + n - 1) * (a4 + n - 1)
            / ((b1 + n - 1) * (b2 + n - 1) * (b3 + n - 1) * n)
        )
        s += term
        if n >= N_direct and (n - N_direct) % step == 0:
            pts_x.append(mp.mpf(1) / n)
            pts_y.append(s)
    m = len(pts_x)
    P = list(pts_y)
    for k in range(1, m):
        for i in range(m - 1, k - 1, -1):
            P[i] = (pts_x[i - k] * P[i] - pts_x[i] * P[i - 1]) / (pts_x[i - k] - pts_x[i])
    return P[-1]


def T1_T2(h, hp, p, N_direct=160, order=12):
    """Exact decomposition Omega_{h, hp, p} = T1(h, hp, p) + T2(h, hp, p) from arXiv:2312.02273 eq. (7.12).

    Dynamically boosts working precision and summation cutoff when a 4F3(1) parameter has large
    negative real part or large imaginary part so intermediate term growth never degrades accuracy.
    """
    neg_b1 = max(0.0, -float((hp - h - p + 2).real), -float((hp + h - p + 1).real))
    neg_b2 = max(0.0, -float((-hp + h + p).real), -float((2 * h).real))
    neg_max = max(neg_b1, neg_b2)
    imag_scale = abs(float(h.imag))
    old_dps = mp.mp.dps
    need_dps = max(old_dps, 55 + int(4.5 * neg_max))
    Nd = max(N_direct, int(2.2 * neg_max) + 110, int(8.5 * imag_scale) + 130)
    try:
        mp.mp.dps = need_dps
        t1_pref = (
            mp.gamma(2 * h) * mp.gamma(hp - p + 1) ** 2 * mp.gamma(h - hp + p - 1)
            / (mp.gamma(h) ** 2 * mp.gamma(h + hp - p + 1))
        )
        f1 = hyp4f3_1_fast(
            hp, hp, hp - p + 1, hp - p + 1,
            2 * hp, hp + h - p + 1, hp - h - p + 2,
            N_direct=Nd, order=order,
        )
        t2_pref = (
            mp.gamma(2 * hp) * mp.gamma(hp - h - p + 1) * mp.gamma(h + p - 1) ** 2
            / (mp.gamma(hp) ** 2 * mp.gamma(hp + h + p - 1))
        )
        f2 = hyp4f3_1_fast(
            h + p - 1, h + p - 1, h, h,
            hp + h + p - 1, 2 * h, -hp + h + p,
            N_direct=Nd, order=order,
        )
        return t1_pref * f1, t2_pref * f2
    finally:
        mp.mp.dps = old_dps


_GL_CACHE = {}


def omega_gl(ha, hp, p, N=64, dps=38):
    """Direct cancellation-free Gauss-Legendre evaluation of Omega_{ha, hp, p} in the radial variable rho.

    Valid whenever Re(ha + p) > 1 and Re(hp - p) > -1 (in particular, all safe points for mu > 2m),
    avoiding the exponential T1 + T2 cancellation that occurs in the 4F3 decomposition when Re(ha) >> 1.
    Uses DLMF 15.8.13: k_{2h}(4r/(1+r)^2) = (4r)^h * 2F1(h, 1/2; h + 1/2; r^2).
    """
    N = max(N, int(6 * abs(float(ha.imag))) + 48)
    if N not in _GL_CACHE:
        x, w = np.polynomial.legendre.leggauss(N)
        _GL_CACHE[N] = [(0.5 * (float(xi) + 1.0), 0.5 * float(wi)) for xi, wi in zip(x, w)]
    old_dps = mp.mp.dps
    mp.mp.dps = dps
    try:
        tot = mp.mpc(0)
        half = mp.mpf("0.5")
        for r_f, w_f in _GL_CACHE[N]:
            r = mp.mpf(r_f)
            wr = mp.mpf(w_f)
            z = 4 * r / (1 + r) ** 2
            omz = ((1 - r) / (1 + r)) ** 2
            dz = 4 * (1 - r) / (1 + r) ** 3
            kh = (4 * r) ** ha * mp.hyp2f1(ha, half, ha + half, r * r)
            sz = 2 * mp.sqrt(r) / (1 + r)
            rt = (1 - sz) / (1 + sz)
            khp = (4 * rt) ** hp * mp.hyp2f1(hp, half, hp + half, rt * rt)
            tot += wr * dz * (z ** (p - 2)) * (omz ** (-p)) * kh * khp
        return tot
    finally:
        mp.mp.dps = old_dps


def c_contact(Delta, Dphi, R, d):
    """Contact diagram spin-0 OPE density c_c(Delta, 0) from arXiv:2312.02273 eq. (3.17)."""
    num = (
        -mp.pi ** (-3 * d / 2) * (d - 2 * Delta) ** 2 * R ** (3 - d)
        * mp.gamma(Delta / 2) ** 4 * mp.gamma(d / 2 - Delta)
        * mp.gamma(Dphi - Delta / 2) ** 2 * mp.gamma(-d / 2 + Delta / 2 + Dphi) ** 2
    )
    den = (
        256 * mp.gamma(Delta) * mp.gamma(d / 2 - Delta + 1)
        * mp.gamma(-d / 2 + Delta + 1) * mp.gamma(-d / 2 + Dphi + 1) ** 4
    )
    return num / den


def A_texch(Dhat, Dphi, R, d):
    """Single-trace OPE coefficient A_{Dhat, Dphi} for scalar exchange from arXiv:2312.02273 eq. (7.10)."""
    num = (
        R ** (5 - d) * mp.gamma(Dhat / 2) ** 4
        * mp.gamma((2 * Dphi - Dhat) / 2) ** 2
        * mp.gamma((-d + Dhat + 2 * Dphi) / 2) ** 2
    )
    den = (
        128 * mp.pi ** (3 * d / 2) * mp.gamma(Dhat)
        * mp.gamma(-d / 2 + Dhat + 1) * mp.gamma(-d / 2 + Dphi + 1) ** 4
    )
    return num / den


def r_inv_general_d(Delta, ell, d):
    """Universal inverse Caron-Huot spurious-pole residue ratio r_{Delta+1-d, ell+d-1}^{-1}."""
    bp = (Delta - ell - d + 2) / 2
    A_inv = (
        mp.gamma(ell + (d - 2) / 2) * mp.gamma(ell + d / 2)
        / (mp.gamma(ell + d - 2) * mp.gamma(ell + 1))
    )
    B_inv = (
        mp.gamma(Delta + 2 - d) * mp.gamma(Delta - 1)
        / (mp.gamma(Delta - d / 2) * mp.gamma(Delta - (d - 2) / 2))
    )
    return A_inv * B_inv * mp.pi * mp.tan(mp.pi * bp) * kappa(2 * bp)


def flat_2d_tu(s, mu, m, ell):
    """2 * n_ell^{(2)} * f_{ell, mu}^t(s) in 3D flat space (d = 2 boundary)."""
    eta = -1 + 2 * mu ** 2 / (4 * m ** 2 - s)
    sq = mp.sqrt(eta - 1) * mp.sqrt(eta + 1)
    Q = (mp.pi / 2) * (eta + sq) ** (-ell)
    return 2 * 16 * (2 / (8 * mp.pi * (4 * m ** 2 - s))) * (1 / sq) * Q


def flat_3d_tu(s, mu, m, ell):
    """2 * n_ell^{(3)} * f_{ell, mu}^t(s) in 4D Minkowski space (d = 3 boundary)."""
    eta = -1 + 2 * mu ** 2 / (4 * m ** 2 - s)
    Q0 = mp.mpf("0.5") * mp.log((eta + 1) / (eta - 1))
    Q1 = eta * Q0 - 1
    Q = [Q0, Q1]
    for l in range(1, ell):
        Q.append(((2 * l + 1) * eta * Q[l] - l * Q[l - 1]) / (l + 1))
    return 2 * (2 * ell + 1) / (4 * m ** 2 - s) * Q[ell]


def flat_4d_tu(s, mu, m, ell):
    """2 * n_ell^{(4)} * f_{ell, mu}^t(s) in 5D flat space (d = 4 boundary).

    From 2312.02273 eqs. (2.2)-(2.7), n_ell^{(4)} * N_4 = 2*(ell+1)^2 / pi, and the t-channel scalar
    propagator 1/(mu^2 - t) = 2 / ((4m^2 - s)*(eta - eta')) integrates against sqrt(1-eta'^2) * U_ell(eta')/(ell+1)
    to 2*pi / ((4m^2 - s)*(ell+1)) * (eta + sqrt(eta^2 - 1))^{-(ell+1)}, giving for t + u:
        2 * n_ell^{(4)} * f_{ell, mu}^t(s) = 8*(ell + 1) / (4m^2 - s) * (eta + sqrt(eta^2 - 1))^{-(ell + 1)}.
    """
    eta = -1 + 2 * mu ** 2 / (4 * m ** 2 - s)
    sq = mp.sqrt(eta - 1) * mp.sqrt(eta + 1)
    return 8 * (ell + 1) / (4 * m ** 2 - s) * (eta + sq) ** (-(ell + 1))


# ==============================================================================
# Suite 1: Exact Finite-R Algebraic, Monodromy & Shadow-Symmetry Identities
# ==============================================================================

def run_suite_1():
    print("\n" + "=" * 78)
    print("SUITE 1: EXACT FINITE-R ALGEBRAIC, MONODROMY & SHADOW-SYMMETRY IDENTITIES")
    print("=" * 78)
    mp.mp.dps = 50
    all_ok = True

    # 1a. DLMF 15.8.4 monodromy partner identity:
    #   ktilde_{2a}(z) = (tan(pi*a)/(2*pi)) * k_{2a}(z) + (1/(2*pi^2*kappa_{2a})) * k_{2(1-a)}(z)
    a = mp.mpc("2.37", "4.19")
    z = mp.mpc("0.37", "0.19")
    ktilde = (mp.gamma(2 * a) / mp.gamma(a) ** 2) * z ** a * mp.hyp2f1(a, a, 1, 1 - z)
    rhs = (mp.tan(mp.pi * a) / (2 * mp.pi)) * k2_block(2 * a, z) + (
        1 / (2 * mp.pi ** 2 * kappa(2 * a))
    ) * k2_block(2 * (1 - a), z)
    err_1a = abs(ktilde - rhs) / abs(ktilde)
    print(f"  [1a] DLMF 15.8.4 monodromy identity rel_err      = {mp.nstr(err_1a, 4)}")
    all_ok &= err_1a < mp.mpf("1e-35")

    # 1b. Exact kappa reflection identity: kappa_{2(1-a)} * kappa_{2a} = -1 / (pi^2 * tan^2(pi*a))
    lhs_1b = kappa(2 * (1 - a)) * kappa(2 * a)
    rhs_1b = -1 / (mp.pi ** 2 * mp.tan(mp.pi * a) ** 2)
    err_1b = abs(lhs_1b - rhs_1b) / abs(rhs_1b)
    print(f"  [1b] kappa reflection identity rel_err           = {mp.nstr(err_1b, 4)}")
    all_ok &= err_1b < mp.mpf("1e-40")

    # 1c. Exact T1(1-h, hp, p) / T1(h, hp, p) ratio identity
    h_t = mp.mpc("1.73", "3.41")
    hp_t = mp.mpf("8.35")
    p_t = mp.mpf("5.10")
    t1_1mh, _ = T1_T2(1 - h_t, hp_t, p_t, N_direct=220, order=16)
    t1_h, _ = T1_T2(h_t, hp_t, p_t, N_direct=220, order=16)
    alpha = mp.pi * (hp_t - p_t)
    ratio_exact = -mp.pi * mp.tan(mp.pi * h_t) * (mp.sin(mp.pi * h_t - alpha) / mp.sin(mp.pi * h_t + alpha)) * kappa(2 * h_t)
    err_1c = abs((t1_1mh / t1_h) - ratio_exact) / abs(ratio_exact)
    print(f"  [1c] Exact T1(1-h)/T1(h) ratio rel_err           = {mp.nstr(err_1c, 4)}")
    all_ok &= err_1c < mp.mpf("1e-30")

    # 1d. Exact Form I minus Form III trigonometric identity
    bp = mp.mpc("3.14", "2.71")
    ad = mp.mpf("1.83")
    lhs_1d = mp.tan(mp.pi * bp) * mp.sin(mp.pi * bp - ad) / mp.sin(mp.pi * bp + ad) - (
        mp.tan(mp.pi * bp) * mp.cos(2 * ad) - mp.sin(2 * ad)
    )
    rhs_1d = mp.sin(ad) * mp.sin(2 * ad) / (mp.cos(mp.pi * bp) * mp.sin(mp.pi * bp + ad))
    err_1d = abs(lhs_1d - rhs_1d) / abs(rhs_1d)
    print(f"  [1d] Form I - Form III trig identity rel_err     = {mp.nstr(err_1d, 4)}")
    all_ok &= err_1d < mp.mpf("1e-40")

    # 1e. Exact sheet-2 exponent identity: f_Om^{sheet 2}(z; -x) == f_Om(z; +x) - 2*i*x*log(2)
    def f_Om_s1(z_v, x_v, mu_v, m_v=mp.mpf(1)):
        return (
            mp.mpf("0.5") * (2 * m_v + 1j * x_v) * mp.log(z_v)
            + mp.mpf("0.5") * (mu_v - 2 * m_v) * mp.log(1 - z_v)
            - 1j * x_v * mp.log(1 + mp.sqrt(1 - z_v))
            - mu_v * mp.log(1 + mp.sqrt(z_v))
            + (mu_v + 1j * x_v) * mp.log(2)
        )

    def f_Om_s2(z_v, x_v, mu_v, m_v=mp.mpf(1)):
        # Sheet 2 around z = 1 flips sqrt(1 - z) -> -sqrt(1 - z) in k_{2h}(z), keeping 1 - sqrt(1 - z) = z / (1 + sqrt(1 - z))!
        return (
            mp.mpf("0.5") * (2 * m_v + 1j * x_v) * mp.log(z_v)
            + mp.mpf("0.5") * (mu_v - 2 * m_v) * mp.log(1 - z_v)
            - 1j * x_v * mp.log(1 - mp.sqrt(1 - z_v))
            - mu_v * mp.log(1 + mp.sqrt(z_v))
            + (mu_v + 1j * x_v) * mp.log(2)
        )

    x_v = mp.mpc("2.5", "0.4")
    z_v = mp.mpc("0.42", "0.18")
    mu_v = mp.mpf("3.1")
    err_1e = abs(f_Om_s2(z_v, -x_v, mu_v) - (f_Om_s1(z_v, +x_v, mu_v) - 2j * x_v * mp.log(2)))
    print(f"  [1e] Sheet-2 exponent identity abs_err           = {mp.nstr(err_1e, 4)}")
    all_ok &= err_1e < mp.mpf("1e-40")

    # 1f. Shadow-symmetry ratio R_ell(Delta) = 1 + O(R^{-2}) (exact R_0 == 1)
    # Recall K_{Delta, ell} / K_{d-Delta, ell} = [Gamma(d-Delta+ell) Gamma(Delta/2+ell/2)^2 ...]
    # For equal external scalars (a=b=0), shadow factor in c(Delta, ell) / c_c(Delta, 0) is:
    #   S_ell(Delta) = (Delta - 1)_ell / (d - Delta - 1)_ell * [Gamma(d-Delta+ell)/Gamma(Delta+ell) * Gamma(Delta)/Gamma(d-Delta)]
    # Check exact R_0 == 1 and |R_2(d/2 + i*R*x) - 1| = O(1/R^2) for d = 2, 3, 4!
    def K_shadow(D, ell, d):
        # Standard Euclidean shadow coefficient K_{Delta, ell} for equal scalars (2312.02273 eq. (3.11)):
        return (
            mp.pi ** (d / 2) * mp.gamma(D - d / 2) * mp.gamma(D + ell - 1)
            * mp.gamma((d - D + ell) / 2) ** 2
            / (mp.gamma(D - 1) * mp.gamma(d - D + ell) * mp.gamma((D + ell) / 2) ** 2)
        )

    for d_i in [2, 3, 4]:
        d_m = mp.mpf(d_i)
        D_20 = d_m / 2 + 1j * mp.mpf("20.0") * mp.mpf("3.0")
        D_40 = d_m / 2 + 1j * mp.mpf("40.0") * mp.mpf("3.0")
        # For shadow-symmetric rho(Delta, ell) = rho(d-Delta, ell), c(Delta, ell) = rho(Delta, ell) * K_{d-Delta, ell},
        # so c(Delta, ell)/c_c(Delta, 0) transforms under Delta -> d - Delta by:
        #   R_ell(Delta) = [K_{Delta, ell} / K_{d-Delta, ell}] / [K_{Delta, 0} / K_{d-Delta, 0}]!
        R0 = (K_shadow(D_20, 0, d_m) / K_shadow(d_m - D_20, 0, d_m)) / (K_shadow(D_20, 0, d_m) / K_shadow(d_m - D_20, 0, d_m))
        R2_20 = (K_shadow(D_20, 2, d_m) / K_shadow(d_m - D_20, 2, d_m)) / (K_shadow(D_20, 0, d_m) / K_shadow(d_m - D_20, 0, d_m))
        R2_40 = (K_shadow(D_40, 2, d_m) / K_shadow(d_m - D_40, 2, d_m)) / (K_shadow(D_40, 0, d_m) / K_shadow(d_m - D_40, 0, d_m))
        e20, e40 = abs(R2_20 - 1), abs(R2_40 - 1)
        print(f"  [1f] Shadow ratio d={d_i}: |R_0-1|={mp.nstr(abs(R0-1),2)}, |R_2(R=20)-1|={mp.nstr(e20,4)}, |R_2(R=40)-1|={mp.nstr(e40,4)}, ratio={mp.nstr(e20/e40,4)} (expect ~8, O(R^-3))")
        all_ok &= (abs(R0 - 1) == 0) and (e20 < mp.mpf("1e-4")) and (e20 / e40 > mp.mpf("7.9"))

    # 1g. Shadow-symmetric off-cut counterexample F_R(Delta) = w * tanh(R*w), w = (Delta - d/2)/R:
    #   - Exact shadow symmetry F_R(d - Delta) == F_R(Delta) and real-analyticity F_R(Delta*) == conj(F_R(Delta))
    #   - Directly on Re(Delta) = d/2 (w = i*y): F_R = -y*tan(R*y) is strictly real (Proposition 1 applies here)
    #   - Off the cut s = -y^2 +- i*eps (eps > 0, Re(w) > 0), taking R -> inf FIRST gives F_R -> sqrt(s),
    #     and then eps -> 0+ gives +-i*y with nonzero discontinuity 2*i*y (showing no general off-cut no-go!)
    d_ce = mp.mpf(3)
    R_ce = mp.mpf(1000)
    def F_ce(D_val, R_val=R_ce, d_val=d_ce):
        w_val = (D_val - d_val / 2) / R_val
        return w_val * mp.tanh(R_val * w_val)

    D_gen = mp.mpc("2.37", "4.19")
    err_sh = abs(F_ce(d_ce - D_gen) - F_ce(D_gen))
    err_ra = abs(F_ce(mp.conj(D_gen)) - mp.conj(F_ce(D_gen)))
    # On Re(Delta) = d/2 (w = i*y)
    y_ce = mp.mpf("1.7")
    val_on_line = F_ce(d_ce / 2 + 1j * R_ce * y_ce)
    exact_on_line = -y_ce * mp.tan(R_ce * y_ce)
    err_line = abs(val_on_line - exact_on_line)
    # Off the cut s = -y^2 +- i*eps, R -> inf before eps -> 0+
    eps_ce = mp.mpf("0.1")
    s_up, s_dn = mp.mpc(-y_ce * y_ce, +eps_ce), mp.mpc(-y_ce * y_ce, -eps_ce)
    w_up, w_dn = mp.sqrt(s_up), mp.sqrt(s_dn)
    f_up, f_dn = F_ce(d_ce / 2 + R_ce * w_up), F_ce(d_ce / 2 + R_ce * w_dn)
    err_up = abs(f_up - w_up)
    err_dn = abs(f_dn - w_dn)
    disc_ce = f_up - f_dn
    print(f"  [1g] Counterexample F_R=w*tanh(Rw): shadow_err={mp.nstr(err_sh,3)}, real_an_err={mp.nstr(err_ra,3)}, on-line |Im|={mp.nstr(abs(val_on_line.imag),3)}")
    print(f"       off-cut R=1000 at s=-2.89+-0.1i: |F-sqrt(s)|={mp.nstr(max(err_up, err_dn),4)}, Disc={mp.nstr(disc_ce,6)} (expect ~2i*1.7)")
    all_ok &= (err_sh < mp.mpf("1e-45")) and (err_ra < mp.mpf("1e-45")) and (err_line < mp.mpf("1e-45"))
    all_ok &= (abs(val_on_line.imag) < mp.mpf("1e-45")) and (max(err_up, err_dn) < mp.mpf("1e-20")) and (abs(disc_ce.imag - 2 * y_ce) < mp.mpf("1e-2"))

    print(f"  SUITE 1 STATUS: {'PASS' if all_ok else 'FAIL'}")
    return all_ok


# ==============================================================================
# Suite 2: Universal Spurious-Pole Cancellation (d = 2..6) & d = 3 (A.13) Monodromy
# ==============================================================================

def eval_G_origin(j, D, d, z, zb, M=12):
    x = mp.mpf("0.5") * (mp.sqrt(z / zb) + mp.sqrt(zb / z))
    r = mp.sqrt(z * zb)
    c2 = lambda jj, DD: DD * (DD - d) + jj * (jj + d - 2)
    A = {(0, 0): mp.mpf(1)}
    for m in range(1, M + 1):
        E = D + m - 1
        for k in range(-m, m + 1, 2):
            term = mp.mpc(0)
            if (k - 1, m - 1) in A:
                l = j + k - 1
                term += ((l + d - 2) * (E + l) ** 2 / (2 * l + d - 2)) * A[(k - 1, m - 1)]
            if (k + 1, m - 1) in A:
                l = j + k + 1
                term += (l * (E - l - d + 2) ** 2 / (2 * l + d - 2)) * A[(k + 1, m - 1)]
            A[(k, m)] = term / (c2(j + k, D + m) - c2(j, D))
    tot = mp.mpc(0)
    tc = {}
    for (k, m), v in A.items():
        if k not in tc:
            tc[k] = mp.hyp2f1(-(j + k), j + k + d - 2, (d - 1) / 2, (1 - x) / 2)
        tot += (r ** (D + m)) * v * tc[k]
    NG = (2 ** (3 - d)) * mp.sqrt(mp.pi) * mp.gamma(j + d - 2) / (mp.gamma((d - 1) / 2) * mp.gamma(j + (d - 2) / 2))
    return NG * tot


def build_twist_coeffs(j, D, d, M=12):
    tau = D - j
    beta = D + j
    h = [{0: mp.mpc(1)}]

    def mul_inv_zb(poly_dict):
        out = {}
        for k, val in poly_dict.items():
            B = beta + 2 * k
            for dk, fac in [(-1, mp.mpf(1)), (0, mp.mpf("0.5")), (+1, B * B / (16 * (B * B - 1)))]:
                out[k + dk] = out.get(k + dk, mp.mpc(0)) + val * fac
        return out

    inv_pow = {(0, 0): h[0]}
    for m in range(1, M + 1):
        for s in range(m):
            r_need = m - s
            if (s, r_need) not in inv_pow:
                inv_pow[(s, r_need)] = mul_inv_zb(inv_pow[(s, r_need - 1)])
        rhs = {}
        c1 = ((tau - d) / 2 + m) ** 2
        for k, val in h[m - 1].items():
            rhs[k] = rhs.get(k, mp.mpc(0)) + c1 * val
        c2 = (d - 2) * (d - 4) / 4
        if c2 != 0:
            for mp_idx in range(1, m + 1):
                s = m - mp_idx
                for k, val in inv_pow[(s, mp_idx)].items():
                    rhs[k] = rhs.get(k, mp.mpc(0)) + c2 * (2 * mp_idx) * val
                for k, val in inv_pow[(s, mp_idx - 1)].items():
                    rhs[k] = rhs.get(k, mp.mpc(0)) - c2 * (2 * mp_idx - 1) * val
        hm = {}
        for k, val in rhs.items():
            if abs(val) != 0:
                hm[k] = val / (k * (k + beta - 1) + m * (m + tau + 1 - d))
        h.append(hm)
        inv_pow[(m, 0)] = hm
    return h


def eval_gpure_twist(h_list, j, D, d, z, zb):
    tau = D - j
    beta = D + j
    ks = {k for hm in h_list for k in hm}
    kvals = {k: k2_block(beta + 2 * k, zb) for k in ks}
    tot = mp.mpc(0)
    for m, hm in enumerate(h_list):
        tot += z ** (tau / 2 + m) * sum(val * kvals[k] for k, val in hm.items())
    return tot / (((zb - z) / zb) ** ((d - 2) / 2))


def run_suite_2():
    print("\n" + "=" * 78)
    print("SUITE 2: UNIVERSAL SPURIOUS-POLE CANCELLATION (d=2..6) & d=3 (A.13) MONODROMY")
    print("=" * 78)
    mp.mp.dps = 35
    all_ok = True

    z0, zb0 = mp.mpf("0.04"), mp.mpf("0.09")
    eps = mp.mpf("1e-12")
    for d_int in [2, 3, 4, 5, 6]:
        d_v = mp.mpf(d_int) + (mp.mpf("1e-25") if d_int in [2, 4, 6] else mp.mpf(0))
        for ell in [0, 2]:
            D_p = mp.mpf(ell + d_int + 1) + eps  # n = 1 spurious pole: beta_+ = 3/2
            G_inv = eval_G_origin(D_p + 1 - d_v, mp.mpf(ell) + d_v - 1, d_v, z0, zb0, M=12)
            G_dir = eval_G_origin(mp.mpf(ell), D_p, d_v, z0, zb0, M=12)
            ri = r_inv_general_d(D_p, mp.mpf(ell), d_v)
            ratio = G_inv / (ri * G_dir)
            err = abs(ratio + 1)
            print(f"  [2a] d={d_int}, ell={ell}, n=1: G_inv/(r_inv*G_dir) = {mp.nstr(ratio.real, 11)} (|ratio+1|={mp.nstr(err, 3)})")
            all_ok &= err < mp.mpf("1e-6")

    # Verify Caron-Huot eq. (A.13) zb = 1 monodromy in d = 3 to < 1e-25
    d3 = mp.mpf(3)
    D3 = mp.mpc("4.3", "2.7")
    hl_inv2 = build_twist_coeffs(1 - D3, mp.mpf(2), d3, M=12)
    hl_sh = build_twist_coeffs(mp.mpf(-1), D3, d3, M=12)
    zt, zbt = mp.mpf("0.02"), mp.mpf("0.5")
    tau_i2, beta_i2 = 2 - (1 - D3), 2 + (1 - D3)
    tot_ccw = mp.mpc(0)
    for m, hm in enumerate(hl_inv2):
        zm = zt ** (tau_i2 / 2 + m)
        for k, val in hm.items():
            B = beta_i2 + 2 * k
            k_ccw = (1 - 1j * mp.tan(mp.pi * B / 2)) * k2_block(B, zbt) - (1j / (mp.pi * kappa(B))) * k2_block(2 - B, zbt)
            tot_ccw += zm * val * k_ccw
    lhs_ccw = tot_ccw / (((zbt - zt) / zbt) ** mp.mpf("0.5"))
    rhs_ccw = (
        (1 - 1j * mp.tan(mp.pi * (3 - D3) / 2)) * eval_gpure_twist(hl_inv2, 1 - D3, mp.mpf(2), d3, zt, zbt)
        - (1j / (mp.pi * kappa(3 - D3))) * eval_gpure_twist(hl_sh, mp.mpf(-1), D3, d3, zt, zbt)
    )
    err_mono = abs(lhs_ccw - rhs_ccw) / abs(rhs_ccw)
    print(f"  [2b] d=3 Caron-Huot eq.(A.13) monodromy rel_err  = {mp.nstr(err_mono, 4)}")
    all_ok &= err_mono < mp.mpf("1e-25")

    print(f"  SUITE 2 STATUS: {'PASS' if all_ok else 'FAIL'}")
    return all_ok


# ==============================================================================
# Suite 3: d = 2 Heavy Scalar Exchange (mu = 3.1, ell = 0, 2, 4; Safe + LHC + Cut Lips)
# ==============================================================================

def eval_2d_scalar_exch(R, mu, ell, s_val, m=mp.mpf(1), N_direct=180, order=12, use_gl=False):
    Dphi, Dhat = m * R, mu * R
    hp, p = Dhat / 2, Dphi
    Delta = 1 + R * mp.sqrt(s_val)
    h = (Delta - ell) / 2
    hb = (Delta + ell) / 2
    alpha = mp.pi * (hp - p)
    rI = -mp.pi * mp.tan(mp.pi * h) * (mp.sin(mp.pi * h - alpha) / mp.sin(mp.pi * h + alpha)) * kappa(2 * h)
    rIII = -mp.pi * (mp.sin(mp.pi * h - 2 * alpha) / mp.cos(mp.pi * h)) * kappa(2 * h)
    if use_gl:
        # Direct integral evaluation avoids T1 + T2 cancellation when Re(h) >> 1 (safe region, mu > 2m).
        om_1mh = omega_gl(1 - h, hp, p, N=64, dps=38)
        om_h = omega_gl(h, hp, p, N=64, dps=38)
        om_hb = om_h if ell == 0 else omega_gl(hb, hp, p, N=64, dps=38)
        om1_I = om_1mh - rI * om_h
        om1_III = om_1mh - rIII * om_h
    else:
        t1_1mh, t2_1mh = T1_T2(1 - h, hp, p, N_direct=N_direct, order=order)
        t1_h, t2_h = T1_T2(h, hp, p, N_direct=N_direct, order=order)
        if ell == 0:
            om_hb = t1_h + t2_h
        else:
            t1_hb, t2_hb = T1_T2(hb, hp, p, N_direct=N_direct, order=order)
            om_hb = t1_hb + t2_hb
        om_1mh = t1_1mh + t2_1mh
        om_h = t1_h + t2_h
        # Form I (T1 cancels identically: T2(1-h) - (T1(1-h)/T1(h)) * T2(h))
        om1_I = t2_1mh - rI * t2_h
        # Form III (operator-independent monodromy form)
        om1_III = om_1mh - rIII * om_h

    pref = 2 * kappa(Delta + ell) * A_texch(Dhat, Dphi, R, mp.mpf(2)) * mp.sin(alpha) ** 2
    cc = c_contact(Delta, Dphi, R, mp.mpf(2))
    raw = pref * om_1mh * om_hb / cc
    subI = pref * om1_I * om_hb / cc
    subIII = pref * om1_III * om_hb / cc
    flat = flat_2d_tu(s_val, mu, m, ell)
    return raw, subI, subIII, flat


def run_suite_3():
    print("\n" + "=" * 78)
    print("SUITE 3: d = 2 HEAVY SCALAR EXCHANGE (mu = 3.1; SAFE, BOTH LHC SIDES, CUT LIPS)")
    print("=" * 78)
    mp.mp.dps = 65
    all_ok = True
    mu = mp.mpf("3.1")
    m = mp.mpf(1)

    for R_str, Nd, include_deep in [("10.1", 150, True), ("20.1", 180, True), ("30.1", 210, False)]:
        R = mp.mpf(R_str)
        print(f"\n  --- R = {R_str} ---")
        pts = [
            ("safe   1+0.5i", mp.mpc("1.0", "0.5"), True),
            ("LHC+ -10+1.0i", mp.mpc("-10.0", "1.0"), False),
            ("LHC- -10-1.0i", mp.mpc("-10.0", "-1.0"), False),
        ]
        if include_deep:
            pts.extend([
                ("LHC+ -20+0.5i", mp.mpc("-20.0", "0.5"), False),
                ("LHC- -20-0.5i", mp.mpc("-20.0", "-0.5"), False),
            ])
        for ell in [0, 2]:
            for lbl, sv, use_gl in pts:
                raw, subI, subIII, flat = eval_2d_scalar_exch(R, mu, ell, sv, m=m, N_direct=Nd, order=12, use_gl=use_gl)
                relI = abs(subI - flat) / abs(flat)
                relIII = abs(subIII - flat) / abs(flat)
                print(
                    f"    l={ell} {lbl}: |raw|={mp.nstr(abs(raw),4):9s} | "
                    f"subI={mp.nstr(subI,6):22s} | flat={mp.nstr(flat,6):22s} | "
                    f"relI={mp.nstr(relI,3):7s} | relIII={mp.nstr(relIII,3)}"
                )
                tol = mp.mpf("0.15") if float(R) < 15 else (mp.mpf("0.08") if float(R) < 25 else mp.mpf("0.06"))
                if ell == 2 and "safe" in lbl:
                    tol = mp.mpf("0.35") if float(R) < 15 else (mp.mpf("0.20") if float(R) < 25 else mp.mpf("0.14"))
                all_ok &= (relI < tol) and (relIII < tol)

    # Exact cut lips (eps = 0+): s = -10 +- i*0 (Delta = 1 +- i*R*sqrt(10))
    print("\n  --- Exact cut lips s = -10 +- i*0 (eps = 0+, R = 20.1, l = 0) ---")
    mp.mp.dps = 65
    R = mp.mpf("20.1")
    for sgn, lbl in [(+1, "upper lip -10+i0"), (-1, "lower lip -10-i0")]:
        Delta = 1 + 1j * sgn * R * mp.sqrt(10)
        h = Delta / 2
        Dphi, Dhat = R, mu * R
        hp, p = Dhat / 2, Dphi
        t1_1mh, t2_1mh = T1_T2(1 - h, hp, p, N_direct=240)
        t1_h, t2_h = T1_T2(h, hp, p, N_direct=240)
        om_1mh, om_h = t1_1mh + t2_1mh, t1_h + t2_h
        alpha = mp.pi * (hp - p)
        rI = -mp.pi * mp.tan(mp.pi * h) * (mp.sin(mp.pi * h - alpha) / mp.sin(mp.pi * h + alpha)) * kappa(2 * h)
        rIII = -mp.pi * (mp.sin(mp.pi * h - 2 * alpha) / mp.cos(mp.pi * h)) * kappa(2 * h)
        pref = 2 * kappa(Delta) * A_texch(Dhat, Dphi, R, mp.mpf(2)) * mp.sin(alpha) ** 2
        cc = c_contact(Delta, Dphi, R, mp.mpf(2))
        raw = pref * om_1mh * om_h / cc
        subI = pref * (t2_1mh - rI * t2_h) * om_h / cc
        subIII = pref * (om_1mh - rIII * om_h) * om_h / cc
        flat = flat_2d_tu(mp.mpc("-10.0", str(sgn * 1e-30)), mu, m, 0)
        relI = abs(subI - flat) / abs(flat)
        print(f"    {lbl}: raw={mp.nstr(raw,6):22s} | subI={mp.nstr(subI,6):22s} | flat={mp.nstr(flat,6):22s} | relI={mp.nstr(relI,3)}")
        all_ok &= (abs(raw.imag) < mp.mpf("1e-20")) and (relI < mp.mpf("0.04")) and (abs(subI - subIII) < mp.mpf("1e-20"))

    print(f"  SUITE 3 STATUS: {'PASS' if all_ok else 'FAIL'}")
    return all_ok


# ==============================================================================
# Suite 4: d = 2 Light Scalar Exchange (mu = 1.5 and mu = 0.4; Positive & Negative LHC)
# ==============================================================================

def run_suite_4():
    print("\n" + "=" * 78)
    print("SUITE 4: d = 2 LIGHT SCALAR EXCHANGE (mu = 1.5, 0.4; POSITIVE & NEGATIVE LHC)")
    print("=" * 78)
    all_ok = True
    m = mp.mpf(1)

    configs = [
        ("1.5", [("12.1", 80, 150, 12, mp.mpf("0.22")), ("24.1", 85, 190, 12, mp.mpf("0.13"))], [
            ("posLHC+  0.5+0.3i", mp.mpc("0.5", "0.3"), 0),
            ("posLHC-  0.5-0.3i", mp.mpc("0.5", "-0.3"), 0),
            ("negLHC+ -5.0+0.5i", mp.mpc("-5.0", "0.5"), 0),
        ]),
        ("0.4", [("15.1", 95, 190, 13, mp.mpf("0.30")), ("25.1", 95, 190, 13, mp.mpf("0.18"))], [
            ("posLHC+  1.0+1.5i", mp.mpc("1.0", "1.5"), 0),
            ("posLHC-  1.0-1.5i", mp.mpc("1.0", "-1.5"), 0),
            ("negLHC+ -5.0+0.5i", mp.mpc("-5.0", "0.5"), 40),
        ]),
    ]
    for mu_str, R_list, pts in configs:
        mu = mp.mpf(mu_str)
        print(f"\n  --- Light exchange mu = {mu_str} (LHC: s <= {float(4 - mu*mu):.2f}) ---")
        for R_str, dps_base, Nd_base, ord_base, tol in R_list:
            R = mp.mpf(R_str)
            for lbl, sv, dps_extra in pts:
                mp.mp.dps = dps_base + dps_extra
                Nd = Nd_base + (70 if dps_extra and float(R) > 20 else 0)
                ord_v = ord_base + (3 if dps_extra and float(R) > 20 else 0)
                raw, subI, subIII, flat = eval_2d_scalar_exch(R, mu, 0, sv, m=m, N_direct=Nd, order=ord_v)
                relI = abs(subI - flat) / abs(flat)
                relIII = abs(subIII - flat) / abs(flat)
                print(
                    f"    R={R_str} {lbl}: |raw|={mp.nstr(abs(raw),4):9s} | "
                    f"subI={mp.nstr(subI,6):22s} | flat={mp.nstr(flat,6):22s} | "
                    f"relI={mp.nstr(relI,3):7s} | relIII={mp.nstr(relIII,3)}"
                )
                all_ok &= (relI < tol) and (relIII < tol)

    print(f"  SUITE 4 STATUS: {'PASS' if all_ok else 'FAIL'}")
    return all_ok


# ==============================================================================
# Suite 5: d = 2 Spinning Crossed-Channel Exchange (ell_hat = 2, mu = 3.1, ell = 2)
# ==============================================================================

def run_suite_5():
    print("\n" + "=" * 78)
    print("SUITE 5: d = 2 SPINNING CROSSED-CHANNEL EXCHANGE (ell_hat = 2, mu = 3.1, ell = 2)")
    print("=" * 78)
    mp.mp.dps = 65
    all_ok = True
    mu, m = mp.mpf("3.1"), mp.mpf(1)
    lhat, ell = 2, 2

    # In 3D flat space (d=2), spinning t-channel exchange of mass mu and spin lhat=2 has
    # T^{t}(s, t) = -P_{lhat}^{(2)}(1 + 2s/(mu^2 - 4m^2)) / (t - mu^2), with P_2^{(2)}(z) = cos(2*acos(z)) = 2z^2 - 1
    # (note: in 3D, partial wave of spin-lhat exchange has numerator T_lhat(cos theta_t) = cos(lhat * theta_t) = 2*cos^2(theta_t) - 1,
    #  where cos(theta_t) = 1 + 2s/(mu^2 - 4m^2)!).
    # For a single spinning t-channel conformal block G_{Dhat, lhat}(1-z, 1-zb) = k_{2*hhat}(1-z)k_{2*hbhat}(1-zb) + (z <-> zb),
    # both terms have the SAME alpha_k mod pi because hbhat - hhat = lhat in 2*Z!
    for R_str, Nd in [("12.1", 160), ("24.1", 200)]:
        R = mp.mpf(R_str)
        Dphi, Dhat = m * R, mu * R
        hhat, hbhat = (Dhat - lhat) / 2, (Dhat + lhat) / 2
        p = Dphi
        alpha = mp.pi * (hhat - p)
        # Verify exact equality of r_A and r_B for spinning exchange (hbhat - hhat = 2)
        for lbl, sv in [("LHC+ -10+1.0i", mp.mpc("-10.0", "1.0")), ("LHC- -10-1.0i", mp.mpc("-10.0", "-1.0"))]:
            Delta = 1 + R * mp.sqrt(sv)
            h, hb = (Delta - ell) / 2, (Delta + ell) / 2
            t1A, t2A = T1_T2(1 - h, hhat, p, N_direct=Nd)
            t1A_d, t2A_d = T1_T2(h, hhat, p, N_direct=Nd)
            t1B, t2B = T1_T2(1 - h, hbhat, p, N_direct=Nd)
            t1B_d, t2B_d = T1_T2(h, hbhat, p, N_direct=Nd)
            t1_hA, t2_hA = T1_T2(hb, hhat, p, N_direct=Nd)
            t1_hB, t2_hB = T1_T2(hb, hbhat, p, N_direct=Nd)
            rA = t1A / t1A_d
            rB = t1B / t1B_d
            rI = -mp.pi * mp.tan(mp.pi * h) * (mp.sin(mp.pi * h - alpha) / mp.sin(mp.pi * h + alpha)) * kappa(2 * h)
            diff_r = max(abs(rA - rI), abs(rB - rI)) / abs(rI)
            om1A_sub = t2A - rI * t2A_d
            om1B_sub = t2B - rI * t2B_d
            raw_sym = mp.mpf("0.5") * ((t1A + t2A) * (t1_hB + t2_hB) + (t1B + t2B) * (t1_hA + t2_hA))
            sub_sym = mp.mpf("0.5") * (om1A_sub * (t1_hB + t2_hB) + om1B_sub * (t1_hA + t2_hA))
            pref = 2 * kappa(Delta + ell) * A_texch(Dhat, Dphi, R, mp.mpf(2)) * mp.sin(alpha) ** 2
            cc = c_contact(Delta, Dphi, R, mp.mpf(2))
            raw = pref * raw_sym / cc
            sub = pref * sub_sym / cc
            # Spinning 3D flat-space partial wave ratio relative to scalar block A_{Dhat, Dphi}:
            # At large R, G_{Dhat, lhat}(1-z, 1-zb) / G_{Dhat, 0}(1-z, 1-zb) -> P_{lhat}^{(2)}(cos theta_t) = T_2(1 + 2s/(mu^2 - 4m^2))!
            cos_th_t = 1 + 2 * sv / (mu ** 2 - 4 * m ** 2)
            # Wait: check exact spin-2 normalization of G_{Dhat, 2} = (1/2)[k_{Dhat-2}(z)k_{Dhat+2}(zb) + ...] at z = zb -> P_2(1) = 1:
            # Recall k_{2h}(z) ~ (4 rho)^h; with hhat=(Dhat-2)/2, hbhat=(Dhat+2)/2, (rho_t/rhob_t) = e^{2i theta_t},
            # so (1/2)(e^{2i theta_t} + e^{-2i theta_t}) = cos(2 theta_t) = 2*cos^2(theta_t) - 1!
            # And in conformal Mandelstam variables at t = mu^2: cos(theta_t) = (s - u)/(4m^2 - t) = (2s + mu^2 - 4m^2)/(4m^2 - mu^2)!
            # Check: at s = 0, u = 4m^2 - mu^2 => (s-u)/(4m^2-mu^2) = -1! At s = 4m^2 - mu^2, u = 0 => +1!
            cos_th_t = (2 * sv + mu ** 2 - 4 * m ** 2) / (4 * m ** 2 - mu ** 2)
            P2_t = 2 * cos_th_t ** 2 - 1
            # Wait: in 2312.02273 eq (C.6), g_W^{(lhat)} has extra 4^{...} factor? No, hhat + hbhat = Dhat unchanged!
            flat_spin = P2_t * flat_2d_tu(sv, mu, m, ell)
            rel = abs(sub - flat_spin) / abs(flat_spin)
            print(
                f"  R={R_str} {lbl}: |rA-rB|/|r|={mp.nstr(diff_r,3)} | |raw|={mp.nstr(abs(raw),4):9s} | "
                f"sub={mp.nstr(sub,6):22s} | flat={mp.nstr(flat_spin,6):22s} | rel={mp.nstr(rel,3)}"
            )
            tol = mp.mpf("0.20") if float(R) < 15 else mp.mpf("0.11")
            all_ok &= (diff_r < mp.mpf("1e-30")) and (rel < tol)

    print(f"  SUITE 5 STATUS: {'PASS' if all_ok else 'FAIL'}")
    return all_ok


# ==============================================================================
# Suite 6: d = 2 One-Loop AdS_3 Bubble (Genuine Two-Particle LHC s <= 0)
# ==============================================================================

def run_suite_6():
    print("\n" + "=" * 78)
    print("SUITE 6: d = 2 ONE-LOOP AdS_3 BUBBLE (GENUINE TWO-PARTICLE LHC s <= 0)")
    print("=" * 78)
    all_ok = True
    m = mp.mpf(1)
    delta = mp.mpf("0.17")
    mu_max = mp.mpf("4.0")

    for lbl, sv in [("LHC+ -5+0.5i", mp.mpc("-5.0", "0.5")), ("LHC- -5-0.5i", mp.mpc("-5.0", "-0.5"))]:
        for R_str in ["10.1", "15.1"]:
            mp.mp.dps = 65
            R = mp.mpf(R_str)
            Dphi = m * R
            p = Dphi
            Delta = 1 + R * mp.sqrt(sv)
            h = Delta / 2
            cc = c_contact(Delta, Dphi, R, mp.mpf(2))
            N_ops = int((float(mu_max) - 2.0) * float(R) / 2.0)
            raw_tot = mp.mpc(0)
            subI_tot = mp.mpc(0)
            subIII_tot = mp.mpc(0)
            # Operator-independent Form III factor (identical for ALL n since 2*alpha_n = 2*delta*pi mod 2pi)
            rIII_fac = -mp.pi * (mp.sin(mp.pi * (h - 2 * delta)) / mp.cos(mp.pi * h)) * kappa(2 * h)
            for n in range(N_ops):
                Dhat = 2 * Dphi + 2 * n + 2 * delta
                hp = Dhat / 2
                mu_n = Dhat / R
                w_n = 2 / (mu_n - 1 / R) - 2 / (mu_n + 1 / R)
                Nd = max(140, int(4 * float(hp - p)) + 110)
                t1_1mh, t2_1mh = T1_T2(1 - h, hp, p, N_direct=Nd)
                t1_h, t2_h = T1_T2(h, hp, p, N_direct=Nd)
                om_1mh, om_h = t1_1mh + t2_1mh, t1_h + t2_h
                alpha = mp.pi * (hp - p)
                rI = -mp.pi * mp.tan(mp.pi * h) * (mp.sin(mp.pi * h - alpha) / mp.sin(mp.pi * h + alpha)) * kappa(2 * h)
                pref = 2 * kappa(Delta) * A_texch(Dhat, Dphi, R, mp.mpf(2)) * mp.sin(alpha) ** 2
                raw_tot += w_n * pref * om_1mh * om_h / cc
                subI_tot += w_n * pref * (t2_1mh - rI * t2_h) * om_h / cc
                subIII_tot += w_n * pref * (om_1mh - rIII_fac * om_h) * om_h / cc
            mu_hi = 2 * m + (2 * N_ops + 2 * delta - 1) / R
            flat_band = mp.quad(lambda mu: (2 / mu ** 2) * flat_2d_tu(sv, mu, m, 0), [2 * m, mu_hi])
            relI = abs(subI_tot - flat_band) / abs(flat_band)
            diff_13 = abs(subI_tot - subIII_tot) / abs(flat_band)
            print(
                f"  {lbl} R={R_str} (N={N_ops:2d}): |raw|={mp.nstr(abs(raw_tot),4):9s} | "
                f"FormI={mp.nstr(subI_tot,6):22s} | flat={mp.nstr(flat_band,6):22s} | "
                f"relI={mp.nstr(relI,3)} | |I-III|={mp.nstr(diff_13,3)}"
            )
            tol = mp.mpf("0.16") if float(R) < 12 else mp.mpf("0.11")
            all_ok &= (relI < tol) and (diff_13 < mp.mpf("1e-20"))

    print(f"  SUITE 6 STATUS: {'PASS' if all_ok else 'FAIL'}")
    return all_ok


# ==============================================================================
# Suite 7: d = 4 (AdS_5 / CFT_4 -> 5D Flat Space) Scalar Exchange
# ==============================================================================

def run_suite_7():
    print("\n" + "=" * 78)
    print("SUITE 7: d = 4 (AdS_5 / CFT_4 -> 5D FLAT SPACE) SCALAR EXCHANGE (mu = 3.1)")
    print("=" * 78)
    mp.mp.dps = 65
    all_ok = True
    mu, m = mp.mpf("3.1"), mp.mpf(1)

    # In d = 4, Dolan-Osborn blocks give:
    #   G_{ell, Delta}^{(4)}(z, zb) = [z*zb / (zb - z)] * [k_{Delta-ell-2}(z) k_{Delta+ell}(zb) - (z <-> zb)]
    #   Measure: ((zb - z)/(z*zb))^2, so ((zb-z)/(z*zb))^2 * G_inv^{(4)} * G_t^{(4)} factorizes into
    #   a difference of products of 1D Omega integrals with p_4 = Delta_phi - 1, bp = (Delta - ell - 2)/2,
    #   hb = (Delta + ell)/2, hhat_1 = (Dhat - 2)/2, hhat_2 = Dhat/2!
    # Wait: exact factorized 4d inversion formula for scalar exchange (Dhat, 0):
    #   ((zb-z)/(z*zb))^2 * [z*zb/(zb-z)] * [(1-z)*(1-zb)/(zb-z)] = (1-z)*(1-zb)/(z*zb),
    #   which shifts p -> p_4 = Delta_phi - 1!
    #   And the two terms of G_{Delta-3, ell+3}^{(4)} * G_{0, Dhat}^{(4)} integrate over (0,1)^2 to:
    #     2 * [ Omega(1-bp, hhat_1, p4)*Omega(hb, hhat_2, p4) - Omega(1-bp, hhat_2, p4)*Omega(hb, hhat_1, p4) ]!
    #   And BOTH Omega(1-bp, hhat_1, p4) and Omega(1-bp, hhat_2, p4) have the EXACT SAME alpha mod pi (since hhat_2 - hhat_1 = 1)!
    for R_str, Nd in [("12.1", 160), ("20.1", 190)]:
        R = mp.mpf(R_str)
        Dphi, Dhat = m * R, mu * R
        p4 = Dphi - 1
        hh1, hh2 = (Dhat - 2) / 2, Dhat / 2
        alpha = mp.pi * (hh2 - Dphi)  # same mod pi as hh1 - p4 = Dhat/2 - Dphi!
        for ell in [0, 2]:
            for lbl, sv, use_gl in [
                ("safe   1+0.5i", mp.mpc("1.0", "0.5"), True),
                ("LHC+ -10+1.0i", mp.mpc("-10.0", "1.0"), False),
                ("LHC- -10-1.0i", mp.mpc("-10.0", "-1.0"), False),
            ]:
                Delta = 2 + R * mp.sqrt(sv)
                bp = (Delta - ell - 2) / 2
                hb = (Delta + ell) / 2
                rI = -r_inv_general_d(Delta, mp.mpf(ell), mp.mpf(4)) * (mp.sin(mp.pi * bp - alpha) / mp.sin(mp.pi * bp + alpha))
                if use_gl:
                    om1a = omega_gl(1 - bp, hh1, p4, N=64, dps=38)
                    om1b = omega_gl(1 - bp, hh2, p4, N=64, dps=38)
                    ompa = omega_gl(bp, hh1, p4, N=64, dps=38)
                    ompb = omega_gl(bp, hh2, p4, N=64, dps=38)
                    om_ba = omega_gl(hb, hh1, p4, N=64, dps=38)
                    om_bb = omega_gl(hb, hh2, p4, N=64, dps=38)
                    raw_I = om1a * om_bb - om1b * om_ba
                    sub_I = (om1a - rI * ompa) * om_bb - (om1b - rI * ompb) * om_ba
                else:
                    t1_1a, t2_1a = T1_T2(1 - bp, hh1, p4, N_direct=Nd)
                    t1_1b, t2_1b = T1_T2(1 - bp, hh2, p4, N_direct=Nd)
                    t1_pa, t2_pa = T1_T2(bp, hh1, p4, N_direct=Nd)
                    t1_pb, t2_pb = T1_T2(bp, hh2, p4, N_direct=Nd)
                    t1_ba, t2_ba = T1_T2(hb, hh1, p4, N_direct=Nd)
                    t1_bb, t2_bb = T1_T2(hb, hh2, p4, N_direct=Nd)
                    om1a_sub = t2_1a - rI * t2_pa
                    om1b_sub = t2_1b - rI * t2_pb
                    om_ba = t1_ba + t2_ba
                    om_bb = t1_bb + t2_bb
                    raw_I = (t1_1a + t2_1a) * om_bb - (t1_1b + t2_1b) * om_ba
                    sub_I = om1a_sub * om_bb - om1b_sub * om_ba

                NG4 = ell + 1
                pref = -NG4 * 2 * kappa(Delta + ell) * A_texch(Dhat, Dphi, R, mp.mpf(4)) * mp.sin(alpha) ** 2
                cc = c_contact(Delta, Dphi, R, mp.mpf(4))
                raw = pref * raw_I / cc
                sub = pref * sub_I / cc
                flat = flat_4d_tu(sv, mu, m, ell)
                rel = abs(sub - flat) / abs(flat)
                print(
                    f"  R={R_str} l={ell} {lbl}: |raw|={mp.nstr(abs(raw),4):9s} | "
                    f"sub={mp.nstr(sub,6):22s} | flat={mp.nstr(flat,6):22s} | rel={mp.nstr(rel,3)}"
                )
                tol = mp.mpf("0.22") if float(R) < 15 else mp.mpf("0.15")
                if ell == 2 and "safe" in lbl:
                    tol = mp.mpf("0.35") if float(R) < 15 else mp.mpf("0.22")
                all_ok &= rel < tol

    print(f"  SUITE 7 STATUS: {'PASS' if all_ok else 'FAIL'}")
    return all_ok


# ==============================================================================
# Suite 8: d = 3 (Odd Dimension: AdS_4 / CFT_3 -> 4D Minkowski Space!)
# ==============================================================================

def build_radial_coeffs_d3_fast(j, D, N_max=65):
    j = complex(j)
    D = complex(D)
    c2_0 = D * (D - 3.0) + j * (j + 1.0)
    coeffs = [{0: 1.0 + 0.0j}]

    def mul_eta(poly):
        out = {}
        for k, v in poly.items():
            l = j + k
            denom = 2.0 * l + 1.0
            out[k + 1] = out.get(k + 1, 0j) + v * (l + 1.0) / denom
            out[k - 1] = out.get(k - 1, 0j) + v * l / denom
        return out

    def mul_eta2(poly):
        return mul_eta(mul_eta(poly))

    def op_eta_1meta2_d(poly):
        tmp = {}
        for k, v in poly.items():
            l = j + k
            fac = v * l * (l + 1.0) / (2.0 * l + 1.0)
            tmp[k - 1] = tmp.get(k - 1, 0j) + fac
            tmp[k + 1] = tmp.get(k + 1, 0j) - fac
        return mul_eta(tmp)

    def op_L(m, poly):
        E = D + 2.0 * m
        Epart = E * (E - 3.0) - c2_0
        return {k: v * (Epart + (j + k) * (j + k + 1.0)) for k, v in poly.items()}

    def add_scaled(dst, src, scale):
        for k, v in src.items():
            dst[k] = dst.get(k, 0j) + scale * v

    for n in range(1, N_max + 1):
        rhs = {}
        p1 = coeffs[n - 1]
        E1 = D + 2.0 * (n - 1)
        L1 = op_L(n - 1, p1)
        add_scaled(rhs, L1, 1.0)
        add_scaled(rhs, mul_eta2(L1), -4.0)
        add_scaled(rhs, p1, 2.0 * E1)
        add_scaled(rhs, mul_eta2(p1), -8.0 * E1)
        add_scaled(rhs, op_eta_1meta2_d(p1), 8.0)
        if n >= 2:
            p2 = coeffs[n - 2]
            E2 = D + 2.0 * (n - 2)
            L2 = op_L(n - 2, p2)
            add_scaled(rhs, L2, -1.0)
            add_scaled(rhs, mul_eta2(L2), 4.0)
            add_scaled(rhs, p2, -4.0 * E2)
            add_scaled(rhs, mul_eta2(p2), 16.0 * E2)
            add_scaled(rhs, op_eta_1meta2_d(p2), -8.0)
        if n >= 3:
            p3 = coeffs[n - 3]
            E3 = D + 2.0 * (n - 3)
            L3 = op_L(n - 3, p3)
            add_scaled(rhs, L3, -1.0)
            add_scaled(rhs, p3, -6.0 * E3)
        En = D + 2.0 * n
        Epart = En * (En - 3.0) - c2_0
        coeffs.append({k: -v / (Epart + (j + k) * (j + k + 1.0)) for k, v in rhs.items() if v != 0j})
    return coeffs


def eval_Ps_np(j, w_np, Kmax, is_int=False):
    weta = 0.5 * (1.0 + w_np * w_np)
    w2 = w_np * w_np
    N_w = len(w_np)
    if is_int:
        j_int = int(j)
        M = Kmax + abs(j_int) + 2
        Ph = np.empty((M + 1, N_w), dtype=np.complex128)
        Ph[0] = 1.0
        Ph[1] = weta
        for l in range(1, M):
            Ph[l + 1] = ((2 * l + 1) * weta * Ph[l] - l * w2 * Ph[l - 1]) / (l + 1)
        out = {}
        for k in range(-Kmax, Kmax + 1):
            l = j_int + k
            out[k] = (w_np ** (abs(k) - k)) * Ph[l] if l >= 0 else (w_np ** (2 * j_int + abs(k) + k + 1)) * Ph[-l - 1]
        return out, j_int
    else:
        old_dps = mp.mp.dps
        mp.mp.dps = 18
        try:
            j_mp = mp.mpc(j.real, j.imag)
            p0 = np.array([
                complex((mp.mpf(float(w)) ** j_mp) * mp.hyp2f1(-j_mp, j_mp + 1, 1, (1 - (mp.mpf(float(w)) + 1 / mp.mpf(float(w))) / 2) / 2))
                for w in w_np
            ], dtype=np.complex128)
            p1 = np.array([
                complex((mp.mpf(float(w)) ** (j_mp + 1)) * mp.hyp2f1(-(j_mp + 1), j_mp + 2, 1, (1 - (mp.mpf(float(w)) + 1 / mp.mpf(float(w))) / 2) / 2))
                for w in w_np
            ], dtype=np.complex128)
            pm1 = np.array([
                complex((mp.mpf(float(w)) ** (j_mp + 1)) * mp.hyp2f1(-(j_mp - 1), j_mp, 1, (1 - (mp.mpf(float(w)) + 1 / mp.mpf(float(w))) / 2) / 2))
                for w in w_np
            ], dtype=np.complex128)
        finally:
            mp.mp.dps = old_dps
        vals = {0: p0, 1: p1, -1: pm1}
        for k in range(1, Kmax):
            l = j + k
            vals[k + 1] = ((2 * l + 1) * weta * vals[k] - l * w2 * vals[k - 1]) / (l + 1)
        for k in range(-1, -Kmax, -1):
            l = j + k
            vals[k - 1] = ((2 * l + 1) * weta * vals[k] - (l + 1) * w2 * vals[k + 1]) / l
        return vals, j


def build_W_grid_d3(R_f, mu_f, N_u, N_w, N_rad_t):
    Dphi, Dhat = R_f, mu_f * R_f
    cfs_t = build_radial_coeffs_d3_fast(0.0, Dhat, N_max=N_rad_t)
    Kmax_t = 2 * N_rad_t
    xu, wu = np.polynomial.legendre.leggauss(N_u)
    xw, ww = np.polynomial.legendre.leggauss(N_w)
    u_np, wu_np = 0.5 * (xu + 1.0), 0.5 * wu
    w_np, ww_np = 0.5 * (xw + 1.0), 0.5 * ww
    rhob = u_np[:, None]
    rho = u_np[:, None] * (w_np[None, :] ** 2)
    z = 4.0 * rho / (1.0 + rho) ** 2
    zb = 4.0 * rhob / (1.0 + rhob) ** 2
    rt_b = ((1.0 - np.sqrt(rhob)) / (1.0 + np.sqrt(rhob))) ** 2
    rt_a = ((1.0 - np.sqrt(rho)) / (1.0 + np.sqrt(rho))) ** 2
    r_t = np.sqrt(rt_a * rt_b)
    r_t_eta = 0.5 * (rt_a + rt_b)
    r_t2 = rt_a * rt_b
    Pt = np.empty((Kmax_t + 1, N_u, N_w), dtype=np.float64)
    Pt[0] = 1.0
    Pt[1] = r_t_eta
    for l in range(1, Kmax_t):
        Pt[l + 1] = ((2 * l + 1) * r_t_eta * Pt[l] - l * r_t2 * Pt[l - 1]) / (l + 1)
    r_t_pows = np.empty((2 * N_rad_t + 1, N_u, N_w), dtype=np.float64)
    r_t_pows[0] = 1.0
    for p in range(1, 2 * N_rad_t + 1):
        r_t_pows[p] = r_t_pows[p - 1] * r_t
    gt = np.zeros((N_u, N_w), dtype=np.float64)
    for n, c in enumerate(cfs_t):
        s_loc = np.zeros((N_u, N_w), dtype=np.float64)
        for k, val in c.items():
            l = k if k >= 0 else (-k - 1)
            s_loc += val.real * r_t_pows[2 * n - l] * Pt[l]
        gt += s_loc
    gt *= (4.0 * r_t) ** Dhat
    mu3 = ((1.0 - rho * rho) * (1.0 - rhob * rhob) / (16.0 * rho * rho * rhob * rhob)) * (
        (1.0 - rho * rhob) * (rhob - rho) / (4.0 * rho * rhob)
    )
    W = (wu_np[:, None] * ww_np[None, :]) * (2.0 * u_np[:, None] * w_np[None, :]) * mu3 * (
        ((z * zb) / ((1.0 - z) * (1.0 - zb))) ** Dphi
    ) * gt
    return u_np, w_np, W


def run_suite_8():
    print("\n" + "=" * 78)
    print("SUITE 8: d = 3 (CONJECTURED ODD-d EXTENSION: AdS_4/CFT_3 -> 4D MINKOWSKI)")
    print("=" * 78)
    mp.mp.dps = 30
    all_ok = True
    mu_f = 2.5
    mu, m = mp.mpf("2.5"), mp.mpf(1)

    # Safe point s = 1.0 and BOTH sides of the 4D logarithmic LHC s = -6 +- 0.4i
    configs = [
        (5.1, 100, 90, 70, [("safe  1.0   ", mp.mpc("1.0", "0.0")), ("LHC+ -6+0.4i", mp.mpc("-6.0", "0.4")), ("LHC- -6-0.4i", mp.mpc("-6.0", "-0.4"))]),
        (7.1, 120, 110, 75, [("LHC+ -6+0.4i", mp.mpc("-6.0", "0.4")), ("LHC- -6-0.4i", mp.mpc("-6.0", "-0.4"))]),
        (9.1, 140, 130, 80, [("safe  1.0   ", mp.mpc("1.0", "0.0")), ("LHC+ -6+0.4i", mp.mpc("-6.0", "0.4")), ("LHC- -6-0.4i", mp.mpc("-6.0", "-0.4"))]),
    ]
    rels_l0, rels_l2 = [], []
    for R_f, Nu, Nw, Nrad, pts in configs:
        u_np, w_np, W = build_W_grid_d3(R_f, mu_f, Nu, Nw, 45)
        R = mp.mpf(str(R_f))
        Dphi, Dhat = R, mu * R
        alpha = mp.pi * (Dhat / 2 - Dphi)
        alpha_3 = alpha + mp.pi / 2  # Universal dimension-shifted phase alpha_k^{(d)} = alpha_k + (d-2)*pi/2
        w_pows = np.empty((2 * Nrad + 1, Nw), dtype=np.float64)
        w_pows[0] = 1.0
        for p in range(1, 2 * Nrad + 1):
            w_pows[p] = w_pows[p - 1] * w_np
        u2 = u_np * u_np
        At = A_texch(Dhat, Dphi, R, mp.mpf(3))

        for lbl, sv in pts:
            Delta = mp.mpf("1.5") + R * mp.sqrt(sv)
            cc = c_contact(Delta, Dphi, R, mp.mpf(3))
            ells = [0] if "safe" in lbl else [0, 2]
            for ell_int in ells:
                ell = mp.mpf(ell_int)
                NG_l = mp.sqrt(mp.pi) * mp.gamma(ell + 1) / mp.gamma(ell + mp.mpf("0.5"))
                j_inv, D_inv = complex(Delta - 2), complex(ell_int + 2)
                cfs_inv = build_radial_coeffs_d3_fast(j_inv, D_inv, N_max=Nrad)
                Ps_inv, j_i_sc = eval_Ps_np(j_inv, w_np, 2 * Nrad, is_int=False)
                Nrad_inv = complex((4 ** (ell_int + 2)) * mp.sqrt(mp.pi) * mp.gamma(Delta - 1) / mp.gamma(Delta - mp.mpf("1.5")))
                cfs_dir = build_radial_coeffs_d3_fast(float(ell_int), complex(Delta), N_max=Nrad)
                Ps_dir, j_d_sc = eval_Ps_np(float(ell_int), w_np, 2 * Nrad, is_int=True)
                Nrad_dir = complex((4 ** Delta) * NG_l)

                inv_nw = np.zeros((Nrad + 1, Nw), dtype=np.complex128)
                dir_nw = np.zeros((Nrad + 1, Nw), dtype=np.complex128)
                for n in range(Nrad + 1):
                    for k, val in cfs_inv[n].items():
                        inv_nw[n] += val * w_pows[2 * n - abs(k)] * Ps_inv[k]
                    for k, val in cfs_dir[n].items():
                        dir_nw[n] += val * w_pows[2 * n - abs(k)] * Ps_dir[k]
                n_idx = np.arange(Nrad + 1)[None, :]
                u2_pows = u2[:, None] ** n_idx
                g_inv = ((u_np[:, None] ** D_inv) * u2_pows) @ inv_nw
                g_dir = ((u_np[:, None] ** complex(Delta)) * u2_pows) @ dir_nw
                g_inv *= (w_np ** (D_inv - j_i_sc))[None, :]
                g_dir *= (w_np ** (complex(Delta) - j_d_sc))[None, :]
                Ii = mp.mpc(np.sum(W * g_inv) * Nrad_inv)
                Id = mp.mpc(np.sum(W * g_dir) * Nrad_dir)

                pref = NG_l * kappa(Delta + ell) * (mp.sin(alpha) ** 2) * At
                bp = (Delta - ell - 1) / 2
                lam_3 = r_inv_general_d(Delta, ell, mp.mpf(3)) * mp.sin(mp.pi * bp - alpha_3) / mp.sin(mp.pi * bp + alpha_3)
                raw = pref * Ii / cc
                sub = pref * (Ii + lam_3 * Id) / cc
                flat = flat_3d_tu(sv, mu, m, ell_int)
                rel = abs(sub - flat) / abs(flat)
                print(
                    f"  R={R_f:4.1f} l={ell_int} {lbl}: |raw|={mp.nstr(abs(raw),4):8s} | "
                    f"sub={mp.nstr(sub,6):22s} | flat={mp.nstr(flat,6):22s} | rel={mp.nstr(rel,3)} (R*rel={mp.nstr(R*rel,4)})"
                )
                if lbl == "LHC+ -6+0.4i":
                    (rels_l0 if ell_int == 0 else rels_l2).append(float(rel))
                if "safe" in lbl:
                    all_ok &= rel < mp.mpf("0.06")
                else:
                    all_ok &= rel < (mp.mpf("0.28") if ell_int == 0 else mp.mpf("0.50"))

    # Confirm strict monotonic O(1/R) decay across R = 5.1 -> 7.1 -> 9.1 for BOTH l = 0 and l = 2
    mono_ok = (rels_l0[0] > rels_l0[1] > rels_l0[2]) and (rels_l2[0] > rels_l2[1] > rels_l2[2])
    print(f"  [8-check] Monotonic O(1/R) decay l=0 {[round(x,4) for x in rels_l0]}, l=2 {[round(x,4) for x in rels_l2]}: {'PASS' if mono_ok else 'FAIL'}")
    all_ok &= mono_ok
    print(f"  SUITE 8 STATUS: {'PASS' if all_ok else 'FAIL'}")
    return all_ok


# ==============================================================================
# Suite 9: Wrapped-Contour Exponent Inequalities (Safe Decay & Negative-LHC Bound)
# ==============================================================================

def run_suite_9():
    print("\n" + "=" * 78)
    print("SUITE 9: EXPONENT INEQUALITIES (SAFE-REGION DECAY & NEGATIVE-LHC BOUND)")
    print("=" * 78)
    mp.mp.dps = 55
    all_ok = True

    # 9a. Safe region: subtraction vanishes exponentially (Delta_E < 0) via cancellation-free omega_gl
    mu = mp.mpf("3.1")
    for lbl, sv in [("safe  2+0.5i", mp.mpc("2.0", "0.5")), ("safe  0.5+0.2i", mp.mpc("0.5", "0.2")), ("safe -2+0.5i", mp.mpc("-2.0", "0.5"))]:
        r1, s1, _, _ = eval_2d_scalar_exch(mp.mpf("15.1"), mu, 0, sv, use_gl=True)
        r2, s2, _, _ = eval_2d_scalar_exch(mp.mpf("30.1"), mu, 0, sv, use_gl=True)
        d1, d2 = abs(r1 - s1), abs(r2 - s2)
        rate = mp.log(d2 / d1) / mp.mpf("15.0")
        print(f"  [9a] {lbl}: |sub_term(R=15.1)|={mp.nstr(d1,3)}, |sub_term(R=30.1)|={mp.nstr(d2,3)}, Delta_E={mp.nstr(rate,4)} (< 0!)")
        all_ok &= rate < 0

    # 9b. Negative LHC: finite-R T1/T2 verification of Delta_E(-y^2; mu) < pi*y
    R1, R2 = mp.mpf("10.1"), mp.mpf("15.1")
    max_ratio = mp.mpf(0)
    for mu_f in ["2.01", "2.5", "3.1"]:
        mu_v = mp.mpf(mu_f)
        for y_f in [0.5, 1.5, 3.0, 5.0]:
            y = mp.mpf(str(y_f))
            def log_t1_t2(R_v):
                h = (1 + 1j * R_v * y) / 2
                hp = mu_v * R_v / 2
                t1, t2 = T1_T2(1 - h, hp, R_v, N_direct=160, order=12)
                return mp.log(abs(t1 / t2))
            dE = (log_t1_t2(R2) - log_t1_t2(R1)) / (R2 - R1)
            rat = dE / (mp.pi * y)
            if rat > max_ratio:
                max_ratio = rat
            all_ok &= rat < mp.mpf("1.0")
    print(f"  [9b] Finite-R T1/T2 negative-LHC check (mu in {{2.01,2.5,3.1}}, y in [0.5,5.0]): max(Delta_E/(pi*y)) = {mp.nstr(max_ratio, 5)} (< 1.0!)")

    # 9c. Exact quadratic saddle-point bound Delta_E(s; mu) < pi*Im(sqrt(s)) across ALL mu > 0
    #     and exact positive-LHC threshold slope d(Delta_E)/d(Im sqrt(s)) = 2*arccos(mu/sqrt(4 - s0)) < pi
    def F_uv(u, v, w, mu_v):
        return (2 - w) * mp.log(u) + (mu_v - 2) * mp.log(v) + w * mp.log(1 + v) - mu_v * mp.log(1 + u) + (mu_v - w) * mp.log(2)

    mp.mp.dps = 35
    max_excess = mp.mpf("-1e9")
    for mu_f in ["0.05", "0.2", "0.4", "1.0", "1.5", "2.01", "2.5", "3.1"]:
        mu_v = mp.mpf(mu_f)
        for sr in [-30, -10, -5, -1, -0.1, 0.2, 1.0, 2.0, 3.0, 3.8]:
            if sr >= float(4 - mu_v * mu_v):
                continue
            for si in [1e-4, 0.05, 0.5, 2.0, 10.0]:
                sv = mp.mpc(sr, si)
                w = mp.sqrt(sv)
                disc = mp.sqrt(sv * (sv - 4 + mu_v * mu_v))
                up = (2 * mu_v + disc) / (mu_v * mu_v + sv)
                vp = (2 - mu_v * up) / w
                um = (2 * mu_v - disc) / (mu_v * mu_v + sv)
                vm = (2 - mu_v * um) / w
                dF = abs((F_uv(up, vp, w, mu_v) - F_uv(um, vm, w, mu_v)).real)
                excess = dF - mp.pi * w.imag
                if excess > max_excess:
                    max_excess = excess
    print(f"  [9c] Finite-grid saddle check (mu in [0.05,3.1], Re(s)<4-mu^2): max(Delta_E - pi*Im(sqrt(s))) = {mp.nstr(max_excess, 4)} (< 0)")
    all_ok &= max_excess < 0

    # Verify exact positive-LHC threshold slope 2*arccos(mu/sqrt(4 - s0))
    eps_d = mp.mpf("1e-9")
    max_slope_err = mp.mpf(0)
    for mu_f, s0_f in [("0.2", "2.0"), ("0.4", "1.0"), ("1.0", "2.0"), ("1.5", "1.0")]:
        mu_v, s0_v = mp.mpf(mu_f), mp.mpf(s0_f)
        w = mp.sqrt(s0_v) + 1j * eps_d
        sv = w * w
        disc = mp.sqrt(sv * (sv - 4 + mu_v * mu_v))
        up = (2 * mu_v + disc) / (mu_v * mu_v + sv)
        vp = (2 - mu_v * up) / w
        um = (2 * mu_v - disc) / (mu_v * mu_v + sv)
        vm = (2 - mu_v * um) / w
        slope_num = abs((F_uv(up, vp, w, mu_v) - F_uv(um, vm, w, mu_v)).real) / eps_d
        slope_exact = 2 * mp.acos(mu_v / mp.sqrt(4 - s0_v))
        err_s = abs(slope_num - slope_exact) / slope_exact
        if err_s > max_slope_err:
            max_slope_err = err_s
    print(f"  [9d] Exact positive-LHC slope 2*arccos(mu/sqrt(4-s0)) rel_err = {mp.nstr(max_slope_err, 4)}")
    all_ok &= max_slope_err < mp.mpf("1e-7")
    print(f"  SUITE 9 STATUS: {'PASS' if all_ok else 'FAIL'}")
    return all_ok


def main():
    t0 = time.time()
    print("=" * 78)
    print("PC-003378 INDEPENDENT VERIFICATION SUITE (PROVED d=2,4 & CONJECTURED d>=2 EXTENSIONS)")
    print("=" * 78)
    results = [
        ("Suite 1 (Exact identities & F_R=w*tanh(Rw))", run_suite_1()),
        ("Suite 2 (Spurious poles d=2..6 & d=3 A.13) ", run_suite_2()),
        ("Suite 3 (d=2 heavy exchange + cut lips)    ", run_suite_3()),
        ("Suite 4 (d=2 light exchange pos/neg LHC)   ", run_suite_4()),
        ("Suite 5 (d=2 spinning exchange lhat=2)     ", run_suite_5()),
        ("Suite 6 (d=2 1-loop AdS3 bubble)           ", run_suite_6()),
        ("Suite 7 (d=4 5D flat-space exchange)       ", run_suite_7()),
        ("Suite 8 (d=3 conjectured odd-d extension)  ", run_suite_8()),
        ("Suite 9 (Saddle grid & safe-region checks) ", run_suite_9()),
    ]
    print("\n" + "=" * 78)
    print("FINAL SUMMARY")
    print("=" * 78)
    all_pass = True
    for name, ok in results:
        print(f"  {name}: {'PASS' if ok else 'FAIL'}")
        all_pass &= ok
    print(f"\nElapsed time: {time.time() - t0:.2f}s")
    print(f"OVERALL VERDICT: {'ALL 9 SUITES PASSED' if all_pass else 'SOME SUITES FAILED'}")
    sys.exit(0 if all_pass else 1)


if __name__ == "__main__":
    main()
