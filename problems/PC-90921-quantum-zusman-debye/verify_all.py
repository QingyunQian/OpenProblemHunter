#!/usr/bin/env python3
"""
Independent self-contained verification suite for PC-90921:
  - Part 1 (complete): O(ell^{-1}) convergence to g_2(chi, bbar), exact chi -> 0+
    anomalous chi^{1/3} law in C_1, exact chi -> inf asymptotic law in C_1 for all
    bbar in (-1, 1), and Brownian-oscillator -> Debye O(Omega^2/gamma^2) cross-check.
  - Part 2 (partial): exact limiting 2n-bounce action F_{2n,A} and O(ell^{-1})
    convergence for all n >= 2, exact all-n, all-bbar 2x2 block-circulant large-chi
    asymptotic formula, leading-series radius 1/R(bbar), exponential non-geometric
    growth g_3/g_2^2 -> inf, finite-barrier n=3 benchmark (1.28 +/- 0.01 at x=1, ell=60),
    n=3 and n=4 IS-MC verification, Doob / Lindquist-Picci Matsubara spectral-density
    obstruction check and the A_{tau,tau} piece of k_{4B}/k_2.
"""
import math
import time
import numpy as np
from scipy import integrate, special

ZETA3 = 1.2020569031595942854
EULER_GAMMA = 0.5772156649015328606

# 48-point Gauss-Legendre on [0, 38] for Li_3(z) = (1/2) int_0^inf s^2 z e^{-s}/(1 - z e^{-s}) ds
_GL48_X, _GL48_W = np.polynomial.legendre.leggauss(48)
_S48 = 19.0 * (_GL48_X + 1.0)
_WS48 = 19.0 * _GL48_W
_S2_EXP48 = 0.5 * (_S48 ** 2) * np.exp(-_S48) * _WS48
_EXP_MS48 = np.exp(-_S48)


def li3_vec(z):
    """High-precision vectorized Li_3(z) for |z| <= 1 away from z = 1."""
    z = np.asarray(z, dtype=np.complex128)
    orig_shape = z.shape
    zf = z.ravel()
    out = np.zeros_like(zf)
    small = np.abs(zf) < 0.15
    if np.any(small):
        zs = zf[small]
        acc = zs / 1000.0
        for k in range(9, 0, -1):
            acc = zs * (1.0 / (k * k * k) + acc)
        out[small] = acc
    big = ~small
    if np.any(big):
        zb = zf[big]
        z_exp = zb[:, None] * _EXP_MS48[None, :]
        out[big] = np.sum(zb[:, None] * _S2_EXP48[None, :] / (1.0 - z_exp), axis=-1)
    return out.reshape(orig_shape)


def K_complex(r, tau):
    """Exact holomorphic kernel K(r + i*tau) on 0 < r < 1, real tau."""
    r = np.asarray(r, dtype=np.float64)
    tau = np.asarray(tau, dtype=np.float64)
    sgn = np.where(tau >= 0.0, 1.0, -1.0)
    t = np.abs(tau)
    u = r + 1j * t
    B3 = u * (u - 0.5) * (u - 1.0)
    z = np.exp(2j * math.pi * r - np.minimum(2.0 * math.pi * t, 700.0))
    val = (-ZETA3 + li3_vec(z)) / (2.0 * math.pi ** 3) - (1j / 3.0) * B3
    return np.where(sgn >= 0.0, val, np.conj(val))


# Exact Debye kernel Q_D(beta*hbar*(r + i*tau))/hbar via Matsubara sum + O(1/K^2) tail
_K_MATS = 48
_KS = np.arange(1, _K_MATS + 1, dtype=np.float64)
_TWOPI_K = 2.0 * math.pi * _KS


def QD_exact(r, tau, ell, x):
    """Exact Q_D(beta*hbar*(r + i*tau))/hbar for scalar r in (0, 1) and 1D array tau."""
    tau = np.asarray(tau, dtype=np.float64)
    sgn = np.where(tau >= 0.0, 1.0, -1.0)
    t = np.abs(tau)
    ttilde = x * t
    cos_kr = np.cos(_TWOPI_K * r)
    sin_kr = np.sin(_TWOPI_K * r)
    tail_static = 1.0 / (4.0 * math.pi * (_K_MATS + 0.5) ** 2)
    q0 = ell * r * (1.0 - r) - (ell * x / (math.pi ** 2)) * (
        np.sum((1.0 - cos_kr) / (_KS ** 2 * (_TWOPI_K + x))) + tail_static
    )
    delta_c = (x * math.cos(x * (0.5 - r)) - 2.0 * math.sin(0.5 * x)) / (x * math.sin(0.5 * x))
    expm1_neg = np.expm1(-ttilde)
    small_xt = ttilde < 1e-3
    xt_plus_expm1 = np.where(
        small_xt,
        0.5 * ttilde ** 2 * (1.0 - ttilde / 3.0 + ttilde ** 2 / 12.0 - ttilde ** 3 / 60.0),
        ttilde + expm1_neg,
    )
    re_drude = ell * ((2.0 / (x * x)) * xt_plus_expm1 + (delta_c / x) * expm1_neg)
    denom = _KS * (_TWOPI_K ** 2 - x * x)
    exp_kt = np.exp(-np.minimum(t[:, None] * _TWOPI_K[None, :], 700.0))
    re_mats = -(2.0 * ell * x / math.pi) * np.sum((cos_kr / denom)[None, :] * (1.0 - exp_kt), axis=1)
    re_val = q0 + re_drude + re_mats
    s_ratio = math.sin(x * (0.5 - r)) / math.sin(0.5 * x)
    delta_s = s_ratio - (1.0 - 2.0 * r)
    im_drude = (ell / x) * (-(1.0 - 2.0 * r) * expm1_neg - delta_s * np.exp(-ttilde))
    im_mats = (2.0 * ell * x / math.pi) * np.sum((sin_kr / denom)[None, :] * exp_kt, axis=1)
    im_val = sgn * (im_drude + im_mats)
    return re_val + 1j * im_val


def F_4A_vec(u, v, chi, bbar, li_tp):
    """Cancellation-free exact F_{4A}(v+u, v; chi, bbar) for u >= 0, v >= 0."""
    tau0 = v + u
    tau1 = v
    r0 = 0.25 * (1.0 + bbar)
    r1 = 0.25 * (1.0 - bbar)
    a = (1.0 - bbar) ** 2 / 8.0 + 2.0 * v * v
    poly = a * u + ((1.0 + 3.0 * bbar ** 2) / 12.0) * v + (4.0 / 3.0) * v ** 3
    z0 = np.exp(2j * math.pi * r0 - np.minimum(2.0 * math.pi * tau0, 700.0))
    z1 = np.exp(2j * math.pi * r1 - np.minimum(2.0 * math.pi * tau1, 700.0))
    zp = -np.exp(-np.minimum(2.0 * math.pi * (tau0 + tau1), 700.0))
    zm = -np.exp(-np.minimum(2.0 * math.pi * u, 700.0))
    li_part = (
        2.0 * np.real(li3_vec(z0))
        + 2.0 * np.real(li3_vec(z1))
        - np.real(li3_vec(zp))
        - np.real(li3_vec(zm))
        - li_tp
        - ZETA3
    ) / (2.0 * math.pi ** 3)
    return chi * (poly + li_part)


_GX28, _GW28 = np.polynomial.legendre.leggauss(28)


def _make_nodes(scale):
    pts = sorted(set([0.0, 0.3, 1.5, 5.0, scale * 0.2, scale * 1.0, scale * 4.0]))
    clean = [0.0]
    for p in pts[1:]:
        if p > clean[-1] * 1.15 + 1e-12:
            clean.append(p)
    xs, ws = [], []
    for i in range(len(clean) - 1):
        a, b = clean[i], clean[i + 1]
        xs.append(0.5 * (b - a) * _GX28 + 0.5 * (b + a))
        ws.append(0.5 * (b - a) * _GW28)
    L = clean[-1]
    t = 0.5 * _GX28 + 0.5
    wt = 0.5 * _GW28
    xs.append(L + L * t / (1.0 - t))
    ws.append(wt * L / (1.0 - t) ** 2)
    return np.concatenate(xs), np.concatenate(ws)


def g2_quad(chi, bbar):
    """High-precision 2D Gauss-Legendre quadrature for exact limiting g_2(chi, bbar)."""
    tp = 0.5 * (1.0 - bbar)
    li_tp = float(np.real(li3_vec(np.array([np.exp(2j * math.pi * tp)]))[0]))

    def region(bb, ltp):
        v_scale = (1.0 / chi) ** (1.0 / 3.0) if chi < 1.0 else 1.0 / math.sqrt(chi)
        vs, wv = _make_nodes(v_scale)
        mask = chi * (4.0 / 3.0) * vs ** 3 < 80.0
        vs, wv = vs[mask], wv[mask]
        total = 0.0
        for v, wvi in zip(vs, wv):
            a = (1.0 - bb) ** 2 / 8.0 + 2.0 * v * v
            u_scale = 1.0 / (chi * a)
            if chi > 1.0:
                u_scale = min(u_scale, 1.0 / math.sqrt(chi))
            us, wu = _make_nodes(u_scale)
            F = F_4A_vec(us, np.full_like(us, v), chi, bb, ltp)
            total += wvi * np.sum(wu * np.exp(-np.minimum(F, 700.0)))
        return total

    pref = chi * (1.0 - bbar ** 2) / (2.0 * math.pi)
    if abs(bbar) < 1e-15:
        return 2.0 * pref * region(0.0, li_tp)
    tp_neg = 0.5 * (1.0 + bbar)
    li_tp_neg = float(np.real(li3_vec(np.array([np.exp(2j * math.pi * tp_neg)]))[0]))
    return pref * (region(bbar, li_tp) + region(-bbar, li_tp_neg))


def F_2nA(tau0, tau1, chi, bbar, n):
    """Exact limiting 2n-bounce action F_{2n,A}(tau0, tau1; chi, bbar)."""
    N = tau0.shape[0]
    tp = 0.5 * (1.0 - bbar)
    tr = 0.5 * (1.0 + bbar)
    r_im = np.zeros((N, n))
    r_im[:, : n - 1] = tau0
    r_im[:, n - 1] = -np.sum(tau0, axis=1)
    s_im = np.zeros((N, n))
    s_im[:, : n - 1] = tau1
    s_im[:, n - 1] = -np.sum(tau1, axis=1)
    sig_re = np.zeros(2 * n)
    sig_im = np.zeros((N, 2 * n))
    for k in range(n):
        sig_re[2 * k] = k / n
        sig_re[2 * k + 1] = (k + tr) / n
        if k > 0:
            sig_im[:, 2 * k] = sig_im[:, 2 * k - 1] + s_im[:, k - 1]
        sig_im[:, 2 * k + 1] = sig_im[:, 2 * k] + r_im[:, k]
    total = np.zeros(N, dtype=np.complex128)
    for p in range(2 * n):
        for q in range(p + 1, 2 * n):
            sign = -1.0 if ((p + q) % 2 == 0) else +1.0
            dr = sig_re[q] - sig_re[p]
            di = sig_im[:, q] - sig_im[:, p]
            total += sign * K_complex(np.full(N, dr), di)
    K_tp = K_complex(np.array([tp]), np.array([0.0]))[0]
    return chi * (total - K_tp)


def large_chi_alln(chi, bbar, n):
    """Exact closed-form large-chi asymptotic law for g_n(chi, bbar) via 2x2 block-circulant spectrum."""
    tr = 0.5 * (1.0 + bbar)
    li_tp = float(np.real(li3_vec(np.array([-np.exp(1j * math.pi * bbar)]))[0]))
    Delta_n = (1.0 - 1.0 / n) * (ZETA3 - li_tp) / (2.0 * math.pi ** 3)
    prod = 1.0
    ds = np.arange(n)
    for m in range(1, n):
        a = m / n
        A_m = (
            -EULER_GAMMA
            - 0.5 * (special.digamma(a) + special.digamma(1.0 - a))
            - math.log(2.0 * math.sin(math.pi * tr))
        )
        B_m = np.sum(np.log(2.0 * np.sin(math.pi * (ds + tr) / n)) * np.exp(2j * math.pi * m * ds / n))
        det_m = A_m * A_m - abs(B_m) ** 2
        assert det_m > 0.0
        prod *= 1.0 / math.sqrt(det_m)
    pref = n * (math.pi * (1.0 - bbar ** 2) / 16.0) ** (n - 1) * prod
    return pref * math.exp(-chi * Delta_n), pref, Delta_n


def exact_hessian_tau(bbar, n):
    """Direct (2n-2)x(2n-2) Hessian of F_{2n,A}/chi at (0, 0) in (tau0, tau1) coordinates."""
    tr = 0.5 * (1.0 + bbar)
    sig_re = np.zeros(2 * n)
    for k in range(n):
        sig_re[2 * k] = k / n
        sig_re[2 * k + 1] = (k + tr) / n
    dim = 2 * (n - 1)
    M = np.zeros((2 * n, dim))
    for col in range(dim):
        t0 = np.zeros(n - 1)
        t1 = np.zeros(n - 1)
        if col < n - 1:
            t0[col] = 1.0
        else:
            t1[col - (n - 1)] = 1.0
        r_im = np.append(t0, -np.sum(t0))
        s_im = np.append(t1, -np.sum(t1))
        y = np.zeros(2 * n)
        for k in range(n):
            if k > 0:
                y[2 * k] = y[2 * k - 1] + s_im[k - 1]
            y[2 * k + 1] = y[2 * k] + r_im[k]
        M[:, col] = y
    H_y = np.zeros((2 * n, 2 * n))
    for p in range(2 * n):
        for q in range(p + 1, 2 * n):
            sign = +1.0 if ((p + q) % 2 == 0) else -1.0
            k2 = (2.0 / math.pi) * math.log(2.0 * math.sin(math.pi * (sig_re[q] - sig_re[p])))
            v = np.zeros(2 * n)
            v[q] = 1.0
            v[p] = -1.0
            H_y += sign * k2 * np.outer(v, v)
    return M.T @ H_y @ M


def phi_2nA_exact(tau0, tau1, s, ell, x, bbar, n):
    """Exact finite-ell Debye action phi_{2n,A}/hbar minus Marcus barrier ell*(1-bbar)^2/4."""
    N = tau0.shape[0]
    tp = 0.5 * (1.0 - bbar)
    tr = 0.5 * (1.0 + bbar)
    r_im = np.zeros((N, n))
    r_im[:, : n - 1] = tau0
    r_im[:, n - 1] = -np.sum(tau0, axis=1)
    r_im -= (s / n)[:, None]
    s_im = np.zeros((N, n))
    s_im[:, : n - 1] = tau1
    s_im[:, n - 1] = -np.sum(tau1, axis=1)
    s_im += (s / n)[:, None]
    sig_re = np.zeros(2 * n)
    sig_im = np.zeros((N, 2 * n))
    for k in range(n):
        sig_re[2 * k] = k / n
        sig_re[2 * k + 1] = (k + tr) / n
        if k > 0:
            sig_im[:, 2 * k] = sig_im[:, 2 * k - 1] + s_im[:, k - 1]
        sig_im[:, 2 * k + 1] = sig_im[:, 2 * k] + r_im[:, k]
    total = np.zeros(N, dtype=np.complex128)
    for p in range(2 * n):
        for q in range(p + 1, 2 * n):
            sign = -1.0 if ((p + q) % 2 == 0) else +1.0
            dr = sig_re[q] - sig_re[p]
            di = sig_im[:, q] - sig_im[:, p]
            total += sign * QD_exact(dr, di, ell, x)
    return total - ell * bbar * (tp + 1j * s) - ell * 0.25 * (1.0 - bbar) ** 2


def compute_k2_reduced(ell, x, bbar):
    """Exact int_{-inf}^inf ds exp(-(Q_D(tp + i*s) - epsilon*(tp+i*s))/hbar + ell*(1-bbar)^2/4)."""
    tp = 0.5 * (1.0 - bbar)
    barrier = ell * 0.25 * (1.0 - bbar) ** 2
    hx, hw = np.polynomial.hermite.hermgauss(28)
    s = hx / math.sqrt(ell)
    q = QD_exact(tp, s, ell, x) - ell * bbar * (tp + 1j * s) - barrier
    val = np.sum(hw * np.exp(hx * hx - np.real(q)) * np.cos(np.imag(q))) / math.sqrt(ell)
    return float(val)


def finite_ell_g2(ell, chi, bbar):
    """Deterministic 3D Gauss quadrature for A_Q^{(T)}/A_cl at finite (ell, chi, bbar)."""
    x = chi / ell
    T = math.sqrt(ell)
    k2_red = compute_k2_reduced(ell, x, bbar)
    gx, gw = np.polynomial.legendre.leggauss(8)

    def panels_pos(Tmax):
        brks = [0.0, min(0.35, 0.25 * Tmax), min(1.5, 0.5 * Tmax), min(4.0, 0.8 * Tmax), Tmax]
        clean = [0.0]
        for b in brks[1:]:
            if b > clean[-1] + 1e-9:
                clean.append(b)
        xs, ws = [], []
        for i in range(len(clean) - 1):
            a, b = clean[i], clean[i + 1]
            xs.append(0.5 * (b - a) * gx + 0.5 * (b + a))
            ws.append(0.5 * (b - a) * gw)
        return np.concatenate(xs), np.concatenate(ws)

    t0_pos, w0_pos = panels_pos(T)
    t1_pos, w1_pos = panels_pos(T)
    t1_all = np.concatenate([-t1_pos[::-1], t1_pos])
    w1_all = np.concatenate([w1_pos[::-1], w1_pos])
    hx, hw = np.polynomial.hermite.hermgauss(5)
    s_nodes = hx / math.sqrt(ell)
    s_wts = hw * np.exp(hx * hx) / math.sqrt(ell)

    T0, T1 = np.meshgrid(t0_pos, t1_all, indexing="ij")
    W2 = np.outer(w0_pos, w1_all)
    t0_flat = T0.ravel()[:, None]
    t1_flat = T1.ravel()[:, None]
    w2_flat = W2.ravel()
    total = 0.0
    for sn, sw in zip(s_nodes, s_wts):
        phi = phi_2nA_exact(t0_flat, t1_flat, np.full(t0_flat.shape[0], sn), ell, x, bbar, 2)
        integrand = np.exp(-np.minimum(np.real(phi), 700.0)) * np.cos(np.imag(phi))
        total += sw * float(np.dot(w2_flat, integrand))
    pref = 2.0 * (chi * (1.0 - bbar ** 2) / (16.0 * math.pi)) / k2_red
    return 2.0 * pref * total


def main():
    t_start = time.time()
    print("=" * 78)
    print("PC-90921 VERIFICATION SUITE (Part 1 Complete + Part 2 Exact Partial Results)")
    print("=" * 78)

    # ------------------------------------------------------------------
    # TEST 1: Holomorphic K(u) decomposition, derivatives & BO -> Debye
    # ------------------------------------------------------------------
    print("\n[TEST 1] Holomorphic decomposition of Q_D, K(u) derivatives, and BO->Debye")
    chi_test = 10.0
    r_test, tau_test = 0.3, 0.4
    u_test = r_test + 1j * tau_test
    K_val = K_complex(np.array([r_test]), np.array([tau_test]))[0]
    errs_l = []
    for ell in [20.0, 60.0, 180.0, 540.0]:
        q_val = QD_exact(r_test, np.array([tau_test]), ell, chi_test / ell)[0]
        rem = q_val - ell * u_test * (1.0 - u_test) - chi_test * K_val
        errs_l.append(float(abs(rem)))
    ratios_l = [errs_l[i] / errs_l[i + 1] for i in range(len(errs_l) - 1)]
    print(f"  |Q_D/hbar - ell*u(1-u) - chi*K(u)| at ell=20,60,180,540: {[round(e, 6) for e in errs_l]}")
    print(f"  Consecutive 3x ratios (expect ~3.0): {[round(r, 4) for r in ratios_l]}")
    assert 2.7 < ratios_l[-1] < 3.3, f"Expected O(1/ell) decay, got ratio {ratios_l[-1]}"

    for r0 in [0.2, 0.25, 0.375, 0.5]:
        h = 5e-4
        k_m = float(K_complex(np.array([r0 - h]), np.array([0.0]))[0].real)
        k_0 = float(K_complex(np.array([r0]), np.array([0.0]))[0].real)
        k_p = float(K_complex(np.array([r0 + h]), np.array([0.0]))[0].real)
        k2_num = (k_p - 2.0 * k_0 + k_m) / (h * h)
        k2_ana = (2.0 / math.pi) * math.log(2.0 * math.sin(math.pi * r0))
        assert abs(k2_num - k2_ana) < 2e-5, f"K'' mismatch at r={r0}: {k2_num} vs {k2_ana}"
        k_ih = float(K_complex(np.array([r0]), np.array([h]))[0].real)
        k2_tau = -2.0 * (k_ih - k_0) / (h * h)
        assert abs(k2_tau - k2_ana) < 2e-5, f"Holomorphic tau-curvature mismatch: {k2_tau} vs {k2_ana}"
    print("  K''(r) = (2/pi)*ln(2*sin(pi*r)) and holomorphicity across tau=0: PASS")

    bo_scaled = []
    for R in [8.0, 16.0, 32.0, 64.0]:
        Ow, gw = R * 1.0, (R ** 2) * 1.0

        def f_bo_diff(w):
            j_bo = (gw * Ow ** 2 * w) / ((w ** 2 - Ow ** 2) ** 2 + gw ** 2 * w ** 2)
            j_d = w / (w ** 2 + 1.0)
            ew = math.exp(-w)
            kern = (1.0 + ew - 2.0 * math.exp(-0.5 * w)) / (-math.expm1(-w)) if w > 1e-6 else 0.25 * w
            return (40.0 / math.pi) * (j_bo - j_d) / (w ** 2) * kern

        tot = sum(
            integrate.quad(f_bo_diff, a, b, epsabs=1e-12, epsrel=1e-10)[0]
            for a, b in [(0.0, 2.0), (2.0, 20.0), (20.0, 200.0), (200.0, 2000.0)]
        )
        bo_scaled.append(tot * R * R)
    print(f"  (Q_BO - Q_D)(0.5, 0) * (gamma/Omega)^2 for gamma/Omega=8,16,32,64: {[round(v, 4) for v in bo_scaled]}")
    assert abs(bo_scaled[-1] - bo_scaled[-2]) / abs(bo_scaled[-1]) < 0.03
    print("  BO -> Debye O(Omega^2/gamma^2) convergence: PASS")

    # ------------------------------------------------------------------
    # TEST 2: Exact O(ell) cancellation & cubic positivity for n=2,3,4,5
    # ------------------------------------------------------------------
    print("\n[TEST 2] Exact O(ell) cancellation & cubic diffusive positivity (n=2,3,4,5)")
    rng = np.random.default_rng(2026)
    for n in [2, 3, 4, 5]:
        for bbar in [-0.5, 0.0, 0.5]:
            tp = 0.5 * (1.0 - bbar)
            tr = 0.5 * (1.0 + bbar)
            t0 = rng.normal(0, 1.0, n - 1)
            t1 = rng.normal(0, 1.0, n - 1)
            s = rng.normal(0, 0.5)
            r_vec = (tr - 1j * s) / n + 1j * np.append(t0, -np.sum(t0))
            s_vec = (tp + 1j * s) / n + 1j * np.append(t1, -np.sum(t1))
            sig = np.zeros(2 * n, dtype=np.complex128)
            for k in range(n):
                if k > 0:
                    sig[2 * k] = sig[2 * k - 1] + s_vec[k - 1]
                sig[2 * k + 1] = sig[2 * k] + r_vec[k]
            phi_cl = 0.0j
            for p in range(2 * n):
                for q in range(p + 1, 2 * n):
                    u = sig[q] - sig[p]
                    phi_cl += (-1.0 if ((p + q) % 2 == 0) else +1.0) * u * (1.0 - u)
            phi_cl -= bbar * (tp + 1j * s)
            target = 0.25 * (1.0 - bbar) ** 2 + s * s
            assert abs(phi_cl - target) < 1e-12, f"O(ell) cancellation failed: {phi_cl} vs {target}"

            r_im = np.append(t0, -np.sum(t0))
            s_im = np.append(t1, -np.sum(t1))
            y = np.zeros(2 * n)
            for k in range(n):
                if k > 0:
                    y[2 * k] = y[2 * k - 1] + s_im[k - 1]
                y[2 * k + 1] = y[2 * k] + r_im[k]
            qs = np.array([1.0 if p % 2 == 0 else -1.0 for p in range(2 * n)])
            lhs = (1.0 / 3.0) * sum(
                qs[p] * qs[q] * abs(y[q] - y[p]) ** 3 for p in range(2 * n) for q in range(p + 1, 2 * n)
            )
            knots = np.sort(y)
            rhs = 0.0
            for idx in range(len(knots) - 1):
                a_k, b_k = knots[idx], knots[idx + 1]
                if b_k - a_k < 1e-14:
                    continue
                mid = 0.5 * (a_k + b_k)
                fa = np.sum(qs * np.maximum(y - a_k, 0.0))
                fm = np.sum(qs * np.maximum(y - mid, 0.0))
                fb = np.sum(qs * np.maximum(y - b_k, 0.0))
                rhs += 2.0 * (b_k - a_k) * (fa * fa + 4.0 * fm * fm + fb * fb) / 6.0
            assert lhs >= -1e-12 and abs(lhs - rhs) < 1e-11, f"Cubic identity failed: {lhs} vs {rhs}"
    print("  Exact O(ell) cancellation & cubic positivity identity (n=2..5, bbar=-0.5,0,0.5): PASS")

    # ------------------------------------------------------------------
    # TEST 3: Part 1a - Finite-ell O(ell^{-1}) convergence for g_2(chi, bbar)
    # ------------------------------------------------------------------
    print("\n[TEST 3] Part 1a: Finite-ell A_Q^{(T)}/A_cl -> g_2(chi, bbar) + O(ell^{-1})")
    test_grid = [
        (1.0, 0.0), (10.0, 0.0), (20.0, 0.0), (60.0, 0.0),
        (20.0, 0.5), (20.0, -0.5), (60.0, 0.5),
    ]
    for chi, bbar in test_grid:
        g2_inf = g2_quad(chi, bbar)
        vals = [finite_ell_g2(ell, chi, bbar) for ell in [20.0, 60.0, 180.0, 540.0]]
        diffs = [v - g2_inf for v in vals]
        r_180_540 = abs(diffs[2]) / max(abs(diffs[3]), 1e-12)
        print(
            f"  chi={chi:4.1f} bbar={bbar:+.1f}: ell=20,60,180,540 -> "
            f"{vals[0]:.5f}, {vals[1]:.5f}, {vals[2]:.5f}, {vals[3]:.5f} | lim={g2_inf:.5f} (r_180/540={r_180_540:.2f})"
        )
        assert abs(diffs[3]) < abs(diffs[2]) < abs(diffs[1])
        if chi >= 10.0:
            # Diffusive cutoff tail exp(-chi*(1-|bbar|)^2*sqrt(ell)/8) is negligible -> pure O(1/ell) ratio ~ 3.0
            assert 2.6 < r_180_540 < 3.5, f"Unexpected O(1/ell) scaling ratio {r_180_540}"
        else:
            # At chi=1, diffusive tail exp(-sqrt(ell)/8) decays faster than 1/ell (ratio > 3.0)
            assert r_180_540 > 3.0 and abs(diffs[3]) < 0.02, f"Unexpected chi=1 convergence {r_180_540}, {diffs[3]}"
    print("  Finite-ell O(ell^{-1}) convergence across chi in {1,10,20,60}, bbar in {-0.5,0,0.5}: PASS")

    # ------------------------------------------------------------------
    # TEST 4: Part 1b & 1c - Benchmarks, Small-chi (chi^{1/3}) & Large-chi laws
    # ------------------------------------------------------------------
    print("\n[TEST 4] Part 1b & 1c: Exact benchmarks, small-chi chi^{1/3} law, and large-chi law")
    g2_1 = g2_quad(1.0, 0.0)
    g2_20 = g2_quad(20.0, 0.0)
    g2_60 = g2_quad(60.0, 0.0)
    print(f"  Benchmarks: g2(1,0)={g2_1:.8f}, g2(20,0)={g2_20:.8f}, g2(60,0)={g2_60:.8f}")
    assert abs(g2_1 - 0.77093448) < 1e-6
    assert abs(g2_20 - 0.43252582) < 1e-6
    assert abs(g2_60 - 0.20891589) < 1e-6

    C_small = (1.0 / (2.0 * math.pi)) * (4.0 / 3.0) ** (1.0 / 3.0) * special.gamma(2.0 / 3.0)
    print(f"  Small-chi constant C_small = {C_small:.10f}")
    for bbar in [-0.5, 0.0, 0.5]:
        rel_errs = []
        for chi in [1e-1, 1e-2, 1e-3, 1e-4, 1e-5]:
            g2 = g2_quad(chi, bbar)
            asym = -C_small * (1.0 - bbar ** 2) * (chi ** (1.0 / 3.0))
            rel_errs.append(abs((g2 - 1.0 - asym) / asym))
        print(f"  Small-chi bbar={bbar:+.1f} |rel_err| (chi=1e-1..1e-5): {[f'{e:.2e}' for e in rel_errs]}")
        assert rel_errs[-1] < 1e-4 and rel_errs[-1] < rel_errs[-2] < rel_errs[-3]

    for bbar in [-0.5, 0.0, 0.5]:
        rel_errs = []
        for chi in [20.0, 60.0, 100.0, 200.0, 500.0]:
            g2 = g2_quad(chi, bbar)
            asym, _, _ = large_chi_alln(chi, bbar, 2)
            rel_errs.append(abs((g2 - asym) / g2))
        print(f"  Large-chi bbar={bbar:+.1f} |rel_err| (chi=20..500): {[f'{e:.2e}' for e in rel_errs]}")
        assert rel_errs[-1] < (2e-3 if bbar == 0.0 else 2e-2)
        assert rel_errs[-1] < rel_errs[-2] < rel_errs[-3] < rel_errs[-4]
        if bbar == 0.0:
            ratio_200_500 = rel_errs[3] / rel_errs[4]
            print(f"    bbar=0 O(chi^{{-2}}) check: err(200)/err(500) = {ratio_200_500:.2f} (> 4.0 confirms O(chi^{{-1}}) cancellation)")
            assert ratio_200_500 > 4.0
    print("  Part 1 small-chi & large-chi closed-form laws in C_1: PASS")

    # ------------------------------------------------------------------
    # TEST 5: Part 2 - All-n block-circulant law, global min, n=3,4 checks & 1/R(bbar)
    # ------------------------------------------------------------------
    print("\n[TEST 5] Part 2: All-n block-circulant law, global min, n=3,4 checks & 1/R(bbar)")
    max_pref_err = 0.0
    max_delta_err = 0.0
    for bbar in [-0.5, 0.0, 0.5]:
        for n in [2, 3, 4, 5]:
            H_tau = exact_hessian_tau(bbar, n)
            detH = np.linalg.det(H_tau)
            pref_dir = n * ((1.0 - bbar ** 2) / (16.0 * math.pi)) ** (n - 1) * (2.0 * math.pi) ** (n - 1) / math.sqrt(detH)
            _, pref_ana, Delta_ana = large_chi_alln(1.0, bbar, n)
            Delta_dir = float(np.real(F_2nA(np.zeros((1, n - 1)), np.zeros((1, n - 1)), 1.0, bbar, n)[0]))
            max_pref_err = max(max_pref_err, abs(pref_dir - pref_ana) / pref_ana)
            max_delta_err = max(max_delta_err, abs(Delta_dir - Delta_ana) / Delta_ana)
    print(f"  Block-circulant prefactor max rel_err (n=2..5, bbar=-0.5,0,0.5): {max_pref_err:.2e}")
    print(f"  Exact Delta_n(bbar) max rel_err: {max_delta_err:.2e}")
    assert max_pref_err < 1e-12 and max_delta_err < 1e-5

    for n in [2, 3, 4]:
        for bbar in [0.0, 0.5]:
            t0_r = rng.normal(0, 0.7, (300, n - 1))
            t1_r = rng.normal(0, 0.7, (300, n - 1))
            vals_r = np.real(F_2nA(t0_r, t1_r, 1.0, bbar, n))
            val_0 = float(np.real(F_2nA(np.zeros((1, n - 1)), np.zeros((1, n - 1)), 1.0, bbar, n)[0]))
            assert np.all(vals_r >= val_0 - 1e-10), f"Global min violated for n={n}, bbar={bbar}"
    print("  Schatten-2n global minimum inequality Re F_{2n,A} >= F_{2n,A}(0,0) (n=2,3,4): PASS")

    print("  Finite-ell n=3 IS-MC at chi=60, bbar=0 (ell=60, 180, 540 -> inf):")
    rng_mc = np.random.default_rng(12345)
    H3 = exact_hessian_tau(0.0, 3)
    detH3 = np.linalg.det(H3)
    L3_inv = np.linalg.cholesky(np.linalg.inv(H3))
    g3_ells = []
    ratios_32 = []
    for ell in [60.0, 180.0, 540.0]:
        chi = 60.0
        x = chi / ell
        T = math.sqrt(ell)
        k2_r = compute_k2_reduced(ell, x, 0.0)
        g2_l = finite_ell_g2(ell, chi, 0.0)
        N3 = 18000 if ell == 60.0 else 10000
        d = 4
        df = 6.0
        scale = 1.6 / chi
        sig_s = 1.0 / math.sqrt(ell)
        Z = rng_mc.standard_normal((N3, d))
        chi2 = rng_mc.chisquare(df, size=N3)
        X = (np.sqrt(scale * df / chi2))[:, None] * (Z @ L3_inv.T)
        ss = rng_mc.normal(0.0, sig_s, N3)
        mask = np.all(np.abs(X) <= T, axis=1)
        quad = np.sum(Z ** 2, axis=1) * (df / chi2)
        log_det_S = d * math.log(scale) - math.log(detH3)
        log_p = (
            special.gammaln(0.5 * (df + d)) - special.gammaln(0.5 * df)
            - 0.5 * d * math.log(df * math.pi) - 0.5 * log_det_S
            - 0.5 * (df + d) * np.log1p(quad / df)
            - 0.5 * (ss / sig_s) ** 2 - 0.5 * math.log(2.0 * math.pi * sig_s ** 2)
        )
        phi6 = phi_2nA_exact(X[:, :2], X[:, 2:], ss, ell, x, 0.0, 3)
        w6 = np.where(mask, np.exp(-np.minimum(np.real(phi6) + log_p, 700.0)) * np.cos(np.imag(phi6)), 0.0)
        pref3 = 3.0 * (chi / (16.0 * math.pi)) ** 2 / k2_r
        g3_est = pref3 * float(np.mean(w6))
        g3_se = pref3 * float(np.std(w6)) / math.sqrt(N3)
        r32 = g3_est / (g2_l ** 2)
        g3_ells.append(g3_est)
        ratios_32.append(r32)
        print(f"    ell={ell:5.1f} (x={x:.4f}): g2={g2_l:.5f}  g3={g3_est:.5f}+/-{g3_se:.5f}  g3/g2^2={r32:.4f}")
    assert abs(ratios_32[0] - 1.28) < 0.04, f"x=1,ell=60 benchmark mismatch: {ratios_32[0]}"
    assert ratios_32[0] < ratios_32[1] < ratios_32[2]

    print("  Limiting ell->inf IS-MC checks for n=3 and n=4:")
    for (n, bbar, chi, N_mc, tol) in [
        (3, 0.0, 60.0, 18000, 0.12),
        (3, 0.0, 500.0, 18000, 0.015),
        (3, 0.5, 500.0, 18000, 0.07),
        (4, 0.0, 500.0, 18000, 0.02),
    ]:
        Hn = exact_hessian_tau(bbar, n)
        detHn = np.linalg.det(Hn)
        Ln_inv = np.linalg.cholesky(np.linalg.inv(Hn))
        d = 2 * (n - 1)
        df = 7.0
        scale = 1.2 / chi
        Z = rng_mc.standard_normal((N_mc, d))
        chi2 = rng_mc.chisquare(df, size=N_mc)
        X = (np.sqrt(scale * df / chi2))[:, None] * (Z @ Ln_inv.T)
        quad = np.sum(Z ** 2, axis=1) * (df / chi2)
        log_det_S = d * math.log(scale) - math.log(detHn)
        log_p = (
            special.gammaln(0.5 * (df + d)) - special.gammaln(0.5 * df)
            - 0.5 * d * math.log(df * math.pi) - 0.5 * log_det_S
            - 0.5 * (df + d) * np.log1p(quad / df)
        )
        F = F_2nA(X[:, : n - 1], X[:, n - 1 :], chi, bbar, n)
        w = np.exp(-np.minimum(np.real(F) + log_p, 700.0)) * np.cos(np.imag(F))
        pref = n * (chi * (1.0 - bbar ** 2) / (16.0 * math.pi)) ** (n - 1)
        est = pref * float(np.mean(w))
        se = pref * float(np.std(w)) / math.sqrt(N_mc)
        asym, _, _ = large_chi_alln(chi, bbar, n)
        rel = abs(est - asym) / asym
        extra = ""
        if n == 3 and bbar == 0.0 and chi == 60.0:
            r_inf = est / (g2_60 ** 2)
            extra = f" | g3/g2^2(inf)={r_inf:.4f}"
            assert abs(g3_ells[-1] - est) < abs(g3_ells[-2] - est)
        if n == 3 and bbar == 0.0 and chi == 500.0:
            g2_500 = g2_quad(500.0, 0.0)
            extra = f" | g3/g2^2={est / (g2_500 ** 2):.2f}"
            assert est / (g2_500 ** 2) > 200.0
        print(f"    n={n} bbar={bbar:+.1f} chi={chi:5.1f}: g_n={est:.5e}+/-{se:.2e}  asym={asym:.5e}  rel={rel:.4f}{extra}")
        assert rel < tol, f"IS-MC mismatch: rel={rel} >= {tol}"

    def mu_b0(u):
        return special.digamma(0.5) - 0.5 * (special.digamma(0.5 - u) + special.digamma(0.5 + u))

    I0, _ = integrate.quad(lambda t: math.log(mu_b0(0.5 * t)), 0.0, 1.0, epsabs=1e-11, epsrel=1e-10, limit=200)
    R0 = (math.pi / 16.0) * math.exp(-I0)
    ms100 = np.arange(1, 100)
    ms200 = np.arange(1, 200)
    c100 = math.exp(math.log(100) + 99 * math.log(math.pi / 16.0) - np.sum(np.log(mu_b0(ms100 / 200.0))) - 0.5 * math.log(100) - 100 * math.log(R0))
    c200 = math.exp(math.log(200) + 199 * math.log(math.pi / 16.0) - np.sum(np.log(mu_b0(ms200 / 400.0))) - 0.5 * math.log(200) - 200 * math.log(R0))
    print(f"  Leading-series radius at bbar=0: R(0)={R0:.8f}, 1/R(0)={1.0/R0:.8f} (c100={c100:.5f}, c200={c200:.5f})")
    assert abs(1.0 / R0 - 2.63573874) < 1e-5 and abs(c200 - c100) / c200 < 0.01

    _tx, _tw = np.polynomial.legendre.leggauss(64)
    _t = 0.5 * (_tx + 1.0)
    _wt = 0.5 * _tw
    tr_h = 0.75
    z_h = np.exp(2j * math.pi * tr_h)
    zc_h = np.conj(z_h)
    ln2sin_h = math.log(2.0 * math.sin(math.pi * tr_h))

    def int_Rh(u):
        a = u * u
        At = -EULER_GAMMA - 0.5 * (special.digamma(1.0 + a) + special.digamma(1.0 - a)) - ln2sin_h
        phi_1ma = 1.0 / (1.0 - a) + z_h * np.sum((_t ** (1.0 - a)) * _wt / (1.0 - z_h * _t))
        bt_rest = zc_h * np.sum((_t ** a) * _wt / (1.0 - zc_h * _t))
        Bt = -0.5 * (z_h * phi_1ma + bt_rest)
        val = (At + Bt.real) / a + At * At - (Bt.real ** 2 + Bt.imag ** 2)
        return 2.0 * u * math.log(val)

    Ih, _ = integrate.quad(int_Rh, 1e-3, math.sqrt(0.5), epsabs=1e-10, epsrel=1e-9, limit=200)
    Ih += 1e-6 * (int_Rh(1e-3) / (2e-3) - 1.0)
    Rh = (math.pi * 0.75 / 16.0) * math.exp(-Ih)
    print(f"  Leading-series radius at bbar=+-0.5: R(0.5)={Rh:.8f}, 1/R(0.5)={1.0/Rh:.8f}")
    assert abs(1.0 / Rh - 2.7904865) < 1e-4

    # ------------------------------------------------------------------
    # Test 6. Matsubara density and the real rectangle only
    # ------------------------------------------------------------------
    print("\n[TEST 6] Matsubara spectral density and A_{tau,tau} only")
    ks_big = np.arange(1, 50001, dtype=np.float64)
    for chi in [0.3, 1.0, 2.7]:
        for w in [0.5, 2.0, 10.0, 50.0]:
            s_ana = (4.0 * chi / w**2) * (0.5 * w / math.tanh(0.5 * w) - 1.0)
            s_sum = 8.0 * chi * float(np.sum(1.0 / (w**2 + (2.0 * math.pi * ks_big)**2)))
            s_sum += 8.0 * chi / ((2.0 * math.pi)**2 * 50000.5)
            assert abs(s_ana - s_sum) / s_ana < 1e-7
        ell = 1.e5
        x = chi / ell
        c0 = ell * x * (1.0 / math.tan(x / 2.0) - 1j)
        assert abs(c0 - (2 * ell - 1j * chi)) <= chi**2 / (5 * ell)
    print("  8*chi Matsubara sum, 4*chi closed form and Drude pole: PASS")
    a = 1.5 * math.log(3)
    p = 0.75 * math.log(2)**2 / (a*(a-2*math.log(2)))
    print("  Eq. (5.6), unbiased prefactor =", p)
    assert abs(p - 0.83579308408636) < 1.e-13
    for nsite in [2, 3, 5, 11]:
        for tau in [0.07, 0.5, 0.9]:
            r = (np.arange(2*nsite)//2 + np.arange(2*nsite)%2 * tau) / nsite
            for w in [0.7, 2.3, 7.0]:
                C = np.cosh(w * (0.5 - np.abs(r[:,None] - r[None,:]))) / np.sinh(w/2)
                T = np.zeros_like(C)
                for i, gap in enumerate(w*np.diff(np.r_[r,1.0])):
                    j = (i+1) % len(r)
                    T[i,i] += 1.0 / np.tanh(gap)
                    T[j,j] += 1.0 / np.tanh(gap)
                    T[i,j] = T[j,i] = -1.0 / np.sinh(gap)
                assert np.max(np.abs(T @ C - 2*np.eye(len(r)))) < 1.e-10
                v = (-1.)**np.arange(len(r))
                lower = 2. / np.abs(T[0]).sum()
                assert np.max(np.abs(C @ v - lower*v)) < 1.e-11
                assert np.linalg.eigvalsh(C)[1] > lower
    print("  Sampled cyclic inverse identity and simple lowest eigenvalue: PASS")

    for bbar in [-0.5, 0.0, 0.5]:
        tp = 0.5 * (1.0 - bbar)
        u0, u1 = 0.13 * (1.0 - tp), 0.27 * tp
        s = 0.31
        uz = tp + 1j * s

        def qcl(u):
            return u * (1.0 - u)

        phi4b_cl = (
            qcl(1.0 - uz - u0) + qcl(u1) + qcl(u0) + qcl(uz - u1)
            - qcl(uz + u0 - u1) - qcl(u0 + u1) - bbar * uz
        )
        assert abs(phi4b_cl - (0.25 * (1.0 - bbar) ** 2 + s * s)) < 1e-13

    gx32, gw32 = np.polynomial.legendre.leggauss(32)
    u32 = 0.125 * (gx32 + 1.0)
    w32 = 0.125 * gw32
    U0, U1 = np.meshgrid(u32, u32, indexing="ij")
    W32 = np.outer(w32, w32)

    def K_real_arr(r):
        r_m = np.mod(r, 1.0)
        out = np.zeros_like(r_m)
        nz = (r_m > 1e-14) & (r_m < 1.0 - 1e-14)
        if np.any(nz):
            out[nz] = -(ZETA3 - np.real(li3_vec(np.exp(2j * math.pi * r_m[nz])))) / (2.0 * math.pi ** 3)
        return out

    Kh = float(K_real_arr(np.array([0.5]))[0])
    F4B = (
        K_real_arr(0.5 - U0) + K_real_arr(U1) + K_real_arr(U0) + K_real_arr(0.5 - U1)
        - K_real_arr(0.5 + U0 - U1) - K_real_arr(U0 + U1) - Kh
    )
    k4b_vals = {}
    for chi in [0.1, 1.0, 20.0, 60.0]:
        k4b_vals[chi] = (chi / (2.0 * math.pi)) * float(np.sum(W32 * np.exp(-chi * F4B)))
    print(f"  Limiting (A_{{tau,tau}} of k_{{4B}}/k_2)/A_cl at chi=0.1,1,20,60: {[round(k4b_vals[c], 5) for c in [0.1, 1.0, 20.0, 60.0]]}")
    assert k4b_vals[0.1] < 2e-3 and k4b_vals[60.0] > 0.35
    print("  Barrier cancellation and A_{tau,tau} integral: PASS")

    elapsed = time.time() - t_start
    print("\n" + "=" * 78)
    print(f"ALL 6 VERIFICATION SUITES PASSED 100% IN {elapsed:.2f}s")
    print("=" * 78)


if __name__ == "__main__":
    main()
