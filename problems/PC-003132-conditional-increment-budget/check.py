"""Verification and prototype PDE diagnostic script for PC-3132.

Verifies:
1. Two-component Gaussian variance-mixture benchmark (minimal specialization of
   Castaing-Gagne-Hopfinger / Beck-Cohen superstatistics): checks exact H6, k4, k6,
   H6 = 15/(k4*k6), finite-scale hump vs asymptotic slope defect.
2. Inhomogeneous-diffusion Fokker-Planck benchmark (d(y) != const): verifies the
   general Pope-Ching / Ito stationary density (d p)' = b p and the exact universal
   identity H6 = 15 * d2 * d4 / (k4 * k6) when d2, d4 != 1.
3. Prototype 2D forced-dissipated pseudospectral Galerkin DNS of both
   (a) 2D Navier-Stokes inverse energy cascade (longitudinal increments delta_r u_L)
   and (b) 2D MHD inverse magnetic-potential cascade (increments delta_r a) under
   spatially homogeneous white-in-time small-scale Gaussian forcing. Directly
   measures k2, k4, k6 (decomposed into nonlinear advection/pressure vs linear
   damping), binned conditional drift b_r(y), and verifies H6 = 15/(k4*k6) from
   the PDE drift terms.
"""

import math
import numpy as np


# --- Part 1: Two-component Gaussian variance-mixture benchmark ---
print("=== Part 1: Two-component Gaussian variance-mixture (homogeneous forcing, d2=d4=1) ===")


def check_mixture(p, R):
    v = 1.0 - p + p * R
    m = [0.0] * 4
    b = [0.0] * 4
    dy = 0.0004
    y = (np.arange(50000) + 0.5) * dy
    y2 = y * y
    for w, s in ((1.0 - p, 1.0 / v), (p, R / v)):
        f = (2.0 * dy) * w * np.exp(-y2 / (2.0 * s)) / math.sqrt(2.0 * math.pi * s)
        yp = np.ones_like(y)
        for i in range(4):
            val = float(np.sum(f * yp))
            m[i] += val
            b[i] += val / s
            yp = yp * y2
    h = 15.0 * (1.0 - p + p * R ** 3) / (v ** 3)
    k4 = b[2] / m[2]
    k6 = b[3] / m[3]
    if max(abs(h - m[3]), abs(h * k4 * k6 - 15.0), abs(m[1] - 1.0)) > 1e-8:
        raise ArithmeticError((p, R, h, m[3], h * k4 * k6, m[1]))
    print(f"p={p:.4f} R={R:.3f} k4={k4:.7f} k6={k6:.7f} H6={h:.7f}")


for p_val in (0.0, 0.05, 0.2, 0.5, 1.0):
    check_mixture(p_val, 2.0)

for ell in (0.1, 0.01, 0.001):
    R_val = ell ** (-0.4)
    p_val = ell ** 0.65
    v_val = 1.0 - p_val + p_val * R_val
    h_val = 15.0 * (1.0 - p_val + p_val * R_val ** 3) / (v_val ** 3)
    print(f"asymptotic_scale ell={ell:5.3f} variance={v_val:.7f} H6={h_val:.7f}")


# --- Part 2: Inhomogeneous-diffusion stationary identity check (d2, d4 != 1) ---
print("\n=== Part 2: Inhomogeneous-diffusion Pope-Ching / Ito identity (d2, d4 != 1) ===")
# Consider stationary density solving (d(y) p(y))' = b(y) p(y) with
# d_raw(y) = 1 + beta * y^2 and b_raw(y) = -c * y (power-law tail p(y) ~ (1+beta y^2)^{-1 - c/(2 beta)}).
# Exact existence of 6th moment requires 2 + c/beta > 7 -> c/beta > 5.
y_grid = (np.arange(120000) + 0.5) * 0.0005
dy_g = 0.0005
for beta, c_coef in ((0.05, 1.0), (0.08, 1.0)):
    # Unnormalized stationary density p_raw(y) = (1 + beta y^2)^{-1 - c/(2 beta)}
    exp_pow = -1.0 - c_coef / (2.0 * beta)
    p_raw = (1.0 + beta * y_grid ** 2) ** exp_pow
    Z_norm = 2.0 * dy_g * float(np.sum(p_raw))
    p_raw /= Z_norm
    var_y = 2.0 * dy_g * float(np.sum(p_raw * y_grid ** 2))
    sig = math.sqrt(var_y)
    # Rescale to unit variance Y = y / sig: p_Y(Y) = sig * p_raw(sig Y)
    Y = y_grid / sig
    dY = dy_g / sig
    pY = sig * p_raw
    d_raw_Y = 1.0 + beta * (sig * Y) ** 2
    D_mean = 2.0 * dY * float(np.sum(pY * d_raw_Y))
    d_r = d_raw_Y / D_mean
    # In unit-variance / mean-injection units, (d_r pY)' = b_r pY -> b_r(Y) = (sig / D_mean) * (-c_coef * sig * Y)
    b_r = (sig / D_mean) * (-c_coef * sig * Y)
    M2 = 2.0 * dY * float(np.sum(pY * Y ** 2))
    M4 = 2.0 * dY * float(np.sum(pY * Y ** 4))
    M6 = 2.0 * dY * float(np.sum(pY * Y ** 6))
    d2 = 2.0 * dY * float(np.sum(pY * (Y ** 2) * d_r)) / M2
    d4 = 2.0 * dY * float(np.sum(pY * (Y ** 4) * d_r)) / M4
    k2 = -2.0 * dY * float(np.sum(pY * Y * b_r)) / M2
    k4 = -2.0 * dY * float(np.sum(pY * (Y ** 3) * b_r)) / M4
    k6 = -2.0 * dY * float(np.sum(pY * (Y ** 5) * b_r)) / M6
    H6_id = 15.0 * d2 * d4 / (k4 * k6)
    if max(abs(M2 - 1.0), abs(k2 - 1.0), abs(M6 - H6_id) / M6) > 1e-6:
        raise ArithmeticError((beta, M2, k2, M6, H6_id))
    print(f"beta={beta:.2f} | d2={d2:.5f} d4={d4:.5f} k2={k2:.6f} k4={k4:.5f} k6={k6:.5f} | H6={M6:.5f} 15*d2*d4/(k4*k6)={H6_id:.5f}")


# --- Part 3: Prototype 2D forced-dissipated pseudospectral NS vs 2D MHD diagnostic ---
print("\n=== Part 3: Prototype 2D pseudospectral DNS diagnostic (N=96, white small-scale forcing) ===")
N = 96
L = 2.0 * math.pi
kx = np.fft.rfftfreq(N, d=1.0 / N)
ky = np.fft.fftfreq(N, d=1.0 / N)
KX, KY = np.meshgrid(kx, ky)
K2 = KX ** 2 + KY ** 2
K = np.sqrt(K2)
invK2 = np.zeros_like(K2)
invK2[K2 > 0] = 1.0 / K2[K2 > 0]
dealias = K < (N / 3.0)
rfft_weight = np.where((KX == 0) | (KX == N // 2), 1.0, 2.0)
n_kbins = int(np.ceil(np.max(K))) + 2
k_max = N / 3.0

ring = (K >= 16.0) & (K <= 20.0)
n_full = float(np.sum(rfft_weight[ring]))
r_shifts = [3, 6, 9, 12, 18]
ks_fit = np.arange(3, 14, dtype=float)
drift_edges = np.array([0.0, 1.0, 2.0, 3.0, 4.0])


def irfft2_c(fh):
    return np.fft.irfft2(fh, s=(N, N)) * (N * N)


def rfft2_c(f):
    return np.fft.rfft2(f) / (N * N)


def make_white_noise(rng, mask, amp_arr, dt):
    z = (rng.standard_normal(mask.shape) + 1j * rng.standard_normal(mask.shape)) / math.sqrt(2.0)
    z = z * amp_arr * math.sqrt(dt)
    z[~mask] = 0.0
    for col in (0, N // 2):
        if col < z.shape[1]:
            z[0, col] = z[0, col].real * math.sqrt(2.0)
            z[N // 2, col] = z[N // 2, col].real * math.sqrt(2.0)
            z[N // 2 + 1 :, col] = np.conj(z[1 : N // 2, col][::-1])
    return z


def shell_spectrum(field_hat, factor=None):
    p = rfft_weight * (np.abs(field_hat) ** 2)
    if factor is not None:
        p = p * factor
    kbin = np.rint(K).astype(int)
    return np.bincount(kbin.ravel(), weights=p.ravel(), minlength=n_kbins)


# 3a. 2D Navier-Stokes inverse energy cascade
nu4_ns = 15.0 / (k_max ** 8)
alpha_ns = 0.12
eps_E = 1.0
S_w = np.zeros_like(K2)
S_w[ring] = 2.0 * eps_E * K2[ring] / n_full
amp_w = np.sqrt(S_w)
lin_ns = -(alpha_ns + nu4_ns * (K2 ** 4))

D_uL = {}
for sh in r_shifts:
    r = sh * L / N
    D_uL[sh] = 0.5 * float(np.sum(rfft_weight * (2.0 * (1.0 - np.cos(KX * r))) * (KY ** 2 * invK2 ** 2) * S_w))


def rhs_ns(wh):
    psih = wh * invK2
    ux = irfft2_c(1j * KY * psih)
    uy = irfft2_c(-1j * KX * psih)
    wx = irfft2_c(1j * KX * wh)
    wy = irfft2_c(1j * KY * wh)
    nl = -rfft2_c(ux * wx + uy * wy)
    nl[~dealias] = 0.0
    return nl


dt_ns = 2.5e-3
exp_ns = np.exp(lin_ns * dt_ns)
rng_ns = np.random.default_rng(101)
wh = np.zeros_like(K2, dtype=np.complex128)

for _ in range(7000):
    k1 = rhs_ns(wh)
    k2 = rhs_ns((wh + dt_ns * k1) * exp_ns)
    wh = wh * exp_ns + 0.5 * dt_ns * (k1 * exp_ns + k2) + make_white_noise(rng_ns, ring, amp_w, dt_ns)
    wh[~dealias] = 0.0

E_ns_list = []
spec_ns = np.zeros(n_kbins)
ns_m2 = {sh: 0.0 for sh in r_shifts}
ns_m4 = {sh: 0.0 for sh in r_shifts}
ns_m6 = {sh: 0.0 for sh in r_shifts}
ns_b2 = {sh: 0.0 for sh in r_shifts}
ns_b4 = {sh: 0.0 for sh in r_shifts}
ns_b6 = {sh: 0.0 for sh in r_shifts}
ns_bnl4 = {sh: 0.0 for sh in r_shifts}
ns_bnl6 = {sh: 0.0 for sh in r_shifts}
ns_cnt = 0
# Conditional drift binning at sh=6 (mid inverse range r/l_f ~ 1.1)
sh_bin = 6
ns_bin_sum_y = np.zeros(len(drift_edges) - 1)
ns_bin_sum_f = np.zeros(len(drift_edges) - 1)
ns_bin_cnt = np.zeros(len(drift_edges) - 1)
ns_z_samples_m2 = []

for step in range(9000):
    k1 = rhs_ns(wh)
    if step % 15 == 0:
        psih = wh * invK2
        ux = irfft2_c(1j * KY * psih)
        uy = irfft2_c(-1j * KX * psih)
        E_ns_list.append(0.5 * float(np.mean(ux ** 2 + uy ** 2)))
        spec_ns += 0.5 * shell_spectrum(wh, invK2)
        Fwh = k1 + lin_ns * wh
        Fx = irfft2_c(1j * KY * invK2 * Fwh)
        Fy = irfft2_c(-1j * KX * invK2 * Fwh)
        Fnlx = irfft2_c(1j * KY * invK2 * k1)
        Fnly = irfft2_c(-1j * KX * invK2 * k1)
        for sh in r_shifts:
            for z, f, fnl in (
                (np.roll(ux, -sh, axis=1) - ux, np.roll(Fx, -sh, axis=1) - Fx, np.roll(Fnlx, -sh, axis=1) - Fnlx),
                (np.roll(uy, -sh, axis=0) - uy, np.roll(Fy, -sh, axis=0) - Fy, np.roll(Fnly, -sh, axis=0) - Fnly),
            ):
                z2 = z * z
                z4 = z2 * z2
                ns_m2[sh] += float(np.mean(z2))
                ns_m4[sh] += float(np.mean(z4))
                ns_m6[sh] += float(np.mean(z4 * z2))
                ns_b2[sh] += float(np.mean(z * f))
                ns_b4[sh] += float(np.mean(z2 * z * f))
                ns_b6[sh] += float(np.mean(z4 * z * f))
                ns_bnl4[sh] += float(np.mean(z2 * z * fnl))
                ns_bnl6[sh] += float(np.mean(z4 * z * fnl))
                if sh == sh_bin:
                    sig_inst = math.sqrt(ns_m2[sh] / (ns_cnt + 1.0)) if ns_cnt > 10 else math.sqrt(float(np.mean(z2)))
                    if sig_inst > 0:
                        y_abs = np.abs(z) / sig_inst
                        sgn_f = np.sign(z) * f
                        for bi in range(len(drift_edges) - 1):
                            msk = (y_abs >= drift_edges[bi]) & (y_abs < drift_edges[bi + 1])
                            c_bi = int(np.sum(msk))
                            if c_bi > 0:
                                ns_bin_sum_y[bi] += float(np.sum(y_abs[msk]))
                                ns_bin_sum_f[bi] += float(np.sum(sgn_f[msk]))
                                ns_bin_cnt[bi] += c_bi
        ns_cnt += 2
    k2 = rhs_ns((wh + dt_ns * k1) * exp_ns)
    wh = wh * exp_ns + 0.5 * dt_ns * (k1 * exp_ns + k2) + make_white_noise(rng_ns, ring, amp_w, dt_ns)
    wh[~dealias] = 0.0

spec_ns /= ns_cnt / 2.0
E_ns_mean = float(np.mean(E_ns_list))
slope_ns = float(np.polyfit(np.log(ks_fit), np.log(spec_ns[3:14]), 1)[0])
print(f"2D_NS: E={E_ns_mean:.3f} 2*alpha*E/eps={2*alpha_ns*E_ns_mean/eps_E:.2f} E(k)_slope[3..13]={slope_ns:.2f}")
for sh in r_shifts:
    m2 = ns_m2[sh] / ns_cnt
    m4 = ns_m4[sh] / ns_cnt
    m6 = ns_m6[sh] / ns_cnt
    b2 = ns_b2[sh] / ns_cnt
    b4 = ns_b4[sh] / ns_cnt
    b6 = ns_b6[sh] / ns_cnt
    bnl4 = ns_bnl4[sh] / ns_cnt
    bnl6 = ns_bnl6[sh] / ns_cnt
    D = D_uL[sh]
    k2 = -b2 / D
    k4 = -m2 * b4 / (D * m4)
    k6 = -m2 * b6 / (D * m6)
    knl4 = -m2 * bnl4 / (D * m4)
    knl6 = -m2 * bnl6 / (D * m6)
    F4 = m4 / (m2 ** 2)
    H6 = m6 / (m2 ** 3)
    H6_id = 15.0 / (k4 * k6)
    rel_err = abs(H6 - H6_id) / H6
    if abs(k2 - 1.0) > 0.05 or rel_err > 0.08:
        raise ArithmeticError(("2D_NS stationarity/identity tolerance exceeded", sh, k2, H6, H6_id))
    print(
        f"  sh={sh:2d} r/l_f={sh*18/N:4.2f} | F4={F4:5.3f} H6={H6:6.3f} 15/(k4k6)={H6_id:6.3f} "
        f"rel={rel_err:.3f} | k2={k2:5.3f} k4={k4:5.3f}(nl:{knl4:+.3f}) k6={k6:5.3f}(nl:{knl6:+.3f})"
    )
sig_ns_bin = math.sqrt(ns_m2[sh_bin] / ns_cnt)
ns_drift_line = "  2D_NS_binned(-b_r/y at sh=6):"
for bi in range(len(drift_edges) - 1):
    y_m = ns_bin_sum_y[bi] / ns_bin_cnt[bi]
    b_m = (sig_ns_bin / D_uL[sh_bin]) * (ns_bin_sum_f[bi] / ns_bin_cnt[bi])
    ns_drift_line += f" [{drift_edges[bi]:.0f},{drift_edges[bi+1]:.0f}):{-b_m/y_m:.3f}"
print(ns_drift_line)

# 3b. 2D MHD inverse magnetic-potential cascade
alpha_u = 0.15
alpha_a = 0.15
nu4_m = 20.0 / (k_max ** 8)
eta4_m = 20.0 / (k_max ** 8)
eps_A = 0.025
S_a = np.zeros_like(K2)
S_a[ring] = 2.0 * eps_A / n_full
amp_a = np.sqrt(S_a)
lin_u = -(alpha_u + nu4_m * (K2 ** 4))
lin_a = -(alpha_a + eta4_m * (K2 ** 4))

D_a = {}
for sh in r_shifts:
    r = sh * L / N
    D_a[sh] = 0.5 * float(np.sum(rfft_weight * (2.0 * (1.0 - np.cos(KX * r))) * S_a))


def rhs_mhd(wh_in, ah_in):
    psih = wh_in * invK2
    ux = irfft2_c(1j * KY * psih)
    uy = irfft2_c(-1j * KX * psih)
    wx = irfft2_c(1j * KX * wh_in)
    wy = irfft2_c(1j * KY * wh_in)
    ax = irfft2_c(1j * KX * ah_in)
    ay = irfft2_c(1j * KY * ah_in)
    bx = ay
    by = -ax
    jh = K2 * ah_in
    jx = irfft2_c(1j * KX * jh)
    jy = irfft2_c(1j * KY * jh)
    nl_w = rfft2_c(-(ux * wx + uy * wy) + (bx * jx + by * jy))
    nl_a = rfft2_c(-(ux * ax + uy * ay))
    nl_w[~dealias] = 0.0
    nl_a[~dealias] = 0.0
    return nl_w, nl_a


dt_m = 2.0e-3
exp_u = np.exp(lin_u * dt_m)
exp_a = np.exp(lin_a * dt_m)
rng_m = np.random.default_rng(202)
wh = np.zeros_like(K2, dtype=np.complex128)
ah = np.zeros_like(K2, dtype=np.complex128)
wh[ring] = 1e-2 * (rng_m.standard_normal(int(np.sum(ring))) + 1j * rng_m.standard_normal(int(np.sum(ring))))

for _ in range(7000):
    kw1, ka1 = rhs_mhd(wh, ah)
    kw2, ka2 = rhs_mhd((wh + dt_m * kw1) * exp_u, (ah + dt_m * ka1) * exp_a)
    wh = wh * exp_u + 0.5 * dt_m * (kw1 * exp_u + kw2)
    ah = ah * exp_a + 0.5 * dt_m * (ka1 * exp_a + ka2) + make_white_noise(rng_m, ring, amp_a, dt_m)
    wh[~dealias] = 0.0
    ah[~dealias] = 0.0

A2_list = []
Eb_list = []
Eu_list = []
spec_A = np.zeros(n_kbins)
mh_m2 = {sh: 0.0 for sh in r_shifts}
mh_m4 = {sh: 0.0 for sh in r_shifts}
mh_m6 = {sh: 0.0 for sh in r_shifts}
mh_b2 = {sh: 0.0 for sh in r_shifts}
mh_b4 = {sh: 0.0 for sh in r_shifts}
mh_b6 = {sh: 0.0 for sh in r_shifts}
mh_bnl4 = {sh: 0.0 for sh in r_shifts}
mh_bnl6 = {sh: 0.0 for sh in r_shifts}
mh_cnt = 0
mh_bin_sum_y = np.zeros(len(drift_edges) - 1)
mh_bin_sum_f = np.zeros(len(drift_edges) - 1)
mh_bin_cnt = np.zeros(len(drift_edges) - 1)

for step in range(9000):
    kw1, ka1 = rhs_mhd(wh, ah)
    if step % 15 == 0:
        a_phys = irfft2_c(ah)
        A2_list.append(0.5 * float(np.mean(a_phys ** 2)))
        spec_A += 0.5 * shell_spectrum(ah)
        Eb_list.append(0.5 * float(np.sum(rfft_weight * K2 * (np.abs(ah) ** 2))))
        Eu_list.append(0.5 * float(np.sum(rfft_weight * invK2 * (np.abs(wh) ** 2))))
        Fa = irfft2_c(ka1 + lin_a * ah)
        Fanl = irfft2_c(ka1)
        for sh in r_shifts:
            for z, f, fnl in (
                (np.roll(a_phys, -sh, axis=1) - a_phys, np.roll(Fa, -sh, axis=1) - Fa, np.roll(Fanl, -sh, axis=1) - Fanl),
                (np.roll(a_phys, -sh, axis=0) - a_phys, np.roll(Fa, -sh, axis=0) - Fa, np.roll(Fanl, -sh, axis=0) - Fanl),
            ):
                z2 = z * z
                z4 = z2 * z2
                mh_m2[sh] += float(np.mean(z2))
                mh_m4[sh] += float(np.mean(z4))
                mh_m6[sh] += float(np.mean(z4 * z2))
                mh_b2[sh] += float(np.mean(z * f))
                mh_b4[sh] += float(np.mean(z2 * z * f))
                mh_b6[sh] += float(np.mean(z4 * z * f))
                mh_bnl4[sh] += float(np.mean(z2 * z * fnl))
                mh_bnl6[sh] += float(np.mean(z4 * z * fnl))
                if sh == sh_bin:
                    sig_inst = math.sqrt(mh_m2[sh] / (mh_cnt + 1.0)) if mh_cnt > 10 else math.sqrt(float(np.mean(z2)))
                    if sig_inst > 0:
                        y_abs = np.abs(z) / sig_inst
                        sgn_f = np.sign(z) * f
                        for bi in range(len(drift_edges) - 1):
                            msk = (y_abs >= drift_edges[bi]) & (y_abs < drift_edges[bi + 1])
                            c_bi = int(np.sum(msk))
                            if c_bi > 0:
                                mh_bin_sum_y[bi] += float(np.sum(y_abs[msk]))
                                mh_bin_sum_f[bi] += float(np.sum(sgn_f[msk]))
                                mh_bin_cnt[bi] += c_bi
        mh_cnt += 2
    kw2, ka2 = rhs_mhd((wh + dt_m * kw1) * exp_u, (ah + dt_m * ka1) * exp_a)
    wh = wh * exp_u + 0.5 * dt_m * (kw1 * exp_u + kw2)
    ah = ah * exp_a + 0.5 * dt_m * (ka1 * exp_a + ka2) + make_white_noise(rng_m, ring, amp_a, dt_m)
    wh[~dealias] = 0.0
    ah[~dealias] = 0.0

spec_A /= mh_cnt / 2.0
A2_mean = float(np.mean(A2_list))
slope_A = float(np.polyfit(np.log(ks_fit), np.log(spec_A[3:14]), 1)[0])
print(
    f"2D_MHD: A2/2={A2_mean:.4f} 2*alpha_a*A2/eps_A={2*alpha_a*A2_mean/eps_A:.2f} "
    f"Eb={float(np.mean(Eb_list)):.3f} Eu={float(np.mean(Eu_list)):.3f} A(k)_slope[3..13]={slope_A:.2f}"
)
for sh in r_shifts:
    m2 = mh_m2[sh] / mh_cnt
    m4 = mh_m4[sh] / mh_cnt
    m6 = mh_m6[sh] / mh_cnt
    b2 = mh_b2[sh] / mh_cnt
    b4 = mh_b4[sh] / mh_cnt
    b6 = mh_b6[sh] / mh_cnt
    bnl4 = mh_bnl4[sh] / mh_cnt
    bnl6 = mh_bnl6[sh] / mh_cnt
    D = D_a[sh]
    k2 = -b2 / D
    k4 = -m2 * b4 / (D * m4)
    k6 = -m2 * b6 / (D * m6)
    knl4 = -m2 * bnl4 / (D * m4)
    knl6 = -m2 * bnl6 / (D * m6)
    F4 = m4 / (m2 ** 2)
    H6 = m6 / (m2 ** 3)
    H6_id = 15.0 / (k4 * k6)
    rel_err = abs(H6 - H6_id) / H6
    if abs(k2 - 1.0) > 0.05 or rel_err > 0.08:
        raise ArithmeticError(("2D_MHD stationarity/identity tolerance exceeded", sh, k2, H6, H6_id))
    print(
        f"  sh={sh:2d} r/l_f={sh*18/N:4.2f} | F4={F4:5.3f} H6={H6:6.3f} 15/(k4k6)={H6_id:6.3f} "
        f"rel={rel_err:.3f} | k2={k2:5.3f} k4={k4:5.3f}(nl:{knl4:+.3f}) k6={k6:5.3f}(nl:{knl6:+.3f})"
    )
sig_mh_bin = math.sqrt(mh_m2[sh_bin] / mh_cnt)
mh_drift_line = "  2D_MHD_binned(-b_r/y at sh=6):"
for bi in range(len(drift_edges) - 1):
    y_m = mh_bin_sum_y[bi] / mh_bin_cnt[bi]
    b_m = (sig_mh_bin / D_a[sh_bin]) * (mh_bin_sum_f[bi] / mh_bin_cnt[bi])
    mh_drift_line += f" [{drift_edges[bi]:.0f},{drift_edges[bi+1]:.0f}):{-b_m/y_m:.3f}"
print(mh_drift_line)

print("ALL CHECKS PASSED")
