#!/usr/bin/env python3
"""
Verification script for PC-012475 challenge:
Implements the exact Bialy-Mironov perturbative recursion of PC-012475 and
Koudjinan-Ramirez-Ros (arXiv:2503.07488, Theorem 4 & Sec. 6.3) and verifies:

1. Prong 1 (Exact parameter-rescaling non-invariance):
   Replacing h_k(psi) -> M^k h_k(psi) preserves all hypotheses of PC-012475
   (real-analytic, deg(h_k) <= n*k) and gives the exact identity
       E^{[p/q]}_{tilde_Gamma, eps}(t) == E^{[p/q]}_{Gamma, M*eps}(t).
   Consequently, |E^{[p/q]}_{tilde_Gamma, eps}| / |eps|^{q/n} scales by M^{q/n},
   trivially violating O(|eps|^{q/n}) for any non-vanishing exponential rate.

2. Prong 2 (Unscaled standard ellipse counterexample, n = 2):
   For the unit-normalized integrable ellipse h_eps(psi) = (1 + eps cos(2 psi))^{1/2}
   (deg(h_k) <= 2k, h_eps(psi + pi) = h_eps(psi), even q, chi = 2*ceil(q/4)),
   evaluating the exact degree-(chi-1) perturbative lift phi_eps^{[p/q]}(t) and
   residual E_eps^{[p/q]}(t) along p/q -> 0.45 (e.g., 3/8, 5/12, 7/16, 9/20, 11/24)
   shows sup_t |E_eps^{[p/q]}(t)| / |eps|^{q/2} grows EXPONENTIALLY in q,
   refuting O(exp(-q log(1/|eps|)/n)) = O(|eps|^{q/n}) even WITHOUT rescaling.
"""
import math
import numpy as np

def trig_mul(a, b, max_deg=None):
    """Multiply two real Fourier series represented as dicts {freq: complex_coeff}."""
    res = {}
    for k1, v1 in a.items():
        if v1 == 0:
            continue
        for k2, v2 in b.items():
            if v2 == 0:
                continue
            k = k1 + k2
            if max_deg is not None and abs(k) > max_deg:
                continue
            res[k] = res.get(k, 0.0j) + v1 * v2
    return {k: v for k, v in res.items() if abs(v) > 1e-18}

def compute_perturbative_lift_and_residual(h_coeffs_fn, p, q, chi, eps, n_grid=256):
    """
    Compute the exact degree-(chi-1) perturbative lift
      phi(t) = t - omega/2 + sum_{k=1}^{chi-1} eps^k phi_k(t)
    cancelling E_eps^{[p/q]}(t) = A(t+omega) + A(t) - B(t+omega) + B(t)
    through order eps^{chi-1}, with qZ-harmonics of phi_k (and hence theta_k) zero.

    Uses exact FFT-based formal power series in eps (truncating at order chi-1)
    on a uniform grid of M = n_grid points in [0, 2*pi) (since all trig polynomials
    have bounded degree well below n_grid/2, FFT is exact up to machine precision!).
    """
    omega = 2.0 * math.pi * p / q
    t = np.linspace(0.0, 2.0 * math.pi, n_grid, endpoint=False)
    freqs = np.fft.fftfreq(n_grid, d=1.0 / n_grid)  # integer frequencies

    # Shift operator S(f)(t) = f(t + omega) in Fourier space: multiply mode m by exp(i m omega)
    phase = np.exp(1j * freqs * omega)
    def shift(arr):
        return np.fft.ifft(np.fft.fft(arr) * phase).real

    # Maintain formal series up to degree chi-1 as list of length chi of arrays on grid t
    # phi_pert[k] = phi_k(t) for k = 1..chi-1 (phi_pert[0] = 0; base is t - omega/2)
    phi_s = [np.zeros(n_grid) for _ in range(chi)]
    psi_s = [np.zeros(n_grid) for _ in range(chi)]   # deviation from t
    th_s = [np.zeros(n_grid) for _ in range(chi)]    # deviation from omega/2

    # Helper: formal power series composition f(x0 + dx) given f^(r)(x0)/r!
    def series_mul(a, b, deg):
        out = [np.zeros(n_grid) for _ in range(deg + 1)]
        for i in range(deg + 1):
            for j in range(deg + 1 - i):
                out[i + j] += a[i] * b[j]
        return out

    def series_sin_cos(x0, dx_list, deg):
        """Compute formal series of sin(x0 + sum_{k>=1} dx_k eps^k) and cos(...) up to deg."""
        # sin(x0 + u) = sin(x0) cos(u) + cos(x0) sin(u), with u = sum_{k=1}^deg dx_k eps^k
        sin_u = [np.zeros(n_grid) for _ in range(deg + 1)]
        cos_u = [np.zeros(n_grid) for _ in range(deg + 1)]
        cos_u[0] = np.ones(n_grid)
        u_pow = [np.zeros(n_grid) for _ in range(deg + 1)]
        u_pow[0] = np.ones(n_grid)
        u = [np.zeros(n_grid)] + dx_list[1:deg + 1]
        fact = 1.0
        for r in range(1, deg + 1):
            fact *= r
            # multiply u_pow by u
            new_pow = [np.zeros(n_grid) for _ in range(deg + 1)]
            for i in range(r - 1, deg + 1):
                if not np.any(u_pow[i]):
                    continue
                for j in range(1, deg + 1 - i):
                    new_pow[i + j] += u_pow[i] * u[j]
            u_pow = new_pow
            if r % 2 == 1:
                sgn = 1.0 if ((r - 1) // 2) % 2 == 0 else -1.0
                for k in range(r, deg + 1):
                    sin_u[k] += (sgn / fact) * u_pow[k]
            else:
                sgn = 1.0 if (r // 2) % 2 == 0 else -1.0
                for k in range(r, deg + 1):
                    cos_u[k] += (sgn / fact) * u_pow[k]
        s0, c0 = math.sin(x0), math.cos(x0)
        s_out = [s0 * cos_u[k] + c0 * sin_u[k] for k in range(deg + 1)]
        c_out = [c0 * cos_u[k] - s0 * sin_u[k] for k in range(deg + 1)]
        return s_out, c_out

    def eval_h_series(psi_dev, deg):
        """Return formal series of h_eps(t + psi_dev) and h'_eps(t + psi_dev) up to deg."""
        h_ser = [np.zeros(n_grid) for _ in range(deg + 1)]
        hp_ser = [np.zeros(n_grid) for _ in range(deg + 1)]
        h_ser[0] = np.ones(n_grid)  # h_0 = 1, h'_0 = 0
        # For each k = 1..deg, h_k(t + u) = sum_{r=0}^{deg-k} h_k^(r)(t) u^r / r!
        # Precompute u^r / r!
        u = [np.zeros(n_grid)] + psi_dev[1:deg + 1]
        u_pows = [[np.zeros(n_grid) for _ in range(deg + 1)] for _ in range(deg + 1)]
        u_pows[0][0] = np.ones(n_grid)
        for r in range(1, deg + 1):
            for i in range(r - 1, deg + 1):
                if not np.any(u_pows[r - 1][i]):
                    continue
                for j in range(1, deg + 1 - i):
                    u_pows[r][i + j] += u_pows[r - 1][i] * u[j] / r
        for k in range(1, deg + 1):
            hk = h_coeffs_fn(k, t)  # array on grid t
            # Derivatives via FFT!
            hk_hat = np.fft.fft(hk)
            hk_hat[np.abs(freqs) > 2 * k] = 0.0  # exact trig degree <= 2k
            for r in range(0, deg - k + 1):
                deriv_r = np.fft.ifft(hk_hat * ((1j * freqs) ** r)).real
                deriv_r1 = np.fft.ifft(hk_hat * ((1j * freqs) ** (r + 1))).real
                for m in range(r, deg - k + 1):
                    h_ser[k + m] += deriv_r * u_pows[r][m]
                    hp_ser[k + m] += deriv_r1 * u_pows[r][m]
        return h_ser, hp_ser

    # Solve order by order for k = 1 .. chi - 1:
    # Linearized equation at order k:
    #   sigma(A_k) - delta(B_k) = 0
    # Note A_0 = 0, B_0 = cos(omega/2).
    # Contribution of unknown phi_k to A_k is 0 (since h'_0 = 0),
    # and to B_k is: h_k(t) cos(omega/2) - sin(omega/2) theta_k(t) + known(phi_1..phi_{k-1}).
    # Wait: E_k = (S+I)A_k - (S-I)B_k = (S+I)A_k^{known} - (S-I)B_k^{known} + sin(omega/2) (S-I) theta_k = 0!
    # Wait: theta_k = (S-I) phi_k / 2!
    # So (S-I) theta_k = ((S-I)^2 / 2) phi_k!
    # Check Fourier symbol of (S - I): e^{i m omega} - 1!
    # On non-qZ modes (m % q != 0), (e^{i m omega} - 1)^2 != 0, so
    #   hat{phi}_k(m) = - 2 * hat{R}_k(m) / [sin(omega/2) * (e^{i m omega} - 1)^2] !
    # Let's check the sign!
    # B_k = B_k^{known} - sin(omega/2) * theta_k (since d/dtheta [cos(theta)] = -sin(theta)).
    # E_k = (S+I) A_k - (S-I) B_k = R_k + sin(omega/2) (S-I) theta_k = 0
    # => sin(omega/2) (S-I) theta_k = -R_k
    # => sin(omega/2) ((S-I)^2 / 2) phi_k = -R_k
    # => hat{phi}_k(m) = -2 hat{R}_k(m) / (sin(omega/2) * (e^{i m omega} - 1)^2).
    sin_half = math.sin(omega / 2.0)
    for k in range(1, chi):
        h_ser, hp_ser = eval_h_series(psi_s, k)
        s_th, c_th = series_sin_cos(omega / 2.0, th_s, k)
        A_k = np.zeros(n_grid)
        B_k = np.zeros(n_grid)
        for j in range(k + 1):
            A_k += hp_ser[j] * s_th[k - j]
            B_k += h_ser[j] * c_th[k - j]
        # R_k is E_k evaluated with phi_k = 0
        R_k = (shift(A_k) + A_k) - (shift(B_k) - B_k)
        R_hat = np.fft.fft(R_k)
        phi_hat = np.zeros(n_grid, dtype=np.complex128)
        for idx, m in enumerate(freqs):
            mi = int(round(m))
            if mi % q == 0:
                # qZ-mode of phi_k set to 0; check resonant obstruction is ~0 for k < chi
                scale_k = max(1.0, float(np.max(np.abs(R_hat))) / n_grid)
                assert abs(R_hat[idx]) / n_grid < 1e-10 * scale_k, f"Unexpected qZ mode {mi} at k={k}: {abs(R_hat[idx])/n_grid} (scale {scale_k})"
                phi_hat[idx] = 0.0
            else:
                denom = sin_half * ((np.exp(1j * mi * omega) - 1.0) ** 2)
                phi_hat[idx] = -2.0 * R_hat[idx] / denom
        phi_s[k] = np.fft.ifft(phi_hat).real
        psi_s[k] = 0.5 * (shift(phi_s[k]) + phi_s[k])
        th_s[k] = 0.5 * (shift(phi_s[k]) - phi_s[k])

    # Now evaluate the EXACT finite-eps lift and EXACT residual E_eps^{[p/q]}(t)!
    phi_pert = sum((eps ** k) * phi_s[k] for k in range(1, chi))
    phi_val = t - omega / 2.0 + phi_pert
    psi_val = t + 0.5 * (shift(phi_pert) + phi_pert)
    th_val = omega / 2.0 + 0.5 * (shift(phi_pert) - phi_pert)
    return t, phi_val, psi_val, th_val, shift

# --- PRONG 1: Exact rescaling non-invariance ---
# Compare h_eps(psi) = 1 + eps cos(2 psi) vs tilde_h_eps(psi) = 1 + M * eps cos(2 psi)
def h_cos2(M):
    def fn(k, psi):
        return M * np.cos(2.0 * psi) if k == 1 else np.zeros_like(psi)
    return fn

def eval_E_cos2(M, eps, psi_val, th_val, shift):
    h_v = 1.0 + M * eps * np.cos(2.0 * psi_val)
    hp_v = -2.0 * M * eps * np.sin(2.0 * psi_val)
    A = hp_v * np.sin(th_val)
    B = h_v * np.cos(th_val)
    return (shift(A) + A) - (shift(B) - B)

print("=== Prong 1: Exact parameter-rescaling identity (n=2, p/q=1/6, chi=3) ===")
M_scale = 10.0
eps0 = 1e-3
p, q, chi = 1, 6, 3  # n=2, h_eps(psi+pi)=h_eps(psi) -> chi = ceil(6/2) = 3
_, _, psi1, th1, sh1 = compute_perturbative_lift_and_residual(h_cos2(1.0), p, q, chi, M_scale * eps0)
E1 = eval_E_cos2(1.0, M_scale * eps0, psi1, th1, sh1)
_, _, psi2, th2, sh2 = compute_perturbative_lift_and_residual(h_cos2(M_scale), p, q, chi, eps0)
E2 = eval_E_cos2(M_scale, eps0, psi2, th2, sh2)
diff_scale = np.max(np.abs(E1 - E2))
print(f"  sup |E_{{Gamma, M*eps}}|    = {np.max(np.abs(E1)):.6e}")
print(f"  sup |E_{{tilde_Gamma, eps}}| = {np.max(np.abs(E2)):.6e}")
print(f"  max |difference|          = {diff_scale:.3e}")
assert diff_scale < 1e-14

# --- PRONG 2: Unscaled standard ellipse h_eps(psi) = (1 + eps cos(2 psi))^{1/2} (n = 2) ---
# Taylor coefficients: h_k(psi) = binom(1/2, k) (cos(2 psi))^k, deg(h_k) = 2k = n*k.
def binom_half(k):
    res = 1.0
    for j in range(k):
        res *= (0.5 - j) / (j + 1)
    return res

def h_ellipse(k, psi):
    return binom_half(k) * (np.cos(2.0 * psi) ** k)

def eval_E_ellipse(eps, psi_val, th_val, shift):
    u = 1.0 + eps * np.cos(2.0 * psi_val)
    h_v = np.sqrt(u)
    hp_v = -eps * np.sin(2.0 * psi_val) / np.sqrt(u)
    A = hp_v * np.sin(th_val)
    B = h_v * np.cos(th_val)
    return (shift(A) + A) - (shift(B) - B)

print("\n=== Prong 2: Unscaled ellipse h_eps(psi) = (1 + eps cos(2 psi))^{1/2}, n=2, eps=1e-2 ===")
# Take even q = 4m, p = 2m - 1 (coprime to 4m, p/q = 1/2 - 1/(4m) -> 1/2), chi = 2*ceil(q/4) = q/2!
# Note: for even q=4m, |eps|^{q/n} = |eps|^{q/2} = |eps|^{chi}.
eps_el = 1e-2
ratios = []
for m in [2, 3, 4, 5]:
    q = 4 * m
    p = 2 * m - 1
    assert math.gcd(p, q) == 1
    chi = math.ceil(q / 2)  # n=2, h_eps(psi+pi)=h_eps(psi) -> chi = ceil(q/2) = q/2
    _, _, psi_v, th_v, sh = compute_perturbative_lift_and_residual(h_ellipse, p, q, chi, eps_el, n_grid=256)
    E_v = eval_E_ellipse(eps_el, psi_v, th_v, sh)
    sup_E = float(np.max(np.abs(E_v)))
    target_bound = eps_el ** (q / 2.0)
    ratio = sup_E / target_bound
    ratios.append(ratio)
    print(f"  p/q={p:2d}/{q:2d} ({p/q:.4f}), chi={chi:2d}: sup|E|={sup_E:.4e}, |eps|^(q/2)={target_bound:.4e}, ratio={ratio:.4e}")

# Verify strict exponential blowup of sup|E| / |eps|^{q/2}!
for i in range(1, len(ratios)):
    assert ratios[i] > 5.0 * ratios[i - 1], f"Expected exponential growth, got {ratios}"
assert ratios[-1] > 1e5, f"Expected massive violation > 1e5, got {ratios[-1]}"

print("\nPC-012475 verify.py: ALL CHECKS PASSED.")
