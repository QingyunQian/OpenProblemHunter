"""Verification of nonperturbative S-P weak-link bounds and two-fluid
entrainment Joule envelopes for PC-7191 (SI units).

Covers:
  Suite 1: Exact S-P barrier overlap I(D), universal width ceiling D*I(D)^2,
           and nonperturbative current brackets.
  Suite 2: Channel 1 — Vortex-driven entrainment current at neutron intervortex
           spacing d_n (arXiv:2407.13686 Eq. 12), across lattice and frequency
           conventions (v/d_n, 2*pi*v/d_n, 4*pi*v/d_n), compared with Eq. (20)
           vacuum dipole radiation, vortex-creep heating, and crustal Ohmic heating.
  Suite 3: Channel 2 — Exact two-fluid Andreev-Bashkin entrainment backflow
           modulation of Delta theta_n by moving proton flux tubes across a
           neutron-depleted S-P barrier: 1D FT check, 2D FD Laplace check,
           uniform L^inf phase bound, fundamental (1,1) mode, UV-convergent
           all-harmonics Parseval sum (square & triangular lattices vs exact
           pi/8 continuum integral), and nonlinear sine remainder check.
"""
from math import sinh, cosh, pi, sqrt, log, exp
import numpy as np
from scipy.integrate import quad, dblquad
from scipy.special import k1, iv, modstruve

# Physical constants (exact SI)
mu0 = 1.256637062e-6
c = 299792458.0
h = 6.62607015e-34
hb = h / (2.0 * pi)
q = 1.602176634e-19
mn = 1.67492749804e-27
mp = 1.67262192369e-27

# Illustrative old-star scale inputs (SI)
n_nuc = 0.08e45          # 0.08 fm^-3
gap = 0.2e6 * q          # 0.2 MeV
ef = 40.0e6 * q          # 40 MeV
xi = 50.0e-15            # 50 fm
f0 = n_nuc * gap**2 / ef
B = 1.0e8                # 10^8 T = 10^12 G
R = 1.0e4                # 10 km
Omega = 10.0             # 10 rad/s
tau = 1.0e6 * 31557600.0 # 10^6 yr
sigma_fid = 1.0e14       # S/m
v = R / (4.0 * tau)      # vortex outward drift speed
Jref = n_nuc * v
Omdot = Omega / (2.0 * tau)
creep = 1.0e36 * 0.01 * Omdot
ohm = 4.0 * pi * R**2 * 1000.0 * (B / (mu0 * 1000.0))**2 / sigma_fid
DD = 0.5 * log(30.0)
WIDTH_CEIL = DD**3 / 900.0


def I_overlap(D):
    return (D * cosh(D)**2 - 1.5 * cosh(D) * sinh(D) + 0.5 * D) / (4.0 * sinh(D)**4)


def jc_fid(D, g=0.01):
    return 4.0 * g * f0 * xi * I_overlap(D) / hb


def P_single_mode(D, g, eps, lam_m, k_wave, w_ang, sigma_val, london_on=True):
    K = k_wave**2 + (lam_m**-2 if london_on else 0.0) - (w_ang / c)**2
    J = q * eps * jc_fid(D, g)
    V = 4.0 * pi * R**2 * xi * D
    return V * sigma_val * (mu0 * w_ang * J)**2 / (2.0 * (K**2 + (mu0 * sigma_val * w_ang)**2))


def P_env_single_mode(g, eps, lam_m, k_wave, w_ang, london_on=True):
    K = k_wave**2 + (lam_m**-2 if london_on else 0.0) - (w_ang / c)**2
    j0 = q * eps * 4.0 * g * f0 * xi / hb
    return pi * R**2 * xi * mu0 * w_ang * j0**2 * WIDTH_CEIL / K


print("=" * 78)
print("SUITE 1: NONPERTURBATIVE S-P BARRIER OVERLAP & CURRENT BRACKETS")
print("=" * 78)
print(f"v = {v:.6e} m/s, Jref = n*v = {Jref:.6e} m^-2 s^-1")
print(f"Comparison powers: creep = {creep:.6e} W, fixed Ohmic = {ohm:.6e} W, spin-down = {1e38*Omega*Omdot:.6e} W")
for D in [0.25, 1.0, 3.0, 8.0, 16.0, 20.0, 24.0]:
    Ngrid = 5000
    grid = (np.arange(Ngrid) + 0.5) / Ngrid
    quad_val = float(np.sum((np.sinh(D * grid) * np.sinh(D * (1.0 - grid)) / sinh(D)**2)**2) * D / Ngrid)
    exact_val = I_overlap(D)
    assert abs(quad_val / exact_val - 1.0) < 1e-8
    assert exact_val <= min(D / 30.0, D * exp(-2.0 * D)) + 1e-30
    scale = 0.01 * (D * cosh(D) / sinh(D) - 1.0)
    assert 0.0 < scale < 0.01 * D
    print(f"  D={D:5.2f}: I(D)={exact_val:.6e}, jc/n={jc_fid(D)/n_nuc:.6e} m/s, jc/Jref={jc_fid(D)/Jref:.6e}")

lo, hi = 1.0, 50.0
for _ in range(80):
    mid = 0.5 * (lo + hi)
    if jc_fid(mid) > Jref:
        lo = mid
    else:
        hi = mid
print(f"  Wide-side crossing D_crit (g=0.01) = {0.5*(lo+hi):.10f}")
lower16 = (1.0 - 4.0 * 0.01 * 16.0) * jc_fid(16.0) / Jref
upper20 = 4.0 * 0.01 * f0 * xi / hb * 20.0 * exp(-40.0) / Jref
assert lower16 > 2.53 and upper20 < 0.0033
print(f"  Exact brackets: D=16 lower={lower16:.6f}*nv, D>=20 upper={upper20:.6f}*nv")
for i in range(1, 501):
    D = i * 0.05
    assert D * I_overlap(D)**2 < WIDTH_CEIL
print(f"  Universal width bound D*I(D)^2 < {WIDTH_CEIL:.10e} verified for D in [0.05, 25.0]")

print("\n" + "=" * 78)
print("SUITE 2: CHANNEL 1 — VORTEX-DRIVEN ENTRAINMENT CURRENT (SPACING d_n)")
print("=" * 78)
dn_tri_eff = sqrt(pi * hb / (sqrt(3.0) * 0.9 * mn * Omega))  # arXiv:2407.13686 Eq. (B8)
dn_tri_bare = sqrt(pi * hb / (sqrt(3.0) * mn * Omega))
dn_sq_bare = sqrt(pi * hb / (2.0 * mn * Omega))
print(f"d_n (triangular, m_n*=0.9 m_n, Eq. B8) = {dn_tri_eff:.6e} m")
print(f"d_n (triangular, bare m_n)             = {dn_tri_bare:.6e} m")
print(f"d_n (square, bare m_n)                 = {dn_sq_bare:.6e} m")

# arXiv:2407.13686 Eq. (20) vacuum dipole reference at our (tau, R, Omega)
P_eq20_W = 3.0e7 * (1.0e6 / 1.0e5)**-2 * (R / 1.0e4)**5 * (Omega / 100.0)**1.5 * 1.0e-7
P_eq24_W = 2.0e28 * (1.0e6 / 1.0e5)**-2 * (R / 1.0e4)**5 * (B / 1.0e9)**1.5 * 1.0e-7
print(f"arXiv:2407.13686 Eq. (20) vacuum dipole (neutron vortex channel) = {P_eq20_W:.6e} W")
print(f"arXiv:2407.13686 Eq. (24) vacuum dipole (proton flux-tube channel, NOT bounded here) = {P_eq24_W:.6e} W")

for lat_name, dn_val in [("tri m*=0.9m_n", dn_tri_eff), ("tri bare m_n", dn_tri_bare), ("sq bare m_n", dn_sq_bare)]:
    print(f"\n--- Lattice: {lat_name} (d_n = {dn_val:.6e} m) ---")
    print(f"    v/d_n={v/dn_val:.4e}, 2*pi*v/d_n={2*pi*v/dn_val:.4e}, 4*pi*v/d_n={4*pi*v/dn_val:.4e} rad/s")
    for g, eps, Lfm in [(0.01, 0.03, 60), (0.01, 0.15, 228), (0.10, 0.15, 228), (1.00, 0.15, 228), (1.00, 1.00, 60), (1.00, 1.00, 228)]:
        lam = Lfm * 1.0e-15
        p_1 = P_env_single_mode(g, eps, lam, 2*pi/dn_val, v/dn_val, True)
        p_2pi = P_env_single_mode(g, eps, lam, 2*pi/dn_val, 2*pi*v/dn_val, True)
        p_4pi = P_env_single_mode(g, eps, lam, 4*pi/dn_val, 4*pi*v/dn_val, True)
        # Verify single-mode numerical sweep stays strictly below envelope
        for Dtest in [0.25, 1.0, 3.0]:
            assert P_single_mode(Dtest, g, eps, lam, 2*pi/dn_val, 2*pi*v/dn_val, sigma_fid, True) < p_2pi
        g_crit_2pi = g * sqrt(creep / p_2pi)
        g_crit_4pi = g * sqrt(creep / p_4pi)
        print(f"    g={g:4.2f}, eps={eps:4.2f}, lam={Lfm:3d}fm | P(v/dn)={p_1:.4e} W | P(2pi*v/dn)={p_2pi:.4e} W (creep ratio {p_2pi/creep:.2e}, g_crit={g_crit_2pi:.1f}) | P(4pi*v/dn)={p_4pi:.4e} W (g_crit={g_crit_4pi:.1f})")

# Check fiducial D=1 local Joule dissipation at sigma=10^14 S/m with d_n
lam60 = 60.0e-15
p_d1_fid = P_single_mode(1.0, 0.01, 0.03, lam60, 2*pi/dn_tri_eff, 2*pi*v/dn_tri_eff, sigma_fid, True)
p_d1_nolon = P_single_mode(1.0, 0.01, 0.03, lam60, 2*pi/dn_tri_eff, 2*pi*v/dn_tri_eff, sigma_fid, False)
p_env_nolon = P_env_single_mode(0.01, 0.03, lam60, 2*pi/dn_tri_eff, 2*pi*v/dn_tri_eff, False)
print(f"\n  D=1, sigma=1e14 S/m (tri m*=0.9m_n, 2pi*v/dn): London={p_d1_fid:.4e} W, no-London={p_d1_nolon:.4e} W")
print(f"  No-London global envelope (g=0.01, eps=0.03, 2pi*v/dn): {p_env_nolon:.4e} W")

# Check exact London ratio (k_V / lam^-1)^2
print(f"  Screening check: (k_V * lam_228)^2 = {(2*pi/dn_tri_eff * 228e-15)**2:.3e} (pure London limit K = lam^-2 to 16 digits!)")

print("\n" + "=" * 78)
print("SUITE 3: CHANNEL 2 — EXACT TWO-FLUID FLUX-TUBE ENTRAINMENT BACKFLOW ON Delta theta_n")
print("=" * 78)

# 3A. Exact 1D Fourier transform of v_{p,x}(x0, y) = -(hb/(2 mp)) d_y K0(sqrt(x0^2+y^2)/lam)
x0_t, ky_t = 0.5, 1.3
ft_num, _ = quad(lambda y: k1(np.hypot(x0_t, y)) * (y / np.hypot(x0_t, y)) * np.sin(ky_t * y), -40.0, 40.0, limit=500)
ft_exact = ky_t * pi / sqrt(ky_t**2 + 1.0) * exp(-x0_t * sqrt(ky_t**2 + 1.0))
assert abs(ft_num - ft_exact) / ft_exact < 1e-10
print(f"3A. 1D FT identity check: num={ft_num:.10f}, exact={ft_exact:.10f}, rel_err={abs(ft_num-ft_exact)/ft_exact:.2e}")

# 3B. Exact 2D Finite-Difference Laplace verification for Neumann BC at x=0+/-
Ly = 20.0; Ny = 256; dy = Ly / Ny
y_grid = np.arange(Ny) * dy
f_y = np.zeros(Ny)
for p_img in range(-2, 4):
    yp = y_grid - p_img * Ly
    r_img = np.hypot(x0_t, yp)
    f_y += k1(r_img) * yp / r_img
f_hat = np.fft.fft(f_y) / Ny
freqs = np.fft.fftfreq(Ny, d=dy) * 2.0 * pi
m_check = 3; km = freqs[m_check]
analytic_cm = (-2.0j * pi * np.sign(km) * exp(-x0_t * sqrt(km**2 + 1.0)) / sqrt(km**2 + 1.0)) / Ly
fft_cm = 2.0 * f_hat[m_check] / abs(km)
assert abs(fft_cm - analytic_cm) / abs(analytic_cm) < 1e-6

Nx_fd = 400; Lx = 20.0; dx_fd = Lx / Nx_fd
A_fd = np.zeros((Nx_fd, Nx_fd)); b_fd = np.zeros(Nx_fd, dtype=complex)
A_fd[0, 0] = -2.0 / dx_fd**2 - km**2; A_fd[0, 1] = 2.0 / dx_fd**2
b_fd[0] = -2.0 * f_hat[m_check] / dx_fd
for j in range(1, Nx_fd):
    A_fd[j, j - 1] = 1.0 / dx_fd**2
    A_fd[j, j] = -2.0 / dx_fd**2 - km**2
    if j + 1 < Nx_fd:
        A_fd[j, j + 1] = 1.0 / dx_fd**2
sol_fd = np.linalg.solve(A_fd, b_fd)
fd_cm = 2.0 * sol_fd[0]
rel_fd = abs(fd_cm - analytic_cm) / abs(analytic_cm)
assert rel_fd < 5e-4
print(f"3B. 2D FD Laplace check (mode m={m_check}, k={km:.4f}): FD={fd_cm:.6f}, analytic={analytic_cm:.6f}, rel_err={rel_fd:.2e}")

# 3C. Uniform L^inf bound on single-flux-tube Delta theta_n(y; x0) <= pi * (mn/mp) * |alpha_n|
a_vals = [1e-4, 0.01, 0.1, 0.5, 1.0, 2.0, 5.0]
for a in a_vals:
    val_exact = 0.5 * pi * (iv(0, a) - modstruve(0, a))
    assert 0.0 < val_exact <= 0.5 * pi + 1e-12
print(f"3C. Uniform L^inf bound: sup_{{y,x0}} |Delta theta_n^(ft)| <= pi*(mn/mp)*|alpha_n| (sup_a (pi/2)(I0-L0) = pi/2 = {0.5*pi:.6f})")

# 3D. Exact closed-form continuum integral check: int_0^inf int_0^inf u/((w^2+1)*(u^2+w^2+1)^2) du dw = pi/8
int_val, int_err = dblquad(lambda u, w: u / ((w**2 + 1.0) * (u**2 + w**2 + 1.0)**2), 0.0, np.inf, 0.0, np.inf, epsabs=1e-10, epsrel=1e-9)
assert abs(int_val - pi / 8.0) < 1e-8
print(f"3D. Exact all-harmonics continuum integral check: dblquad={int_val:.10f}, pi/8={pi/8.0:.10f}, err={abs(int_val-pi/8.0):.2e}")

# 3E. Square & Triangular lattice all-harmonics Parseval sum vs continuum integral + nonlinear remainder check
n_phi = 2.0 * q * B / h
d_phi_sq = sqrt(1.0 / n_phi)
k_phi_sq = 2.0 * pi / d_phi_sq
a_tri = sqrt(2.0 / (sqrt(3.0) * n_phi))
print(f"    n_phi = {n_phi:.6e} m^-2, d_phi(sq) = {d_phi_sq:.6e} m, a_tri = {a_tri:.6e} m")

M_sum = 350
m_arr = np.arange(1, M_sum + 1)[:, None]
r_arr = np.arange(1, M_sum + 1)[None, :]
ky_sq = m_arr * k_phi_sq
kx_sq = r_arr * k_phi_sq

n1_t = np.arange(-M_sum, M_sum + 1)[:, None]
n2_t = np.arange(-M_sum, M_sum + 1)[None, :]
kx_t = np.broadcast_to(n1_t * (2.0 * pi / a_tri), (2 * M_sum + 1, 2 * M_sum + 1))
ky_t = -n1_t * (2.0 * pi / (sqrt(3.0) * a_tri)) + n2_t * (4.0 * pi / (sqrt(3.0) * a_tri))
mask_t = (np.abs(kx_t) > 1.0) & (np.abs(ky_t) > 1.0)
kx_tv = np.abs(kx_t[mask_t]); ky_tv = ky_t[mask_t]

print("\n3E. Lattice Parseval sums (square, triangular 0deg, triangular 30deg) vs continuum:")
for Lfm in [60, 228]:
    lam = Lfm * 1.0e-15
    S_sq = float(4.0 * np.sum((mu0 * kx_sq * v / (2.0 * (ky_sq**2 + lam**-2))) * (4.0 * pi * n_phi / (kx_sq**2 + ky_sq**2 + lam**-2))**2))
    S_tri0 = float(np.sum((mu0 * kx_tv * v / (2.0 * (ky_tv**2 + lam**-2))) * (4.0 * pi * n_phi / (kx_tv**2 + ky_tv**2 + lam**-2))**2))
    S_tri30 = float(np.sum((mu0 * np.abs(ky_tv) * v / (2.0 * (kx_tv**2 + lam**-2))) * (4.0 * pi * n_phi / (kx_tv**2 + ky_tv**2 + lam**-2))**2))
    S_cont = pi * mu0 * v * lam**3 * n_phi
    assert S_sq < S_cont and S_tri0 < S_cont and S_tri30 < S_cont
    print(f"  lam={Lfm:3d}fm: S_sq/S_cont={S_sq/S_cont:.5f}, S_tri0/S_cont={S_tri0/S_cont:.5f}, S_tri30/S_cont={S_tri30/S_cont:.5f}")

# 3F. Nonlinear sin(2*phi0 + 2*delta) vs linearized 2*cos(2*phi0)*delta check on a 2D (y, x0) grid!
# Use square lattice at lam=228 fm, xp=0.05, |kap|=0.15 (largest realistic alpha_n = 0.00744)
N2d = 256
lam228 = 228.0e-15
alpha_max = 0.15 * 0.05 / (1.0 + 0.15 * 0.05)
# Build exact periodic Delta theta_n(y, x0) via 2D inverse FFT of c_{m,r}
freqs_2d = np.fft.fftfreq(N2d, d=d_phi_sq / N2d) * 2.0 * pi
KY, KX = np.meshgrid(freqs_2d, freqs_2d, indexing='ij')
C_hat = np.zeros((N2d, N2d), dtype=complex)
nz = (np.abs(KY) > 1.0)
C_hat[nz] = (-4.0j * pi * np.sign(KY[nz]) * (mn / mp) * alpha_max * n_phi) / (KX[nz]**2 + KY[nz]**2 + lam228**-2)
dtheta_2d = np.real(np.fft.ifft2(C_hat * (N2d * N2d)))
max_dtheta = float(np.max(np.abs(dtheta_2d)))
assert max_dtheta < pi * (mn / mp) * alpha_max
# Compute exact Parseval Joule functional for linearized vs exact sin(2*phi0 + 2*dtheta) at phi0=0 and phi0=pi/4
def parseval_functional(field_2d):
    F_hat = np.fft.fft2(field_2d) / (N2d * N2d)
    ac_mask = (np.abs(KX) > 1.0)
    Km = KY[ac_mask]**2 + lam228**-2
    wm = np.abs(KX[ac_mask]) * v
    return float(np.sum((mu0 * wm / (2.0 * Km)) * np.abs(F_hat[ac_mask])**2))

pf_lin = parseval_functional(2.0 * dtheta_2d)
pf_sin_phi0 = parseval_functional(np.sin(2.0 * dtheta_2d))
pf_sin_pi4 = parseval_functional(np.sin(0.5 * pi + 2.0 * dtheta_2d) - 1.0)
print(f"\n3F. Nonlinear sine vs linearized Parseval check (lam=228fm, xp=0.05, |kap|=0.15):")
print(f"    max |Delta theta_n| = {max_dtheta:.5e} rad (L^inf bound = {pi*(mn/mp)*alpha_max:.5e} rad)")
print(f"    pf_sin(phi0=0)/pf_lin = {pf_sin_phi0/pf_lin:.6f}, pf_sin(phi0=pi/4)/pf_lin = {pf_sin_pi4/pf_lin:.6e}")
assert pf_sin_phi0 <= pf_lin * 1.001 and pf_sin_pi4 < 1e-3 * pf_lin

# 3G. Full sensitivity table for Channel 2 (all-harmonics Parseval bound & fundamental (1,1) mode)
print("\n3G. Channel 2 Sensitivity Table (all-harmonics continuum ceiling & exact square-lattice sum):")
for g, eps, Lfm, xp, kap in [
    (0.01, 0.03, 60,  0.01, 0.03),
    (0.01, 0.03, 60,  0.01, 0.15),
    (0.01, 0.15, 228, 0.01, 0.15),
    (0.10, 0.15, 228, 0.01, 0.15),
    (1.00, 0.15, 228, 0.01, 0.15),
    (0.01, 0.15, 228, 0.05, 0.15),
    (1.00, 0.15, 228, 0.05, 0.15),
    (1.00, 1.00, 60,  0.01, 0.15),
    (1.00, 1.00, 228, 0.01, 0.15),
]:
    lam = Lfm * 1.0e-15
    alpha_n = kap * xp / (1.0 + kap * xp)
    A11 = 16.0 * pi * (mn / mp) * alpha_n * n_phi / (2.0 * k_phi_sq**2 + lam**-2)
    S_sq = float(4.0 * np.sum((mu0 * kx_sq * v / (2.0 * (ky_sq**2 + lam**-2))) * (4.0 * pi * n_phi / (kx_sq**2 + ky_sq**2 + lam**-2))**2))
    S_cont = pi * mu0 * v * lam**3 * n_phi
    pref = 4.0 * pi * R**2 * xi * WIDTH_CEIL * (q * eps * 2.0 * 4.0 * g * f0 * xi / hb)**2 * ((mn / mp) * alpha_n)**2
    P_all_sq = pref * S_sq
    P_all_cont = pref * S_cont
    P_11 = P_env_single_mode(g, eps, lam, k_phi_sq, k_phi_sq * v, True) * (2.0 * A11)**2
    print(f"  g={g:4.2f}, eps={eps:4.2f}, lam={Lfm:3d}fm, xp={xp:4.2f}, |kap|={kap:4.2f} | A11={A11:.2e} | P_11={P_11:.3e} W | P_all(sq)={P_all_sq:.3e} W | P_all(cont)={P_all_cont:.3e} W (creep {P_all_cont/creep:.2e})")

print("\nALL PC-7191 VERIFICATION SUITES PASSED!")
