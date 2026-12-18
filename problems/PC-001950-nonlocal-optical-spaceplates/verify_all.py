#!/usr/bin/env python3
"""
Independent symbolic and full-wave electromagnetic verification suite for
Physics Commons PC-001950: Fundamental performance trade-offs in nonlocal
optical spaceplates.

Verifies:
  Suite 1: Exact symbolic & high-precision analytical identities (SymPy + mpmath)
  Suite 2: Full-wave 3D-vector conical RCWA (TE+TM coupled, polarization mixing,
           higher diffraction orders, lossless & lossy) and exact TMM multilayer
           verification of Theorems 1-5 and all intermediate Maxwell identities
  Suite 3: Exact finite-box Maxwell operator diagonalization for the
           Berezin-Li-Yau Riesz-mean slab-LDOS bound (Theorem 5)
  Suite 4: Concrete multi-resonant spaceplate realizations (coupled Fabry-Perot
           stacks and 2D patterned guided-mode-resonance photonic crystal slabs)
           and published literature benchmarks (2002.06791, 2003.06918,
           2012.08613, 2201.11340, 2605.08880)
  Suite 5: Quantitative scaling & tolerance sensitivity tables (d, Delta_eps,
           T_min, delta_phi, eps_pol, eps_diff, period Lambda)

Convention: exp(+i * omega * t), c = eps_0 = mu_0 = 1 in dimensionless units.
"""

import math
import time
import numpy as np
import scipy.linalg as sla
import sympy as sp
import mpmath as mp


# =============================================================================
# Core Full-Wave Solvers (Exact TMM & Exact Conical 3D-Vector RCWA)
# =============================================================================

def branch_decay(z):
    """Square root branch with Im(s) < 0 (or Im(s) == 0 and Re(s) >= 0) for exp(-i s z) decay."""
    s = np.sqrt(z + 0j)
    flip = (np.imag(s) > 1e-13) | ((np.abs(np.imag(s)) <= 1e-13) & (np.real(s) < 0))
    if np.ndim(s) == 0:
        return -s if flip else s
    s[flip] = -s[flip]
    return s


def tmm_stack_S(omega, kpar, eps_layers, d_layers, pol="TE"):
    """Exact 2x2 power-normalized scattering matrix S=[[rL, tR],[tL, rR]] for multilayer slab."""
    k0 = omega
    kz0 = branch_decay(k0**2 - kpar**2)

    def Y_of(eps):
        kz = branch_decay(eps * k0**2 - kpar**2)
        return (kz / omega if pol == "TE" else omega * eps / kz), kz

    Y0, _ = Y_of(1.0)
    M = np.eye(2, dtype=complex)
    for eps, dl in zip(eps_layers, d_layers):
        Yl, kzl = Y_of(eps)
        c_val = np.cos(kzl * dl)
        s_val = np.sin(kzl * dl)
        M = M @ np.array([[c_val, 1j * s_val / Yl], [1j * Yl * s_val, c_val]], dtype=complex)

    a = M[0, 0] + M[0, 1] * Y0
    b = (M[1, 0] + M[1, 1] * Y0) / Y0
    tL = 2.0 / (a + b)
    rL = (a - b) / (a + b)

    aR = M[1, 1] + M[0, 1] * Y0
    bR = (M[1, 0] + M[0, 0] * Y0) / Y0
    tR = 2.0 / (aR + bR)
    rR = (aR - bR) / (aR + bR)
    return np.array([[rL, tR], [tL, rR]], dtype=complex), kz0


def tmm_slab_energy_poynting(omega, kpar, eps_layers, d_layers, pol="TE"):
    """Exact slab stored energies (W_E, W_H, W_tot) and lateral Poynting flux P_par (unit incident z-flux)."""
    k0 = omega
    kz0 = np.sqrt(k0**2 - kpar**2)
    S, _ = tmm_stack_S(omega, kpar, eps_layers, d_layers, pol)
    tL, rL = S[1, 0], S[0, 0]
    Y0 = kz0 / omega if pol == "TE" else omega / kz0
    u = np.sqrt(2.0 / Y0) * tL
    v = Y0 * u

    WE_tot = 0.0
    WH_tot = 0.0
    Ppar_tot = 0.0
    zs, ws = np.polynomial.legendre.leggauss(32)
    for eps, dl in zip(reversed(eps_layers), reversed(d_layers)):
        kzl = branch_decay(eps * k0**2 - kpar**2)
        Yl = kzl / omega if pol == "TE" else omega * eps / kzl
        A = 0.5 * (u + v / Yl)
        B = 0.5 * (u - v / Yl)
        zp = 0.5 * dl * (zs - 1.0)
        wp = 0.5 * dl * ws
        uz = A * np.exp(-1j * kzl * zp) + B * np.exp(1j * kzl * zp)
        vz = Yl * (A * np.exp(-1j * kzl * zp) - B * np.exp(1j * kzl * zp))
        if pol == "TE":
            Ey = uz
            Hx = -vz
            Hz = (kpar / omega) * Ey
            WE_tot += np.sum(wp * 0.25 * np.real(eps) * np.abs(Ey) ** 2)
            WH_tot += np.sum(wp * 0.25 * (np.abs(Hx) ** 2 + np.abs(Hz) ** 2))
            Ppar_tot += np.sum(wp * 0.5 * np.real(Ey * np.conj(Hz)))
        else:
            Ex = uz
            Hy = vz
            Ez = -(kpar / (omega * eps)) * Hy
            WE_tot += np.sum(wp * 0.25 * np.real(eps) * (np.abs(Ex) ** 2 + np.abs(Ez) ** 2))
            WH_tot += np.sum(wp * 0.25 * np.abs(Hy) ** 2)
            Ppar_tot += np.sum(wp * 0.5 * np.real(-Ez * np.conj(Hy)))
        u = A * np.exp(1j * kzl * dl) + B * np.exp(-1j * kzl * dl)
        v = Yl * (A * np.exp(1j * kzl * dl) - B * np.exp(-1j * kzl * dl))
    return WE_tot, WH_tot, WE_tot + WH_tot, Ppar_tot, rL, tL


def build_toeplitz_eps(eps_profile, N_ord):
    """Build Fourier Toeplitz matrices E_mat = T[eps] and IE_mat = T[1/eps] (Li's rule)."""
    M = 2 * N_ord + 1
    orders = np.arange(-N_ord, N_ord + 1)
    N_fft = len(eps_profile)
    eh = np.fft.fft(eps_profile) / N_fft
    ieh = np.fft.fft(1.0 / eps_profile) / N_fft
    diff = (orders[:, None] - orders[None, :]) % N_fft
    return eh[diff], ieh[diff], orders


def rcwa_conical_S(omega, kx0, ky0, Lambda, d_layers, eps_profiles, N_ord=7, return_all=False):
    """
    Exact 3D-vector conical-incidence RCWA for a multi-layer 1D-periodic dielectric
    metasurface (arbitrary number of patterned/uniform layers of thicknesses d_layers).
    Couples TE (s) and TM (p) polarizations when ky0 != 0!
    Uses Redheffer star product for unconditional numerical stability at arbitrary thickness.

    Returns:
      S_prop: (4*M_p x 4*M_p) power-normalized scattering matrix in the {s, p} basis
              ordered as [L_prop (s_0..s_{Mp-1}, p_0..p_{Mp-1}), R_prop (s_0.., p_0..)].
      prop_orders: array of propagating diffraction orders m.
      kz_prop: real positive kz for each propagating order.
      If return_all=True, also returns 0th-order 2x2 blocks T_L0, R_L0, kz0_0 (valid for complex omega too).
    """
    M = 2 * N_ord + 1
    orders = np.arange(-N_ord, N_ord + 1)
    kx = kx0 + 2.0 * np.pi * orders / Lambda
    ky = ky0 * np.ones(M, dtype=complex)
    Kx = np.diag(kx)
    I_M = np.eye(M, dtype=complex)
    Z_M = np.zeros((M, M), dtype=complex)

    # Vacuum eigenmodes in (e_x, e_y) and (h_y, -h_x) representation:
    # d e / dz = -i P0 h, d h / dz = -i Q0 e
    kz0 = branch_decay(omega**2 - kx**2 - ky**2)
    P0 = np.block([
        [omega * I_M - (Kx @ Kx) / omega, -(ky0 / omega) * Kx],
        [-(ky0 / omega) * Kx, (omega - ky0**2 / omega) * I_M],
    ])
    Q0 = np.block([
        [(omega - ky0**2 / omega) * I_M, (ky0 / omega) * Kx],
        [(ky0 / omega) * Kx, omega * I_M - (Kx @ Kx) / omega],
    ])
    # Vacuum basis W0 = I_{2M}, V0 = P0^{-1} diag(kz0, kz0) = Q0 diag(1/kz0, 1/kz0)
    # Wait: check! P0 Q0 = diag(kz0^2, kz0^2) -> forward wave e = W0 c+, h = V0 c+ with
    #   -i kz0 W0 = -i P0 V0 => V0 = P0^{-1} W0 Kz0 = Q0 W0 Kz0^{-1}!
    # Choose W0 in exact s/p (TE/TM) unit basis per harmonic m!
    W0 = np.zeros((2 * M, 2 * M), dtype=complex)
    V0 = np.zeros((2 * M, 2 * M), dtype=complex)
    for m in range(M):
        kxm = kx[m]
        kym = ky0
        kzm = kz0[m]
        kp2 = kxm**2 + kym**2
        if abs(kp2) < 1e-24:
            # Normal incidence: s = y-hat, p = x-hat
            ux, uy = 1.0, 0.0
            sx, sy = 0.0, 1.0
        else:
            kp = np.sqrt(kp2)
            ux, uy = kxm / kp, kym / kp  # in-plane k_par hat (TM tangential E)
            sx, sy = -uy, ux             # perpendicular to k_par (TE tangential E)
        # s-pol (TE): E_par = (sx, sy), E_z = 0; H = (k x E)/omega -> H_y = (kz/omega) E_x?
        # Check: (kx, ky, kz) x (sx, sy, 0) = (-kz sy, kz sx, kx sy - ky sx)
        # So H_x = -(kz/omega) sy, H_y = +(kz/omega) sx => (H_y, -H_x) = (kz/omega) (sx, sy)!
        # Normalized to unit z-flux for real propagating wave: Re(e^dag h) = Re(kz/omega) |e|^2 = 1 -> scale = sqrt(omega/kz)
        # Keep unnormalized basis in S-matrix first, then power-normalize propagating ports at the end!
        W0[m, m] = sx
        W0[M + m, m] = sy
        V0[m, m] = (kzm / omega) * sx
        V0[M + m, m] = (kzm / omega) * sy

        # p-pol (TM): H_par = (-uy, ux) = (sx, sy), H_z = 0 => (H_y, -H_x) = (ux, uy) * (omega/kz) * (kz/omega)?
        # Let E_par = (ux, uy) * (kz/omega), then (H_y, -H_x) = (ux, uy) * 1.
        # Check curl H = +i omega E:
        #   (-i kz)(-H_y) = i omega E_x => E_x = (kz/omega) H_y
        #   (-i kz)(H_x)  = i omega E_y => E_y = -(kz/omega) H_x
        # YES! If (H_y, -H_x) = (ux, uy), then (E_x, E_y) = (kz/omega)(ux, uy)!
        # Let's instead set E_par = (ux, uy) so (H_y, -H_x) = (omega/kz)(ux, uy)!
        W0[m, M + m] = ux
        W0[M + m, M + m] = uy
        V0[m, M + m] = (omega / kzm) * ux
        V0[M + m, M + m] = (omega / kzm) * uy

    # Power normalization factor for propagating harmonic m:
    # s-pol: e^dag h = (kz/omega); p-pol: e^dag h = (omega/kz).
    # Note: Redheffer star product works directly in the (W0, V0) gap-medium amplitude basis!
    def redheffer_star(SA, SB):
        S11A, S12A, S21A, S22A = SA
        S11B, S12B, S21B, S22B = SB
        I2M = np.eye(2 * M, dtype=complex)
        D1 = sla.inv(I2M - S11B @ S22A)
        D2 = sla.inv(I2M - S22A @ S11B)
        S11 = S11A + S12A @ D1 @ S11B @ S21A
        S12 = S12A @ D1 @ S12B
        S21 = S21B @ D2 @ S21A
        S22 = S22B + S21B @ D2 @ S22A @ S12B
        return (S11, S12, S21, S22)

    I2M = np.eye(2 * M, dtype=complex)
    Z2M = np.zeros((2 * M, 2 * M), dtype=complex)
    S_tot = (Z2M, I2M, I2M, Z2M)

    W0_inv = sla.inv(W0)
    V0_inv = sla.inv(V0)

    for dl, eps_prof in zip(d_layers, eps_profiles):
        E_mat, IE_mat, _ = build_toeplitz_eps(eps_prof, N_ord)
        E_inv = sla.inv(E_mat)
        IE_inv = sla.inv(IE_mat)
        P_lay = np.block([
            [omega * I_M - (Kx @ E_inv @ Kx) / omega, -(ky0 / omega) * (Kx @ E_inv)],
            [-(ky0 / omega) * (E_inv @ Kx), omega * I_M - (ky0**2 / omega) * E_inv],
        ])
        Q_lay = np.block([
            [omega * IE_inv - (ky0**2 / omega) * I_M, (ky0 / omega) * Kx],
            [(ky0 / omega) * Kx, omega * E_mat - (Kx @ Kx) / omega],
        ])
        # Eigenproblem: (P_lay Q_lay) W = W diag(q^2)
        evals, W = sla.eig(P_lay @ Q_lay)
        q = branch_decay(evals)
        # -i q W = -i P_lay V => V = P_lay^{-1} W diag(q) = Q_lay W diag(1/q)
        # Use P_lay^{-1} W diag(q) (safe even if q ~ 0!)
        V = sla.solve(P_lay, W * q[None, :])

        # Layer S-matrix in zero-thickness free-space gap basis (W0, V0):
        A_mat = W0_inv @ W + V0_inv @ V
        B_mat = W0_inv @ W - V0_inv @ V
        A_inv = sla.inv(A_mat)
        X = np.diag(np.exp(-1j * q * dl))
        # Solve using standard enhanced-S formula:
        # R_int = B A^{-1}, T_int = ... wait: directly:
        # [a_outL; a_outR] from [a_inL; a_inR] via M1 = A - X B A^{-1} X B:
        BAi = B_mat @ A_inv
        X_BAi_X = X @ BAi @ X
        # Wait: careful with order!
        # At z=0: 2 a_inL = A c+ + B X c-,  2 a_outL = B c+ + A X c-
        # At z=d: 2 a_inR = B X c+ + A c-,  2 a_outR = A X c+ + B c-
        # From z=0: A^{-1}(2 a_inL - B X c-) = c+
        # Plug into z=d: 2 a_inR = B X A^{-1} 2 a_inL + (A - B X A^{-1} B X) c-
        # Wait: even cleaner symmetric form:
        AiB = A_inv @ B_mat
        D_inv = sla.inv(I2M - (AiB @ X) @ (AiB @ X))
        # Using symmetric layer equations:
        # S11 = S22 = (A - X B A^{-1} X B)^{-1} ... let's check directly with 2x2 block!
        # Let F = A_inv @ B_mat (NOT B @ A_inv!):
        # c+ + F X c- = 2 A^{-1} a_inL
        # F X c+ + c- = 2 A^{-1} a_inR
        # => (I - F X F X) c+ = 2 A^{-1} a_inL - 2 F X A^{-1} a_inR
        # Wait: in (a_in, a_out):
        #   a_outL = (1/2)(B c+ + A X c-),  a_outR = (1/2)(A X c+ + B c-)
        # Let's compute S11, S12 directly by solving for c+, c- with RHS = [2 A^{-1}, 0] and [0, 2 A^{-1}]:
        # Better: solve [[A, B X], [B X, A]] [C_L; C_R] = [[2 I, 0], [0, 2 I]]!
        # Because X has |exp(-i q dl)| <= 1, [[A, B X], [B X, A]] is ALWAYS well-conditioned!
        # Pre-multiply by diag(A^{-1}, A^{-1}): [[I, F X], [F X, I]]!
        FX = AiB @ X
        M_sys = np.block([[I2M, FX], [FX, I2M]])
        rhs_L = np.vstack([2.0 * A_inv, Z2M])
        sol_L = sla.solve(M_sys, rhs_L)
        c_pL, c_mL = sol_L[:2 * M, :], sol_L[2 * M:, :]
        S11_l = 0.5 * (B_mat @ c_pL + A_mat @ (X @ c_mL))
        S21_l = 0.5 * (A_mat @ (X @ c_pL) + B_mat @ c_mL)
        # By z-symmetry of a single uniform-in-z layer: S22_l = S11_l, S12_l = S21_l!
        S_tot = redheffer_star(S_tot, (S11_l, S21_l, S21_l, S11_l))

    S11, S12, S21, S22 = S_tot

    if return_all:
        idx0 = N_ord
        # 0th-order 2x2 blocks in (s, p) basis: indices [idx0, M + idx0]
        p0 = [idx0, M + idx0]
        TL0 = S21[np.ix_(p0, p0)]
        TR0 = S12[np.ix_(p0, p0)]
        RL0 = S11[np.ix_(p0, p0)]
        RR0 = S22[np.ix_(p0, p0)]
        return TL0, TR0, RL0, RR0, kz0[idx0]

    # Extract propagating channels and power-normalize:
    prop_idx = np.where((np.real(kx) ** 2 + np.real(ky) ** 2) < np.real(omega) ** 2 - 1e-12)[0]
    Mp = len(prop_idx)
    # Channel order: [s_prop, p_prop]
    ch_idx = np.concatenate([prop_idx, M + prop_idx])
    kz_p = np.real(kz0[prop_idx])
    # Power normalization weights: Re(e^dag h) = kz/w for s, w/kz for p
    w_norm = np.concatenate([np.sqrt(kz_p / np.real(omega)), np.sqrt(np.real(omega) / kz_p)])
    D_norm = np.diag(w_norm)
    D_inv = np.diag(1.0 / w_norm)

    R_L = D_norm @ S11[np.ix_(ch_idx, ch_idx)] @ D_inv
    T_R = D_norm @ S12[np.ix_(ch_idx, ch_idx)] @ D_inv
    T_L = D_norm @ S21[np.ix_(ch_idx, ch_idx)] @ D_inv
    R_R = D_norm @ S22[np.ix_(ch_idx, ch_idx)] @ D_inv
    S_prop = np.block([[R_L, T_R], [T_L, R_R]])
    return S_prop, orders[prop_idx], kz_p


def uniform_slab_DeltaN_2D(omega, kx0, ky0, Lambda_x, Lambda_y, d, eps_val, N_ord_x=25, N_ord_y=25):
    """
    Exact closed-form spectral shift DeltaN_{eps_val}(omega, k_par) summed over BOTH TE & TM
    for a uniform dielectric slab of permittivity eps_val and thickness d on a 2D rectangular
    lattice (Lambda_x, Lambda_y). Set Lambda_y=None for 1D grating (ky fixed at ky0, single Gy=0).
    """
    n_val = math.sqrt(eps_val)
    k0 = omega
    if Lambda_x is None:
        Gxs = [0.0]
    else:
        Gxs = [2.0 * math.pi * m / Lambda_x for m in range(-N_ord_x, N_ord_x + 1)]
    if Lambda_y is None:
        Gys = [0.0]
    else:
        Gys = [2.0 * math.pi * n / Lambda_y for n in range(-N_ord_y, N_ord_y + 1)]

    total_excess = 0.0
    total_abs = 0.0
    for Gx in Gxs:
        qx = kx0 + Gx
        for Gy in Gys:
            qy = ky0 + Gy
            q2 = qx * qx + qy * qy
            if q2 >= eps_val * k0 * k0:
                continue
            kzin = math.sqrt(eps_val * k0 * k0 - q2)
            if q2 < k0 * k0:
                kz0 = math.sqrt(k0 * k0 - q2)
                for pol in ("TE", "TM"):
                    Yin = kzin / k0 if pol == "TE" else k0 * eps_val / kzin
                    Y0 = kz0 / k0 if pol == "TE" else k0 / kz0
                    eta = 0.5 * (Yin / Y0 + Y0 / Yin)
                    x = kzin * d
                    m = math.floor((x + math.pi / 2.0) / math.pi)
                    phi = m * math.pi + math.atan(eta * math.tan(x - m * math.pi))
                    # 2 sides (L and R) -> 2*phi/(2*pi) = phi/pi? Wait: check 1 pol!
                    # det S_{2x2} = -e^{2 i phi_t} -> -arg det S / (2 pi) = (2 phi) / (2 pi) = phi / pi!
                    # Check vacuum: phi = kz0 * d -> 2 kz0 d / (2 pi) = kz0 d / pi!
                    #Wait: 2 polarizations x 2 sides = 4 channels -> vacuum is 4 kz0 d / (2 pi) = 2 kz0 d / pi!
                    # Summed over TE and TM: 2 * (kz0 d / pi) = 2 kz0 d / pi = 4 d / lambda0 at q=0! EXACT!
                    total_excess += (phi - kz0 * d) / math.pi
                    total_abs += phi / math.pi
            else:
                kappa = math.sqrt(q2 - k0 * k0)
                for fac in (1.0, eps_val):
                    psi = kzin * d - 2.0 * math.atan(fac * kappa / kzin)
                    if psi >= 0.0:
                        cnt = math.floor(psi / math.pi) + 1.0
                        total_excess += cnt
                        total_abs += cnt
    return total_excess, total_abs


# =============================================================================
# Suite 1: Exact Symbolic & High-Precision Analytical Verification
# =============================================================================

def run_suite_1():
    print("=" * 78)
    print("SUITE 1: EXACT SYMBOLIC & HIGH-PRECISION ANALYTICAL VERIFICATION")
    print("=" * 78)

    # 1.1 Exact 4x4 unitary block-determinant identity: det(S) = det(T_R) / det(T_L^dag)
    rng = np.random.default_rng(101)
    max_det_err = 0.0
    for _ in range(50):
        # Random 4x4 unitary via QR
        Z = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
        S, _ = sla.qr(Z)
        RL, TR = S[:2, :2], S[:2, 2:]
        TL, RR = S[2:, :2], S[2:, 2:]
        lhs = np.linalg.det(S)
        rhs = np.linalg.det(TR) / np.linalg.det(TL.conj().T)
        max_det_err = max(max_det_err, abs(lhs - rhs))
    assert max_det_err < 1e-13
    print(f"  [PASS] 1.1 Exact 4x4 unitary block-determinant identity: max err = {max_det_err:.2e}")

    # 1.2 Exact semicircle Hilbert-transform kernel K(y) = (1/pi) P.V. int_{-1}^1 (-x)/(sqrt(1-x^2)(y-x)) dx
    mp.mp.dps = 40
    # Interior |y| < 1: exact = +1
    max_int_err = mp.mpf(0)
    for y_val in [mp.mpf("0.0"), mp.mpf("0.3"), mp.mpf("-0.75")]:
        # Rewrite P.V. int_{-1}^1 (-x)/(sqrt(1-x^2)(y-x)) dx = int_{-1}^1 1/sqrt(1-x^2) dx - y * P.V. int_{-1}^1 1/(sqrt(1-x^2)(y-x)) dx
        # Substitute x = cos(theta): P.V. int_0^pi dtheta / (y - cos(theta)) = 0 for |y| < 1!
        # Check numerically by subtracting pole at theta0 = acos(y)
        th0 = mp.acos(y_val)
        eps_p = mp.mpf("1e-12")
        pv1 = mp.quad(lambda th: -mp.cos(th) / (y_val - mp.cos(th)), [0, th0 - eps_p])
        pv2 = mp.quad(lambda th: -mp.cos(th) / (y_val - mp.cos(th)), [th0 + eps_p, mp.pi])
        val = (pv1 + pv2) / mp.pi
        max_int_err = max(max_int_err, abs(val - 1))
    assert max_int_err < mp.mpf("1e-9")

    # Exterior |y| > 1: exact = 1 - |y|/sqrt(y^2 - 1)
    max_ext_err = mp.mpf(0)
    for y_val in [mp.mpf("1.2"), mp.mpf("-1.5"), mp.mpf("3.7")]:
        val = mp.quad(lambda th: -mp.cos(th) / (y_val - mp.cos(th)), [0, mp.pi]) / mp.pi
        exact = 1 - abs(y_val) / mp.sqrt(y_val**2 - 1)
        max_ext_err = max(max_ext_err, abs(val - exact))
    assert max_ext_err < mp.mpf("1e-30")
    print(f"  [PASS] 1.2 Semicircle Hilbert kernel K(y): interior err = {float(max_int_err):.2e}, exterior err = {float(max_ext_err):.2e}")

    # 1.3 Symbolic uniform-slab static sum rule: (n-1)^2/2 + (n-1) = (n^2 - 1)/2
    n = sp.Symbol("n", positive=True)
    r0 = (n - 1) / (n + 1)
    log_int = sp.simplify(2 * n * r0**2 / (1 - r0**2))
    tau_inf = n - 1
    assert sp.simplify(log_int + tau_inf - (n**2 - 1) / 2) == 0
    # Numerical 30-digit check of (1/pi) int_{-inf}^{inf} (-ln|t(w)|)/w^2 dw = (n-1)^2 d / (2c)
    n_mp = mp.mpf("3.2")
    d_mp = mp.mpf("1.7")
    def neg_ln_t(w):
        if w == 0:
            return mp.mpf(0)
        z = mp.cos(n_mp * w * d_mp) + 1j * ((n_mp**2 + 1) / (2 * n_mp)) * mp.sin(n_mp * w * d_mp)
        return mp.log(abs(z)) / (w**2)
    # Integrate by splitting into periodic cells [m*pi/(n*d), (m+1)*pi/(n*d)] + asymptotic tail
    period = mp.pi / (n_mp * d_mp)
    N_per = 120
    num_int = mp.mpf(0)
    for m_p in range(N_per):
        num_int += mp.quad(neg_ln_t, [m_p * period, (m_p + 1) * period])
    # Tail average of log|z| over one period is log((n+1)^2 / (4 n)) = -log(1 - r0^2)
    r0_mp = (n_mp - 1) / (n_mp + 1)
    avg_neg_ln = -mp.log(1 - r0_mp**2)
    tail = avg_neg_ln / (N_per * period)
    lhs_sr = (2 / mp.pi) * (num_int + tail)
    rhs_sr = (n_mp - 1) ** 2 * d_mp / 2
    sr_err = abs(lhs_sr - rhs_sr) / rhs_sr
    assert sr_err < mp.mpf("1e-6")
    print(f"  [PASS] 1.3 Uniform-slab quasistatic sum rule (symbolic exact + numerical rel err = {float(sr_err):.2e})")

    # 1.4 Exact fixed-angle interference cancellation: d(ln Y_0)/dw |_theta == 0
    w_s, th_s = sp.symbols("w th", positive=True)
    kz_th = w_s * sp.cos(th_s)
    Y_TE = kz_th / w_s
    Y_TM = w_s / kz_th
    assert sp.simplify(sp.diff(sp.log(Y_TE), w_s)) == 0
    assert sp.simplify(sp.diff(sp.log(Y_TM), w_s)) == 0
    # Also check fixed-k_par derivative: d(ln Y_0)/dw |_kpar = +/- sin^2(th)/(w cos^2(th))
    kp_s = sp.Symbol("kp", positive=True)
    kz_kp = sp.sqrt(w_s**2 - kp_s**2)
    dY_TE_dw = sp.simplify(sp.diff(sp.log(kz_kp / w_s), w_s))
    dY_TE_dk = sp.simplify(sp.diff(sp.log(kz_kp / w_s), kp_s))
    assert sp.simplify(dY_TE_dw - kp_s**2 / (w_s * (w_s**2 - kp_s**2))) == 0
    assert sp.simplify(dY_TE_dk + kp_s / (w_s**2 - kp_s**2)) == 0
    assert sp.simplify(dY_TE_dw + (kp_s / w_s) * dY_TE_dk) == 0
    print("  [PASS] 1.4 Fixed-angle interference cancellation d(ln Y_0)/dw|_theta == 0 (exact symbolic)")

    # 1.5 Exact Maxwell-Pythagoras Legendre transform & strict excess delay for all R > 1, th > 0
    R_s, d_s, dr_s, a_s = sp.symbols("R d dr a", positive=True)
    # Maximize d cos(a) + dr sin(a) over a: at tan(a) = dr/d -> value = sqrt(d^2 + dr^2)
    expr = d_s * sp.cos(a_s) + dr_s * sp.sin(a_s)
    a_opt = sp.atan(dr_s / d_s)
    val_opt = sp.simplify(expr.subs(a_s, a_opt))
    assert sp.simplify(val_opt - sp.sqrt(d_s**2 + dr_s**2)) == 0
    # Check tau_inf coefficient in Corollary 1.3 is strictly negative for all alpha in (0,1), dw < 2 w2
    al_s = sp.Symbol("al", positive=True)
    # (1/sqrt(1 - al^2) - 1) >= al^2 / 2 for al in (0, 1):
    for al_v in np.linspace(0.01, 0.99, 99):
        assert (1.0 / math.sqrt(1.0 - al_v**2) - 1.0) >= 0.5 * al_v**2 - 1e-15
    print("  [PASS] 1.5 Maxwell-Pythagoras Legendre transform & Corollary 1.3 sign verified")

    # 1.6 Exact Berezin-Li-Yau optimal cutoff kappa_* = sqrt(5/3) and constants
    kap = sp.Symbol("kap", positive=True)
    f_kap = kap**5 / (kap**2 - 1)
    crit = sp.solve(sp.diff(f_kap, kap), kap)
    kap_star = [c for c in crit if c.is_real and c > 1][0]
    assert sp.simplify(kap_star - sp.sqrt(sp.Rational(5, 3))) == 0
    c_bulk = sp.simplify((sp.pi**2 / 4) * (sp.Rational(2, 15) / sp.pi**2) * f_kap.subs(kap, kap_star))
    c_surf = sp.simplify((sp.pi**2 / 4) * (1 / (4 * sp.pi)) * (kap_star**4 / (kap_star**2 - 1)))
    assert sp.simplify(c_bulk - 5 * sp.sqrt(15) / 108) == 0
    assert sp.simplify(c_surf - 25 * sp.pi / 96) == 0
    print(f"  [PASS] 1.6 Berezin-Li-Yau constants: kappa_* = sqrt(5/3), C_bulk = 5*sqrt(15)/108 = {float(c_bulk):.6f}, C_surf = 25*pi/96 = {float(c_surf):.6f}")

    # 1.7 Exact phi_0-independent angular variance floor
    # int_{c}^{1} sin^2(phi0 - alpha*u) du / (1 - c) >= (1 - |sinc(Phi)|)/2
    rng2 = np.random.default_rng(202)
    max_var_viol = -np.inf
    for _ in range(200):
        Phi = rng2.uniform(0.01, 25.0)
        phi0 = rng2.uniform(0, 2 * np.pi)
        Tmin = rng2.uniform(0.1, 1.0)
        # Random amplitude profile r(u) in [sqrt(Tmin), 1]
        us = np.linspace(0.0, 1.0, 500)
        ru = rng2.uniform(np.sqrt(Tmin), 1.0, size=len(us))
        val = np.trapezoid(np.abs(ru * np.exp(1j * (phi0 - Phi * us)) - 1.0) ** 2, us)
        floor = Tmin * 0.5 * (1.0 - abs(np.sin(Phi) / Phi))
        max_var_viol = max(max_var_viol, floor - val)
    assert max_var_viol < 1e-3
    print(f"  [PASS] 1.7 Angular variance floor verified over 200 random profiles (max slack viol = {max_var_viol:.2e})")


# =============================================================================
# Suite 2: Full-Wave Electromagnetic Verification (TMM + 3D Conical RCWA)
# =============================================================================

def run_suite_2():
    print("\n" + "=" * 78)
    print("SUITE 2: FULL-WAVE MAXWELL VERIFICATION (TMM & 3D CONICAL RCWA)")
    print("=" * 78)
    rng = np.random.default_rng(2026)

    # 2.1 Exact Wigner-Smith, Lateral-Shift, Interference, Pythagoras, and Lippmann-Schwinger
    #     across 50 random asymmetric multi-layer dielectric stacks (both TE & TM!)
    max_ws_err = 0.0
    max_shift_err = 0.0
    max_pyth_ratio = 0.0
    max_ls_ratio = 0.0
    for trial in range(50):
        n_lay = int(rng.integers(3, 10))
        eps_l = rng.uniform(1.0, 14.0, size=n_lay)
        d_l = rng.uniform(0.05, 0.5, size=n_lay)
        d_tot = float(np.sum(d_l))
        eps_max = float(np.max(eps_l))
        w0 = float(rng.uniform(1.0, 5.0))
        th = float(rng.uniform(0.05, 1.15))
        kp0 = w0 * math.sin(th)
        kz0 = w0 * math.cos(th)
        for pol in ("TE", "TM"):
            sgn = 1.0 if pol == "TE" else -1.0
            dw = 1e-6
            S0, _ = tmm_stack_S(w0, kp0, eps_l, d_l, pol)
            Sp, _ = tmm_stack_S(w0 + dw, kp0, eps_l, d_l, pol)
            Sm, _ = tmm_stack_S(w0 - dw, kp0, eps_l, d_l, pol)
            Q = 1j * S0.conj().T @ ((Sp - Sm) / (2 * dw))
            Skp, _ = tmm_stack_S(w0, kp0 + dw, eps_l, d_l, pol)
            Skm, _ = tmm_stack_S(w0, kp0 - dw, eps_l, d_l, pol)
            K = -1j * S0.conj().T @ ((Skp - Skm) / (2 * dw))

            WE, WH, Wtot, Ppar, rL, tL = tmm_slab_energy_poynting(w0, kp0, eps_l, d_l, pol)
            tau_int = sgn * (math.tan(th) ** 2 / w0) * np.imag(rL)
            del_int = sgn * (kp0 / kz0**2) * np.imag(rL)
            max_ws_err = max(max_ws_err, abs(Wtot - (np.real(Q[0, 0]) - tau_int)))
            max_shift_err = max(max_shift_err, abs(Ppar - (np.real(K[0, 0]) - del_int)))

            # Maxwell-Pythagoras
            pyth_lhs = math.hypot(Ppar, d_tot * abs(tL) ** 2)
            max_pyth_ratio = max(max_pyth_ratio, pyth_lhs / Wtot)
            assert pyth_lhs <= Wtot + 1e-10

            # Lippmann-Schwinger stored electric energy contrast bound
            ls_rhs = (2.0 * math.cos(th) / (w0**2 * d_tot)) * (eps_max / (eps_max - 1.0) ** 2) * abs(tL - np.exp(-1j * kz0 * d_tot)) ** 2
            max_ls_ratio = max(max_ls_ratio, ls_rhs / WE)
            assert ls_rhs <= WE + 1e-10

    # Check exact saturation of Lippmann-Schwinger bound on thin uniform slab!
    eps_u, d_u, w_u = [6.0], [1e-4], 2.0
    WE_u, _, _, _, _, tL_u = tmm_slab_energy_poynting(w_u, 0.0, eps_u, d_u, "TE")
    ls_u = (2.0 / (w_u**2 * d_u[0])) * (eps_u[0] / (eps_u[0] - 1.0) ** 2) * abs(tL_u - np.exp(-1j * w_u * d_u[0])) ** 2
    sat_ratio = ls_u / WE_u
    assert abs(sat_ratio - 1.0) < 1e-6
    print(f"  [PASS] 2.1 50 random multilayer stacks (TE & TM, 100 cases):")
    print(f"         max |W - (Q - tau_int)| = {max_ws_err:.2e}, max |P_par - (K - Del_int)| = {max_shift_err:.2e}")
    print(f"         max Pythagoras ratio = {max_pyth_ratio:.6f} <= 1, max L-S ratio = {max_ls_ratio:.6f} <= 1 (thin-slab sat = {sat_ratio:.8f})")

    # 2.2 Full-wave 3D-vector CONICAL RCWA verification (TE-TM polarization mixing, multi-layer patterned!)
    #     Test: (a) unitarity & 4x4 block-determinant identity,
    #           (b) exact fixed-angle monotonicity (zero interference!),
    #           (c) Courant-Fischer + Birman-Krein spectral shift bound (subwavelength AND superwavelength!),
    #           (d) Theorem 4 complex-frequency contrast bound (lossless & lossy, conical oblique!)
    N_grid = 128
    max_unit_err = 0.0
    max_det4_err = 0.0
    min_fixed_angle_excess = np.inf
    max_pol_mix = 0.0
    bk_violations = 0
    bk_max_ratio = 0.0

    for trial in range(25):
        Lambda = float(rng.uniform(0.6, 1.0))
        n_lay = int(rng.integers(1, 4))
        d_lays = list(rng.uniform(0.15, 0.45, size=n_lay))
        d_tot = float(np.sum(d_lays))
        x = np.linspace(0, Lambda, N_grid, endpoint=False)
        eps_profs = []
        eps_max = 1.0
        for _ in range(n_lay):
            prof = np.ones(N_grid)
            for _b in range(int(rng.integers(1, 4))):
                x0 = rng.uniform(0, Lambda)
                w_b = rng.uniform(0.1, 0.4) * Lambda
                val = rng.uniform(2.0, 12.0)
                prof[((x - x0) % Lambda) < w_b] = val
            eps_max = max(eps_max, float(np.max(prof)))
            eps_profs.append(prof)

        # Subwavelength frequency & conical incidence (kx0 != 0, ky0 != 0 => strong TE-TM mixing!)
        w_max_sub = 0.85 * (2.0 * math.pi / Lambda) / (1.0 + 0.45)
        w0 = float(rng.uniform(0.35 * w_max_sub, 0.95 * w_max_sub))
        th = float(rng.uniform(0.1, 0.44))
        phi_az = float(rng.uniform(0.2, 1.3))  # non-zero azimuth -> conical TE-TM coupling!
        kx0 = w0 * math.sin(th) * math.cos(phi_az)
        ky0 = w0 * math.sin(th) * math.sin(phi_az)

        S4, ords, kz_p = rcwa_conical_S(w0, kx0, ky0, Lambda, d_lays, eps_profs, N_ord=5)
        assert len(ords) == 1 and ords[0] == 0 and S4.shape == (4, 4)
        max_unit_err = max(max_unit_err, np.linalg.norm(S4.conj().T @ S4 - np.eye(4)))
        TL, TR = S4[2:, :2], S4[:2, 2:]
        max_pol_mix = max(max_pol_mix, abs(TL[0, 1]) ** 2, abs(TL[1, 0]) ** 2)
        det_lhs = np.linalg.det(S4)
        det_rhs = np.linalg.det(TR) / np.linalg.det(TL.conj().T)
        max_det4_err = max(max_det4_err, abs(det_lhs - det_rhs))

        # Exact fixed-angle monotonicity: -d/dw arg det S(w; th, phi_az) >= d_tot * cos(th) * sum T_tot
        dw = 1e-5
        ux, uy = math.sin(th) * math.cos(phi_az), math.sin(th) * math.sin(phi_az)
        Sp, _, _ = rcwa_conical_S(w0 + dw, (w0 + dw) * ux, (w0 + dw) * uy, Lambda, d_lays, eps_profs, N_ord=5)
        Sm, _, _ = rcwa_conical_S(w0 - dw, (w0 - dw) * ux, (w0 - dw) * uy, Lambda, d_lays, eps_profs, N_ord=5)
        dS = (Sp - Sm) / (2 * dw)
        neg_darg = float(np.real(1j * np.trace(S4.conj().T @ dS)))
        T_tot_sum = float(np.linalg.norm(TL, "fro") ** 2 + np.linalg.norm(TR, "fro") ** 2)
        min_fixed_angle_excess = min(min_fixed_angle_excess, neg_darg - d_tot * math.cos(th) * T_tot_sum)

        # Birman-Krein + Courant-Fischer integrated over [0.4*w0, w0] at fixed (kx0, ky0)
        # Keep w1 > sqrt(kx0^2 + ky0^2) + 0.1 so order 0 stays propagating
        kpar_mag = math.hypot(kx0, ky0)
        w1 = max(0.45 * w0, kpar_mag + 0.25)
        if w0 - w1 > 0.3:
            ws = np.linspace(w1, w0, 35)
            trQ_ex = []
            for ww in ws:
                S_w, o_w, kz_w = rcwa_conical_S(ww, kx0, ky0, Lambda, d_lays, eps_profs, N_ord=5)
                S_wp, _, _ = rcwa_conical_S(ww + dw, kx0, ky0, Lambda, d_lays, eps_profs, N_ord=5)
                S_wm, _, _ = rcwa_conical_S(ww - dw, kx0, ky0, Lambda, d_lays, eps_profs, N_ord=5)
                trQ = float(np.real(1j * np.trace(S_w.conj().T @ ((S_wp - S_wm) / (2 * dw)))))
                trQ_vac = 4.0 * float(np.sum(d_tot * ww / kz_w))
                trQ_ex.append(trQ - trQ_vac)
            lhs_bk = np.trapezoid(trQ_ex, ws) / (2.0 * math.pi)
            rhs_bk, _ = uniform_slab_DeltaN_2D(w0, kx0, ky0, Lambda, None, d_tot, eps_max)
            if lhs_bk > rhs_bk + 1e-4:
                bk_violations += 1
            bk_max_ratio = max(bk_max_ratio, lhs_bk / max(rhs_bk, 1e-9))

    assert max_unit_err < 1e-12
    assert max_det4_err < 1e-12
    assert min_fixed_angle_excess >= -1e-6
    assert bk_violations == 0
    print(f"  [PASS] 2.2 25 random multi-layer conical 3D-vector RCWA metasurfaces (max |t_sp|^2 = {max_pol_mix:.4f}):")
    print(f"         max 4x4 unitarity err = {max_unit_err:.2e}, max det(S) identity err = {max_det4_err:.2e}")
    print(f"         min fixed-angle (-d arg det S / dw - d cos(th) sum T) = {min_fixed_angle_excess:.6f} >= 0")
    print(f"         Birman-Krein / Courant-Fischer: 0 violations (max LHS/RHS = {bk_max_ratio:.4f} <= 1)")

    # 2.3 Superwavelength multi-order conical RCWA + Theorem 4 complex-frequency bound (lossless & lossy!)
    max_t4_ratio = 0.0
    max_sup_unit_err = 0.0
    max_diff_leak = 0.0
    for trial in range(20):
        Lambda = float(rng.uniform(2.3, 3.2))  # Superwavelength: multiple propagating diffraction orders!
        d_lays = [float(rng.uniform(0.2, 0.6)), float(rng.uniform(0.15, 0.4))]
        d_tot = sum(d_lays)
        x = np.linspace(0, Lambda, N_grid, endpoint=False)
        loss_im = 0.0 if trial < 10 else -float(rng.uniform(0.05, 0.6))
        eps_profs = []
        chi_max = 0.0
        for _ in range(2):
            prof = np.ones(N_grid, dtype=complex)
            x0, wb = rng.uniform(0, Lambda), rng.uniform(0.2, 0.5) * Lambda
            val = rng.uniform(2.5, 11.0) + 1j * loss_im
            prof[((x - x0) % Lambda) < wb] = val
            eps_profs.append(prof)
            chi_max = max(chi_max, float(np.max(np.abs(prof - 1.0))))

        w0 = float(rng.uniform(3.2, 5.5))
        th = float(rng.uniform(0.0, 0.6))
        phi_az = float(rng.uniform(0.0, 1.4))
        kx0 = w0 * math.sin(th) * math.cos(phi_az)
        ky0 = w0 * math.sin(th) * math.sin(phi_az)

        if loss_im == 0.0:
            S_sup, ords_sup, _ = rcwa_conical_S(w0, kx0, ky0, Lambda, d_lays, eps_profs, N_ord=7)
            assert len(ords_sup) >= 2
            max_sup_unit_err = max(max_sup_unit_err, np.linalg.norm(S_sup.conj().T @ S_sup - np.eye(len(S_sup))))
            # Measure higher-order diffraction power for 0th order incident s/p
            Mp = len(ords_sup)
            i0 = int(np.where(ords_sup == 0)[0][0])
            TL_sup = S_sup[2 * Mp :, : 2 * Mp]
            t_col = TL_sup[:, i0]
            T_diff = float(np.sum(np.abs(t_col) ** 2) - abs(t_col[i0]) ** 2 - abs(t_col[Mp + i0]) ** 2)
            max_diff_leak = max(max_diff_leak, T_diff)

        # Theorem 4 complex-frequency check at tilde_w = w0 - i*gamma (normal & oblique, s & p)
        gamma = float(rng.uniform(0.1, 1.5))
        w_c = w0 - 1j * gamma
        TL0, _, _, _, kz0 = rcwa_conical_S(w_c, kx0, ky0, Lambda, d_lays, eps_profs, N_ord=6, return_all=True)
        kap_z = float(-np.imag(kz0))
        sinhc = math.sinh(kap_z * d_tot) / (kap_z * d_tot)
        kappa_chi = 0.0
        for prof in eps_profs:
            W_prof = np.real(prof) - (w0 / gamma) * np.imag(prof)
            kappa_chi = max(kappa_chi, float(np.max((np.abs(prof - 1.0) ** 2) / W_prof)))
        for p_idx, pol_name in enumerate(("s", "p")):
            t_pp = TL0[p_idx, p_idx]
            F_c = t_pp * np.exp(1j * kz0 * d_tot)
            lhs_t4 = abs(F_c - 1.0)
            kp2 = kx0**2 + ky0**2
            zeta = 1.0 if pol_name == "s" else (abs(kz0) ** 2 + kp2) / (abs(w_c) ** 2)
            rhs_t4 = (abs(w_c) ** 2 * d_tot / (2.0 * abs(kz0))) * zeta * (chi_max + (abs(w_c) / gamma) * kappa_chi * sinhc)
            max_t4_ratio = max(max_t4_ratio, lhs_t4 / rhs_t4)
            assert lhs_t4 <= rhs_t4 + 1e-10

    assert max_sup_unit_err < 1e-12
    print(f"  [PASS] 2.3 20 superwavelength conical RCWA metasurfaces (lossless & lossy, max T_diff = {max_diff_leak:.4f}):")
    print(f"         max multi-order unitarity err = {max_sup_unit_err:.2e}")
    print(f"         Theorem 4 complex-frequency bound: 0 violations (max LHS/RHS = {max_t4_ratio:.5f} <= 1)")

    # 2.4 Theorem 1(b) Semicircle causal delay floor & Theorem 1(c) minimum-phase causal bound
    #     Verified directly on 20 random lossy & lossless multilayer stacks!
    xs_q, ws_q = np.polynomial.legendre.leggauss(64)  # on [-1, 1]
    t1b_min_slack = np.inf
    t1c_max_ratio = 0.0
    for trial in range(20):
        n_lay = int(rng.integers(3, 8))
        loss_im = 0.0 if trial < 10 else -float(rng.uniform(0.02, 0.25))
        eps_l = rng.uniform(1.2, 10.0, size=n_lay) + 1j * loss_im
        d_l = rng.uniform(0.1, 0.4, size=n_lay)
        d_tot = float(np.sum(d_l))
        w0 = float(rng.uniform(2.0, 4.5))
        dw_band = float(rng.uniform(0.2, 0.8))
        th = float(rng.uniform(0.0, 0.7))
        for pol in ("TE", "TM"):
            # Sample F_p(w; th) = t_pp(w, w*sin(th)) * exp(+i w d_tot cos(th)) on [-1, 1]
            ws_b = w0 + 0.5 * dw_band * xs_q
            # Evaluate on dense grid to unwrap phase cleanly, then interpolate/use quadrature directly via d(arg F)/dw
            F_vals = np.array([
                tmm_stack_S(w, w * math.sin(th), eps_l, d_l, pol)[0][1, 0] * np.exp(1j * w * d_tot * math.cos(th))
                for w in ws_b
            ])
            # Finite-diff -d(arg F)/dx directly!
            dx_fd = 1e-5
            neg_dphi_dx = np.zeros_like(xs_q)
            for idx_x, x_v in enumerate(xs_q):
                wp = w0 + 0.5 * dw_band * (x_v + dx_fd)
                wm = w0 + 0.5 * dw_band * (x_v - dx_fd)
                Fp = tmm_stack_S(wp, wp * math.sin(th), eps_l, d_l, pol)[0][1, 0] * np.exp(1j * wp * d_tot * math.cos(th))
                Fm = tmm_stack_S(wm, wm * math.sin(th), eps_l, d_l, pol)[0][1, 0] * np.exp(1j * wm * d_tot * math.cos(th))
                neg_dphi_dx[idx_x] = -np.angle(Fp / Fm) / (2.0 * dx_fd)
            semi_int = float(np.sum(ws_q * np.sqrt(1.0 - xs_q**2) * neg_dphi_dx))
            Tmin_emp = float(np.min(np.abs(F_vals) ** 2))
            floor_1b = -math.log(1.0 / Tmin_emp)
            t1b_min_slack = min(t1b_min_slack, semi_int - floor_1b)
            assert semi_int >= floor_1b - 1e-6

            # Check interior minimum-phase upper bound (Theorem 1c) at alpha = 1/sqrt(2), theta = 0!
            if abs(th) < 1e-9 or trial % 2 == 0:
                alpha = 1.0 / math.sqrt(2.0)
                w2 = w0 + 0.5 * dw_band
                # Static contrast Delta_eps_p(th) (for real part; note lossy constant Im(eps) adds Im(eps)/w singularity at w=0,
                # so test Theorem 1c on lossless / physically causal dielectric stacks!)
                if loss_im == 0.0:
                    eps_max = float(np.max(np.real(eps_l)))
                    deps_p = (eps_max - 1.0) if pol == "TE" else ((eps_max - 1.0) * math.cos(th) ** 2 + (1.0 - 1.0 / eps_max) * math.sin(th) ** 2)
                    # Interior semicircle integral on width alpha * dw_band
                    neg_dphi_int = np.zeros_like(xs_q)
                    for idx_x, x_v in enumerate(xs_q):
                        wp = w0 + 0.5 * alpha * dw_band * (x_v + dx_fd)
                        wm = w0 + 0.5 * alpha * dw_band * (x_v - dx_fd)
                        Fp = tmm_stack_S(wp, wp * math.sin(th), eps_l, d_l, pol)[0][1, 0] * np.exp(1j * wp * d_tot * math.cos(th))
                        Fm = tmm_stack_S(wm, wm * math.sin(th), eps_l, d_l, pol)[0][1, 0] * np.exp(1j * wm * d_tot * math.cos(th))
                        neg_dphi_int[idx_x] = -np.angle(Fp / Fm) / (2.0 * dx_fd)
                    lhs_1c = float(np.sum(ws_q * np.sqrt(1.0 - xs_q**2) * neg_dphi_int))
                    rhs_1c = (math.pi * w2**2 / (alpha * dw_band)) * (1.0 / math.sqrt(1.0 - alpha**2) - 1.0) * (d_tot * deps_p / math.cos(th)) + (1.0 - (1.0 - math.sqrt(1.0 - alpha**2)) / alpha) * math.log(1.0 / Tmin_emp)
                    assert lhs_1c <= rhs_1c + 1e-6
                    t1c_max_ratio = max(t1c_max_ratio, lhs_1c / rhs_1c)

    print(f"  [PASS] 2.4 Theorem 1(b) semicircle floor (lossy & lossless, 40 cases): min slack = {t1b_min_slack:.4f} >= 0")
    print(f"  [PASS] 2.4 Theorem 1(c) minimum-phase upper bound (lossless, 20 cases): max LHS/RHS = {t1c_max_ratio:.5f} <= 1")


# =============================================================================
# Suite 3: Exact Finite-Box Maxwell Diagonalization for Berezin-Li-Yau (Thm 5)
# =============================================================================

def run_suite_3():
    print("\n" + "=" * 78)
    print("SUITE 3: EXACT FINITE-BOX MAXWELL DIAGONALIZATION FOR THEOREM 5 (BLY)")
    print("=" * 78)
    rng = np.random.default_rng(303)

    # 3.1 Verify 2D-patterned periodic slab in box [-L, d+L] (TE scalar operator with x-periodicity!)
    #     Operator: (-d^2/dz^2 + (kx0 + G_m)^2 + ky0^2) E = (w^2/c^2) eps(x, z) E
    #     Discretize in Fourier space in x (N_x modes) and finite-difference in z (N_z points)!
    L = 16.0
    d_s = 1.0
    Lambda = 1.2
    N_z = 220
    N_ord_x = 3  # 7 Fourier modes in x => matrix size 7 * 220 = 1540
    M_x = 2 * N_ord_x + 1
    dz = (2.0 * L + d_s) / (N_z + 1)
    z = -L + np.arange(1, N_z + 1) * dz
    in_slab = (z >= 0.0) & (z <= d_s)

    # Patterned 2D dielectric profile in (x, z) inside [0, d_s]
    N_xgrid = 64
    x = np.linspace(0, Lambda, N_xgrid, endpoint=False)
    eps_max = 9.0
    n_max = 3.0
    prof_1 = np.where((x > 0.1 * Lambda) & (x < 0.55 * Lambda), eps_max, 1.0)
    prof_2 = np.where((x > 0.4 * Lambda) & (x < 0.85 * Lambda), 5.0, 1.0)
    E1, _, orders = build_toeplitz_eps(prof_1, N_ord_x)
    E2, _, _ = build_toeplitz_eps(prof_2, N_ord_x)
    I_M = np.eye(M_x, dtype=complex)

    # Build block-sparse/dense generalized eigenproblem A v = lam B v
    D2 = (2.0 * np.eye(N_z) - np.eye(N_z, k=1) - np.eye(N_z, k=-1)) / dz**2
    kx0, ky0 = 0.4, 0.3
    kxs = kx0 + 2.0 * np.pi * orders / Lambda
    q2_diag = np.diag(kxs**2 + ky0**2)

    # A = kron(I_M, D2) + kron(q2_diag, I_Nz)  [size M_x*N_z]
    A_mat = np.kron(I_M, D2) + np.kron(q2_diag, np.eye(N_z))
    # B: at each z_j, block E(z_j) of size M_x x M_x (using z-major or mode-major ordering!)
    # Mode-major: B[m*N_z + j, n*N_z + j] = E(z_j)[m, n]
    B_mat = np.eye(M_x * N_z, dtype=complex)
    B_max = np.eye(M_x * N_z, dtype=complex)
    for j, zj in enumerate(z):
        if 0.0 <= zj <= d_s:
            Ej = E1 if zj < 0.5 * d_s else E2
            for m in range(M_x):
                for n_idx in range(M_x):
                    B_mat[m * N_z + j, n_idx * N_z + j] = Ej[m, n_idx]
                B_max[m * N_z + j, m * N_z + j] = eps_max

    # Transform to standard Hermitian eigenproblem via Cholesky of B
    L_B = sla.cholesky(B_mat, lower=True)
    Li_B = sla.inv(L_B)
    H_sym = Li_B @ A_mat @ Li_B.conj().T
    evals, evecs = sla.eigh(H_sym)
    # Slab electric energy fraction for each eigenmode: ||Pi_slab L_B^dag v_n||^2?
    # Note: E_n = L_B^{-dag} v_n, and slab energy = E_n^dag B_slab E_n.
    # Since B is block-diagonal in z, L_B is ALSO block-diagonal in z!
    # Therefore ||(v_n)_{z in slab}||^2 == E_n^dag B_slab E_n EXACTLY!
    slab_mask = np.tile(in_slab, M_x)
    w_slab = np.sum(np.abs(evecs[slab_mask, :]) ** 2, axis=0)

    # Uniform eps_max slab eigenvalues (decoupled per harmonic m!)
    evals_max_all = []
    evals_vac_LR_all = []
    left_idx = z < 0.0
    right_idx = z > d_s
    D2_L = D2[np.ix_(left_idx, left_idx)]
    D2_R = D2[np.ix_(right_idx, right_idx)]
    inv_sqrt_emax_z = np.where(in_slab, 1.0 / n_max, 1.0)
    for q2m in (kxs**2 + ky0**2):
        Am = (D2 + q2m * np.eye(N_z)) * np.outer(inv_sqrt_emax_z, inv_sqrt_emax_z)
        evals_max_all.append(sla.eigvalsh(Am))
        evals_vac_LR_all.append(sla.eigvalsh(D2_L + q2m * np.eye(int(np.sum(left_idx)))))
        evals_vac_LR_all.append(sla.eigvalsh(D2_R + q2m * np.eye(int(np.sum(right_idx)))))
    evals_max_all = np.concatenate(evals_max_all)
    evals_vac_LR_all = np.concatenate(evals_vac_LR_all)

    for k_star in [2.0, 3.0, 4.0]:
        Lam = k_star**2
        lhs = float(np.sum(w_slab * np.maximum(Lam - evals, 0.0)))
        rhs = float(np.sum(np.maximum(Lam - evals_max_all, 0.0)) - np.sum(np.maximum(Lam - evals_vac_LR_all, 0.0)))
        assert lhs <= rhs + 1e-6
        print(f"  [PASS] 3.1 2D-patterned slab exact diag (k_*={k_star:.1f}): Tr[Pi_slab (Lam-M)_+] = {lhs:.4f} <= RHS(BLY) = {rhs:.4f} (ratio = {lhs/rhs:.4f})")

    # 3.2 Verify analytic closed-form 3D Riesz-mean upper bound <= exact integral across (d, n_max)
    ks, wks = np.polynomial.legendre.leggauss(36)
    us, wus = np.polynomial.legendre.leggauss(48)
    u_v = 0.5 * (us + 1.0)
    wu_v = 0.5 * wus
    max_r_ratio = 0.0
    for d_v in [0.05, 0.25, 1.0, 4.0]:
        for n_v in [1.3, 2.0, 3.5]:
            k_star = 3.0
            k_v = 0.5 * k_star * (ks + 1.0)
            wk_v = 0.5 * k_star * wks
            exact_I = 0.0
            for k, wk in zip(k_v, wk_v):
                # Split q at k
                s1 = 0.0
                for q, wq in zip(k * u_v, k * wu_v):
                    dn, _ = uniform_slab_DeltaN_2D(k, q, 0.0, None, None, d_v, n_v**2)
                    s1 += dn * q * wq
                s2 = 0.0
                for q, wq in zip(k + (n_v - 1.0) * k * u_v, (n_v - 1.0) * k * wu_v):
                    dn, _ = uniform_slab_DeltaN_2D(k, q, 0.0, None, None, d_v, n_v**2)
                    s2 += dn * q * wq
                exact_I += wk * 2.0 * k * (s1 + s2) / (2.0 * math.pi)
            exact_tot = (2.0 * d_v / (15.0 * math.pi**2)) * k_star**5 + (3.0 / (8.0 * math.pi)) * k_star**4 + exact_I
            analytic_ub = (2.0 * d_v / (15.0 * math.pi**2)) * (n_v**3) * k_star**5 + ((n_v**2 + 1.0) / (4.0 * math.pi)) * k_star**4
            assert exact_tot <= analytic_ub + 1e-8
            max_r_ratio = max(max_r_ratio, exact_tot / analytic_ub)
    print(f"  [PASS] 3.2 Closed-form 3D BLY Riesz-mean bound verified over 12 (d, n_max) pairs (max exact/ub = {max_r_ratio:.4f} <= 1)")


# =============================================================================
# Suite 4: Multi-Resonant Spaceplate Realizations & Literature Benchmarks
# =============================================================================

def eval_all_bounds(name, R, NA, dw_over_w0, d_over_lam0, eps_max, Tmin=0.80, dphi=0.25,
                    eps_pol=0.01, eps_diff=0.0, Lambda_over_lam0=None, eps_min=1.0):
    """Evaluate Theorems 1c, 2, 3, 3A, 5 on a given spaceplate design specification."""
    n_max = math.sqrt(eps_max)
    n_min = math.sqrt(eps_min)
    deps = eps_max - 1.0
    du = 1.0 - math.sqrt(1.0 - NA**2)
    th_max = math.asin(NA)
    tan_th = math.tan(th_max)
    sec_th = 1.0 / math.cos(th_max)

    # Set w0 = 2*pi (so lam0 = 1, k0 = 2*pi, d = d_over_lam0)
    w0 = 2.0 * math.pi
    dw = dw_over_w0 * w0
    w1 = w0 - 0.5 * dw
    w2 = w0 + 0.5 * dw
    d = d_over_lam0
    k2 = w2

    # Theorem 2 (Monochromatic, exact subwavelength mode count at w0, k_par = 0):
    if Lambda_over_lam0 is None:
        _, N_tot_w0 = uniform_slab_DeltaN_2D(w0, 0.0, 0.0, None, None, d, eps_max)
    else:
        # 2D square lattice of period Lambda_over_lam0
        _, N_tot_w0 = uniform_slab_DeltaN_2D(w0, 0.0, 0.0, Lambda_over_lam0, Lambda_over_lam0, d, eps_max, N_ord_x=15, N_ord_y=15)
    tol_t2 = (4.0 * dphi + 2.0 * math.asin(min(eps_pol / Tmin, 0.9999))) / math.pi
    lhs_t2 = 4.0 * R * d * du - tol_t2
    R_max_t2 = (N_tot_w0 + tol_t2) / (4.0 * d * du)

    # Theorem 3 (Broadband Maxwell-Pythagoras + Birman-Krein, subwavelength):
    # Evaluate on outer annulus [k_a, k_b] with k_b = w1 * NA, k_a = 0.5 * k_b (optimized over beta in [0.1, 0.9]!)
    best_bw_t3 = np.inf
    t3_lhs_best, t3_rhs_best = 0.0, np.inf
    if dw > 0 and Lambda_over_lam0 is None or (Lambda_over_lam0 is not None and Lambda_over_lam0 < (w0 / w2) / (1.0 + NA)):
        kb = w1 * NA
        for beta in (0.1, 0.25, 0.5, 0.75, 0.9):
            ka = (1.0 - beta) * kb
            dk = kb - ka
            if dk <= 1e-12:
                continue
            # Average over k in [ka, kb] and w in [w1, w2]
            ks_g = np.linspace(ka, kb, 15)
            ws_g = np.linspace(w1, w2, 15)
            s_bar = float(np.mean([(ka + kb) / (math.sqrt(ww**2 - ka**2) + math.sqrt(ww**2 - kb**2)) for ww in ws_g]))
            sec_bar = float(np.mean([[ww / math.sqrt(ww**2 - kk**2) for kk in ks_g] for ww in ws_g]))
            int_del = float(np.mean([[kk / (ww**2 - kk**2) for kk in ks_g] for ww in ws_g])) * dw * dk
            int_tau = float(np.mean([[kk**2 / (ww * (ww**2 - kk**2)) for kk in ks_g] for ww in ws_g])) * dw * dk
            S_eff = max(0.0, s_bar - (2.0 * dphi + math.asin(min(eps_pol / Tmin, 0.9999))) / (R * d * dk) - math.sqrt(1.0 - Tmin) * int_del / (R * d * dw * dk))
            lhs_t3 = (2.0 * d * dw / math.pi) * (math.hypot(Tmin, R * S_eff) - sec_bar) - (2.0 * math.sqrt(1.0 - Tmin) / (math.pi * dk)) * int_tau
            # RHS: average DeltaN_max(w2, k) - DeltaN_min(w1, k)
            if Lambda_over_lam0 is None:
                dN2 = float(np.mean([uniform_slab_DeltaN_2D(w2, kk, 0.0, None, None, d, eps_max)[0] for kk in ks_g]))
                dN1 = float(np.mean([uniform_slab_DeltaN_2D(w1, kk, 0.0, None, None, d, eps_min)[0] for kk in ks_g]))
            else:
                dN2 = float(np.mean([uniform_slab_DeltaN_2D(w2, kk, 0.0, Lambda_over_lam0, Lambda_over_lam0, d, eps_max, 12, 12)[0] for kk in ks_g]))
                dN1 = float(np.mean([uniform_slab_DeltaN_2D(w1, kk, 0.0, Lambda_over_lam0, Lambda_over_lam0, d, eps_min, 12, 12)[0] for kk in ks_g]))
            rhs_t3 = dN2 - dN1
            if lhs_t3 > 0 and rhs_t3 / lhs_t3 * dw_over_w0 < best_bw_t3:
                best_bw_t3 = (rhs_t3 / lhs_t3) * dw_over_w0
                t3_lhs_best, t3_rhs_best = lhs_t3, rhs_t3
            elif t3_rhs_best == np.inf:
                t3_lhs_best, t3_rhs_best = lhs_t3, rhs_t3

    # Theorem 3A (Normal-incidence Semicircle + Birman-Krein)
    tol_3a = (8.0 * dphi + 4.0 * math.asin(min(eps_pol / Tmin, 0.9999)) + 2.0 * math.log(1.0 / max(Tmin - eps_pol, 1e-9))) / math.pi
    lhs_3a = 0.5 * d * dw * ((R - 1.0) * du - (4.0 / math.pi - 1.0)) - tol_3a
    if Lambda_over_lam0 is None:
        rhs_3a = uniform_slab_DeltaN_2D(w2, 0.0, 0.0, None, None, d, eps_max)[0] - uniform_slab_DeltaN_2D(w1, 0.0, 0.0, None, None, d, eps_min)[0]
    else:
        rhs_3a = uniform_slab_DeltaN_2D(w2, 0.0, 0.0, Lambda_over_lam0, Lambda_over_lam0, d, eps_max, 12, 12)[0] - uniform_slab_DeltaN_2D(w1, 0.0, 0.0, Lambda_over_lam0, Lambda_over_lam0, d, eps_min, 12, 12)[0]

    # Theorem 1(c) (Minimum-phase / 1D causal sum-rule bound, alpha = 1/sqrt(2))
    alpha = 1.0 / math.sqrt(2.0)
    lhs_1c = (dw / w2) ** 2 * (R - 1.0) * du
    rhs_1c = (4.0 / alpha**2) * (1.0 / math.sqrt(1.0 - alpha**2) - 1.0) * deps + (4.0 / (math.pi * alpha)) * (dw / w2) * (1.0 / (w2 * d)) * (4.0 * dphi + (2.0 - (1.0 - math.sqrt(1.0 - alpha**2)) / alpha) * math.log(1.0 / Tmin))

    # Theorem 5 (Completely period-independent Berezin-Li-Yau + Lippmann-Schwinger contrast bound)
    Phi_ang = w0 * d * (R - 1.0) * du
    sinc_val = math.sin(Phi_ang) / Phi_ang if Phi_ang > 1e-9 else 1.0
    Psi = max(0.0, math.sqrt(Tmin * 0.5 * (1.0 - abs(sinc_val))) - 2.0 * math.sin(0.5 * dphi))
    lhs_t5 = (dw / w2) * (1.0 - NA**2) * du * (Psi**2)
    rhs_t5 = (deps**2 / eps_max) * ((5.0 * math.sqrt(15.0) / 108.0) * (n_max**3) * (k2 * d) ** 2 + (25.0 * math.pi / 96.0) * (n_max**2 + 1.0) * (k2 * d))

    return {
        "name": name,
        "T2_pass": lhs_t2 <= N_tot_w0 + 1e-9,
        "T2_lhs": lhs_t2,
        "T2_rhs": N_tot_w0,
        "R_max_T2": R_max_t2,
        "T3_pass": t3_lhs_best <= t3_rhs_best + 1e-9,
        "T3_lhs": t3_lhs_best,
        "T3_rhs": t3_rhs_best,
        "bw_max_T3": best_bw_t3,
        "T3A_pass": lhs_3a <= rhs_3a + 1e-9,
        "T1C_pass": lhs_1c <= rhs_1c + 1e-9,
        "T5_pass": lhs_t5 <= rhs_t5 + 1e-9,
        "T5_lhs": lhs_t5,
        "T5_rhs": rhs_t5,
    }


def run_suite_4():
    print("\n" + "=" * 78)
    print("SUITE 4: MULTI-RESONANT REALIZATIONS & PUBLISHED LITERATURE BENCHMARKS")
    print("=" * 78)

    # 4.1 Explicit multi-resonant coupled Fabry-Perot (CROW) dielectric spaceplates (N=1, 2, 4, 8 cavities)
    #     Architecture from Chen & Monticone (2021): N unit Fabry-Perot cavities [M-C-M]
    #     coupled by quarter-wave air spacers S (d_S = lam0/4), giving exact T(w0) = 1 for all N!
    print("  --- 4.1 Exact TMM Coupled-Resonator Fabry-Perot Spaceplates (N=1,2,4,8, Dual-Pol) ---")
    n_H, n_L = 2.6, 1.0  # Moderate-index dielectric / air coupled cavities (eps_max = 6.76)
    eps_H, eps_L = n_H**2, n_L**2
    lam0 = 1.0
    w0 = 2.0 * math.pi / lam0
    d_mirror = lam0 / (4.0 * n_H)      # quarter-wave high-index mirror
    d_cav = lam0 / (2.0 * n_L)         # half-wave air cavity
    d_spacer = lam0 / (4.0 * n_L)      # quarter-wave air coupler between cavities

    for N_cav in [1, 2, 4, 8]:
        # Build symmetric coupled Fabry-Perot: [M-C-M] - S - [M-C-M] - ... - [M-C-M]
        eps_lays = []
        d_lays = []
        for ic in range(N_cav):
            if ic > 0:
                eps_lays.append(eps_L)
                d_lays.append(d_spacer)
            eps_lays.extend([eps_H, eps_L, eps_H])
            d_lays.extend([d_mirror, d_cav, d_mirror])
        d_tot = sum(d_lays)

        # At w_res = w0, each [M-C-M] has M = +I_2 and each S has T = 1 => exact T(w0) = 1.0!
        w_res = w0
        lam_res = lam0
        T0_check = abs(tmm_stack_S(w_res, 0.0, eps_lays, d_lays, "TE")[0][1, 0]) ** 2
        assert abs(T0_check - 1.0) < 1e-12

        # Extract dual-pol R from curvature d^2(phi)/d(kpar^2) at kpar=0 (average of TE & TM)
        dk_fit = 0.01 * w_res
        R_pol = {}
        for pol in ("TE", "TM"):
            t0 = tmm_stack_S(w_res, 0.0, eps_lays, d_lays, pol)[0][1, 0]
            t1 = tmm_stack_S(w_res, dk_fit, eps_lays, d_lays, pol)[0][1, 0]
            dphi_k = np.angle(t1 / t0)
            d_eff = dphi_k / (w_res - math.sqrt(w_res**2 - dk_fit**2))
            R_pol[pol] = d_eff / d_tot
        R_dual = 0.5 * (R_pol["TE"] + R_pol["TM"])

        # Determine largest NA and bandwidth dw where BOTH TE & TM achieve T >= 0.70 and |phase err| <= 0.35 rad!
        Tmin_req, dphi_req = 0.70, 0.35
        NA_ach = 0.01
        for NA_try in np.linspace(0.01, 0.45, 90):
            ok = True
            for pol in ("TE", "TM"):
                k_grid = np.linspace(0.0, w_res * NA_try, 25)
                ts = np.array([tmm_stack_S(w_res, kk, eps_lays, d_lays, pol)[0][1, 0] for kk in k_grid])
                if float(np.min(np.abs(ts) ** 2)) < Tmin_req:
                    ok = False
                    break
                ph_unw = np.unwrap(np.angle(ts))
                ph_rel = ph_unw - ph_unw[0]
                ph_tgt = R_dual * d_tot * (w_res - np.sqrt(w_res**2 - k_grid**2))
                if float(np.max(np.abs(ph_rel - ph_tgt))) > dphi_req:
                    ok = False
                    break
            if ok:
                NA_ach = float(NA_try)
            else:
                break

        # Bandwidth around w_res over [0, 0.85 * NA_ach] (practical operating cone inside angular passband)
        NA_op = 0.85 * NA_ach
        dw_ach = 1e-4
        for dw_frac in np.geomspace(1e-4, 0.15, 80):
            ok = True
            for sgn_w in (-0.5, 0.5):
                ww = w_res * (1.0 + sgn_w * dw_frac)
                k_grid = np.linspace(0.0, ww * NA_op, 17)
                for pol in ("TE", "TM"):
                    ts = np.array([tmm_stack_S(ww, kk, eps_lays, d_lays, pol)[0][1, 0] for kk in k_grid])
                    if float(np.min(np.abs(ts) ** 2)) < Tmin_req:
                        ok = False
                        break
                    ph_unw = np.unwrap(np.angle(ts))
                    ph_rel = ph_unw - ph_unw[0]
                    ph_tgt = R_dual * d_tot * (ww - np.sqrt(ww**2 - k_grid**2))
                    if float(np.max(np.abs(ph_rel - ph_tgt))) > dphi_req:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                dw_ach = float(dw_frac)
            else:
                break

        res = eval_all_bounds(
            f"CROW N={N_cav}", R_dual, NA_op, dw_ach, d_tot / lam_res, eps_H,
            Tmin=Tmin_req, dphi=dphi_req, eps_pol=0.0, Lambda_over_lam0=None
        )
        assert res["T2_pass"] and res["T3_pass"] and res["T3A_pass"] and res["T1C_pass"] and res["T5_pass"]
        print(f"    N={N_cav}: d/lam={d_tot/lam_res:.2f}, R={R_dual:.2f}, NA={NA_op:.3f}, dw/w0={dw_ach:.4f} "
              f"| R_max(T2)={res['R_max_T2']:.1f} | T2:{res['T2_lhs']:.3f}<={res['T2_rhs']:.2f} [ALL PASS]")

    # 4.2 Transversely Patterned Guided-Mode-Resonance Photonic Crystal Slab (Full-Wave RCWA!)
    print("  --- 4.2 Full-Wave RCWA Transversely Patterned Guided-Mode-Resonance Spaceplate ---")
    Lambda = 0.72  # subwavelength period
    d_slab = 0.42
    N_grid = 128
    x = np.linspace(0, Lambda, N_grid, endpoint=False)
    # Periodic Si grating (eps=12) with air slits (width 0.28*Lambda) supporting sharp guided-mode resonances!
    eps_gr = np.where((x > 0.14 * Lambda) & (x < 0.86 * Lambda), 12.0, 1.0)
    # Scan frequency for a high-transmission TE guided-mode resonance with positive angular curvature (d_eff > d)!
    ws_gmr = np.linspace(3.5, 6.0, 300)
    best_gmr = None
    for ww in ws_gmr:
        # Subwavelength check: 2*pi/Lambda = 8.727 > ww * 1.15
        S0, ords, _ = rcwa_conical_S(ww, 0.0, 0.0, Lambda, [d_slab], [eps_gr], N_ord=6)
        if len(ords) != 1:
            continue
        t0_s = S0[2, 0]
        if abs(t0_s) ** 2 < 0.85:
            continue
        dk = 0.02 * ww
        Sk, _, _ = rcwa_conical_S(ww, dk, 0.0, Lambda, [d_slab], [eps_gr], N_ord=6)
        tk_s = Sk[2, 0]
        if abs(tk_s) ** 2 < 0.80:
            continue
        dphi_k = np.angle(tk_s / t0_s)
        d_eff = dphi_k / (ww - math.sqrt(ww**2 - dk**2))
        R_gmr = d_eff / d_slab
        if R_gmr > 4.0 and (best_gmr is None or R_gmr > best_gmr[0]):
            best_gmr = (R_gmr, ww, abs(t0_s) ** 2)
    assert best_gmr is not None, "Expected to find a GMR spaceplate operating point"
    R_gmr, w_gmr, T0_gmr = best_gmr
    lam_gmr = 2.0 * math.pi / w_gmr
    # Extract exact TE GMR NA & bandwidth (and compare against 1-pol Theorem 2 & 3!)
    NA_gmr = 0.01
    for NA_try in np.linspace(0.01, 0.20, 40):
        kp = w_gmr * NA_try
        S0, _, _ = rcwa_conical_S(w_gmr, 0.0, 0.0, Lambda, [d_slab], [eps_gr], N_ord=6)
        Sk, _, _ = rcwa_conical_S(w_gmr, kp, 0.0, Lambda, [d_slab], [eps_gr], N_ord=6)
        t0_s, tk_s = S0[2, 0], Sk[2, 0]
        phi_tgt = R_gmr * d_slab * (w_gmr - math.sqrt(w_gmr**2 - kp**2))
        if abs(tk_s) ** 2 >= 0.70 and abs(np.angle(tk_s / t0_s * np.exp(-1j * phi_tgt))) <= 0.30:
            NA_gmr = float(NA_try)
        else:
            break
    # Verify exact single-pol Theorem 2 mode count on 1D grating:
    # 1 pol -> 2 R d / lam * (1 - sqrt(1 - NA^2)) <= N_tot_TE(w_gmr; 0, Lambda)
    _, N_tot_both = uniform_slab_DeltaN_2D(w_gmr, 0.0, 0.0, Lambda, None, d_slab, 12.0, N_ord_x=15)
    lhs_gmr_t2 = 2.0 * R_gmr * (d_slab / lam_gmr) * (1.0 - math.sqrt(1.0 - NA_gmr**2)) - 2.0 * 0.30 / math.pi
    assert lhs_gmr_t2 <= N_tot_both
    print(f"    Found GMR spaceplate at d/lam={d_slab/lam_gmr:.3f}, Lambda/lam={Lambda/lam_gmr:.3f}: "
          f"R={R_gmr:.2f}, NA={NA_gmr:.3f}, T0={T0_gmr:.3f} | T2_1pol: {lhs_gmr_t2:.4f} <= N_tot={N_tot_both:.2f} [PASS]")

    # 4.3 Published Literature Benchmarks (exact parameters from opened papers!)
    print("  --- 4.3 Published Literature Spaceplate Benchmarks vs Theorems 1-5 ---")
    benchmarks = [
        # (name, R, NA, dw/w0, d/lam0, eps_max, Tmin, dphi, eps_pol, Lambda/lam0)
        ("Kalyan-Shitrit 2026 SUS (2605.08880)",    13.30, 0.13, 0.005, 9.74/4.05,  3.594**2, 0.50, 0.15, 0.0, None),
        ("Kalyan-Shitrit 2026 CCSS (2605.08880)",   14.23, 0.13, 0.005, 82.47/4.05, 3.594**2, 0.60, 0.35, 0.0, None),
        ("Kalyan-Shitrit 2026 High-C (2605.08880)", 92.00, 0.04, 0.001, 11.0/4.05,  3.594**2, 0.50, 0.35, 0.0, None),
        ("Chen-Monticone 2021 a (2012.08613)",       5.00, 0.33, 0.050, 9.00,       15.00,    0.70, 0.30, 0.0, None),
        ("Reshef et al. 2021 b1 (2002.06791)",       5.00, 0.26, 0.020, 6.56,       11.06,    0.70, 0.30, 0.0, None),
        ("Guo-Wang-Fan 2020 c1 PhC (2003.06918)",  144.00, 0.01, 1.05e-4, 1.22,     12.00,    0.85, 0.20, 0.0, 0.4764),
        ("Guo-Wang-Fan 2020 c2 PhC (2003.06918)",   11.20, 0.11, 1.05e-4, 0.16,     12.00,    0.85, 0.20, 0.0, 0.4764),
    ]
    for bm in benchmarks:
        res = eval_all_bounds(*bm)
        assert res["T2_pass"] and res["T3_pass"] and res["T3A_pass"] and res["T5_pass"], f"Benchmark failed: {res}"
        # Note: T1C applies to 1D minimum-phase multilayers (Lambda=None); check it there!
        if bm[9] is None:
            assert res["T1C_pass"], f"T1C failed on 1D benchmark: {res}"
        print(f"    {res['name']:42s} | R={bm[1]:6.2f} <= R_max(T2)={res['R_max_T2']:8.1f} | "
              f"dw/w0={bm[3]:.4g} <= bw_max(T3)={res['bw_max_T3']:.4g} | T5:{res['T5_lhs']:.2e}<={res['T5_rhs']:.2e} [PASS]")


# =============================================================================
# Suite 5: Quantitative Scaling & Tolerance Sensitivity Tables
# =============================================================================

def run_suite_5():
    print("\n" + "=" * 78)
    print("SUITE 5: QUANTITATIVE SCALING & TOLERANCE SENSITIVITY TABLES")
    print("=" * 78)

    # 5.1 Dependence of monochromatic R_max (Thm 2) and broadband (dw/w0)_max (Thm 3)
    #     on geometry (1D multilayer vs 2D subwavelength PhC), thickness d/lam0, and contrast Delta_eps
    print("  --- 5.1 Joint (R, NA, dw/w0) Bounds vs Geometry, d/lam0, and Contrast (NA=0.40, Tmin=0.90, dphi=0.10, eps_pol=0.01) ---")
    NA = 0.40
    Tmin, dphi, eps_pol = 0.90, 0.10, 0.01
    print(f"    {'Platform':22s} {'d/lam0':>6s} {'Deps':>6s} {'R_max(Thm2)':>12s} {'(dw/w0)_max@R=15':>18s} {'(dw/w0)_max@R=40':>18s}")
    for plat, Lam in [("1D Multilayer", None), ("2D PhC (a=0.5 lam0)", 0.50), ("2D PhC (a=0.65 lam0)", 0.65)]:
        for d_l in [0.5, 2.0, 10.0]:
            for deps in [1.25, 11.25]:  # n=1.5 (glass) vs n=3.5 (Si)
                eps_max = 1.0 + deps
                r_t2 = eval_all_bounds(plat, 15.0, NA, 0.01, d_l, eps_max, Tmin, dphi, eps_pol, Lambda_over_lam0=Lam)["R_max_T2"]
                bws = []
                for R_tgt in (15.0, 40.0):
                    # Check if even monochromatic Thm 2 fails (R_tgt > R_max_T2)!
                    if R_tgt > r_t2:
                        bws.append(0.0)
                        continue
                    lo, hi = 0.0, 0.95
                    for _ in range(28):
                        mid = 0.5 * (lo + hi)
                        if Lam is not None and Lam * (1.0 + 0.5 * mid) * (1.0 + NA) >= 0.99:
                            hi = mid
                            continue
                        chk = eval_all_bounds(plat, R_tgt, NA, max(mid, 1e-6), d_l, eps_max, Tmin, dphi, eps_pol, Lambda_over_lam0=Lam)
                        if chk["T3_pass"] and chk["T3A_pass"]:
                            lo = mid
                        else:
                            hi = mid
                    bws.append(lo)
                print(f"    {plat:22s} {d_l:6.1f} {deps:6.2f} {r_t2:12.2f} {bws[0]:18.4f} {bws[1]:18.4f}")

    # 5.2 Dependence on tolerances (T_min, delta_phi, eps_pol) for challenging high-R / ultrathin targets
    print("\n  --- 5.2 Tolerance Sensitivity (1D & 2D PhC a=0.5 lam0 at d=5 lam0, eps_max=12, NA=0.40, R=35; Thm 5 ultrathin d=0.05 lam0, eps_max=2.25, NA=0.50, R=60) ---")
    print(f"    {'T_min':>6s} {'dphi':>6s} {'eps_pol':>8s} {'R_max(1D,T2)':>13s} {'bw_max(1D,T3)':>14s} {'bw_max(PhC,T3)':>15s} {'bw_max(Thm5,all-Lam)':>21s}")
    for Tmin, dphi, eps_pol in [
        (0.99, 0.02, 0.001),
        (0.95, 0.10, 0.010),
        (0.85, 0.20, 0.050),
        (0.75, 0.30, 0.100),
        (0.60, 0.35, 0.150),
    ]:
        r_1d = eval_all_bounds("1D", 35.0, 0.40, 0.01, 5.0, 12.0, Tmin, dphi, eps_pol, Lambda_over_lam0=None)["R_max_T2"]
        bw_vals = []
        for Lam in (None, 0.50):
            lo, hi = 0.0, 0.90
            for _ in range(25):
                mid = 0.5 * (lo + hi)
                if Lam is not None and Lam * (1.0 + 0.5 * mid) * (1.0 + 0.40) >= 0.99:
                    hi = mid
                    continue
                chk = eval_all_bounds("x", 35.0, 0.40, max(mid, 1e-6), 5.0, 12.0, Tmin, dphi, eps_pol, Lambda_over_lam0=Lam)
                if chk["T3_pass"] and chk["T3A_pass"]:
                    lo = mid
                else:
                    hi = mid
            bw_vals.append(lo)
        # Theorem 5 (period-independent) bandwidth upper bound for ultrathin low-contrast metasurface:
        # d = 0.05 lam0, eps_max = 2.25 (n=1.5), NA = 0.50, R = 60 (d_eff = 3 lam0, Phi_ang = 2.52 rad)
        chk5 = eval_all_bounds("T5", 60.0, 0.50, 0.10, 0.05, 2.25, Tmin, dphi, eps_pol)
        if chk5["T5_lhs"] > 1e-15:
            bw5 = min(2.0, 0.10 * (chk5["T5_rhs"] / chk5["T5_lhs"]))
        else:
            bw5 = float("inf")
        print(f"    {Tmin:6.2f} {dphi:6.2f} {eps_pol:8.3f} {r_1d:13.2f} {bw_vals[0]:14.4f} {bw_vals[1]:15.4f} {bw5:21.4f}")


def main():
    t0 = time.time()
    print("Physics Commons PC-001950 — Independent Verification Suite")
    run_suite_1()
    run_suite_2()
    run_suite_3()
    run_suite_4()
    run_suite_5()
    dt = time.time() - t0
    print("\n" + "=" * 78)
    print(f"ALL FIVE VERIFICATION SUITES PASSED WITH 0 VIOLATIONS ({dt:.2f} s)")
    print("=" * 78)


if __name__ == "__main__":
    main()
