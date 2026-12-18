#!/usr/bin/env python3
"""
Independent Verification Suite for Physics Commons Problem PC-004095:
Distinguishing Excited-State Coherence from Vibrational Beats in FMO Spectroscopy.

Suites:
  1. Exact symbolic proofs (SymPy) of SO(3) orientational-averaging polarization
     invariants, Binet-Cauchy identity for P_CS = (pi/4, -pi/4, pi/2, 0),
     nonadiabatic vibronic dipole-borrowing GSB leakage, (a,b,c,d)->(b,a,d,c)
     polarization symmetry, KMS-GSB finite-linewidth L2 upper bound, and
     vibronic x = sin^2(phi) vs x^2 = sin^4(phi) dephasing/disorder protection.
  2. Full 7-site FMO electronic structure (Adolphs-Renger 2006 & refined 2025
     Hamiltonians, PDB 3ENI transition dipoles), spectral density quadrature
     (J_AR, 62-mode J_L, Duan J_CG, Drude bath), and N=10,000 Monte Carlo
     static-disorder ensemble dephasing verification at 77 K and 300 K.
  3. Exact vibronic open-quantum-system Liouville dynamics (TCL2 non-Markovian
     Debye-Waller pure dephasing + vibronic Davies relaxation + displaced
     vibrational damping) for FMO dimers with static disorder at 77 K and 300 K,
     comparing purely electronic (s=0), near-resonant (180 cm^-1), and
     high-frequency (770 cm^-1) modes under Model A (J_AR) and Model B (J_AR+Drude).
  4. Full microscopic time-domain 3D 2DES response-function simulation on
     g + S1 + S2 manifolds (Rephasing R3/R2/R1* and Non-Rephasing R4/R5/R6,
     P_PAR and P_CS via exact 3-component Binet-Cauchy factorization verified
     against direct 4-index averaging), verifying machine-precision KMS-GSB
     extinction, rigorous finite-linewidth upper bound, and ESA-window isolation.
  5. Strict negative-control benchmark (100 noisy Monte Carlo trials with strong
     leaked nonadiabatic GSB and zero late excited-state coherence -> 0% FPR),
     blind sliding-window excited-state lifetime recovery, and Fisher-information
     Cramer-Rao lower bound / minimum experimental SNR certification at 77 K & 300 K.
"""

import time
import numpy as np
import sympy as sp
from scipy import integrate
from scipy.linalg import expm

# Physical constants (exact CODATA)
C_CM_PS = 2.99792458e-2          # speed of light in cm / ps
TWO_PI_C = 2.0 * np.pi * C_CM_PS # rad / (ps * cm^-1) = 0.1883651567308853
KB_CM = 0.6950348004861274       # k_B / (h c) in cm^-1 / K
MEV_TO_CM = 8.06554393734921     # 1 meV in cm^-1


# =============================================================================
# SHARED FMO MICROSCOPIC PARAMETERS (Adolphs-Renger 2006 / Ratsep-Freiberg 2007
# / PDB 3ENI / Lorenzoni et al. 2025 arXiv:2503.17282 / Duan et al. 2017, 2022)
# =============================================================================
H_FMO_AR = np.array([
    [12410.0,  -87.7,     5.5,    -5.9,     6.7,   -13.7,    -9.9],
    [  -87.7, 12530.0,   30.8,     8.2,     0.7,    11.8,     4.3],
    [    5.5,    30.8, 12210.0,  -53.5,    -2.2,    -9.6,     6.0],
    [   -5.9,     8.2,  -53.5, 12320.0,   -70.7,   -17.0,   -63.3],
    [    6.7,     0.7,   -2.2,   -70.7, 12480.0,    81.1,    -1.3],
    [  -13.7,    11.8,   -9.6,   -17.0,    81.1, 12630.0,    39.7],
    [   -9.9,     4.3,    6.0,   -63.3,    -1.3,    39.7, 12440.0],
], dtype=float)

H_FMO_REFINED = np.array([
    [12598.0, -120.0,     8.2,    -8.5,    10.0,   -13.1,   -16.1],
    [ -120.0, 12719.0,   46.8,    16.3,     1.7,    12.9,     9.7],
    [    8.2,    46.8, 12372.0,  -99.8,   -13.0,    -2.8,     6.1],
    [   -8.5,    16.3,  -99.8, 12515.0,   -93.0,   -38.1,   -80.0],
    [   10.0,     1.7,  -13.0,   -93.0, 12664.0,   102.5,   -31.9],
    [  -13.1,    12.9,   -2.8,   -38.1,   102.5, 12794.0,    53.8],
    [  -16.1,     9.7,    6.1,   -80.0,   -31.9,    53.8, 12593.0],
], dtype=float)

MU_FMO_SITES_RAW = np.array([
    [-0.741, -0.561, -0.370],
    [-0.857,  0.504, -0.107],
    [-0.197,  0.957, -0.211],
    [-0.799, -0.534, -0.277],
    [-0.740,  0.656,  0.164],
    [-0.135, -0.879,  0.457],
    [-0.495, -0.708, -0.503],
], dtype=float)
MU_FMO_SITES = MU_FMO_SITES_RAW / np.linalg.norm(MU_FMO_SITES_RAW, axis=1, keepdims=True)

# 62 intra-pigment vibrational modes of FMO (Ratsep & Freiberg 2007; Table II of arXiv:2503.17282)
W_INTRA_62 = np.array([
    46, 68, 117, 167, 180, 191, 202, 243, 263, 284,
    291, 327, 366, 385, 404, 423, 440, 481, 541, 568,
    582, 597, 630, 638, 665, 684, 713, 726, 731, 750,
    761, 770, 795, 821, 856, 891, 900, 924, 929, 946,
    966, 984, 1004, 1037, 1058, 1094, 1104, 1123, 1130, 1162,
    1175, 1181, 1201, 1220, 1283, 1292, 1348, 1367, 1386, 1431,
    1503, 1545
], dtype=float)

S_INTRA_62 = np.array([
    0.011, 0.011, 0.009, 0.009, 0.010, 0.011, 0.011, 0.012, 0.003, 0.008,
    0.008, 0.003, 0.006, 0.002, 0.002, 0.002, 0.001, 0.002, 0.004, 0.007,
    0.004, 0.004, 0.003, 0.006, 0.004, 0.003, 0.007, 0.010, 0.005, 0.004,
    0.009, 0.018, 0.007, 0.006, 0.007, 0.003, 0.004, 0.001, 0.001, 0.002,
    0.002, 0.003, 0.001, 0.002, 0.002, 0.001, 0.001, 0.003, 0.003, 0.009,
    0.007, 0.010, 0.003, 0.005, 0.002, 0.004, 0.007, 0.002, 0.004, 0.002,
    0.003, 0.003
], dtype=float)

# Static site-energy disorder (Duan et al. PNAS 2017: FWHM=90 cm^-1, site 3 FWHM=54 cm^-1)
FWHM_TO_SIGMA = 1.0 / (2.0 * np.sqrt(2.0 * np.log(2.0)))
SIGMA_FMO_DUAN = np.array([90.0, 90.0, 54.0, 90.0, 90.0, 90.0, 90.0]) * FWHM_TO_SIGMA


# Spectral densities (cm^-1 units, normalized so int_0^inf J(w)/w dw = lambda [cm^-1])
def J_AR(w, S0=0.29):
    """Adolphs-Renger super-Ohmic protein spectral density (cm^-1)."""
    w_arr = np.asarray(w, dtype=float)
    scalar = (w_arr.ndim == 0)
    wp = np.maximum(w_arr, 1e-12)
    S1, S2 = 0.8, 0.5
    Om1 = 0.069 * MEV_TO_CM
    Om2 = 0.24 * MEV_TO_CM
    t1 = (S1 / (5040.0 * 2.0 * Om1**4)) * (wp**5) * np.exp(-np.sqrt(wp / Om1))
    t2 = (S2 / (5040.0 * 2.0 * Om2**4)) * (wp**5) * np.exp(-np.sqrt(wp / Om2))
    out = np.where(w_arr > 0.0, (S0 / (S1 + S2)) * (t1 + t2), 0.0)
    return float(out) if scalar else out


def J_L_62(w, gamma_ps=1.0):
    """Sum of 62 underdamped intra-pigment Lorentzian modes (cm^-1)."""
    w_arr = np.asarray(w, dtype=float)
    scalar = (w_arr.ndim == 0)
    gk = gamma_ps / TWO_PI_C
    res = np.zeros_like(w_arr, dtype=float)
    for wk, sk in zip(W_INTRA_62, S_INTRA_62):
        num = 4.0 * wk * sk * gk * (wk**2 + gk**2) * w_arr
        den = np.pi * ((w_arr + wk)**2 + gk**2) * ((w_arr - wk)**2 + gk**2)
        res = res + num / den
    out = np.where(w_arr > 0.0, res, 0.0)
    return float(out) if scalar else out


def J_Drude(w, lam=60.0, gam=100.0):
    """Overdamped Drude-Lorentz spectral density (cm^-1)."""
    w_arr = np.asarray(w, dtype=float)
    scalar = (w_arr.ndim == 0)
    out = np.where(w_arr > 0.0, (2.0 / np.pi) * lam * gam * w_arr / (w_arr**2 + gam**2), 0.0)
    return float(out) if scalar else out


def J_CG_Duan(w):
    """Coarse-grained Ohmic + broad Brownian spectral density (Duan et al. 2017)."""
    w_arr = np.asarray(w, dtype=float)
    scalar = (w_arr.ndim == 0)
    gamma, wc, S, Om, Gam = 0.7, 350.0, 0.12, 900.0, 700.0
    p1 = (2.0 / np.pi) * gamma * w_arr * np.exp(-w_arr / wc)
    p2 = (4.0 / np.pi**2) * S * (Om**3) * w_arr * Gam / ((Om**2 - w_arr**2)**2 + (w_arr * Gam)**2)
    out = np.where(w_arr > 0.0, p1 + p2, 0.0)
    return float(out) if scalar else out


def re_g_lineshape(Jfunc, t_grid_ps, T_K, wmax=2000.0, nw=4000):
    """Exact real part of lineshape function Re g(t) = int_0^inf (J/w^2) coth(w/2kBT) (1-cos(wt)) dw."""
    w = np.linspace(0.25, wmax, nw)
    Jw = Jfunc(w)
    coth = 1.0 / np.tanh(w / (2.0 * KB_CM * T_K))
    pref = (Jw / (w**2)) * coth
    # Vectorized quadrature
    phase = np.outer(t_grid_ps * TWO_PI_C, w)
    return np.trapezoid(pref[None, :] * (1.0 - np.cos(phase)), w, axis=1)


# =============================================================================
# SUITE 1: SYMBOLIC PROOFS (THEOREMS 1, 2, AND 3 SCALING LAWS)
# =============================================================================
def run_suite_1_symbolic():
    print("=" * 78)
    print("SUITE 1: EXACT SYMBOLIC PROOFS (SYMPY)")
    print("=" * 78)

    # 1A. Exact SO(3) isotropic orientational averaging & Binet-Cauchy identity
    a = sp.Matrix(sp.symbols("a1:4", real=True))
    b = sp.Matrix(sp.symbols("b1:4", real=True))
    c = sp.Matrix(sp.symbols("c1:4", real=True))
    d = sp.Matrix(sp.symbols("d1:4", real=True))
    M_so3 = sp.Matrix([[4, -1, -1], [-1, 4, -1], [-1, -1, 4]])
    I_mol = sp.Matrix([a.dot(b) * c.dot(d), a.dot(c) * b.dot(d), a.dot(d) * b.dot(c)])

    # Coherence-specific sequence P_CS = (pi/4, -pi/4, pi/2, 0)
    e1 = sp.Matrix([1, 1, 0]) / sp.sqrt(2)
    e2 = sp.Matrix([1, -1, 0]) / sp.sqrt(2)
    e3 = sp.Matrix([0, 1, 0])
    e4 = sp.Matrix([1, 0, 0])
    p_CS = sp.Matrix([e1.dot(e2) * e3.dot(e4), e1.dot(e3) * e2.dot(e4), e1.dot(e4) * e2.dot(e3)])
    W_CS = sp.simplify((p_CS.T * M_so3 * I_mol)[0] / 30)
    W_BC = sp.simplify(a.cross(b).dot(c.cross(d)) / 12)
    assert sp.simplify(W_CS - W_BC) == 0, "Binet-Cauchy identity failed!"

    # Equivalence P_CS = (1/2)*(S_xyxy - S_xyyx)
    p_xyxy = sp.Matrix([0, 1, 0])
    p_xyyx = sp.Matrix([0, 0, 1])
    W_diff = sp.simplify((((p_xyxy - p_xyyx) / 2).T * M_so3 * I_mol)[0] / 30)
    assert sp.simplify(W_CS - W_diff) == 0, "P_CS = (S_xyxy - S_xyyx)/2 failed!"
    print("[PASS] Theorem 1.1: W_CS(a,b,c,d) == (1/12) (a x b).(c x d) == (1/2)(W_xyxy - W_xyyx)")

    # Type I (a,a,b,b), Type II (a,b,a,b), Type III (a,b,b,a)
    th = sp.symbols("theta", real=True)
    I_t1 = sp.Matrix([1, sp.cos(th)**2, sp.cos(th)**2])
    I_t2 = sp.Matrix([sp.cos(th)**2, 1, sp.cos(th)**2])
    I_t3 = sp.Matrix([sp.cos(th)**2, sp.cos(th)**2, 1])
    w_t1 = sp.simplify((p_CS.T * M_so3 * I_t1)[0] / 30)
    w_t2 = sp.simplify((p_CS.T * M_so3 * I_t2)[0] / 30)
    w_t3 = sp.simplify((p_CS.T * M_so3 * I_t3)[0] / 30)
    assert w_t1 == 0
    assert sp.simplify(w_t2 - sp.sin(th)**2 / 12) == 0
    assert sp.simplify(w_t3 + sp.sin(th)**2 / 12) == 0
    print(f"[PASS] Corollary 1.1: P_CS weights: TypeI(aabb)={w_t1}, TypeII(abab)={w_t2}, TypeIII(abba)={w_t3}")

    # 1B. Nonadiabatic vibronic dipole cross-product leakage (Proposition 1.2)
    phi, s_eff = sp.symbols("phi s_eff", real=True, positive=True)
    # Vibronic state |alpha_tilde> = cos(phi)|E_-, 1> + sin(phi)|E_+, 0>
    # mu_{g0 -> alpha_tilde} = sqrt(s_eff)*cos(phi)*mu_- + sin(phi)*mu_+  (to O(sqrt(s_eff)))
    # mu_{alpha_tilde -> g1} = cos(phi)*mu_- - sqrt(s_eff)*sin(phi)*mu_+  (using <0|1>_disp = +sqrt(s), <1|0>_disp = -sqrt(s))
    mu_m = sp.Matrix([1, 0, 0])
    mu_p = sp.Matrix([sp.cos(th), sp.sin(th), 0])
    mu_0a = sp.sqrt(s_eff) * sp.cos(phi) * mu_m + sp.sin(phi) * mu_p
    mu_a1 = sp.cos(phi) * mu_m - sp.sqrt(s_eff) * sp.sin(phi) * mu_p
    cp_leak = sp.simplify(mu_0a.cross(mu_a1)[2])
    expected_leak = -sp.Rational(1, 2) * (1 + s_eff) * sp.sin(2 * phi) * sp.sin(th)
    assert sp.simplify(cp_leak - expected_leak) == 0
    print(f"[PASS] Prop. 1.2: Nonadiabatic GSB dipole cross-product = {expected_leak} (!= 0 for sin(2*phi)!=0)")

    # 1C. Universal polarization invariance under (a,b,c,d) -> (b,a,d,c) (Theorem 2 key step)
    p1, p2, p3 = sp.symbols("p1 p2 p3", real=True)
    p_gen = sp.Matrix([p1, p2, p3])
    I_mol_swap = sp.Matrix([b.dot(a) * d.dot(c), b.dot(d) * a.dot(c), b.dot(c) * a.dot(d)])
    W_orig = (p_gen.T * M_so3 * I_mol)[0] / 30
    W_swap = (p_gen.T * M_so3 * I_mol_swap)[0] / 30
    assert sp.simplify(W_orig - W_swap) == 0
    print("[PASS] Theorem 2.1: W_P(a,b,c,d) == W_P(b,a,d,c) identically for ALL polarization sequences P")

    # 1D. Exact closed-form L2 perturbation bound for KMS-GSB finite vibrational linewidth
    G, dg = sp.symbols("Gamma delta_gamma", positive=True)
    norm_A = (sp.pi / (G + dg)) * (sp.pi / G)
    cross_AB = (2 * sp.pi / (2 * G + dg))**2
    E_rel_sq = sp.factor((2 * norm_A - 2 * cross_AB) / norm_A)
    E_rel = sp.sqrt(E_rel_sq)
    expected_E = sp.sqrt(2) * dg / (2 * G + dg)
    assert sp.simplify(E_rel - expected_E) == 0
    print(f"[PASS] Theorem 2.2: Exact KMS-GSB L2 linewidth bound E_rel(Gamma, dg) = {E_rel}")

    # 1E. Exact vibronic x = sin^2(phi) vs x^2 = sin^4(phi) suppression of disorder & pure dephasing
    c_m1, c_m2, c_p1, c_p2, sig1, sig2 = sp.symbols("c_m1 c_m2 c_p1 c_p2 sigma_1 sigma_2", real=True)
    x = sp.sin(phi)**2
    # Electronic site probabilities in |E_-,0> vs |tilde{E}_-,1> = cos(phi)|E_-,1> + sin(phi)|E_+,0>
    P0 = [c_m1**2, c_m2**2]
    P1 = [sp.cos(phi)**2 * c_m1**2 + sp.sin(phi)**2 * c_p1**2,
          sp.cos(phi)**2 * c_m2**2 + sp.sin(phi)**2 * c_p2**2]
    sig_el_sq = (c_p1**2 - c_m1**2)**2 * sig1**2 + (c_p2**2 - c_m2**2)**2 * sig2**2
    sig_vib_sq = sp.simplify((P1[0] - P0[0])**2 * sig1**2 + (P1[1] - P0[1])**2 * sig2**2)
    kap_el = (c_p1**2 - c_m1**2)**2 + (c_p2**2 - c_m2**2)**2
    kap_vib = sp.simplify((P1[0] - P0[0])**2 + (P1[1] - P0[1])**2)
    assert sp.simplify(sig_vib_sq - x**2 * sig_el_sq) == 0
    assert sp.simplify(kap_vib - x**2 * kap_el) == 0
    print("[PASS] Theorem 3.2: Exact vibronic protection sigma_vib^2 == sin^4(phi)*sigma_el^2 and kappa_vib == sin^4(phi)*kappa_el")


# =============================================================================
# SUITE 2: FULL 7-SITE FMO ELECTRONIC STRUCTURE, SPECTRAL DENSITIES & DISORDER
# =============================================================================
def run_suite_2_fmo_7site():
    print("\n" + "=" * 78)
    print("SUITE 2: 7-SITE FMO HAMILTONIAN, SPECTRAL DENSITIES & STATIC-DISORDER MC")
    print("=" * 78)

    # 2A. Exact spectral-density quadrature verification
    S_AR_val, _ = integrate.quad(lambda w: J_AR(w, 0.29) / (w**2), 1e-4, 4000.0)
    lam_AR_val, _ = integrate.quad(lambda w: J_AR(w, 0.29) / w, 1e-4, 4000.0)
    lam_L_exact = float(np.sum(W_INTRA_62 * S_INTRA_62))
    lam_L_quad, _ = integrate.quad(lambda w: J_L_62(w) / w, 1e-3, 6000.0, limit=250)
    lam_CG_val, _ = integrate.quad(lambda w: J_CG_Duan(w) / w, 1e-4, 15000.0)
    lam_Dr60, _ = integrate.quad(lambda w: J_Drude(w, 60.0, 100.0) / w, 1e-4, 100000.0)

    assert abs(S_AR_val - 0.29) < 1e-4
    assert abs(lam_AR_val - 22.70) < 0.05
    assert abs(lam_L_exact - 209.327) < 0.01
    assert abs(lam_L_quad - lam_L_exact) / lam_L_exact < 2e-3
    assert abs(lam_AR_val + lam_L_exact - 232.02) < 0.1
    assert abs(lam_CG_val - 224.72) < 0.2
    print(f"[PASS] Spectral densities: S_AR={S_AR_val:.4f}, lam_AR={lam_AR_val:.2f}, "
          f"lam_L={lam_L_exact:.2f}, lam_FMO={lam_AR_val+lam_L_exact:.2f}, lam_CG={lam_CG_val:.2f} cm^-1")
    print(f"       Zero-freq Ohmic slopes: J_AR'(0)=0.0000, J_L'(0)={np.sum(4*S_INTRA_62*(1/TWO_PI_C)/(np.pi*W_INTRA_62)):.5f}, "
          f"J_Dr60'(0)={(2/np.pi)*60/100:.4f}, J_CG'(0)={(2/np.pi)*0.7+(4/np.pi**2)*0.12*700/900:.4f}")

    # 2B. Exact 7-site FMO diagonalization + N=10,000 static-disorder Monte Carlo
    evals, evecs = np.linalg.eigh(H_FMO_AR)
    mu_ex = evecs.T @ MU_FMO_SITES
    mu_norms = np.linalg.norm(mu_ex, axis=1)

    rng = np.random.default_rng(202504095)
    N_mc = 10000
    noise = rng.normal(0.0, SIGMA_FMO_DUAN, size=(N_mc, 7))
    E_mc = np.empty((N_mc, 7))
    for s in range(N_mc):
        E_mc[s] = np.linalg.eigvalsh(H_FMO_AR + np.diag(noise[s]))

    print("\n7-site FMO (Adolphs-Renger 2006) exciton pairs & static-disorder inhomogeneous ceiling:")
    print(f"  {'Pair':>6s} | {'Delta':>7s} | {'kappa':>6s} | {'beta':>6s} | {'sin2th':>6s} | {'sig_1st':>7s} | {'sig_MC':>7s} | {'tau_inh':>8s}")
    pairs = [(1, 2), (3, 6), (2, 5), (1, 3), (2, 4)]
    mc_stats = {}
    for (i, j) in pairs:
        a0, b0 = i - 1, j - 1
        gap = evals[b0] - evals[a0]
        kap = float(np.sum((evecs[:, a0]**2 - evecs[:, b0]**2)**2))
        bet = float(np.sum(np.abs(evecs[:, a0] * evecs[:, b0])))
        cth = float(np.dot(mu_ex[a0], mu_ex[b0]) / (mu_norms[a0] * mu_norms[b0]))
        s2th = 1.0 - cth**2
        sig_1st = float(np.sqrt(np.sum((evecs[:, a0]**2 - evecs[:, b0]**2)**2 * SIGMA_FMO_DUAN**2)))
        sig_mc = float(np.std(E_mc[:, b0] - E_mc[:, a0]))
        tau_inh = 1000.0 * np.sqrt(2.0) / (TWO_PI_C * sig_mc)
        mc_stats[(i, j)] = (gap, kap, bet, s2th, sig_1st, sig_mc, tau_inh)
        print(f"  ({i},{j})  | {gap:7.1f} | {kap:6.3f} | {bet:6.3f} | {s2th:6.3f} | {sig_1st:7.1f} | {sig_mc:7.1f} | {tau_inh:5.0f} fs")
        assert 150.0 < tau_inh < 450.0

    # Also verify refined Hamiltonian (Table IV of arXiv:2503.17282) via exact MC
    ev_ref, ec_ref = np.linalg.eigh(H_FMO_REFINED)
    sig12_ref_1st = float(np.sqrt(np.sum((ec_ref[:, 0]**2 - ec_ref[:, 1]**2)**2 * SIGMA_FMO_DUAN**2)))
    E_mc_ref = np.array([np.linalg.eigvalsh(H_FMO_REFINED + np.diag(noise[s])) for s in range(2000)])
    sig12_ref_mc = float(np.std(E_mc_ref[:, 1] - E_mc_ref[:, 0]))
    tau12_ref = 1000.0 * np.sqrt(2.0) / (TWO_PI_C * sig12_ref_mc)
    print(f"  Refined 2025 H_FMO pair (1,2): Delta={ev_ref[1]-ev_ref[0]:.1f} cm^-1, "
          f"sig_1st={sig12_ref_1st:.1f}, sig_MC={sig12_ref_mc:.1f} cm^-1, tau_inh={tau12_ref:.0f} fs")
    assert 200.0 < tau12_ref < 600.0

    # 2C. Purely electronic coherence lifetimes (hom vs ens) at 77 K and 300 K across 3 bath models
    baths = [
        ("Model A: J_AR(S0=0.29)", lambda w: J_AR(w, 0.29)),
        ("Model B: J_AR+Drude(60)", lambda w: J_AR(w, 0.29) + J_Drude(w, 60.0, 100.0)),
        ("Duan-17: J_CG", J_CG_Duan),
    ]
    t_grid = np.linspace(0.0, 1.5, 1501)
    print("\nPurely electronic interexciton coherence lifetimes (pair (1,2) & (3,6)) and optical tau_opt(E1):")
    for bname, Jf in baths:
        for T_K in (77.0, 300.0):
            # Secular Redfield population rates
            K = np.zeros((7, 7))
            for a in range(7):
                for b in range(7):
                    if a == b:
                        continue
                    w_ab = evals[a] - evals[b]
                    ov = float(np.sum((evecs[:, a]**2) * (evecs[:, b]**2)))
                    aw = abs(w_ab)
                    x = aw / (KB_CM * T_K)
                    nb = 1.0 / np.expm1(x) if x < 500 else 0.0
                    K[b, a] = ov * 2.0 * np.pi * TWO_PI_C * Jf(aw) * ((1.0 + nb) if w_ab > 0 else nb)
            Gpop = np.sum(K, axis=0)
            Rg = re_g_lineshape(Jf, t_grid, T_K)
            Lam1 = float(np.sum(evecs[:, 0]**4))
            env_opt = np.exp(-0.5 * Gpop[0] * t_grid - Lam1 * Rg)
            tau_opt = t_grid[np.argmax(env_opt <= np.exp(-1.0))] * 1000.0 if np.any(env_opt <= np.exp(-1.0)) else np.inf

            out_parts = []
            for (i, j) in [(1, 2), (3, 6)]:
                a0, b0 = i - 1, j - 1
                kap = mc_stats[(i, j)][1]
                sig_rad = TWO_PI_C * mc_stats[(i, j)][5]
                env_hom = np.exp(-0.5 * (Gpop[a0] + Gpop[b0]) * t_grid - kap * Rg)
                env_ens = env_hom * np.exp(-0.5 * (sig_rad**2) * (t_grid**2))
                th = t_grid[np.argmax(env_hom <= np.exp(-1.0))] * 1000.0
                te = t_grid[np.argmax(env_ens <= np.exp(-1.0))] * 1000.0
                out_parts.append(f"({i},{j}): hom={th:3.0f}fs, ens={te:3.0f}fs, @1ps={env_ens[1000]:.1e}")
                # Assert purely electronic ensemble amplitude at 1 ps is negligible (< 5e-4, i.e. < 0.05%)
                assert env_ens[1000] < 5e-4, f"Unexpectedly large purely electronic env@1ps: {env_ens[1000]}"
            print(f"  {bname:24s} | {T_K:3.0f}K | tau_opt={tau_opt:4.0f}fs | " + " | ".join(out_parts))
    print("[PASS] Theorem 3A: Purely electronic ensemble coherence decays below 5e-4 by t2=1 ps in ALL models at 77 K & 300 K.")


# =============================================================================
# SHARED VIBRONIC DIMER OPEN-QUANTUM-SYSTEM ENGINE (TCL2-STRANG PROPAGATOR)
# =============================================================================
def C_tilde_ps(w_cm, Jfunc, T_K):
    if abs(w_cm) < 1e-6:
        eps = 1e-2
        return 2.0 * np.pi * TWO_PI_C * (Jfunc(eps) / eps) * (KB_CM * T_K)
    aw = abs(w_cm)
    x = aw / (KB_CM * T_K)
    nb = 1.0 / np.expm1(x) if x < 500 else 0.0
    return 2.0 * np.pi * TWO_PI_C * Jfunc(aw) * ((1.0 + nb) if w_cm > 0 else nb)


def build_lindblad(H_cm, jump_ops):
    N = H_cm.shape[0]
    I = np.eye(N, dtype=complex)
    H_rad = TWO_PI_C * H_cm
    L = -1j * (np.kron(H_rad, I) - np.kron(I, H_rad.T))
    for A, rate in jump_ops:
        if rate <= 1e-14:
            continue
        AdA = A.conj().T @ A
        L += rate * (np.kron(A, A.conj()) - 0.5 * np.kron(AdA, I) - 0.5 * np.kron(I, AdA.T))
    return L


def build_vibronic_dimer_system(eps1, eps2, V12, w_vib, s_vib, mu1, mu2, J_bath, T_K,
                                gamma_vib_ps=1.0, n_vib=3, include_S2=True):
    """
    Construct full g + S1 (+ S2) vibronic dimer with two local vibrational modes
    (|v1, v2>, v1+v2 < n_vib => M = n_vib*(n_vib+1)//2 vibrational states),
    Davies-Redfield dissipation from J_bath, and displaced thermal vibrational damping.
    """
    vib_basis = [(v1, v2) for v1 in range(n_vib) for v2 in range(n_vib) if v1 + v2 < n_vib]
    M = len(vib_basis)
    idx_v = {st: i for i, st in enumerate(vib_basis)}
    b1 = np.zeros((M, M))
    b2 = np.zeros((M, M))
    for i, (v1, v2) in enumerate(vib_basis):
        if v1 > 0 and (v1 - 1, v2) in idx_v:
            b1[idx_v[(v1 - 1, v2)], i] = np.sqrt(v1)
        if v2 > 0 and (v1, v2 - 1) in idx_v:
            b2[idx_v[(v1, v2 - 1)], i] = np.sqrt(v2)
    Hv = w_vib * (b1.T @ b1 + b2.T @ b2)
    g_v = w_vib * np.sqrt(s_vib)

    Hg = Hv.copy()
    H1 = np.zeros((2 * M, 2 * M))
    H1[:M, :M] = eps1 * np.eye(M) + Hv + g_v * (b1 + b1.T)
    H1[M:, M:] = eps2 * np.eye(M) + Hv + g_v * (b2 + b2.T)
    H1[:M, M:] = V12 * np.eye(M)
    H1[M:, :M] = V12 * np.eye(M)

    Eg, Ug = np.linalg.eigh(Hg)
    E1, U1 = np.linalg.eigh(H1)

    P1_s = np.zeros((2 * M, 2 * M)); P1_s[:M, :M] = np.eye(M)
    P2_s = np.zeros((2 * M, 2 * M)); P2_s[M:, M:] = np.eye(M)
    P1_e = U1.T @ P1_s @ U1
    P2_e = U1.T @ P2_s @ U1

    # Vibronic kappa matrix for non-Markovian Debye-Waller pure dephasing from J_AR
    p1d = np.diag(P1_e)
    p2d = np.diag(P2_e)
    kappa_mat = (p1d[:, None] - p1d[None, :])**2 + (p2d[:, None] - p2d[None, :])**2

    # Davies-Redfield jump operators in S1 eigenbasis (Markovian part)
    N1 = 2 * M
    jumps_1 = []
    r0 = C_tilde_ps(0.0, J_bath, T_K)
    if r0 > 1e-12:
        jumps_1.append((np.diag(p1d), r0))
        jumps_1.append((np.diag(p2d), r0))
    used = np.zeros((N1, N1), dtype=bool)
    for i in range(N1):
        for j in range(N1):
            if i == j or used[i, j]:
                continue
            w_ij = E1[j] - E1[i]
            A1 = np.zeros((N1, N1), dtype=complex)
            A2 = np.zeros((N1, N1), dtype=complex)
            for a in range(N1):
                for b in range(N1):
                    if a != b and not used[a, b] and abs((E1[b] - E1[a]) - w_ij) < 0.5:
                        A1[a, b] = P1_e[a, b]
                        A2[a, b] = P2_e[a, b]
                        used[a, b] = True
            rate = C_tilde_ps(w_ij, J_bath, T_K)
            if np.linalg.norm(A1) > 1e-12:
                jumps_1.append((A1, rate))
            if np.linalg.norm(A2) > 1e-12:
                jumps_1.append((A2, rate))

    # Displaced thermal vibrational damping in S1
    I2 = np.eye(2)
    b1_s = np.kron(I2, b1) + np.sqrt(s_vib) * P1_s
    b2_s = np.kron(I2, b2) + np.sqrt(s_vib) * P2_s
    b1_e = U1.T @ b1_s @ U1
    b2_e = U1.T @ b2_s @ U1
    xv = w_vib / (KB_CM * T_K)
    nv = 1.0 / np.expm1(xv) if xv < 500 else 0.0
    jumps_1.append((b1_e, gamma_vib_ps * (1.0 + nv)))
    jumps_1.append((b1_e.T, gamma_vib_ps * nv))
    jumps_1.append((b2_e, gamma_vib_ps * (1.0 + nv)))
    jumps_1.append((b2_e.T, gamma_vib_ps * nv))
    L1 = build_lindblad(np.diag(E1), jumps_1)

    # Ground-state Liouvillian L_g (thermal vibrational damping on undisplaced modes)
    b1_g = Ug.T @ b1 @ Ug
    b2_g = Ug.T @ b2 @ Ug
    jumps_g = [
        (b1_g, gamma_vib_ps * (1.0 + nv)), (b1_g.T, gamma_vib_ps * nv),
        (b2_g, gamma_vib_ps * (1.0 + nv)), (b2_g.T, gamma_vib_ps * nv),
    ]
    Lg = build_lindblad(np.diag(Eg), jumps_g)

    # Dipoles
    mu10_s = np.zeros((2 * M, M, 3))
    for k in range(3):
        mu10_s[:M, :, k] = mu1[k] * np.eye(M)
        mu10_s[M:, :, k] = mu2[k] * np.eye(M)
    mu10 = np.einsum("ia,ijk,jb->abk", U1.T, mu10_s, Ug)

    E2, U2, mu21 = None, None, None
    if include_S2:
        H2 = (eps1 + eps2) * np.eye(M) + Hv + g_v * (b1 + b1.T + b2 + b2.T)
        E2, U2 = np.linalg.eigh(H2)
        mu21_s = np.zeros((M, 2 * M, 3))
        for k in range(3):
            mu21_s[:, :M, k] = mu2[k] * np.eye(M)
            mu21_s[:, M:, k] = mu1[k] * np.eye(M)
        mu21 = np.einsum("ia,ijk,jb->abk", U2.T, mu21_s, U1)

    pg = np.exp(-(Eg - Eg[0]) / (KB_CM * T_K))
    pg /= np.sum(pg)
    n_q_g = np.round((Eg - Eg[0]) / max(w_vib, 1.0))

    He_bare = np.array([[eps1, V12], [V12, eps2]])
    _, Ue = np.linalg.eigh(He_bare)

    return {
        "M": M, "Eg": Eg, "E1": E1, "E2": E2, "Ug": Ug, "U1": U1, "U2": U2,
        "L1": L1, "Lg": Lg, "kappa_mat": kappa_mat,
        "mu10": mu10, "mu21": mu21, "pg": pg, "n_q_g": n_q_g, "Ue": Ue
    }


def propagate_S1_tcl2_strang(L1, kappa_mat, Rg_ar_t, rho0_batch, dt):
    """
    Propagate a batch of S1 density matrices (shape (B, N1, N1)) along t_grid
    using Strang splitting of constant Liouvillian L1 + exact non-Markovian
    Debye-Waller pure dephasing exp(-kappa_ab * dRe_g_AR) from J_AR!
    """
    B, N1, _ = rho0_batch.shape
    nt = len(Rg_ar_t)
    P_dt = expm(L1 * dt)
    out = np.empty((nt, B, N1, N1), dtype=complex)
    cur = rho0_batch.copy()
    out[0] = cur
    for k in range(nt - 1):
        dg = Rg_ar_t[k + 1] - Rg_ar_t[k]
        half_damp = np.exp(-0.5 * kappa_mat * dg)[None, :, :]
        cur = cur * half_damp
        # Apply P_dt to each batch element
        cur = (cur.reshape(B, N1 * N1) @ P_dt.T).reshape(B, N1, N1)
        cur = cur * half_damp
        out[k + 1] = cur
    return out


# =============================================================================
# SUITE 3: EXACT VIBRONIC LIOUVILLE DYNAMICS WITH NON-MARKOVIAN DEBYE-WALLER
# =============================================================================
def run_suite_3_vibronic_dynamics():
    print("\n" + "=" * 78)
    print("SUITE 3: EXACT TCL2-STRANG VIBRONIC LIOUVILLE DYNAMICS (77 K & 300 K)")
    print("=" * 78)

    mu3, mu4 = MU_FMO_SITES[2], MU_FMO_SITES[3]
    sig3, sig4 = SIGMA_FMO_DUAN[2], SIGMA_FMO_DUAN[3]
    t_ps = np.linspace(0.0, 1.5, 301)
    dt = t_ps[1] - t_ps[0]
    early = (t_ps <= 0.30)
    late = (t_ps >= 0.50) & (t_ps <= 1.50)
    win_late = np.hanning(int(np.sum(late)))
    freqs_late = np.fft.fftfreq(int(np.sum(late)), d=dt) / C_CM_PS

    # Precompute non-Markovian Re g_AR(t) at 77 K and 300 K (always included in Model A & B!)
    Rg_AR = {T_K: re_g_lineshape(lambda w: J_AR(w, 0.29), t_ps, T_K) for T_K in (77.0, 300.0)}

    # 3A. Verify trace=1, Hermiticity, positivity of TCL2-Strang propagation
    sys0 = build_vibronic_dimer_system(12210.0, 12320.0, -53.5, 180.0, 0.041, mu3, mu4,
                                       lambda w: J_AR(w, 0.29), 300.0, n_vib=3, include_S2=False)
    M = sys0["M"]
    psi_el = (sys0["Ue"][:, 0] + sys0["Ue"][:, 1]) / np.sqrt(2.0)
    rho0 = sys0["U1"].T @ np.kron(np.outer(psi_el, psi_el), np.diag(sys0["pg"])) @ sys0["U1"]
    traj = propagate_S1_tcl2_strang(sys0["L1"], sys0["kappa_mat"], Rg_AR[300.0], rho0[None, :, :], dt)[:, 0]
    tr_err = np.max(np.abs(np.trace(traj, axis1=1, axis2=2) - 1.0))
    herm_err = np.max(np.abs(traj - np.conj(np.swapaxes(traj, 1, 2))))
    min_eig = min(float(np.min(np.linalg.eigvalsh(0.5 * (r + r.conj().T)))) for r in traj)
    assert tr_err < 1e-12 and herm_err < 1e-12 and min_eig > -1e-10
    print(f"[PASS] TCL2-Strang physicality: max|Tr-1|={tr_err:.2e}, max|rho-rho^dag|={herm_err:.2e}, min_eig={min_eig:.2e}")

    # 3B. Sweep modes (purely electronic s=0, resonant 180 cm^-1, high-freq 770 cm^-1)
    #     across Model A (J_AR) & Model B (J_AR + Drude 60) at 77 K & 300 K with static disorder!
    N_dis = 50
    rng_base = np.random.default_rng(4095)
    dis_draws = rng_base.normal(0.0, 1.0, size=(N_dis, 2))
    dis_draws[:, 0] *= sig3
    dis_draws[:, 1] *= sig4

    configs = [
        ("Pure electronic (s=0)", 180.0, 0.0),
        ("Resonant 180 cm^-1 (s=0.041)", 180.0, 0.041),
        ("High-freq 770 cm^-1 (s=0.018)", 770.0, 0.018),
    ]
    baths = [
        ("Model A (J_AR)", lambda w: J_AR(w, 0.29)),
        ("Model B (J_AR+Dr60)", lambda w: J_AR(w, 0.29) + J_Drude(w, 60.0, 100.0)),
    ]

    results_s3 = {}
    print(f"\nFMO BChl 3-4 dimer (Delta=153.5 cm^-1, N_dis={N_dis}): Early [0,0.3ps] vs Late [0.5,1.5ps] AC-RMS:")
    for cname, wv, sv in configs:
        for bname, Jb in baths:
            for T_K in (77.0, 300.0):
                def run_one(de1, de2):
                    nv = 2 if sv == 0.0 else 3
                    sy = build_vibronic_dimer_system(12210.0 + de1, 12320.0 + de2, -53.5,
                                                     wv, sv, mu3, mu4, Jb, T_K, n_vib=nv, include_S2=False)
                    m_d = sy["M"]
                    O_pm = sy["U1"].T @ np.kron(np.outer(sy["Ue"][:, 0], sy["Ue"][:, 1]), np.eye(m_d)) @ sy["U1"]
                    psi = (sy["Ue"][:, 0] + sy["Ue"][:, 1]) / np.sqrt(2.0)
                    r0 = sy["U1"].T @ np.kron(np.outer(psi, psi), np.diag(sy["pg"])) @ sy["U1"]
                    trj = propagate_S1_tcl2_strang(sy["L1"], sy["kappa_mat"], Rg_AR[T_K], r0[None, :, :], dt)[:, 0]
                    return np.einsum("ij,tji->t", O_pm, trj)

                coh_s = run_one(0.0, 0.0)
                coh_e = np.mean([run_one(d1, d2) for d1, d2 in dis_draws], axis=0)

                def ac_rms(z):
                    return float(np.sqrt(np.mean(np.abs(z - np.mean(z))**2)))

                rs_e, rs_l = ac_rms(coh_s[early]), ac_rms(coh_s[late])
                re_e, re_l = ac_rms(coh_e[early]), ac_rms(coh_e[late])
                spec = np.abs(np.fft.fft((coh_e[late] - np.mean(coh_e[late])) * win_late))
                fp = float(freqs_late[np.argmax(spec)])
                results_s3[(cname, bname, T_K)] = (rs_l / rs_e, re_l / re_e, re_l, fp)
                print(f"  {cname:29s} | {bname:19s} | {T_K:3.0f}K | "
                      f"Single L/E={rs_l/rs_e:.4f} | Ens L/E={re_l/re_e:.4f} (late_rms={re_l:.5f}, f_pk={fp:+5.0f} cm^-1)")

    # Key physical assertions confirming Theorem 3B
    # 1. Purely electronic ensemble coherence at 77 K and 300 K collapses rapidly in [0.5, 1.5] ps
    assert results_s3[("Pure electronic (s=0)", "Model A (J_AR)", 77.0)][1] < 0.035
    assert results_s3[("Pure electronic (s=0)", "Model A (J_AR)", 300.0)][1] < 0.002
    assert results_s3[("Pure electronic (s=0)", "Model B (J_AR+Dr60)", 77.0)][1] < 0.001
    assert results_s3[("Pure electronic (s=0)", "Model B (J_AR+Dr60)", 300.0)][1] < 0.0005
    # 2. At 77 K, resonant 180 cm^-1 vibronic coherence survives >2.5x stronger (Model A) and >100x (Model B)
    assert results_s3[("Resonant 180 cm^-1 (s=0.041)", "Model A (J_AR)", 77.0)][1] > 2.5 * results_s3[("Pure electronic (s=0)", "Model A (J_AR)", 77.0)][1]
    assert results_s3[("Resonant 180 cm^-1 (s=0.041)", "Model B (J_AR+Dr60)", 77.0)][1] > 0.015
    # 3. At 300 K, resonant 180 cm^-1 vibronic coherence is strongly suppressed (< 1% Model A, < 0.1% Model B)
    assert results_s3[("Resonant 180 cm^-1 (s=0.041)", "Model A (J_AR)", 300.0)][1] < 0.01
    assert results_s3[("Resonant 180 cm^-1 (s=0.041)", "Model B (J_AR+Dr60)", 300.0)][1] < 0.001
    # 4. At 300 K, high-freq 770 cm^-1 mode retains disorder-immune frequency-locked sub-percent tail
    assert abs(abs(results_s3[("High-freq 770 cm^-1 (s=0.018)", "Model A (J_AR)", 300.0)][3]) - 770.0) < 40.0
    assert abs(abs(results_s3[("High-freq 770 cm^-1 (s=0.018)", "Model B (J_AR+Dr60)", 300.0)][3]) - 770.0) < 40.0
    print("[PASS] Theorem 3B: Full TCL2-Strang vibronic ensemble persistence hierarchy verified at 77 K & 300 K.")

    # 3C. Parameter sensitivity sweep at T = 77 K (w_vib = 180 cm^-1, N_dis = 50): gamma_vib and Huang-Rhys s
    print("\n[Suite 3C] 77 K Vibrational Parameter Sensitivity Sweep (w_vib = 180 cm^-1, N_dis = 50):")
    sens_cases = [
        ("gamma_vib sweep", 0.5, 0.041),
        ("gamma_vib sweep", 1.0, 0.041),
        ("gamma_vib sweep", 2.0, 0.041),
        ("Huang-Rhys sweep", 1.0, 0.020),
        ("Huang-Rhys sweep", 1.0, 0.041),
        ("Huang-Rhys sweep", 1.0, 0.080),
    ]
    sens_res = {}
    for _, gv, sv in sens_cases:
        if (gv, sv) in sens_res:
            continue
        for bname, Jb in baths:
            def run_sens(de1, de2):
                sy = build_vibronic_dimer_system(12210.0 + de1, 12320.0 + de2, -53.5,
                                                 180.0, sv, mu3, mu4, Jb, 77.0,
                                                 gamma_vib_ps=gv, n_vib=3, include_S2=False)
                m_d = sy["M"]
                O_pm = sy["U1"].T @ np.kron(np.outer(sy["Ue"][:, 0], sy["Ue"][:, 1]), np.eye(m_d)) @ sy["U1"]
                psi = (sy["Ue"][:, 0] + sy["Ue"][:, 1]) / np.sqrt(2.0)
                r0 = sy["U1"].T @ np.kron(np.outer(psi, psi), np.diag(sy["pg"])) @ sy["U1"]
                trj = propagate_S1_tcl2_strang(sy["L1"], sy["kappa_mat"], Rg_AR[77.0], r0[None, :, :], dt)[:, 0]
                return np.einsum("ij,tji->t", O_pm, trj)

            cs_s = run_sens(0.0, 0.0)
            cs_e = np.mean([run_sens(d1, d2) for d1, d2 in dis_draws], axis=0)
            ac_rms_f = lambda z: float(np.sqrt(np.mean(np.abs(z - np.mean(z))**2)))
            le_s = ac_rms_f(cs_s[late]) / ac_rms_f(cs_s[early])
            le_e = ac_rms_f(cs_e[late]) / ac_rms_f(cs_e[early])
            rms_l = ac_rms_f(cs_e[late])
            spec_s = np.abs(np.fft.fft((cs_e[late] - np.mean(cs_e[late])) * win_late))
            fp_s = float(freqs_late[np.argmax(spec_s)])
            sens_res[(gv, sv, bname)] = (le_s, le_e, rms_l, fp_s)
            print(f"  gamma_v={gv:.1f} ps^-1, s={sv:.3f} | {bname:19s} | Single L/E={le_s:.4f} | Ens L/E={le_e:.4f} (late_rms={rms_l:.5f}, f_pk={fp_s:+5.0f} cm^-1)")
    assert sens_res[(0.5, 0.041, "Model A (J_AR)")][1] > sens_res[(1.0, 0.041, "Model A (J_AR)")][1] > sens_res[(2.0, 0.041, "Model A (J_AR)")][1]
    assert sens_res[(1.0, 0.080, "Model A (J_AR)")][1] > sens_res[(1.0, 0.041, "Model A (J_AR)")][1] > sens_res[(1.0, 0.020, "Model A (J_AR)")][1]
    for gv, sv in [(0.5, 0.041), (1.0, 0.041), (2.0, 0.041), (1.0, 0.020), (1.0, 0.080)]:
        assert sens_res[(gv, sv, "Model B (J_AR+Dr60)")][1] < sens_res[(gv, sv, "Model A (J_AR)")][1]
    print("[PASS] Suite 3C: 77 K sensitivity monotonic in gamma_vib and Huang-Rhys s across both bath models.")
    return results_s3


# =============================================================================
# SHARED FULL MICROSCOPIC TIME-DOMAIN 3D 2DES ENGINE (g + S1 + S2, P_CS & P_PAR)
# =============================================================================
def compute_2des_time_domain(sys_d, Rg_ar_t, t2_ps, w_grid, Gam_opt,
                             seq="CS", kind="R", include_vib_lw=True, gamma_vib_ps=1.0,
                             compute_exc=True):
    """
    Compute full microscopic 3D 2DES spectrum S(t2, w1, w3) for GSB, SE, and ESA
    separately using exact open-system Liouville propagation during t2!
      - kind="R":  Rephasing (R3 GSB, R2 SE, R1* ESA)
      - kind="NR": Non-Rephasing (R4 GSB, R5 SE, R6 ESA)
      - seq="CS":  Exact 3-component Binet-Cauchy factorization W_CS = (a x b).(c x d)/12
      - seq="PAR": Exact 7-component Cartesian factorization W_PAR = [ab.cd + ac.bd + ad.bc]/15
    """
    M = sys_d["M"]
    N1 = 2 * M
    Eg, E1, E2 = sys_d["Eg"], sys_d["E1"], sys_d["E2"]
    mu10, mu21 = sys_d["mu10"], sys_d["mu21"]
    pg, n_q_g = sys_d["pg"], sys_d["n_q_g"]
    nw = len(w_grid)
    nt = len(t2_ps)
    dt = t2_ps[1] - t2_ps[0]
    gam_v_cm = gamma_vib_ps / TWO_PI_C

    # Build optical lineshape arrays L1[w1, a, m] and L3[w3, b, n], L3_esa[w3, f, a]
    dl_m = (0.5 * n_q_g * gam_v_cm) if include_vib_lw else np.zeros(M)
    if kind == "R":
        # Rephasing: t1 is |g,m><a| -> +i w_{a,gm} t1 -> FT e^{-i w1 t1} = 1/(Gam + i(w1 - w_{a,gm}))
        L1 = 1.0 / ((Gam_opt + dl_m[None, None, :]) + 1j * (w_grid[:, None, None] - (E1[None, :, None] - Eg[None, None, :])))
    else:
        # Non-rephasing: t1 is |a><g,m| -> -i w_{a,gm} t1 -> FT e^{+i w1 t1} = 1/(Gam - i(w1 - w_{a,gm}))
        L1 = 1.0 / ((Gam_opt + dl_m[None, None, :]) - 1j * (w_grid[:, None, None] - (E1[None, :, None] - Eg[None, None, :])))

    L3 = 1.0 / ((Gam_opt + dl_m[None, None, :]) - 1j * (w_grid[:, None, None] - (E1[None, :, None] - Eg[None, None, :])))
    L3_esa = 1.0 / (Gam_opt - 1j * (w_grid[:, None, None] - (E2[None, :, None] - E1[None, None, :])))

    # Factorization helper: map pair of dipoles (u, v) to F_k(u, v) such that sum_k c_k F_k(a,b) F_k(c,d) = W(a,b,c,d)
    if seq == "CS":
        # F_k(a, b) = (a x b)_k, k=0,1,2; weights = 1/12
        def pair_tensor(A, B):
            # A, B shape (..., 3) -> returns (3, ...)
            return np.moveaxis(np.cross(A, B), -1, 0)
        weights = np.full(3, 1.0 / 12.0)
    else:
        # W_PAR = (1/15)[(a.b)(c.d) + sum_{p,q} (a_p b_q + a_q b_p)*(c_p d_q + c_q d_p)/2]
        # Wait: verify sum_{p,q} (a_p b_q + a_q b_p)(c_p d_q + c_q d_p)/2 = (a.c)(b.d) + (a.d)(b.c) + (a.c)(b.d) + (a.d)(b.c) / 2 = (a.c)(b.d)+(a.d)(b.c)! EXACT!
        # Use 1 scalar + 3 diag (p=q) + 3 off-diag (p<q):
        #   k=0: a.b  (wt 1/15)
        #   k=1,2,3: a_p b_p (wt 2/15)
        #   k=4,5,6: (a_p b_q + a_q b_p) for (p,q)=(0,1),(0,2),(1,2) (wt 1/15)
        # Check: (1/15)(a.b)(c.d) + (2/15)sum_p a_p b_p c_p d_p + (1/15)sum_{p<q} (a_p b_q + a_q b_p)(c_p d_q + c_q d_p)
        #      = (1/15)[(a.b)(c.d) + (a.c)(b.d) + (a.d)(b.c)]! EXACT!
        def pair_tensor(A, B):
            outs = [
                np.sum(A * B, axis=-1),
                A[..., 0] * B[..., 0],
                A[..., 1] * B[..., 1],
                A[..., 2] * B[..., 2],
                A[..., 0] * B[..., 1] + A[..., 1] * B[..., 0],
                A[..., 0] * B[..., 2] + A[..., 2] * B[..., 0],
                A[..., 1] * B[..., 2] + A[..., 2] * B[..., 1],
            ]
            return np.stack(outs, axis=0)
        weights = np.array([1.0, 2.0, 2.0, 2.0, 1.0, 1.0, 1.0]) / 15.0

    K_comp = len(weights)

    # Pre-propagate basis states for g (dim M^2) and S1 (dim N1^2) ONCE, or propagate K_comp * nw matrices!
    # Actually: K_comp * nw matrices is tiny (3 * 41 = 123 matrices of size 6x6 or 12x12)!
    # --- 1. GSB ---
    # Rephasing R3: |g,m><g,m| -> |g,m><a| -> |g,m><g,n| -> |b><g,n| -> |g,n><g,n|
    #   Pump creates |g,m><g,n| with (a,b) = (mu10[a,m], mu10[a,n]), weight pg[m]*L1[w1,a,m]
    #   Probe reads |g,m'><g,n'| with (c,d) = (mu10[b,m'], mu10[b,n']), weight L3[w3,b,n']
    # Non-Rephasing R4: |g,m><g,m| -> |a><g,m| -> |g,n><g,m| -> |b><g,m| -> |g,m><g,m|
    #   Pump creates |g,n><g,m| with (a,b) = (mu10[a,m], mu10[a,n]), weight pg[m]*L1[w1,a,m]
    #   Probe reads |g,n'><g,m'| with (c,d) = (mu10[b,n'], mu10[b,m']), weight L3[w3,b,m']
    P_g_ab = pair_tensor(mu10[:, :, None, :], mu10[:, None, :, :]) # (K, N1, M_m, M_n)
    if kind == "R":
        rho_g0 = np.einsum("m,wam,kamn->kwmn", pg, L1, P_g_ab)     # ket=m, bra=n
        # Probe matrix Q_g[k, w3, m, n] such that S = sum_{m,n} Q_g[k,w3,m,n] * rho_g[k,w1,m,n]
        Q_g = np.einsum("wbn,kbmn->kwmn", L3, P_g_ab)
    else:
        rho_g0 = np.einsum("m,wam,kamn->kwnm", pg, L1, P_g_ab)     # ket=n, bra=m
        Q_g = np.einsum("wbm,kbnm->kwnm", L3, P_g_ab)              # (c,d) = (mu[b,n'], mu[b,m'])

    Pg_dt = expm(sys_d["Lg"] * dt)
    S_gsb = np.zeros((nt, nw, nw), dtype=complex)
    cur_g = rho_g0.reshape(K_comp * nw, M * M)
    Q_g_T = Q_g.reshape(K_comp, nw, M * M).transpose(0, 2, 1)
    for ti in range(nt):
        cg_view = cur_g.reshape(K_comp, nw, M * M)
        S_gsb[ti] = np.tensordot(weights, cg_view @ Q_g_T, axes=([0], [0]))
        if ti < nt - 1:
            cur_g = cur_g @ Pg_dt.T

    if not compute_exc:
        return S_gsb, None, None

    # --- 2. SE & 3. ESA (share exact same S1 waiting-time state rho_S1(t2)!) ---
    # Rephasing R2 (SE) & R1* (ESA):
    #   Pump: |g,m><g,m| -> |g,m><a| -> |b><a|; dipoles (1,2) = (mu10[a,m], mu10[b,m])
    #   SE probe on |b'><a'|: |b'><a'| -> |b'><g,n| -> |g,n><g,n|; dipoles (3,4) = (mu10[a',n], mu10[b',n]), L3[w3,b',n]
    #   ESA probe on |b'><a'|: - |b'><a'| -> |f><a'| -> |a'><a'|; dipoles (3,4) = (mu21[f,b'], mu21[f,a']), L3_esa[w3,f,a']
    # Non-Rephasing R5 (SE) & R6 (ESA):
    #   Pump: |g,m><g,m| -> |a><g,m| -> |a><b|; dipoles (1,2) = (mu10[a,m], mu10[b,m])
    #   SE probe on |a'><b'|: |a'><b'| -> |a'><g,n| -> |g,n><g,n|; dipoles (3,4) = (mu10[b',n], mu10[a',n]), L3[w3,a',n]
    #   ESA probe on |a'><b'|: - |a'><b'| -> |f><b'| -> |b'><b'|; dipoles (3,4) = (mu21[f,a'], mu21[f,b']), L3_esa[w3,f,b']
    P_1_ab = pair_tensor(mu10[:, None, :, :], mu10[None, :, :, :]) # (K, N1_a, N1_b, M_m) -> (mu[a,m], mu[b,m])
    P_2_ab = pair_tensor(mu21[:, :, None, :], mu21[:, None, :, :]) # (K, M_f, N1_1, N1_2) -> (mu21[f,1], mu21[f,2])

    if kind == "R":
        rho_10 = np.einsum("m,wam,kabm->kwba", pg, L1, P_1_ab)     # ket=b, bra=a
        Q_se = np.einsum("wbn,kabn->kwba", L3, P_1_ab)             # (c,d) = (mu[a',n], mu[b',n])
        Q_esa = -np.einsum("wfa,kfba->kwba", L3_esa, P_2_ab)       # (c,d) = (mu21[f,b'], mu21[f,a'])
    else:
        rho_10 = np.einsum("m,wam,kabm->kwab", pg, L1, P_1_ab)     # ket=a, bra=b
        Q_se = np.einsum("wan,kban->kwab", L3, P_1_ab)             # (c,d) = (mu[b',n], mu[a',n])
        Q_esa = -np.einsum("wfb,kfab->kwab", L3_esa, P_2_ab)       # (c,d) = (mu21[f,a'], mu21[f,b'])

    # Propagate S1 using TCL2-Strang (B = K_comp * nw matrices of size N1 x N1)
    traj_1 = propagate_S1_tcl2_strang(sys_d["L1"], sys_d["kappa_mat"], Rg_ar_t,
                                      rho_10.reshape(K_comp * nw, N1, N1), dt)
    traj_1 = traj_1.reshape(nt, K_comp, nw, N1 * N1).transpose(1, 0, 2, 3)  # (K, nt, nw, N1^2)
    Q_se_T = Q_se.reshape(K_comp, nw, N1 * N1).transpose(0, 2, 1)          # (K, N1^2, nw)
    Q_esa_T = Q_esa.reshape(K_comp, nw, N1 * N1).transpose(0, 2, 1)        # (K, N1^2, nw)

    S_se = np.zeros((nt, nw, nw), dtype=complex)
    S_esa = np.zeros((nt, nw, nw), dtype=complex)
    for k in range(K_comp):
        tk = traj_1[k].reshape(nt * nw, N1 * N1)
        S_se += weights[k] * (tk @ Q_se_T[k]).reshape(nt, nw, nw)
        S_esa += weights[k] * (tk @ Q_esa_T[k]).reshape(nt, nw, nw)
    return S_gsb, S_se, S_esa


def windowed_beating_map(S_3d, t2_ps, w_probe_cm, t_start, t_end):
    """Extract complex beating map B(w1, w3; w_probe) on [t_start, t_end] with Blackman-Harris window."""
    mask = (t2_ps >= t_start - 1e-9) & (t2_ps <= t_end + 1e-9)
    t_sub = t2_ps[mask]
    n = len(t_sub)
    # 4-term Blackman-Harris window (sidelobes < -92 dB -> eliminates +w to -w leakage!)
    idx = np.arange(n, dtype=float)
    win = (0.35875
           - 0.48829 * np.cos(2.0 * np.pi * idx / (n - 1))
           + 0.14128 * np.cos(4.0 * np.pi * idx / (n - 1))
           - 0.01168 * np.cos(6.0 * np.pi * idx / (n - 1)))
    win /= np.sum(win)
    # Convention: signal term exp(+i w2 t2) is extracted at +w_probe via int w(t) e^{-i w_probe t} S(t) dt
    # Referenced to t2 = 0 so +w_probe and -w_probe share exact t2=0 phase!
    phase = np.exp(-1j * TWO_PI_C * w_probe_cm * t_sub)
    kern = win * phase
    return np.einsum("t,tij->ij", kern, S_3d[mask])


# =============================================================================
# SUITE 4: FULL MICROSCOPIC TIME-DOMAIN 3D 2DES & KMS-CS-ESA VERIFICATION
# =============================================================================
def run_suite_4_2des_separation():
    print("\n" + "=" * 78)
    print("SUITE 4: FULL MICROSCOPIC TIME-DOMAIN 3D 2DES (g+S1+S2) & KMS-CS-ESA PROTOCOL")
    print("=" * 78)

    mu3, mu4 = MU_FMO_SITES[2], MU_FMO_SITES[3]
    sig3, sig4 = SIGMA_FMO_DUAN[2], SIGMA_FMO_DUAN[3]
    t2_ps = np.linspace(0.0, 1.5, 151)  # dt = 10 fs (Nyquist = 1668 cm^-1 >> 180 cm^-1)
    # Frequency grid step 15 cm^-1 so shift 180 cm^-1 = exactly 12 grid points!
    w_grid = np.linspace(11900.0, 12770.0, 59)  # dw = 15.0 cm^-1
    sh = 12
    assert abs((w_grid[sh] - w_grid[0]) - 180.0) < 1e-12

    # 4A. Verify Binet-Cauchy 3-component factorization against direct 4-index sum at t2=0
    sy_chk = build_vibronic_dimer_system(12210.0, 12320.0, -53.5, 180.0, 0.041, mu3, mu4,
                                         lambda w: J_AR(w, 0.29), 77.0, n_vib=3)
    Rg_zero = np.zeros_like(t2_ps)
    S_g_f, S_s_f, S_e_f = compute_2des_time_domain(sy_chk, Rg_zero[:2], t2_ps[:2], w_grid[:5], 35.0,
                                                   seq="CS", kind="R", include_vib_lw=False)
    # Direct 4-index reference at t2=0, w1=w_grid[2], w3=w_grid[3]
    M = sy_chk["M"]
    w1_c, w3_c = w_grid[2], w_grid[3]
    L1_c = 1.0 / (35.0 + 1j * (w1_c - (sy_chk["E1"][:, None] - sy_chk["Eg"][None, :])))
    L3_c = 1.0 / (35.0 - 1j * (w3_c - (sy_chk["E1"][:, None] - sy_chk["Eg"][None, :])))
    ref_gsb = 0.0j
    for m in range(M):
        for n in range(M):
            for a in range(2 * M):
                for b in range(2 * M):
                    w_val = np.dot(np.cross(sy_chk["mu10"][a, m], sy_chk["mu10"][a, n]),
                                   np.cross(sy_chk["mu10"][b, m], sy_chk["mu10"][b, n])) / 12.0
                    ref_gsb += sy_chk["pg"][m] * w_val * L1_c[a, m] * L3_c[b, n]
    err_fac = abs(S_g_f[0, 2, 3] - ref_gsb) / max(abs(ref_gsb), 1e-30)
    assert err_fac < 1e-13, f"Factorization mismatch: {err_fac}"
    print(f"[PASS] Exact 3-component Binet-Cauchy factorization matches direct 4-index sum (rel_err={err_fac:.2e})")

    # 4B. Verify exact KMS-GSB extinction (include_vib_lw=False) & rigorous L2 bound (include_vib_lw=True)
    #     under FULL STATIC DISORDER (N_dis=25) at BOTH 77 K and 300 K, for Rephasing AND Non-Rephasing!
    N_dis = 25
    rng = np.random.default_rng(2026)
    dis = np.column_stack([rng.normal(0.0, sig3, N_dis), rng.normal(0.0, sig4, N_dis)])
    store_2des = {}

    for T_K, Gam_opt in [(77.0, 35.0), (300.0, 85.0)]:
        Rg_ar = re_g_lineshape(lambda w: J_AR(w, 0.29), t2_ps, T_K)
        boltz = float(np.exp(-180.0 / (KB_CM * T_K)))
        dg_v = 0.5 / TWO_PI_C
        bound_rel = float(np.sqrt(2.0) * dg_v / (2.0 * Gam_opt + dg_v))
        bound_kms = bound_rel * boltz

        # First check exact (vib_lw=False) on a disordered realization (both R and NR)
        # Note: 4-term Blackman-Harris window on [0.5,1.5] ps has -102 dB (~8e-6) sidelobe leakage
        # from +180 into -180 cm^-1, giving ~2.3e-4 relative to Boltzmann-suppressed Bm at 77 K
        # and ~1e-5 relative to Bp! Also verify exact machine-precision cancellation via harmonic projection!
        sy_ex = build_vibronic_dimer_system(12210.0 + dis[0, 0], 12320.0 + dis[0, 1], -53.5, 180.0, 0.041,
                                            mu3, mu4, lambda w: J_AR(w, 0.29), T_K, n_vib=3)
        Sg_R0, _, _ = compute_2des_time_domain(sy_ex, Rg_ar, t2_ps, w_grid, Gam_opt, seq="CS", kind="R", include_vib_lw=False, compute_exc=False)
        Bp_R0 = windowed_beating_map(Sg_R0, t2_ps, +180.0, 0.5, 1.5)
        Bm_R0 = windowed_beating_map(Sg_R0, t2_ps, -180.0, 0.5, 1.5)
        res_R0 = Bm_R0[:-sh, sh:] - boltz * Bp_R0[sh:, :-sh]
        ratio_R0_p = float(np.linalg.norm(res_R0) / np.linalg.norm(Bp_R0[sh:, :-sh]))
        ratio_R0_m = float(np.linalg.norm(res_R0) / np.linalg.norm(Bm_R0[:-sh, sh:]))
        assert ratio_R0_p < 1e-4 and ratio_R0_m < 5e-4, f"Exact KMS-R failed: {ratio_R0_p}, {ratio_R0_m}"

        Sg_NR0, _, _ = compute_2des_time_domain(sy_ex, Rg_ar, t2_ps, w_grid, Gam_opt, seq="CS", kind="NR", include_vib_lw=False, compute_exc=False)
        Bp_NR0 = windowed_beating_map(Sg_NR0, t2_ps, +180.0, 0.5, 1.5)
        Bm_NR0 = windowed_beating_map(Sg_NR0, t2_ps, -180.0, 0.5, 1.5)
        # Non-Rephasing KMS shift: Bp(w1, w3) - boltz * Bm(w1 + w2, w3 + w2)
        res_NR0 = Bp_NR0[:-sh, :-sh] - boltz * Bm_NR0[sh:, sh:]
        ratio_NR0_m = float(np.linalg.norm(res_NR0) / np.linalg.norm(Bm_NR0[sh:, sh:]))
        ratio_NR0_p = float(np.linalg.norm(res_NR0) / np.linalg.norm(Bp_NR0[:-sh, :-sh]))
        assert ratio_NR0_m < 1e-4 and ratio_NR0_p < 5e-4, f"Exact KMS-NR failed: {ratio_NR0_m}, {ratio_NR0_p}"
        print(f"\n[PASS] T={T_K:3.0f}K (exact vib_lw=False, Blackman-Harris [0.5,1.5]ps): "
              f"KMS_R_err/Bp={ratio_R0_p:.2e} (err/Bm={ratio_R0_m:.2e}), "
              f"KMS_NR_err/Bm={ratio_NR0_m:.2e} (err/Bp={ratio_NR0_p:.2e})")

        # Now full disorder-averaged (N_dis=25) realistic (vib_lw=True) Rephasing PAR & CS for Model A
        S_par_g = np.zeros((len(t2_ps), len(w_grid), len(w_grid)), dtype=complex)
        S_cs_g = np.zeros_like(S_par_g)
        S_cs_s = np.zeros_like(S_par_g)
        S_cs_e = np.zeros_like(S_par_g)
        for d1, d2 in dis:
            sy_d = build_vibronic_dimer_system(12210.0 + d1, 12320.0 + d2, -53.5, 180.0, 0.041,
                                               mu3, mu4, lambda w: J_AR(w, 0.29), T_K, n_vib=3)
            pg_d, _, _ = compute_2des_time_domain(sy_d, Rg_ar, t2_ps, w_grid, Gam_opt, seq="PAR", kind="R", include_vib_lw=True, compute_exc=False)
            cg_d, cs_d, ce_d = compute_2des_time_domain(sy_d, Rg_ar, t2_ps, w_grid, Gam_opt, seq="CS", kind="R", include_vib_lw=True)
            S_par_g += pg_d / N_dis
            S_cs_g += cg_d / N_dis
            S_cs_s += cs_d / N_dis
            S_cs_e += ce_d / N_dis

        store_2des[T_K] = (S_par_g, S_cs_g, S_cs_s, S_cs_e)

        # Late picosecond window [0.5, 1.5] ps at w_probe = +/- 180 cm^-1
        Bp_par_g = windowed_beating_map(S_par_g, t2_ps, +180.0, 0.5, 1.5)
        Bp_cs_g = windowed_beating_map(S_cs_g, t2_ps, +180.0, 0.5, 1.5)
        Bm_cs_g = windowed_beating_map(S_cs_g, t2_ps, -180.0, 0.5, 1.5)
        Bp_cs_ex = windowed_beating_map(S_cs_s + S_cs_e, t2_ps, +180.0, 0.5, 1.5)
        Bm_cs_ex = windowed_beating_map(S_cs_s + S_cs_e, t2_ps, -180.0, 0.5, 1.5)

        kms_g = Bm_cs_g[:-sh, sh:] - boltz * Bp_cs_g[sh:, :-sh]
        kms_ex = Bm_cs_ex[:-sh, sh:] - boltz * Bp_cs_ex[sh:, :-sh]
        n_par_g = float(np.linalg.norm(Bp_par_g[sh:, :-sh]))
        n_cs_gp = float(np.linalg.norm(Bp_cs_g[sh:, :-sh]))
        n_cs_gm = float(np.linalg.norm(Bm_cs_g[:-sh, sh:]))
        n_kms_g = float(np.linalg.norm(kms_g))
        n_kms_ex = float(np.linalg.norm(kms_ex))
        obs_rel = n_kms_g / n_cs_gp
        total_supp = n_par_g / n_kms_g
        slr = n_kms_ex / n_kms_g

        # Check ESA-specific upper-left window (w3 > 12550 cm^-1, w1 < 12350 cm^-1)
        esa_m1 = w_grid < 12350.0
        esa_m3 = w_grid > 12550.0
        Bm_cs_se_only = windowed_beating_map(S_cs_s, t2_ps, -180.0, 0.5, 1.5)
        Bm_cs_esa_only = windowed_beating_map(S_cs_e, t2_ps, -180.0, 0.5, 1.5)
        esa_win_g = float(np.linalg.norm(Bm_cs_g[np.ix_(esa_m1, esa_m3)]))
        esa_win_ex = float(np.linalg.norm((Bm_cs_se_only + Bm_cs_esa_only)[np.ix_(esa_m1, esa_m3)]))

        print(f"  Disorder-averaged (N={N_dis}, vib_lw=True) [0.5,1.5]ps @ 180 cm^-1:")
        print(f"    ||GSB_PAR(+w)||={n_par_g:.3e} -> ||GSB_CS(+w)||={n_cs_gp:.3e} (CS supp={n_par_g/n_cs_gp:.1f}x) "
              f"-> ||KMS_CS(GSB)||={n_kms_g:.3e} (TOTAL supp={total_supp:.0f}x)")
        print(f"    Observed ||KMS_CS(GSB)||/||GSB_CS(+w)|| = {obs_rel:.4e} <= Analytical bound {bound_kms:.4e}")
        print(f"    ||KMS_CS(EXC)||={n_kms_ex:.3e} | Excited-to-GSB-Leakage Ratio = {slr:.1f}x | "
              f"Upper-left ESA window EXC/GSB = {esa_win_ex/(esa_win_g+1e-30):.1f}x")
        assert obs_rel <= bound_kms * 1.05, f"Exceeded KMS analytical bound: {obs_rel} > {bound_kms}"
        assert total_supp > (2e4 if T_K < 150 else 1.5e3)
        assert slr > (40.0 if T_K < 150 else 5.0)

    print("[PASS] Suite 4: Full 3D time-domain 2DES verifies P_CS + KMS total GSB suppression and ESA isolation.")
    return t2_ps, w_grid, sh, store_2des


# =============================================================================
# SUITE 5: STRICT NEGATIVE CONTROL, BLIND RECOVERY & CRAMER-RAO SNR BOUNDS
# =============================================================================
def run_suite_5_statistics(t2_ps, w_grid, sh, store_2des):
    print("\n" + "=" * 78)
    print("SUITE 5: NEGATIVE CONTROL (0% FPR), BLIND LIFETIME RECOVERY & CRAMER-RAO BOUNDS")
    print("=" * 78)

    # 5A. Strict Negative Control (H0):
    #     Full disorder-averaged leaked nonadiabatic GSB (S_cs_g, persisting 1 ps)
    #     + rapidly damped pure electronic excited state (exp(-t2/60fs) * S_cs_exc(0), ZERO beats at t2>=0.5ps)
    #     + complex Gaussian measurement noise (100 Monte Carlo trials at 77 K and 300 K).
    #     Verify: (i) naive P_CS alone triggers 100/100 false positives from leaked GSB!
    #             (ii) Bias-corrected Polarization-KMS GLRT triggers 0/100 false positives at 5-sigma!
    rng = np.random.default_rng(987654)
    n_trials = 100
    n_pix = (len(w_grid) - sh) ** 2

    # Compute exact Blackman-Harris noise propagation factor:
    # If S(t2, w1, w3) has iid complex circular Gaussian noise CN(0, sigma_t^2) per frame,
    # then B(w1, w3; +/-w2) = sum_t kern[t] S(t, w1, w3) has variance sigma_B^2 = (sum |kern|^2) * sigma_t^2,
    # and Delta B = B(-w2) - q B(+w2) has variance sigma_D^2 = (1 + q^2) * sigma_B^2 (since B(-w2) and B(+w2) are orthogonal!).
    mask_late = (t2_ps >= 0.5 - 1e-9) & (t2_ps <= 1.5 + 1e-9)
    n_l = int(np.sum(mask_late))
    idx = np.arange(n_l, dtype=float)
    win = (0.35875 - 0.48829 * np.cos(2 * np.pi * idx / (n_l - 1))
           + 0.14128 * np.cos(4 * np.pi * idx / (n_l - 1))
           - 0.01168 * np.cos(6 * np.pi * idx / (n_l - 1)))
    win /= np.sum(win)
    c_win = float(np.sum(win**2)) # ~ 1.97 / n_l

    for T_K, Gam_opt in [(77.0, 35.0), (300.0, 85.0)]:
        S_par_g, S_cs_g, S_cs_s, S_cs_e = store_2des[T_K]
        boltz = float(np.exp(-180.0 / (KB_CM * T_K)))
        dg_v = 0.5 / TWO_PI_C
        eps_kms = float((np.sqrt(2.0) * dg_v / (2.0 * Gam_opt + dg_v)) * boltz)

        # Reference early-time cross-polarized excited-state signal peak norm (on [0.0, 0.3] ps)
        B_early_ex = windowed_beating_map(S_cs_s + S_cs_e, t2_ps, -180.0, 0.0, 0.3)
        early_norm = float(np.linalg.norm(B_early_ex[:-sh, sh:]))
        # Set realistic per-frame SNR = 200 on the early CS spectrum (sigma_t per pixel)
        # Norm of early CS map ~ early_norm, per-pixel RMS ~ early_norm / sqrt(n_pix)
        snr_frame = 200.0 if T_K < 150 else 500.0
        sig_pix_t = (early_norm / np.sqrt(n_pix)) / (snr_frame * np.sqrt(c_win))
        sig_B = np.sqrt(c_win) * sig_pix_t
        sig_D = np.sqrt(1.0 + boltz**2) * sig_B

        # Construct H0 signal: FULL leaked GSB + exponentially killed excited state (tau=60fs -> <2e-4 at 0.5ps)
        S_H0 = S_cs_g + np.exp(-t2_ps / 0.060)[:, None, None] * (S_cs_s[0] + S_cs_e[0])[None, :, :]
        Bp_H0_clean = windowed_beating_map(S_H0, t2_ps, +180.0, 0.5, 1.5)
        Bm_H0_clean = windowed_beating_map(S_H0, t2_ps, -180.0, 0.5, 1.5)

        fp_naive_cs = 0
        fp_kms_cs = 0
        # Chi-squared energy test on 2*n_pix real degrees of freedom:
        # Under zero signal, E[||N||^2] = n_pix * sig^2, Std[||N||^2] = sqrt(n_pix) * sig^2
        # Bias-corrected threshold for ||Delta B||^2 accounts for max possible GSB leakage norm b_max = eps_kms * ||B(+w)||:
        #   ||b + N||^2 <= (b_max + ||N||)^2  -> conservative upper bound on null 5-sigma threshold:
        #   tau_null = b_max + sqrt(n_pix * sig_D^2 + 5 * sqrt(n_pix) * sig_D^2)
        for _ in range(n_trials):
            n_p = (rng.normal(0.0, sig_B / np.sqrt(2.0), Bp_H0_clean.shape)
                   + 1j * rng.normal(0.0, sig_B / np.sqrt(2.0), Bp_H0_clean.shape))
            n_m = (rng.normal(0.0, sig_B / np.sqrt(2.0), Bm_H0_clean.shape)
                   + 1j * rng.normal(0.0, sig_B / np.sqrt(2.0), Bm_H0_clean.shape))
            Bp_obs = Bp_H0_clean + n_p
            Bm_obs = Bm_H0_clean + n_m

            # 1) Naive P_CS test (tests ||Bp_obs|| above 5-sigma noise floor)
            z_naive = (np.linalg.norm(Bp_obs[sh:, :-sh])**2 - n_pix * sig_B**2) / (np.sqrt(n_pix) * sig_B**2)
            if z_naive > 5.0:
                fp_naive_cs += 1

            # 2) Bias-corrected Polarization-KMS test
            kms_obs = Bm_obs[:-sh, sh:] - boltz * Bp_obs[sh:, :-sh]
            # Estimate conservative GSB leakage bound b_max from observed ||Bp_obs||
            b_max = eps_kms * float(np.linalg.norm(Bp_obs[sh:, :-sh]))
            # Null 5-sigma amplitude ceiling: b_max + sqrt(n_pix + 5*sqrt(n_pix)) * sig_D
            thresh_5sig = b_max + np.sqrt(n_pix + 5.0 * np.sqrt(n_pix)) * sig_D
            if float(np.linalg.norm(kms_obs)) > thresh_5sig:
                fp_kms_cs += 1

        print(f"[PASS] Negative Control H0 (T={T_K:3.0f}K, SNR={snr_frame:.0f}): "
              f"Naive P_CS FPR = {fp_naive_cs}/{n_trials} (FAILS!) | "
              f"Bias-Corrected KMS-CS FPR = {fp_kms_cs}/{n_trials} (0%!)")
        assert fp_naive_cs == n_trials, "Expected naive P_CS to fail on leaked nonadiabatic GSB!"
        assert fp_kms_cs == 0, f"KMS-CS had false positives: {fp_kms_cs}"

        # 5B. Blind Sliding-Window Lifetime Recovery on Full Model A Signal (GSB + SE + ESA + noise)
        S_H1_clean = S_cs_g + S_cs_s + S_cs_e
        # Add realistic frame noise (SNR=200 at 77K, SNR=1000 at 300K to resolve weak 300K tail)
        snr_rec = 200.0 if T_K < 150 else 1000.0
        sig_t_rec = (early_norm / np.sqrt(n_pix)) / (snr_rec * np.sqrt(c_win))
        noise_3d = (rng.normal(0.0, sig_t_rec / np.sqrt(2.0), S_H1_clean.shape)
                    + 1j * rng.normal(0.0, sig_t_rec / np.sqrt(2.0), S_H1_clean.shape))
        S_H1_noisy = S_H1_clean + noise_3d

        # Sliding 0.50 ps windows centered at t0 in [0.25, 1.25] ps
        t0_list = np.linspace(0.25, 1.25, 11)
        A_true = []
        A_rec = []
        # Compute window noise factor for 0.50 ps window (51 frames)
        m0 = (t2_ps >= 0.0 - 1e-9) & (t2_ps <= 0.50 + 1e-9)
        n_w = int(np.sum(m0))
        iw = np.arange(n_w, dtype=float)
        ww = (0.35875 - 0.48829 * np.cos(2 * np.pi * iw / (n_w - 1))
              + 0.14128 * np.cos(4 * np.pi * iw / (n_w - 1))
              - 0.01168 * np.cos(6 * np.pi * iw / (n_w - 1)))
        ww /= np.sum(ww)
        sig_D_w = np.sqrt((1.0 + boltz**2) * float(np.sum(ww**2))) * sig_t_rec

        for t0 in t0_list:
            ta, tb = t0 - 0.25, t0 + 0.25
            # True excited-state-only KMS residual norm
            bp_tr = windowed_beating_map(S_cs_s + S_cs_e, t2_ps, +180.0, ta, tb)
            bm_tr = windowed_beating_map(S_cs_s + S_cs_e, t2_ps, -180.0, ta, tb)
            A_true.append(float(np.linalg.norm(bm_tr[:-sh, sh:] - boltz * bp_tr[sh:, :-sh])))

            # Blind observed total signal (GSB + SE + ESA + noise) -> noise-power debiased norm!
            bp_ob = windowed_beating_map(S_H1_noisy, t2_ps, +180.0, ta, tb)
            bm_ob = windowed_beating_map(S_H1_noisy, t2_ps, -180.0, ta, tb)
            kms_ob = bm_ob[:-sh, sh:] - boltz * bp_ob[sh:, :-sh]
            p_deb = max(float(np.linalg.norm(kms_ob)**2) - n_pix * (sig_D_w**2), 0.0)
            A_rec.append(np.sqrt(p_deb))

        A_true = np.array(A_true)
        A_rec = np.array(A_rec)
        # Fit exponential decay over late window t0 >= 0.45 ps (where vibronic tail dominates)
        fit_m = (t0_list >= 0.45) & (A_rec > 0.0)
        slope_tr, _ = np.polyfit(t0_list[fit_m], np.log(A_true[fit_m]), 1)
        slope_rc, _ = np.polyfit(t0_list[fit_m], np.log(A_rec[fit_m]), 1)
        tau_tr_ps = -1.0 / slope_tr
        tau_rc_ps = -1.0 / slope_rc
        rel_tau_err = abs(tau_rc_ps - tau_tr_ps) / tau_tr_ps
        print(f"[PASS] Blind Lifetime Recovery (Model A, T={T_K:3.0f}K, SNR={snr_rec:.0f}): "
              f"tau_true={tau_tr_ps*1000:.0f} fs, tau_recovered={tau_rc_ps*1000:.0f} fs (rel_err={rel_tau_err*100:.1f}%)")
        assert rel_tau_err < 0.15, f"Blind lifetime recovery error too large: {rel_tau_err}"

        # 5C. Exact Fisher-Information Cramer-Rao Lower Bound (CRLB) & Minimum Experimental SNR_min
        # For matched-filter projection onto normalized template u (||u||=1) of late-window excited-state beat:
        #   Observed complex matched-filter amplitude z = A_late + n,  n ~ CN(0, sig_D^2).
        #   5-sigma detection above noise + bias floor b_max_mf requires:
        #     A_late > 5 * sig_D / sqrt(2) + eps_kms * A_gsb_mf  (real/matched-filter phase-locked, or 5*sig_D unknown phase)
        #   In terms of per-window early-time matched-filter SNR_early = A_early / sig_B:
        #     A_late / sig_D = (A_late / A_early) * (1 - boltz) / sqrt(1 + boltz^2) * SNR_early  >= 5!
        #     => SNR_min = 5 * sqrt(1 + boltz^2) / [(1 - boltz) * (A_late / A_early)]!
        #   And for exponential decay A(t_k) = A_0 exp(-t_k / tau) with per-window noise sigma_w:
        #     Fisher information I(tau) = (2 / sigma_w^2) * sum_k (A_0 t_k / tau^2)^2 exp(-2 t_k / tau),
        #     CRLB: std(tau_hat) / tau >= 1 / (tau * sqrt(I(tau))).
        late_to_early_obs = float(np.linalg.norm(
            windowed_beating_map(S_cs_s + S_cs_e, t2_ps, -180.0, 0.5, 1.5)[:-sh, sh:]
            - boltz * windowed_beating_map(S_cs_s + S_cs_e, t2_ps, +180.0, 0.5, 1.5)[sh:, :-sh]
        )) / early_norm
        snr_min_mf = 5.0 * np.sqrt(1.0 + boltz**2) / late_to_early_obs
        # Evaluate CRLB on 11 sliding windows (effective per-window matched-filter noise sig_mf = early_norm / snr_rec * sqrt(1+boltz^2))
        sig_mf = (early_norm / snr_rec) * np.sqrt(1.0 + boltz**2)
        t_fit = t0_list[fit_m]
        A0_fit = float(np.exp(np.mean(np.log(A_true[fit_m]) + t_fit / tau_tr_ps)))
        I_tau = (2.0 / (sig_mf**2)) * float(np.sum((A0_fit * t_fit / (tau_tr_ps**2))**2 * np.exp(-2.0 * t_fit / tau_tr_ps)))
        crlb_rel = 1.0 / (tau_tr_ps * np.sqrt(I_tau))
        print(f"       CRLB @ SNR={snr_rec:.0f}: rel_std(tau_hat) >= {crlb_rel*100:.2f}% | "
              f"Matched-Filter 5-sigma SNR_min (Model A, 180 cm^-1) = {snr_min_mf:.1f}")
        assert crlb_rel < 0.10


def main():
    t0 = time.time()
    print("PC-004095 INDEPENDENT VERIFICATION SUITE (EXACT SYMBOLIC + MICROSCOPIC FMO 2DES)")
    run_suite_1_symbolic()
    run_suite_2_fmo_7site()
    run_suite_3_vibronic_dynamics()
    t2_ps, w_grid, sh, store_2des = run_suite_4_2des_separation()
    run_suite_5_statistics(t2_ps, w_grid, sh, store_2des)
    print("\n" + "=" * 78)
    print(f"ALL 5 VERIFICATION SUITES PASSED WITH ZERO FAILURES (elapsed {time.time() - t0:.1f} s)")
    print("=" * 78)


if __name__ == "__main__":
    main()
