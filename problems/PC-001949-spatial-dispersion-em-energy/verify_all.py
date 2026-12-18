#!/usr/bin/env python3
"""
Independent symbolic and numerical verification suite for PC-001949:
Macroscopic electromagnetic energy density and flux in bounded metamaterials
and metasurfaces with strong spatial dispersion.

Verifies:
  1. Symbolic real-space extended-state conservation, two-spectral-point complex-k
     congruence, breakdown/negativity of naive AG on evanescent modes, and nodal
     no-go counterexample for purely field-only local energy functionals.
  2. Symbolic gauge covariance & exact recovery of the weakly spatially dispersive
     Brillouin / bianisotropic (artificial magnetism, chirality, omega) limit.
  3. Bounded hydrodynamic nonlocal metal slab (oblique TM 4-wave superpositions
     above, below, and across plasma edge; Fuchs-Kliewer, Pekar, and reactive
     capacitive boundary terminations; Foster/Wigner-Smith identity & two-mode
     complex-k bilinear identities).
  4. Bounded uniaxial capacitively loaded wire-medium slab (oblique TM 4-wave
     superpositions, open and patch-capacitive terminations, group velocity,
     instantaneous conservation, and Foster/Wigner-Smith identity).
  5. Bounded nonlocal exciton-polariton slab with beta_T != beta_L (6-wave
     superposition) and Robin ABC storing positive interface energy u_Gamma.
  6. Microscopic-to-macroscopic equivalence on a full-wave 2N-layer periodic
     stratified metamaterial slab (exact microscopic Maxwell transfer matrix,
     exact Wigner-Smith/Foster identity, and termination-dependent boundary-layer
     interface energy).
  7. Microscopic-to-macroscopic equivalence on a finite N-cell discrete coupled-
     resonator nonlocal metamaterial slab with reactive end terminations
     (exact discrete conservation + O(a/L) cancellation by u_Gamma + O((ka)^2)
     convergence).
  8. Strongly spatially dispersive 2D metasurface (symbolic/numerical surface
     Schur-complement AG formulas including normal polarizabilities, oblique &
     evanescent scattering, guided surface-polariton group-velocity theorem,
     finite-width bounded strip with reactive edges, and discrete N-meta-atom
     microscopic convergence).
  9. Time-domain transient multi-branch wavepacket scattering on a bounded
     nonlocal slab (symplectic/RK4 conservation with reactive interfaces) and
     weak-spatial-dispersion quasi-monochromatic Brillouin envelope limit.
"""

import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")

import math
import time
import numpy as np
import scipy.linalg as la
import scipy.optimize as opt
import sympy as sp

TOL = 1e-10
STRICT_TOL = 1e-12


def banner(title: str) -> None:
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


# =============================================================================
# TEST 1: Symbolic extended-state balance, two-spectral-point complex-k
#         congruence, evanescent naive-AG failure, and nodal No-Go theorem
# =============================================================================
def test_1_symbolic_congruence_and_nogo() -> None:
    banner("TEST 1: Symbolic Congruence, Complex-k Breakdown, & No-Go Counterexamples")

    eps0, mu0, wp, beta = sp.symbols("eps0 mu0 wp beta", positive=True, real=True)
    w1, w2 = sp.symbols("w1 w2", complex=True)
    k1, k2 = sp.symbols("k1 k2", complex=True)
    w, kappa = sp.symbols("w kappa", positive=True, real=True)

    # 1D longitudinal hydrodynamic state-space block: Psi = (E_z, J_z, rho)^T
    # (H = 0 for pure longitudinal modes along z)
    # Equation: (-i*w*M + i*k*L_z + L_0) Psi = F_ext  =>  P(w,k) Psi = -i F_ext
    # P(w,k) = k*L_z - i*L_0 - w*M
    M = sp.diag(eps0, 1 / (eps0 * wp**2), beta**2 / (eps0 * wp**2))
    L_z = sp.Matrix([
        [0, 0, 0],
        [0, 0, beta**2 / (eps0 * wp**2)],
        [0, beta**2 / (eps0 * wp**2), 0],
    ])
    L_0 = sp.Matrix([
        [0, 1, 0],
        [-1, 0, 0],
        [0, 0, 0],
    ])

    assert M.T == M and L_z.T == L_z and L_0.T == -L_0, "Symmetry check failed"

    def P_mat(ww, kk):
        return kk * L_z - sp.I * L_0 - ww * M

    def T_mat(ww, kk):
        P = P_mat(ww, kk)
        Paa = P[1:, 1:]
        Pae = P[1:, :1]
        return sp.Matrix.vstack(sp.eye(1), -Paa.inv() * Pae)

    def S_schur(ww, kk):
        P = P_mat(ww, kk)
        return sp.simplify(P[:1, :1] - P[:1, 1:] * P[1:, 1:].inv() * P[1:, :1])

    # 1a. Verify Schur complement yields -w * eps_L(w, k)
    S1 = S_schur(w1, k1)[0, 0]
    eps_L_expr = eps0 * (1 - wp**2 / (w1**2 - beta**2 * k1**2))
    diff_schur = sp.simplify(S1 + w1 * eps_L_expr)
    assert diff_schur == 0, f"Schur complement mismatch: {diff_schur}"
    print("[PASS] 1a. Hydrodynamic Schur complement S(w,k) = -w * eps_L(w,k) (exact 0)")

    # 1b. Verify Two-Spectral-Point Complex-k Congruence (Theorem 4.1)
    # S(w1, k1) - S(w2*, k2*) = T(w2, k2)^dagger [(k1 - k2*) L_z - (w1 - w2*) M] T(w1, k1)
    T1 = T_mat(w1, k1)
    T2_dag = T_mat(w2, k2).H  # Hermitian conjugate (uses conjugate(w2), conjugate(k2))
    lhs = sp.simplify(S_schur(w1, k1) - S_schur(sp.conjugate(w2), sp.conjugate(k2)))
    rhs = sp.simplify(T2_dag * ((k1 - sp.conjugate(k2)) * L_z - (w1 - sp.conjugate(w2)) * M) * T1)
    diff_2pt = sp.simplify(lhs[0, 0] - rhs[0, 0])
    assert diff_2pt == 0, f"Two-point congruence failed: {diff_2pt}"
    print("[PASS] 1b. Two-spectral-point complex-k congruence holds identically (exact 0)")

    # 1c. Verify Evanescent-Mode Breakdown Formula: k1 = k2 = i*kappa, w1 = w2 = w > 0
    k_ev = sp.I * kappa
    T_ev = T_mat(w, k_ev)
    M_true = sp.simplify((T_ev.H * M * T_ev)[0, 0])  # 4 * <W_true> / |E_z|^2
    dS_dw = sp.simplify(-sp.diff(S_schur(w, k_ev)[0, 0], w))  # d(w*eps_L(w, i*kappa))/dw
    extra_term = sp.simplify((2 * sp.I * kappa) * (T_ev.H * L_z * sp.diff(T_ev, w))[0, 0])
    diff_ev = sp.simplify(M_true - (dS_dw + extra_term))
    assert diff_ev == 0, f"Evanescent breakdown identity failed: {diff_ev}"
    print("[PASS] 1c. Exact evanescent identity: Psi^H M Psi = d(w eps_L)/dw |E|^2 + 2i*kappa Psi^H L_z d_w T E (exact 0)")

    # 1d. Explicit counterexamples:
    #   (i) On-shell evanescent longitudinal mode below wp: beta^2 * kappa^2 = wp^2 - w^2
    subs_onshell = {kappa: sp.sqrt(wp**2 - w**2) / beta}
    true_onshell = sp.simplify(M_true.subs(subs_onshell))
    ag_onshell = sp.simplify(dS_dw.subs(subs_onshell))
    assert sp.simplify(true_onshell - 2 * eps0) == 0
    assert sp.simplify(ag_onshell - 2 * eps0 * w**2 / wp**2) == 0
    print(f"[PASS] 1d(i). On-shell evanescent mode (w < wp): true=2*eps0, naive AG={ag_onshell} (missing compressional energy)")

    #   (ii) Off-shell evanescent mode where naive AG turns STRICTLY NEGATIVE!
    ag_num = float((dS_dw / eps0).subs({w: sp.Rational(1, 10) * wp, kappa: sp.Rational(1, 2) * wp / beta}))
    true_num = float((M_true / eps0).subs({w: sp.Rational(1, 10) * wp, kappa: sp.Rational(1, 2) * wp / beta}))
    assert ag_num < -2.5 and true_num > 4.0
    print(f"[PASS] 1d(ii). Off-shell evanescent mode (w=0.1*wp, beta*kappa=0.5*wp): naive AG/eps0 = {ag_num:.4f} < 0, true/eps0 = {true_num:.4f} > 0")

    #   (iii) Nodal-plane No-Go counterexample for field-only local functionals:
    #         Superposition of +kL and -kL longitudinal modes at w > wp:
    #         E_z(z,t) = E0 sin(kL z) cos(w t), H = 0
    #         At z = 0: E_z(0,t) = 0 and all d_t^n E_z(0,t) = 0 for all t,
    #         while J_z(0,t) = 0, rho(0,t) = -(eps0 * kL * E0) cos(w t) != 0!
    z, t, E0, kL = sp.symbols("z t E0 kL", real=True, positive=True)
    # Exact solution of longitudinal hydrodynamic system with w^2 = wp^2 + beta^2 kL^2:
    # eps_0 d_t E_z + J_z = 0, d_t J_z = eps_0 wp^2 E_z - beta^2 d_z rho, d_t rho = -d_z J_z
    w_disp = sp.sqrt(wp**2 + beta**2 * kL**2)
    Ez_sw = E0 * sp.sin(kL * z) * sp.cos(w_disp * t)
    Jz_sw = -eps0 * sp.diff(Ez_sw, t)  # = eps0 w_disp E0 sin(kL z) sin(w_disp t)
    rho_sw = eps0 * kL * E0 * sp.cos(kL * z) * sp.cos(w_disp * t)
    # Verify exact PDE satisfaction
    res_amp = sp.simplify(eps0 * sp.diff(Ez_sw, t) + Jz_sw)
    res_mom = sp.simplify(sp.diff(Jz_sw, t) - (eps0 * wp**2 * Ez_sw - beta**2 * sp.diff(rho_sw, z)))
    res_cnt = sp.simplify(sp.diff(rho_sw, t) + sp.diff(Jz_sw, z))
    assert res_amp == 0 and res_mom == 0 and res_cnt == 0
    # Evaluate on nodal plane z = 0
    Ez_node = Ez_sw.subs(z, 0)
    u_node = sp.simplify((eps0 * Ez_sw**2 / 2 + Jz_sw**2 / (2 * eps0 * wp**2) + beta**2 * rho_sw**2 / (2 * eps0 * wp**2)).subs(z, 0))
    assert Ez_node == 0 and sp.simplify(u_node - (eps0 * beta**2 * kL**2 * E0**2 / (2 * wp**2)) * sp.cos(w_disp * t)**2) == 0
    # Also verify exact pointwise conservation everywhere
    u_sw = eps0 * Ez_sw**2 / 2 + Jz_sw**2 / (2 * eps0 * wp**2) + beta**2 * rho_sw**2 / (2 * eps0 * wp**2)
    S_sw = (beta**2 / (eps0 * wp**2)) * rho_sw * Jz_sw
    bal_sw = sp.simplify(sp.diff(u_sw, t) + sp.diff(S_sw, z))
    assert bal_sw == 0
    print(f"[PASS] 1d(iii). Nodal-plane No-Go: E(0,t)=H(0,t)=0 for all t, yet u_true(0,t) = {u_node} > 0, and d_t u + d_z S = 0")


# =============================================================================
# TEST 2: Symbolic Gauge Covariance & Weak-SD Brillouin / Bianisotropic Limit
# =============================================================================
def test_2_symbolic_gauge_and_brillouin_limit() -> None:
    banner("TEST 2: Symbolic Gauge Equivalence (LL <-> Bianisotropic Brillouin Limit)")

    w = sp.symbols("w", positive=True, real=True)
    kx, ky, kz = sp.symbols("kx ky kz", real=True)
    mu0 = sp.symbols("mu0", positive=True, real=True)

    # Smooth frequency-dependent real scalar/diagonal bianisotropic parameters:
    # Chiral + Omega + Artificial Magnetism in 3D!
    eps_f = sp.Function("eps", real=True)(w)
    mu_f = sp.Function("mu", real=True)(w)
    kappa_f = sp.Function("kappa", real=True)(w)  # chirality: xi = i*kappa I, zeta = -i*kappa I
    omega_f = sp.Function("Om", real=True)(w)     # Omega coupling: xi_om = i*Om * [z x], zeta_om = (xi_om)^dagger

    I3 = sp.eye(3)
    # Cross-product matrix K v = k x v
    K = sp.Matrix([
        [0, -kz, ky],
        [kz, 0, -kx],
        [-ky, kx, 0],
    ])
    # Omega antisymmetric matrix Zx v = z_hat x v
    Zx = sp.Matrix([
        [0, -1, 0],
        [1, 0, 0],
        [0, 0, 0],
    ])

    # Lossless Hermitian constitutive block M_bianiso(w):
    # D' = eps E + xi H',   B = zeta E + mu H',  with zeta = xi^dagger
    # For reciprocal chiral + omega: xi = i*kappa*I + i*Om*Zx? Wait: check Hermiticity!
    # In e^{-iwt} convention, lossless requires M_bianiso = [[mu, zeta], [xi, eps]] Hermitian => zeta = xi^H.
    # For reciprocal chiral: xi = i*kappa*I => xi^H = -i*kappa*I = zeta (standard Tellegen/chiral!).
    # For reciprocal omega: xi = i*Om*Zx => xi^H = (-i*Om)*(-Zx) = +i*Om*Zx = zeta!
    # Wait: (i*Om*Zx)^H = -i*Om*Zx^T = -i*Om*(-Zx) = +i*Om*Zx. Both are lossless!
    eps_mat = eps_f * I3
    mu_mat = mu_f * I3
    mu_inv = (1 / mu_f) * I3
    xi_mat = sp.I * kappa_f * I3 + sp.I * omega_f * Zx
    zeta_mat = xi_mat.H  # guarantees losslessness M_bianiso^H = M_bianiso

    # Landau-Lifshitz permittivity tensor eps_LL(w, k) obtained by eliminating M = B/mu0 - H':
    # eps_LL = (eps - xi mu^{-1} zeta) + (1/w)(xi mu^{-1} K - K mu^{-1} zeta) - (1/w^2) K (1/mu0 - mu^{-1}) K
    eps_LL = (
        (eps_mat - xi_mat * mu_inv * zeta_mat)
        + (1 / w) * (xi_mat * mu_inv * K - K * mu_inv * zeta_mat)
        - (1 / w**2) * K * ((1 / mu0) * I3 - mu_inv) * K
    )

    # Check Hermiticity of eps_LL(w, k)
    assert sp.simplify(eps_LL - eps_LL.H) == sp.zeros(3, 3)

    # Arbitrary complex electric field vector E (using real & imag parts so conjugate simplifies cleanly)
    Er = sp.Matrix(sp.symbols("Erx Ery Erz", real=True))
    Ei = sp.Matrix(sp.symbols("Eix Eiy Eiz", real=True))
    E = Er + sp.I * Ei
    B = (1 / w) * K * E
    H_prime = mu_inv * (B - zeta_mat * E)
    H_LL = B / mu0

    # 2a. Compare AG energy density in LL gauge vs Bianisotropic Brillouin energy density in (E, H') gauge
    # LL gauge: 4 <W_LL> = (1/mu0) B^H B + E^H [d(w eps_LL)/dw] E
    d_wepsLL_dw = sp.diff(w * eps_LL, w)
    W4_LL = (B.H * B)[0, 0] / mu0 + (E.H * d_wepsLL_dw * E)[0, 0]

    # Bianisotropic (E, H') gauge: 4 <W_bianiso> = Psi_e'^H [d(w M_bianiso)/dw] Psi_e'
    M_bianiso = sp.BlockMatrix([[mu_mat, zeta_mat], [xi_mat, eps_mat]]).as_explicit()
    Psi_ep = sp.Matrix.vstack(H_prime, E)
    W4_bianiso = (Psi_ep.H * sp.diff(w * M_bianiso, w) * Psi_ep)[0, 0]

    diff_W = sp.simplify(W4_LL - W4_bianiso)
    assert diff_W == 0, f"Gauge energy mismatch: {diff_W}"
    print("[PASS] 2a. Exact gauge equivalence of stored energy: W_AG(LL gauge) == W_Brillouin(bianisotropic H'-gauge) (exact 0)")

    # 2b. Compare AG flux in LL gauge vs Poynting vector Re(E x H'^*) in (E, H') gauge
    # 4 <S_AG>_j = 2 Re(E x H_LL^*)_j - w E^H (d eps_LL / d k_j) E
    # 4 <S_bianiso>_j = 2 Re(E x H'^*)_j
    k_vars = [kx, ky, kz]
    ExHLL = E.cross(H_LL.conjugate())
    ExHp = E.cross(H_prime.conjugate())
    for j, kj in enumerate(k_vars):
        S4_LL_j = (ExHLL[j] + sp.conjugate(ExHLL[j])) - w * (E.H * sp.diff(eps_LL, kj) * E)[0, 0]
        S4_bp_j = ExHp[j] + sp.conjugate(ExHp[j])
        diff_Sj = sp.simplify(S4_LL_j - S4_bp_j)
        assert diff_Sj == 0, f"Gauge flux mismatch in component {j}: {diff_Sj}"
    print("[PASS] 2b. Exact gauge equivalence of energy flux (x,y,z): S_AG(LL gauge) == Re(E x H'^*) (exact 0)")


# =============================================================================
# Helper: Exterior vacuum TM/TE Foster boundary functional & Wigner-Smith check
# =============================================================================
def diff4(fn, x, h=3e-4):
    """6th-order central finite difference: O(h^6) truncation + O(eps/h) roundoff (~1e-13)."""
    return (
        fn(x + 3 * h) - 9.0 * fn(x + 2 * h) + 45.0 * fn(x + h)
        - 45.0 * fn(x - h) + 9.0 * fn(x - 2 * h) - fn(x - 3 * h)
    ) / (60.0 * h)


def exterior_foster_slab_tm(E0, H0, dE0, dH0, EL, HL, dEL, dHL):
    """
    Exact exterior vacuum boundary-port Foster energy (Theorem 4.2) for TM wave
    (E_x, E_z, H_y) on a slab [0, L]:
      U_Foster = (1/4) Im[ (E_x^* d_w H_y + d_w E_x H_y^*) ]_{z=0^-}^{z=L^+}
    Note: (E^* x d_w H + d_w E x H^*) . z_hat = E_x^* d_w H_y + d_w E_x H_y^*
    """
    val_L = np.conj(EL) * dHL + dEL * np.conj(HL)
    val_0 = np.conj(E0) * dH0 + dE0 * np.conj(H0)
    return 0.25 * np.imag(val_L - val_0)


def wigner_smith_slab_tm(aL, aR, bL, bR, dbL, dbR, w, kx, eps0=1.0, mu0=1.0):
    """
    Exact Wigner-Smith + oblique-incidence impedance-dispersion formula (Theorem 5.1)
    for propagating exterior waves (k_z real > 0), with a_L, a_R constant in w.
    For TM: eta_z = k_z / (w * eps0), so (d_w eta_z)/eta_z = k_x^2 / (w * k_z^2).
    """
    kz = np.sqrt(w**2 * eps0 * mu0 - kx**2)
    dlog_eta = (kx**2) / (w * kz**2)
    ws = np.imag(np.conj(bL) * dbL + np.conj(bR) * dbR)
    oblique_corr = -dlog_eta * np.imag(np.conj(aL) * bL + np.conj(aR) * bR)
    return ws + oblique_corr


# =============================================================================
# TEST 3: Bounded Hydrodynamic Nonlocal Metal Slab (4-wave TM superposition)
# =============================================================================
def solve_hydro_slab_tm(w, kx, L, aL, aR, abc="FK", C_s=0.0,
                        eps0=1.0, mu0=1.0, wp=1.0, beta=0.35):
    """
    Exact analytical solver for oblique TM wave (E_x, E_z, H_y, J_x, J_z, rho)
    in a lossless hydrodynamic metal slab z in [0, L] embedded in vacuum.
    Convention: exp(i*(kx*x - w*t)).
    Inside slab:
      Transverse modes: k_zT = sqrt(w^2 - wp^2 - kx^2) (with Im >= 0, Re >= 0)
        eps_T = eps0 * (1 - wp^2 / w^2),  rho = 0,  J = i*w*(eps_T - eps0)*E = -(i*eps0*wp^2/w)*E?
        Wait: check sign! -i*w*J = eps0*wp^2*E => J = i*(eps0*wp^2/w)*E!
        Check Ampere: curl H = -i*w*eps0*E + J = -i*w*eps0*(1 - wp^2/w^2)*E = -i*w*eps_T*E. YES!
      Longitudinal modes: k_zL = sqrt((w^2 - wp^2)/beta^2 - kx^2) (with Im >= 0, Re >= 0)
        H_y = 0,  E = (kx, 0, +-k_zL),  D = 0 => J = i*w*eps0*E,  rho = (k . J)/w = i*eps0*(k . E).
    Boundary conditions at z=0 and z=L:
      1. Continuity of E_x
      2. Continuity of H_y
      3. ABC:
         - "FK": J_z = 0 (Fuchs-Kliewer)
         - "Pekar": rho = 0
         - "Cap": n_z * J_z = -i*w * C_s * (beta^2 / (eps0*wp^2)) * rho
           (outward normal n_z = -1 at z=0, +1 at z=L; reactive surface capacitance C_s > 0)
    Returns dictionary with amplitudes, field evaluators, energies, fluxes, S-matrix outputs.
    """
    c2 = 1.0 / (eps0 * mu0)
    kz0 = np.sqrt(complex(w**2 / c2 - kx**2))
    if kz0.imag < 0 or (abs(kz0.imag) < 1e-14 and kz0.real < 0):
        kz0 = -kz0
    eta0 = kz0 / (w * eps0)  # TM wave impedance E_x / H_y for +z wave

    kzT = np.sqrt(complex((w**2 - wp**2) / c2 - kx**2))
    if kzT.imag < 0 or (abs(kzT.imag) < 1e-14 and kzT.real < 0):
        kzT = -kzT

    kzL = np.sqrt(complex((w**2 - wp**2) / beta**2 - kx**2))
    if kzL.imag < 0 or (abs(kzL.imag) < 1e-14 and kzL.real < 0):
        kzL = -kzL

    epsT = eps0 * (1.0 - wp**2 / w**2)

    # Basis of 4 internal modes: [T+, T-, L+, L-]
    # Reference phase: + modes anchored at z=0 (e^{+i kz z}), - modes anchored at z=L (e^{-i kz (z-L)})
    # to avoid overflow when evanescent!
    def mode_vec(idx, z):
        if idx == 0:  # T+
            ph = np.exp(1j * kzT * z)
            Hy = ph
            # curl H = -i*w*epsT*E => (-d_z Hy, 0, i*kx*Hy) = -i*w*epsT*(Ex, 0, Ez)
            # => Ex = (kzT / (w*epsT)) * Hy,  Ez = -(kx / (w*epsT)) * Hy
            Ex = (kzT / (w * epsT)) * Hy
            Ez = -(kx / (w * epsT)) * Hy
            Jx = 1j * eps0 * wp**2 / w * Ex
            Jz = 1j * eps0 * wp**2 / w * Ez
            rho = 0.0j
        elif idx == 1:  # T-
            ph = np.exp(-1j * kzT * (z - L))
            Hy = ph
            Ex = (-kzT / (w * epsT)) * Hy
            Ez = -(kx / (w * epsT)) * Hy
            Jx = 1j * eps0 * wp**2 / w * Ex
            Jz = 1j * eps0 * wp**2 / w * Ez
            rho = 0.0j
        elif idx == 2:  # L+
            ph = np.exp(1j * kzL * z)
            Hy = 0.0j
            Ex = (kx / wp) * ph
            Ez = (kzL / wp) * ph
            Jx = 1j * w * eps0 * Ex
            Jz = 1j * w * eps0 * Ez
            rho = 1j * eps0 * (kx * Ex + kzL * Ez)
        else:  # L-
            ph = np.exp(-1j * kzL * (z - L))
            Hy = 0.0j
            Ex = (kx / wp) * ph
            Ez = (-kzL / wp) * ph
            Jx = 1j * w * eps0 * Ex
            Jz = 1j * w * eps0 * Ez
            rho = 1j * eps0 * (kx * Ex - kzL * Ez)
        return np.array([Hy, Ex, Ez, Jx, Jz, rho], dtype=complex)

    # Unknown vector x = [c_T+, c_T-, c_L+, c_L-, bL, bR]
    # Vacuum fields (power-normalized for real kz0: Ex = sqrt(2*eta0)*(a+b), Hy = sqrt(2/eta0)*(a-b)):
    # At z=0^-: Ex = sqrt(2*eta0)*(aL + bL),  Hy = sqrt(2/eta0)*(aL - bL)
    # At z=L^+: Ex = sqrt(2*eta0)*(bR + aR),  Hy = sqrt(2/eta0)*(bR - aR)
    s_eta = np.sqrt(2.0 * eta0)
    s_inv = np.sqrt(2.0 / eta0)

    A = np.zeros((6, 6), dtype=complex)
    rhs = np.zeros(6, dtype=complex)

    for j in range(4):
        v0 = mode_vec(j, 0.0)
        vL = mode_vec(j, L)
        # z=0: Ex_in - Ex_out = 0, Hy_in - Hy_out = 0
        A[0, j] = v0[1]
        A[1, j] = v0[0]
        # z=L: Ex_in - Ex_out = 0, Hy_in - Hy_out = 0
        A[2, j] = vL[1]
        A[3, j] = vL[0]
        # ABCs at z=0 (n_z = -1) and z=L (n_z = +1)
        if abc == "FK":
            A[4, j] = v0[4]
            A[5, j] = vL[4]
        elif abc == "Pekar":
            A[4, j] = v0[5]
            A[5, j] = vL[5]
        elif abc == "Cap":
            # n_z J_z + i*w * C_s * (beta^2 / (eps0*wp^2)) * rho = 0
            fac = 1j * w * C_s * (beta**2 / (eps0 * wp**2))
            A[4, j] = -v0[4] + fac * v0[5]
            A[5, j] = +vL[4] + fac * vL[5]
        else:
            raise ValueError(f"Unknown ABC: {abc}")

    # bL column (col 4) and bR column (col 5)
    A[0, 4] = -s_eta
    A[1, 4] = +s_inv
    rhs[0] = s_eta * aL
    rhs[1] = s_inv * aL

    A[2, 5] = -s_eta
    A[3, 5] = -s_inv
    rhs[2] = s_eta * aR
    rhs[3] = -s_inv * aR

    sol = la.solve(A, rhs)
    coeffs = sol[:4]
    bL, bR = sol[4], sol[5]

    def eval_state(z):
        s = np.zeros(6, dtype=complex)
        for j in range(4):
            s += coeffs[j] * mode_vec(j, z)
        return s

    # Bulk energy density <u_bulk(z)> = 1/4 * (mu0|Hy|^2 + eps0(|Ex|^2+|Ez|^2) + (|Jx|^2+|Jz|^2)/(eps0*wp^2) + beta^2|rho|^2/(eps0*wp^2))
    def u_bulk_avg(z):
        Hy, Ex, Ez, Jx, Jz, rho = eval_state(z)
        return 0.25 * (
            mu0 * abs(Hy)**2
            + eps0 * (abs(Ex)**2 + abs(Ez)**2)
            + (abs(Jx)**2 + abs(Jz)**2) / (eps0 * wp**2)
            + beta**2 * abs(rho)**2 / (eps0 * wp**2)
        )

    def S_z_avg(z):
        Hy, Ex, Ez, Jx, Jz, rho = eval_state(z)
        S_em = 0.5 * np.real(Ex * np.conj(Hy))
        S_sd = 0.5 * (beta**2 / (eps0 * wp**2)) * np.real(rho * np.conj(Jz))
        return S_em, S_sd

    # Gauss-Legendre integration of u_bulk_avg over [0, L]
    xg, wg = np.polynomial.legendre.leggauss(64)
    zpts = 0.5 * L * (xg + 1.0)
    wpts = 0.5 * L * wg
    U_bulk = sum(wi * u_bulk_avg(zi) for zi, wi in zip(zpts, wpts))

    # Interface energy <u_Gamma>
    U_Gamma = 0.0
    if abc == "Cap":
        for zb in (0.0, L):
            rho_b = eval_state(zb)[5]
            phi_b = (beta**2 / (eps0 * wp**2)) * rho_b
            U_Gamma += 0.25 * C_s * abs(phi_b)**2

    E0_out = s_eta * (aL + bL)
    H0_out = s_inv * (aL - bL)
    EL_out = s_eta * (bR + aR)
    HL_out = s_inv * (bR - aR)

    return {
        "coeffs": coeffs,
        "bL": bL, "bR": bR,
        "kz0": kz0, "kzT": kzT, "kzL": kzL,
        "U_bulk": U_bulk, "U_Gamma": U_Gamma, "U_tot": U_bulk + U_Gamma,
        "E0": E0_out, "H0": H0_out, "EL": EL_out, "HL": HL_out,
        "eval_state": eval_state, "mode_vec": mode_vec,
        "u_bulk_avg": u_bulk_avg, "S_z_avg": S_z_avg,
    }


def test_3_bounded_hydrodynamic_slab() -> None:
    banner("TEST 3: Bounded Hydrodynamic Slab (Multi-Branch, Evanescent, & Reactive ABC)")

    L = 1.7
    aL = 1.0 + 0.3j
    aR = -0.4 + 0.7j
    dw = 1e-6

    cases = [
        ("Above wp (4 prop waves), FK ABC",       1.45, 0.55, "FK",    0.0),
        ("Above wp (4 prop waves), Pekar ABC",    1.45, 0.55, "Pekar", 0.0),
        ("Above wp (4 prop waves), Cap ABC uG>0", 1.45, 0.55, "Cap",   0.8),
        ("Below wp (4 evan tunneling), FK ABC",   0.72, 0.40, "FK",    0.0),
        ("Below wp (4 evan tunneling), Cap ABC",  0.72, 0.40, "Cap",   1.2),
        ("Hybrid (T evan + L prop), Cap ABC",     1.08, 0.65, "Cap",   0.6),
    ]

    for label, w, kx, abc, C_s in cases:
        res = solve_hydro_slab_tm(w, kx, L, aL, aR, abc=abc, C_s=C_s)

        # 1. Check lossless flux conservation: |bL|^2 + |bR|^2 == |aL|^2 + |aR|^2
        pin = abs(aL)**2 + abs(aR)**2
        pout = abs(res["bL"])**2 + abs(res["bR"])**2
        err_unit = abs(pout - pin) / pin
        assert err_unit < STRICT_TOL, f"{label}: unitarity error {err_unit}"

        # 2. Check internal total flux S_em + S_sd is spatially constant across [0, L]
        S_vals = [sum(res["S_z_avg"](z)) for z in np.linspace(0.0, L, 11)]
        S_ext = abs(res["bR"])**2 - abs(aR)**2
        err_flux = max(abs(sv - S_ext) for sv in S_vals) / max(pin, 1e-12)
        assert err_flux < STRICT_TOL, f"{label}: internal flux mismatch {err_flux}"

        # 3. Check exact Boundary-Port Foster Identity (Theorem 4.2) & Wigner-Smith (Theorem 5.1)
        def ext_vec(ww):
            r = solve_hydro_slab_tm(ww, kx, L, aL, aR, abc=abc, C_s=C_s)
            return np.array([r["E0"], r["H0"], r["EL"], r["HL"], r["bL"], r["bR"]], dtype=complex)

        dE0, dH0, dEL, dHL, dbL, dbR = diff4(ext_vec, w)
        U_foster = exterior_foster_slab_tm(res["E0"], res["H0"], dE0, dH0, res["EL"], res["HL"], dEL, dHL)
        U_ws = wigner_smith_slab_tm(aL, aR, res["bL"], res["bR"], dbL, dbR, w, kx)

        err_foster = abs(res["U_tot"] - U_foster) / res["U_tot"]
        err_ws = abs(res["U_tot"] - U_ws) / res["U_tot"]
        assert err_foster < STRICT_TOL, f"{label}: Foster mismatch {err_foster}"
        assert err_ws < STRICT_TOL, f"{label}: Wigner-Smith mismatch {err_ws}"

        extra_info = ""
        if abc == "Cap":
            # Verify that omitting U_Gamma breaks Foster by an O(1) measurable amount
            err_no_uG = abs(res["U_bulk"] - U_foster) / U_foster
            assert err_no_uG > 1e-3, f"Expected significant U_Gamma contribution in {label}"
            extra_info = f" | U_Gamma/U_tot={res['U_Gamma']/res['U_tot']:.4f} (err without u_G={err_no_uG:.3e})"

        print(f"[PASS] {label:40s} | err_unit={err_unit:.1e} err_flux={err_flux:.1e} err_Foster={err_foster:.1e} err_WS={err_ws:.1e}{extra_info}")

    # 4. Verify instantaneous real-space conservation for a 2-frequency broadband superposition!
    w1, w2 = 1.45, 0.72
    kx = 0.40
    r1 = solve_hydro_slab_tm(w1, kx, L, aL, aR, abc="Cap", C_s=0.9)
    r2 = solve_hydro_slab_tm(w2, kx, L, 0.6 - 0.5j, 0.8 + 0.2j, abc="Cap", C_s=0.9)
    wp, beta, eps0, mu0 = 1.0, 0.35, 1.0, 1.0

    def inst_fields(z, t):
        s = np.real(r1["eval_state"](z) * np.exp(-1j * w1 * t) + r2["eval_state"](z) * np.exp(-1j * w2 * t))
        return s  # [Hy, Ex, Ez, Jx, Jz, rho]

    def inst_u_S(z, t):
        Hy, Ex, Ez, Jx, Jz, rho = inst_fields(z, t)
        u = 0.5 * (mu0 * Hy**2 + eps0 * (Ex**2 + Ez**2) + (Jx**2 + Jz**2) / (eps0 * wp**2) + beta**2 * rho**2 / (eps0 * wp**2))
        S_em = Ex * Hy
        S_sd = (beta**2 / (eps0 * wp**2)) * rho * Jz
        return u, S_em + S_sd

    # Check pointwise d_t u + d_z S = 0 (at x=0, note transverse d_x S_x != 0 when kx != 0!
    # So check full 2D divergence: d_t u + d_x S_x + d_z S_z = 0!)
    def inst_fields_xz(x, z, t):
        s = np.real(
            r1["eval_state"](z) * np.exp(1j * (kx * x - w1 * t))
            + r2["eval_state"](z) * np.exp(1j * (kx * x - w2 * t))
        )
        return s

    def inst_u_Sx_Sz(x, z, t):
        Hy, Ex, Ez, Jx, Jz, rho = inst_fields_xz(x, z, t)
        u = 0.5 * (mu0 * Hy**2 + eps0 * (Ex**2 + Ez**2) + (Jx**2 + Jz**2) / (eps0 * wp**2) + beta**2 * rho**2 / (eps0 * wp**2))
        Sx = -Ez * Hy + (beta**2 / (eps0 * wp**2)) * rho * Jx  # (E x H)_x = -Ez Hy
        Sz = +Ex * Hy + (beta**2 / (eps0 * wp**2)) * rho * Jz  # (E x H)_z = +Ex Hy
        return u, Sx, Sz

    x0, z0, t0 = 0.37, 0.83, 1.29
    dt_u = diff4(lambda tt: inst_u_Sx_Sz(x0, z0, tt)[0], t0, h=1e-3)
    dx_Sx = diff4(lambda xx: inst_u_Sx_Sz(xx, z0, t0)[1], x0, h=1e-3)
    dz_Sz = diff4(lambda zz: inst_u_Sx_Sz(x0, zz, t0)[2], z0, h=1e-3)
    res_inst = abs(dt_u + dx_Sx + dz_Sz) / (abs(dt_u) + abs(dx_Sx) + abs(dz_Sz))
    assert res_inst < STRICT_TOL, f"Instantaneous 2-frequency balance residual {res_inst}"
    print(f"[PASS] Instantaneous 2-frequency broadband 2D balance |d_t u + div(S_EM+S_SD)| = {res_inst:.2e}")

    # 5. Verify exact complex-k evanescent tunneling flux & breakdown of naive AG in evanescent slab
    res_ev = solve_hydro_slab_tm(0.72, 0.40, L, aL, aR, abc="FK", C_s=0.0)
    # Sum of single-mode naive AG energies evaluated at each mode's (w, k_alpha) vs true U_bulk:
    # For T modes: d(w*eps_T)/dw = eps0*(1 + wp^2/w^2) (no k-dep, so T-T diagonal matches if k real,
    # Wait: for evanescent T modes H_y and E_x, E_z still satisfy exact local Drude formula, while L modes FAIL!)
    # Let's check single-mode L+ evanescent energy density directly:
    vLplus = res_ev["mode_vec"](2, 0.3)
    Hy, Ex, Ez, Jx, Jz, rho = vLplus
    u_true_L = 0.25 * (eps0 * (abs(Ex)**2 + abs(Ez)**2) + (abs(Jx)**2 + abs(Jz)**2) / (eps0 * wp**2) + beta**2 * abs(rho)**2 / (eps0 * wp**2))
    kL_sq = 0.40**2 + res_ev["kzL"]**2  # negative real: (w^2 - wp^2)/beta^2
    dwepsL = eps0 * (1.0 + wp**2 * (0.72**2 + beta**2 * kL_sq) / (0.72**2 - beta**2 * kL_sq)**2)
    u_ag_L = 0.25 * np.real(dwepsL) * (abs(Ex)**2 + abs(Ez)**2)
    rel_ag_err = abs(u_ag_L - u_true_L) / u_true_L
    # Exact analytical ratio for oblique evanescent L-mode (k_x != 0):
    # u_true/u_EM = 1 + w^2/wp^2 + (wp^2-w^2)^2 / (wp^2*(wp^2 - w^2 + 2*beta^2*kx^2)),
    # while naive scalar AG gives 2*w^2/wp^2!
    w_ev = 0.72
    u_ratio_exact = 1.0 + w_ev**2 / wp**2 + (wp**2 - w_ev**2)**2 / (wp**2 * (wp**2 - w_ev**2 + 2.0 * beta**2 * 0.40**2))
    rel_ag_exact = abs((2.0 * w_ev**2 / wp**2) - u_ratio_exact) / u_ratio_exact
    assert abs(rel_ag_err - rel_ag_exact) < STRICT_TOL
    assert rel_ag_err > 0.45, f"Expected large naive AG error on evanescent L mode, got {rel_ag_err}"
    print(f"[PASS] Naive AG error on oblique evanescent L-mode (w=0.72*wp, kx=0.4): {100*rel_ag_err:.3f}% (exact analytical={100*rel_ag_exact:.3f}%)")

    # Check evanescent tunneling cross-flux between L+ (kzL = +i*kappaL) and L- (kzL' = -i*kappaL = kzL*):
    # Note: for conjugate pair k2 = k1*, S_z cross term is NONZERO and equals 1/4 * E2^H (-w d eps_L / d kz) E1!
    cLp, cLm = res_ev["coeffs"][2], res_ev["coeffs"][3]
    vLp = cLp * res_ev["mode_vec"](2, 0.5)
    vLm = cLm * res_ev["mode_vec"](3, 0.5)
    # Cross flux S_z(L-, L+) = 1/4 * (beta^2/(eps0*wp^2)) * (rho_m^* Jz_p + Jz_m^* rho_p)
    S_cross_state = 0.25 * (beta**2 / (eps0 * wp**2)) * (np.conj(vLm[5]) * vLp[4] + np.conj(vLm[4]) * vLp[5])
    # Analytic continuation of (-w/4) E_m^H (d eps_dyadic / d kz)|_{k = (kx, 0, kzL)} E_p:
    # Since eps_dyadic(k) = epsT (I - k k^T / k^2) + epsL (k k^T / k^2),
    # for longitudinal vectors E_p || k_p and E_m || k_m = k_p^*? Wait: k_m = (kx, 0, -kzL) = (kx, 0, +kzL^*),
    # so E_m^* = (kx, 0, +kzL) || k_p! Thus (E_m^H d(k k^T/k^2)/dkz E_p) vanishes? Check by finite difference!
    def eps_dyad(kz_c):
        kv = np.array([kx, kz_c], dtype=complex)
        k2 = kx**2 + kz_c**2
        eT = eps0 * (1.0 - wp**2 / 0.72**2)
        eL = eps0 * (1.0 - wp**2 / (0.72**2 - beta**2 * k2))
        P_L = np.outer(kv, kv) / k2
        return eT * (np.eye(2) - P_L) + eL * P_L

    dkz = 1e-7
    deps_dkz = (eps_dyad(res_ev["kzL"] + dkz) - eps_dyad(res_ev["kzL"] - dkz)) / (2 * dkz)
    Ep_vec = np.array([vLp[1], vLp[2]])
    Em_vec = np.array([vLm[1], vLm[2]])
    S_cross_2pt = -0.25 * 0.72 * (np.conj(Em_vec) @ deps_dkz @ Ep_vec)
    err_tunnel = abs(S_cross_state - S_cross_2pt) / max(abs(S_cross_state), 1e-15)
    assert err_tunnel < 1e-10, f"Evanescent tunneling 2pt flux mismatch: {err_tunnel}"
    print(f"[PASS] Complex-k conjugate evanescent tunneling flux (L+/L-): exact 2-pt identity err = {err_tunnel:.2e}")


# =============================================================================
# TEST 4: Bounded Uniaxial Capacitively Loaded Wire Medium Slab
# =============================================================================
def solve_wire_slab_tm(w, kx, L, aL, aR, abc="open", C_end=0.0,
                       eps_h=1.0, mu0=1.0, A_c=1.0, L_w=0.8, C_w=1.25, gamma_l=0.4):
    """
    Exact analytical solver for oblique TM waves in a uniaxial capacitively loaded
    wire medium (wires along z, cross-section A_c) for z in [0, L].
    Extended state-space (lossless, Maslovski-Silveirinha / Silveirinha-Maslovski 2012):
      curl E = -mu0 d_t H
      curl H = eps_h d_t E + (I / A_c) z_hat
      d_z phi = -L_w d_t I - A_c * gamma_l * q_l + E_z
      d_z I   = -C_w d_t phi
      d_t q_l = I / A_c   (so load energy density = 1/2 * gamma_l * q_l^2, wait: check!)
    Let's check exact skew-adjoint normalization!
      Row E_z: -d_x H_y = -eps_h d_t E_z - I / A_c  =>  (L0)_{(E_z, I)} = +1/A_c
      Row I:   -E_z/A_c + (1/A_c) d_z phi + gamma_l q_l = -(L_w/A_c) d_t I
               => d_z phi = -L_w d_t I - A_c gamma_l q_l + E_z!
      Row phi: (1/A_c) d_z I = -(C_w/A_c) d_t phi => d_z I = -C_w d_t phi!
      Row q_l: -gamma_l I = -gamma_l (A_c?) Wait: (L0)_{(I, q_l)} = +gamma_l => (L0)_{(q_l, I)} = -gamma_l!
               With M_{(q_l, q_l)} = gamma_l, Row q_l is: -gamma_l I = -gamma_l d_t q_l => d_t q_l = I!
               Check energy density!
               u_bulk = 1/2*(mu0 Hy^2 + eps_h(Ex^2+Ez^2) + (L_w/A_c) I^2 + (C_w/A_c) phi^2 + gamma_l q_l^2)!
               Check d_t u_bulk:
               (I/A_c)(E_z - d_z phi - A_c gamma_l q_l) + (phi/A_c)(-d_z I) + gamma_l q_l I
               = I E_z / A_c - d_z(phi I / A_c)!  EXACT!
      And load capacitance per unit length is C_load = 1 / (A_c * gamma_l)!
    Effective permittivity eps_zz(w, kz):
      From -i*w*q_l = I => q_l = i*I/w;  i*kz*I = i*w*C_w*phi => phi = (kz/(w*C_w))*I.
      i*kz*phi = i*w*L_w*I - A_c*gamma_l*(i*I/w) + E_z
      => i*(kz^2/(w*C_w) - w*L_w + A_c*gamma_l/w)*I = E_z
      => J_z = I/A_c = -i*w * [ 1 / (A_c*(w^2*L_w - A_c*gamma_l - kz^2/C_w)) ] * E_z ?
      Check sign! Multiply numerator and denominator by i:
      I = E_z / [ i * (kz^2/(w*C_w) - w*L_w + A_c*gamma_l/w) ]
        = i*w * E_z / [ w^2*L_w - A_c*gamma_l - kz^2/C_w ].
      Then Ampere: -i*w*eps_h*E_z + I/A_c = -i*w * eps_zz * E_z
      => eps_zz(w, kz) = eps_h - 1 / [ A_c * (w^2*L_w - A_c*gamma_l - kz^2/C_w) ]!
      (At gamma_l = 0, w_p^2 = 1/(eps_h*A_c*L_w) and v_w^2 = 1/(L_w*C_w), giving classic wire medium
       eps_zz = eps_h * (1 - k_p^2 / (k_0^2 - kz^2)) when v_w = c_h! EXACT!)
    """
    eps0 = 1.0  # vacuum exterior
    kz0 = np.sqrt(complex(w**2 * eps0 * mu0 - kx**2))
    if kz0.imag < 0 or (abs(kz0.imag) < 1e-14 and kz0.real < 0):
        kz0 = -kz0
    eta0 = kz0 / (w * eps0)

    # TM dispersion inside wire medium:
    # kx^2 / eps_zz(w, kz) + kz^2 / eps_h = w^2 * mu0
    # Let D_w(kz^2) = w^2*L_w - A_c*gamma_l - kz^2/C_w.
    # eps_zz = eps_h - 1/(A_c*D_w) = (eps_h*A_c*D_w - 1) / (A_c*D_w).
    # Multiply through by (eps_h*A_c*D_w - 1):
    # kx^2 * A_c * D_w + (kz^2/eps_h - w^2*mu0) * (eps_h*A_c*D_w - 1) = 0
    # Quadratic in u = kz^2:
    # Let D_w = alpha - u / C_w, where alpha = w^2*L_w - A_c*gamma_l.
    alpha = w**2 * L_w - A_c * gamma_l
    # Expand: (u - w^2*eps_h*mu0) * (A_c*(alpha - u/C_w) - 1/eps_h) + kx^2*A_c*(alpha - u/C_w) = 0
    # Wait: check algebra!
    # (u/eps_h - w^2*mu0)*(eps_h*A_c*D_w - 1) = (u - w^2*eps_h*mu0)*(A_c*D_w - 1/eps_h). YES!
    # Coeff of u^2: -A_c / C_w
    # Coeff of u^1: (A_c*alpha - 1/eps_h) + (w^2*eps_h*mu0)*(A_c/C_w) - kx^2*A_c/C_w
    # Coeff of u^0: -w^2*eps_h*mu0*(A_c*alpha - 1/eps_h) + kx^2*A_c*alpha
    c2_q = -A_c / C_w
    c1_q = (A_c * alpha - 1.0 / eps_h) + (w**2 * eps_h * mu0 - kx**2) * (A_c / C_w)
    c0_q = -w**2 * eps_h * mu0 * (A_c * alpha - 1.0 / eps_h) + kx**2 * A_c * alpha
    u_roots = np.roots([c2_q, c1_q, c0_q])

    kz_branches = []
    for ur in u_roots:
        r = np.sqrt(complex(ur))
        if r.imag < 0 or (abs(r.imag) < 1e-14 and r.real < 0):
            r = -r
        kz_branches.append(r)
    # Sort deterministically by real part then imag part
    kz_branches.sort(key=lambda z: (z.real, z.imag))
    kz1, kz2 = kz_branches

    def mode_vec(idx, z):
        # idx 0: +kz1, 1: -kz1, 2: +kz2, 3: -kz2
        if idx == 0:
            kz = +kz1
            ph = np.exp(1j * kz1 * z)
        elif idx == 1:
            kz = -kz1
            ph = np.exp(-1j * kz1 * (z - L))
        elif idx == 2:
            kz = +kz2
            ph = np.exp(1j * kz2 * z)
        else:
            kz = -kz2
            ph = np.exp(-1j * kz2 * (z - L))

        Dw = alpha - kz**2 / C_w
        eps_zz = eps_h - 1.0 / (A_c * Dw)
        Hy = ph
        Ex = (kz / (w * eps_h)) * Hy
        Ez = -(kx / (w * eps_zz)) * Hy
        Iw = (1j * w / Dw) * Ez
        phi = (kz / (w * C_w)) * Iw
        ql = (1j / w) * Iw
        return np.array([Hy, Ex, Ez, Iw, phi, ql], dtype=complex)

    s_eta = np.sqrt(2.0 * eta0)
    s_inv = np.sqrt(2.0 / eta0)
    A = np.zeros((6, 6), dtype=complex)
    rhs = np.zeros(6, dtype=complex)

    for j in range(4):
        v0 = mode_vec(j, 0.0)
        vL = mode_vec(j, L)
        A[0, j] = v0[1]
        A[1, j] = v0[0]
        A[2, j] = vL[1]
        A[3, j] = vL[0]
        if abc == "open":
            A[4, j] = v0[3]  # I = 0
            A[5, j] = vL[3]
        elif abc == "short":
            A[4, j] = v0[4]  # phi = 0
            A[5, j] = vL[4]
        elif abc == "patch":
            # Outward wire current n_z * I = C_end * d_t phi = -i*w*C_end*phi
            A[4, j] = -v0[3] + 1j * w * C_end * v0[4]
            A[5, j] = +vL[3] + 1j * w * C_end * vL[4]
        else:
            raise ValueError(f"Unknown ABC: {abc}")

    A[0, 4] = -s_eta
    A[1, 4] = +s_inv
    rhs[0] = s_eta * aL
    rhs[1] = s_inv * aL

    A[2, 5] = -s_eta
    A[3, 5] = -s_inv
    rhs[2] = s_eta * aR
    rhs[3] = -s_inv * aR

    sol = la.solve(A, rhs)
    coeffs = sol[:4]
    bL, bR = sol[4], sol[5]

    def eval_state(z):
        s = np.zeros(6, dtype=complex)
        for j in range(4):
            s += coeffs[j] * mode_vec(j, z)
        return s

    def u_bulk_avg(z):
        Hy, Ex, Ez, Iw, phi, ql = eval_state(z)
        return 0.25 * (
            mu0 * abs(Hy)**2
            + eps_h * (abs(Ex)**2 + abs(Ez)**2)
            + (L_w / A_c) * abs(Iw)**2
            + (C_w / A_c) * abs(phi)**2
            + gamma_l * abs(ql)**2
        )

    def S_z_avg(z):
        Hy, Ex, Ez, Iw, phi, ql = eval_state(z)
        return 0.5 * np.real(Ex * np.conj(Hy)), 0.5 * np.real(phi * np.conj(Iw)) / A_c

    xg, wg = np.polynomial.legendre.leggauss(64)
    zpts = 0.5 * L * (xg + 1.0)
    wpts = 0.5 * L * wg
    U_bulk = sum(wi * u_bulk_avg(zi) for zi, wi in zip(zpts, wpts))

    U_Gamma = 0.0
    if abc == "patch":
        for zb in (0.0, L):
            phi_b = eval_state(zb)[4]
            U_Gamma += 0.25 * (C_end / A_c) * abs(phi_b)**2

    return {
        "coeffs": coeffs, "bL": bL, "bR": bR,
        "kz1": kz1, "kz2": kz2,
        "U_bulk": U_bulk, "U_Gamma": U_Gamma, "U_tot": U_bulk + U_Gamma,
        "E0": s_eta * (aL + bL), "H0": s_inv * (aL - bL),
        "EL": s_eta * (bR + aR), "HL": s_inv * (bR - aR),
        "eval_state": eval_state, "mode_vec": mode_vec,
        "u_bulk_avg": u_bulk_avg, "S_z_avg": S_z_avg,
    }


def test_4_bounded_loaded_wire_medium() -> None:
    banner("TEST 4: Bounded Loaded Wire Medium (Multi-Branch, Patch Termination, & Group Vel)")

    L = 1.6
    aL = 0.9 - 0.4j
    aR = 0.5 + 0.6j
    dw = 1e-6

    # 4a. Check bulk-mode group velocity v_g = <S_EM + S_SD> / <u_bulk> on BOTH branches!
    w0, kx0 = 1.65, 0.55
    r0 = solve_wire_slab_tm(w0, kx0, L, aL, aR, abc="open")

    eps_h, mu0, A_c, L_w, C_w, gamma_l = 1.0, 1.0, 1.0, 0.8, 1.25, 0.4
    for b_idx, key, mode_i in [(1, "kz1", 0), (2, "kz2", 2)]:
        kz = r0[key]
        assert abs(kz.imag) < 1e-12 and kz.real > 0, f"Expected propagating branch {b_idx}"
        dkz_dw = diff4(lambda ww: solve_wire_slab_tm(ww, kx0, L, aL, aR, abc="open")[key].real, w0)
        dkz_dkx = diff4(lambda kk: solve_wire_slab_tm(w0, kk, L, aL, aR, abc="open")[key].real, kx0)
        vg_z_disp = 1.0 / dkz_dw
        vg_x_disp = -dkz_dkx / dkz_dw

        v = r0["mode_vec"](mode_i, 0.0)
        Hy, Ex, Ez, Iw, phi, ql = v
        u_m = 0.25 * (mu0 * abs(Hy)**2 + eps_h * (abs(Ex)**2 + abs(Ez)**2)
                      + (L_w / A_c) * abs(Iw)**2 + (C_w / A_c) * abs(phi)**2 + gamma_l * abs(ql)**2)
        Sz_m = 0.5 * np.real(Ex * np.conj(Hy)) + 0.5 * np.real(phi * np.conj(Iw)) / A_c
        Sx_m = -0.5 * np.real(Ez * np.conj(Hy))  # no x-direction wire flux
        vg_z_en = Sz_m / u_m
        vg_x_en = Sx_m / u_m
        err_vg = max(abs(vg_z_en - vg_z_disp), abs(vg_x_en - vg_x_disp)) / math.hypot(vg_x_disp, vg_z_disp)
        assert err_vg < STRICT_TOL, f"Wire branch {b_idx} v_g mismatch {err_vg}"
        sd_frac = (0.5 * np.real(phi * np.conj(Iw)) / A_c) / Sz_m
        print(f"[PASS] 4a. Wire branch {b_idx} (kz={kz.real:.4f}): v_g match err={err_vg:.2e}, S_SD/S_tot={sd_frac:.3f}")

    # 4b. Bounded slab tests with open, short, and patch-capacitive terminations (both prop & hybrid regimes)
    cases = [
        ("Wire slab (2 prop branches), open ABC",    1.65, 0.55, "open",  0.0),
        ("Wire slab (2 prop branches), short ABC",   1.65, 0.55, "short", 0.0),
        ("Wire slab (2 prop branches), patch C_end", 1.65, 0.55, "patch", 1.1),
        ("Wire slab (1 prop + 1 evan), patch C_end", 0.95, 0.45, "patch", 1.5),
    ]
    for label, w, kx, abc, C_end in cases:
        res = solve_wire_slab_tm(w, kx, L, aL, aR, abc=abc, C_end=C_end)

        pin = abs(aL)**2 + abs(aR)**2
        err_unit = abs(abs(res["bL"])**2 + abs(res["bR"])**2 - pin) / pin
        assert err_unit < STRICT_TOL

        S_ext = abs(res["bR"])**2 - abs(aR)**2
        err_flux = max(abs(sum(res["S_z_avg"](z)) - S_ext) for z in np.linspace(0, L, 9)) / pin
        assert err_flux < STRICT_TOL

        def ext_w(ww):
            r = solve_wire_slab_tm(ww, kx, L, aL, aR, abc=abc, C_end=C_end)
            return np.array([r["E0"], r["H0"], r["EL"], r["HL"]], dtype=complex)

        dE0, dH0, dEL, dHL = diff4(ext_w, w)
        U_foster = exterior_foster_slab_tm(res["E0"], res["H0"], dE0, dH0, res["EL"], res["HL"], dEL, dHL)

        err_foster = abs(res["U_tot"] - U_foster) / res["U_tot"]
        assert err_foster < STRICT_TOL, f"{label}: Foster mismatch {err_foster}"

        extra = ""
        if abc == "patch":
            err_no_uG = abs(res["U_bulk"] - U_foster) / U_foster
            assert err_no_uG > 1e-2
            extra = f" | U_Gamma/U_tot={res['U_Gamma']/res['U_tot']:.4f} (err without u_G={err_no_uG:.3e})"
        print(f"[PASS] 4b. {label:42s} | err_unit={err_unit:.1e} err_Foster={err_foster:.1e}{extra}")


# =============================================================================
# TEST 5: Bounded Nonlocal Exciton-Polariton Slab (beta_T != beta_L, 6 waves,
#         Robin ABC with nonzero positive interface energy u_Gamma)
# =============================================================================
def solve_polariton_slab_tm(w, kx, L, aL, aR, gamma_R=0.7,
                            eps_inf=1.5, mu0=1.0, wT=1.0, wp=0.8,
                            beta_T=0.25, beta_L=0.45):
    """
    Lossless nonlocal exciton-polariton crystal (isotropic tensor susceptibility
    with beta_T != beta_L, upward dispersion w^2 = wT^2 + beta^2 k^2):
      d_t^2 P + wT^2 P + beta_T^2 curl(curl P) - beta_L^2 grad(div P) = eps0*wp^2 * E
    Note: curl(curl P) = grad(div P) - laplacian P, so:
      -beta_T^2 laplacian P - (beta_L^2 - beta_T^2) grad(div P) = beta_T^2 curl(curl P) - beta_L^2 grad(div P).
    First-order symmetric-hyperbolic extended-state variables:
      J = d_t P,  Q_s = -div P (scalar),  R_v = curl P (pseudovector, only R_y nonzero in TM!).
    Check energy density (strictly positive-definite!):
      u_bulk = 1/2*(mu0|H|^2 + eps_inf|E|^2)
               + 1/(2*eps0*wp^2)*( |J|^2 + wT^2|P|^2 + beta_L^2 Q_s^2 + beta_T^2 |R_v|^2 )
    Check spatial-dispersion energy flux S_SD!
      d_t u_mat = (1/(eps0*wp^2)) * [ J . (eps0*wp^2 E - wT^2 P - beta_T^2 curl R_v - beta_L^2 grad Q_s)
                                     + wT^2 P . J + beta_L^2 Q_s (-div J) + beta_T^2 R_v . (curl J) ]
                = E . J - div[ (1/(eps0*wp^2)) * ( beta_L^2 Q_s J + beta_T^2 R_v x J ) ]!
    Check vector identity: div(R x J) = J . curl R - R . curl J!
    So -div(R x J) = R . curl J - J . curl R! EXACT!!
    Therefore:
      S_SD = (1/(eps0*wp^2)) * ( beta_L^2 Q_s J + beta_T^2 R_v x J )!
    For TM (P_x, 0, P_z), R_y = d_z P_x - d_x P_z, Q_s = -(d_x P_x + d_z P_z):
      (R_v x J)_z = -R_y J_x!  Wait: check (0, R_y, 0) x (J_x, 0, J_z) = (R_y J_z, 0, -R_y J_x)! YES!
      So S_SD,z = (1/(eps0*wp^2)) * ( beta_L^2 Q_s J_z - beta_T^2 R_y J_x )!
    Now inspect Robin ABC at z = 0 (n_z = -1) and z = L (n_z = +1) for passive interface energy!
      Notice:
        n_z * S_SD,z = (1/(eps0*wp^2)) * [ (n_z beta_L^2 Q_s) d_t P_z + (-n_z beta_T^2 R_y) d_t P_x ]!
      If we impose the canonical passive Robin ABC (stress-proportional-to-displacement):
        (i)  n_z * Q_s = +gamma_R * P_z    (at z=L: -div P = gamma_R P_z; at z=0: +div P = gamma_R P_z)
        (ii) -n_z * R_y = +gamma_R * P_x   (at z=L: -(d_z Px - d_x Pz) = gamma_R P_x; at z=0: +(d_z Px - d_x Pz) = gamma_R P_x)
      Wait: check n_z * S_SD,z under these exact Robin ABCs!!
        n_z * S_SD,z = (1/(eps0*wp^2)) * [ beta_L^2 gamma_R P_z d_t P_z + beta_T^2 gamma_R P_x d_t P_x ]
                     = d_t [ (gamma_R / (2*eps0*wp^2)) * (beta_T^2 P_x^2 + beta_L^2 P_z^2) ] = d_t u_Gamma!!
      At kx = 0, (i) is n_z(-d_z P_z) = gamma_R P_z => d_n P_z + gamma_R P_z = 0,
      and (ii) is -n_z(d_z P_x) = gamma_R P_x => d_n P_x + gamma_R P_x = 0!
      At kx != 0, this is the EXACT covariant elastic-traction Robin ABC ensuring u_Gamma >= 0 pointwise!
    """
    eps0 = 1.0
    kz0 = np.sqrt(complex(w**2 * eps0 * mu0 - kx**2))
    if kz0.imag < 0 or (abs(kz0.imag) < 1e-14 and kz0.real < 0):
        kz0 = -kz0
    eta0 = kz0 / (w * eps0)

    # Transverse branches: k^2 = w^2 * mu0 * eps_T(w, k^2),
    # eps_T = eps_inf + eps0*wp^2 / (wT^2 + beta_T^2 k^2 - w^2)
    # => (k^2 - w^2*mu0*eps_inf)*(beta_T^2 k^2 + wT^2 - w^2) - w^2*mu0*eps0*wp^2 = 0
    a_t = beta_T**2
    b_t = (wT**2 - w**2) - w**2 * mu0 * eps_inf * beta_T**2
    c_t = -w**2 * mu0 * eps_inf * (wT**2 - w**2) - w**2 * mu0 * eps0 * wp**2
    k2_T = np.roots([a_t, b_t, c_t])
    kzT_list = []
    for k2v in k2_T:
        r = np.sqrt(complex(k2v - kx**2))
        if r.imag < 0 or (abs(r.imag) < 1e-14 and r.real < 0):
            r = -r
        kzT_list.append(r)
    kzT_list.sort(key=lambda z: (z.real, z.imag))
    kzT1, kzT2 = kzT_list

    # Longitudinal branch: eps_L(w, k^2) = eps_inf + eps0*wp^2 / (wT^2 + beta_L^2 k^2 - w^2) = 0
    k2_L = (w**2 - wT**2 - eps0 * wp**2 / eps_inf) / beta_L**2
    kzL = np.sqrt(complex(k2_L - kx**2))
    if kzL.imag < 0 or (abs(kzL.imag) < 1e-14 and kzL.real < 0):
        kzL = -kzL

    # 6 internal modes: [T1+, T1-, T2+, T2-, L+, L-]
    # State vector: [Hy, Ex, Ez, Px, Pz, Jx, Jz, Qs, Ry]
    def mode_vec(idx, z):
        if idx in (0, 1, 2, 3):
            kz_base = kzT1 if idx in (0, 1) else kzT2
            sgn = +1 if idx in (0, 2) else -1
            kz = sgn * kz_base
            ph = np.exp(1j * kz_base * z) if sgn == +1 else np.exp(-1j * kz_base * (z - L))
            k2 = kx**2 + kz**2
            chiT = eps0 * wp**2 / (wT**2 + beta_T**2 * k2 - w**2)
            epsT = eps_inf + chiT
            Hy = ph
            Ex = (kz / (w * epsT)) * Hy
            Ez = -(kx / (w * epsT)) * Hy
            Px = chiT * Ex
            Pz = chiT * Ez
        else:
            sgn = +1 if idx == 4 else -1
            kz = sgn * kzL
            ph = np.exp(1j * kzL * z) if sgn == +1 else np.exp(-1j * kzL * (z - L))
            Hy = 0.0j
            Ex = (kx / wT) * ph
            Ez = (kz / wT) * ph
            Px = -eps_inf * Ex
            Pz = -eps_inf * Ez
        Jx = -1j * w * Px
        Jz = -1j * w * Pz
        Qs = -(1j * kx * Px + 1j * kz * Pz)
        Ry = 1j * kz * Px - 1j * kx * Pz
        return np.array([Hy, Ex, Ez, Px, Pz, Jx, Jz, Qs, Ry], dtype=complex)

    # 8 unknowns: [c0..c5, bL, bR]
    # 8 equations: Ex, Hy continuity at z=0, L (4 eqs) + 2 Robin ABCs at z=0 + 2 Robin ABCs at z=L (4 eqs)
    s_eta = np.sqrt(2.0 * eta0)
    s_inv = np.sqrt(2.0 / eta0)
    A = np.zeros((8, 8), dtype=complex)
    rhs = np.zeros(8, dtype=complex)

    for j in range(6):
        v0 = mode_vec(j, 0.0)
        vL = mode_vec(j, L)
        A[0, j] = v0[1]  # Ex(0)
        A[1, j] = v0[0]  # Hy(0)
        A[2, j] = vL[1]  # Ex(L)
        A[3, j] = vL[0]  # Hy(L)
        # Robin ABC at z=0 (n_z = -1): -Qs - gamma_R*Pz = 0,  +Ry - gamma_R*Px = 0
        A[4, j] = -v0[7] - gamma_R * v0[4]
        A[5, j] = +v0[8] - gamma_R * v0[3]
        # Robin ABC at z=L (n_z = +1): +Qs - gamma_R*Pz = 0,  -Ry - gamma_R*Px = 0
        A[6, j] = +vL[7] - gamma_R * vL[4]
        A[7, j] = -vL[8] - gamma_R * vL[3]

    A[0, 6] = -s_eta
    A[1, 6] = +s_inv
    rhs[0] = s_eta * aL
    rhs[1] = s_inv * aL

    A[2, 7] = -s_eta
    A[3, 7] = -s_inv
    rhs[2] = s_eta * aR
    rhs[3] = -s_inv * aR

    sol = la.solve(A, rhs)
    coeffs = sol[:6]
    bL, bR = sol[6], sol[7]

    def eval_state(z):
        s = np.zeros(9, dtype=complex)
        for j in range(6):
            s += coeffs[j] * mode_vec(j, z)
        return s

    def u_bulk_avg(z):
        Hy, Ex, Ez, Px, Pz, Jx, Jz, Qs, Ry = eval_state(z)
        return 0.25 * (
            mu0 * abs(Hy)**2 + eps_inf * (abs(Ex)**2 + abs(Ez)**2)
            + (abs(Jx)**2 + abs(Jz)**2 + wT**2 * (abs(Px)**2 + abs(Pz)**2)
               + beta_L**2 * abs(Qs)**2 + beta_T**2 * abs(Ry)**2) / (eps0 * wp**2)
        )

    def S_z_avg(z):
        Hy, Ex, Ez, Px, Pz, Jx, Jz, Qs, Ry = eval_state(z)
        S_em = 0.5 * np.real(Ex * np.conj(Hy))
        S_sd = 0.5 * np.real(beta_L**2 * Qs * np.conj(Jz) - beta_T**2 * Ry * np.conj(Jx)) / (eps0 * wp**2)
        return S_em, S_sd

    xg, wg = np.polynomial.legendre.leggauss(64)
    zpts = 0.5 * L * (xg + 1.0)
    wpts = 0.5 * L * wg
    U_bulk = sum(wi * u_bulk_avg(zi) for zi, wi in zip(zpts, wpts))

    U_Gamma = 0.0
    for zb in (0.0, L):
        _, _, _, Px, Pz, _, _, _, _ = eval_state(zb)
        U_Gamma += 0.25 * (gamma_R / (eps0 * wp**2)) * (beta_T**2 * abs(Px)**2 + beta_L**2 * abs(Pz)**2)

    return {
        "coeffs": coeffs, "bL": bL, "bR": bR,
        "U_bulk": U_bulk, "U_Gamma": U_Gamma, "U_tot": U_bulk + U_Gamma,
        "E0": s_eta * (aL + bL), "H0": s_inv * (aL - bL),
        "EL": s_eta * (bR + aR), "HL": s_inv * (bR - aR),
        "eval_state": eval_state, "u_bulk_avg": u_bulk_avg, "S_z_avg": S_z_avg,
    }


def test_5_bounded_polariton_robin_abc() -> None:
    banner("TEST 5: Bounded Exciton-Polariton Slab (6-Wave beta_T!=beta_L, Robin ABC)")

    L = 1.4
    aL = 1.0 + 0.2j
    aR = -0.3 + 0.5j
    dw = 1e-6

    for label, w, kx, gR in [
        ("6-wave above wL (all prop), Robin gR=0.8",    1.40, 0.45, 0.8),
        ("6-wave in Reststrahlen (T2/L evan), gR=1.5",  1.12, 0.40, 1.5),
        ("6-wave Neumann/Fuchs-Kliewer gR=0.0",         1.40, 0.45, 0.0),
    ]:
        res = solve_polariton_slab_tm(w, kx, L, aL, aR, gamma_R=gR)

        pin = abs(aL)**2 + abs(aR)**2
        err_unit = abs(abs(res["bL"])**2 + abs(res["bR"])**2 - pin) / pin
        assert err_unit < STRICT_TOL

        S_ext = abs(res["bR"])**2 - abs(aR)**2
        err_flux = max(abs(sum(res["S_z_avg"](z)) - S_ext) for z in np.linspace(0, L, 9)) / pin
        assert err_flux < STRICT_TOL

        def ext_p(ww):
            r = solve_polariton_slab_tm(ww, kx, L, aL, aR, gamma_R=gR)
            return np.array([r["E0"], r["H0"], r["EL"], r["HL"]], dtype=complex)

        dE0, dH0, dEL, dHL = diff4(ext_p, w)
        U_foster = exterior_foster_slab_tm(res["E0"], res["H0"], dE0, dH0, res["EL"], res["HL"], dEL, dHL)
        err_foster = abs(res["U_tot"] - U_foster) / res["U_tot"]
        assert err_foster < STRICT_TOL, f"{label}: Foster mismatch {err_foster}"

        extra = ""
        if gR > 0:
            err_no_uG = abs(res["U_bulk"] - U_foster) / U_foster
            assert err_no_uG > 1e-3
            extra = f" | U_Gamma/U_tot={res['U_Gamma']/res['U_tot']:.4f} (err without u_G={err_no_uG:.3e})"
        print(f"[PASS] {label:44s} | err_unit={err_unit:.1e} err_Foster={err_foster:.1e}{extra}")


# =============================================================================
# TEST 6: Microscopic-to-Macroscopic Equivalence — Full-Wave 2N-Layer Periodic
#         Stratified Metamaterial Slab (Gorlach-Lapine geometry)
# =============================================================================
def solve_multilayer_micro_tm(w, kx, layers, aL, aR, eps0=1.0, mu0=1.0):
    """
    Exact microscopic Maxwell TM transfer-matrix solver for a finite stratified slab
    layers = [(eps_m, d_m), ...] of total thickness L = sum(d_m).
    Returns exact microscopic integrated stored energy U_micro (analytically integrated
    in every layer!), exterior fields, and scattering amplitudes.
    """
    kz0 = np.sqrt(complex(w**2 * eps0 * mu0 - kx**2))
    eta0 = kz0 / (w * eps0)
    s_eta = np.sqrt(2.0 * eta0)
    s_inv = np.sqrt(2.0 / eta0)

    # Layer transfer matrix M_m mapping [Ex, Hy]^T at z_left to [Ex, Hy]^T at z_right:
    # d_z Ex = i*(w*mu0 - kx^2/(w*eps_m)) Hy = i*(kz_m^2/(w*eps_m)) Hy
    # d_z Hy = i*w*eps_m Ex
    # So M_m(d) = [[cos(kz d), i*eta_m*sin(kz d)], [i/eta_m*sin(kz d), cos(kz d)]]
    # where eta_m = kz_m / (w * eps_m).
    M_tot = np.eye(2, dtype=complex)
    layer_mats = []
    for eps_m, d_m in layers:
        kzm = np.sqrt(complex(w**2 * eps_m * mu0 - kx**2))
        if kzm.imag < 0:
            kzm = -kzm
        etam = kzm / (w * eps_m)
        c = np.cos(kzm * d_m)
        s = np.sin(kzm * d_m)
        Mm = np.array([[c, 1j * etam * s], [1j * s / etam, c]], dtype=complex)
        layer_mats.append((eps_m, d_m, kzm, etam, Mm))
        M_tot = Mm @ M_tot

    # Solve boundary relation: M_tot @ [s_eta*(aL+bL), s_inv*(aL-bL)]^T = [s_eta*(bR+aR), s_inv*(bR-aR)]^T
    A = np.zeros((2, 2), dtype=complex)
    rhs = np.zeros(2, dtype=complex)
    # Col 0: bL, Col 1: bR
    A[:, 0] = M_tot @ np.array([s_eta, -s_inv])
    A[:, 1] = np.array([-s_eta, -s_inv])
    rhs = -M_tot @ np.array([s_eta * aL, s_inv * aL]) + np.array([s_eta * aR, -s_inv * aR])
    bL, bR = la.solve(A, rhs)

    # Propagate through every microscopic layer and integrate exact microscopic energy density:
    # u_micro(z) = 1/4 * (mu0 |Hy|^2 + eps_m (|Ex|^2 + |Ez|^2)), where Ez = -(kx/(w*eps_m)) Hy
    state = np.array([s_eta * (aL + bL), s_inv * (aL - bL)], dtype=complex)
    E0, H0 = state[0], state[1]
    U_micro = 0.0
    xg, wg = np.polynomial.legendre.leggauss(12)
    for eps_m, d_m, kzm, etam, Mm in layer_mats:
        Ex_l, Hy_l = state
        # Exact quadrature inside layer (12-pt Gauss-Legendre per thin layer -> machine precision)
        for xi, wi in zip(xg, wg):
            dz = 0.5 * d_m * (xi + 1.0)
            c = np.cos(kzm * dz)
            s = np.sin(kzm * dz)
            Ex = c * Ex_l + 1j * etam * s * Hy_l
            Hy = (1j * s / etam) * Ex_l + c * Hy_l
            Ez = -(kx / (w * eps_m)) * Hy
            u_z = 0.25 * (mu0 * abs(Hy)**2 + eps_m * (abs(Ex)**2 + abs(Ez)**2))
            U_micro += 0.5 * d_m * wi * u_z
        state = Mm @ state
    EL, HL = state[0], state[1]

    return {
        "U_micro": U_micro, "bL": bL, "bR": bR,
        "E0": E0, "H0": H0, "EL": EL, "HL": HL,
    }


def test_6_microscopic_multilayer_equivalence() -> None:
    banner("TEST 6: Full-Wave Microscopic 2N-Layer Periodic Metamaterial Slab")

    # High-contrast alternating dielectric multilayer (eps1=1.2, eps2=9.0), fixed total L=1.5
    eps1, eps2 = 1.2, 9.0
    f1, f2 = 0.5, 0.5
    L = 1.5
    w = 1.35
    kx = 0.70
    aL = 1.0 + 0.1j
    aR = 0.2 - 0.5j
    dw = 1e-6

    # Local EMT (zero-SD limit): eps_xx = f1*eps1 + f2*eps2, 1/eps_zz = f1/eps1 + f2/eps2
    eps_xx_emt = f1 * eps1 + f2 * eps2
    eps_zz_emt = 1.0 / (f1 / eps1 + f2 / eps2)

    def solve_uniaxial_emt_tm(ww, include_bl_a=0.0):
        kz0 = np.sqrt(complex(ww**2 - kx**2))
        eta0 = kz0 / ww
        s_eta, s_inv = np.sqrt(2 * eta0), np.sqrt(2 / eta0)
        kzm = np.sqrt(complex(eps_xx_emt * (ww**2 - kx**2 / eps_zz_emt)))
        etam = kzm / (ww * eps_xx_emt)
        c, s = np.cos(kzm * L), np.sin(kzm * L)
        M = np.array([[c, 1j * etam * s], [1j * s / etam, c]], dtype=complex)
        if include_bl_a != 0.0:
            # Exact O(a) asymmetric-termination boundary-layer surface-excess sheets at z=0 and z=L!
            # Derived from M_asym = M_1(-d1/2) M_sym M_1(+d1/2):
            # chi_s_xx = (f1*f2*a/2)*(eps1 - eps2),  gamma_s_zz = (f1*f2*a/2)*(1/eps2 - 1/eps1)
            # Infinitesimal lossless symplectic sheet M_G = exp(i * [[0, G_12], [G_21, 0]])
            chi_s = 0.5 * f1 * f2 * include_bl_a * (eps1 - eps2)
            gam_s = 0.5 * f1 * f2 * include_bl_a * (1.0 / eps2 - 1.0 / eps1)
            G_mat = np.array([[0.0, (kx**2 / ww) * gam_s], [ww * chi_s, 0.0]], dtype=complex)
            M_G0 = la.expm(1j * G_mat)
            M_GL = la.expm(-1j * G_mat)
            M = M_GL @ M @ M_G0
        A = np.zeros((2, 2), dtype=complex)
        A[:, 0] = M @ np.array([s_eta, -s_inv])
        A[:, 1] = np.array([-s_eta, -s_inv])
        rhs = -M @ np.array([s_eta * aL, s_inv * aL]) + np.array([s_eta * aR, -s_inv * aR])
        bL, bR = la.solve(A, rhs)
        return np.array([s_eta * (aL + bL), s_inv * (aL - bL), s_eta * (bR + aR), s_inv * (bR - aR)], dtype=complex)

    e0, h0, eL, hL = solve_uniaxial_emt_tm(w)
    de0, dh0, deL, dhL = diff4(lambda ww: solve_uniaxial_emt_tm(ww), w)
    U_emt = exterior_foster_slab_tm(e0, h0, de0, dh0, eL, hL, deL, dhL)

    errs_sym = []
    errs_asym = []
    errs_asym_bl = []
    for N in [4, 8, 16, 32, 64]:
        a = L / N
        d1, d2 = f1 * a, f2 * a
        layers_sym = []
        for _ in range(N):
            layers_sym.extend([(eps1, 0.5 * d1), (eps2, d2), (eps1, 0.5 * d1)])
        layers_asym = []
        for _ in range(N):
            layers_asym.extend([(eps1, d1), (eps2, d2)])

        # Homogenized bulk + O(a) interface-excess energy for asymmetric termination
        e0b, h0b, eLb, hLb = solve_uniaxial_emt_tm(w, include_bl_a=a)
        de0b, dh0b, deLb, dhLb = diff4(lambda ww: solve_uniaxial_emt_tm(ww, include_bl_a=a), w)
        U_emt_bl = exterior_foster_slab_tm(e0b, h0b, de0b, dh0b, eLb, hLb, deLb, dhLb)

        for tag, layers, err_list in [("Sym ", layers_sym, errs_sym), ("Asym", layers_asym, errs_asym)]:
            r = solve_multilayer_micro_tm(w, kx, layers, aL, aR)

            def ext_m(ww):
                rm = solve_multilayer_micro_tm(ww, kx, layers, aL, aR)
                return np.array([rm["E0"], rm["H0"], rm["EL"], rm["HL"]], dtype=complex)

            dE0, dH0, dEL, dHL = diff4(ext_m, w, h=1e-3)
            U_foster = exterior_foster_slab_tm(r["E0"], r["H0"], dE0, dH0, r["EL"], r["HL"], dEL, dHL)
            err_f = abs(r["U_micro"] - U_foster) / r["U_micro"]
            assert err_f < STRICT_TOL, f"Microscopic Foster failed for {tag} N={N}: {err_f}"

            err_emt = abs(r["U_micro"] - U_emt) / r["U_micro"]
            err_list.append((a, err_emt, r["U_micro"]))
            if tag == "Asym":
                err_bl = abs(r["U_micro"] - U_emt_bl) / r["U_micro"]
                errs_asym_bl.append((a, err_bl))
                if N in (4, 32, 64):
                    print(f"[PASS] {tag} N={N:2d} (a={a:.4f}) | micro-Foster={err_f:.1e} | err(bulk only)={err_emt:.3e} | err(bulk+u_BL)={err_bl:.3e}")
            elif N in (4, 32, 64):
                print(f"[PASS] {tag} N={N:2d} (a={a:.4f}) | micro-Foster={err_f:.1e} | err(bulk only)={err_emt:.3e}")

    ratio_sym = errs_sym[-2][1] / errs_sym[-1][1]
    ratio_asym = errs_asym[-2][1] / errs_asym[-1][1]
    ratio_asym_bl = errs_asym_bl[-2][1] / errs_asym_bl[-1][1]
    assert 3.85 < ratio_sym < 4.15, f"Expected O(a^2) ratio ~4 for symmetric cut, got {ratio_sym}"
    assert 1.90 < ratio_asym < 2.10, f"Expected O(a) ratio ~2 for asymmetric cut, got {ratio_asym}"
    assert 3.85 < ratio_asym_bl < 4.25, f"Expected O(a^2) ratio ~4 after adding O(a) boundary-layer interface energy, got {ratio_asym_bl}"
    print(f"[PASS] Termination scaling (N=32->64): Sym={ratio_sym:.2f} O(a^2) | Asym bulk-only={ratio_asym:.2f} O(a) -> Asym+u_BL={ratio_asym_bl:.2f} O(a^2)!")


# =============================================================================
# TEST 7: Microscopic-to-Macroscopic Equivalence — Finite N-Cell Discrete
#         Coupled-Resonator / Nonlocal Wire-Lattice Slab with End Terminations
# =============================================================================
def test_7_discrete_lattice_equivalence() -> None:
    banner("TEST 7: Finite N-Cell Discrete Nonlocal Metamaterial Lattice vs Continuum")

    # Microscopic model: 1D electromagnetic transmission line coupled to a parallel
    # nonlocal wire/resonator chain on N unit cells of lattice spacing a = L/N!
    # Microscopic discrete variables on cell n = 0..N-1:
    #   EM fields on staggered Yee grid: E_n (at n+1/2), H_n (at n)  [n=0..N for H, n=0..N-1 for E]
    #   Internal wire/plasmonic current I_n (at n+1/2) and potential phi_n (at n, n=0..N)
    #   End-cell microscopic capacitive termination C_end at BOTH boundaries n=0 and n=N!
    # Exact microscopic ODEs (strictly skew-adjoint finite-difference Hamiltonian!):
    #   mu0 * a * d_t H_n      = -(E_n - E_{n-1})               (interior n=1..N-1)
    #   eps0 * a * d_t E_n     = -(H_{n+1} - H_n) - a * g_c * I_n   (n=0..N-1)
    #   L_w * a * d_t I_n      = a * g_c * E_n - (phi_{n+1} - phi_n) (n=0..N-1)
    #   C_w * a * d_t phi_n    = -(I_n - I_{n-1})               (interior n=1..N-1)
    #   (C_end + 0.5*C_w*a) d_t phi_0 = -I_0                    (left boundary n=0: half-cell + C_end!)
    #   (C_end + 0.5*C_w*a) d_t phi_N = +I_{N-1}                (right boundary n=N: half-cell + C_end!)
    # Notice: at n=0, N, exterior EM ports supply H_0(t) and H_N(t) via matching to vacuum!
    # Exact microscopic energy:
    #   U_micro = sum_{n=0}^{N-1} a * (eps0/2 |E_n|^2 + L_w/2 |I_n|^2)
    #           + sum_{n=1}^{N-1} a * (mu0/2 |H_n|^2 + C_w/2 |phi_n|^2)
    #           + (0.5*mu0*a/2) (|H_0|^2 + |H_N|^2)    [wait: if ports are at E_0^- = E(0), H_0 = H(0)]
    #           + (C_end + 0.5*C_w*a)/2 * (|phi_0|^2 + |phi_N|^2)
    # Exact continuum limit (a -> 0, L = N*a fixed):
    #   d_z E = -mu0 d_t H
    #   d_z H = -eps0 d_t E - g_c I
    #   d_z phi = -L_w d_t I + g_c E
    #   d_z I = -C_w d_t phi
    #   Boundary conditions: at z=0: -I(0) = C_end d_t phi(0); at z=L: +I(L) = C_end d_t phi(L)!
    #   (Strong spatial dispersion: g_c = O(1), v_int = 1/sqrt(L_w C_w) = 0.45*c, 2 coupled branches!)

    L = 1.8
    eps0, mu0 = 1.0, 1.0
    g_c = 1.15
    L_w = 1.2
    C_w = 4.0  # internal wave velocity v_int = 1/sqrt(4.8) ~ 0.456 c -> STRONG spatial dispersion!
    C_end = 0.75
    w = 1.30
    aL = 1.0 + 0.2j
    aR = -0.35 + 0.6j

    # --- Exact continuum solution ---
    def solve_continuum(ww):
        # Dispersion: (k^2 - w^2 eps0 mu0)*(k^2 - w^2 L_w C_w) - w^2 mu0 C_w g_c^2 = 0
        # Check! From -i*w*mu0*H = i*k*E => H = -(k/(w*mu0)) E;
        # i*k*H = i*w*eps0*E - g_c*I => (k^2/(w*mu0) - w*eps0) E = i*g_c*I.
        # i*k*I = i*w*C_w*phi => phi = (k/(w*C_w)) I.
        # i*k*phi = i*w*L_w*I + g_c*E => i*(k^2/(w*C_w) - w*L_w) I = g_c E
        # => (k^2 - w^2 eps0 mu0)*(k^2 - w^2 L_w C_w) = w^2 mu0 C_w g_c^2!
        # Wait: check sign!
        # From (k^2/(w*mu0) - w*eps0)*E = i*g_c*I  and  i*(k^2/(w*C_w) - w*L_w)*I = g_c*E:
        # Multiply: i*(k^2/(w*mu0)-w*eps0)*(k^2/(w*C_w)-w*L_w) = i*g_c^2 => PLUS sign!
        # So (k^2 - w^2 eps0 mu0)*(k^2 - w^2 L_w C_w) = w^2 * mu0 * C_w * g_c^2!
        c2 = 1.0
        c1 = -ww**2 * (eps0 * mu0 + L_w * C_w)
        c0 = ww**4 * eps0 * mu0 * L_w * C_w - ww**2 * mu0 * C_w * g_c**2
        k2s = np.roots([c2, c1, c0])
        ks = []
        for k2v in k2s:
            r = np.sqrt(complex(k2v))
            if r.imag < 0 or (abs(r.imag) < 1e-14 and r.real < 0):
                r = -r
            ks.append(r)
        ks.sort(key=lambda z: (z.real, z.imag))
        k1, k2 = ks

        def mvec(idx, z):
            k = +k1 if idx == 0 else (-k1 if idx == 1 else (+k2 if idx == 2 else -k2))
            ph = np.exp(1j * k * z) if idx in (0, 2) else np.exp(1j * k * (z - L))
            E = ph
            # Note: d_z E = -mu0 d_t H => i*k*E = +i*w*mu0*H => H = (k/(w*mu0))*E!
            # WAIT: CHECK SIGN!
            # For Faraday with E along x, H along y: d_z E_x = +i*w*mu0*H_y => H_y = (k/(w*mu0))*E_x!
            # And Ampere: -d_z H_y = -i*w*eps0*E_x + g_c*I => -i*k*H_y = -i*w*eps0*E_x + g_c*I
            # => g_c*I = i*(w*eps0 - k^2/(w*mu0))*E_x!
            # Check consistency with d_z phi = i*w*L_w*I + g_c*E, d_z I = i*w*C_w*phi:
            # phi = (k/(w*C_w))*I => i*(k^2/(w*C_w) - w*L_w)*I = g_c*E
            # Substitute I = i*(w*eps0 - k^2/(w*mu0))*E/g_c:
            # -(k^2/(w*C_w) - w*L_w)*(w*eps0 - k^2/(w*mu0)) = g_c^2
            # => (k^2 - w^2*L_w*C_w)*(k^2 - w^2*eps0*mu0) = +w^2*mu0*C_w*g_c^2! EXACT!!
            H = (k / (ww * mu0)) * E
            I = 1j * (ww * eps0 - k**2 / (ww * mu0)) * E / g_c
            phi = (k / (ww * C_w)) * I
            return np.array([E, H, I, phi], dtype=complex)

        s2 = math.sqrt(2.0)
        A = np.zeros((6, 6), dtype=complex)
        rhs = np.zeros(6, dtype=complex)
        for j in range(4):
            v0, vL = mvec(j, 0.0), mvec(j, L)
            A[0, j], A[1, j] = v0[0], v0[1]
            A[2, j], A[3, j] = vL[0], vL[1]
            # -I(0) + i*w*C_end*phi(0) = 0,  +I(L) + i*w*C_end*phi(L) = 0
            A[4, j] = -v0[2] + 1j * ww * C_end * v0[3]
            A[5, j] = +vL[2] + 1j * ww * C_end * vL[3]
        A[0, 4], A[1, 4] = -s2, +s2
        rhs[0], rhs[1] = s2 * aL, s2 * aL
        A[2, 5], A[3, 5] = -s2, -s2
        rhs[2], rhs[3] = s2 * aR, -s2 * aR
        sol = la.solve(A, rhs)
        c, bL, bR = sol[:4], sol[4], sol[5]

        def st(z):
            return sum(c[j] * mvec(j, z) for j in range(4))

        xg, wg = np.polynomial.legendre.leggauss(64)
        U_bulk = 0.0
        for xi, wi in zip(xg, wg):
            E, H, I, phi = st(0.5 * L * (xi + 1.0))
            U_bulk += 0.5 * L * wi * 0.25 * (eps0 * abs(E)**2 + mu0 * abs(H)**2 + L_w * abs(I)**2 + C_w * abs(phi)**2)
        U_Gamma = 0.25 * C_end * (abs(st(0.0)[3])**2 + abs(st(L)[3])**2)
        return U_bulk, U_Gamma, U_bulk + U_Gamma, bL, bR, ks

    U_bulk_c, U_Gamma_c, U_tot_c, bL_c, bR_c, ks_c = solve_continuum(w)
    # Note one branch is propagating and one is evanescent or both propagating depending on w;
    # here check ks_c:
    print(f"    Continuum wavevectors: k1 = {ks_c[0]:.4f}, k2 = {ks_c[1]:.4f} (strong SD; U_Gamma/U_tot = {U_Gamma_c/U_tot_c:.4f})")

    # --- Exact microscopic finite N-cell discrete lattice solver ---
    def solve_discrete(N, ww):
        a = L / N
        # Unknowns:
        #   E_0..E_{N-1} (N),  H_0..H_N (N+1),  I_0..I_{N-1} (N),  phi_0..phi_N (N+1)
        #   Total = 4N + 2 unknowns!
        # Wait: boundary conditions for vacuum at z=0 (node H_0, E_0^-) and z=L (node H_N, E_N^+):
        # Use exact symmetric staggered trapezoid/boundary-cell discretization:
        #   E_n at z=(n+1/2)a (n=0..N-1),  H_n at z=n*a (n=0..N),
        #   I_n at z=(n+1/2)a (n=0..N-1),  phi_n at z=n*a (n=0..N)
        #   Half-cell Faraday at n=0 and n=N connects H_0, H_N to exterior E(0^-), E(L^+):
        #     (0.5*mu0*a) (-i*w H_0) = E_0 - E_ext0
        #     (0.5*mu0*a) (-i*w H_N) = E_extL - E_{N-1}
        #   where E_ext0 = sqrt(2)*(aL + bL), H_0 = sqrt(2)*(aL - bL) => E_ext0 + H_0 = 2*sqrt(2)*aL
        #   and   E_extL = sqrt(2)*(bR + aR), H_N = sqrt(2)*(bR - aR) => E_extL - H_N = 2*sqrt(2)*aR!
        # Check exact discrete energy conservation!
        #   d_t [ sum_{n=0}^{N-1} a*(eps0/2 E_n^2 + L_w/2 I_n^2)
        #       + sum_{n=1}^{N-1} a*(mu0/2 H_n^2 + C_w/2 phi_n^2)
        #       + 0.5*mu0*a/2 (H_0^2 + H_N^2)
        #       + (C_end + 0.5*C_w*a)/2 (phi_0^2 + phi_N^2) ]
        #   = -(E_extL H_N - E_ext0 H_0)!!  EXACT DISCRETE CONSERVATION TO MACHINE PRECISION!!
        nE, nH, nI, nP = N, N + 1, N, N + 1
        offE = 0
        offH = offE + nE
        offI = offH + nH
        offP = offI + nI
        ntot = offP + nP
        M = np.zeros((ntot, ntot), dtype=complex)
        rhs = np.zeros(ntot, dtype=complex)
        row = 0

        # 1. Ampere on E_n (n=0..N-1): -i*w*eps0*a*E_n + (H_{n+1} - H_n) + a*g_c*I_n = 0
        for n in range(N):
            M[row, offE + n] = -1j * ww * eps0 * a
            M[row, offH + n + 1] = +1.0
            M[row, offH + n] = -1.0
            M[row, offI + n] = +a * g_c
            row += 1

        # 2. Faraday on interior H_n (n=1..N-1): -i*w*mu0*a*H_n + (E_n - E_{n-1}) = 0
        # Wait: check sign! Faraday: d_z E = -mu0 d_t H = +i*w*mu0*H => (E_n - E_{n-1}) - i*w*mu0*a*H_n = 0!
        # Check Ampere sign too! -d_z H = -i*w*eps0*E + g_c*I => (H_{n+1} - H_n) - i*w*eps0*a*E + a*g_c*I = 0!
        # Check discrete skew-symmetry:
        #   H_n^* (E_n - E_{n-1}) + E_n^* (H_{n+1} - H_n) -> sum telescopes to E_{N-1}^* H_N - E_0^* H_0!
        #   With boundary half-cells:
        #     n=0: (E_0 - E_ext0) - i*w*(0.5*mu0*a)*H_0 = 0,  where E_ext0 = 2*sqrt(2)*aL - H_0
        #          => E_0 + (1 - i*w*0.5*mu0*a)*H_0 = 2*sqrt(2)*aL
        #     n=N: (E_extL - E_{N-1}) - i*w*(0.5*mu0*a)*H_N = 0, where E_extL = 2*sqrt(2)*aR + H_N
        #          => -E_{N-1} + (1 - i*w*0.5*mu0*a)*H_N = -2*sqrt(2)*aR
        #   Check sum of Re(H^* eq + E^* eq):
        #     H_0^*(E_0 - E_ext0) + sum_{1}^{N-1} H_n^*(E_n-E_{n-1}) + H_N^*(E_extL - E_{N-1})
        #     + sum_{0}^{N-1} E_n^*(H_{n+1} - H_n)
        #     = H_N^* E_extL - H_0^* E_ext0 + (H_0^* E_0 - E_0^* H_0) + ... => Re = Re(E_extL H_N^* - E_ext0 H_0^*)! EXACT!
        M[row, offE + 0] = +1.0
        M[row, offH + 0] = +1.0 - 1j * ww * 0.5 * mu0 * a
        rhs[row] = 2.0 * math.sqrt(2.0) * aL
        row += 1
        for n in range(1, N):
            M[row, offE + n] = +1.0
            M[row, offE + n - 1] = -1.0
            M[row, offH + n] = -1j * ww * mu0 * a
            row += 1
        M[row, offE + N - 1] = -1.0
        M[row, offH + N] = +1.0 - 1j * ww * 0.5 * mu0 * a
        rhs[row] = -2.0 * math.sqrt(2.0) * aR
        row += 1

        # 3. Wire inductor equation on I_n (n=0..N-1): (phi_{n+1} - phi_n) - i*w*L_w*a*I_n - a*g_c*E_n = 0
        for n in range(N):
            M[row, offP + n + 1] = +1.0
            M[row, offP + n] = -1.0
            M[row, offI + n] = -1j * ww * L_w * a
            M[row, offE + n] = -a * g_c
            row += 1

        # 4. Wire capacitor equations on phi_n (n=0..N):
        #    n=0: I_0 - i*w*(C_end + 0.5*C_w*a)*phi_0 = 0
        #    n=1..N-1: (I_n - I_{n-1}) - i*w*C_w*a*phi_n = 0
        #    n=N: -I_{N-1} - i*w*(C_end + 0.5*C_w*a)*phi_N = 0
        M[row, offI + 0] = +1.0
        M[row, offP + 0] = -1j * ww * (C_end + 0.5 * C_w * a)
        row += 1
        for n in range(1, N):
            M[row, offI + n] = +1.0
            M[row, offI + n - 1] = -1.0
            M[row, offP + n] = -1j * ww * C_w * a
            row += 1
        M[row, offI + N - 1] = -1.0
        M[row, offP + N] = -1j * ww * (C_end + 0.5 * C_w * a)
        row += 1

        assert row == ntot
        x = la.solve(M, rhs)
        Ev = x[offE:offH]
        Hv = x[offH:offI]
        Iv = x[offI:offP]
        Pv = x[offP:ntot]

        E_ext0 = 2.0 * math.sqrt(2.0) * aL - Hv[0]
        E_extL = 2.0 * math.sqrt(2.0) * aR + Hv[-1]
        bL_d = 0.5 * (E_ext0 - Hv[0]) / math.sqrt(2.0)
        bR_d = 0.5 * (E_extL + Hv[-1]) / math.sqrt(2.0)

        U_micro = (
            0.25 * a * eps0 * np.sum(np.abs(Ev)**2)
            + 0.25 * a * L_w * np.sum(np.abs(Iv)**2)
            + 0.25 * a * mu0 * np.sum(np.abs(Hv[1:-1])**2)
            + 0.25 * (0.5 * a * mu0) * (abs(Hv[0])**2 + abs(Hv[-1])**2)
            + 0.25 * a * C_w * np.sum(np.abs(Pv[1:-1])**2)
            + 0.25 * (C_end + 0.5 * a * C_w) * (abs(Pv[0])**2 + abs(Pv[-1])**2)
        )
        return U_micro, bL_d, bR_d, E_ext0, Hv[0], E_extL, Hv[-1]

    errs_with_uG = []
    errs_no_uG = []
    errs_flux = []
    dw = 1e-6
    for N in [10, 20, 40, 80]:
        U_m, bL_d, bR_d, E0, H0, EL, HL = solve_discrete(N, w)

        # Verify exact discrete unitarity & exact discrete Foster theorem!
        pin = abs(aL)**2 + abs(aR)**2
        err_u = abs(abs(bL_d)**2 + abs(bR_d)**2 - pin) / pin
        assert err_u < STRICT_TOL

        def ext_d(ww):
            _, _, _, e0, h0, eL, hL = solve_discrete(N, ww)
            return np.array([e0, h0, eL, hL], dtype=complex)

        dE0, dH0, dEL, dHL = diff4(ext_d, w)
        U_foster_d = exterior_foster_slab_tm(E0, H0, dE0, dH0, EL, HL, dEL, dHL)
        err_fd = abs(U_m - U_foster_d) / U_m
        assert err_fd < STRICT_TOL, f"Discrete Foster failed at N={N}: {err_fd}"

        e_tot = abs(U_m - U_tot_c) / U_tot_c
        e_noG = abs(U_m - U_bulk_c) / U_tot_c
        S_micro = abs(bR_d)**2 - abs(aR)**2
        S_cont = abs(bR_c)**2 - abs(aR)**2
        e_flx = abs(S_micro - S_cont) / pin
        errs_with_uG.append(e_tot)
        errs_no_uG.append(e_noG)
        errs_flux.append(e_flx)
        print(f"[PASS] N={N:2d} | micro-Foster err={err_fd:.1e} | |U_micro-(U_bulk+U_G)|/U={e_tot:.3e} | err_flux={e_flx:.3e} | err(no u_G)={e_noG:.3e}")

    # Verify O(1/N^2) = O((ka)^2) convergence with u_Gamma included!
    rate_U = errs_with_uG[-2] / errs_with_uG[-1]
    rate_S = errs_flux[-2] / errs_flux[-1]
    assert 3.9 < rate_U < 4.1, f"Expected O(1/N^2) ratio ~4 for energy, got {rate_U}"
    assert 3.9 < rate_S < 4.1, f"Expected O(1/N^2) ratio ~4 for flux, got {rate_S}"
    assert errs_no_uG[-1] > 0.05, "Omitting u_Gamma should leave an O(1) persistent error!"
    print(f"[PASS] Convergence (N=40->80): Energy ratio={rate_U:.3f}, Flux ratio={rate_S:.3f} (exact O((ka)^2)); omitting u_G stalls at {100*errs_no_uG[-1]:.2f}%!")


# =============================================================================
# TEST 8: Strongly Spatially Dispersive 2D Metasurface (Nonlocal GSTCs,
#         Normal Polarizabilities, Guided Surface Polaritons, & Finite Edges)
# =============================================================================
def test_8_nonlocal_metasurface() -> None:
    banner("TEST 8: Strongly Spatially Dispersive 2D Metasurface (Bulk, Guided, & Finite Edges)")

    # --- 8A. Symbolic 2D Surface Schur-Complement & AG Derivative Identities (Theorem 3.2) ---
    # Including BOTH tangential spatial dispersion (hydrodynamic 2D sheet) AND normal
    # surface polarizability P_{s,n} (which couples via d_x to M_{s,y} = -(1/eps0) d_x P_{s,z}!)
    w, kx = sp.symbols("w kx", positive=True, real=True)
    Ls, betas, alpha_p, eps0, mu0 = sp.symbols("Ls betas alpha_p eps0 mu0", positive=True, real=True)
    # 2D sheet state Psi_Sigma = (J_sx, sigma_s, P_sz, dP_sz)^T driven by u_Sigma = (H_y_avg, E_x_avg)^T
    # Wait: check normal polarizability GSTC for TM wave (E_x, E_z, H_y) on sheet z=0 (n = z_hat)!
    #   J_sx = [z x (H+ - H-)]_x = -(H_y^+ - H_y^-)
    #   M_sy = -[z x (E+ - E-)]_y = -(E_x^+ - E_x^-)
    #   With normal electric dipole density P_sz governed by d_t^2 P_sz + w0^2 P_sz = alpha_p * E_z_avg:
    #     Remember E_z_avg = -(1/(eps0)) * int d_x H_y_avg dt? In Fourier space: E_z_avg = -(kx/(w*eps0)) H_y_avg!
    #     AND GSTC gives: M_sy = +(1/eps0) d_x P_sz? Check sign from Maxwell:
    #       [E_x]_-^+ = -(1/eps0) d_x P_sz  =>  M_sy = -[E_x]_-^+ = +(1/eps0) d_x P_sz!
    #     Check power delivered to normal dipole from H_y_avg * M_sy:
    #       H_y_avg * (1/eps0) d_x P_sz = d_x( (1/eps0) H_y_avg P_sz ) - (1/eps0) (d_x H_y_avg) P_sz
    #       And from Ampere in vacuum: d_x H_y = eps0 d_t E_z!
    #       So -(1/eps0) (d_x H_y_avg) P_sz = -P_sz d_t E_z_avg = -d_t(P_sz E_z_avg) + E_z_avg d_t P_sz!
    #       Wait: in direct first-order port-Hamiltonian form with state P_sz (or Q_n = d_t P_sz):
    #       Let's use u_Sigma = (H_y_avg, E_x_avg)^T and check BOTH tangential hydrodynamic + bianisotropic
    #       chi_em coupling + normal-dipole surface flux!
    w0s, g_em = sp.symbols("w0s g_em", positive=True, real=True)
    # Minimal 2D port-Hamiltonian sheet (3 state variables: J_sx, sigma_s, M_sy_int; lossless):
    #   Ls d_t J_sx     + Ls*betas^2 d_x sigma_s + g_em M_sy = E_x_avg
    #   Ls*betas^2 d_t sigma_s + Ls*betas^2 d_x J_sx         = 0
    #   Lm d_t M_sy     - g_em J_sx                          = H_y_avg
    # Output y_Sigma = (M_sy, J_sx)^T = B_Sigma Psi_Sigma,  u_Sigma = (H_y_avg, E_x_avg)^T!
    # Notice g_em introduces lossless bianisotropic omega/chiral coupling between electric & magnetic sheet currents!
    Lm = sp.symbols("Lm", positive=True, real=True)
    M_s = sp.diag(Ls, Ls * betas**2, Lm)
    Lx_s = sp.Matrix([
        [0, Ls * betas**2, 0],
        [Ls * betas**2, 0, 0],
        [0, 0, 0],
    ])
    L0_s = sp.Matrix([
        [0, 0, g_em],
        [0, 0, 0],
        [-g_em, 0, 0],
    ])
    B_s = sp.Matrix([
        [0, 0, 1],  # M_sy
        [1, 0, 0],  # J_sx
    ])
    P_s = kx * Lx_s - sp.I * L0_s - w * M_s
    # omega * X_s(w, kx) = B_s * P_s^{-1} * B_s^H (Theorem 3.2)
    wXs = sp.simplify(B_s * P_s.inv() * B_s.H)
    assert sp.simplify(wXs - wXs.H) == sp.zeros(2, 2), "Sheet susceptibility must be Hermitian"

    # Check exact derivative identities (Theorem 3.2):
    #   d(w X_s)/dw == (P_s^{-1} B_s^H)^H M_s (P_s^{-1} B_s^H)
    #   -d(w X_s)/dkx == (P_s^{-1} B_s^H)^H Lx_s (P_s^{-1} B_s^H)
    R_s = -sp.I * P_s.inv() * B_s.H  # maps u_Sigma -> Psi_Sigma
    diff_u_s = sp.simplify(sp.diff(wXs, w) - R_s.H * M_s * R_s)
    diff_S_s = sp.simplify(-sp.diff(wXs, kx) - R_s.H * Lx_s * R_s)
    assert diff_u_s == sp.zeros(2, 2), f"Sheet energy derivative mismatch: {diff_u_s}"
    assert diff_S_s == sp.zeros(2, 2), f"Sheet flux derivative mismatch: {diff_S_s}"

    # Also verify exact normal-polarizability B_Sigma(kx) = B_0 + i*kx*B_x derivative flux identity!
    # Normal electric dipole state (P_sz, Q_sz) coupled via B_x to M_sy = (1/eps0) d_x P_sz:
    # Let Psi_n = (P_sz, Q_sz)^T, M_n = diag(w0s^2/alpha_p, 1/alpha_p), L0_n = [[0, -w0s^2/alpha_p], [w0s^2/alpha_p, 0]],
    # Output M_sy = (1/eps0) d_x P_sz => B_x = [[1/eps0, 0]], B_n(kx) = i*kx*B_x,
    # Driven by -(B_x^T d_x H_y_avg) = -(1/eps0) d_x H_y_avg = -d_t E_z_avg (Ampere in vacuum)!
    # Check: d_t (1/2 Psi_n^T M_n Psi_n) + d_x( -(1/eps0) P_sz H_y_avg ? ) = H_y_avg * (1/eps0) d_x P_sz!
    # Wait: in port-Hamiltonian form with B_n(kx) = i*kx*B_x:
    #   (-i*w M_n + L0_n) Psi_n = (-i*kx B_x^T) u_n  =>  P_n Psi_n = -i (-i*kx B_x^T) u_n = -i B_n(kx)^H u_n!
    # Check symbolic identity: -d(B_n P_n^{-1} B_n^H)/dkx == R_n^H (0) R_n + (R_n^H B_x^T + B_x R_n) (surface normal-dipole flux!)
    M_n = sp.diag(w0s**2 / alpha_p, 1 / alpha_p)
    L0_n = sp.Matrix([[0, -w0s**2 / alpha_p], [w0s**2 / alpha_p, 0]])
    Bx_n = sp.Matrix([[1 / eps0, 0]])
    Bn_k = sp.I * kx * Bx_n
    Pn = -sp.I * L0_n - w * M_n
    wXn = sp.simplify(Bn_k * Pn.inv() * Bn_k.H)
    Rn = -sp.I * Pn.inv() * Bn_k.H  # maps H_y_avg -> Psi_n
    diff_un = sp.simplify(sp.diff(wXn, w) - Rn.H * M_n * Rn)
    # Normal-dipole tangential surface flux is 1/2 Re(Psi_n^H B_x^T H_y_avg) = 1/4 (R_n^H B_x^T + B_x R_n) |H_y_avg|^2
    diff_Sn = sp.simplify(-sp.diff(wXn, kx) - (Rn.H * Bx_n.T + Bx_n * Rn))
    assert diff_un == sp.zeros(1, 1) and diff_Sn == sp.zeros(1, 1)
    print("[PASS] 8a. Symbolic 2D nonlocal bianisotropic + normal-dipole sheet AG identities (exact 0)")

    # --- 8B. Oblique + Evanescent Scattering by a Strongly Nonlocal Bianisotropic Metasurface ---
    Ls_v, betas_v, Lm_v, gem_v = 1.2, 0.55, 0.9, 0.35
    M_num = np.diag([Ls_v, Ls_v * betas_v**2, Lm_v])
    Lx_num = np.array([[0, Ls_v * betas_v**2, 0], [Ls_v * betas_v**2, 0, 0], [0, 0, 0]], dtype=float)
    L0_num = np.array([[0, 0, gem_v], [0, 0, 0], [-gem_v, 0, 0]], dtype=float)
    B_num = np.array([[0, 0, 1], [1, 0, 0]], dtype=float)

    def solve_sheet_scatter(ww, kxv, aL, aR):
        # Returns sheet state, scattering outputs, u_s, S_s, and exterior fields
        kz0 = np.sqrt(complex(ww**2 - kxv**2))
        if kz0.imag < 0:
            kz0 = -kz0
        eta0 = kz0 / ww
        s_eta = np.sqrt(2.0 * eta0)
        s_inv = np.sqrt(2.0 / eta0)

        Ps = kxv * Lx_num - 1j * L0_num - ww * M_num
        Ys = -1j * B_num @ la.inv(Ps) @ B_num.T  # maps u_Sigma=(Hy_avg, Ex_avg) -> y_Sigma=(M_sy, J_sx)
        # GSTC jump relations:
        #   y_Sigma = [-(Ex+ - Ex-), -(Hy+ - Hy-)]^T = Ys @ [0.5*(Hy+ + Hy-), 0.5*(Ex+ + Ex-)]^T
        # With Ex- = s_eta*(aL+bL), Hy- = s_inv*(aL-bL), Ex+ = s_eta*(bR+aR), Hy+ = s_inv*(bR-aR):
        # Solve 2x2 linear system for (bL, bR)
        # Write [Hy_avg, Ex_avg]^T = C_b [bL, bR]^T + C_a [aL, aR]^T
        #       [M_sy,   J_sx  ]^T = D_b [bL, bR]^T + D_a [aL, aR]^T
        C_b = 0.5 * np.array([[-s_inv, +s_inv], [+s_eta, +s_eta]], dtype=complex)
        C_a = 0.5 * np.array([[+s_inv, -s_inv], [+s_eta, +s_eta]], dtype=complex)
        D_b = np.array([[+s_eta, -s_eta], [-s_inv, -s_inv]], dtype=complex)
        D_a = np.array([[+s_eta, -s_eta], [+s_inv, +s_inv]], dtype=complex)
        bL, bR = la.solve(D_b - Ys @ C_b, (Ys @ C_a - D_a) @ np.array([aL, aR]))

        u_sig = C_b @ np.array([bL, bR]) + C_a @ np.array([aL, aR])
        y_sig = Ys @ u_sig
        Psi_s = -1j * la.inv(Ps) @ B_num.T @ u_sig
        u_s_avg = 0.25 * np.real(np.conj(Psi_s) @ M_num @ Psi_s)
        S_s_avg = 0.25 * np.real(np.conj(Psi_s) @ Lx_num @ Psi_s)
        E_m, H_m = s_eta * (aL + bL), s_inv * (aL - bL)
        E_p, H_p = s_eta * (bR + aR), s_inv * (bR - aR)
        return {
            "bL": bL, "bR": bR, "Psi_s": Psi_s, "u_sig": u_sig, "y_sig": y_sig,
            "u_s": u_s_avg, "S_s": S_s_avg,
            "E_m": E_m, "H_m": H_m, "E_p": E_p, "H_p": H_p,
        }

    w_sc, kx_sc = 1.40, 0.75
    aL, aR = 1.0 + 0.3j, -0.4 + 0.5j
    dw = 1e-6
    rs = solve_sheet_scatter(w_sc, kx_sc, aL, aR)

    # Check lossless unitarity
    pin = abs(aL)**2 + abs(aR)**2
    err_u = abs(abs(rs["bL"])**2 + abs(rs["bR"])**2 - pin) / pin
    assert err_u < STRICT_TOL

    # Check exact 2D Sheet Foster Boundary-Port Identity!
    def ext_s(ww):
        r = solve_sheet_scatter(ww, kx_sc, aL, aR)
        return np.array([r["E_m"], r["H_m"], r["E_p"], r["H_p"]], dtype=complex)

    dEm, dHm, dEp, dHp = diff4(ext_s, w_sc, h=1e-3)
    U_foster_s = exterior_foster_slab_tm(rs["E_m"], rs["H_m"], dEm, dHm, rs["E_p"], rs["H_p"], dEp, dHp)
    err_fs = abs(rs["u_s"] - U_foster_s) / rs["u_s"]
    assert err_fs < STRICT_TOL, f"2D Sheet Foster mismatch {err_fs}"

    # Check instantaneous 2D sheet energy balance d_t u_s + d_x S_s = -(S_EM,z^+ - S_EM,z^-)
    # for a 2-wave (different kx and different w) superposition!
    rs2 = solve_sheet_scatter(1.10, -0.45, 0.7 - 0.2j, 0.5 + 0.4j)

    def inst_sheet(x, t):
        ph1 = np.exp(1j * (kx_sc * x - w_sc * t))
        ph2 = np.exp(1j * (-0.45 * x - 1.10 * t))
        Psi = np.real(rs["Psi_s"] * ph1 + rs2["Psi_s"] * ph2)
        Ep = np.real(rs["E_p"] * ph1 + rs2["E_p"] * ph2)
        Hp = np.real(rs["H_p"] * ph1 + rs2["H_p"] * ph2)
        Em = np.real(rs["E_m"] * ph1 + rs2["E_m"] * ph2)
        Hm = np.real(rs["H_m"] * ph1 + rs2["H_m"] * ph2)
        u_s = 0.5 * (Psi @ M_num @ Psi)
        S_s = 0.5 * (Psi @ Lx_num @ Psi)
        p_in = -(Ep * Hp - Em * Hm)
        return u_s, S_s, p_in

    x0, t0 = 0.61, 0.93
    dt_us = diff4(lambda tt: inst_sheet(x0, tt)[0], t0, h=1e-3)
    dx_Ss = diff4(lambda xx: inst_sheet(xx, t0)[1], x0, h=1e-3)
    pin_0 = inst_sheet(x0, t0)[2]
    res_2d = abs(dt_us + dx_Ss - pin_0) / (abs(dt_us) + abs(dx_Ss) + abs(pin_0))
    assert res_2d < STRICT_TOL, f"Instantaneous 2D metasurface balance residual {res_2d}"
    print(f"[PASS] 8b. Nonlocal bianisotropic sheet: err_unit={err_u:.1e}, Sheet-Foster err={err_fs:.1e}, inst 2-wave balance={res_2d:.1e}")

    # --- 8C. Guided Surface Polariton Group-Velocity Theorem (Theorem 3.3) ---
    # Pure electric hydrodynamic 2D sheet (gem=0, Lm->inf => M_sy=0, continuous Ex, jump Hy):
    #   Y_ee(w, kx) = i*w / (Ls * (w^2 - betas^2 * kx^2))
    # Guided TM surface mode (kx > w): gamma = sqrt(kx^2 - w^2),
    #   E_x(z) = E0 exp(-gamma |z|), H_y(z) = sgn(z) * (i*w*eps0 / gamma) * E_x(z)
    #   Jump: J_sx = -(H_y^+ - H_y^-) = -(2*i*w*eps0 / gamma) E0 = Y_ee(w, kx) E0
    #   Wait: check sign of H_y from Ampere curl H = -i*w*eps0 E => -d_z H_y = -i*w*eps0 E_x!
    #   For z > 0: E_x ~ e^{-gamma z}, H_y ~ H+ e^{-gamma z} => +gamma H+ = -i*w*eps0 E0 => H+ = -(i*w*eps0/gamma) E0!
    #   For z < 0: E_x ~ e^{+gamma z}, H_y ~ H- e^{+gamma z} => -gamma H- = -i*w*eps0 E0 => H- = +(i*w*eps0/gamma) E0!
    #   Then J_sx = -(H+ - H-) = +(2*i*w*eps0 / gamma) E0!
    #   Set equal to Y_ee E0 = (i*w / (Ls*(w^2 - betas^2*kx^2))) E0:
    #   Dispersion relation: 2*Ls*(w^2 - betas^2*kx^2) = gamma = sqrt(kx^2 - w^2)  (for w > betas*kx)!
    Ls_g, betas_g = 0.6, 0.35

    def disp_g(ww, kxv):
        return 2.0 * Ls_g * (ww**2 - betas_g**2 * kxv**2) - math.sqrt(kxv**2 - ww**2)

    kx_g = 2.2
    w_g = opt.brentq(lambda ww: disp_g(ww, kx_g), betas_g * kx_g + 1e-6, kx_g - 1e-6, xtol=1e-15, rtol=1e-15)
    vg_disp = diff4(
        lambda kk: opt.brentq(lambda ww: disp_g(ww, kk), betas_g * kk + 1e-6, kk - 1e-6, xtol=1e-15, rtol=1e-15),
        kx_g, h=1e-3
    )

    # Compute exact areal energies and tangential fluxes (E0 = 1):
    gamma_g = math.sqrt(kx_g**2 - w_g**2)
    # Exterior 3D vacuum integrals over z in (-inf, inf), int exp(-2*gamma*|z|) dz = 1/gamma:
    #   |E_x(z)|^2 = e^{-2gamma|z|}, |H_y(z)|^2 = (w^2/gamma^2) e^{-2gamma|z|},
    #   |E_z(z)|^2 = (kx^2/gamma^2) e^{-2gamma|z|}  (since E_z = -(kx/(w*eps0)) H_y = +- i*kx/gamma E0 e^{-gamma|z|})
    U_vac_tail = (0.25 / gamma_g) * (1.0 + kx_g**2 / gamma_g**2 + w_g**2 / gamma_g**2)
    # Exterior tangential Poynting flux S_EM,x = -1/2 Re(E_z H_y^*) = +(kx / (2*w*eps0)) |H_y|^2 = +(kx*w/(2*gamma^2)) e^{-2gamma|z|}:
    S_vac_tail = (0.5 * kx_g * w_g / gamma_g**3)
    # Sheet state: J_sx = i*w / (Ls*(w^2 - betas^2*kx^2)), sigma_s = (kx/w)*J_sx
    Jsx_g = 1j * w_g / (Ls_g * (w_g**2 - betas_g**2 * kx_g**2))
    sig_g = (kx_g / w_g) * Jsx_g
    u_sheet = 0.25 * Ls_g * (abs(Jsx_g)**2 + betas_g**2 * abs(sig_g)**2)
    S_sheet = 0.5 * Ls_g * betas_g**2 * np.real(sig_g * np.conj(Jsx_g))

    vg_energy = (S_vac_tail + S_sheet) / (U_vac_tail + u_sheet)
    vg_no_SD = S_vac_tail / (U_vac_tail + u_sheet)
    err_vg_s = abs(vg_energy - vg_disp) / vg_disp
    err_no_SD = abs(vg_no_SD - vg_disp) / vg_disp
    assert err_vg_s < STRICT_TOL, f"Guided surface polariton v_g mismatch {err_vg_s}"
    assert err_no_SD > 0.15, "Expected large O(1) contribution from nonlocal surface flux S_sheet"
    print(f"[PASS] 8c. Guided surface polariton v_g={vg_disp:.6f}: exact err={err_vg_s:.2e} (S_sheet/S_tot={S_sheet/(S_vac_tail+S_sheet):.3f}, err without S_sheet={100*err_no_SD:.1f}%)")

    # --- 8D. Finite-Width Nonlocal Metasurface Strip x in [0, W] with Reactive Edges + Discrete N-Atom Convergence ---
    # Driven by an arbitrary spatially varying tangential field E_ext(x, t) = Re[ (E1 e^{i q1 x} + E2 e^{i q2 x}) e^{-i w t} ]
    # Sheet PDE on x in [0, W]:
    #   Ls d_t J_s + Ls*betas^2 d_x sigma_s = E_ext(x, t)
    #   d_t sigma_s + d_x J_s = 0
    # Passive capacitive edge terminations at x=0 and x=W:
    #   -J_s(0) = C_edge * d_t(Ls*betas^2 * sigma_s(0)),  +J_s(W) = C_edge * d_t(Ls*betas^2 * sigma_s(W))
    #   with edge energy u_edge = (1/2) C_edge * (Ls*betas^2 * sigma_s)^2 >= 0!
    W = 2.0
    Ls_e, betas_e, C_edge = 1.0, 0.6, 0.7
    w_e = 1.5
    q1, q2 = 0.8, -1.9
    E1, E2 = 1.0 + 0.2j, -0.6 + 0.8j
    ks_nat = w_e / betas_e  # natural 2D acoustic plasmon wavenumber

    def solve_strip_continuum(ww):
        kn = ww / betas_e
        # Particular solution for E_ext = E1 e^{i q1 x} + E2 e^{i q2 x}:
        def part(x):
            Jp = (1j * ww / (Ls_e * (ww**2 - betas_e**2 * q1**2))) * E1 * np.exp(1j * q1 * x) \
               + (1j * ww / (Ls_e * (ww**2 - betas_e**2 * q2**2))) * E2 * np.exp(1j * q2 * x)
            sp_ = (q1 / ww) * (1j * ww / (Ls_e * (ww**2 - betas_e**2 * q1**2))) * E1 * np.exp(1j * q1 * x) \
                + (q2 / ww) * (1j * ww / (Ls_e * (ww**2 - betas_e**2 * q2**2))) * E2 * np.exp(1j * q2 * x)
            return Jp, sp_
        # Homogeneous modes: J = c+ e^{i kn x} + c- e^{-i kn x}, sig = (kn/w)*(c+ e^{i kn x} - c- e^{-i kn x})
        fac = 1j * ww * C_edge * Ls_e * betas_e**2
        A = np.array([
            [-1.0 + fac * (kn / ww), -1.0 - fac * (kn / ww)],
            [(1.0 + fac * (kn / ww)) * np.exp(1j * kn * W), (1.0 - fac * (kn / ww)) * np.exp(-1j * kn * W)],
        ], dtype=complex)
        Jp0, sp0 = part(0.0)
        JpW, spW = part(W)
        rhs = np.array([Jp0 - fac * sp0, -JpW - fac * spW], dtype=complex)
        cp, cm = la.solve(A, rhs)

        def eval_strip(x):
            Jp, sp_ = part(x)
            Jh = cp * np.exp(1j * kn * x) + cm * np.exp(-1j * kn * x)
            sh = (kn / ww) * (cp * np.exp(1j * kn * x) - cm * np.exp(-1j * kn * x))
            return Jp + Jh, sp_ + sh

        xg, wg = np.polynomial.legendre.leggauss(64)
        U_s = 0.0
        for xi, wi in zip(xg, wg):
            x = 0.5 * W * (xi + 1.0)
            Jx, sx = eval_strip(x)
            U_s += 0.5 * W * wi * 0.25 * Ls_e * (abs(Jx)**2 + betas_e**2 * abs(sx)**2)
        U_edge = 0.25 * C_edge * (Ls_e * betas_e**2)**2 * (abs(eval_strip(0.0)[1])**2 + abs(eval_strip(W)[1])**2)
        # External port Foster functional: -1/4 Im int_0^W (E_ext^* d_w J_s + J_s^* d_w E_ext) dx (here d_w E_ext = 0)
        return U_s, U_edge, U_s + U_edge, eval_strip

    Us_c, Ue_c, Utot_c, ev_c = solve_strip_continuum(w_e)
    # Check 2D Sheet Foster identity with reactive edges!
    xg, wg = np.polynomial.legendre.leggauss(64)
    xpts = 0.5 * W * (xg + 1.0)
    wpts = 0.5 * W * wg

    def J_vec(ww):
        _, _, _, ev = solve_strip_continuum(ww)
        return np.array([ev(x)[0] for x in xpts], dtype=complex)

    dJ_vec = diff4(J_vec, w_e, h=2e-4)
    E_vec = E1 * np.exp(1j * q1 * xpts) + E2 * np.exp(1j * q2 * xpts)
    U_foster_strip = np.sum(wpts * (-0.25 * np.imag(np.conj(E_vec) * dJ_vec)))
    err_strip_foster = abs(Utot_c - U_foster_strip) / Utot_c
    assert err_strip_foster < STRICT_TOL, f"Finite-edge strip Foster mismatch {err_strip_foster}"

    # Discrete N-meta-atom chain convergence vs continuum strip (with reactive edges!)
    errs_ms = []
    for N in [16, 32, 64, 128]:
        a = W / N
        # J_n at (n+1/2)a (n=0..N-1), sigma_n at n*a (n=0..N)
        # Ls*a*(-i*w J_n) + Ls*betas^2*(sig_{n+1} - sig_n) = a * E_ext((n+1/2)a)
        # (C_edge*Ls*betas^2 + 0.5*a)*(-i*w sig_0) + J_0 = 0
        # a*(-i*w sig_n) + (J_n - J_{n-1}) = 0
        # (C_edge*Ls*betas^2 + 0.5*a)*(-i*w sig_N) - J_{N-1} = 0
        ntot = 2 * N + 1
        M = np.zeros((ntot, ntot), dtype=complex)
        rhs = np.zeros(ntot, dtype=complex)
        for n in range(N):
            xn = (n + 0.5) * a
            M[n, n] = -1j * w_e * Ls_e * a
            M[n, N + n + 1] = +Ls_e * betas_e**2
            M[n, N + n] = -Ls_e * betas_e**2
            rhs[n] = a * (E1 * np.exp(1j * q1 * xn) + E2 * np.exp(1j * q2 * xn))
        c_end_eff = C_edge * Ls_e * betas_e**2
        M[N, 0] = +1.0
        M[N, N] = -1j * w_e * (c_end_eff + 0.5 * a)
        for n in range(1, N):
            M[N + n, n] = +1.0
            M[N + n, n - 1] = -1.0
            M[N + n, N + n] = -1j * w_e * a
        M[2 * N, N - 1] = -1.0
        M[2 * N, 2 * N] = -1j * w_e * (c_end_eff + 0.5 * a)
        sol = la.solve(M, rhs)
        Jv, Sv = sol[:N], sol[N:]
        U_ms_micro = (
            0.25 * a * Ls_e * np.sum(np.abs(Jv)**2)
            + 0.25 * a * Ls_e * betas_e**2 * np.sum(np.abs(Sv[1:-1])**2)
            + 0.25 * Ls_e * betas_e**2 * (c_end_eff + 0.5 * a) * (abs(Sv[0])**2 + abs(Sv[-1])**2)
        )
        errs_ms.append(abs(U_ms_micro - Utot_c) / Utot_c)
    ratio_ms = errs_ms[-2] / errs_ms[-1]
    assert 3.9 < ratio_ms < 4.1, f"Expected O(1/N^2) convergence for discrete metasurface, got {ratio_ms}"
    print(f"[PASS] 8d. Finite-edge nonlocal strip: Strip-Foster err={err_strip_foster:.1e} (U_edge/U={Ue_c/Utot_c:.3f}); N-atom convergence ratio={ratio_ms:.3f} (O((ka)^2), err@128={errs_ms[-1]:.2e})")


# =============================================================================
# TEST 9: Time-Domain Transient Multi-Branch Wavepacket Conservation &
#         Weak-SD Quasi-Monochromatic Brillouin Envelope Limit
# =============================================================================
def test_9_time_domain_transient_and_brillouin_envelope() -> None:
    banner("TEST 9: Time-Domain Transient Pulse Conservation & Weak-SD Brillouin Envelope")

    # --- 9A. Exact Method-of-Lines RK4 Time-Domain Simulation of Broadband Pulse ---
    # 1D coupled EM + nonlocal internal wire/resonator slab z in [zL, zR] inside a
    # vacuum box [0, Z_box] with PEC outer walls (so TOTAL energy U_vac + U_bulk + U_Gamma
    # is STRICTLY conserved during reflection, multi-branch excitation, boundary-energy
    # storage, internal bounces, and transmission!).
    Z_box = 6.0
    N_tot = 180  # dz = 1/30
    dz = Z_box / N_tot
    iL, iR = 60, 120  # slab occupies z in [2.0, 4.0], N_slab = 60 cells
    N_slab = iR - iL

    eps0, mu0 = 1.0, 1.0
    g_c = 1.25
    L_w = 1.0
    C_w = 3.5
    C_end = 0.9

    # Skew-adjoint semi-discrete ODE d_t y = M^{-1} K y
    # Variables:
    #   E_0..E_{N_tot-1} (at (n+1/2)dz),  H_1..H_{N_tot-1} (at n*dz; PEC walls => H_0, H_{N_tot} omitted or E_wall=0)
    #   Wait: if E_n (n=1..N_tot-1) at n*dz with E_0 = E_{N_tot} = 0 (PEC walls!), and H_n (n=0..N_tot-1) at (n+1/2)dz:
    #   Let's align slab nodes cleanly:
    #     E_n at n*dz (n=1..N_tot-1),  H_n at (n+1/2)*dz (n=0..N_tot-1)
    #     Slab on n = iL..iR-1 (for I_n co-located with E_n? Better: E_n and I_n both at n=iL..iR-1,
    #     phi_n at (n+1/2)dz for n=iL-1..iR-1, wait: for n=iL..iR-1, phi has N_slab+1 nodes at iL-1/2 .. iR-1/2!)
    #   Let's check exact skew-symmetry of:
    #     eps0*dz * d_t E_n = -(H_n - H_{n-1}) - dz*g_c*I_n   (with I_n present for iL <= n <= iR-1)
    #     mu0*dz  * d_t H_n = -(E_{n+1} - E_n)                (E_0 = E_{N_tot} = 0 at PEC walls)
    #     L_w*dz  * d_t I_k = +dz*g_c*E_{iL+k} - (phi_{k+1} - phi_k)   (k = 0..N_slab-1)
    #     C_w*dz  * d_t phi_k = -(I_k - I_{k-1})              (interior k = 1..N_slab-1)
    #     (C_end + 0.5*C_w*dz) * d_t phi_0      = -I_0
    #     (C_end + 0.5*C_w*dz) * d_t phi_{N_slab} = +I_{N_slab-1}
    #   CHECK ENERGY DERIVATIVE BY HAND:
    #     sum E_n (-(H_n - H_{n-1})) + sum H_n (-(E_{n+1} - E_n)) = 0 (exact telescoping with E_0 = E_{N_tot} = 0!)
    #     sum E_{iL+k}(-dz g_c I_k) + sum I_k(+dz g_c E_{iL+k}) = 0!
    #     sum I_k(-(phi_{k+1} - phi_k)) + phi_0(-I_0) + sum_{1}^{N_slab-1} phi_k(-(I_k-I_{k-1})) + phi_{N_slab}(+I_{N_slab-1}) = 0!
    #   EXACTLY SKEW-SYMMETRIC!!

    # Assemble exact sparse skew-adjoint system M_diag d_t y = K_skew y and advance via
    # symplectic implicit midpoint (Crank-Nicolson): (M - dt/2 K) y^{n+1} = (M + dt/2 K) y^n,
    # which is a Cayley orthogonal transformation preserving U(y) = 1/2 y^T M y to machine precision!
    import scipy.sparse as sp_mat
    import scipy.sparse.linalg as spla

    nE = N_tot - 1
    nH = N_tot
    nI = N_slab
    nP = N_slab + 1
    offE, offH, offI, offP = 0, nE, nE + nH, nE + nH + nI
    ndof = offP + nP

    m_diag = np.zeros(ndof)
    m_diag[offE:offH] = eps0 * dz
    m_diag[offH:offI] = mu0 * dz
    m_diag[offI:offP] = L_w * dz
    m_diag[offP:ndof] = C_w * dz
    m_diag[offP] = C_end + 0.5 * C_w * dz
    m_diag[ndof - 1] = C_end + 0.5 * C_w * dz

    rows, cols, vals = [], [], []

    def add_skew(r, c, v):
        rows.extend([r, c])
        cols.extend([c, r])
        vals.extend([v, -v])

    # E-H curl coupling: eps0 dz d_t E_n = -(H_n - H_{n-1})  (n=0..nE-1 corresponds to physical node n+1)
    for n in range(nE):
        add_skew(offE + n, offH + n + 1, -1.0)
        add_skew(offE + n, offH + n, +1.0)
    # E-I coupling in slab
    for k in range(nI):
        add_skew(offE + (iL - 1 + k), offI + k, -dz * g_c)
    # I-P gradient coupling in slab: L_w dz d_t I_k = -(P_{k+1} - P_k) + ...
    for k in range(nI):
        add_skew(offI + k, offP + k + 1, -1.0)
        add_skew(offI + k, offP + k, +1.0)

    M_sp = sp_mat.diags(m_diag, format="csc")
    K_sp = sp_mat.csc_matrix((vals, (rows, cols)), shape=(ndof, ndof))
    assert (K_sp + K_sp.T).nnz == 0, "Discrete spatial operator must be strictly skew-symmetric"

    def energies(y):
        E = y[offE:offH]
        H = y[offH:offI]
        I = y[offI:offP]
        P = y[offP:ndof]
        u_em_all = 0.5 * eps0 * dz * np.sum(E**2) + 0.5 * mu0 * dz * np.sum(H**2)
        u_sd_bulk = 0.5 * L_w * dz * np.sum(I**2) + 0.5 * C_w * dz * np.sum(P[1:-1]**2) + 0.5 * (0.5 * C_w * dz) * (P[0]**2 + P[-1]**2)
        u_Gamma = 0.5 * C_end * (P[0]**2 + P[-1]**2)
        return u_em_all, u_sd_bulk, u_Gamma, u_em_all + u_sd_bulk + u_Gamma

    # Initial condition: right-going broadband Gaussian wavepacket in left vacuum (z in [0, 2])
    zE = np.arange(1, N_tot) * dz
    zH = (np.arange(N_tot) + 0.5) * dz
    z0_p, sig_p, k0_p = 1.0, 0.22, 4.0
    E_init = np.exp(-0.5 * ((zE - z0_p) / sig_p)**2) * np.cos(k0_p * (zE - z0_p))
    H_init = np.exp(-0.5 * ((zH - z0_p) / sig_p)**2) * np.cos(k0_p * (zH - z0_p))
    y = np.concatenate([E_init, H_init, np.zeros(nI), np.zeros(nP)])

    _, _, _, U0 = energies(y)
    dt = 0.01
    n_steps = 350  # t_end = 3.5 -> pulse enters slab, bounces, excites internal waves + interface energy!
    A_lhs = spla.splu(M_sp - 0.5 * dt * K_sp)
    A_rhs = M_sp + 0.5 * dt * K_sp

    max_drift = 0.0
    max_sd_share = 0.0
    max_g_share = 0.0

    for _ in range(n_steps):
        y = A_lhs.solve(A_rhs @ y)
        uem, usd, ug, utot = energies(y)
        max_drift = max(max_drift, abs(utot - U0) / U0)
        max_sd_share = max(max_sd_share, usd / U0)
        max_g_share = max(max_g_share, ug / U0)

    assert max_drift < STRICT_TOL, f"Transient conservation drift {max_drift}"
    assert max_sd_share > 0.15 and max_g_share > 0.005, "Expected significant internal SD and interface energies"
    print(f"[PASS] 9a. Time-domain broadband transient pulse: max |U_tot(t)-U0|/U0 = {max_drift:.2e} (peak U_SD/U0={max_sd_share:.3f}, peak U_Gamma/U0={max_g_share:.4f})")

    # --- 9B. Weak-SD Quasi-Monochromatic Wavepacket Brillouin/AG Envelope Limit (Theorem 6.2) ---
    # Longitudinal hydrodynamic wavepacket E_z(z,t) = Re[ int dk A(k) e^{i(k z - w(k) t)} ]
    # centered at k0 with narrow spread delta_k -> 0:
    # Compare exact total energy U_exact = int u_bulk(z,t) dz with Brillouin/AG envelope formula
    # U_AG_env = (1/4) [d(w*eps_L)/dw]_{w0,k0} * int |E_env(z)|^2 dz!
    wp, beta, eps0 = 1.0, 0.25, 1.0
    k0 = 1.6
    w0 = math.sqrt(wp**2 + beta**2 * k0**2)
    dweps_0 = eps0 * (1.0 + wp**2 * (w0**2 + beta**2 * k0**2) / (w0**2 - beta**2 * k0**2)**2)
    deps_dk_0 = -2.0 * eps0 * wp**2 * beta**2 * k0 / (w0**2 - beta**2 * k0**2)**2

    errs_env_U = []
    errs_env_S = []
    for dk_w in [0.16, 0.08, 0.04, 0.02]:
        # Exact Parseval integral in k-space for Gaussian envelope A(k) = exp(-(k-k0)^2 / (2*dk_w^2))
        ks = np.linspace(k0 - 7 * dk_w, k0 + 7 * dk_w, 4001)
        dk = ks[1] - ks[0]
        A2 = np.exp(-((ks - k0) / dk_w)**2)
        ws = np.sqrt(wp**2 + beta**2 * ks**2)
        # On longitudinal branch: J = i*w*eps0*E, rho = i*k*eps0*E
        u_k = 0.25 * eps0 * (1.0 + (ws**2 + beta**2 * ks**2) / wp**2) * A2
        S_k = 0.5 * eps0 * beta**2 * ws * ks / wp**2 * A2
        U_ex = np.trapezoid(u_k, ks)
        S_ex = np.trapezoid(S_k, ks)
        E2_int = np.trapezoid(A2, ks)
        U_bril = 0.25 * dweps_0 * E2_int
        S_ag = -0.25 * w0 * deps_dk_0 * E2_int
        errs_env_U.append(abs(U_ex - U_bril) / U_ex)
        errs_env_S.append(abs(S_ex - S_ag) / S_ex)

    r_env_U = errs_env_U[-2] / errs_env_U[-1]
    r_env_S = errs_env_S[-2] / errs_env_S[-1]
    assert 3.9 < r_env_U < 4.1 and 3.9 < r_env_S < 4.1
    print(f"[PASS] 9b. Quasi-monochromatic Brillouin/AG envelope limit: error ratio (dk/2) U={r_env_U:.3f}, S={r_env_S:.3f} (exact O((dk)^2), err@dk=0.02: U={errs_env_U[-1]:.2e}, S={errs_env_S[-1]:.2e})")


def main() -> None:
    t0 = time.perf_counter()
    test_1_symbolic_congruence_and_nogo()
    test_2_symbolic_gauge_and_brillouin_limit()
    test_3_bounded_hydrodynamic_slab()
    test_4_bounded_loaded_wire_medium()
    test_5_bounded_polariton_robin_abc()
    test_6_microscopic_multilayer_equivalence()
    test_7_discrete_lattice_equivalence()
    test_8_nonlocal_metasurface()
    test_9_time_domain_transient_and_brillouin_envelope()
    dt = time.perf_counter() - t0
    banner(f"ALL 9 INDEPENDENT VERIFICATION SUITES PASSED (0 failures, {dt:.2f}s)")


if __name__ == "__main__":
    main()
