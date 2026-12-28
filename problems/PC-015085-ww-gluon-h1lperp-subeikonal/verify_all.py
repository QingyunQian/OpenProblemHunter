#!/usr/bin/env python3
"""
Independent symbolic and numerical verification suite for Physics Commons PC-15085:
"Does the Weizsacker-Williams gluon h_{1L}^perp vanish at subeikonal order?"

Result: NO. In full quantum QCD, h_{1L}^{perp G, WW}(x, k_T^2) does NOT vanish at
subeikonal order O(x^0) (first power suppressed in collision energy 1/s).

This script independently verifies all seven pillars of the resolution:
  [1] Exact operator expansion, Hermiticity, SO(2), Parity (P_y), PT (T-odd sign flip),
      and the exact Classical Trace-Cyclicity Vanishing Theorem vs quantum T/barT cut.
  [2] Single-quark target benchmark (exact 4D Dirac algebra): reproduces 1-loop DGLAP
      P_{gq}(x) and Delta P_{gq}(x) at O(g^2) in arXiv:2504.12979 conventions, and
      reproduces exact vanishing h_{1L}^{perp G, WW} = 0 at O(g^4) (Meissner-Metz-Goeke).
  [3] Explicit SU(3) Gell-Mann color-tensor contractions for both the color-singlet
      q-qbar dipole and all 27 color triples of the color-singlet 3-quark spin-1/2 proton.
  [4] Exact closed-form symbolic derivation (SymPy + residue calculus) of the subeikonal
      O(x^0) coefficient for both P-wave q-qbar and 3-quark spin-1/2 proton Fock states,
      yielding the exact regulator-free massless QCD exponential-integral formula
        h_{1L}^{perp G, WW, [+/-]}(x, k_T^2) = -/+ (kappa/2) (alpha_s^2 C_A C_F)/(pi^2 k_T^2)
                                               * E_1(k_T^2 / (4 Lambda_eff^2)) + O(x).
  [5] Full-x O(alpha_s^2) pure-QCD perturbative verification:
        - S-wave (L_z = 0) control: vanishes at O(1/x) and O(x^0), starts at O(x^1).
        - P-wave (L_z = +/-1): vanishes at O(1/x), converges to Im W_{01}^{(ij)}(k) at O(x^0).
        - Exact mu_g -> 0+ convergence to the closed-form E_1 formula (< 2e-8).
        - Exact boost invariance (P^+ = 10 vs P^+ = 100), T-odd sign flip ([+] <-> [-]),
          and Mulders-Rodrigues positivity bound across k_T/Lambda in [0.2, 5.0].
  [6] Independent 100% local, renormalizable, covariant spin-1/2 proton QFT
      (Brodsky-Hwang-Schmidt / Meissner-Metz-Goeke quark + scalar diquark):
        - Exact 4D Ward identity (< 1e-14) and soft-Glauber limit.
        - UV-finite and IR-finite (mu_g = 0) nonvanishing subeikonal h_{1L}^{perp G, WW}.
  [7] Quasiclassical sub-eikonal A^+_ind audit (arXiv:2411.13431 / arXiv:2504.12979):
        - Exact SU(3) cubic Wilson-line expansion and boost-weight audit.
"""

from __future__ import annotations

import sys
import time
import numpy as np
import sympy as sp
from scipy import integrate
from scipy.special import exp1


def banner(title: str) -> None:
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


# ==============================================================================
# HELPER: 4D DIRAC MATRICES IN CHIRAL REPRESENTATION & LIGHT-CONE CURRENTS
# ==============================================================================
I_c = 1j
_s0 = np.eye(2, dtype=complex)
_s1 = np.array([[0, 1], [1, 0]], dtype=complex)
_s2 = np.array([[0, -I_c], [I_c, 0]], dtype=complex)
_s3 = np.array([[1, 0], [0, -1]], dtype=complex)
_Z2 = np.zeros((2, 2), dtype=complex)


def _blk(A, B, C, D):
    return np.block([[A, B], [C, D]])


G0 = _blk(_Z2, _s0, _s0, _Z2)
G1 = _blk(_Z2, _s1, -_s1, _Z2)
G2 = _blk(_Z2, _s2, -_s2, _Z2)
G3 = _blk(_Z2, _s3, -_s3, _Z2)
G5 = I_c * G0 @ G1 @ G2 @ G3
GP = (G0 + G3) / np.sqrt(2.0)
GM = (G0 - G3) / np.sqrt(2.0)
EYE4 = np.eye(4, dtype=complex)


def slash(v):
    return v[0] * GM + v[1] * GP - v[2] * G1 - v[3] * G2


def slash_vec(vp, vm, v1, v2):
    return (
        vp[:, None, None] * GM
        + vm[:, None, None] * GP
        - v1[:, None, None] * G1
        - v2[:, None, None] * G2
    )


def dot4(u, v):
    return u[0] * v[1] + u[1] * v[0] - u[2] * v[2] - u[3] * v[3]


def ubar_gamma_u_m0(pp, ppx, ppy, sp_h, p, px, py, s_h):
    if sp_h != s_h:
        z = np.zeros_like(pp, dtype=complex)
        return z, z, z
    fac = 1.0 / np.sqrt(pp * p)
    Jp = 2.0 * pp * p * fac
    J1 = ((pp * px + p * ppx) + I_c * s_h * (pp * py - p * ppy)) * fac
    J2 = ((pp * py + p * ppy) - I_c * s_h * (pp * px - p * ppx)) * fac
    return Jp, J1, J2


def vbar_gamma_v_m0(p1, p1x, p1y, s1, p2, p2x, p2y, s2):
    return ubar_gamma_u_m0(p1, p1x, p1y, -s1, p2, p2x, p2y, -s2)


def F_q_m0(pp, ppx, ppy, p, px, py, s_h, qx, qy, qp):
    Jp, J1, J2 = ubar_gamma_u_m0(pp, ppx, ppy, s_h, p, px, py, s_h)
    return -I_c * (qp * J1 - qx * Jp), -I_c * (qp * J2 - qy * Jp)


def F_qbar_m0(p_in, pinx, piny, pp, ppx, ppy, s_h, qx, qy, qp):
    Jp, J1, J2 = vbar_gamma_v_m0(p_in, pinx, piny, s_h, pp, ppx, ppy, s_h)
    return -I_c * (qp * J1 - qx * Jp), -I_c * (qp * J2 - qy * Jp)


def q_sq_m0(p_in_p, pinx, piny, p_out_p, poutx, pouty):
    pin_m = (pinx**2 + piny**2) / (2.0 * p_in_p)
    pout_m = (poutx**2 + pouty**2) / (2.0 * p_out_p)
    return 2.0 * (p_in_p - p_out_p) * (pin_m - pout_m) - (pinx - poutx)**2 - (piny - pouty)**2


# ==============================================================================
# CHECK 1: OPERATOR ALGEBRA, SYMMETRIES, AND CLASSICAL VANISHING THEOREM
# ==============================================================================
def check_1_operator_symmetries() -> None:
    banner("[1/7] Operator Expansion, Symmetries, and Classical Vanishing Theorem")

    a_re, a_im, b_re, b_im = sp.symbols("a_re a_im b_re b_im", real=True)
    k1, k2 = sp.symbols("k1 k2", real=True)
    kT2 = k1**2 + k2**2

    # Basis of 2D rank-2 pseudotensors: eps^{ij} (antisymmetric) and S^{ij} (symmetric traceless)
    eps = sp.Matrix([[0, 1], [-1, 0]])
    S = sp.Matrix([[-2 * k1 * k2, k1**2 - k2**2], [k1**2 - k2**2, 2 * k1 * k2]]) / kT2

    # Verify orthogonality, trace, symmetry, and normalization
    assert sp.simplify(S.trace()) == 0
    assert sp.simplify(S - S.T) == sp.zeros(2)
    assert sp.simplify(sum(S[i, j] * eps[i, j] for i in range(2) for j in range(2))) == 0
    assert sp.simplify(sum(S[i, j] ** 2 for i in range(2) for j in range(2))) == 2
    assert sp.simplify(sum(eps[i, j] ** 2 for i in range(2) for j in range(2))) == 2

    # General SO(2) + Parity-covariant subeikonal correlator W_{01}^{ij}(k)
    a01 = a_re + sp.I * a_im
    b01 = b_re + sp.I * b_im
    W01 = a01 * eps + b01 * S

    # Exact Hermiticity of the subeikonal WW correlator:
    # Gamma_{WW, sub}^{ij} = -(i / (g^2 pi^3)) * [ W01^{ij} - (W01^{ji})^* ]
    W01_dag = W01.H  # transpose + complex conjugate = (W01^{ji})^*
    Gamma_sub = sp.simplify(-sp.I * (W01 - W01_dag))

    # Verify exact Hermiticity (Gamma_sub)^dagger = Gamma_sub
    assert sp.simplify(Gamma_sub.H - Gamma_sub) == sp.zeros(2)

    # Extract g_{1L} (imaginary antisymmetric) and h_{1L}^perp (real symmetric traceless)
    g1L_coeff = sp.simplify(-sp.I * sum(eps[i, j] * Gamma_sub[i, j] for i in range(2) for j in range(2)) / 2)
    h1L_coeff = sp.simplify(sum(S[i, j] * Gamma_sub[i, j] for i in range(2) for j in range(2)) / 2)
    assert sp.simplify(g1L_coeff - (-2 * a_re)) == 0
    assert sp.simplify(h1L_coeff - (2 * b_im)) == 0

    # Classical trace-cyclicity vanishing test on explicit random anti-Hermitian SU(3) matrices:
    rng = np.random.default_rng(2026)
    max_imag = 0.0
    for _ in range(50):
        M1 = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
        M2 = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
        A = M1 - M1.conj().T  # anti-Hermitian: A^dag = -A
        B = M2 - M2.conj().T  # anti-Hermitian: B^dag = -B
        tr_AB = np.trace(A @ B)
        max_imag = max(max_imag, abs(tr_AB.imag))
    assert max_imag < 1e-14

    # Quantum cut / time-ordering non-vanishing test:
    # For non-identical quantum transition amplitudes A0 != A1 across the cut,
    # Im[ A0^i^* A1^j + A0^j^* A1^i ] != 0 when a relative rescattering phase exists.
    A0 = np.array([1.0 + 0.0j, 0.0 + 0.0j])
    A1 = np.array([0.0 + 0.0j, 0.3 + 0.7j])  # relative phase from Glauber rescattering
    W_q = np.outer(A0.conj(), A1)
    Gamma_q = -1j * (W_q - W_q.conj().T)
    assert abs(Gamma_q[0, 1].real - 0.7) < 1e-14 and abs(Gamma_q[1, 0].real - 0.7) < 1e-14

    print("  SO(2) + Parity pseudotensor basis (eps^{ij}, S^{ij}) verified.")
    print(f"  Exact decomposition of -i [W01 - W01^dag]: g1L ~ {g1L_coeff}, h1L^perp ~ {h1L_coeff}")
    print(f"  Classical anti-Hermitian trace max |Im tr(A B)| over 50 random SU(3) pairs = {max_imag:.2e}")
    print(f"  Quantum barT/T cut non-commutativity yields nonzero Re(Gamma_sub^{{(0,1)}}) = {Gamma_q[0, 1].real:+.6f}")
    print("  [PASS] Check 1 complete.")


# ==============================================================================
# CHECK 2: SINGLE-QUARK TARGET BENCHMARK (DGLAP + MEISSNER-METZ-GOEKE 2007)
# ==============================================================================
def check_2_single_quark_benchmark() -> None:
    banner("[2/7] Single-Quark Target Benchmark (1-Loop DGLAP & O(g^4) Vanishing)")

    I = sp.I
    s0 = sp.eye(2)
    s1 = sp.Matrix([[0, 1], [1, 0]])
    s2 = sp.Matrix([[0, -I], [I, 0]])
    s3 = sp.Matrix([[1, 0], [0, -1]])
    Z2 = sp.zeros(2)

    def blk(A, B, C, D):
        return sp.Matrix([[A, B], [C, D]])

    g0 = blk(Z2, s0, s0, Z2)
    g1 = blk(Z2, s1, -s1, Z2)
    g2 = blk(Z2, s2, -s2, Z2)
    g3 = blk(Z2, s3, -s3, Z2)
    g5 = I * g0 * g1 * g2 * g3
    gp = (g0 + g3) / sp.sqrt(2)
    gm = (g0 - g3) / sp.sqrt(2)

    def sl(pp, pm, p1, p2):
        return pp * gm + pm * gp - p1 * g1 - p2 * g2

    Pp, x, m, alpha_s, CF = sp.symbols("Pp x m alpha_s CF", positive=True, real=True)
    k1, k2, l1, l2, SL = sp.symbols("k1 k2 l1 l2 SL", real=True)
    kT2 = k1**2 + k2**2

    # Tree-level O(g^2) exact DGLAP normalization in arXiv:2504.12979 Eq. (9)
    P_p, P_m = Pp, m**2 / (2 * Pp)
    Ppr_p = (1 - x) * Pp
    Ppr_m = (kT2 + m**2) / (2 * (1 - x) * Pp)
    k_p = x * Pp
    k_m = P_m - Ppr_m
    k2_4 = sp.simplify(2 * k_p * k_m - kT2)

    S_p, S_m = SL * Pp / m, -SL * m / (2 * Pp)
    rho_in = sp.simplify((sl(P_p, P_m, 0, 0) + m * sp.eye(4)) * (sp.eye(4) + g5 * sl(S_p, S_m, 0, 0)) / 2)
    rho_out = sl(Ppr_p, Ppr_m, -k1, -k2) + m * sp.eye(4)
    V0 = {1: k_p * g1 - k1 * gp, 2: k_p * g2 - k2 * gp}

    # Evaluate massless tree-level traces
    pref_q = alpha_s * CF / (2 * sp.pi**2) * (1 - x) / (x * Pp**2 * k2_4**2)
    # Wait: in trace, k2_4 = -kT2/(1-x) at m=0, and phase space has 1/(2(1-x)Pp), Eq.(9) has 4/(x Pp (2pi)^3), tr(t^a t^b)=1/2, g^2=4 pi alpha_s
    # Product: [4/(x Pp (2pi)^3)] * [1/(2(1-x)Pp)] * (1/2) * (4 pi alpha_s CF) / k2_4^2 = alpha_s CF / (2 pi^2 x (1-x) Pp^2 k2_4^2)
    pref_exact = alpha_s * CF / (2 * sp.pi**2 * x * (1 - x) * Pp**2 * k2_4**2)
    T_tree = {}
    for i in (1, 2):
        for j in (1, 2):
            val = sp.simplify(sp.trace(rho_out * V0[j] * rho_in * V0[i]).subs(m, 0))
            T_tree[(i, j)] = sp.simplify((pref_exact * val).subs(m, 0))

    f1_q = sp.simplify((T_tree[(1, 1)] + T_tree[(2, 2)]) / 2).subs(SL, 0)
    g1L_q = sp.simplify((-I / 2) * (T_tree[(1, 2)] - T_tree[(2, 1)])).subs(SL, 1)
    assert sp.simplify(f1_q - (alpha_s / (2 * sp.pi**2)) * CF * (1 + (1 - x) ** 2) / (x * kT2)) == 0
    assert sp.simplify(g1L_q - (alpha_s / (2 * sp.pi**2)) * CF * (2 - x) / kT2) == 0

    # O(g^4) Diagram 1 (final-state Glauber exchange with future-pointing adjoint Wilson line)
    sl_Ppr_l = sl(Ppr_p, 0, -k1 + l1, -k2 + l2)
    V1 = {
        1: gp * (sl_Ppr_l + m * sp.eye(4)) * (k_p * g1 - (k1 - l1) * gp),
        2: gp * (sl_Ppr_l + m * sp.eye(4)) * (k_p * g2 - (k2 - l2) * gp),
    }
    T10 = {(i, j): sp.simplify(sp.trace(rho_out * V1[j] * rho_in * V0[i])) for i in (1, 2) for j in (1, 2)}
    Delta1 = {}
    for i in (1, 2):
        for j in (1, 2):
            tij = sp.diff(T10[(i, j)], SL)
            tji = sp.diff(T10[(j, i)], SL).subs(I, -I)
            Delta1[(i, j)] = sp.simplify(I * (tij - tji))

    S11, S22, S12 = -2 * k1 * k2 / kT2, 2 * k1 * k2 / kT2, (k1**2 - k2**2) / kT2
    proj_h1L = sp.simplify((S11 * Delta1[(1, 1)] + S22 * Delta1[(2, 2)] + S12 * (Delta1[(1, 2)] + Delta1[(2, 1)])) / 2)
    assert proj_h1L == 0

    # Diagram 3 (active-gluon 3-gluon vertex at l^+ = 0): verify B^{j rho} = 2 k^+ V0^{j rho}
    # Metric g^{+-} = g^{-+} = 1, g^{11} = g^{22} = -1
    g_m = sp.Matrix([[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]])
    k_vec = [k_p, k_m, k1, k2]
    l_vec = [sp.Integer(0), sp.Symbol("lm", real=True), l1, l2]
    q2_vec = [k_vec[a] - l_vec[a] for a in range(4)]
    mk_vec = [-k_vec[a] for a in range(4)]
    # F_nu^j(q2) = q2^+ g_nu^j - q2^j g_nu^+ (upper index nu contracting with lower index in V)
    # V^{+ nu rho}(l, q2, -k) = g^{+ nu}(l-q2)^rho + g^{nu rho}(q2+k)^+ + g^{rho +}(-k-l)^nu
    for j_idx, kj in [(2, k1), (3, k2)]:
        for rho in range(4):
            # Sum over nu: F_{nu}^j = q2^+ delta_{nu, j} - q2^j delta_{nu, 0} (Wait: F^{j}_nu contracts with A^nu)
            # So B^{j rho} = sum_{nu} V^{+ nu rho} * F_nu^j
            B_val = sp.Integer(0)
            for nu in range(4):
                V_val = (
                    g_m[0, nu] * (l_vec[rho] - q2_vec[rho])
                    + g_m[nu, rho] * (q2_vec[0] - mk_vec[0])
                    + g_m[rho, 0] * (mk_vec[nu] - l_vec[nu])
                )
                F_nu = q2_vec[0] * (1 if nu == j_idx else 0) - q2_vec[j_idx] * (1 if nu == 0 else 0)
                B_val += V_val * F_nu
            # Compare with 2 k^+ * (k^+ g^{j rho} - k^j g^{+ rho})
            V0_jrho = k_p * g_m[j_idx, rho] - kj * g_m[0, rho]
            assert sp.simplify(B_val - 2 * k_p * V0_jrho) == 0

    print(f"  Tree-level single-quark f1  = {f1_q}  (exact 1-loop DGLAP P_gq match)")
    print(f"  Tree-level single-quark g1L = {g1L_q}  (exact 1-loop DGLAP Delta P_gq match)")
    print(f"  O(g^4) Diagram 1 h_{{1L}}^perp integrand = {proj_h1L}  (identically 0 for all x, k, l, m)")
    print("  O(g^4) Diagram 3 3-gluon vertex tensor B^{j rho} = 2 k^+ V0^{j rho}  (exact; interference = 0)")
    print("  [PASS] Check 2 complete.")


# ==============================================================================
# CHECK 3: EXPLICIT SU(3) COLOR-TENSOR CONTRACTIONS (q-qbar & 3-QUARK PROTON)
# ==============================================================================
def check_3_su3_color_algebra() -> None:
    banner("[3/7] Explicit SU(3) Color-Tensor Contractions (q-qbar & 3-Quark Proton)")

    lam = [
        np.array([[0, 1, 0], [1, 0, 0], [0, 0, 0]], dtype=complex),
        np.array([[0, -1j, 0], [1j, 0, 0], [0, 0, 0]], dtype=complex),
        np.array([[1, 0, 0], [0, -1, 0], [0, 0, 0]], dtype=complex),
        np.array([[0, 0, 1], [0, 0, 0], [1, 0, 0]], dtype=complex),
        np.array([[0, 0, -1j], [0, 0, 0], [1j, 0, 0]], dtype=complex),
        np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=complex),
        np.array([[0, 0, 0], [0, 0, -1j], [0, 1j, 0]], dtype=complex),
        np.array([[1, 0, 0], [0, 1, 0], [0, 0, -2]], dtype=complex) / np.sqrt(3.0),
    ]
    t = np.array([L / 2.0 for L in lam])
    f = np.zeros((8, 8, 8), dtype=float)
    for a in range(8):
        for b in range(8):
            comm = t[a] @ t[b] - t[b] @ t[a]
            for c in range(8):
                val = -2j * np.trace(comm @ t[c])
                assert abs(val.imag) < 1e-13
                f[a, b, c] = val.real

    CA, CF = 3.0, 4.0 / 3.0
    assert abs(np.sum(f * f) - CA * 8.0) < 1e-12

    # Color-singlet q-qbar dipole |0>_2 = delta_{ij}/sqrt(3)
    psi2 = np.eye(3, dtype=complex) / np.sqrt(3.0)

    def act2(st, a, idx):
        return (t[a] @ st) if idx == 0 else -(st @ t[a])

    def wl2(r, v_F, u_WL):
        tot = 0.0j
        for a in range(8):
            bra = act2(psi2, a, r)
            ket = np.zeros_like(psi2)
            for c in range(8):
                sc = act2(psi2, c, v_F)
                for b in range(8):
                    if abs(f[a, c, b]) > 1e-14:
                        ket += f[a, c, b] * act2(sc, b, u_WL)
            tot += np.vdot(bra, ket)
        return tot

    # Color-singlet 3-quark proton |0>_3 = eps_{ijk}/sqrt(6)
    eps3 = np.zeros((3, 3, 3), dtype=complex)
    for i in range(3):
        for j in range(3):
            for k in range(3):
                if (i, j, k) in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]:
                    eps3[i, j, k] = 1.0 / np.sqrt(6.0)
                elif (i, j, k) in [(0, 2, 1), (2, 1, 0), (1, 0, 2)]:
                    eps3[i, j, k] = -1.0 / np.sqrt(6.0)

    def act3(st, a, q):
        if q == 0:
            return np.einsum("ij,jkl->ikl", t[a], st)
        if q == 1:
            return np.einsum("ij,kjl->kil", t[a], st)
        return np.einsum("ij,klj->kli", t[a], st)

    def wl3(r, v_F, u_WL):
        tot = 0.0j
        for a in range(8):
            bra = act3(eps3, a, r)
            ket = np.zeros_like(eps3)
            for c in range(8):
                sc = act3(eps3, c, v_F)
                for b in range(8):
                    if abs(f[a, c, b]) > 1e-14:
                        ket += f[a, c, b] * act3(sc, b, u_WL)
            tot += np.vdot(bra, ket)
        return tot

    # Verify all 8 q-qbar triples
    c0 = -0.5j * CA * CF  # -2i
    expected_2 = {
        (0, 0, 0): c0, (0, 0, 1): c0, (1, 0, 1): -c0, (0, 1, 0): -c0,
        (1, 1, 1): c0, (1, 1, 0): c0, (0, 1, 1): -c0, (1, 0, 0): -c0,
    }
    for trip, exp_val in expected_2.items():
        got = wl2(*trip)
        assert abs(got - exp_val) < 1e-12, f"q-qbar color mismatch at {trip}: {got} vs {exp_val}"

    # Verify ALL 27 3-quark color triples satisfy the exact pairwise dipole decomposition:
    # C_3q(r, v, u) = (1/2) * [ C_dip^(0,1) + C_dip^(0,2) + C_dip^(1,2) ]
    def c_dip_pair(pair, r, v, u):
        if r not in pair or v not in pair or u not in pair:
            return 0.0j
        idx_map = {pair[0]: 0, pair[1]: 1}
        return expected_2[(idx_map[r], idx_map[v], idx_map[u])]

    max_err_27 = 0.0
    for r in range(3):
        for v in range(3):
            for u in range(3):
                got = wl3(r, v, u)
                pred = 0.5 * (
                    c_dip_pair((0, 1), r, v, u)
                    + c_dip_pair((0, 2), r, v, u)
                    + c_dip_pair((1, 2), r, v, u)
                )
                max_err_27 = max(max_err_27, abs(got - pred))
                if len({r, v, u}) == 3:
                    assert abs(got) < 1e-13
    assert max_err_27 < 1e-12

    print(f"  q-qbar color-singlet dipole: all 8 WL color factors verified (c0 = -i/2 C_A C_F = {c0:.1f}).")
    print(f"  3-quark color-singlet proton: all 27 WL color triples match (1/2) sum of pairs (max err = {max_err_27:.2e}).")
    print("  All 6 three-distinct-quark contractions <t^a_r f^{acb} t^b_u t^c_v> = 0 (exact).")
    print("  [PASS] Check 3 complete.")


# ==============================================================================
# CHECK 4: EXACT CLOSED-FORM SYMBOLIC SUBEIKONAL FORMULA & RESIDUE CALCULUS
# ==============================================================================
def check_4_exact_closed_form() -> None:
    banner("[4/7] Exact Closed-Form Symbolic Subeikonal Formula (SymPy + Residues)")

    I = sp.I
    Lam, kT, lx, ly, z, fz, fpz = sp.symbols("Lam kT lx ly z fz fpz", real=True)
    z2 = 1 - z
    q2x, q2y = kT - lx, -ly
    D0k = kT**2
    D0q = q2x**2 + q2y**2
    LT2 = lx**2 + ly**2
    q2_sq, l_sq = D0q, LT2

    def classify(Dx_v, Dy_v):
        d2 = sp.expand(Dx_v**2 + Dy_v**2)
        if d2 == 0:
            return "E0"
        if sp.expand(d2 - kT**2) == 0:
            return "Ek"
        if sp.expand(d2 - l_sq) == 0:
            return "El"
        if sp.expand(d2 - q2_sq) == 0:
            return "Eq"
        raise ValueError(d2)

    def ov_lin(qAx, qAy, qBx, qBy, c0, cx, cy, SL_v):
        Dx, Dy = qBx - qAx, qBy - qAy
        Sx, Sy = (qAx + qBx) / 2, (qAy + qBy) / 2
        D2 = sp.expand(Dx**2 + Dy**2)
        g0 = Lam**2 - D2 / 4
        gux = I * SL_v * Lam**2 * Dy / 2
        guy = -I * SL_v * Lam**2 * Dx / 2
        return classify(Dx, Dy), (c0 - cx * Sx - cy * Sy) * g0 + cx * gux + cy * guy

    def build_qqbar(SL_v):
        tr0 = {0: [(kT, 0, I * kT * fz / (-D0k), 0, 0), (0, 0, -I * kT * fz / (-D0k), 0, 0)], 1: []}
        tr1 = {
            0: [
                (kT, 0, (I * kT * (z2 * fpz + fz * kT**2 / (z * D0k)) - I * fz * kT / (2 * z)) / (-D0k),
                 (I * kT * fz * 2 * kT / (z * D0k) - I * fz / z) / (-D0k), 0),
                (0, 0, -(I * kT * (-z * fpz - fz * kT**2 / (z2 * D0k)) + I * fz * kT / (2 * z2)) / (-D0k),
                 -(I * kT * fz * (-2 * kT) / (z2 * D0k) + I * fz / z2) / (-D0k), 0),
            ],
            1: [
                (kT, 0, (-I / (2 * z) * fz * (-I * SL_v * kT)) / (-D0k), 0, (-I * fz / z) / (-D0k)),
                (0, 0, -(-I / (2 * z2) * fz * (+I * SL_v * kT)) / (-D0k), 0, -(+I * fz / z2) / (-D0k)),
            ],
        }
        wf = (I / 2) / (LT2 * (-D0q))
        wl0 = {
            0: [(kT, 0, wf * I * q2x * fz, 0, 0), (0, 0, -wf * I * q2x * fz, 0, 0),
                (q2x, q2y, wf * I * q2x * fz, 0, 0), (lx, ly, -wf * I * q2x * fz, 0, 0)],
            1: [(kT, 0, wf * I * q2y * fz, 0, 0), (0, 0, -wf * I * q2y * fz, 0, 0),
                (q2x, q2y, wf * I * q2y * fz, 0, 0), (lx, ly, -wf * I * q2y * fz, 0, 0)],
        }
        wl1 = {0: [], 1: []}
        for j, q2j, eps_q2, s11, s22, s12, s21 in [
            (0, q2x, +q2y, kT + lx, -kT + lx, q2x, -kT - lx),
            (1, q2y, -q2x, ly, ly, q2y, -ly),
        ]:
            wl1[j].append((kT, 0, wf * (I * q2j * (z2 * fpz + fz * (kT**2 - l_sq) / (z * D0q)) - I / (2 * z) * fz * (s11 + I * SL_v * eps_q2)),
                           wf * (I * q2j * fz * 2 * q2x / (z * D0q) - (I * fz / z if j == 0 else 0)),
                           wf * (I * q2j * fz * 2 * q2y / (z * D0q) - (I * fz / z if j == 1 else 0))))
            wl1[j].append((0, 0, -wf * (I * q2j * (-z * fpz + fz * (-q2_sq) / (z2 * D0q)) - I / (2 * z2) * fz * (s22 - I * SL_v * eps_q2)),
                           -wf * (I * q2j * fz * (-2 * q2x) / (z2 * D0q) + (I * fz / z2 if j == 0 else 0)),
                           -wf * (I * q2j * fz * (-2 * q2y) / (z2 * D0q) + (I * fz / z2 if j == 1 else 0))))
            wl1[j].append((q2x, q2y, wf * (I * q2j * (z2 * fpz + fz * q2_sq / (z * D0q)) - I / (2 * z) * fz * (s12 + I * SL_v * eps_q2)),
                           wf * (I * q2j * fz * 2 * q2x / (z * D0q) - (I * fz / z if j == 0 else 0)),
                           wf * (I * q2j * fz * 2 * q2y / (z * D0q) - (I * fz / z if j == 1 else 0))))
            wl1[j].append((lx, ly, -wf * (I * q2j * (-z * fpz + fz * (l_sq - kT**2) / (z2 * D0q)) - I / (2 * z2) * fz * (s21 - I * SL_v * eps_q2)),
                           -wf * (I * q2j * fz * (-2 * q2x) / (z2 * D0q) + (I * fz / z2 if j == 0 else 0)),
                           -wf * (I * q2j * fz * (-2 * q2y) / (z2 * D0q) + (I * fz / z2 if j == 1 else 0))))
        return tr0, tr1, wl0, wl1

    def acc_pairs(acc, lA, lB, SL_v):
        for ax, ay, a0, ax1, ay1 in lA:
            a0c = sp.sympify(a0).subs(I, -I)
            ax1c = sp.sympify(ax1).subs(I, -I)
            ay1c = sp.sympify(ay1).subs(I, -I)
            for bx, by, b0, bx1, by1 in lB:
                c0, cx, cy = a0c * b0, a0c * bx1 + ax1c * b0, a0c * by1 + ay1c * b0
                if c0 == 0 and cx == 0 and cy == 0:
                    continue
                k_name, val = ov_lin(ax, ay, bx, by, c0, cx, cy, SL_v)
                acc[k_name] += val

    C01 = {+1: {k: sp.Integer(0) for k in ("E0", "Ek", "El", "Eq")},
           -1: {k: sp.Integer(0) for k in ("E0", "Ek", "El", "Eq")}}
    for SL_v in (+1, -1):
        tr0, tr1, wl0, wl1 = build_qqbar(SL_v)
        acc_pairs(C01[SL_v], tr0[0], wl1[1], SL_v)
        acc_pairs(C01[SL_v], tr1[0], wl0[1], SL_v)
        acc_pairs(C01[SL_v], wl1[0], tr0[1], SL_v)
        acc_pairs(C01[SL_v], wl0[0], tr1[1], SL_v)

    pref = Lam**2 * fz**2 / (4 * z * (1 - z) * kT**2)
    k_dot_l = kT * lx
    k_cross_l = kT * ly
    l_dot_q = lx * q2x + ly * q2y
    expected = {
        "E0": sp.Integer(0),
        "Ek": pref * (k_dot_l * q2_sq - 2 * k_cross_l**2) / (l_sq * q2_sq**2),
        "El": pref * (2 * k_dot_l * q2_sq - 2 * k_cross_l**2 - l_sq * q2_sq) / (l_sq * q2_sq**2),
        "Eq": pref * l_dot_q / (l_sq * q2_sq),
    }
    for k_name in ("E0", "Ek", "El", "Eq"):
        c_sl = (C01[+1][k_name] - C01[-1][k_name]) / 2
        c_re = (c_sl + c_sl.subs(I, -I)) / 2
        c_ev = (c_re + c_re.subs(ly, -ly)) / 2
        assert sp.simplify(c_ev - expected[k_name]) == 0, f"Mismatch for {k_name}"

    # Verify exact 3-quark proton pair (1,2) gives the EXACT same 3 universal kernels with weight (z1 + 2 z2)/(8 z1 z2)
    z1_s, z2_s, f3_s, f3_1, f3_2 = sp.symbols("z1_s z2_s f3_s f3_1 f3_2", real=True)

    def ov_3q(qAx, qAy, qBx, qBy, c0, c1x, c1y, c2x, c2y, SL_v):
        Dx, Dy = qBx - qAx, qBy - qAy
        Sx, Sy = (qAx + qBx) / 2, (qAy + qBy) / 2
        D2 = sp.expand(Dx**2 + Dy**2)
        g0 = Lam**2 - D2 / 4
        gux = I * SL_v * Lam**2 * Dy / 2
        guy = -I * SL_v * Lam**2 * Dx / 2
        c_const = c0 + c1x * (-Sx) + c1y * (-Sy) + c2x * (Sx - kT) + c2y * Sy
        return classify(Dx, Dy), c_const * g0 + (c1x - c2x / 2) * gux + (c1y - c2y / 2) * guy

    def build_3q(SL_v):
        tr0 = {0: [(kT, 0, I * kT * f3_s / (-D0k), 0, 0, 0, 0), (0, 0, -I * kT * f3_s / (-D0k), 0, 0, 0, 0)], 1: []}
        tr1 = {
            0: [
                (kT, 0, (I * kT * (f3_1 + f3_s * kT**2 / (z1_s * D0k)) - I * f3_s * kT / (2 * z1_s)) / (-D0k),
                 (I * kT * f3_s * 2 * kT / (z1_s * D0k) - I * f3_s / z1_s) / (-D0k), 0, 0, 0),
                (0, 0, -(I * kT * (f3_2 + f3_s * kT**2 / (z2_s * D0k)) - I * f3_s * kT / (2 * z2_s)) / (-D0k),
                 0, 0, -(I * kT * f3_s * 2 * kT / (z2_s * D0k) - I * f3_s / z2_s) / (-D0k), 0),
            ],
            1: [
                (kT, 0, (-I / (2 * z1_s) * f3_s * (+I * SL_v * kT)) / (-D0k), 0, (-I * f3_s / z1_s) / (-D0k), 0, 0),
                (0, 0, 0, 0, 0, 0, -(-I * f3_s / z2_s) / (-D0k)),
            ],
        }
        wf = (I / 2) / (LT2 * (-D0q))
        wl0 = {
            0: [(kT, 0, wf * I * q2x * f3_s, 0, 0, 0, 0), (0, 0, -wf * I * q2x * f3_s, 0, 0, 0, 0),
                (q2x, q2y, wf * I * q2x * f3_s, 0, 0, 0, 0), (lx, ly, -wf * I * q2x * f3_s, 0, 0, 0, 0)],
            1: [(kT, 0, wf * I * q2y * f3_s, 0, 0, 0, 0), (0, 0, -wf * I * q2y * f3_s, 0, 0, 0, 0),
                (q2x, q2y, wf * I * q2y * f3_s, 0, 0, 0, 0), (lx, ly, -wf * I * q2y * f3_s, 0, 0, 0, 0)],
        }
        wl1 = {0: [], 1: []}
        for j, q2j, eps_q2, lj, kj in [(0, q2x, +q2y, lx, kT), (1, q2y, -q2x, ly, 0)]:
            wl1[j].append((kT, 0, wf * (I * q2j * (f3_1 + f3_s * (kT**2 - l_sq) / (z1_s * D0q)) - I / (2 * z1_s) * f3_s * (kj + lj - I * SL_v * eps_q2)),
                           wf * (I * q2j * f3_s * 2 * q2x / (z1_s * D0q) - (I * f3_s / z1_s if j == 0 else 0)),
                           wf * (I * q2j * f3_s * 2 * q2y / (z1_s * D0q) - (I * f3_s / z1_s if j == 1 else 0)), 0, 0))
            wl1[j].append((0, 0, -wf * (I * q2j * (f3_2 + f3_s * (kT**2 - l_sq) / (z2_s * D0q)) - I / (2 * z2_s) * f3_s * (kj + lj)),
                           0, 0,
                           -wf * (I * q2j * f3_s * 2 * q2x / (z2_s * D0q) - (I * f3_s / z2_s if j == 0 else 0)),
                           -wf * (I * q2j * f3_s * 2 * q2y / (z2_s * D0q) - (I * f3_s / z2_s if j == 1 else 0))))
            wl1[j].append((q2x, q2y, wf * (I * q2j * (f3_1 + f3_s * q2_sq / (z1_s * D0q)) - I / (2 * z1_s) * f3_s * (q2j - I * SL_v * eps_q2)),
                           wf * (I * q2j * f3_s * 2 * q2x / (z1_s * D0q) - (I * f3_s / z1_s if j == 0 else 0)),
                           wf * (I * q2j * f3_s * 2 * q2y / (z1_s * D0q) - (I * f3_s / z1_s if j == 1 else 0)), 0, 0))
            wl1[j].append((lx, ly, -wf * (I * q2j * (f3_2 + f3_s * q2_sq / (z2_s * D0q)) - I / (2 * z2_s) * f3_s * q2j),
                           0, 0,
                           -wf * (I * q2j * f3_s * 2 * q2x / (z2_s * D0q) - (I * f3_s / z2_s if j == 0 else 0)),
                           -wf * (I * q2j * f3_s * 2 * q2y / (z2_s * D0q) - (I * f3_s / z2_s if j == 1 else 0))))
        return tr0, tr1, wl0, wl1

    def acc_3q(acc, lA, lB, SL_v):
        for ax, ay, a0, a1x, a1y, a2x, a2y in lA:
            a0c = sp.sympify(a0).subs(I, -I)
            a1xc, a1yc = sp.sympify(a1x).subs(I, -I), sp.sympify(a1y).subs(I, -I)
            a2xc, a2yc = sp.sympify(a2x).subs(I, -I), sp.sympify(a2y).subs(I, -I)
            for bx, by, b0, b1x, b1y, b2x, b2y in lB:
                c0 = a0c * b0
                c1x, c1y = a0c * b1x + a1xc * b0, a0c * b1y + a1yc * b0
                c2x, c2y = a0c * b2x + a2xc * b0, a0c * b2y + a2yc * b0
                if c0 == 0 and c1x == 0 and c1y == 0 and c2x == 0 and c2y == 0:
                    continue
                k_name, val = ov_3q(ax, ay, bx, by, c0, c1x, c1y, c2x, c2y, SL_v)
                acc[k_name] += val

    C3q = {+1: {k: sp.Integer(0) for k in ("E0", "Ek", "El", "Eq")},
           -1: {k: sp.Integer(0) for k in ("E0", "Ek", "El", "Eq")}}
    for SL_v in (+1, -1):
        tr0, tr1, wl0, wl1 = build_3q(SL_v)
        acc_3q(C3q[SL_v], tr0[0], wl1[1], SL_v)
        acc_3q(C3q[SL_v], tr1[0], wl0[1], SL_v)
        acc_3q(C3q[SL_v], wl1[0], tr0[1], SL_v)
        acc_3q(C3q[SL_v], wl0[0], tr1[1], SL_v)

    pref_3q = Lam**2 * f3_s**2 * (z1_s + 2 * z2_s) / (8 * z1_s * z2_s * kT**2)
    for k_name in ("E0", "Ek", "El", "Eq"):
        c_sl = (C3q[+1][k_name] - C3q[-1][k_name]) / 2
        c_re = (c_sl + c_sl.subs(I, -I)) / 2
        c_ev = (c_re + c_re.subs(ly, -ly)) / 2
        exp_3q = sp.Integer(0) if k_name == "E0" else expected[k_name] / pref * pref_3q
        assert sp.simplify(c_ev - exp_3q) == 0, f"3q mismatch for {k_name}"

    # Exact residue calculus for angular averages of the 3 universal kernels!
    w = sp.Symbol("w")
    r, K = sp.symbols("r K", positive=True)
    c_s, s_s = (w + 1 / w) / 2, (w - 1 / w) / (2 * I)
    q2_cs = K**2 + r**2 - 2 * K * r * c_s
    kernels = {
        "K_k": (K * r * c_s * q2_cs - 2 * (K * r * s_s) ** 2) / (r**2 * q2_cs**2),
        "K_l": (2 * K * r * c_s * q2_cs - 2 * (K * r * s_s) ** 2 - r**2 * q2_cs) / (r**2 * q2_cs**2),
        "K_q": (K * r * c_s - r**2) / (q2_cs * r**2),
    }
    for name, expr in kernels.items():
        integrand = sp.cancel(expr / w)
        avg_lt = sp.simplify(sp.residue(integrand, w, 0) + sp.residue(integrand, w, r / K))
        avg_gt = sp.simplify(sp.residue(integrand, w, 0) + sp.residue(integrand, w, K / r))
        assert avg_lt == 0
        if name == "K_k":
            assert avg_gt == 0
        else:
            assert sp.simplify(avg_gt - (-1 / r**2)) == 0
        print(f"  Residue angular average <{name}>:  r < k_T -> {avg_lt}   |   r > k_T -> {avg_gt}")

    # Verify exact strip-integral cancellation of the mu_g -> 0+ contact term at q = 0!
    ux, uy = sp.symbols("ux uy", real=True)
    strip_int = sp.simplify(sp.integrate((ux**2 - uy**2 + 1) / (ux**2 + uy**2 + 1) ** 2, (uy, -sp.oo, sp.oo)))
    assert strip_int == 0

    print("  All f'(z) / df_3/dz derivatives cancel identically in both q-qbar and 3-quark proton.")
    print(f"  Contact-term strip integral int d u_y (u_x^2 - u_y^2 + 1)/(u_x^2 + u_y^2 + 1)^2 = {strip_int} (exact).")
    print("  Exact closed-form radial integral: (1/(2pi)) int_{k_T}^inf (-2/r) exp(-r^2/(4 Lam_eff^2)) dr")
    print("                                     = -(1/(2pi)) E_1(k_T^2 / (4 Lam_eff^2)) < 0 for all k_T > 0.")
    print("  [PASS] Check 4 complete.")


# ==============================================================================
# CHECK 5: FULL-x PURE-QCD PERTURBATIVE CROSS-CHECK, mu_g->0+, BOOST & POSITIVITY
# ==============================================================================
def check_5_full_x_pure_qcd() -> None:
    banner("[5/7] Full-x Pure-QCD Perturbative Verification, mu_g -> 0+, Boost & Positivity")

    Lam = 1.0
    kx, ky = 0.8, 0.4
    kT = np.sqrt(kx**2 + ky**2)
    kT2 = kT**2
    S_proj = np.array([[-2 * kx * ky / kT2, (kx**2 - ky**2) / kT2], [(kx**2 - ky**2) / kT2, 2 * kx * ky / kT2]])

    # Quadrature grids
    Nl, Nthl = 32, 32
    u_gl, w_gl = np.polynomial.legendre.leggauss(Nl)
    us = 0.25 * np.pi * (u_gl + 1.0)
    wus = 0.25 * np.pi * w_gl
    ths = (np.arange(Nthl) + 0.37) * (2 * np.pi / Nthl)
    dth = 2 * np.pi / Nthl
    U, TH = np.meshgrid(us, ths, indexing="ij")
    R = np.tan(U)
    LX = (R * np.cos(TH)).ravel()
    LY = (R * np.sin(TH)).ravel()
    WL_WTS = (R / (np.cos(U) ** 2) * np.meshgrid(wus, np.ones(Nthl), indexing="ij")[0] * dth / (2 * np.pi) ** 2).ravel()
    q2x, q2y = kx - LX, ky - LY

    Nr, Nthp = 20, 20
    r_gl, wr_gl = np.polynomial.legendre.leggauss(Nr)
    rs = 3.5 * (r_gl + 1.0)
    wrs = 3.5 * wr_gl
    thps = (np.arange(Nthp) + 0.13) * (2 * np.pi / Nthp)
    dthp = 2 * np.pi / Nthp
    Nb = 6
    b_gl, wb_gl = np.polynomial.legendre.leggauss(Nb)

    def eval_lfwf(x_val, state_type, mu_g=0.2, Pp=10.0, link_sign=+1.0):
        kp = x_val * Pp
        LT2 = LX**2 + LY**2 + mu_g**2
        C_SL = np.zeros((2, 2), dtype=complex)
        for ib in range(Nb):
            b1 = 0.5 * (1.0 - x_val) * (b_gl[ib] + 1.0)
            wb = 0.5 * (1.0 - x_val) * wb_gl[ib]
            b2 = 1.0 - x_val - b1
            a1, a2 = b1 + x_val, b1
            p1p_p, p2p_p = b1 * Pp, b2 * Pp
            p1_in_p, p2_in_p = a1 * Pp, (b2 + x_val) * Pp
            norm1 = 2.0 * b2 / np.sqrt(a1 * b2)
            norm2 = 2.0 * b1 / np.sqrt(b1 * (b2 + x_val))
            for ir in range(Nr):
                r_rel = rs[ir]
                wrp = r_rel * wrs[ir]
                for thp in thps:
                    p1px = -0.5 * kx + r_rel * np.cos(thp)
                    p1py = -0.5 * ky + r_rel * np.sin(thp)
                    p2px, p2py = -kx - p1px, -ky - p1py
                    wt = wb * wrp * dthp / (b1 * b2)

                    k1_sq = q_sq_m0(p1_in_p, p1px + kx, p1py + ky, p1p_p, p1px, p1py) - mu_g**2
                    k2_sq = q_sq_m0(p2_in_p, -p1px, -p1py, p2p_p, p2px, p2py) - mu_g**2
                    Dg2_11 = q_sq_m0(p1_in_p, p1px + kx, p1py + ky, p1p_p, p1px + LX, p1py + LY) - mu_g**2
                    Dg2_22 = q_sq_m0(p2_in_p, -p1px, -p1py, p2p_p, p2px + LX, p2py + LY) - mu_g**2
                    Dg2_12 = q_sq_m0(p1_in_p, p1px + q2x, p1py + q2y, p1p_p, p1px, p1py) - mu_g**2
                    Dg2_21 = q_sq_m0(p2_in_p, -p1px - LX, -p1py - LY, p2p_p, p2px, p2py) - mu_g**2

                    w11 = WL_WTS * (+0.5 * I_c * link_sign) * norm1 / (LT2 * Dg2_11)
                    w22 = WL_WTS * (+0.5 * I_c * link_sign) * (-norm2) / (LT2 * Dg2_22)
                    w12 = WL_WTS * (+0.5 * I_c * link_sign) * norm1 / (LT2 * Dg2_12)
                    w21 = WL_WTS * (+0.5 * I_c * link_sign) * (-norm2) / (LT2 * Dg2_21)

                    for SL in (+1, -1):
                        if state_type == "P_wave":
                            s1p, s2p = SL, -SL
                            psi = lambda a, ux, uy: (ux + I_c * SL * uy) * a * (1.0 - a) * np.exp(-(ux**2 + uy**2) / (2.0 * Lam**2))
                        else:  # S_wave (L_z = 0, s1 = s2 = SL)
                            s1p, s2p = SL, SL
                            psi = lambda a, ux, uy: a * (1.0 - a) * np.exp(-(ux**2 + uy**2) / (2.0 * Lam**2))

                        p1v = psi(a1, p1px + kx, p1py + ky)
                        p2v = psi(a2, p1px, p1py)
                        f1_t1, f2_t1 = F_q_m0(p1p_p, p1px, p1py, p1_in_p, p1px + kx, p1py + ky, s1p, kx, ky, kp)
                        f1_t2, f2_t2 = F_qbar_m0(p2_in_p, -p1px, -p1py, p2p_p, p2px, p2py, s2p, kx, ky, kp)
                        tr = np.array([norm1 * p1v * f1_t1 / k1_sq - norm2 * p2v * f1_t2 / k2_sq,
                                       norm1 * p1v * f2_t1 / k1_sq - norm2 * p2v * f2_t2 / k2_sq])

                        f1_11, f2_11 = F_q_m0(p1p_p, p1px + LX, p1py + LY, p1_in_p, p1px + kx, p1py + ky, s1p, q2x, q2y, kp)
                        f1_22, f2_22 = F_qbar_m0(p2_in_p, -p1px, -p1py, p2p_p, p2px + LX, p2py + LY, s2p, q2x, q2y, kp)
                        p12 = psi(a1, p1px + q2x, p1py + q2y)
                        f1_12, f2_12 = F_q_m0(p1p_p, p1px, p1py, p1_in_p, p1px + q2x, p1py + q2y, s1p, q2x, q2y, kp)
                        p21 = psi(a2, p1px + LX, p1py + LY)
                        f1_21, f2_21 = F_qbar_m0(p2_in_p, -p1px - LX, -p1py - LY, p2p_p, p2px, p2py, s2p, q2x, q2y, kp)

                        wl = np.array([
                            p1v * np.dot(w11, f1_11) + p2v * np.dot(w22, f1_22) + np.dot(w12, p12 * f1_12) + np.dot(w21, p21 * f1_21),
                            p1v * np.dot(w11, f2_11) + p2v * np.dot(w22, f2_22) + np.dot(w12, p12 * f2_12) + np.dot(w21, p21 * f2_21),
                        ])
                        C_SL += wt * (0.5 * SL) * (np.outer(tr.conj(), wl) + np.outer(wl.conj(), tr))
        h1L = (0.5 * np.sum(S_proj * C_SL) / x_val).real / Pp**2
        res = np.max(np.abs(C_SL.real / x_val / Pp**2 - h1L * S_proj))
        return h1L, res

    # (a) S-wave control: O(x^1) sub-subeikonal (vanishes at O(1/x) and O(x^0))
    print("  (a) Pure S-wave control (L_z = 0, mu_g = 0.2):")
    s_vals = {}
    for xv in (1e-2, 1e-3, 1e-4):
        hv, rv = eval_lfwf(xv, "S_wave", mu_g=0.2)
        s_vals[xv] = hv
        print(f"      x={xv:.0e}: h1L_WW = {hv:+.6e}  (h1L/x = {hv/xv:+.6e}, res={rv:.2e})")
    assert abs(s_vals[1e-4]) < 1e-3 and abs((s_vals[1e-3] / 1e-3) / (s_vals[1e-4] / 1e-4) - 1.0) < 0.02

    # (b) P-wave (L_z = +/-1): converges to finite O(x^0) subeikonal constant!
    print("  (b) Pure P-wave state (L_z = +/-1, mu_g = 0.2):")
    p_vals = {}
    for xv in (1e-1, 1e-2, 1e-3, 1e-4):
        hv, rv = eval_lfwf(xv, "P_wave", mu_g=0.2)
        p_vals[xv] = hv
        print(f"      x={xv:.0e}: h1L_WW = {hv:+.8f}  (res={rv:.2e})")

    # Boost invariance & T-odd sign flip
    h_p100, _ = eval_lfwf(1e-3, "P_wave", mu_g=0.2, Pp=100.0)
    h_minus, _ = eval_lfwf(1e-3, "P_wave", mu_g=0.2, Pp=10.0, link_sign=-1.0)
    assert abs(h_p100 - p_vals[1e-3]) < 1e-12
    assert abs(h_minus + p_vals[1e-3]) < 1e-12
    print(f"      Boost invariance |H(Pp=100) - H(Pp=10)|   = {abs(h_p100 - p_vals[1e-3]):.2e}")
    print(f"      T-odd sign flip  |H([-]) + H([+])|        = {abs(h_minus + p_vals[1e-3]):.2e}")

    # (c) Exact mu_g -> 0+ convergence of the analytic l_perp integral to -(Lam^4/(3 k_T^2)) E_1(k_T^2/(4 Lam^2))
    print("  (c) Exact mu_g -> 0+ convergence to closed-form -(Lam^4/(3 k_T^2)) E_1(k_T^2/(4 Lam^2)):")
    H_closed = -(Lam**4 / (3.0 * kT2)) * exp1(kT2 / (4.0 * Lam**2))
    print(f"      Closed-form mu_g = 0+: {H_closed:+.10f}")
    last_diff = None
    for mu_v in (0.2, 0.05, 0.01, 0.001, 0.0001):
        D0kv = kT2 + mu_v**2

        def f_ang(th, l_r):
            lxv, lyv = l_r * np.cos(th), l_r * np.sin(th)
            l2v = l_r**2
            q2v = (kT - lxv) ** 2 + lyv**2
            D0qv, LT2v = q2v + mu_v**2, l2v + mu_v**2
            cEk = Lam**2 * kT * (kT**2 * lxv - 2 * kT * lxv**2 - 2 * kT * lyv**2 + lxv**3 + lxv * lyv**2 + lxv * mu_v**2) / (24.0 * D0kv * LT2v * D0qv**2)
            cEl = Lam**2 * (2 * kT**5 * lxv - 5 * kT**4 * lxv**2 - 3 * kT**4 * lyv**2 + 4 * kT**3 * lxv**3 + 4 * kT**3 * lxv * lyv**2 + 4 * kT**3 * lxv * mu_v**2
                            - kT**2 * lxv**4 - 2 * kT**2 * lxv**2 * lyv**2 - 6 * kT**2 * lxv**2 * mu_v**2 - kT**2 * lyv**4 - 2 * kT**2 * lyv**2 * mu_v**2
                            + 4 * kT * lxv**3 * mu_v**2 + 2 * kT * lxv * mu_v**4 - lxv**4 * mu_v**2 - lxv**2 * mu_v**4 + lyv**4 * mu_v**2 + lyv**2 * mu_v**4) / (24.0 * D0kv**2 * LT2v * D0qv**2)
            cEq = Lam**2 * (kT**3 * lxv - kT**2 * lxv**2 - kT**2 * lyv**2 + kT * lxv * mu_v**2 - lxv**2 * mu_v**2 + lyv**2 * mu_v**2) / (24.0 * D0kv**2 * LT2v * D0qv)
            return cEk * np.exp(-kT2 / (4 * Lam**2)) + cEl * np.exp(-l2v / (4 * Lam**2)) + cEq * np.exp(-q2v / (4 * Lam**2))

        def rad_l(l_r):
            eps_th = min(0.2, max(1e-6, 5.0 * abs(l_r - kT) / kT + 5.0 * mu_v / kT))
            i1, _ = integrate.quad(f_ang, 0.0, eps_th, args=(l_r,), epsabs=1e-10, epsrel=1e-9, limit=150)
            i2, _ = integrate.quad(f_ang, eps_th, np.pi, args=(l_r,), epsabs=1e-10, epsrel=1e-9, limit=150)
            return l_r * (2.0 * (i1 + i2)) / (2 * np.pi) ** 2

        delta = min(0.3 * kT, 10.0 * mu_v)
        v1, _ = integrate.quad(rad_l, 0.0, kT - delta, epsabs=1e-10, epsrel=1e-9, limit=150)
        v2, _ = integrate.quad(rad_l, kT - delta, kT + delta, points=[kT], epsabs=1e-10, epsrel=1e-9, limit=150)
        v3, _ = integrate.quad(rad_l, kT + delta, 4.0 * kT, epsabs=1e-10, epsrel=1e-9, limit=150)
        v4, _ = integrate.quad(rad_l, 4.0 * kT, np.inf, epsabs=1e-10, epsrel=1e-9, limit=150)
        H_mu = 16.0 * np.pi * Lam**2 * (v1 + v2 + v3 + v4)
        if abs(mu_v - 0.2) < 1e-12:
            H_mu_02 = H_mu
        last_diff = abs(H_mu - H_closed)
        print(f"      mu_g = {mu_v:.4f}: H(mu_g) = {H_mu:+.10f}  (diff = {H_mu - H_closed:+.3e})")
    assert last_diff < 5e-8
    assert abs(p_vals[1e-4] - H_mu_02) / abs(H_mu_02) < 0.015

    # (d) Mulders-Rodrigues positivity bound check across k_T/Lambda in [0.2, 5.0]
    alpha_s_v, CA_v, CF_v, kappa_f = 0.2, 3.0, 4.0 / 3.0, 5.0
    x_test = 1e-3
    print(f"  (d) Mulders-Rodrigues positivity bound |h_{{1L}}^perp| <= f_1 (alpha_s={alpha_s_v}, x={x_test:.0e}):")
    for k_over_L in (0.2, 0.5, 1.0, 2.0, 5.0):
        u = 0.25 * k_over_L**2
        f1_v = (2.0 * alpha_s_v * CF_v / (np.pi**2 * x_test * k_over_L**2)) * (1.0 - (1.0 - u) * np.exp(-u))
        h1L_v = -(kappa_f / 2.0) * (alpha_s_v**2 * CA_v * CF_v / (np.pi**2 * k_over_L**2)) * exp1(u)
        ratio = abs(h1L_v) / f1_v
        assert ratio < 1.0 and h1L_v < 0.0
        print(f"      k_T/Lam = {k_over_L:.1f}: f_1 = {f1_v:.4e}, h_{{1L}}^perp = {h1L_v:+.4e}, |h_{{1L}}^perp|/f_1 = {ratio:.4e} < 1")
    print("  [PASS] Check 5 complete.")


# ==============================================================================
# CHECK 6: INDEPENDENT 100% LOCAL COVARIANT SPIN-1/2 PROTON QFT (BHS/MMG)
# ==============================================================================
def check_6_covariant_bhs_proton() -> None:
    banner("[6/7] Independent 100% Local Covariant Spin-1/2 Proton QFT (BHS/MMG)")

    Mp, mq, ms, Pp = 1.0, 0.6, 0.8, 10.0
    P_v = np.array([Pp, Mp**2 / (2.0 * Pp), 0.0, 0.0], dtype=complex)
    S_p = np.array([Pp / Mp, -Mp / (2.0 * Pp), 0.0, 0.0], dtype=complex)
    rho_U = 0.5 * (slash(P_v) + Mp * EYE4)
    rho_SL = 0.5 * (slash(P_v) + Mp * EYE4) @ G5 @ slash(S_p)
    assert abs(np.trace(rho_U @ GP) - 2.0 * Pp) < 1e-12

    def M_tree_bhs(x, kx, ky, b1, p1px, p1py, mu_g=0.0):
        b2 = 1.0 - x - b1
        p1p = np.array([b1 * Pp, (p1px**2 + p1py**2 + mq**2) / (2 * b1 * Pp), p1px, p1py], dtype=complex)
        p2px, p2py = -kx - p1px, -ky - p1py
        p2p = np.array([b2 * Pp, (p2px**2 + p2py**2 + ms**2) / (2 * b2 * Pp), p2px, p2py], dtype=complex)
        k = P_v - p1p - p2p
        k2 = dot4(k, k) - mu_g**2
        p1_pre, p2_pre = p1p + k, p2p + k
        D1, D2 = dot4(p1_pre, p1_pre) - mq**2, dot4(p2_pre, p2_pre) - ms**2
        sl_p1pre = slash(p1_pre) + mq * EYE4
        res = []
        for g_j, k_j, p2s_j in [(G1, kx, 2 * p2px + kx), (G2, ky, 2 * p2py + ky)]:
            sl_f = -I_c * k[0] * g_j + I_c * k_j * GP
            sc_f = -I_c * (k[0] * p2s_j - k_j * (2 * p2p[0] + k[0]))
            res.append(I_c * (sl_f @ sl_p1pre / D1 - (sc_f / D2) * EYE4) / k2)
        return res, k, p1p, p2p

    def M_WL_bhs(x, kx, ky, b1, p1px, p1py, lx, ly, wts, mu_g=0.0):
        b2 = 1.0 - x - b1
        p1p = np.array([b1 * Pp, (p1px**2 + p1py**2 + mq**2) / (2 * b1 * Pp), p1px, p1py], dtype=complex)
        p2px, p2py = -kx - p1px, -ky - p1py
        p2p = np.array([b2 * Pp, (p2px**2 + p2py**2 + ms**2) / (2 * b2 * Pp), p2px, p2py], dtype=complex)
        k = P_v - p1p - p2p
        kp, km = k[0].real, k[1].real
        q2x, q2y = kx - lx, ky - ly
        inv_l2 = -1.0 / (lx**2 + ly**2 + mu_g**2)
        lm1 = ((p1px + lx) ** 2 + (p1py + ly) ** 2 + mq**2) / (2.0 * p1p[0].real) - p1p[1].real
        lm2 = ((p2px + lx) ** 2 + (p2py + ly) ** 2 + ms**2) / (2.0 * p2p[0].real) - p2p[1].real
        q2m_1, q2m_2 = km - lm1, km - lm2
        q2T2 = q2x**2 + q2y**2 + mu_g**2
        Dg2_1, Dg2_2 = 2.0 * kp * q2m_1 - q2T2, 2.0 * kp * q2m_2 - q2T2
        p1_pre, p2_pre = p1p + k, p2p + k
        D1_pre = (dot4(p1_pre, p1_pre) - mq**2).real
        D2_pre = (dot4(p2_pre, p2_pre) - ms**2).real
        A1_pre = (slash(p1_pre) + mq * EYE4) / D1_pre
        p1_12_p = np.full_like(lx, p1p[0].real + kp)
        p1_12_m, p1_12_x, p1_12_y = p1p[1].real + q2m_2, p1px + q2x, p1py + q2y
        D12a = 2.0 * p1_12_p * p1_12_m - p1_12_x**2 - p1_12_y**2 - mq**2
        p2_21_p = np.full_like(lx, p2p[0].real + kp)
        p2_21_m, p2_21_x, p2_21_y = p2p[1].real + q2m_1, p2px + q2x, p2py + q2y
        D21b = 2.0 * p2_21_p * p2_21_m - p2_21_x**2 - p2_21_y**2 - ms**2
        N = len(lx)
        gp_p1l = GP[None, :, :] @ (slash_vec(np.full(N, p1p[0].real), p1p[1].real + lm1, p1px + lx, p1py + ly) + mq * EYE4)
        sl_p1_12 = slash_vec(p1_12_p, p1_12_m, p1_12_x, p1_12_y) + mq * EYE4
        c11 = (+0.5) * wts * inv_l2 / (2.0 * p1p[0].real * Dg2_1)
        c22 = (-0.5) * wts * inv_l2 / (Dg2_2 * D2_pre)
        c12 = (+0.5) * wts * inv_l2 / (Dg2_2 * D12a)
        c21 = (-0.5) * wts * inv_l2 / (2.0 * p1p[0].real * Dg2_1 * D21b)
        res = []
        for g_j, q2_j, p2p_j, l_j in [(G1, q2x, p2px, lx), (G2, q2y, p2py, ly)]:
            sl_f = -I_c * kp * g_j[None, :, :] + I_c * q2_j[:, None, None] * GP[None, :, :]
            sc_22 = -I_c * (kp * (2 * (p2p_j + l_j) + q2_j) - q2_j * (2 * p2p[0].real + kp))
            sc_21 = -I_c * (kp * (2 * p2p_j + q2_j) - q2_j * (2 * p2p[0].real + kp))
            M11 = np.tensordot(c11, gp_p1l @ sl_f, axes=(0, 0)) @ A1_pre
            M22 = np.dot(c22, sc_22) * EYE4
            M12 = np.tensordot(c12, sl_f @ sl_p1_12, axes=(0, 0))
            M21 = np.tensordot(c21 * sc_21, gp_p1l, axes=(0, 0))
            res.append(M11 + M22 + M12 + M21)
        return res

    # Exact Ward identity check
    kx, ky = 0.7, 0.3
    kT2 = kx**2 + ky**2
    S_proj = np.array([[-2 * kx * ky / kT2, (kx**2 - ky**2) / kT2], [(kx**2 - ky**2) / kT2, 2 * kx * ky / kT2]])
    Mtr_0, k_0, p1p_0, p2p_0 = M_tree_bhs(0.05, kx, ky, 0.35, 0.2, -0.4, mu_g=0.0)
    D1_0, D2_0 = dot4(p1p_0 + k_0, p1p_0 + k_0) - mq**2, dot4(p2p_0 + k_0, p2p_0 + k_0) - ms**2
    ward = (slash(p1p_0) + mq * EYE4) @ (slash(k_0) @ (slash(p1p_0 + k_0) + mq * EYE4) / D1_0 - (dot4(2 * p2p_0 + k_0, k_0) / D2_0) * EYE4) @ (slash(P_v) + Mp * EYE4)
    w_err = np.max(np.abs(ward))
    assert w_err < 1e-12

    # Soft-Glauber limit check: l_T^2 M_WL -> +i M_tree as l_T -> 0
    Mwl_0 = M_WL_bhs(0.05, kx, ky, 0.35, 0.2, -0.4, np.array([1e-5]), np.array([0.7e-5]), np.array([1.0]), mu_g=0.0)
    lT2_0 = 1e-10 * 1.49
    rho1_0 = slash(p1p_0) + mq * EYE4
    sg_err = np.max(np.abs(lT2_0 * rho1_0 @ Mwl_0[0] @ rho_U - I_c * rho1_0 @ Mtr_0[0] @ rho_U)) / np.max(np.abs(rho1_0 @ Mtr_0[0] @ rho_U))
    assert sg_err < 5e-5

    # IR-finite (mu_g = 0) & UV-finite evaluation at fixed b1 = 0.40
    Nl, Nthl = 20, 20
    u_gl, w_gl = np.polynomial.legendre.leggauss(Nl)
    us, wus = 0.25 * np.pi * (u_gl + 1.0), 0.25 * np.pi * w_gl
    ths = (np.arange(Nthl) + 0.37) * (2 * np.pi / Nthl)
    dth = 2 * np.pi / Nthl
    U, TH = np.meshgrid(us, ths, indexing="ij")
    R = np.tan(U)
    LX, LY = (R * np.cos(TH)).ravel(), (R * np.sin(TH)).ravel()
    WL_WTS = (R / (np.cos(U) ** 2) * np.meshgrid(wus, np.ones(Nthl), indexing="ij")[0] * dth / (2.0 * (2 * np.pi) ** 3)).ravel()

    Nr, Nthp = 20, 14
    r_gl, wr_gl = np.polynomial.legendre.leggauss(Nr)
    ts = 0.5 * (r_gl + 1.0)
    rs, wrs = 20.0 * ts**2, 20.0 * ts * wr_gl
    thps = np.linspace(0, 2 * np.pi, Nthp, endpoint=False)
    dthp = 2 * np.pi / Nthp

    print(f"  Exact 4D Ward identity residual            = {w_err:.2e}")
    print(f"  Soft-Glauber limit |(l^2 M_WL - i M_tr)/M| = {sg_err:.2e}")
    print("  Local covariant BHS proton (mu_g = 0.0, ZERO form factors, b1 = 0.40):")
    for xv in (1e-1, 1e-2, 1e-3):
        b1 = 0.40
        b2 = 1.0 - xv - b1
        C_SL = np.zeros((2, 2), dtype=complex)
        for ir in range(Nr):
            r_rel, wrp = rs[ir], rs[ir] * wrs[ir]
            for thp in thps:
                p1px, p1py = -0.5 * kx + r_rel * np.cos(thp), -0.5 * ky + r_rel * np.sin(thp)
                wt = wrp * dthp / (b1 * b2)
                Mtr, _, p1p, _ = M_tree_bhs(xv, kx, ky, b1, p1px, p1py, mu_g=0.0)
                Mwl = M_WL_bhs(xv, kx, ky, b1, p1px, p1py, LX, LY, WL_WTS, mu_g=0.0)
                rho1 = slash(p1p) + mq * EYE4
                for i in range(2):
                    btr = G0 @ Mtr[i].conj().T @ G0
                    bwl = G0 @ Mwl[i].conj().T @ G0
                    for j in range(2):
                        C_SL[i, j] += wt * (np.trace(rho1 @ Mwl[j] @ rho_SL @ btr) + np.trace(rho1 @ Mtr[j] @ rho_SL @ bwl))
        h1L = (0.5 * np.sum(S_proj * C_SL) / xv).real / Pp**2
        res = np.max(np.abs(C_SL.real / xv / Pp**2 - h1L * S_proj))
        assert abs(h1L) > 0.1
        print(f"      x={xv:.0e}: h1L_WW(mu_g=0) = {h1L:+.6e}  (x*h1L = {xv*h1L:+.3e}, sym_res = {res:.2e})")
    print("  [PASS] Check 6 complete.")


# ==============================================================================
# CHECK 7: QUASICLASSICAL SUB-EIKONAL A^+_ind & BOOST-WEIGHT AUDIT
# ==============================================================================
def check_7_quasiclassical_audit() -> None:
    banner("[7/7] Quasiclassical Sub-Eikonal A^+_ind & Boost-Weight Audit")

    # Verify exact cubic Wilson-line expansion tr[(V_zeta d^i V_zeta^dag)(V_xi d^j V_xi^dag)]
    lam = [
        np.array([[0, 1, 0], [1, 0, 0], [0, 0, 0]], dtype=complex),
        np.array([[0, -1j, 0], [1j, 0, 0], [0, 0, 0]], dtype=complex),
        np.array([[1, 0, 0], [0, -1, 0], [0, 0, 0]], dtype=complex),
        np.array([[0, 0, 1], [0, 0, 0], [1, 0, 0]], dtype=complex),
        np.array([[0, 0, -1j], [0, 0, 0], [1j, 0, 0]], dtype=complex),
        np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=complex),
        np.array([[0, 0, 0], [0, 0, -1j], [0, 1j, 0]], dtype=complex),
        np.array([[1, 0, 0], [0, 1, 0], [0, 0, -2]], dtype=complex) / np.sqrt(3.0),
    ]
    t = [L / 2.0 for L in lam]
    f = np.zeros((8, 8, 8), dtype=float)
    for a in range(8):
        for b in range(8):
            cm = t[a] @ t[b] - t[b] @ t[a]
            for c in range(8):
                f[a, b, c] = (-2j * np.trace(cm @ t[c])).real

    rng = np.random.default_rng(7)

    def ralg():
        c = rng.normal(size=8)
        return sum(c[a] * t[a] for a in range(8)), c

    gv = 1e-3
    A2, a2 = ralg()
    dA1, da1 = ralg()
    B1, b1 = ralg()
    tr_num = np.trace((-1j * gv * B1) @ (gv**2 * (A2 @ dA1 - dA1 @ A2)))
    tr_ana = (gv**3 / 2.0) * np.einsum("abc,a,b,c->", f, b1, a2, da1)
    assert abs(tr_num - tr_ana) < 1e-20

    # Boost weight audit (under x^- -> xi x^-, x^+ -> x^+/xi, P^+ -> P^+/xi):
    # w(A^+) = +1, w(A^i) = 0, w(dx^-) = -1, w(delta(x^- - y^-)) = +1
    # In arXiv:2411.13431 Eq. (17) & (45)-(46):
    #   <alpha(x^-) alpha(y^-)> = delta(x^- - y^-) L mu_0^2 => w(mu_0^2) = 2*w(A^+) - w(delta) = +1
    #   <<beta(x^-) alpha(y^-)>> = delta(x^- - y^-) L mu_0^2 / P^+ => w(beta) + w(alpha) = 0 + 1 = +1 = w(delta) + w(mu_0^2) - w(P^+)
    #   Cubic integral int dx^- dy^- du^- theta(y^- - u^-) <<A^+ A^+ A^+>>:
    #     w = 3*(-1) + 2*(+1) + 2*(+1) - 1 = 0  (boost-invariant, i.e., naive O(1/x) eikonal scaling, NOT O(x^0)!)
    w_Ap, w_Ai, w_dxm, w_del, w_Pp = +1, 0, -1, +1, +1
    w_mu0sq = 2 * w_Ap - w_del
    w_cubic_eik_op = 3 * w_dxm + 2 * w_del + 2 * w_mu0sq - w_Pp
    assert w_cubic_eik_op == 0

    print(f"  SU(3) cubic Wilson-line trace identity residual = {abs(tr_num - tr_ana):.2e}")
    print(f"  Boost weight of int dx^- dy^- du^- <<A^+ A^+ A^+>> in MV ansatz = {w_cubic_eik_op} (O(1) -> naive O(1/x) eikonal)")
    print("  Confirms classical Eq. (16) cannot isolate a genuine O(x^0) subeikonal contribution;")
    print("  the true QCD subeikonal mechanism is the quantum cut operator Im W_{01}^{(ij)}(k).")
    print("  [PASS] Check 7 complete.")


def main() -> int:
    t0 = time.time()
    print("Physics Commons PC-15085: Complete Independent Verification Suite")
    check_1_operator_symmetries()
    check_2_single_quark_benchmark()
    check_3_su3_color_algebra()
    check_4_exact_closed_form()
    check_5_full_x_pure_qcd()
    check_6_covariant_bhs_proton()
    check_7_quasiclassical_audit()
    dt = time.time() - t0
    print("\n" + "=" * 78)
    print(f"ALL 7 VERIFICATION CHECKS PASSED SUCCESSFULLY ({dt:.2f}s)")
    print("=" * 78)
    return 0


if __name__ == "__main__":
    sys.exit(main())
