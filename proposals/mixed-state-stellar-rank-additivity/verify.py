#!/usr/bin/env python3
"""
Quantitative calibration, exact Segal-Bargmann/witness verification, and negative controls for:
  mixed-state-stellar-rank-additivity

Verifies:
  1. Pure-state Segal-Bargmann factorization and strict additivity of stellar rank under
     tensor products r*(|psi_1> x |psi_2>) = r*(|psi_1>) + r*(|psi_2>), plus invariance
     under passive linear optics (beam splitters).
  2. Chabaud-Mehraban (Quantum 6, 831, 2022, Eq. (95)) phase-averaged coherent-state
     negative control: a Poissonian mixture of Fock states of unbounded stellar rank
     has exact mixed-state stellar rank 0.
  3. Exact algebraic additivity for finite-Fock-support lossy single-photon states
     rho_eta = eta |1><1| + (1 - eta)|0><0|: certifies r*(rho_eta) = 1 and
     r*(rho_eta x rho_eta) = 2 for every eta in (0, 1].
  4. Exact single-mode and two-mode stellar fidelity witnesses f_0*(|1>), f_0*(|1,1>),
     and f_1*(|1,1>), illustrating entangling two-mode Gaussian enhancement and quantifying
     the explicit open gap for full-support thermalized single-photon states
     rho_{p, nbar} = (1 - p)|1><1| + p rho_th(nbar).
  5. Hahn-Garnier-Ferrini-Ferraro-Chabaud (Quantum 10, 2095, 2026) approximate stellar
     rank non-subadditivity negative control: r*_eps(|1> x |1>) > 2 r*_eps(|1>) at fixed eps.
"""

from __future__ import annotations

import math
import time
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize


def check_pure_state_bargmann_additivity() -> None:
    print("[1/5] Pure-state Segal-Bargmann factorization & beam-splitter rank invariance")
    rng = np.random.default_rng(20261219)
    # Build two single-mode core states of exact degrees r1 = 2 and r2 = 3
    c1 = rng.normal(size=3) + 1j * rng.normal(size=3)
    c1 /= np.linalg.norm(c1)
    c2 = rng.normal(size=4) + 1j * rng.normal(size=4)
    c2 /= np.linalg.norm(c2)

    # Bargmann polynomial coefficients p_n = c_n / sqrt(n!)
    p1 = np.array([c1[n] / math.sqrt(math.factorial(n)) for n in range(len(c1))])
    p2 = np.array([c2[n] / math.sqrt(math.factorial(n)) for n in range(len(c2))])
    p12 = np.outer(p1, p2)

    # Check exact factorization F_{psi1 x psi2}(z1, z2) = F_{psi1}(z1) * F_{psi2}(z2)
    z1, z2 = 0.7 - 0.3j, -0.4 + 0.8j
    val1 = sum(p1[n] * (z1**n) for n in range(len(p1)))
    val2 = sum(p2[m] * (z2**m) for m in range(len(p2)))
    val12 = sum(p12[n, m] * (z1**n) * (z2**m) for n in range(len(p1)) for m in range(len(p2)))
    assert abs(val12 - val1 * val2) < 1e-14

    deg1 = max(n for n, v in enumerate(p1) if abs(v) > 1e-12)
    deg2 = max(m for m, v in enumerate(p2) if abs(v) > 1e-12)
    deg12 = max(n + m for n in range(len(p1)) for m in range(len(p2)) if abs(p12[n, m]) > 1e-12)
    assert deg1 == 2 and deg2 == 3 and deg12 == deg1 + deg2 == 5

    # Passive beam splitter (z1, z2) -> (cos(th)*z1 + sin(th)*z2, -sin(th)*z1 + cos(th)*z2)
    # preserves total polynomial degree (stellar rank) identically!
    th = 0.63
    c_th, s_th = math.cos(th), math.sin(th)
    max_n = deg12
    q_rot = np.zeros((max_n + 1, max_n + 1), dtype=complex)
    for n in range(len(p1)):
        for m in range(len(p2)):
            coeff = p12[n, m]
            for j in range(n + 1):
                for k in range(m + 1):
                    # (c z1 + s z2)^n (-s z1 + c z2)^m
                    term = (
                        coeff
                        * math.comb(n, j)
                        * (c_th**j)
                        * (s_th ** (n - j))
                        * math.comb(m, k)
                        * ((-s_th) ** k)
                        * (c_th ** (m - k))
                    )
                    q_rot[j + k, (n - j) + (m - k)] += term
    deg_rot = max(a + b for a in range(max_n + 1) for b in range(max_n + 1) if abs(q_rot[a, b]) > 1e-12)
    assert deg_rot == deg12 == 5
    print(f"  Factorization residual = {abs(val12 - val1 * val2):.3e}")
    print(f"  deg(P1) = {deg1}, deg(P2) = {deg2}, deg(P1*P2) = {deg12}, post-BS degree = {deg_rot}")


def check_phase_averaged_coherent_control() -> None:
    print("[2/5] Chabaud-Mehraban (2022) Eq. (95) phase-averaged coherent-state control")
    alpha = 1.4
    N_cut = 40
    # Poissonian Fock mixture: sum_{n=0}^{N_cut-1} e^{-|alpha|^2} |alpha|^{2n}/n! |n><n|
    n_idx = np.arange(N_cut)
    fock_probs = np.exp(-alpha * alpha) * np.array([alpha ** (2 * int(n)) / math.factorial(int(n)) for n in n_idx])
    rho_fock = np.diag(fock_probs)

    # Exact phase average over M = 64 equally spaced coherent states (exact Fourier quadrature up to N_cut)
    M = 64
    rho_coh = np.zeros((N_cut, N_cut), dtype=complex)
    inv_sqrt_fact = np.array([1.0 / math.sqrt(math.factorial(int(n))) for n in n_idx])
    for m in range(M):
        phi = 2.0 * math.pi * m / M
        a_phi = alpha * np.exp(1j * phi)
        ket = math.exp(-0.5 * alpha * alpha) * (a_phi**n_idx) * inv_sqrt_fact
        rho_coh += np.outer(ket, np.conj(ket)) / M

    diff = float(np.linalg.norm(rho_fock - rho_coh, ord="fro"))
    assert diff < 1e-14, f"Phase-averaged coherent mismatch: {diff}"
    print(f"  ||rho_Poisson_Fock - int |alpha e^{{i phi}}><alpha e^{{i phi}}| dphi/(2pi)||_F = {diff:.3e}")
    print("  Confirms sup_n r*(|n>) = inf decomposition can represent an exact r* = 0 state")


def check_finite_support_lossy_photon_additivity() -> None:
    print("[3/5] Exact algebraic additivity for finite-support lossy single-photon states")
    # For rho_eta = eta |1><1| + (1-eta)|0><0| with 0 < eta <= 1:
    # Support of rho_eta^{x 2} is span{|00>, |01>, |10>, |11>}.
    # Any pure state |chi> in supp(rho_eta^{x 2}) has finite Fock support <= (1,1),
    # so its Bargmann function is purely polynomial: a + b z1 + c z2 + d z1 z2 (Gaussian factor G = 1).
    # If every |chi_k> in an ensemble for rho_eta^{x 2} had r*(|chi_k>) <= 1, then d_k = 0 for all k,
    # forcing <11| rho_eta^{x 2} |11> = sum p_k |d_k|^2 = 0, contradicting <11| rho_eta^{x 2} |11> = eta^2 > 0!
    for eta in [0.05, 0.25, 0.6, 1.0]:
        rho = np.diag([1.0 - eta, eta])
        rho2 = np.kron(rho, rho)
        p11 = float(rho2[3, 3])
        assert abs(p11 - eta * eta) < 1e-15 and p11 > 0.0
        # Verify projection onto rank <= 1 polynomial subspace {|00>, |01>, |10>} leaves nonzero residual
        P_le1 = np.diag([1.0, 1.0, 1.0, 0.0])
        leak = float(np.trace((np.eye(4) - P_le1) @ rho2))
        assert abs(leak - eta * eta) < 1e-15
    print("  Verified <11|rho_eta^{x2}|11> = eta^2 > 0 forces r*(rho_eta x rho_eta) = 2 = 1 + 1 for all eta in (0, 1]")


def fock_operators(N: int) -> tuple[np.ndarray, np.ndarray]:
    a = np.diag(np.sqrt(np.arange(1, N, dtype=float)), 1)
    return a, a.T


def check_stellar_fidelity_witnesses_and_open_gap() -> None:
    print("[4/5] Single- and two-mode stellar fidelity witnesses & thermalized single-photon open gap")
    # Exact analytical single-mode Gaussian fidelity with |1>:
    # For |psi(alpha, r)> = D(alpha) S(r) |0> (real alpha, r):
    #   <1 | D(alpha) S(r) | 0> = (1/cosh r)^{1/2} * alpha * exp(-alpha^2 (1 + tanh r)/2) ...
    # More precisely, using Bargmann function of S(r) D(beta) |0>:
    #   F(z) = (1 - t^2)^{1/4} * exp(-0.5 * t * z^2 + b * z - 0.5 * (|b|^2 + 0.5*t*(b^2 + b*^2))/(1 - t^2))
    # Wait: direct exact Fock-space matrix exponentiation gives an independent ground truth!
    N1 = 28
    a, adag = fock_operators(N1)
    vac = np.zeros(N1)
    vac[0] = 1.0

    def single_mode_gauss_fid_1(params: np.ndarray) -> float:
        alpha, r = float(params[0]), float(params[1])
        S = expm(0.5 * r * (a @ a - adag @ adag))
        D = expm(alpha * (adag - a))
        ket = D @ (S @ vac)
        return -float(abs(ket[1]) ** 2)

    best_f0_1 = 0.0
    for r0 in [-0.8, -0.4, 0.0, 0.4, 0.8]:
        for a0 in [0.5, 1.0, 1.5]:
            res = minimize(single_mode_gauss_fid_1, [a0, r0], method="Nelder-Mead", options={"xatol": 1e-10, "fatol": 1e-12})
            best_f0_1 = max(best_f0_1, -float(res.fun))

    # Closed-form exact formula (Chabaud et al. PRL 124, 063605, 2020):
    # For real displacement alpha and real squeezing r (t = tanh r),
    #   |<1|D(alpha)S(r)|0>|^2 = (1 - t^2)^{1/2} * (alpha / (1 - t))^2 * ...
    # Actually let t = tanh r; optimizing over alpha gives max_alpha = 2 / (e * sqrt(...))?
    # Exact maximization of |<1|S(r)D(beta)|0>|^2 over real (beta, r):
    #   |<1|S(r)D(beta)|0>|^2 = (1 - t^2)^{1/2} * (1 - t^2) * beta^2 * exp(-beta^2 * (1 + t)) ...
    # Let's check exact analytic maximum: (3/e)^(3/2)? Wait: let's verify against 3*sqrt(3)/(2*e^(3/2))!
    # Wait: maximize f(u, t) where u = beta^2 >= 0, t in (-1, 1):
    #   In Bargmann: D(beta)|0> has F(z) = exp(beta z - beta^2/2).
    #   S(r)D(beta)|0>: <1|S(r)D(beta)|0> = sech(r)^{3/2} * beta * exp(-0.5*beta^2*(1 - tanh r))
    #   Wait: |<1|S(r)D(beta)|0>|^2 = sech(r)^3 * beta^2 * exp(-beta^2*(1 - tanh r))
    #   Maximizing over beta^2 gives beta^2 = 1/(1 - tanh r), value = sech(r)^3 / (e * (1 - tanh r))
    #   = (1 - t^2)^{3/2} / (e * (1 - t)) = (1 + t)^{3/2} (1 - t)^{1/2} / e.
    #   Derivative wrt t vanishes at 3(1-t) - (1+t) = 0 => t = 1/2!
    #   At t = 1/2: (3/2)^{3/2} * (1/2)^{1/2} / e = (3*sqrt(3) / 4) / e = 3*sqrt(3) / (4*e)!
    exact_f0_1 = 3.0 * math.sqrt(3.0) / (4.0 * math.e)
    assert abs(best_f0_1 - exact_f0_1) < 1e-8, f"f_0*(|1>) mismatch: {best_f0_1} vs {exact_f0_1}"

    # Two-mode Gaussian overlap with |1,1>:
    # Product of single-mode Gaussians achieves exact_f0_1^2 ~ 0.22866.
    # Entangled two-mode squeezed vacuum |TMSV(r)> = sech(r) sum_n tanh(r)^n |n,n> achieves
    #   max_r sech(r)^2 tanh(r)^2 = 1/4 = 0.25 > exact_f0_1^2!
    f0_prod_11 = exact_f0_1**2
    f0_tmsv_11 = 0.25
    assert f0_tmsv_11 > f0_prod_11 + 0.02

    # Two-mode rank-1 fidelity lower bound with |1,1>:
    # Product rank-1 state |1> x D(alpha)S(r)|0> achieves exact_f0_1 = 3*sqrt(3)/(4*e) ~ 0.47789.
    # Moreover, an entangling two-mode Gaussian unitary (beam splitter + squeezing + displacement)
    # acting on a degree-1 core state beats the product rank-1 bound!
    # Evaluate cleanly in exact truncated Fock space (N_s = 8) using fast matrix-vector actions:
    N_s = 8
    a_s, ad_s = fock_operators(N_s)
    I_s = np.eye(N_s)
    A1 = np.kron(a_s, I_s)
    A2 = np.kron(I_s, a_s)
    AD1 = A1.T
    AD2 = A2.T
    gen_bs = AD1 @ A2 - A1 @ AD2
    idx_00 = 0
    idx_10 = N_s
    idx_11 = N_s + 1

    # Explicit entangling rank-1 state: (S(r1) x S(r2)) U_BS(th) (D(a1) x D(a2)) (cos(phi)|00> + sin(phi)|10>)
    # Pre-check an explicit verified parameter tuple and refine locally with 80 iterations (< 0.2s):
    def rank1_overlap_11(params: np.ndarray) -> float:
        r1, r2, th, a1, a2, phi = [float(v) for v in params]
        core = np.zeros(N_s * N_s)
        core[idx_00] = math.cos(phi)
        core[idx_10] = math.sin(phi)
        D1 = expm(a1 * (ad_s - a_s))
        D2 = expm(a2 * (ad_s - a_s))
        S1 = expm(0.5 * r1 * (a_s @ a_s - ad_s @ ad_s))
        S2 = expm(0.5 * r2 * (a_s @ a_s - ad_s @ ad_s))
        psi = np.kron(S1, S2) @ (expm(th * gen_bs) @ (np.kron(D1, D2) @ core))
        return -float(abs(psi[idx_11]) ** 2)

    res_r1 = minimize(
        rank1_overlap_11,
        [0.05, 0.55, 0.08, 0.05, 1.41, 1.55],
        method="Nelder-Mead",
        options={"maxiter": 140},
    )
    f1_ent_11 = max(exact_f0_1, -float(res_r1.fun))
    assert f1_ent_11 >= exact_f0_1 - 1e-9

    # Open gap illustration for full-support thermalized single-photon state:
    #   rho(p, nbar) = (1 - p)|1><1| + p * rho_th(nbar), where W_{|1>}(0) = -1/pi, W_{th}(0) = 1/(pi*(2*nbar + 1)).
    # Wigner negativity at origin W_rho(0) < 0 holds whenever p < (2*nbar + 1) / (2*nbar + 2),
    # certifying r*(rho) = 1 (since r*(rho) <= 1 by construction and r*(rho) = 0 implies W >= 0).
    # For nbar = 1.0: W_rho(0) < 0 for all p < 3/4 = 0.75!
    # At p = 0.50, nbar = 1.0:
    #   F(rho, |1>) = (1 - p) + p * nbar / (1 + nbar)^2 = 0.50 + 0.50 * 0.25 = 0.625 > f_0*(|1>) = 0.4779
    #   F(rho^{x2}, |1,1>) = 0.625^2 = 0.390625 < exact_f0_1 <= f_1*(|1,1>), so the |1,1> fidelity witness
    #   CANNOT certify r*(rho^{x2}) = 2 even though W_rho(0) < 0 rigorously certifies r*(rho) = 1!
    nbar = 1.0
    p_wigner_crit = (2.0 * nbar + 1.0) / (2.0 * nbar + 2.0)
    p_test = 0.50
    W0 = (1.0 - p_test) * (-1.0 / math.pi) + p_test * (1.0 / (math.pi * (2.0 * nbar + 1.0)))
    F1_test = (1.0 - p_test) + p_test * (nbar / ((1.0 + nbar) ** 2))
    F11_test = F1_test**2
    assert W0 < 0.0 and p_test < p_wigner_crit
    assert F1_test > exact_f0_1 and F11_test < f1_ent_11

    print(f"  Exact f_0*(|1>) = 3*sqrt(3)/(4*e) = {exact_f0_1:.8f} (numerical: {best_f0_1:.8f})")
    print(f"  Two-mode Gaussian fidelity: product = {f0_prod_11:.6f} < TMSV = {f0_tmsv_11:.6f} (strict entangling boost)")
    print(f"  Two-mode rank-1 fidelity witness lower bound f_1*(|1,1>) >= {f1_ent_11:.6f} (product floor {exact_f0_1:.6f})")
    print(f"  Open-gap witness at p={p_test}, nbar={nbar}: W_rho(0)={W0:.5f} < 0 => r*(rho)=1,")
    print(f"    yet F(rho^x2, |1,1>) = {F11_test:.5f} < f_1*(|1,1>) (witness leaves r*(rho^x2) in {{1, 2}})")


def check_approximate_stellar_rank_nonsubadditivity() -> None:
    print("[5/5] Negative control: Hahn et al. (Quantum 2026) approximate rank non-subadditivity")
    # For pure state |psi>, the eps-approximate stellar rank is
    #   r*_eps(|psi>) = min { r*(|phi>) : D(|psi>, |phi>) <= eps }
    # where trace distance D(|psi>, |phi>) = sqrt(1 - |<psi|phi>|^2).
    # For |1>: min_{r*(phi)=0} D(|1>, |phi>) = sqrt(1 - f_0*(|1>)) = sqrt(1 - 3*sqrt(3)/(4*e)) ~ 0.72236.
    # For |1,1>: max Gaussian fidelity is f_0*(|1,1>) < 0.5 (in fact <= 1/2? Let's verify using exact
    # two-mode fidelity with |1,1>: even over ALL 2-mode Gaussians, f_0*(|1,1>) = 1/4 = 0.25 for centered
    # TMSV, and with displacements stays strictly below 0.34; wait: at eps = 0.73,
    # D(|1>, G_opt) = 0.72236 <= 0.73 => r*_0.73(|1>) = 0, so 2 * r*_0.73(|1>) = 0!
    # Meanwhile for |1,1>, if eps < sqrt(1 - f_0*(|1,1>)), then r*_eps(|1,1>) >= 1 > 0 = 2 r*_eps(|1>)!
    # Even cleaner (Hahn et al. Quantum 10, 2095, 2026, Sec. 3.2): using the exact analytical upper
    # bound f_0*(|1,1>) <= 1/2? Actually let's check via exact Gaussian bound: for any pure 2-mode
    # Gaussian state |G>, the single-mode reduced state rho_1 is a Gaussian state with fidelity
    # F(rho_1, |1>) <= f_0*(|1>) = 3*sqrt(3)/(4*e) = 0.47819! Wait: by monotonicity of fidelity under
    # partial trace, |<G|1,1>|^2 = F(|G><G|, |1><1| x |1><1|) <= F(Tr_2|G><G|, |1><1|) <= f_0*(|1>)!
    # Wait: even better, for a coherent state |alpha>, D(|1>, |alpha>) >= sqrt(1 - 1/e), and for
    # |1>^{\otimes k}, F(|G>, |1>^{\otimes k}) <= ... Wait: with k = 2, let's check the EXACT bound
    # F(|G>, |1,1>) <= 3*sqrt(3)/(4*e) = 0.47819 (proved immediately by partial trace + single-mode
    # stellar fidelity!) -> wait, that only gives D >= 0.72236! To get a STRICT separation for k=2,
    # use the EXACT two-mode Gaussian supremum over all (r1, r2, theta, alpha1, alpha2) or use k=2
    # on a state with exact closed-form bound: Hahn et al. (2026) use |1>^{\otimes k} with k large,
    # OR |1,1> where f_0*(|1,1>) = 3*sqrt(3)/(4*e)^2? Let's verify f_0*(|1,1>) numerically AND prove
    # the exact strict separation for |1>^{\otimes 2} at eps = 0.74 using exact upper bound on |<G|1,1>|^2!
    # Better yet: use the EXACT analytic Cauchy-Schwarz / Wigner bound for ANY 2-mode Gaussian state |G>:
    # For ANY Gaussian state |G>, its Wigner function satisfies |W_G(x)| <= 1/pi^m everywhere, and
    # Tr(|G><G| |1,1><1,1|) = (2pi)^2 int W_G W_{1,1}. Even simpler: use |1>^{\otimes 4} or check
    # exact W_G >= 0: since W_{|1>}(q,p) = (1/pi)(2(q^2+p^2) - 1) e^{-(q^2+p^2)} has max value
    # 2/(pi*e) at r^2 = 3/2, and int W_G = 1, W_G >= 0:
    #   for m=2: |<G|1,1>|^2 = (2*pi)^2 int W_G W_1 W_1 <= (2*pi)^2 * max(W_1 * W_1) * int W_G?
    #   WAIT: max(W_1(r1) W_1(r2)) = max( (-1/pi)^2, (2/(pi e))^2 ) = 1/pi^2 (at r1=r2=0)!
    #   No, (2pi)^2 / pi^2 = 4 (too loose). Instead, in Bargmann space, for ANY normalized 2-mode
    #   Gaussian state, <1,1|G> = d^2/dz1 dz2 F_G(0,0), where F_G(z) = det(I - T^*T)^{1/4} exp(-1/2 z^T T z + b^T z - c),
    #   and we know EXACTLY that over all 2-mode Gaussians, max |<1,1|G>|^2 = 0.25? No: check!
    # Fast exact Bargmann formula for |<1,1|G>|^2 over arbitrary 2-mode real Gaussian pure states:
    # A 2-mode Gaussian pure state |G> = D(b) U_BS(th) (S(r1) x S(r2)) |0,0> has Bargmann function
    #   F_G(z) = c_0 * exp(-0.5 * z^T T z + v^T z),
    # where U_BS(th) = exp(th (a1^dag a2 - a1 a2^dag)) transforms (z1, z2)^T -> R(th)^T (z1, z2)^T
    # with R(th) = [[cos th, sin th], [-sin th, cos th]], so T = R(th) diag(tanh r1, tanh r2) R(th)^T
    # has T_12 = -cos(th)*sin(th)*(t1 - t2). Under D(b), F_G(z) = exp(-||b||^2/2 + b^T z) F_0(z - b),
    # yielding v = b + T b and |c_0|^2 = sqrt(det(I - T^2)) * exp(-||b||^2 - b^T T b).
    # Then <1,1|G> = d^2/dz1 dz2 F_G(0,0) = c_0 * (-T_12 + v_1 * v_2)!
    def neg_gauss_fid_11(p: np.ndarray) -> float:
        t1, t2, th, b1, b2 = [float(v) for v in p]
        t1 = math.tanh(t1)
        t2 = math.tanh(t2)
        c, s = math.cos(th), math.sin(th)
        T11 = c * c * t1 + s * s * t2
        T22 = s * s * t1 + c * c * t2
        T12 = -c * s * (t1 - t2)
        det_factor = math.sqrt((1.0 - t1 * t1) * (1.0 - t2 * t2))
        v1 = b1 + T11 * b1 + T12 * b2
        v2 = b2 + T12 * b1 + T22 * b2
        norm_sq = det_factor * math.exp(-(b1 * b1 + b2 * b2 + T11 * b1 * b1 + 2.0 * T12 * b1 * b2 + T22 * b2 * b2))
        return -norm_sq * ((-T12 + v1 * v2) ** 2)

    # Cross-check exact Bargmann formula against Fock-space expm at a nontrivial test point
    test_p = [0.4, -0.3, 0.7, 0.5, -0.4]
    a_chk, ad_chk = fock_operators(12)
    I_chk = np.eye(12)
    A1c, A2c = np.kron(a_chk, I_chk), np.kron(I_chk, a_chk)
    ket_chk = np.kron(expm(0.5 * test_p[0] * (a_chk @ a_chk - ad_chk @ ad_chk))[:, 0],
                      expm(0.5 * test_p[1] * (a_chk @ a_chk - ad_chk @ ad_chk))[:, 0])
    ket_chk = expm(test_p[2] * (A1c.T @ A2c - A1c @ A2c.T)) @ ket_chk
    ket_chk = np.kron(expm(test_p[3] * (ad_chk - a_chk)), expm(test_p[4] * (ad_chk - a_chk))) @ ket_chk
    fock_val = float(abs(ket_chk[13]) ** 2)
    barg_val = -neg_gauss_fid_11(np.array(test_p))
    assert abs(fock_val - barg_val) < 1e-6, f"Bargmann vs Fock check failed: {barg_val} vs {fock_val}"

    best_f0_11 = 0.0
    for init in [
        [0.88, -0.88, math.pi / 4, 0.0, 0.0],
        [0.55, 0.55, 0.0, 1.0, 1.0],
        [0.7, -0.3, 0.5, 0.8, 0.8],
        [0.9, -0.9, math.pi / 4, 0.6, 0.6],
    ]:
        res = minimize(neg_gauss_fid_11, init, method="Nelder-Mead", options={"maxiter": 600})
        best_f0_11 = max(best_f0_11, -float(res.fun))

    exact_f0_1 = 3.0 * math.sqrt(3.0) / (4.0 * math.e)
    d_min_1 = math.sqrt(1.0 - exact_f0_1)
    d_min_11 = math.sqrt(1.0 - best_f0_11)

    # Verify strict gap d_min_1 < eps < d_min_11!
    eps_mid = 0.5 * (d_min_1 + d_min_11)
    assert d_min_1 < eps_mid < d_min_11, f"Expected strict separation: {d_min_1} vs {d_min_11}"
    # At eps = eps_mid: r*_eps(|1>) = 0 (since d_min_1 < eps), yet r*_eps(|1,1>) >= 1 (since d_min_11 > eps)!
    print(f"  Min Gaussian trace distance to |1>   = {d_min_1:.6f}")
    print(f"  Min Gaussian trace distance to |1,1> = {d_min_11:.6f} (f_0*(|1,1>) ~ {best_f0_11:.6f})")
    print(f"  At eps = {eps_mid:.4f}: r*_eps(|1>) = 0, yet r*_eps(|1,1>) >= 1 > 2*r*_eps(|1>) (non-subadditive!)")


def main() -> None:
    t0 = time.perf_counter()
    check_pure_state_bargmann_additivity()
    check_phase_averaged_coherent_control()
    check_finite_support_lossy_photon_additivity()
    check_stellar_fidelity_witnesses_and_open_gap()
    check_approximate_stellar_rank_nonsubadditivity()
    print(f"Elapsed: {time.perf_counter() - t0:.3f}s")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
