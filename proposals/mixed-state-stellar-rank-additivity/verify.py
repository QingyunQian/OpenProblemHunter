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
  4. Analytic product rank-one witness and thermal comparison.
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


def check_stellar_fidelity_witnesses_and_open_gap() -> None:
    # Analytic Gaussian maxima from Hahn et al., single-photon example.
    exact_f0_1 = 3 * math.sqrt(3) / (4 * math.e)
    f0_prod_11 = exact_f0_1**2
    f0_tmsv_11 = 0.25
    assert f0_prod_11 < f0_tmsv_11
    # |1> tensor the optimal displaced squeezed vacuum, no truncation.
    product_floor = exact_f0_1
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
    assert F1_test > exact_f0_1 and F11_test < product_floor

    print(f"  Exact f_0*(|1>) = 3*sqrt(3)/(4*e) = {exact_f0_1:.8f}")
    print(f"  Two-mode Gaussian fidelity: product = {f0_prod_11:.6f} < TMSV = {f0_tmsv_11:.6f} (strict entangling boost)")
    print(f"  Two-mode rank-1 fidelity witness lower bound f_1*(|1,1>) >= {product_floor:.6f} (product floor {exact_f0_1:.6f})")
    print(f"  Open-gap witness at p={p_test}, nbar={nbar}: W_rho(0)={W0:.5f} < 0 => r*(rho)=1,")
    print(f"    yet F(rho^x2, |1,1>) = {F11_test:.5f} < f_1*(|1,1>) (witness leaves r*(rho^x2) in {{1, 2}})")


def check_approximate_stellar_rank_nonsubadditivity() -> None:
    from fractions import Fraction as Q
    eps = Q(3,5)
    # Hahn et al. Eq. (18), squared fidelity cutoff and cited Gaussian maxima.
    cut = 1 - eps
    # f^2 = 27/(16 e^2), e < 11/4 by summing the Taylor series
    # through 1/3! and bounding the tail by (1/24)/(1-1/5).
    assert Q(1,4)<cut and cut**2 < Q(27,121)
    assert Q(25,64)<cut
    print("epsilon",eps,"squared fidelity cutoff",cut,"ranks 0 and 1")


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
