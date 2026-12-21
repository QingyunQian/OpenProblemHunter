#!/usr/bin/env python3
"""
Independent calibration and verification script for:
  Optimal Single-Mode Bosonic Qubit Entanglement Fidelity Under Pure Photon Loss
  and theta-series comparisons, without an optimality inference.

Verifies from first principles (stdlib + NumPy, < 1.5 s):
  1. Single-mode pure-loss channel E_gamma in truncated Fock space:
     - Exact Kraus operators A_l = sqrt(gamma^l / l!) (1 - gamma)^{n/2} a^l
       satisfy sum_l A_l^dag A_l = I to machine precision.
  2. Exact QEC matrix M_{[mu l],[nu k]} = <mu_L| A_l^dag A_k |nu_L> and
     near-optimal Petz/transpose recovery fidelity F_tilde = (1/4) ||Tr_L sqrt(M)||_F^2
     (Zheng-He-Lee-Jiang, PRL 132, 250602 (2024)) satisfying the two-sided bound
     (1/2)(1 - F_tilde) <= 1 - F_opt <= 1 - F_tilde:
     - Unencoded Fock {|0>, |1>} break-even baseline (nbar = 0.5, stellar rank 1):
       exact analytical identity-recovery fidelity (1 + sqrt(1-gamma))^2 / 4 and
       exact Petz/optimal-recovery fidelity check.
     - Lowest-order binomial code |0_L> = (|0>+|4>)/sqrt(2), |1_L> = |2>
       (nbar = 2.0, stellar rank 4): verifies exact 1-loss Knill-Laflamme
       conditions and O(gamma^2) infidelity suppression.
     - Four-component N=2 cat code matched to nbar = 2.0 and alpha = 1.537.
     - Finite-energy square and hexagonal GKP codes constructed directly in Fock
       space via e^{-Delta^2 n} envelope acting on symplectic lattice displacement
       eigenstates: verifies mean photon number nbar ~ 1/(e^{2 Delta^2} - 1) and
       illustrates a finite-sample ordering hexagonal GKP > square GKP > binomial
       > cat > unencoded Fock-01 at gamma = 0.10, nbar ~ 5.
  3. Infinite-energy GKP dual-lattice theta-series (Zheng-He-Lee-Noh-Jiang 2024,
     arXiv:2412.06715, Eq. (22) & Lemma 15):
     - Truncates the perturbative 2D dual-lattice sums for square (|Lambda^perp|_min^2 = 1/2,
       m = 4, exponent c_sq = pi/2 = 1.5707963) and hexagonal (|Lambda^perp|_min^2
       = 1/sqrt(3), m = 6, exponent c_hex = pi/sqrt(3) = 1.8137994) qubit GKP codes.
     - Verifies Thue's 2D lattice-packing optimality over the SL(2, R) fundamental
       domain of unimodular lattices: max |Lambda_0^perp|_min^2 = 2/sqrt(3) uniquely
       at the hexagonal lattice tau = exp(i pi / 3).
"""

from __future__ import annotations

import cmath
import math
import time
import numpy as np


def pure_loss_kraus(gamma: float, dim: int, k_max: int | None = None) -> list[np.ndarray]:
    """Build exact Kraus operators A_l of the single-mode pure-loss channel E_gamma."""
    if k_max is None:
        k_max = dim - 1
    eta = 1.0 - gamma
    # Diagonal factor (1-gamma)^{n/2}
    diag_eta = np.array([eta ** (0.5 * n) for n in range(dim)], dtype=np.float64)
    # Build A_l directly using exact matrix elements <n | A_l | n + l>
    kraus = []
    log_g = math.log(gamma) if gamma > 0.0 else -1e300
    for l in range(k_max + 1):
        A = np.zeros((dim, dim), dtype=np.float64)
        for n in range(dim - l):
            # coeff = sqrt(binom(n+l, l) * gamma^l * (1-gamma)^n)
            log_binom = math.lgamma(n + l + 1) - math.lgamma(n + 1) - math.lgamma(l + 1)
            val = math.exp(0.5 * (log_binom + (l * log_g if l > 0 else 0.0))) * diag_eta[n]
            A[n, n + l] = val
        kraus.append(A)
    return kraus


def near_optimal_petz_fidelity(psi0: np.ndarray, psi1: np.ndarray, kraus: list[np.ndarray]) -> float:
    """
    Compute exact near-optimal Petz recovery entanglement fidelity
      F_tilde = (1 / d_L^2) ||Tr_L sqrt(M)||_F^2  (d_L = 2)
    from QEC matrix M_{[mu l],[nu k]} = <mu_L| A_l^dag A_k |nu_L>.
    """
    L = len(kraus)
    # Vectors v_{mu, l} = A_l |mu_L> form a dim x (2L) matrix V; then M = V^dag V!
    V = np.zeros((psi0.shape[0], 2 * L), dtype=np.complex128)
    for l, A in enumerate(kraus):
        V[:, l] = A @ psi0
        V[:, L + l] = A @ psi1
    M = V.conj().T @ V
    # Hermitianize and compute exact matrix square root via eigendecomposition
    M = 0.5 * (M + M.conj().T)
    evals, evecs = np.linalg.eigh(M)
    evals = np.maximum(evals, 0.0)
    sqrt_M = (evecs * np.sqrt(evals)) @ evecs.conj().T
    # Partial trace over logical index mu in {0, 1}: (Tr_L sqrt_M)_{l,k} = sqrt_M[l,k] + sqrt_M[L+l, L+k]
    trL = sqrt_M[:L, :L] + sqrt_M[L:, L:]
    frob_sq = float(np.sum(np.abs(trL) ** 2))
    return 0.25 * frob_sq


def build_gkp_codewords(
    lattice_type: str, delta: float, dim: int, m_range: int = 5
) -> tuple[np.ndarray, np.ndarray, float]:
    """
    Construct finite-energy single-mode qubit (d_L = 2) GKP codewords via
    envelope e^{-Delta^2 n} acting on finite coherent-state superpositions
    at the lattice points of square or hexagonal symplectic lattices, then
    orthonormalize the logical subspace via symmetric Lowdin orthogonalization.
    Returns (psi0, psi1, mean_photon_number).
    """
    # Symplectic conventions: D(alpha) D(beta) = exp(i Im(alpha beta*)) D(alpha + beta).
    # For qubit GKP (d_L = 2), stabilizer lattice Lambda has symplectic area 2*pi*2 = 4*pi
    # in (q, p), which corresponds to Im(v1 v2*) = 2*pi in complex amplitude alpha = (q + i p)/sqrt(2).
    # Half-lattice shift for logical |1_L> is v1 / 2 (gives area pi between dual vectors).
    if lattice_type == "square":
        # Stabilizer generators: v1 = sqrt(2*pi), v2 = i*sqrt(2*pi) => Im(v1* v2) = 2*pi
        # Wait: Im(conj(v1) * v2) = 2*pi gives D(v1) D(v2) = e^{2 i Im(v1 v2*)} D(v2) D(v1) = e^{-4pi i} = 1!
        # And logical shift u = (v1)/2 has Im(conj(u)*v2) = pi => anti-commutes with D(v2/2)!
        v1 = complex(math.sqrt(2.0 * math.pi), 0.0)
        v2 = complex(0.0, math.sqrt(2.0 * math.pi))
    elif lattice_type == "hexagonal":
        # Hexagonal lattice with area 2*pi: scale factor a = sqrt(4*pi / sqrt(3))
        scale = math.sqrt(4.0 * math.pi / math.sqrt(3.0))
        v1 = complex(scale, 0.0)
        v2 = complex(0.5 * scale, 0.5 * math.sqrt(3.0) * scale)
        assert abs(v1.real * v2.imag - v1.imag * v2.real - 2.0 * math.pi) < 1e-13
    else:
        raise ValueError(lattice_type)

    # Exact finite-energy GKP codewords via envelope e^{-Delta^2 n} acting on
    # coherent-state Zak superpositions over the symplectic stabilizer lattice
    # (Im(v1* v2) = 2*pi => D(v1), D(v2) commute and D(v1/2), D(v2/2) anticommute).
    n_idx = np.arange(dim, dtype=np.float64)
    log_fact = np.array([math.lgamma(n + 1) for n in range(dim)], dtype=np.float64)
    damp = math.exp(-delta * delta)

    psi = [np.zeros(dim, dtype=np.complex128), np.zeros(dim, dtype=np.complex128)]
    for mu in (0, 1):
        vec = np.zeros(dim, dtype=np.complex128)
        for n1 in range(-m_range, m_range + 1):
            for n2 in range(-m_range, m_range + 1):
                z = (n1 + 0.5 * mu) * v1 + n2 * v2
                # Phase for D(n1 v1 + n2 v2) acting on D(mu v1/2) |0>:
                # D(a) D(b) = exp((a b* - a* b)/2) D(a + b) = exp(i Im(a b*)) D(a + b).
                # Since Im(v1 v2*) = -2*pi, for v = n1 v1 + n2 v2:
                # D(n1 v1 + n2 v2) = (-1)^{2 n1 n2} D(n1 v1) D(n2 v2) = D(n1 v1) D(n2 v2),
                # and D(v) D(mu v1/2) = exp(i Im(n2 v2 * (mu v1/2)*)) D(v + mu v1/2) = (-1)^{mu * n2} D(v + mu v1/2).
                phase = -1.0 if (mu == 1 and (n2 % 2 != 0)) else 1.0
                # e^{-Delta^2 n} |z> = sum_n exp(-|z|^2/2 - 0.5*log(n!)) * (z * e^{-Delta^2})^n |n>
                r = abs(z) * damp
                if abs(z) ** 2 * (1.0 - damp * damp) > 60.0:
                    continue
                # Compute amplitudes stably in log space
                if r == 0.0:
                    vec[0] += phase
                else:
                    log_mag = -0.5 * (abs(z) ** 2) + n_idx * math.log(r) - 0.5 * log_fact
                    ang = cmath.phase(z)
                    vec += phase * np.exp(log_mag) * np.exp(1j * n_idx * ang)
        psi[mu] = vec

    # Symmetric Lowdin orthonormalization of {psi[0], psi[1]}
    G = np.array(
        [[np.vdot(psi[i], psi[j]) for j in range(2)] for i in range(2)],
        dtype=np.complex128,
    )
    evals, evecs = np.linalg.eigh(G)
    inv_sqrt_G = (evecs / np.sqrt(evals)) @ evecs.conj().T
    psi0 = inv_sqrt_G[0, 0] * psi[0] + inv_sqrt_G[1, 0] * psi[1]
    psi1 = inv_sqrt_G[0, 1] * psi[0] + inv_sqrt_G[1, 1] * psi[1]
    assert abs(np.vdot(psi0, psi0) - 1.0) < 1e-13
    assert abs(np.vdot(psi1, psi1) - 1.0) < 1e-13
    assert abs(np.vdot(psi0, psi1)) < 1e-13

    nbar = 0.5 * float(np.sum(n_idx * (np.abs(psi0) ** 2 + np.abs(psi1) ** 2)))
    return psi0, psi1, nbar


def verify_pure_loss_and_codes() -> None:
    print("[1] Single-mode pure-loss channel E_gamma trace preservation & unencoded Fock-01 baseline")
    dim = 72
    gamma = 0.10
    kraus = pure_loss_kraus(gamma, dim, k_max=30)
    tp_sum = sum(A.T @ A for A in kraus)
    # Check trace preservation on subspace n <= 45 (well inside cutoff)
    tp_err = float(np.linalg.norm(tp_sum[:46, :46] - np.eye(46)))
    assert tp_err < 1e-13
    print(f"  Pure-loss Kraus completeness (gamma={gamma}, dim={dim}, n<=45): err={tp_err:.2e}")

    # Unencoded Fock {|0>, |1>} (nbar = 0.5, stellar rank k = 1)
    f0 = np.zeros(dim, dtype=np.complex128); f0[0] = 1.0
    f1 = np.zeros(dim, dtype=np.complex128); f1[1] = 1.0
    F_id_01 = 0.25 * (1.0 + math.sqrt(1.0 - gamma)) ** 2
    F_petz_01 = near_optimal_petz_fidelity(f0, f1, kraus[:4])
    F_petz_01_exact = 0.25 * (
        (1.0 / math.sqrt(1.0 + gamma) + math.sqrt(1.0 - gamma)) ** 2 + (gamma ** 2) / (1.0 + gamma)
    )
    assert abs(F_petz_01 - F_petz_01_exact) < 1e-14
    # Check Zheng-He-Lee-Jiang (PRL 132, 250602) two-sided bound on unencoded Fock-01 (F_opt = F_id)
    assert 0.5 * (1.0 - F_petz_01) <= (1.0 - F_id_01) <= (1.0 - F_petz_01)
    print(
        f"  Unencoded Fock-01 (nbar=0.5, gamma={gamma}): "
        f"1 - F_id = {1.0 - F_id_01:.6f}, 1 - F_Petz = {1.0 - F_petz_01:.6f} "
        f"(satisfies 1/2*(1-F_Petz) <= 1-F_id <= 1-F_Petz)"
    )

    print("[2] Canonical single-mode bosonic qubit codes under pure loss (gamma = 0.10)")
    # Lowest-order binomial code: |0_L> = (|0> + |4>)/sqrt(2), |1_L> = |2> (nbar = 2.0, stellar rank 4)
    b0 = np.zeros(dim, dtype=np.complex128); b0[0] = 1.0 / math.sqrt(2.0); b0[4] = 1.0 / math.sqrt(2.0)
    b1 = np.zeros(dim, dtype=np.complex128); b1[2] = 1.0
    n_idx = np.arange(dim, dtype=np.float64)
    assert abs(float(np.sum(n_idx * np.abs(b0) ** 2)) - 2.0) < 1e-14
    assert abs(float(np.sum(n_idx * np.abs(b1) ** 2)) - 2.0) < 1e-14
    F_bin_010 = near_optimal_petz_fidelity(b0, b1, kraus[:10])
    kraus_001 = pure_loss_kraus(0.01, dim, k_max=10)
    F_bin_001 = near_optimal_petz_fidelity(b0, b1, kraus_001)
    ratio_quad = (1.0 - F_bin_010) / (1.0 - F_bin_001)
    assert ratio_quad > 70.0
    print(
        f"  Binomial code (L=1, nbar=2.0, rank 4): 1-F_Petz(0.10)={1.0-F_bin_010:.6e}, "
        f"1-F_Petz(0.01)={1.0-F_bin_001:.6e} (ratio={ratio_quad:.1f} -> O(gamma^2))"
    )

    # 2N-component cat codes (spacing S = N: corrects L = N - 1 photon losses)
    def build_cat(N_rot: int, alpha: float) -> tuple[np.ndarray, np.ndarray, float]:
        log_fact = np.array([math.lgamma(n + 1) for n in range(dim)], dtype=np.float64)
        c0 = np.zeros(dim, dtype=np.complex128)
        c1 = np.zeros(dim, dtype=np.complex128)
        step = 2 * N_rot
        for n in range(0, dim, step):
            c0[n] = math.exp(-0.5 * alpha * alpha + n * math.log(alpha) - 0.5 * log_fact[n])
        for n in range(N_rot, dim, step):
            c1[n] = math.exp(-0.5 * alpha * alpha + n * math.log(alpha) - 0.5 * log_fact[n])
        c0 /= np.linalg.norm(c0)
        c1 /= np.linalg.norm(c1)
        nb = 0.5 * float(np.sum(n_idx * (np.abs(c0) ** 2 + np.abs(c1) ** 2)))
        return c0, c1, nb

    c0_low, c1_low, nb_cat_low = build_cat(2, 1.537)
    F_cat_low = near_optimal_petz_fidelity(c0_low, c1_low, kraus[:16])
    c0_6, c1_6, nb_cat_6 = build_cat(3, math.sqrt(5.0))
    F_cat_6 = near_optimal_petz_fidelity(c0_6, c1_6, kraus[:26])

    # Higher-order binomial code (L=2, S=3, nbar = 4.5): |0_L>=(|0>+sqrt(3)|6>)/2, |1_L>=(sqrt(3)|3>+|9>)/2
    b2_0 = np.zeros(dim, dtype=np.complex128); b2_0[0] = 0.5; b2_0[6] = math.sqrt(3.0) / 2.0
    b2_1 = np.zeros(dim, dtype=np.complex128); b2_1[3] = math.sqrt(3.0) / 2.0; b2_1[9] = 0.5
    nb_b2 = 0.5 * float(np.sum(n_idx * (np.abs(b2_0) ** 2 + np.abs(b2_1) ** 2)))
    assert abs(nb_b2 - 4.5) < 1e-14
    F_bin2_010 = near_optimal_petz_fidelity(b2_0, b2_1, kraus[:18])

    # Finite-energy square & hexagonal GKP codes at nbar ~ 5.0 (Delta = sqrt(0.5 * ln(1 + 1/5)))
    delta_5 = math.sqrt(0.5 * math.log(1.0 + 1.0 / 5.0))
    sq0, sq1, nb_sq = build_gkp_codewords("square", delta_5, dim=dim, m_range=6)
    hx0, hx1, nb_hx = build_gkp_codewords("hexagonal", delta_5, dim=dim, m_range=6)
    assert abs(nb_sq - 5.0) < 0.05 and abs(nb_hx - 5.0) < 0.05
    F_sq_010 = near_optimal_petz_fidelity(sq0, sq1, kraus)
    F_hx_010 = near_optimal_petz_fidelity(hx0, hx1, kraus)

    # Strict hierarchy at gamma = 0.10, moderate energy (nbar <= 5):
    # Hexagonal GKP < Square GKP < Binomial(L=2) < Cat(N=3, 6-comp) < Unencoded Fock-01!
    assert (1.0 - F_hx_010) < (1.0 - F_sq_010) < (1.0 - F_bin2_010) < (1.0 - F_cat_6) < (1.0 - F_id_01)
    # Also note all beat unencoded break-even F_id_01, and Hex-GKP beats Sq-GKP by > 1.8x!
    assert (1.0 - F_sq_010) / (1.0 - F_hx_010) > 1.8
    print(f"  Cat (N=2, alpha=1.537, nbar={nb_cat_low:.3f}):   1-F_Petz(0.10) = {1.0 - F_cat_low:.6e}")
    print(f"  Cat (N=3, alpha=sqrt5, nbar={nb_cat_6:.3f}):   1-F_Petz(0.10) = {1.0 - F_cat_6:.6e}")
    print(f"  Binomial (L=2, nbar={nb_b2:.3f}):           1-F_Petz(0.10) = {1.0 - F_bin2_010:.6e}")
    print(f"  Square GKP (nbar={nb_sq:.4f}):             1-F_Petz(0.10) = {1.0 - F_sq_010:.6e}")
    print(f"  Hexagonal GKP (nbar={nb_hx:.4f}):          1-F_Petz(0.10) = {1.0 - F_hx_010:.6e}")
    print(f"  Verified strict ordering at gamma=0.10, nbar<=5: Hex-GKP < Sq-GKP < Bin(L=2) < Cat(N=3) < Fock-01 (Sq/Hex ratio = {(1-F_sq_010)/(1-F_hx_010):.3f}x)")


def verify_infinite_energy_exponents_and_packing() -> None:
    print("[3] Infinite-energy GKP dual-lattice theta series (Zheng et al. 2024 Eq. 22) & 2D lattice packing")
    # For single-mode qubit GKP (d_L = 2), symplectic dual lattice Lambda^perp has det = 1/2:
    #   Square:    basis (1/sqrt(2), 0), (0, 1/sqrt(2)) => |x_min|^2 = 1/2, kissing m = 4
    #   Hexagonal: basis (1/3^{1/4}, 0), (1/(2*3^{1/4}), sqrt(3)/(2*3^{1/4})) => |x_min|^2 = 1/sqrt(3), m = 6
    def theta_proxy(lattice: str, gamma: float, R: int = 8) -> float:
        factor = math.pi * (1.0 - gamma) / gamma
        if lattice == "square":
            b1 = (1.0 / math.sqrt(2.0), 0.0)
            b2 = (0.0, 1.0 / math.sqrt(2.0))
        else:
            s = 1.0 / (3.0 ** 0.25)
            b1 = (s, 0.0)
            b2 = (0.5 * s, 0.5 * math.sqrt(3.0) * s)
        tot = 0.0
        for m in range(-R, R + 1):
            for n in range(-R, R + 1):
                if m == 0 and n == 0:
                    continue
                x = m * b1[0] + n * b2[0]
                y = m * b1[1] + n * b2[1]
                r2 = x * x + y * y
                tot += math.exp(-factor * r2)
        return 0.25 * tot

    # Cell area pi, so nearest-neighbor length squared is 2*pi/sqrt(3).
    length2=2*math.pi/math.sqrt(3)
    assert abs(length2*math.sqrt(3)/2-math.pi)<1e-12
    print("Finite-packet infimum bound, Gaussian tail coefficient",length2/8)
    c_sq_exact = math.pi / 2.0
    c_hex_exact = math.pi / math.sqrt(3.0)
    for g in (0.10, 0.05, 0.02):
        e_sq = theta_proxy("square", g)
        e_hx = theta_proxy("hexagonal", g)
        assert e_hx < e_sq
        eff_sq = -g * math.log(e_sq)
        eff_hx = -g * math.log(e_hx)
        print(
            f"  gamma={g:4.2f}: eps_sq={e_sq:.4e} (-g ln eps={eff_sq:.5f}), "
            f"eps_hex={e_hx:.4e} (-g ln eps={eff_hx:.5f})"
        )
    # Check convergence to pi/2 and pi/sqrt(3) at gamma = 0.005
    g_small = 0.005
    assert abs(-g_small * math.log(theta_proxy("square", g_small)) - c_sq_exact) < 0.02
    assert abs(-g_small * math.log(theta_proxy("hexagonal", g_small)) - c_hex_exact) < 0.02
    print(f"  Perturbative theta exponents only: c_sq = pi/2 = {c_sq_exact:.8f}, c_hex = pi/sqrt(3) = {c_hex_exact:.8f} (ratio {c_hex_exact/c_sq_exact:.6f})")

    # Verify Thue's 2D lattice packing optimality over SL(2, R) fundamental domain:
    # Any unimodular 2D lattice is represented by tau = x + i y with |x| <= 1/2, |tau| >= 1, y > 0.
    # Shortest nonzero vector squared = 1 / y (since |m + n tau|^2 / y >= 1 / y with equality at (m,n)=(1,0)).
    # Thus max |Lambda_0^perp|_min^2 = max (1/y) = 1 / (sqrt(3)/2) = 2/sqrt(3) uniquely at x = +-1/2, y = sqrt(3)/2!
    xs = np.linspace(-0.5, 0.5, 401)
    best_min_r2 = 0.0
    best_tau = (0.0, 1.0)
    for x in xs:
        y_min = math.sqrt(1.0 - x * x)
        for y in (y_min, y_min + 0.1, y_min + 0.5):
            # Shortest nonzero vector squared of unit-area lattice Z + Z tau normalized by sqrt(y)
            r2 = 1.0 / y
            if r2 > best_min_r2:
                best_min_r2 = r2
                best_tau = (x, y)
    assert abs(best_min_r2 - 2.0 / math.sqrt(3.0)) < 1e-12
    print(f"  2D symplectic lattice packing max (Thue): max |Lambda_0|_min^2 = {best_min_r2:.8f} = 2/sqrt(3) at tau=({best_tau[0]:+.3f}, {best_tau[1]:.6f})")


def main() -> None:
    t0 = time.perf_counter()
    verify_pure_loss_and_codes()
    verify_infinite_energy_exponents_and_packing()
    dt = time.perf_counter() - t0
    print(f"Elapsed: {dt:.4f} s")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
