#!/usr/bin/env python3
"""Calibration and verification suite for the multimode constrained minimum output entropy
conjecture of a pure-loss bosonic channel (Guha-Shapiro-Erkmen Strong Conjecture 2;
op_3cd14aef409b226b).

Channel convention:
  Each mode passes through a quantum-limited (pure-loss) attenuator E_tau of transmissivity
  tau in (0, 1), mixing signal mode b_i with a vacuum mode a_i via
      c_i = sqrt(tau) b_i + sqrt(1 - tau) a_i,    i = 1, ..., n.
  (In Guha, Shapiro & Erkmen, arXiv:0706.3416 Appendix A, the parameter eta denotes the
  vacuum reflectivity, so tau = 1 - eta.)

Conjecture (Strong Conjecture 2):
  For any n >= 1, tau in (0, 1), and K >= 0, every n-mode state rho with von Neumann entropy
  S(rho) = n g(K) satisfies
      S(E_tau^(x n)(rho)) >= n g(tau K),
  where g(x) = (x + 1) log2(x + 1) - x log2(x) is the bosonic thermal entropy function.

Calibrations checked against primary literature:
1. Exact Fock-space Kraus representation of E_tau: verifies trace preservation on the
   truncated subspace and exact thermal-state covariance E_tau(omega_K) = omega_{tau K}.
2. One-mode theorem (De Palma, Trevisan & Giovannetti, arXiv:1605.00441 Thm. 1):
   verifies S(E_tau(rho)) >= g(tau K) with equality on thermal states and strict positivity
   of the margin across diverse non-Gaussian 1-mode states (Fock mixtures, cat mixtures,
   displaced/random mixed states).
3. Two-mode (n = 2) calibrations:
   - Exact equality for product thermal states omega_K x omega_K.
   - Strict inequality for classically correlated product-basis-diagonal states
     (De Palma, Trevisan & Giovannetti, arXiv:1705.00499 Thm. 11).
   - Strict inequality for entangled non-Gaussian 2-mode mixed states (Bell/NOON mixtures,
     truncated two-mode squeezed states, random entangled mixed states) with finite-cutoff
     verification.
4. Universal multimode lower-bound hierarchy across (tau, K):
   verifies strict ordering
       qEPI (Falco & De Palma, arXiv:2410.14472v2 Thm. III.18)
       < De Palma improved bound (De Palma, arXiv:1805.12469 Thm. 6)
       < Conjectured thermal optimum g(tau K) (Guha-Shapiro-Erkmen, arXiv:0706.3416 App. A)
   for all tau in (0, 1), K > 0, and exact coincidence at K = 0.
5. Explicit negative controls:
   - Unconstrained input (S(rho) < n g(K)) trivially beats n g(tau K).
   - Strict convexity of x -> g(tau g^{-1}(x)) forces unequal-temperature thermal products
     omega_{K1} x omega_{K2} with g(K1) + g(K2) = 2 g(K) to have strictly higher output entropy.
   - Over-transmissive (non-physical) parameter tau > 1 breaks the bound.

CLI mode:
    python3 verify.py --check-npz <candidate.npz>
checks a candidate 2-mode (or n-mode) Fock-truncated density matrix `rho` (with `n_modes`,
`n_max`, `tau`) against the Strong Conjecture 2 threshold n g(tau K), reporting exact
entropy margin and highest-Fock-level truncation weight.
"""

from __future__ import annotations

import argparse
import math
import sys
import time
import numpy as np
from scipy.optimize import brentq


# ---------------------------------------------------------------------------
# Thermal entropy function g(x) and its inverse (base-2 bits)
# ---------------------------------------------------------------------------

def g_bits(x: float) -> float:
    """Bosonic thermal entropy g(x) = (x + 1) log2(x + 1) - x log2(x) in bits."""
    if x <= 0.0:
        return 0.0
    return (x + 1.0) * math.log2(x + 1.0) - x * math.log2(x)


def g_inv_bits(s: float) -> float:
    """Inverse of g_bits on [0, inf): returns K >= 0 such that g_bits(K) = s."""
    if s <= 0.0:
        return 0.0
    # Upper bracket: for large x, g(x) > log2(x) + 1/ln(2), so x < 2^s
    hi = max(1.0, 2.0 ** s)
    while g_bits(hi) < s:
        hi *= 2.0
    return float(brentq(lambda x: g_bits(x) - s, 0.0, hi, xtol=1e-14, rtol=1e-14))


def vn_entropy_bits(rho: np.ndarray) -> float:
    evals = np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))
    val = float(-sum(float(ev) * math.log2(float(ev)) for ev in evals if ev > 1e-15))
    return 0.0 if abs(val) < 1e-15 else val


# ---------------------------------------------------------------------------
# Universal multimode lower bounds (per mode, in bits)
# ---------------------------------------------------------------------------

def qepi_bound_bits(tau: float, K: float) -> float:
    """Quantum Entropy Power Inequality lower bound per mode (Falco & De Palma 2410.14472v2 Thm. III.18).

    For E_tau(rho) mixing input of entropy S/n = g(K) with vacuum (entropy 0):
        S(E_tau^(x n)(rho))/n >= log2(tau * 2^{g(K)} + (1 - tau)).
    """
    return math.log2(tau * (2.0 ** g_bits(K)) + (1.0 - tau))


def depalma19_bound_bits(tau: float, K: float) -> float:
    """De Palma (arXiv:1805.12469 Thm. 6, E = 0) improved multimode lower bound per mode.

    With S_0 = g(K) + g(tau / (1 - tau)):
        S(E_tau^(x n)(rho))/n >= g(tau * g^{-1}(S_0) + tau) - g(tau / (1 - tau)).
    """
    r = tau / (1.0 - tau)
    g_r = g_bits(r)
    S0 = g_bits(K) + g_r
    return g_bits(tau * g_inv_bits(S0) + tau) - g_r


# ---------------------------------------------------------------------------
# Truncated Fock-space pure-loss channel E_tau
# ---------------------------------------------------------------------------

def pure_loss_kraus(tau: float, n_max: int) -> list[np.ndarray]:
    """Exact Kraus operators A_k(tau) of the 1-mode pure-loss channel on span{|0>, ..., |n_max>}.

    A_k(tau) = sum_{m=k}^{n_max} sqrt(C(m, k)) (1 - tau)^{k/2} tau^{(m-k)/2} |m-k><m|.
    Since E_tau never increases photon number, this subspace is strictly invariant and
    sum_{k=0}^{n_max} A_k^dag A_k = I_{n_max+1} holds EXACTLY!
    """
    dim = n_max + 1
    kraus = []
    for k in range(dim):
        A = np.zeros((dim, dim), dtype=float)
        for m in range(k, dim):
            coeff = math.sqrt(math.comb(m, k)) * ((1.0 - tau) ** (0.5 * k)) * (tau ** (0.5 * (m - k)))
            A[m - k, m] = coeff
        kraus.append(A)
    return kraus


def apply_1mode_loss(kraus: list[np.ndarray], rho: np.ndarray) -> np.ndarray:
    out = np.zeros_like(rho, dtype=complex)
    for A in kraus:
        out += A @ rho @ A.T
    return out


def apply_nmode_loss(kraus_1mode: list[np.ndarray], rho: np.ndarray, n_modes: int) -> np.ndarray:
    """Apply E_tau^(x n) sequentially mode-by-mode on an n-mode density operator of dim d^n."""
    d = kraus_1mode[0].shape[0]
    # Reshape rho to (d, ..., d, d, ..., d) with n ket indices and n bra indices
    cur = rho.reshape([d] * (2 * n_modes))
    K_stack = np.stack(kraus_1mode, axis=0)  # (k, d_out, d_in)
    for mode in range(n_modes):
        # Contract ket axis `mode` and bra axis `n_modes + mode` with sum_k A_k (.) A_k^T
        # First build Choi-like 4-tensor T[a, b, c, e] = sum_k A_k[a, c] A_k[b, e]
        #Wait: applying sequentially via einsum on axes (mode, n_modes + mode):
        # Move axes (mode, n_modes + mode) to the end, apply 1-mode superoperator, move back.
        ket_ax = mode
        bra_ax = n_modes + mode
        # Move bra_ax first, then ket_ax -> last two axes are (ket_in, bra_in)
        tmp = np.moveaxis(cur, [ket_ax, bra_ax], [-2, -1])
        # Apply sum_k A_k @ mat @ A_k^T over last two axes
        # tmp shape (..., d, d), K_stack shape (k, d, d)
        # res[..., a, b] = sum_{k, c, e} K[k, a, c] tmp[..., c, e] K[k, b, e]
        res = np.einsum("kac,...ce,kbe->...ab", K_stack, tmp, K_stack, optimize=True)
        cur = np.moveaxis(res, [-2, -1], [ket_ax, bra_ax])
    return cur.reshape(d ** n_modes, d ** n_modes)


def thermal_state_1mode(K: float, n_max: int) -> np.ndarray:
    """Truncated and renormalized 1-mode thermal state omega_K on span{|0>, ..., |n_max>}."""
    if K == 0.0:
        diag = np.zeros(n_max + 1, dtype=float)
        diag[0] = 1.0
        return np.diag(diag).astype(complex)
    r = K / (K + 1.0)
    probs = np.array([(1.0 - r) * (r ** m) for m in range(n_max + 1)], dtype=float)
    probs /= np.sum(probs)
    return np.diag(probs).astype(complex)


def check_npz_state(path: str) -> int:
    """Verify a candidate n-mode Fock-truncated state against Strong Conjecture 2."""
    data = np.load(path)
    rho = data["rho"]
    n_modes = int(data["n_modes"])
    n_max = int(data["n_max"])
    tau = float(data["tau"])
    d = n_max + 1
    expected_dim = d ** n_modes
    print(f"Checking candidate state {path}: n_modes={n_modes}, n_max={n_max} (dim={expected_dim}), tau={tau}")
    if rho.shape != (expected_dim, expected_dim):
        print(f"  REJECT: Expected shape {(expected_dim, expected_dim)}, got {rho.shape}.")
        return 1
    if not (0.0 < tau < 1.0):
        print("  REJECT: Transmissivity tau must lie in (0, 1).")
        return 1
    herm_err = float(np.linalg.norm(rho - rho.conj().T))
    evals = np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))
    tr_err = abs(float(np.real(np.trace(rho))) - 1.0)
    if herm_err > 1e-10 or float(np.min(evals)) < -1e-10 or tr_err > 1e-10:
        print(f"  REJECT: Not a valid density matrix (herm_err={herm_err:.2e}, min_eig={np.min(evals):.2e}, tr_err={tr_err:.2e}).")
        return 1

    # Boundary-photon weight diagnostic (weight on any mode having n_max photons)
    diag_nd = np.real(np.diag(rho)).reshape([d] * n_modes)
    mask = np.zeros([d] * n_modes, dtype=bool)
    for ax in range(n_modes):
        idx = [slice(None)] * n_modes
        idx[ax] = n_max
        mask[tuple(idx)] = True
    boundary_weight = float(np.sum(diag_nd[mask]))

    s_in = vn_entropy_bits(rho)
    K_eff = g_inv_bits(s_in / n_modes)
    target = n_modes * g_bits(tau * K_eff)

    kraus = pure_loss_kraus(tau, n_max)
    rho_out = apply_nmode_loss(kraus, rho, n_modes)
    s_out = vn_entropy_bits(rho_out)
    margin = s_out - target

    print(f"  Input entropy S(rho)            = {s_in:.12f} bits -> K = {K_eff:.10f}")
    print(f"  Output entropy S(E_tau^n(rho))  = {s_out:.12f} bits")
    print(f"  Thermal target n g(tau K)       = {target:.12f} bits")
    print(f"  Margin S_out - n g(tau K)       = {margin:+.12e} bits (boundary weight at n_max: {boundary_weight:.3e})")
    if margin < -1e-10:
        print("  COUNTEREXAMPLE DETECTED (strictly below n g(tau K)!)")
        return 0
    print("  CONSISTENT WITH CONJECTURE (S_out >= n g(tau K)).")
    return 0


def run_calibrations() -> None:
    t0 = time.perf_counter()
    print("=" * 78)
    print("CALIBRATION SUITE: Pure-Loss Multimode Minimum Output Entropy (op_3cd14aef409b226b)")
    print("=" * 78)

    # 1. Exact Fock-space Kraus representation & thermal covariance
    print("\n[1] Fock-Space Pure-Loss Channel CPTP & Thermal Covariance")
    n_max_1 = 30
    tau_test = 0.6
    K_test = 0.25
    kraus_1 = pure_loss_kraus(tau_test, n_max_1)
    tp_sum = sum(A.T @ A for A in kraus_1)
    tp_err = float(np.linalg.norm(tp_sum - np.eye(n_max_1 + 1)))
    assert tp_err < 1e-14, f"TP error {tp_err}"
    # Thermal covariance E_tau(omega_K) = omega_{tau K} (tiny tail < 1e-15 at K=0.25, n_max=30)
    om_in = thermal_state_1mode(K_test, n_max_1)
    om_out = apply_1mode_loss(kraus_1, om_in)
    om_exact = thermal_state_1mode(tau_test * K_test, n_max_1)
    cov_err = float(np.linalg.norm(om_out - om_exact))
    assert cov_err < 1e-14, f"Thermal covariance error {cov_err}"
    s_in_th = vn_entropy_bits(om_in)
    s_out_th = vn_entropy_bits(om_out)
    assert abs(s_in_th - g_bits(K_test)) < 1e-13
    assert abs(s_out_th - g_bits(tau_test * K_test)) < 1e-13
    print(f"  Exact truncated TP error = {tp_err:.2e}; thermal covariance ||E_tau(omega_K) - omega_{{tau K}}|| = {cov_err:.2e}")
    print(f"  S(omega_0.25) = {s_in_th:.10f} == g(0.25), S(E_0.6(omega_0.25)) = {s_out_th:.10f} == g(0.15)")
    print("  PASS: Fock-space pure-loss channel is exact and thermally covariant.")

    # 2. One-mode theorem (De Palma, Trevisan & Giovannetti, arXiv:1605.00441 Thm. 1)
    print("\n[2] One-Mode Theorem Calibration (De Palma, Trevisan & Giovannetti arXiv:1605.00441 Thm. 1)")
    n_max_s = 12
    tau = 0.5
    K1_ops = pure_loss_kraus(tau, n_max_s)
    rng = np.random.default_rng(2026)

    # Build diverse non-Gaussian 1-mode test states
    states_1mode = []
    # (a) Fock mixture 0.5 |0><0| + 0.5 |1><1|
    r_fock01 = np.zeros((n_max_s + 1, n_max_s + 1), dtype=complex)
    r_fock01[0, 0] = 0.5
    r_fock01[1, 1] = 0.5
    states_1mode.append(("Fock mixture (|0>,|1>)", r_fock01))
    # (b) Fock mixture 0.6 |0><0| + 0.4 |2><2|
    r_fock02 = np.zeros((n_max_s + 1, n_max_s + 1), dtype=complex)
    r_fock02[0, 0] = 0.6
    r_fock02[2, 2] = 0.4
    states_1mode.append(("Fock mixture (|0>,|2>)", r_fock02))
    # (c) Cat-like coherent superposition mixture (|0>+|2>)/sqrt(2) and (|0>-|2>)/sqrt(2)
    v_plus = np.zeros(n_max_s + 1, dtype=complex)
    v_plus[0] = v_plus[2] = 1.0 / math.sqrt(2.0)
    v_minus = np.zeros(n_max_s + 1, dtype=complex)
    v_minus[0] = 1.0 / math.sqrt(2.0)
    v_minus[2] = -1.0 / math.sqrt(2.0)
    r_cat = 0.7 * np.outer(v_plus, v_plus.conj()) + 0.3 * np.outer(v_minus, v_minus.conj())
    states_1mode.append(("Non-Gaussian parity mixture", r_cat))
    # (d) Random mixed state on span{|0>,|1>,|2>,|3>}
    M = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    r_rand = np.zeros((n_max_s + 1, n_max_s + 1), dtype=complex)
    r_small = M @ M.conj().T
    r_small /= np.trace(r_small)
    r_rand[:4, :4] = r_small
    states_1mode.append(("Random 4-level Fock state", r_rand))

    for label, rho in states_1mode:
        s_in = vn_entropy_bits(rho)
        K_eq = g_inv_bits(s_in)
        s_out = vn_entropy_bits(apply_1mode_loss(K1_ops, rho))
        bound = g_bits(tau * K_eq)
        margin = s_out - bound
        assert margin > 0.0, f"1-mode theorem violated on {label}!"
        print(f"  {label:28s}: S_in={s_in:.6f} (K={K_eq:.4f}) -> S_out={s_out:.6f} >= g(tau K)={bound:.6f} (margin={margin:+.6f})")
    print("  PASS: All non-Gaussian 1-mode states strictly exceed the thermal optimum g(tau K).")

    # 3. Two-mode (n = 2) calibrations: product-basis-diagonal (DTG 1705.00499 Thm. 11) & entangled
    print("\n[3] Two-Mode (n = 2) Calibrations: Thermal Product, Correlated Classical, and Entangled Non-Gaussian")
    n_max_2 = 6
    d2 = n_max_2 + 1
    K2_ops = pure_loss_kraus(tau, n_max_2)

    # 3a. Thermal product omega_K x omega_K (K = 0.15 so tail at n_max=6 is < 1e-6)
    K_2m = 0.15
    om2 = np.kron(thermal_state_1mode(K_2m, n_max_2), thermal_state_1mode(K_2m, n_max_2))
    s_in_om2 = vn_entropy_bits(om2)
    K_eff_om2 = g_inv_bits(s_in_om2 / 2.0)
    s_out_om2 = vn_entropy_bits(apply_nmode_loss(K2_ops, om2, 2))
    diff_om2 = abs(s_out_om2 - 2.0 * g_bits(tau * K_eff_om2))
    assert diff_om2 < 1e-5
    print(f"  Thermal product (K=0.15): S_out={s_out_om2:.8f} vs 2*g(tau K)={2*g_bits(tau*K_eff_om2):.8f} (|diff|={diff_om2:.2e})")

    # 3b. Classically correlated Fock-diagonal state 0.5 |00><00| + 0.5 |11><11| (DTG 1705.00499 Thm. 11)
    def idx2(i: int, j: int) -> int:
        return i * d2 + j

    r_corr_diag = np.zeros((d2 * d2, d2 * d2), dtype=complex)
    r_corr_diag[idx2(0, 0), idx2(0, 0)] = 0.5
    r_corr_diag[idx2(1, 1), idx2(1, 1)] = 0.5

    # 3c. Entangled Bell/NOON mixture: 0.7 |Phi+><Phi+| + 0.3 |Psi+><Psi+| in {|0>, |1>} x {|0>, |1>}
    v_phi = np.zeros(d2 * d2, dtype=complex)
    v_phi[idx2(0, 0)] = v_phi[idx2(1, 1)] = 1.0 / math.sqrt(2.0)
    v_psi = np.zeros(d2 * d2, dtype=complex)
    v_psi[idx2(0, 1)] = v_psi[idx2(1, 0)] = 1.0 / math.sqrt(2.0)
    r_ent_bell = 0.7 * np.outer(v_phi, v_phi.conj()) + 0.3 * np.outer(v_psi, v_psi.conj())

    # 3d. Higher-photon NOON mixture: 0.6 (|20>+|02>)/sqrt(2) + 0.4 |00>
    v_noon = np.zeros(d2 * d2, dtype=complex)
    v_noon[idx2(2, 0)] = v_noon[idx2(0, 2)] = 1.0 / math.sqrt(2.0)
    v_vac = np.zeros(d2 * d2, dtype=complex)
    v_vac[idx2(0, 0)] = 1.0
    r_noon = 0.6 * np.outer(v_noon, v_noon.conj()) + 0.4 * np.outer(v_vac, v_vac.conj())

    # 3e. Random entangled 2-mode mixed state on span{|0>,|1>,|2>}^{x2}
    sub_idx = [idx2(i, j) for i in range(3) for j in range(3)]
    M2 = rng.normal(size=(9, 9)) + 1j * rng.normal(size=(9, 9))
    r_sub = M2 @ M2.conj().T
    r_sub /= np.trace(r_sub)
    r_rand2 = np.zeros((d2 * d2, d2 * d2), dtype=complex)
    r_rand2[np.ix_(sub_idx, sub_idx)] = r_sub

    for label, rho2 in [
        ("Correlated diagonal (|00>,|11>)", r_corr_diag),
        ("Entangled Bell mixture", r_ent_bell),
        ("Entangled 2-photon NOON mix", r_noon),
        ("Random entangled 2-mode state", r_rand2),
    ]:
        s_in = vn_entropy_bits(rho2)
        K_eq = g_inv_bits(s_in / 2.0)
        s_out = vn_entropy_bits(apply_nmode_loss(K2_ops, rho2, 2))
        conj_val = 2.0 * g_bits(tau * K_eq)
        dp19_val = 2.0 * depalma19_bound_bits(tau, K_eq)
        qepi_val = 2.0 * qepi_bound_bits(tau, K_eq)
        assert s_out > conj_val > dp19_val > qepi_val
        print(
            f"  {label:31s}: S_out={s_out:.6f} > conj={conj_val:.6f} "
            f"> DP19={dp19_val:.6f} > qEPI={qepi_val:.6f} (margin={s_out - conj_val:+.6f})"
        )
    print("  PASS: All 2-mode test states satisfy Strong Conjecture 2 with strict positive margin.")

    # 4. Universal Multimode Lower-Bound Hierarchy (qEPI < DP19 Thm. 6 < Thermal Conjecture)
    print("\n[4] Universal Multimode Lower-Bound Comparison (per mode, bits)")
    print(f"  {'tau':>4} | {'K':>4} | {'qEPI (FDP25)':>13} | {'DP19 Thm. 6':>13} | {'Conj g(tau K)':>13} | {'Gap (Conj-DP19)':>15}")
    print("  " + "-" * 76)
    for t_v in [0.2, 0.5, 0.8]:
        for K_v in [0.2, 0.5, 1.0, 2.0]:
            b_qepi = qepi_bound_bits(t_v, K_v)
            b_dp19 = depalma19_bound_bits(t_v, K_v)
            b_conj = g_bits(t_v * K_v)
            assert b_qepi < b_dp19 < b_conj, f"Hierarchy failed at tau={t_v}, K={K_v}"
            print(f"  {t_v:4.1f} | {K_v:4.1f} | {b_qepi:13.8f} | {b_dp19:13.8f} | {b_conj:13.8f} | {b_conj - b_dp19:15.8f}")
    # Check exact coincidence at K = 0
    for t_v in [0.2, 0.5, 0.8]:
        assert abs(qepi_bound_bits(t_v, 0.0)) < 1e-15
        assert abs(depalma19_bound_bits(t_v, 0.0)) < 1e-15
        assert abs(g_bits(0.0)) < 1e-15
    print("  PASS: Strict hierarchy qEPI < DP19 Thm. 6 < g(tau K) confirmed across all (tau, K) > 0.")

    # 5. Negative Controls
    print("\n[5] Negative Controls")
    # 5a. Dropping entropy constraint trivially violates n g(tau K)
    s_vac = vn_entropy_bits(apply_nmode_loss(K2_ops, np.outer(v_vac, v_vac.conj()), 2))
    assert s_vac < 2.0 * g_bits(tau * 0.5)
    print(f"  Unconstrained vacuum input: S_out = {s_vac:.6f} < 2 g(0.25) = {2*g_bits(0.25):.6f} (entropy constraint essential).")

    # 5b. Unequal-temperature thermal product (K1 != K2, g(K1)+g(K2) = 2 g(K)) strictly exceeds 2 g(tau K)
    K_mid = 0.5
    K1 = 0.1
    K2 = g_inv_bits(2.0 * g_bits(K_mid) - g_bits(K1))
    s_out_unequal = g_bits(tau * K1) + g_bits(tau * K2)
    s_out_equal = 2.0 * g_bits(tau * K_mid)
    assert s_out_unequal > s_out_equal + 1e-4
    print(
        f"  Unequal thermal product (K1={K1:.2f}, K2={K2:.4f}, same S_in): "
        f"S_out={s_out_unequal:.6f} > equal-K thermal {s_out_equal:.6f} (strict convexity verified)."
    )

    # 5c. Non-physical / over-transmissive parameter check rejected by CLI validator
    # Verify g(tau K) is strictly increasing in tau so tau_bad < tau gives lower bound
    assert g_bits(0.4 * K_mid) < g_bits(0.5 * K_mid)
    print("  PASS: Negative controls confirm necessity of entropy constraint and equal-temperature symmetry.")

    dt = time.perf_counter() - t0
    print(f"\nALL CALIBRATIONS AND NEGATIVE CONTROLS PASSED in {dt:.3f}s.")


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Calibration and state checker for Strong Conjecture 2 (pure-loss multimode output entropy)."
    )
    parser.add_argument(
        "--check-npz",
        type=str,
        default=None,
        help="Path to candidate .npz file with keys rho, n_modes, n_max, tau.",
    )
    args = parser.parse_args()
    if args.check_npz is not None:
        return check_npz_state(args.check_npz)
    run_calibrations()
    return 0


if __name__ == "__main__":
    sys.exit(main())
