#!/usr/bin/env python3
"""Calibration and CMI-profile checker for 1D amplitude-damped random circuits.

The revised question is restricted to 0 < gamma < 3/5. The high-noise
endpoint result in Pu et al., arXiv:2612.01582, Supplement V, Theorem 2,
Eq. (S54), uses a full intervening buffer and Haar gates on unmatched sites.
Our circuit leaves unmatched sites idle before noise. These finite numerical
checks neither prove a depth-uniform estimate nor test that theorem.

The program checks channel identities, samples six-qubit output profiles
in bits, tests the CMI chain rule and Pinsker's inequality, and includes
noiseless, parity and reset controls. Use --check-cmi for a JSON input.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time

import numpy as np


def amplitude_damping_kraus(gamma: float) -> tuple[np.ndarray, np.ndarray]:
    """Return Kraus operators (K0, K1) of single-qubit amplitude damping N_gamma."""
    K0 = np.array([[1.0, 0.0], [0.0, math.sqrt(1.0 - gamma)]], dtype=np.complex128)
    K1 = np.array([[0.0, math.sqrt(gamma)], [0.0, 0.0]], dtype=np.complex128)
    return K0, K1


def haar_unitary(dim: int, rng: np.random.Generator) -> np.ndarray:
    """Draw a Haar-random unitary in U(dim) via Mezzadri's QR algorithm."""
    Z = (rng.standard_normal((dim, dim)) + 1j * rng.standard_normal((dim, dim))) / math.sqrt(2.0)
    Q, R = np.linalg.qr(Z)
    d = np.diag(R)
    phases = d / np.abs(d)
    return Q * phases[None, :]


def apply_2q_unitary(rho: np.ndarray, U: np.ndarray, q0: int, q1: int, n: int) -> np.ndarray:
    """Apply a 4x4 unitary U to qubits (q0, q1) of an n-qubit density matrix."""
    t = rho.reshape([2] * (2 * n))
    U4 = U.reshape(2, 2, 2, 2)
    # Left multiply on ket indices (q0, q1)
    t = np.tensordot(U4, t, axes=([2, 3], [q0, q1]))
    # Move new axes (0, 1) back to (q0, q1)
    t = np.moveaxis(t, [0, 1], [q0, q1])
    # Right multiply by U^dagger on bra indices (n + q0, n + q1)
    t = np.tensordot(U4.conj(), t, axes=([2, 3], [n + q0, n + q1]))
    t = np.moveaxis(t, [0, 1], [n + q0, n + q1])
    return t.reshape(1 << n, 1 << n)


def apply_1q_channel(rho: np.ndarray, kraus: tuple[np.ndarray, ...], q: int, n: int) -> np.ndarray:
    """Apply a single-qubit Kraus channel to qubit q of an n-qubit density matrix."""
    t = rho.reshape([2] * (2 * n))
    acc = np.zeros_like(t)
    for K in kraus:
        tk = np.tensordot(K, t, axes=([1], [q]))
        tk = np.moveaxis(tk, 0, q)
        tk = np.tensordot(K.conj(), tk, axes=([1], [n + q]))
        tk = np.moveaxis(tk, 0, n + q)
        acc += tk
    return acc.reshape(1 << n, 1 << n)


def run_1d_brickwall_circuit(
    n: int,
    depth: int,
    gamma: float,
    rng: np.random.Generator,
    init_state: np.ndarray | None = None,
) -> np.ndarray:
    """Simulate a depth-d 1D brick-wall Haar-random circuit with amplitude damping."""
    dim = 1 << n
    if init_state is None:
        rho = np.zeros((dim, dim), dtype=np.complex128)
        rho[0, 0] = 1.0
    else:
        rho = init_state.copy()
    kraus = amplitude_damping_kraus(gamma)
    for layer in range(depth):
        start = layer % 2
        for q in range(start, n - 1, 2):
            U = haar_unitary(4, rng)
            rho = apply_2q_unitary(rho, U, q, q + 1, n)
        if gamma > 0.0:
            for q in range(n):
                rho = apply_1q_channel(rho, kraus, q, n)
    return rho


def shannon_entropy_bits(probs: np.ndarray) -> float:
    """Shannon entropy H(P) in bits (base-2) with 0 log 0 = 0."""
    p = probs[probs > 1e-15]
    return float(-np.sum(p * np.log2(p)))


def marginal_probs(probs: np.ndarray, n: int, keep: list[int]) -> np.ndarray:
    """Marginalize an n-bit probability vector onto qubit subset `keep`."""
    t = probs.reshape([2] * n)
    drop = tuple(q for q in range(n) if q not in keep)
    if not drop:
        return probs.copy()
    return np.sum(t, axis=drop).reshape(-1)


def cmi_and_pinsker(
    probs: np.ndarray, n: int, X: list[int], Y: list[int], Z: list[int]
) -> tuple[float, float]:
    """Compute numerical classical CMI I(X:Z|Y) (bits) and L1 Markov error ||P_{XYZ} - P_X P_{Y|X} P_{Z|Y}||_1."""
    assert sorted(X + Y + Z) == list(range(n))
    p_XY = marginal_probs(probs, n, sorted(X + Y))
    p_YZ = marginal_probs(probs, n, sorted(Y + Z))
    p_Y = marginal_probs(probs, n, sorted(Y)) if Y else np.array([1.0])
    H_XY = shannon_entropy_bits(p_XY)
    H_YZ = shannon_entropy_bits(p_YZ)
    H_XYZ = shannon_entropy_bits(probs)
    H_Y = shannon_entropy_bits(p_Y) if Y else 0.0
    cmi = max(0.0, H_XY + H_YZ - H_XYZ - H_Y)

    # Reconstruct Markov approximation Q(x, y, z) = P(x, y) * P(y, z) / P(y)
    # Reshape to (2^|X|, 2^|Y|, 2^|Z|) in order X + Y + Z
    t = probs.reshape([2] * n)
    perm = X + Y + Z
    t_ord = np.transpose(t, perm).reshape(1 << len(X), 1 << len(Y), 1 << len(Z))
    pxy = np.sum(t_ord, axis=2, keepdims=True)
    pyz = np.sum(t_ord, axis=0, keepdims=True)
    py = np.sum(t_ord, axis=(0, 2), keepdims=True)
    with np.errstate(divide="ignore", invalid="ignore"):
        q_ord = np.where(py > 1e-15, (pxy * pyz) / py, 0.0)
    l1_err = float(np.sum(np.abs(t_ord - q_ord)))
    return cmi, l1_err


def compute_cmi_profile(probs: np.ndarray, n: int) -> list[dict[str, float | int]]:
    """Compute CMI I({0} : {ell..n-1} | {1..ell-1}) and Pinsker ratio for ell = 1..n-1."""
    probs = np.asarray(probs, dtype=np.float64).reshape(-1)
    assert probs.shape == (1 << n,) and abs(np.sum(probs) - 1.0) < 1e-9
    profile = []
    for ell in range(1, n):
        X = [0]
        Y = list(range(1, ell))
        Z = list(range(ell, n))
        cmi, l1_err = cmi_and_pinsker(probs, n, X, Y, Z)
        pinsker_rhs = (2.0 * math.log(2.0)) * cmi
        assert l1_err ** 2 <= pinsker_rhs + 1e-10, f"Pinsker violated: {l1_err**2} > {pinsker_rhs}"
        profile.append({"ell": ell, "cmi_bits": cmi, "markov_l1": l1_err})
    return profile


def run_calibration() -> int:
    t0 = time.perf_counter()
    print("=" * 74)
    print("CALIBRATION: CMI Decay in 1D Amplitude-Damped Random Quantum Circuits")
    print("=" * 74)

    # 1. Exact single-qubit amplitude damping & Mele et al. contraction constant c(gamma)
    print("\n[1] Single-qubit amplitude-damping channel N_gamma & Mele et al. (arXiv:2403.13927) constant:")
    I2 = np.eye(2, dtype=np.complex128)
    X2 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    Y2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    Z2 = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    paulis = [I2, X2, Y2, Z2]
    for gamma in (0.1, 0.25, 0.5, 1.0):
        K0, K1 = amplitude_damping_kraus(gamma)
        cptp_err = float(np.linalg.norm(K0.conj().T @ K0 + K1.conj().T @ K1 - I2))
        assert cptp_err < 1e-14
        # Compute Pauli transfer matrix R_{ab} = (1/2) Tr(P_a N_gamma(P_b))
        R = np.zeros((4, 4), dtype=np.float64)
        for b, Pb in enumerate(paulis):
            out = K0 @ Pb @ K0.conj().T + K1 @ Pb @ K1.conj().T
            for a, Pa in enumerate(paulis):
                R[a, b] = float(np.real(np.trace(Pa @ out)) / 2.0)
        # Non-unitality vector t = R[1:, 0] = (0, 0, gamma), diagonal D = diag(R[1:, 1:])
        t_vec = R[1:, 0]
        D_vec = np.diag(R[1:, 1:])
        c_num = float((np.sum(D_vec ** 2) + np.sum(t_vec ** 2)) / 3.0)
        c_exact = 1.0 - (4.0 * gamma - 2.0 * gamma ** 2) / 3.0
        assert abs(c_num - c_exact) < 1e-14 and c_exact < 1.0
        assert abs(t_vec[2] - gamma) < 1e-14
        print(
            f"    gamma={gamma:.2f}: CPTP err={cptp_err:.1e}, N(I)=I+{t_vec[2]:.2f}Z (non-unital), "
            f"Mele c(gamma)={c_num:.6f} < 1 [PASS]"
        )

    # 2. Sampled 1D Haar-random circuit CMI profiles (n = 6 qubits) across gamma and depth
    print("\n[2] Numerical 1D brick-wall Haar-random circuits (n = 6 qubits, 20 realizations):")
    n = 6
    n_samples = 20
    results: dict[tuple[float, int], np.ndarray] = {}
    for gamma in (0.0, 0.25, 0.5):
        for depth in (4, 8, 12):
            rng = np.random.default_rng(1000 + int(gamma * 100) * 100 + depth)
            cmi_acc = np.zeros(n - 1, dtype=np.float64)
            max_pinsker_gap = -1.0
            for _ in range(n_samples):
                rho = run_1d_brickwall_circuit(n, depth, gamma, rng)
                assert abs(float(np.real(np.trace(rho))) - 1.0) < 1e-11
                probs = np.real(np.diag(rho))
                probs = np.maximum(probs, 0.0)
                probs /= np.sum(probs)
                prof = compute_cmi_profile(probs, n)
                for idx, entry in enumerate(prof):
                    cmi_acc[idx] += float(entry["cmi_bits"])
                    gap = float(entry["markov_l1"]) ** 2 - (2.0 * math.log(2.0)) * float(entry["cmi_bits"])
                    max_pinsker_gap = max(max_pinsker_gap, gap)
            mean_cmi = cmi_acc / n_samples
            results[(gamma, depth)] = mean_cmi
            assert max_pinsker_gap < 1e-10
            vals = ", ".join(f"l={i+1}:{mean_cmi[i]:.4e}" for i in range(n - 1))
            print(f"    gamma={gamma:.2f}, d={depth:2d}: E[I(X:Z|Y)] = [{vals}]")

    # Verify strong suppression under amplitude damping vs noiseless baseline at large separation l=5
    for depth in (8, 12):
        assert results[(0.5, depth)][-1] < 0.05 * results[(0.0, depth)][-1]
        assert results[(0.25, depth)][-1] < 0.25 * results[(0.0, depth)][-1]
    print("    Amplitude damping suppresses long-range CMI (l=5) by >20x at gamma=0.5 vs gamma=0 [PASS]")

    # 3. Empirical check of Mele et al. Theorem 2 Pauli discrepancy bound
    print("\n[3] Mele et al. (arXiv:2403.13927, Thm. 2) Pauli observable decay check (n = 4, gamma = 0.25):")
    n_m = 4
    gamma_m = 0.25
    c_m = 1.0 - (4.0 * gamma_m - 2.0 * gamma_m ** 2) / 3.0
    # Observable P = Z_0 (weight |P| = 1), inputs rho = |0^4><0^4|, sigma = |1^4><1^4|
    Z0 = Z2
    for _ in range(n_m - 1):
        Z0 = np.kron(Z0, I2)
    rho0 = np.zeros((1 << n_m, 1 << n_m), dtype=np.complex128)
    rho0[0, 0] = 1.0
    sig0 = np.zeros((1 << n_m, 1 << n_m), dtype=np.complex128)
    sig0[-1, -1] = 1.0
    for depth_m in (2, 4, 6):
        rng_m = np.random.default_rng(777 + depth_m)
        sq_diffs = []
        for _ in range(25):
            # Use identical circuit gates on rho0 and sig0
            state_seed = rng_m.integers(0, 10**9)
            r_out = run_1d_brickwall_circuit(n_m, depth_m, gamma_m, np.random.default_rng(state_seed), rho0)
            s_out = run_1d_brickwall_circuit(n_m, depth_m, gamma_m, np.random.default_rng(state_seed), sig0)
            diff = float(np.real(np.trace(Z0 @ (r_out - s_out))))
            sq_diffs.append(diff ** 2)
        emp = float(np.mean(sq_diffs))
        bound = c_m ** (depth_m + 1)
        assert emp <= bound + 1e-12
        print(f"    d={depth_m}: E[(Tr(Z_0 C(rho-sigma)))^2] = {emp:.6e} <= c(0.25)^(d+1) = {bound:.6e} [PASS]")

    # 4. Negative controls
    print("\n[4] Negative controls:")
    # (a) Noiseless deep circuit retains large long-range CMI
    cmi_noiseless_l5 = results[(0.0, 12)][-1]
    assert cmi_noiseless_l5 > 0.05
    print(f"    (a) Noiseless (gamma=0, d=12) retains large CMI at l=5: {cmi_noiseless_l5:.4f} bits [PASS]")
    # (b) Global parity distribution P(x) = 2^{-(n-1)} for even-weight x: I({0}:{n-1}|rest) = 1.0 bit
    p_parity = np.zeros(1 << n, dtype=np.float64)
    for x in range(1 << n):
        if x.bit_count() % 2 == 0:
            p_parity[x] = 1.0 / (1 << (n - 1))
    cmi_par, l1_par = cmi_and_pinsker(p_parity, n, [0], list(range(1, n - 1)), [n - 1])
    assert abs(cmi_par - 1.0) < 1e-12 and abs(l1_par - 1.0) < 1e-12
    print(f"    (b) Global even-parity state (n={n}): I({{0}}:{{5}}|{{1..4}}) = {cmi_par:.6f} bits, L1 = {l1_par:.6f} [PASS]")
    # A missing intervening site destroys the parity constraint.
    partial = marginal_probs(p_parity, n, [0, 1, 3, 4, 5])
    sparse, _ = cmi_and_pinsker(partial, 5, [0], [1, 2, 3], [4])
    assert abs(sparse) < 1e-12
    print("    (b1) Marginalizing an intervening parity bit gives zero endpoint CMI [PASS]")

    # Chain rule for an ordered, contiguous left / buffer / right partition.
    # Each pair term conditions on EVERY site strictly between the endpoints.
    rng_chain = np.random.default_rng(2026)
    full = rng_chain.random(1 << n)
    full /= full.sum()
    for cut in range(1, n-1):
        for stop in range(cut+1, n):
            lhs, _ = cmi_and_pinsker(full, n, list(range(cut)), list(range(cut, stop)),
                                     list(range(stop, n)))
            rhs = 0.0
            for j in range(cut):
                for i in range(stop, n):
                    window = marginal_probs(full, n, list(range(j, i+1)))
                    rhs += cmi_and_pinsker(window, i-j+1, [0], list(range(1, i-j)), [i-j])[0]
            assert abs(lhs-rhs) < 1e-12
    print("    (b2) Full-buffer chain rule at all ten nonempty contiguous tripartitions [PASS]")

    # (c) Full reset (gamma = 1.0) yields exact zero CMI
    rho_reset = run_1d_brickwall_circuit(n, 4, 1.0, np.random.default_rng(42))
    probs_reset = np.real(np.diag(rho_reset))
    prof_reset = compute_cmi_profile(probs_reset, n)
    max_reset_cmi = max(float(e["cmi_bits"]) for e in prof_reset)
    assert max_reset_cmi < 1e-14
    print(f"    (c) Full reset limit (gamma=1.0, d=4): max CMI = {max_reset_cmi:.2e} bits [PASS]")

    dt = time.perf_counter() - t0
    print(f"\nALL CHECKS PASSED in {dt:.2f}s.")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="1D amplitude-damped random circuit CMI calibration and checker.")
    parser.add_argument(
        "--check-cmi",
        type=str,
        default=None,
        help="Path to JSON file {'n': int, 'probs': [float, ...]} to compute the numerical CMI & Pinsker profile.",
    )
    args = parser.parse_args()
    if args.check_cmi is not None:
        with open(args.check_cmi, "r", encoding="utf-8") as f:
            payload = json.load(f)
        prof = compute_cmi_profile(payload["probs"], int(payload["n"]))
        print(json.dumps(prof, indent=2))
        return 0
    return run_calibration()


if __name__ == "__main__":
    sys.exit(main())
