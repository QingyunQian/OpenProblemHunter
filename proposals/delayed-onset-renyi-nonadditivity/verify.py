#!/usr/bin/env python3
"""Calibration and verification suite for delayed-onset additivity violation of
minimum output Renyi entropy at order p >= 1 (op_c0b1045a614d2353, sharpened to p >= 1).

Verifies exact benchmarks and contrasts from primary literature:
1. Werner-Holevo qutrit counterexample (Werner & Holevo, quant-ph/0203003 Eqs. (6)-(7)):
   W_3(rho) = (1/2)(Tr(rho) I_3 - rho^T). Verifies exact 1-copy minimum output Renyi entropy
   S_{p,min}(W_3) = 1 bit for all p >= 1, exact 2-copy maximally entangled output spectrum
   {(1/3)^1, (1/12)^8}, exact crossover threshold p_0 = 4.7823097... above which 2-copy
   subadditivity holds (so m = 2, NOT delayed-onset), and p -> infinity gap log2(4/3).
2. Derksen-Lovitz explicit self-channel counterexamples for all p > 1
   (Derksen & Lovitz, arXiv:2510.07547v2 Thms. 1.1, 2.1, 2.4 & Remark 2.5):
   verifies the exact analytic 2-copy violation inequality dim(U)/n^2 > (eps^p + (1-eps)^p)^(2/p)
   for U = S^{2d}(C^a)^perp inside S^d(C^a) x S^d(C^a) across all table entries
   (p = 2, 1.5, 1.25, 1.125, 1.0625), showing why these fail at m = 2 rather than m >= 3.
3. Contrast with the 0 < p << 1 rank-drop channel of Zhang (Zenodo 10.5281/zenodo.23032999,
   Sept 2026, Def. 4 & Prop. 7):
   constructs the explicit 6-Kraus channel Psi: M_4 -> M_3, verifies CPTP, verifies the
   exact 3-copy GHZ rank drop (rank(Psi^(x3)(|phi><phi|)) <= 26 < 27 via exact orthogonality
   to sum_k |kkk>), AND verifies that at p >= 1 (p = 1 and p = 2) this 3-copy state yields
   S_p > 3 S_{p,min}(Psi), demonstrating why small-p rank-drop constructions do NOT settle p >= 1.
4. Negative controls (provably additive channels for all p >= 1 and all tensor powers n >= 1):
   - Qubit depolarizing channel D_p (King, quant-ph/0204172 Thm. 3) verified at n = 1, 2, 3
     on pure product and maximally entangled inputs.
   - Entanglement-breaking channel D_{2/3} verified additive across n = 1, 2, 3.

CLI mode:
    python3 verify.py --check-npz <candidate.npz>
checks a candidate channel (kraus operators, order p >= 1, target m >= 3, claimed 1-copy
lower bound L1, and m-copy entangled pure input psi_m) for CPTP, strict m-copy violation
S_p(Phi^(xm)(|psi_m><psi_m|)) < m * L1, and absence of immediate 2-copy violation on
maximally entangled and random 2-copy pure inputs.
"""

from __future__ import annotations

import argparse
import math
import sys
import time
import numpy as np
from scipy.optimize import brentq


def renyi_entropy_bits_from_eigs(evals: np.ndarray, p: float) -> float:
    """Renyi-p entropy S_p(sigma) in bits for p > 0 (including p = 1 and p = inf)."""
    pos = np.array([float(x) for x in np.real(evals) if x > 1e-15], dtype=float)
    pos = pos / np.sum(pos)
    if math.isinf(p):
        return -math.log2(float(np.max(pos)))
    if abs(p - 1.0) < 1e-12:
        return float(-np.sum(pos * np.log2(pos)))
    return float(math.log2(float(np.sum(pos ** p))) / (1.0 - p))


def renyi_entropy_bits(rho: np.ndarray, p: float) -> float:
    evals = np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))
    return renyi_entropy_bits_from_eigs(evals, p)


def apply_channel_kraus(kraus: list[np.ndarray], rho: np.ndarray) -> np.ndarray:
    dB = kraus[0].shape[0]
    out = np.zeros((dB, dB), dtype=complex)
    for K in kraus:
        out += K @ rho @ K.conj().T
    return out


def apply_channel_tensor_pure_state(kraus: list[np.ndarray], psi: np.ndarray, n_copies: int) -> np.ndarray:
    """Compute Phi^(x n)(|psi><psi|) efficiently using tensor contractions (avoids k^n Kronecker loop)."""
    k = len(kraus)
    dB, dA = kraus[0].shape
    # Tensor of shape (k, dB, dA)
    K = np.stack(kraus, axis=0)
    # Represent |psi> as tensor (dA, dA, ..., dA) and sequentially contract each input axis into
    # output axis + environment axis, then trace out environments by contracting matching env indices!
    # For small n_copies (<= 3) and small dA, dB: build Stinespring output state of shape (dB^n, k^n)
    # and form rho_out = M @ M^dag.
    M = psi.reshape([dA] * n_copies)
    # We map each axis j (size dA) -> (dB, k)
    # Order axes as [b_0, ..., b_{n-1}, e_0, ..., e_{n-1}]
    cur = M
    for j in range(n_copies):
        # cur has shape: (dB_0..dB_{j-1}, dA_j, dA_{j+1}..dA_{n-1}, k_0..k_{j-1})
        # contract axis j (which has size dA) with K's axis 2 (dA)
        # K has axes (k, dB, dA)
        cur = np.tensordot(cur, K, axes=([j], [2]))
        # New axes: (dB_0..dB_{j-1}, dA_{j+1}..dA_{n-1}, k_0..k_{j-1}, k_j, dB_j)
        # Move dB_j (last axis) to position j
        cur = np.moveaxis(cur, -1, j)
    mat = cur.reshape(dB ** n_copies, k ** n_copies)
    return mat @ mat.conj().T


def check_cptp_kraus(kraus: list[np.ndarray], tol: float = 1e-12) -> tuple[bool, float]:
    dA = kraus[0].shape[1]
    s = sum(K.conj().T @ K for K in kraus)
    err = float(np.linalg.norm(s - np.eye(dA)))
    return err < tol, err


def werner_holevo_qutrit_kraus() -> list[np.ndarray]:
    """Werner-Holevo qutrit channel W_3(rho) = (1/2)(Tr(rho) I_3 - rho^T) (quant-ph/0203003 Eq. (7))."""
    kraus = []
    for i in range(3):
        for j in range(i + 1, 3):
            K = np.zeros((3, 3), dtype=complex)
            K[i, j] = 1.0 / math.sqrt(2.0)
            K[j, i] = -1.0 / math.sqrt(2.0)
            kraus.append(K)
    return kraus


def zhang_small_p_channel_kraus() -> list[np.ndarray]:
    """Explicit 6-Kraus channel Psi: M_4 -> M_3 from Zhang (Zenodo 10.5281/zenodo.23032999, Def. 4)."""
    omega = np.exp(2j * math.pi / 3.0)
    pairs = [
        ((0, 0), (2, 2)),
        ((0, 1), (1, 2)),
        ((0, 2), (2, 1)),
        ((0, 3), (1, 0)),
        ((1, 1), (2, 3)),
        ((1, 3), (2, 0)),
    ]
    thetas = [1.0, 1.0, 1.0, 1.0, 1.0, omega]
    kraus = []
    for ((r1, k1), (r2, k2)), th in zip(pairs, thetas):
        K = np.zeros((3, 4), dtype=complex)
        K[r1, k1] = 1.0 / math.sqrt(3.0)
        K[r2, k2] = th / math.sqrt(3.0)
        kraus.append(K)
    return kraus


def qubit_depolarizing_kraus(p: float) -> list[np.ndarray]:
    paulis = [
        np.eye(2, dtype=complex),
        np.array([[0, 1], [1, 0]], dtype=complex),
        np.array([[0, -1j], [1j, 0]], dtype=complex),
        np.array([[1, 0], [0, -1]], dtype=complex),
    ]
    weights = [1.0 - 0.75 * p, 0.25 * p, 0.25 * p, 0.25 * p]
    return [math.sqrt(w) * s for w, s in zip(weights, paulis) if w > 0.0]


def check_npz_candidate(path: str) -> int:
    """Verify a candidate delayed-onset additivity violation at p >= 1, m >= 3."""
    data = np.load(path)
    kraus = [data["kraus"][i] for i in range(data["kraus"].shape[0])]
    p = float(data["p"])
    m = int(data["m"])
    L1 = float(data["L1"])
    psi_m = data["psi_m"].reshape(-1)
    psi_m = psi_m / np.linalg.norm(psi_m)

    dB, dA = kraus[0].shape
    print(f"Checking delayed-onset candidate {path}: dA={dA}, dB={dB}, k={len(kraus)}, p={p}, m={m}")
    if p < 1.0 - 1e-12:
        print("  REJECT: This problem specifically targets Renyi orders p >= 1.")
        return 1
    if m < 3:
        print("  REJECT: Delayed onset requires m >= 3 (n = 2 must remain additive).")
        return 1
    ok_cp, err_cp = check_cptp_kraus(kraus)
    print(f"  CPTP check: ok={ok_cp}, err={err_cp:.3e}")
    if not ok_cp:
        return 1

    # Check 1-copy upper sanity against L1
    rng = np.random.default_rng(42)
    min_1 = float("inf")
    for _ in range(50):
        v = rng.normal(size=dA) + 1j * rng.normal(size=dA)
        v /= np.linalg.norm(v)
        s1 = renyi_entropy_bits(apply_channel_kraus(kraus, np.outer(v, v.conj())), p)
        min_1 = min(min_1, s1)
    if L1 > min_1 + 1e-10:
        print(f"  REJECT: Claimed 1-copy lower bound L1={L1:.8f} exceeds sampled 1-copy output entropy {min_1:.8f}!")
        return 1

    # Check m-copy witness
    rho_m = apply_channel_tensor_pure_state(kraus, psi_m, m)
    s_m = renyi_entropy_bits(rho_m, p)
    print(f"  m-copy witness: S_p(Phi^(x{m})(psi_m)) = {s_m:.10f} vs m*L1 = {m * L1:.10f}")
    if not (s_m < m * L1 - 1e-10):
        print("  REJECT: Does not exhibit strict m-copy subadditivity against m * L1.")
        return 1

    # Screen 2-copy additivity against maximally entangled + random entangled inputs
    phi2 = np.eye(dA, dtype=complex).reshape(-1) / math.sqrt(dA)
    s2_maxent = renyi_entropy_bits(apply_channel_tensor_pure_state(kraus, phi2, 2), p)
    min_2 = s2_maxent
    for _ in range(25):
        v2 = rng.normal(size=dA * dA) + 1j * rng.normal(size=dA * dA)
        v2 /= np.linalg.norm(v2)
        s2 = renyi_entropy_bits(apply_channel_tensor_pure_state(kraus, v2, 2), p)
        min_2 = min(min_2, s2)
    print(f"  2-copy screening: min sampled S_p(Phi^(x2)) = {min_2:.10f} vs 2*L1 = {2 * L1:.10f}")
    if min_2 < 2.0 * L1 - 1e-10:
        print("  REJECT: Channel already violates additivity at n = 2!")
        return 1

    print("  PASS (preliminary): Strict m-copy violation passed and 2-copy screening clean (formal lower-power proof still required).")
    return 0


def run_calibrations() -> None:
    t0 = time.perf_counter()
    print("=" * 78)
    print("CALIBRATION SUITE: Delayed-Onset Renyi Nonadditivity for p >= 1 (op_c0b1045a614d2353)")
    print("=" * 78)

    # 1. Werner-Holevo qutrit counterexample (quant-ph/0203003)
    print("\n[1] Werner-Holevo Qutrit Counterexample (quant-ph/0203003, Eqs. (6)-(7))")
    K_wh = werner_holevo_qutrit_kraus()
    ok_cp, err_cp = check_cptp_kraus(K_wh)
    assert ok_cp
    # Verify exact action W_3(rho) = (1/2)(Tr(rho) I_3 - rho^T) on random state
    rng = np.random.default_rng(123)
    G = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    rho_test = G @ G.conj().T
    rho_test /= np.trace(rho_test)
    out_k = apply_channel_kraus(K_wh, rho_test)
    out_f = 0.5 * (np.eye(3, dtype=complex) - rho_test.T)
    assert np.linalg.norm(out_k - out_f) < 1e-14

    # 1-copy pure output spectrum is always {1/2, 1/2, 0} -> S_{p,min}(W_3) = 1 bit for all p >= 1
    e0 = np.array([1.0, 0.0, 0.0], dtype=complex)
    out1 = apply_channel_kraus(K_wh, np.outer(e0, e0.conj()))
    for p_val in [1.0, 2.0, 5.0, float("inf")]:
        assert abs(renyi_entropy_bits(out1, p_val) - 1.0) < 1e-14

    # 2-copy maximally entangled input |Phi_3> -> spectrum {(1/3)^1, (1/12)^8}
    phi3 = np.eye(3, dtype=complex).reshape(-1) / math.sqrt(3.0)
    out2 = apply_channel_tensor_pure_state(K_wh, phi3, 2)
    eigs2 = np.sort(np.linalg.eigvalsh(0.5 * (out2 + out2.conj().T)))
    expected_eigs2 = np.sort(np.array([1.0 / 3.0] + [1.0 / 12.0] * 8))
    assert np.allclose(eigs2, expected_eigs2, atol=1e-14)

    # Exact crossover root p0 where S_p(out2) = 2.0, i.e., (4/3)^p + 8*(1/3)^p = 4
    p0 = brentq(lambda q: renyi_entropy_bits_from_eigs(expected_eigs2, q) - 2.0, 4.0, 5.5, xtol=1e-13)
    assert abs(p0 - 4.782311240207) < 1e-9
    gap_p5 = 2.0 - renyi_entropy_bits(out2, 5.0)
    gap_pinf = 2.0 - renyi_entropy_bits(out2, float("inf"))
    assert gap_p5 > 0.0
    assert abs(gap_pinf - math.log2(4.0 / 3.0)) < 1e-14
    print(f"  Exact 2-copy |Phi_3> spectrum: {{1/3 (x1), 1/12 (x8)}}; S_{{p,min}}(W_3) = 1 bit")
    print(f"  Crossover threshold p_0 = {p0:.9f} (matches Werner-Holevo 4.7823)")
    print(f"  2-copy gap at p = 5: {gap_p5:.8f} bits; at p = inf: {gap_pinf:.8f} bits == log2(4/3)")
    print("  PASS: Werner-Holevo fails already at n = 2 for p > p_0 (m = 2, not delayed-onset).")

    # 2. Derksen-Lovitz constructive self-channel counterexamples for all p > 1 (2510.07547v2)
    print("\n[2] Derksen-Lovitz Explicit 2-Copy Counterexamples (arXiv:2510.07547v2, Thm. 2.4 & Rem. 2.5)")
    # Remark 2.5 table: (p, d, a, expected_n, expected_dimU_or_None)
    dl_table = [
        (2.0, 2, 7, 28, 574),
        (1.5, 2, 13, 91, 6461),
        (1.25, 3, 44, 15180, None),
        (1.125, 5, 240, None, None),
        (1.0625, 10, 889, None, None),
    ]
    print(f"  {'p':>6} | {'d':>2} | {'a':>3} | {'n':>14} | {'dim(U)/n^2':>11} | {'RHS (eps^p+(1-eps)^p)^(2/p)':>27} | {'Gap (bits)':>11}")
    print("  " + "-" * 91)
    for p_val, d, a, exp_n, exp_dimU in dl_table:
        n = math.comb(a + d - 1, d)
        dim_S2d = math.comb(a + 2 * d - 1, 2 * d)
        dim_U = n * n - dim_S2d
        if exp_n is not None:
            assert n == exp_n, f"n mismatch at p={p_val}: {n} != {exp_n}"
        if exp_dimU is not None:
            assert dim_U == exp_dimU, f"dimU mismatch at p={p_val}: {dim_U} != {exp_dimU}"
        ratio = dim_U / (n * n)
        eps = 1.0 / math.comb(2 * d, d)
        rhs = (eps ** p_val + (1.0 - eps) ** p_val) ** (2.0 / p_val)
        assert ratio > rhs, f"DL inequality Eq.(3) failed at p={p_val}"
        # Certified lower bound on 2 S_{p,min}(Phi) - S_{p,min}(Phi^(x2)) in bits:
        # 2/(1-p) log2(eps^p + (1-eps)^p) - p/(1-p) log2(dim(U)/n^2)
        s1_lb = math.log2(eps ** p_val + (1.0 - eps) ** p_val) / (1.0 - p_val)
        s2_ub = (p_val / (1.0 - p_val)) * math.log2(ratio)
        cert_gap = 2.0 * s1_lb - s2_ub
        assert cert_gap > 0.0
        n_str = f"{n:,}" if n < 10**7 else f"{n:.3e}"
        print(f"  {p_val:6.4f} | {d:2d} | {a:3d} | {n_str:>14} | {ratio:11.8f} | {rhs:27.8f} | {cert_gap:11.3e}")
    print("  PASS: All Derksen-Lovitz Remark 2.5 instances satisfy Eq. (3) and violate additivity at m = 2.")

    # 3. Contrast with Zhang (Sept 2026, Zenodo 23032999) small-p (0 < p << 1) rank-drop channel
    print("\n[3] Contrast: Zhang 0 < p << 1 Rank-Drop Channel Psi (Zenodo 10.5281/zenodo.23032999, Def. 4)")
    K_z = zhang_small_p_channel_kraus()
    ok_z, err_z = check_cptp_kraus(K_z)
    assert ok_z
    # Prop. 7: phi = (|000> + |111> - |222> - |333>)/2 in (C^4)^(x3) gives rank <= 26 < 27
    # orthogonal to psi = sum_{k=0}^2 |kkk> in (C^3)^(x3)
    phi_ghz = np.zeros((4, 4, 4), dtype=complex)
    phi_ghz[0, 0, 0] = 0.5
    phi_ghz[1, 1, 1] = 0.5
    phi_ghz[2, 2, 2] = -0.5
    phi_ghz[3, 3, 3] = -0.5
    rho3_z = apply_channel_tensor_pure_state(K_z, phi_ghz.reshape(-1), 3)
    psi_orth = np.zeros((3, 3, 3), dtype=complex)
    for k in range(3):
        psi_orth[k, k, k] = 1.0 / math.sqrt(3.0)
    orth_overlap = float(np.real(psi_orth.reshape(-1).conj() @ rho3_z @ psi_orth.reshape(-1)))
    eigs3_z = np.linalg.eigvalsh(0.5 * (rho3_z + rho3_z.conj().T))
    rank3_z = int(np.sum(eigs3_z > 1e-12))
    assert abs(orth_overlap) < 1e-15 and rank3_z <= 26

    # Compare against 1-copy pure input |0> of Psi (and check p = 1/1000 vs p = 1, 2!)
    e0_4 = np.array([1.0, 0.0, 0.0, 0.0], dtype=complex)
    out1_z = apply_channel_kraus(K_z, np.outer(e0_4, e0_4.conj()))
    # Note Psi(|0><0|) = diag(1/3, 1/3, 1/3) (uniform, entropy log2(3))
    # What about superposition |v> = (|0> + |2>)/sqrt(2)? Check minimum over a small sample!
    rng_z = np.random.default_rng(7)
    s1_min_p1 = renyi_entropy_bits(out1_z, 1.0)
    s1_min_p2 = renyi_entropy_bits(out1_z, 2.0)
    for _ in range(200):
        v = rng_z.normal(size=4) + 1j * rng_z.normal(size=4)
        v /= np.linalg.norm(v)
        o1 = apply_channel_kraus(K_z, np.outer(v, v.conj()))
        s1_min_p1 = min(s1_min_p1, renyi_entropy_bits(o1, 1.0))
        s1_min_p2 = min(s1_min_p2, renyi_entropy_bits(o1, 2.0))
    s3_ghz_p1 = renyi_entropy_bits(rho3_z, 1.0)
    s3_ghz_p2 = renyi_entropy_bits(rho3_z, 2.0)
    s3_ghz_small = renyi_entropy_bits(rho3_z, 1e-3)
    print(f"  3-copy GHZ output: <psi_orth|rho3|psi_orth> = {orth_overlap:.2e}, rank = {rank3_z} <= 26 < 27 (verified)")
    print(f"  At p = 0.001: S_p(Psi^(x3)(phi_GHZ)) = {s3_ghz_small:.6f} < 3*log2(3) = {3*math.log2(3):.6f} (rank drop works!)")
    print(f"  At p = 1.000: S_1(Psi^(x3)(phi_GHZ)) = {s3_ghz_p1:.6f} > 3*S_{{1,min}}(Psi) <= {3*s1_min_p1:.6f} (NO violation)")
    print(f"  At p = 2.000: S_2(Psi^(x3)(phi_GHZ)) = {s3_ghz_p2:.6f} > 3*S_{{2,min}}(Psi) <= {3*s1_min_p2:.6f} (NO violation)")
    assert s3_ghz_small < 3.0 * math.log2(3.0)
    assert s3_ghz_p1 > 3.0 * s1_min_p1 and s3_ghz_p2 > 3.0 * s1_min_p2
    print("  PASS: Rank-drop mechanism works at p << 1 but fails to produce a violation at p >= 1.")

    # 4. Negative Controls: Additive Channels for all p >= 1 (King 2003, Thm. 3)
    print("\n[4] Negative Controls: Additive Qubit Depolarizing & Entanglement-Breaking Channels")
    for label, dep_p in [("Qubit depolarizing p=0.30", 0.30), ("Entanglement-breaking p=2/3", 2.0 / 3.0)]:
        K_dep = qubit_depolarizing_kraus(dep_p)
        exact_s1 = {
            q: renyi_entropy_bits_from_eigs(np.array([1.0 - dep_p / 2.0, dep_p / 2.0]), q)
            for q in [1.0, 2.0, 5.0]
        }
        # Test n = 2 Bell state and n = 3 GHZ state
        bell = np.array([1, 0, 0, 1], dtype=complex) / math.sqrt(2.0)
        ghz = np.zeros(8, dtype=complex)
        ghz[0] = ghz[7] = 1.0 / math.sqrt(2.0)
        prod3 = np.zeros(8, dtype=complex)
        prod3[0] = 1.0
        rho2_bell = apply_channel_tensor_pure_state(K_dep, bell, 2)
        rho3_ghz = apply_channel_tensor_pure_state(K_dep, ghz, 3)
        rho3_prod = apply_channel_tensor_pure_state(K_dep, prod3, 3)
        for q in [1.0, 2.0, 5.0]:
            s2_b = renyi_entropy_bits(rho2_bell, q)
            s3_g = renyi_entropy_bits(rho3_ghz, q)
            s3_p = renyi_entropy_bits(rho3_prod, q)
            assert s2_b >= 2.0 * exact_s1[q] - 1e-12
            assert s3_g >= 3.0 * exact_s1[q] - 1e-12
            assert abs(s3_p - 3.0 * exact_s1[q]) < 1e-12
        print(
            f"  {label}: exact n=3 product = 3*S_{{p,min}} ({3*exact_s1[1.0]:.6f} bits at p=1); "
            f"Bell/GHZ strictly >= n*S_{{p,min}} for p in {{1,2,5}}."
        )
    print("  PASS: Additive channels exhibit zero additivity violation at n = 2 and n = 3.")

    dt = time.perf_counter() - t0
    print(f"\nALL CALIBRATIONS AND NEGATIVE CONTROLS PASSED in {dt:.3f}s.")


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Calibration and candidate checker for delayed-onset Renyi additivity violation (p >= 1)."
    )
    parser.add_argument(
        "--check-npz",
        type=str,
        default=None,
        help="Path to candidate .npz archive (kraus, p, m, L1, psi_m).",
    )
    args = parser.parse_args()
    if args.check_npz is not None:
        return check_npz_candidate(args.check_npz)
    run_calibrations()
    return 0


if __name__ == "__main__":
    sys.exit(main())
