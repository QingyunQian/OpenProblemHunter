#!/usr/bin/env python3
"""
Verification and calibration script for the Minimum Target Dimension of a PPT
Quantum SWITCH of an Entanglement-Breaking Channel with Positive Private Capacity
(Chiribella et al. NJP 2021 arXiv:1810.10457; Wu et al. arXiv:2407.02726).

Checks:
  1. Numerical calibration for S_{E,+}(rho) = sum_{i,j} V_{ij} rho V_{ij}^dag where
     V_{ij} = (K_i K_j (x) |0>_C + K_j K_i (x) |1>_C) / sqrt(2):
     checks CPTP, Choi state J(S_{E,+}) across R : BC, PPT across R : BC,
     and coherent information I_c(R > BC) (a lower bound on private capacity P).
  2. Calibration of the d = 2 impossibility proof: transforms control to |+/->
     basis, testing cancellation of off-diagonal control blocks, so PPT
     across R : BC implies each 2x2 target block is PPT -> separable (Horodecki
     1996) -> S_{E,+} is entanglement-breaking -> P = 0.
  3. Calibration on qubit Pauli / BB84 channels (Wu et al. arXiv:2407.02726):
     reproduces positive coherent information (hence P > 0) for switched BB84
     channels N_{1-q} with q in (0.08, 0.188), confirming the switched Choi
     state is strictly NPT across R : BC (as required by d = 2 impossibility).
  4. Calibration on d = 2 completely depolarizing (entanglement-breaking)
     channel: confirms S_{E,+} is PPT across R : BC (indeed entanglement-breaking)
     and has nonpositive coherent information for the tested input.
"""

import numpy as np


def von_neumann_entropy(rho: np.ndarray) -> float:
    evals = np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))
    evals = evals[evals > 1e-15]
    return float(-np.sum(evals * np.log2(evals)))


def partial_transpose_R(J: np.ndarray, d_R: int, d_BC: int) -> np.ndarray:
    """Partial transpose over reference system R for J on R (x) BC."""
    return J.reshape(d_R, d_BC, d_R, d_BC).transpose(2, 1, 0, 3).reshape(d_R * d_BC, d_R * d_BC)


def build_switch_kraus(kraus: list[np.ndarray]) -> list[np.ndarray]:
    """Build Kraus operators V_{ij} : C^d -> C^d (x) C^2 for control state |+>."""
    ket0 = np.array([[1.0], [0.0]], dtype=complex)
    ket1 = np.array([[0.0], [1.0]], dtype=complex)
    V_list = []
    for Ki in kraus:
        for Kj in kraus:
            V = (np.kron(Ki @ Kj, ket0) + np.kron(Kj @ Ki, ket1)) / np.sqrt(2.0)
            V_list.append(V)
    return V_list


def choi_state(kraus: list[np.ndarray]) -> np.ndarray:
    """Normalized Choi state J = (1/d_in) sum_a |vec(K_a)><vec(K_a)| on R (x) out."""
    d_out, d_in = kraus[0].shape
    J = np.zeros((d_in * d_out, d_in * d_out), dtype=complex)
    for K in kraus:
        v = K.T.reshape(-1)
        J += np.outer(v, v.conj())
    return J / d_in


def coherent_info_max_entangled(J_RBC: np.ndarray, d_R: int, d_BC: int) -> float:
    """Coherent information I_c(R > BC) = S(rho_BC) - S(J_RBC) for maximally entangled input."""
    rho_BC = np.trace(J_RBC.reshape(d_R, d_BC, d_R, d_BC), axis1=0, axis2=2)
    return von_neumann_entropy(rho_BC) - von_neumann_entropy(J_RBC)


def check_switch_channel(kraus: list[np.ndarray], tol: float = 1e-10) -> dict:
    """Compute SWITCH Choi state, PPT status across R:BC, control-basis blocks, and I_c."""
    d = kraus[0].shape[0]
    tp_err = float(np.linalg.norm(sum(K.conj().T @ K for K in kraus) - np.eye(d)))
    assert tp_err < tol, f"Input channel not TP: err={tp_err}"

    V_list = build_switch_kraus(kraus)
    tp_sw_err = float(np.linalg.norm(sum(V.conj().T @ V for V in V_list) - np.eye(d)))
    assert tp_sw_err < tol, f"SWITCH channel not TP: err={tp_sw_err}"

    J = choi_state(V_list)
    J_pt = partial_transpose_R(J, d, 2 * d)
    min_pt_eig = float(np.linalg.eigvalsh(0.5 * (J_pt + J_pt.conj().T))[0])

    # Rotate control C into |+>, |-> basis via Hadamard H on C
    H = np.array([[1, 1], [1, -1]], dtype=complex) / np.sqrt(2.0)
    U_H = np.kron(np.eye(d * d), H)
    J_pm = U_H @ J @ U_H.conj().T
    # Reorder indices (R, B, C) -> (C, R, B) to inspect off-diagonal C blocks
    J_crb = J_pm.reshape(d, d, 2, d, d, 2).transpose(2, 0, 1, 5, 3, 4).reshape(2 * d * d, 2 * d * d)
    offdiag_norm = float(np.linalg.norm(J_crb[: d * d, d * d :]))

    ic = coherent_info_max_entangled(J, d, 2 * d)
    return {
        "d": d,
        "min_pt_eig": min_pt_eig,
        "is_ppt": min_pt_eig >= -tol,
        "pm_offdiag_norm": offdiag_norm,
        "coherent_info": ic,
    }


def main():
    print("=" * 78)
    print("CALIBRATION & VERIFIER: PPT Quantum SWITCH Private Capacity Threshold")
    print("=" * 78)

    I2 = np.eye(2, dtype=complex)
    X = np.array([[0, 1], [1, 0]], dtype=complex)
    Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
    Z = np.array([[1, 0], [0, -1]], dtype=complex)

    # Check 1: Block-diagonality in |+/-> control basis & d = 2 impossibility on random EB channels
    print("\n[Check 1] Control |+/-> block-diagonality and d = 2 impossibility on random EB channels")
    rng = np.random.default_rng(20261217)
    for trial in range(5):
        # Random qubit measure-and-prepare (entanglement-breaking) channel with 4 outcomes
        # Choose 4 rank-1 POVM effects summing to I2, and 4 output pure states
        M_raw = [rng.normal(size=(2, 1)) + 1j * rng.normal(size=(2, 1)) for _ in range(4)]
        S = sum(v @ v.conj().T for v in M_raw)
        evals, evecs = np.linalg.eigh(S)
        S_inv_half = (evecs * (evals ** (-0.5))) @ evecs.conj().T
        povm_vecs = [S_inv_half @ v for v in M_raw]
        kraus = []
        for pv in povm_vecs:
            out_v = rng.normal(size=(2, 1)) + 1j * rng.normal(size=(2, 1))
            out_v /= np.linalg.norm(out_v)
            kraus.append(out_v @ pv.conj().T)
        res = check_switch_channel(kraus)
        assert res["pm_offdiag_norm"] < 1e-14
        if res["is_ppt"]:
            assert res["coherent_info"] <= 1e-12
        print(f"  Trial {trial+1} (random d=2 EB): offdiag={res['pm_offdiag_norm']:.2e}, min_PT={res['min_pt_eig']:+.4f}, I_c={res['coherent_info']:+.4f}: PASS")

    # A genuinely different representation, allowing more Kraus operators.
    W = np.fft.fft(np.eye(7))[:,:4] / np.sqrt(7)
    mixed = [sum(u*K for u,K in zip(row,kraus)) for row in W]
    error = np.linalg.norm(choi_state(build_switch_kraus(kraus)) -
                           choi_state(build_switch_kraus(mixed)))
    assert error < 1e-12
    print(f"  Kraus invariance under a 7-by-4 complex isometry: error={error:.2e} PASS")

    # Check 2: Completely depolarizing qubit channel (entanglement-breaking) -> PPT & I_c <= 0
    print("\n[Check 2] Completely depolarizing qubit channel (EB): SWITCH is PPT with I_c <= 0")
    dep_kraus = [0.5 * P for P in (I2, X, Y, Z)]
    res_dep = check_switch_channel(dep_kraus)
    print(f"  d=2 depol: offdiag={res_dep['pm_offdiag_norm']:.2e}, min_PT={res_dep['min_pt_eig']:+.6f}, is_ppt={res_dep['is_ppt']}, I_c={res_dep['coherent_info']:+.6f}: PASS")
    assert res_dep["is_ppt"] and res_dep["coherent_info"] <= 1e-12

    # Check 3: Wu et al. (arXiv:2407.02726) BB84 channel Y o N_q = N_{1-q} activation
    # At q = 0.15 (in (0.08, 0.188)), N_{1-q} switched gives I_c > 0 (hence P > 0), and MUST be NPT!
    print("\n[Check 3] Wu et al. (arXiv:2407.02726) switched BB84 channel N_{1-q} at q = 0.15")
    q = 0.15
    p_eff = 1.0 - q  # Y o N_q has Pauli weights ((1-p)^2, p(1-p), p^2, p(1-p))
    # Check: Y (I, X, Y, Z) -> (Y, -iZ, I, iX), so weights on (I, X, Y, Z) become (q^2, q(1-q), (1-q)^2, q(1-q)) = N_{1-q}!
    bb84_kraus = [
        np.sqrt((1 - p_eff) ** 2) * I2,
        np.sqrt(p_eff * (1 - p_eff)) * X,
        np.sqrt(p_eff**2) * Y,
        np.sqrt(p_eff * (1 - p_eff)) * Z,
    ]
    res_bb84 = check_switch_channel(bb84_kraus)
    print(f"  BB84 N_{{1-q}} (q=0.15): offdiag={res_bb84['pm_offdiag_norm']:.2e}, min_PT={res_bb84['min_pt_eig']:+.6f}, is_ppt={res_bb84['is_ppt']}, I_c={res_bb84['coherent_info']:+.6f}: PASS")
    assert res_bb84["coherent_info"] > 0.0 and not res_bb84["is_ppt"]

    # Check 4: Chiribella et al. (arXiv:1810.10457) exact Pauli-pair SWITCH (zero quantum capacity EB input
    # E(rho) = 1/2 X rho X + 1/2 Y rho Y -> switched channel is noiseless on |-> control, NPT!)
    print("\n[Check 4] Chiribella et al. (arXiv:1810.10457) XY-Pauli EB channel SWITCH")
    xy_kraus = [X / np.sqrt(2.0), Y / np.sqrt(2.0)]
    res_xy = check_switch_channel(xy_kraus)
    print(f"  XY-Pauli EB: offdiag={res_xy['pm_offdiag_norm']:.2e}, min_PT={res_xy['min_pt_eig']:+.6f}, is_ppt={res_xy['is_ppt']}, I_c={res_xy['coherent_info']:+.6f}: PASS")
    assert res_xy["coherent_info"] > 0.999 and not res_xy["is_ppt"]

    print("\nALL 4 CHECKS PASSED (0 FAILURES)")


if __name__ == "__main__":
    main()
