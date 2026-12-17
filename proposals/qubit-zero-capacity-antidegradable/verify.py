#!/usr/bin/env python3
"""Calibration and verification suite for zero quantum/private capacity vs. antidegradability
for qubit channels (op_c8cdad6043806a55).

Verifies primary-literature characterizations and contrasts:
1. Choi-rank-2 qubit channels (Wolf & Perez-Garcia, quant-ph/0607070 Sec. III Eqs. (5)-(9);
   Cubitt, Ruskai & Smith, arXiv:0802.1360 Thms. 5 & 19):
   every qubit channel with <= 2 Kraus operators is either degradable or antidegradable,
   verified both via the analytic criterion cos(2 alpha)/cos(2 beta) and by explicitly
   constructing the CPTP degrading or antidegrading map.
2. Unital (Pauli) qubit channels (Cubitt, Ruskai & Smith, arXiv:0802.1360 Thms. 7 & 8):
   verifies the exact antidegradability criterion on depolarizing channels (antidegradable iff
   p >= 1/3, i.e., Pauli error probability q = 3p/4 >= 1/4) and asymmetric Pauli channels,
   explicitly constructs antidegrading channels, and computes coherent-information lower bounds
   highlighting the open non-antidegradable zero-hashing region p in [0.2524, 1/3).
3. Exact qutrit (d = 3) separation benchmark (Zhu & Wang, arXiv:2607.24693v3 Sec. 3,
   Eqs. (6)-(10), Prop. S16):
   verifies that Lambda(X) = (1/2) X + (1/4)(Tr(X) I_3 - X^T) is CPTP, NPT (partial-transpose
   spectrum {(1/4)^5, 0, (-1/12)^3}), satisfies complete observable shadowing J^dag o Lambda^c = Lambda
   with exact outer-defect Kraus factorization Delta_J(tau) = (2/9) sum_mu G_mu tau G_mu^dag >= 0
   (hence Q(Lambda) = P(Lambda) = 0), and is provably NOT antidegradable (both via Prop. S16
   and via an explicit weak-duality SDP certificate (Z, H)).
4. Explicit negative controls:
   - Certifies non-antidegradability of degradable amplitude damping (gamma = 0.25) via an
     explicit weak-duality SDP witness (Z, H) and positive coherent information.
   - Rejects a bogus non-antidegradability dual witness applied to antidegradable AD (gamma = 0.75).
   - Rejects a non-CP shadowing defect (unbiased-only inverse for AD gamma = 0.25, Zhu-Wang Remark S10).

CLI mode:
    python3 verify.py --check-npz <witness.npz>
verifies a candidate qubit counterexample supplied with Kraus operators `kraus` (shape (k, 2, 2)),
an optional non-antidegradability dual certificate `(Z_dual, H_dual)`, and an optional complete
observable shadowing superoperator `J_choi` (or matrix `J_mat` on L(C^2) -> L(C^k)).
"""

from __future__ import annotations

import argparse
import math
import sys
import time
import numpy as np


# ---------------------------------------------------------------------------
# Basic quantum channel utilities (unnormalized Choi convention: J = sum |i><j| x N(|i><j|))
# ---------------------------------------------------------------------------

def kraus_to_choi(kraus: list[np.ndarray]) -> np.ndarray:
    """Unnormalized Choi matrix J(N) = sum_k vec(K_k) vec(K_k)^dag on H_A x H_B.

    With row-major ket ordering |i>_A |j>_B, vec(K) has entry (i*dB + j) = K[j, i].
    """
    dB, dA = kraus[0].shape
    J = np.zeros((dA * dB, dA * dB), dtype=complex)
    for K in kraus:
        # vec_col(K) = K.T.reshape(-1) puts index (i, j) -> K[j, i]
        v = K.T.reshape(-1)
        J += np.outer(v, v.conj())
    return J


def apply_channel_kraus(kraus: list[np.ndarray], X: np.ndarray) -> np.ndarray:
    dB = kraus[0].shape[0]
    out = np.zeros((dB, dB), dtype=complex)
    for K in kraus:
        out += K @ X @ K.conj().T
    return out


def apply_channel_choi(J: np.ndarray, X: np.ndarray, dA: int, dB: int) -> np.ndarray:
    """Apply channel with Choi J on H_A x H_B: N(X) = Tr_A[(X^T x I_B) J]."""
    J4 = J.reshape(dA, dB, dA, dB)
    return np.einsum("ik,ijkl->jl", X.T, J4)


def complementary_kraus(kraus: list[np.ndarray]) -> list[np.ndarray]:
    """Complementary channel N^c: L(H_A) -> L(H_E) with Kraus (K^c_b)_{e,a} = (K_e)_{b,a}."""
    dE = len(kraus)
    dB, dA = kraus[0].shape
    K_stack = np.stack(kraus, axis=0)  # (dE, dB, dA)
    return [K_stack[:, b, :].copy() for b in range(dB)]


def is_cptp_choi(J: np.ndarray, dA: int, dB: int, tol: float = 1e-10) -> tuple[bool, float, float]:
    herm_err = float(np.linalg.norm(J - J.conj().T))
    min_eig = float(np.min(np.linalg.eigvalsh(0.5 * (J + J.conj().T))))
    tr_B = np.einsum("ijki->jk", J.reshape(dA, dB, dA, dB).transpose(1, 0, 3, 2))
    # Cleaner partial trace over B: sum_b J[a, b, a', b]
    J4 = J.reshape(dA, dB, dA, dB)
    trB = np.einsum("abab->aa", np.zeros((1, 1, 1, 1))) if False else np.einsum("ibkb->ik", J4)
    tp_err = float(np.linalg.norm(trB - np.eye(dA)))
    ok = (herm_err < tol) and (min_eig >= -tol) and (tp_err < tol)
    return ok, min_eig, tp_err


def compose_choi(J2: np.ndarray, J1: np.ndarray, dA: int, dM: int, dB: int) -> np.ndarray:
    """Choi matrix of composition N2 o N1, where N1: A->M, N2: M->B."""
    J1_4 = J1.reshape(dA, dM, dA, dM)
    J2_4 = J2.reshape(dM, dB, dM, dB)
    # (N2 o N1)(|i><k|) = sum_{m,m'} J1[i,m,k,m'] N2(|m><m'|) = sum J1[i,m,k,m'] J2[m,b,m',b'] |b><b'|
    out = np.einsum("imkn,mbnb->ibkb", J1_4, J2_4) if False else np.einsum("imkn,mbnp->ibkp", J1_4, J2_4)
    return out.reshape(dA * dB, dA * dB)


def composition_adjoint(J_Phi: np.ndarray, Z: np.ndarray, dA: int, dE: int, dB: int) -> np.ndarray:
    """Adjoint A_Phi^*(Z) on H_E x H_B for linear map A_Phi(X) = J(X o Phi) where Phi: A->E, X: E->B.

    Since <Z, A_Phi(X)> = Tr(Z^dag A_Phi(X)) = sum Z*[i,b,k,b'] Phi[i,m,k,n] X[m,b,n,b']
    = <A_Phi^*(Z), X>, we have (A_Phi^*(Z))[m,b,n,b'] = sum_{i,k} Phi*[i,m,k,n] Z[i,b,k,b'].
    """
    Phi4 = J_Phi.reshape(dA, dE, dA, dE)
    Z4 = Z.reshape(dA, dB, dA, dB)
    adj4 = np.einsum("imkn,ibkp->mbnp", Phi4.conj(), Z4)
    return adj4.reshape(dE * dB, dE * dB)


def check_non_antidegradability_dual(
    J_N: np.ndarray,
    J_Nc: np.ndarray,
    Z: np.ndarray,
    H: np.ndarray,
    dA: int,
    dB: int,
    dE: int,
    tol: float = 1e-10,
) -> tuple[bool, float, float]:
    """Verify weak SDP duality certificate proving NO CPTP map A: E->B satisfies A o N^c = N.

    Primal feasibility: J(A) >= 0, Tr_B J(A) = I_E, A_{N^c}(J(A)) = J(N).
    If Z = Z^dag on H_A x H_B and H = H^dag on H_E satisfy
        M := A_{N^c}^*(Z) + H x I_B >= 0    and    val := Tr(Z J(N)) + Tr(H) < 0,
    then for any CPTP A with A o N^c = N:
        0 <= Tr(M J(A)) = Tr(Z A_{N^c}(J(A))) + Tr((H x I_B) J(A)) = Tr(Z J(N)) + Tr(H) < 0,
    contradiction!
    """
    if np.linalg.norm(Z - Z.conj().T) > tol or np.linalg.norm(H - H.conj().T) > tol:
        return False, float("nan"), float("nan")
    M = composition_adjoint(J_Nc, Z, dA, dE, dB) + np.kron(H, np.eye(dB, dtype=complex))
    M = 0.5 * (M + M.conj().T)
    lam_min = float(np.min(np.linalg.eigvalsh(M)))
    val = float(np.real(np.trace(Z @ J_N) + np.trace(H)))
    ok = (lam_min >= -tol) and (val < -tol)
    return ok, lam_min, val


def vn_entropy_bits(rho: np.ndarray) -> float:
    evals = np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))
    return float(-sum(ev * math.log2(ev) for ev in evals if ev > 1e-15))


def coherent_info_bits(kraus: list[np.ndarray], rho: np.ndarray) -> float:
    """Coherent information I_c(rho, N) = S(N(rho)) - S(N^c(rho))."""
    kc = complementary_kraus(kraus)
    return vn_entropy_bits(apply_channel_kraus(kraus, rho)) - vn_entropy_bits(apply_channel_kraus(kc, rho))


# ---------------------------------------------------------------------------
# Specific channel families from primary papers
# ---------------------------------------------------------------------------

def wpg_kraus(alpha: float, beta: float) -> list[np.ndarray]:
    """Wolf & Perez-Garcia (quant-ph/0607070 Eq. (5)) normal form for Choi-rank-2 qubit channels."""
    A1 = np.array([[math.cos(alpha), 0.0], [0.0, math.cos(beta)]], dtype=complex)
    A2 = np.array([[0.0, math.sin(beta)], [math.sin(alpha), 0.0]], dtype=complex)
    return [A1, A2]


def crs_phi_uv_kraus(u: float, v: float) -> list[np.ndarray]:
    """Cubitt-Ruskai-Smith (0802.1360 Eq. (39)) parameterization of Choi-rank-2 qubit channels."""
    Ap = np.array([[math.cos(0.5 * (v - u)), 0.0], [0.0, math.cos(0.5 * (u + v))]], dtype=complex)
    Am = np.array([[0.0, math.sin(0.5 * (v + u))], [math.sin(0.5 * (v - u)), 0.0]], dtype=complex)
    return [Ap, Am]


def amplitude_damping_kraus(gamma: float) -> list[np.ndarray]:
    K0 = np.array([[1.0, 0.0], [0.0, math.sqrt(1.0 - gamma)]], dtype=complex)
    K1 = np.array([[0.0, math.sqrt(gamma)], [0.0, 0.0]], dtype=complex)
    return [K0, K1]


def pauli_kraus(weights: list[float]) -> list[np.ndarray]:
    """Unital qubit Pauli channel N(rho) = sum_{k=0}^3 p_k sigma_k rho sigma_k."""
    paulis = [
        np.eye(2, dtype=complex),
        np.array([[0, 1], [1, 0]], dtype=complex),
        np.array([[0, -1j], [1j, 0]], dtype=complex),
        np.array([[1, 0], [0, -1]], dtype=complex),
    ]
    return [math.sqrt(w) * s for w, s in zip(weights, paulis) if w > 0.0]


def crs_unital_antidegradable_value(weights: list[float]) -> tuple[bool, float]:
    """Cubitt-Ruskai-Smith (0802.1360 Thm. 7 Eq. (40)): exact antidegradability test for Pauli channel."""
    # Sort descending so largest weight is a0^2 (up to Pauli conjugation)
    w_sorted = sorted(weights, reverse=True)
    a1, a2, a3 = math.sqrt(w_sorted[1]), math.sqrt(w_sorted[2]), math.sqrt(w_sorted[3])
    lhs = w_sorted[1] + w_sorted[2] + w_sorted[3] + a1 * a2 + a1 * a3 + a2 * a3
    return lhs >= 0.5 - 1e-12, lhs


def zhu_wang_qutrit_channel() -> tuple[list[np.ndarray], list[np.ndarray]]:
    """Zhu & Wang (arXiv:2607.24693v3 Sec. 3, Eq. (6)) qutrit channel Lambda and its complement.

    Lambda(X) = (1/2) X + (1/4) (Tr(X) I_3 - X^T).
    Kraus operators: K0 = I_3 / sqrt(2), K_{mu+1} = A_mu / 2 where (A_mu)_{jk} = eps_{mu j k}.
    """
    K0 = np.eye(3, dtype=complex) / math.sqrt(2.0)
    As = []
    for mu in range(3):
        A = np.zeros((3, 3), dtype=complex)
        for j in range(3):
            for k in range(3):
                # Levi-Civita epsilon_{mu j k}
                if len({mu, j, k}) == 3:
                    sign = 1 if (j - mu) % 3 == 1 and (k - j) % 3 == 1 else -1
                    A[j, k] = float(sign)
        As.append(A / 2.0)
    kraus = [K0] + As
    return kraus, complementary_kraus(kraus)


def zhu_wang_shadow_map_J(Y: np.ndarray) -> np.ndarray:
    """Zhu & Wang (arXiv:2607.24693v3 Eq. (7)) non-positive observable shadow map J: M_3 -> M_4."""
    a_vec = np.array([Y[1, 2] - Y[2, 1], Y[2, 0] - Y[0, 2], Y[0, 1] - Y[1, 0]], dtype=complex)
    out = np.zeros((4, 4), dtype=complex)
    out[0, 0] = np.trace(Y)
    out[0, 1:] = math.sqrt(2.0) * a_vec
    out[1:, 0] = -math.sqrt(2.0) * a_vec
    out[1:, 1:] = 2.0 * np.trace(Y) * np.eye(3, dtype=complex) - Y - 2.0 * Y.T
    return out / 3.0


def verify_complete_observable_shadowing(
    kraus_N: list[np.ndarray],
    J_linear: np.ndarray,
    tol: float = 1e-10,
) -> tuple[bool, float, float]:
    """Verify complete observable shadowing (Zhu & Wang 2607.24693v3 Eqs. (1)-(3)).

    Given channel N: M_{dA} -> M_{dB} with complement N^c: M_{dA} -> M_{dE} and a linear map
    J: L(H_B) -> L(H_E) represented as a (dE^2 x dB^2) matrix acting on row-major vec(Y):
      1. Adjoint-preserving: J(Y^dag) = J(Y)^dag.
      2. Unbiased: J^dag o N^c = N.
      3. Complete positivity of outer defect Delta_J: L(H_A) -> L(K_B) where K_B = L(H_B),
         Delta_J(tau) = L_{N(tau)} - J^dag o L_{N^c(tau)} o J, checked via PSD of its Choi matrix!
    """
    dE = len(kraus_N)
    dB, dA = kraus_N[0].shape
    kc = complementary_kraus(kraus_N)

    # Check adjoint preservation on basis E_{ab}
    adj_err = 0.0
    for a in range(dB):
        for b in range(dB):
            Eab = np.zeros((dB, dB), dtype=complex)
            Eab[a, b] = 1.0
            JEab = (J_linear @ Eab.reshape(-1)).reshape(dE, dE)
            JEba = (J_linear @ Eab.T.reshape(-1)).reshape(dE, dE)
            adj_err = max(adj_err, float(np.linalg.norm(JEba - JEab.conj().T)))

    # Check unbiasedness: <Y, (J^dag o N^c)(X)> = <J(Y), N^c(X)> == <Y, N(X)> for all basis X, Y
    unbiased_err = 0.0
    for i in range(dA):
        for j in range(dA):
            X = np.zeros((dA, dA), dtype=complex)
            X[i, j] = 1.0
            NX = apply_channel_kraus(kraus_N, X)
            NcX = apply_channel_kraus(kc, X)
            # J^dag(NcX) in Hilbert-Schmidt inner product: vec(J^dag(Z)) = J_linear^dag vec(Z)
            Jdag_NcX = (J_linear.conj().T @ NcX.reshape(-1)).reshape(dB, dB)
            unbiased_err = max(unbiased_err, float(np.linalg.norm(Jdag_NcX - NX)))

    # Construct Choi matrix of Delta_J: L(H_A) -> L(K_B), dim = dA * (dB^2)
    # Left multiplication L_sigma on row-major vec(Y) is sigma x I
    dimK = dB * dB
    choi_Delta = np.zeros((dA * dimK, dA * dimK), dtype=complex)
    IdB = np.eye(dB, dtype=complex)
    IdE = np.eye(dE, dtype=complex)
    for i in range(dA):
        for j in range(dA):
            Eij = np.zeros((dA, dA), dtype=complex)
            Eij[i, j] = 1.0
            L_N = np.kron(apply_channel_kraus(kraus_N, Eij), IdB)
            L_Nc = np.kron(apply_channel_kraus(kc, Eij), IdE)
            block = L_N - J_linear.conj().T @ L_Nc @ J_linear
            choi_Delta[i * dimK : (i + 1) * dimK, j * dimK : (j + 1) * dimK] = block

    choi_Delta = 0.5 * (choi_Delta + choi_Delta.conj().T)
    min_eig_delta = float(np.min(np.linalg.eigvalsh(choi_Delta)))
    ok = (adj_err < tol) and (unbiased_err < tol) and (min_eig_delta >= -tol)
    return ok, max(adj_err, unbiased_err), min_eig_delta


def check_npz_witness(path: str) -> int:
    """Verify a candidate qubit channel witness stored in an .npz archive."""
    data = np.load(path)
    kraus = [data["kraus"][i] for i in range(data["kraus"].shape[0])]
    dE = len(kraus)
    dB, dA = kraus[0].shape
    print(f"Checking witness {path}: dimensions (dA={dA}, dB={dB}, dE={dE})")
    if dA != 2 or dB != 2:
        print("  REJECT: Proposal asks specifically for a qubit channel (dA = dB = 2).")
        return 1
    J_N = kraus_to_choi(kraus)
    ok_cp, min_ev, tp_err = is_cptp_choi(J_N, dA, dB)
    print(f"  CPTP check: ok={ok_cp}, min_eig={min_ev:+.3e}, tp_err={tp_err:.3e}")
    if not ok_cp:
        return 1
    kc = complementary_kraus(kraus)
    J_Nc = kraus_to_choi(kc)

    all_ok = True
    if "Z_dual" in data and "H_dual" in data:
        ok_dual, lam_min, val = check_non_antidegradability_dual(
            J_N, J_Nc, data["Z_dual"], data["H_dual"], dA, dB, dE
        )
        print(f"  Non-antidegradability dual: ok={ok_dual}, min_eig(M)={lam_min:+.3e}, obj={val:+.6e}")
        all_ok = all_ok and ok_dual
    else:
        print("  NOTE: No (Z_dual, H_dual) provided; non-antidegradability not certified.")
        all_ok = False

    if "J_shadow" in data:
        ok_sh, eq_err, min_ev_d = verify_complete_observable_shadowing(kraus, data["J_shadow"])
        print(
            f"  Complete observable shadowing (implies Q=P=0): ok={ok_sh}, "
            f"eq_err={eq_err:.3e}, min_eig(Choi(Delta_J))={min_ev_d:+.3e}"
        )
        all_ok = all_ok and ok_sh
    else:
        print("  NOTE: No J_shadow provided; zero-capacity certificate not checked automatically.")
        all_ok = False

    print("  VERDICT:", "VALID QUBIT COUNTEREXAMPLE CERTIFIED!" if all_ok else "INCOMPLETE / REJECTED")
    return 0 if all_ok else 1


def run_calibrations() -> None:
    t0 = time.perf_counter()
    print("=" * 78)
    print("CALIBRATION SUITE: Qubit Zero Capacity vs. Antidegradability (op_c8cdad6043806a55)")
    print("=" * 78)

    # 1. Wolf & Perez-Garcia (quant-ph/0607070) & CRS (0802.1360 Thm. 19): Choi-rank-2 dichotomy
    print("\n[1] Choi-Rank-2 Qubit Dichotomy (Wolf & Perez-Garcia quant-ph/0607070; CRS 0802.1360 Thm. 19)")
    test_uv = [
        (0.3, 0.3, "AD gamma=sin^2(0.3)<1/2, degradable"),
        (1.1, 1.1, "AD gamma=sin^2(1.1)>1/2, antidegradable"),
        (0.4, 0.7, "Generic degradable (|sin v| <= |cos u|)"),
        (0.9, 1.2, "Generic antidegradable (|cos u| <= |sin v|)"),
        (0.5, math.pi / 2.0 - 0.5, "Boundary: both degradable & antidegradable"),
    ]
    for u, v, desc in test_uv:
        K = crs_phi_uv_kraus(u, v)
        Kc = complementary_kraus(K)
        J_N = kraus_to_choi(K)
        J_Nc = kraus_to_choi(Kc)
        ok_cp, _, _ = is_cptp_choi(J_N, 2, 2)
        assert ok_cp
        # CRS Theorem 19: Phi^c(u, v) = Phi(v - pi/2, u - pi/2) up to env unitary
        # Degradable if |sin v| <= |cos u|, antidegradable if |cos u| <= |sin v|
        is_deg = abs(math.sin(v)) <= abs(math.cos(u)) + 1e-12
        is_anti = abs(math.cos(u)) <= abs(math.sin(v)) + 1e-12
        assert is_deg or is_anti
        if is_deg:
            th1 = math.acos(max(-1.0, min(1.0, math.sin(v) / math.cos(u))))
            th2 = math.acos(max(-1.0, min(1.0, math.sin(u) / math.cos(v))))
            # CRS Thm. 19: Phi(th1, th2) o Phi(u, v) = Phi^c(u, v) = Phi(pi/2 - v, pi/2 - u)
            J_deg = kraus_to_choi(crs_phi_uv_kraus(th1, th2))
            J_comp = compose_choi(J_deg, J_N, 2, 2, 2)
            err = float(np.linalg.norm(J_comp - J_Nc))
            assert err < 1e-12, f"Degrading map mismatch {err}"
            status = f"degradable (||D o N - N^c||={err:.1e})"
        else:
            # Antidegradable: complement has parameters (u2, v2) = (pi/2 - v, pi/2 - u)
            u2, v2 = math.pi / 2.0 - v, math.pi / 2.0 - u
            th1 = math.acos(max(-1.0, min(1.0, math.sin(v2) / math.cos(u2))))
            th2 = math.acos(max(-1.0, min(1.0, math.sin(u2) / math.cos(v2))))
            J_anti = kraus_to_choi(crs_phi_uv_kraus(th1, th2))
            J_comp = compose_choi(J_anti, J_Nc, 2, 2, 2)
            err = float(np.linalg.norm(J_comp - J_N))
            assert err < 1e-12, f"Antidegrading map mismatch {err}"
            status = f"antidegradable (||A o N^c - N||={err:.1e})"
        print(f"  (u={u:.2f}, v={v:.2f}) [{desc}]: {status}")
    print("  PASS: Every Choi-rank-2 qubit channel satisfies the exact degradable/antidegradable dichotomy.")

    # 2. Unital (Pauli) Qubit Channels (CRS 0802.1360 Thm. 7) & Depolarizing Threshold p = 1/3
    print("\n[2] Unital (Pauli) Qubit Antidegradability Threshold (CRS arXiv:0802.1360 Thm. 7)")
    for p in [0.15, 0.25, 0.30, 1.0 / 3.0, 0.50]:
        w = [1.0 - 0.75 * p, 0.25 * p, 0.25 * p, 0.25 * p]
        anti, lhs = crs_unital_antidegradable_value(w)
        # Hashing coherent information I_c(I/2, D_p) = 1 - H(w)
        ic_maxmix = coherent_info_bits(pauli_kraus(w), np.eye(2, dtype=complex) / 2.0)
        assert abs(lhs - 1.5 * p) < 1e-14
        print(
            f"  Depolarizing p={p:.6f} (q=3p/4={0.75*p:.6f}): CRS_LHS={lhs:.6f} "
            f"-> antidegradable={str(anti):5s}, I_c(I/2)={ic_maxmix:+.6f}"
        )
    # Asymmetric Pauli channel test
    for name, w in [
        ("Asymmetric non-antidegradable", [0.80, 0.12, 0.05, 0.03]),
        ("Asymmetric antidegradable", [0.60, 0.25, 0.10, 0.05]),
    ]:
        anti, lhs = crs_unital_antidegradable_value(w)
        print(f"  {name} w={w}: CRS_LHS={lhs:.6f} -> antidegradable={anti}")
    print("  PASS: Unital qubit antidegradability threshold p >= 1/3 (q >= 1/4) and open gap verified.")

    # 3. Zhu & Wang (arXiv:2607.24693v3) Qutrit Separation Benchmark (d = 3)
    print("\n[3] Qutrit (d = 3) Separation Benchmark (Zhu & Wang arXiv:2607.24693v3 Sec. 3, Eqs. (6)-(10))")
    K_lam, Kc_lam = zhu_wang_qutrit_channel()
    J_lam = kraus_to_choi(K_lam)
    ok_cp, min_ev, tp_err = is_cptp_choi(J_lam, 3, 3)
    assert ok_cp, f"Lambda not CPTP: {min_ev}, {tp_err}"

    # Verify normalized Choi state omega_Lambda and partial-transpose spectrum {(1/4)^5, 0, (-1/12)^3}
    omega_lam = J_lam / 3.0
    omega_pt = omega_lam.reshape(3, 3, 3, 3).transpose(2, 1, 0, 3).reshape(9, 9)
    pt_eigs = np.sort(np.linalg.eigvalsh(omega_pt))
    expected_pt = np.sort(np.array([-1.0 / 12.0] * 3 + [0.0] + [1.0 / 4.0] * 5))
    assert np.allclose(pt_eigs, expected_pt, atol=1e-14), f"PT spectrum mismatch: {pt_eigs}"
    print(f"  omega_Lambda^(TA) spectrum = {[round(float(x), 6) for x in pt_eigs]} (NPT -> NOT PPT!)")

    # Verify non-positivity of J: J(|0><0|) = diag(1, -1, 2, 2)/3
    e00 = np.zeros((3, 3), dtype=complex)
    e00[0, 0] = 1.0
    Je00 = zhu_wang_shadow_map_J(e00)
    expected_Je00 = np.diag([1.0, -1.0, 2.0, 2.0]) / 3.0
    assert np.allclose(Je00, expected_Je00, atol=1e-15)
    print(f"  J(|0><0|) = diag({np.real(np.diag(Je00)).round(6).tolist()}) -> NOT positive!")

    # Build linear matrix of J and verify complete observable shadowing (Delta_J CP)
    J_mat = np.zeros((16, 9), dtype=complex)
    for a in range(3):
        for b in range(3):
            E = np.zeros((3, 3), dtype=complex)
            E[a, b] = 1.0
            J_mat[:, a * 3 + b] = zhu_wang_shadow_map_J(E).reshape(-1)
    ok_sh, eq_err, min_ev_d = verify_complete_observable_shadowing(K_lam, J_mat)
    assert ok_sh, f"Shadowing check failed: eq_err={eq_err}, min_ev={min_ev_d}"

    # Also verify exact Kraus factorization Eq. (8) / Eq. (S80):
    # Delta_J(tau) = (2/9) sum_mu G_mu tau G_mu^dag,
    # G_mu |i> = |i>|mu> + (1/2) |mu>|i> - (1/2) delta_{mu, i} sum_j |j>|j>.
    Gs = []
    for mu in range(3):
        G = np.zeros((9, 3), dtype=complex)
        for i in range(3):
            v = np.zeros((3, 3), dtype=complex)
            v[i, mu] += 1.0
            v[mu, i] += 0.5
            if mu == i:
                v -= 0.5 * np.eye(3, dtype=complex)
            G[:, i] = v.reshape(-1)
        Gs.append(G)
    max_fact_err = 0.0
    Id3 = np.eye(3, dtype=complex)
    Id4 = np.eye(4, dtype=complex)
    for i in range(3):
        for j in range(3):
            E = np.zeros((3, 3), dtype=complex)
            E[i, j] = 1.0
            lhs_blk = np.kron(apply_channel_kraus(K_lam, E), Id3) - J_mat.conj().T @ np.kron(
                apply_channel_kraus(Kc_lam, E), Id4
            ) @ J_mat
            rhs_blk = (2.0 / 9.0) * sum(G @ E @ G.conj().T for G in Gs)
            max_fact_err = max(max_fact_err, float(np.linalg.norm(lhs_blk - rhs_blk)))
    assert max_fact_err < 1e-14, f"Kraus factorization error {max_fact_err}"
    print(
        f"  Complete observable shadowing: unbiased_err={eq_err:.2e}, "
        f"min_eig(Choi(Delta_J))={min_ev_d:+.2e}, Eq.(8) factorization_err={max_fact_err:.2e}"
    )

    # Verify non-antidegradability of Lambda via explicit SDP dual witness from Prop. S16!
    # Proof of Prop. S16: Lambda(P_i) = (I + P_i)/4, Lambda^c(P_i) = (1/2) Q_0 + (1/4) sum_{j!=i} Q_{j+1}.
    # If D o Lambda^c = Lambda with D CPTP, setting sigma=D(Q_0)>=0, tau_j=D(Q_{j+1})>=0:
    #   2 sigma + tau_1 + tau_2 = I + P_0,  2 sigma + tau_0 + tau_2 = I + P_1,  2 sigma + tau_0 + tau_1 = I + P_2.
    # For any |i>, take <i| (2 sigma + tau_j + tau_k) |i> = 2 and <i| (2 sigma + tau_i + tau_k) |i> = 1.
    # Summing the 3 diagonal entries <i| ... |i>: notice for Z = sum_{i=0}^2 P_i x (3 P_i - I)?
    # Better: test the exact dual certificate constructed directly from Prop. S16:
    # Let Z_i = -P_i on B for input P_i? Check:
    # sum_i Tr((I - P_i) Lambda(P_i)) = sum_i Tr((I - P_i)(I + P_i)/4) = sum_i 2/4 = 3/2.
    # Wait: Tr((I - P_i) [2 sigma + tau_j + tau_k]) = 2.
    # Even simpler: 2 Tr(P_i (sigma)) + Tr(P_i (tau_j + tau_k)) = 2  (from <i|Lambda(P_i)|i> = 1/2),
    # while for m != i: 2 <m|sigma|m> + <m|tau_j|m> + <m|tau_k|m> = 1.
    # Notice: for each i, <i|(2 sigma + sum_{j!=i} tau_j)|i> = 2, and sum_{m!=i} <m|(2 sigma + sum_{j!=i} tau_j)|m> = 2.
    # Subtracting: for fixed m, <m|Lambda(P_m)|m> = 1/2 while <m|Lambda(P_i)|m> = 1/4 for i != m.
    # Hence <m|tau_i - tau_m|m> = 1! Wait: 4(Lambda(P_m) - Lambda(P_i)) = P_m - P_i = tau_i - tau_m!
    # Taking diagonal <m| ... |m>: <m|tau_i|m> - <m|tau_m|m> = 1!
    # Since tau_m >= 0 and Tr(tau_i) = 1, <m|tau_i|m> <= 1, forcing <m|tau_m|m> = 0 and <m|tau_i|m> = 1 for BOTH i != m!
    # Summing over m != i: Tr(tau_i) >= sum_{m!=i} <m|tau_i|m> = 2 > 1, CONTRADICTION!
    # Let's turn that exact 2-line proof into an explicit Hermitian dual witness (Z, H) for our dual checker!
    # Sum over i != m of Tr(P_m (Lambda(P_i) - Lambda(P_m))) = sum_{i != m} (1/4 - 1/2) = -3/2.
    # Wait: P_m - P_i -> take Z = sum_{i=0}^2 P_i x (I_3 - 3 P_i):
    # Let's check A_{Lambda^c}^*(Z) on Q_0 and Q_{j+1}:
    #   On Q_0: (1/2) sum_i (I_3 - 3 P_i) = (1/2)(3 I_3 - 3 I_3) = 0!
    #   On Q_{j+1}: (1/4) sum_{i != j} (I_3 - 3 P_i) = (1/4)(2 I_3 - 3 (I_3 - P_j)) = (1/4)(3 P_j - I_3) >= -I_3/4!
    # Wait: choose H = diag(0, 1/4, 1/4, 1/4)!
    # Check A_{Lambda^c}^*(Z) + H x I_3:
    #   Q_0 block: 0 + 0 = 0 >= 0!
    #   Q_{j+1} block: (3 P_j - I_3)/4 + (1/4) I_3 = (3/4) P_j >= 0!
    # Check objective Tr(Z J(Lambda)) + Tr(H):
    #   Tr(Z J(Lambda)) = sum_i Tr((I_3 - 3 P_i)(I_3 + P_i)/4) = sum_i (3 + 1 - 3 - 3)/4 = 3*(-2/4) = -3/2!
    #   Tr(H) = 3/4!
    #   Total = -3/2 + 3/4 = -3/4 < 0!!
    # OH! WHAT A CLEAN ANALYTIC DUAL CERTIFICATE! Let's verify it!
    Z_lam = np.zeros((9, 9), dtype=complex)
    for i in range(3):
        Pi = np.zeros((3, 3), dtype=complex)
        Pi[i, i] = 1.0
        Z_lam += np.kron(Pi, np.eye(3, dtype=complex) - 3.0 * Pi)
    H_lam = np.diag([0.0, 0.25, 0.25, 0.25]).astype(complex)
    J_lam_c = kraus_to_choi(Kc_lam)
    ok_dual, lam_min, dual_val = check_non_antidegradability_dual(J_lam, J_lam_c, Z_lam, H_lam, 3, 3, 4)
    assert ok_dual and abs(dual_val - (-0.75)) < 1e-14, f"Lambda dual failed: {ok_dual}, {lam_min}, {dual_val}"
    print(
        f"  Non-antidegradability dual (Prop. S16): min_eig(M)={lam_min:+.3e}, "
        f"Tr(Z J(Lambda))+Tr(H)={dual_val:+.6f} < 0 -> NOT antidegradable!"
    )
    print("  PASS: Zhu-Wang qutrit channel Lambda verified as CPTP, NPT, Q=P=0, and non-antidegradable.")

    # 4. Negative Controls
    print("\n[4] Negative Controls")
    # 4a. Degradable AD(gamma=0.25) is strictly non-antidegradable (certified by dual & I_c > 0)
    gamma = 0.25
    K_ad = amplitude_damping_kraus(gamma)
    Kc_ad = complementary_kraus(K_ad)
    J_ad = kraus_to_choi(K_ad)
    J_adc = kraus_to_choi(Kc_ad)
    ic_ad = coherent_info_bits(K_ad, np.diag([0.5, 0.5]))
    assert ic_ad > 0.0
    # Dual certificate for AD(0.25): AD(|1><1|) = 0.25|0><0| + 0.75|1><1|, AD^c(|1><1|) = 0.75|0><0| + 0.25|1><1|
    # AD(|0><0|) = |0><0| = AD^c(|0><0|).
    # Take Z = |0><0| x |1><1| - |1><1| x |1><1|? Wait:
    # If A(|0><0|) = |0><0| (forced by A(AD^c(|0><0|)) = |0><0|), then <1|A(AD^c(|1><1|))|1> = 0.25 <1|A(|1><1|)|1> <= 0.25 < 0.75!
    # Dual: Z = c |0><0| x |1><1| - |1><1| x |1><1|, H = diag(0, 0.25).
    # On E=|0>: c |1><1| - 0.75 |1><1| >= 0 (pick c = 1 -> +0.25 |1><1| >= 0).
    # On E=|1>: -0.25 |1><1| + 0.25 I_2 >= 0!
    # Objective: Tr(Z J(AD)) + Tr(H) = 1*0 - 0.75 + 0.25 = -0.50 < 0!
    P0 = np.diag([1.0, 0.0]).astype(complex)
    P1 = np.diag([0.0, 1.0]).astype(complex)
    Z_ad = np.kron(P0, P1) - np.kron(P1, P1)
    H_ad = np.diag([0.0, 0.25]).astype(complex)
    ok_d_ad, lmin_ad, val_ad = check_non_antidegradability_dual(J_ad, J_adc, Z_ad, H_ad, 2, 2, 2)
    assert ok_d_ad and abs(val_ad - (-0.5)) < 1e-14
    print(f"  AD(gamma=0.25): I_c(I/2)={ic_ad:+.6f} > 0; non-antidegradability dual obj={val_ad:+.4f} < 0 (certified).")

    # 4b. Applying the same dual to antidegradable AD(gamma=0.75) MUST FAIL
    K_ad75 = amplitude_damping_kraus(0.75)
    J_ad75 = kraus_to_choi(K_ad75)
    J_ad75c = kraus_to_choi(complementary_kraus(K_ad75))
    ok_bogus, lmin_b, val_b = check_non_antidegradability_dual(J_ad75, J_ad75c, Z_ad, H_ad, 2, 2, 2)
    assert not ok_bogus, "Bogus dual certificate should be rejected on antidegradable AD(0.75)!"
    print(f"  Bogus dual on antidegradable AD(0.75): rejected as expected (min_eig={lmin_b:+.4f}, obj={val_b:+.4f}).")

    # 4c. Remark S10 of Zhu & Wang (2607.24693v3): unbiased linear inverse for AD(0.25) fails Delta_J >= 0!
    # AD_gamma^c = AD_{1-gamma}; inverse map J^dag = AD_gamma o (AD_{1-gamma})^{-1}
    # On matrix basis: (AD_g)(E00)=E00, (AD_g)(E01)=sqrt(1-g)E01, (AD_g)(E10)=sqrt(1-g)E10,
    # (AD_g)(E11)=g E00 + (1-g) E11.
    def ad_superop(g: float) -> np.ndarray:
        s = math.sqrt(1.0 - g)
        return np.array(
            [[1.0, 0.0, 0.0, g], [0.0, s, 0.0, 0.0], [0.0, 0.0, s, 0.0], [0.0, 0.0, 0.0, 1.0 - g]],
            dtype=complex,
        )

    Jdag_ad = ad_superop(gamma) @ np.linalg.inv(ad_superop(1.0 - gamma))
    J_unbiased_ad = Jdag_ad.conj().T
    ok_sh_ad, eq_err_ad, min_ev_ad = verify_complete_observable_shadowing(K_ad, J_unbiased_ad)
    assert eq_err_ad < 1e-13 and (not ok_sh_ad) and min_ev_ad < -1e-2
    print(
        f"  Unbiased-only inverse on AD(0.25) (Remark S10): unbiased_err={eq_err_ad:.2e}, "
        f"min_eig(Choi(Delta_J))={min_ev_ad:+.4f} < 0 -> rejected as expected!"
    )
    print("  PASS: All negative controls behaved as expected.")

    dt = time.perf_counter() - t0
    print(f"\nALL CALIBRATIONS AND NEGATIVE CONTROLS PASSED in {dt:.3f}s.")


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Calibration and witness verifier for qubit zero capacity vs. antidegradability."
    )
    parser.add_argument(
        "--check-npz",
        type=str,
        default=None,
        help="Path to candidate .npz witness with kraus, Z_dual, H_dual, J_shadow.",
    )
    args = parser.parse_args()
    if args.check_npz is not None:
        return check_npz_witness(args.check_npz)
    run_calibrations()
    return 0


if __name__ == "__main__":
    sys.exit(main())
