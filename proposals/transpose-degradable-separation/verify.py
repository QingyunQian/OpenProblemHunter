#!/usr/bin/env python3
"""
Exact CPTP, degradability, transpose-degradability, and SDP dual non-degradability
certificate verifier for finite-dimensional quantum channels.

Given Kraus operators {K_e : C^{d_A} -> C^{d_B}}_{e=0}^{d_E-1} of a channel Phi:
  - Computes Choi matrices J(Phi), J(Phi^c), and J(T o Phi^c).
  - Verifies CPTP of Phi and any candidate degrading / transpose-degrading map D.
  - Verifies D o Phi = T o Phi^c (transpose-degradability) or D o Phi = Phi^c (degradability).
  - Verifies any Hermitian SDP dual certificate (Z, H) with
        A_Phi^*(Z) + H (x) I_E >= 0   and   Tr(Z J(Phi^c)) + Tr(H) < 0,
    which rigorously proves that NO CPTP map E satisfies E o Phi = Phi^c (non-degradability),
    even when Phi is rank-deficient and linear superoperator inversion is non-unique.

Calibrations:
  1. Qubit amplitude damping channel (gamma = 0.25 < 1/2): verifies CPTP and
     exact degradability D o Phi = Phi^c with D = AD((1-2*gamma)/(1-gamma)).
  2. Qubit amplitude damping channel (gamma = 0.75 > 1/2): verifies CPTP,
     antidegradability, and an explicit strict-margin SDP dual certificate (Z, H)
     proving rigorously that Phi_{0.75} is NOT degradable.
  3. Optimal 1->2 universal symmetric qubit cloning channel W_CP (Brzic-Grinko-
     Studzinski-Quintino 2026, arXiv:2603.23628, Thm. 2 & Cor. 1): verifies
     both an explicit CPTP transpose-degrading map D_tdeg (D_tdeg o W_CP = T o W_CP^c)
     and an explicit CPTP ordinary degrading map D_deg = T_CP^{(2->1)} (4-outcome
     tetrahedral SIC measure-and-prepare channel, D_deg o W_CP = W_CP^c), plus PPT
     check of W_CP^c.
  4. Negative controls: rejects a non-CP degrading map (transpose map T) and
     rejects a bogus non-degradability dual certificate for the degradable
     channel Phi_{0.25}.
"""

from __future__ import annotations

import argparse
import math
import sys
from typing import Sequence

import numpy as np


# ---------------------------------------------------------------------------
# Core Choi, complementary-channel, composition, and SDP dual routines
# ---------------------------------------------------------------------------

def choi_from_kraus(kraus: Sequence[np.ndarray]) -> np.ndarray:
    """
    Unnormalized Choi matrix J(Phi) = sum_{i,j} |i><j|_A (x) Phi(|i><j|)_B
    on C^{d_A} (x) C^{d_B} (row-major block ordering: block (i, j) is Phi(|i><j|)).
    """
    dB, dA = kraus[0].shape
    J = np.zeros((dA * dB, dA * dB), dtype=np.complex128)
    for K in kraus:
        K = np.asarray(K, dtype=np.complex128)
        if K.shape != (dB, dA):
            raise ValueError("All Kraus operators must have the same shape (d_B, d_A).")
        v = K.T.reshape(dA * dB)
        J += np.outer(v, v.conj())
    return J


def complementary_kraus(kraus: Sequence[np.ndarray]) -> list[np.ndarray]:
    """
    Given Kraus operators {K_e : C^{d_A} -> C^{d_B}}_{e=0}^{d_E-1}, return the
    complementary Kraus operators {L_b : C^{d_A} -> C^{d_E}}_{b=0}^{d_B-1}
    defined by (L_b)_{e, a} = (K_e)_{b, a}.
    """
    dE = len(kraus)
    dB, dA = kraus[0].shape
    out: list[np.ndarray] = []
    for b in range(dB):
        Lb = np.zeros((dE, dA), dtype=np.complex128)
        for e in range(dE):
            Lb[e, :] = kraus[e][b, :]
        out.append(Lb)
    return out


def partial_transpose_output(J: np.ndarray, d_in: int, d_out: int) -> np.ndarray:
    """Return J(T o Psi) = J(Psi)^{T_out} on C^{d_in} (x) C^{d_out}."""
    return J.reshape(d_in, d_out, d_in, d_out).transpose(0, 3, 2, 1).reshape(
        d_in * d_out, d_in * d_out
    )


def verify_choi_cptp(J: np.ndarray, d_in: int, d_out: int, tol: float = 1e-10) -> dict:
    """Verify that unnormalized Choi matrix J on C^{d_in} (x) C^{d_out} is CPTP."""
    herm_err = float(np.linalg.norm(J - J.conj().T, ord="fro"))
    J_h = 0.5 * (J + J.conj().T)
    min_eig = float(np.min(np.linalg.eigvalsh(J_h)))
    J4 = J_h.reshape(d_in, d_out, d_in, d_out)
    tr_out = np.einsum("iaja->ij", J4)
    tp_err = float(np.linalg.norm(tr_out - np.eye(d_in), ord="fro"))
    passed = herm_err <= tol and min_eig >= -tol and tp_err <= tol
    return {
        "herm_err": herm_err,
        "min_eig": min_eig,
        "tp_err": tp_err,
        "passed": passed,
    }


def compose_choi(
    J_D: np.ndarray, J_Phi: np.ndarray, dA: int, dB: int, dE: int
) -> np.ndarray:
    """
    Compute Choi matrix J(D o Phi) = A_Phi(J_D) on C^{d_A} (x) C^{d_E}
    from J_D on C^{d_B} (x) C^{d_E} and J_Phi on C^{d_A} (x) C^{d_B}.
    """
    JP = J_Phi.reshape(dA, dB, dA, dB)
    JD = J_D.reshape(dB, dE, dB, dE)
    out = np.einsum("abcd,bedf->aecf", JP, JD)
    return out.reshape(dA * dE, dA * dE)


def adjoint_A_Phi(
    Z: np.ndarray, J_Phi: np.ndarray, dA: int, dB: int, dE: int
) -> np.ndarray:
    """
    Adjoint linear map A_Phi^*(Z) on C^{d_B} (x) C^{d_E} satisfying
    <Z, A_Phi(X)>_HS = <A_Phi^*(Z), X>_HS for all Hermitian Z, X.
    """
    JP = J_Phi.reshape(dA, dB, dA, dB)
    Z4 = Z.reshape(dA, dE, dA, dE)
    adj = np.einsum("aecf,abcd->bedf", Z4, JP.conj())
    return adj.reshape(dB * dE, dB * dE)


def verify_degrading_map(
    J_Phi: np.ndarray,
    J_target: np.ndarray,
    J_D: np.ndarray,
    dA: int,
    dB: int,
    dE: int,
    tol: float = 1e-10,
) -> dict:
    """Verify J_D is CPTP (B -> E) and satisfies A_Phi(J_D) = J_target."""
    cptp = verify_choi_cptp(J_D, dB, dE, tol=tol)
    comp = compose_choi(J_D, J_Phi, dA, dB, dE)
    eq_err = float(np.linalg.norm(comp - J_target, ord="fro"))
    return {
        "cptp": cptp,
        "eq_err": eq_err,
        "passed": cptp["passed"] and eq_err <= tol,
    }


def verify_non_degradability_dual_certificate(
    J_Phi: np.ndarray,
    J_target: np.ndarray,
    Z: np.ndarray,
    H: np.ndarray,
    dA: int,
    dB: int,
    dE: int,
    tol: float = 1e-10,
) -> dict:
    """
    Verify an SDP dual (Farkas) certificate (Z, H) proving NO CPTP map E: B -> E
    satisfies E o Phi = Psi (where J(Psi) = J_target):
      1. Z = Z^dag (dA*dE x dA*dE) and H = H^dag (dB x dB).
      2. M_dual := A_Phi^*(Z) + H (x) I_E >= 0 (positive semidefinite).
      3. dual_obj := Tr(Z J_target) + Tr(H) < 0 (strictly negative).

    Proof of soundness: if any X >= 0 with Tr_E(X) = I_B satisfied A_Phi(X) = J_target,
    then 0 <= Tr(M_dual X) = Tr(Z A_Phi(X)) + Tr(H Tr_E(X)) = Tr(Z J_target) + Tr(H) < 0.
    To be immune to roundoff, require dual_obj < -tol and min_eig(M_dual) >= -tol
    with strict safety margin: dual_obj + dB * max(0, -min_eig(M_dual)) < -tol.
    """
    Z = np.asarray(Z, dtype=np.complex128)
    H = np.asarray(H, dtype=np.complex128)
    z_herm_err = float(np.linalg.norm(Z - Z.conj().T, ord="fro"))
    h_herm_err = float(np.linalg.norm(H - H.conj().T, ord="fro"))
    Z_h = 0.5 * (Z + Z.conj().T)
    H_h = 0.5 * (H + H.conj().T)

    M_dual = adjoint_A_Phi(Z_h, J_Phi, dA, dB, dE) + np.kron(H_h, np.eye(dE, dtype=np.complex128))
    M_dual = 0.5 * (M_dual + M_dual.conj().T)
    min_eig = float(np.min(np.linalg.eigvalsh(M_dual)))
    dual_obj = float(np.real(np.trace(Z_h @ J_target) + np.trace(H_h)))

    # Guaranteed contradiction margin even if min_eig is slightly negative (-1e-15):
    # Shifting H -> H + max(0, -min_eig) * I_B makes M_dual >= 0 exactly and raises dual_obj by dB * shift.
    adjusted_obj = dual_obj + dB * max(0.0, -min_eig)
    passed = (
        z_herm_err <= tol
        and h_herm_err <= tol
        and min_eig >= -tol
        and adjusted_obj < -tol
    )
    return {
        "z_herm_err": z_herm_err,
        "h_herm_err": h_herm_err,
        "min_eig_M_dual": min_eig,
        "dual_obj": dual_obj,
        "adjusted_obj": adjusted_obj,
        "passed": passed,
    }


# ---------------------------------------------------------------------------
# Calibration channels & main suite
# ---------------------------------------------------------------------------

def amplitude_damping_kraus(gamma: float) -> list[np.ndarray]:
    return [
        np.array([[1.0, 0.0], [0.0, math.sqrt(1.0 - gamma)]], dtype=np.complex128),
        np.array([[0.0, math.sqrt(gamma)], [0.0, 0.0]], dtype=np.complex128),
    ]


def run_calibrations() -> int:
    print("=== Calibration: transpose-degradable-separation ===")
    all_ok = True

    # Calib 1: Qubit amplitude damping gamma = 0.25 < 1/2 (degradable)
    g1 = 0.25
    K1 = amplitude_damping_kraus(g1)
    L1 = complementary_kraus(K1)
    J1 = choi_from_kraus(K1)
    J1c = choi_from_kraus(L1)
    cptp1 = verify_choi_cptp(J1, 2, 2)
    J_D1 = choi_from_kraus(amplitude_damping_kraus((1.0 - 2.0 * g1) / (1.0 - g1)))
    deg1 = verify_degrading_map(J1, J1c, J_D1, 2, 2, 2)
    pass_1 = cptp1["passed"] and deg1["passed"]
    all_ok &= pass_1
    print(
        f"[{'PASS' if pass_1 else 'FAIL'}] Calib 1 (Qubit AD gamma=0.25, degradable): "
        f"Phi CPTP={cptp1['passed']}, D CPTP={deg1['cptp']['passed']}, "
        f"||D o Phi - Phi^c||_F = {deg1['eq_err']:.3e}"
    )

    # Calib 2: Qubit amplitude damping gamma = 0.75 > 1/2 (antidegradable, NOT degradable)
    g2 = 0.75
    K2 = amplitude_damping_kraus(g2)
    L2 = complementary_kraus(K2)
    J2 = choi_from_kraus(K2)
    J2c = choi_from_kraus(L2)
    cptp2 = verify_choi_cptp(J2, 2, 2)
    # Antidegradability check: E o Phi^c = Phi with E = AD((2*g2 - 1)/g2)
    J_anti = choi_from_kraus(amplitude_damping_kraus((2.0 * g2 - 1.0) / g2))
    anti2 = verify_degrading_map(J2c, J2, J_anti, 2, 2, 2)
    # Explicit dual certificate (Z, H) proving NO CPTP degrading map E satisfies E o Phi = Phi^c
    phi_p = np.array([1.0, 0.0, 0.0, 1.0], dtype=np.complex128) / math.sqrt(2.0)
    Z2 = -np.outer(phi_p, phi_p.conj())
    H2 = np.diag([0.75, 0.45]).astype(np.complex128)
    dual2 = verify_non_degradability_dual_certificate(J2, J2c, Z2, H2, 2, 2, 2)
    pass_2 = cptp2["passed"] and anti2["passed"] and dual2["passed"]
    all_ok &= pass_2
    print(
        f"[{'PASS' if pass_2 else 'FAIL'}] Calib 2 (Qubit AD gamma=0.75, non-degradable): "
        f"antidegradable err={anti2['eq_err']:.3e}; dual certificate min_eig={dual2['min_eig_M_dual']:.6f} > 0, "
        f"Tr(Z J(Phi^c))+Tr(H)={dual2['dual_obj']:.6f} < 0 => rigorously NOT degradable"
    )

    # Calib 3: Optimal 1->2 universal symmetric qubit cloning channel W_CP (2603.23628 Thm 2 & Cor 1)
    # dA = 2, dB = 3 (Sym^2(C^2)), dE = 2 (optimal 1->1 transposition channel T_CP^{(1->1)})
    K_cl = [
        np.array([[math.sqrt(2 / 3), 0.0], [0.0, math.sqrt(1 / 3)], [0.0, 0.0]], dtype=np.complex128),
        np.array([[0.0, 0.0], [math.sqrt(1 / 3), 0.0], [0.0, math.sqrt(2 / 3)]], dtype=np.complex128),
    ]
    L_cl = complementary_kraus(K_cl)
    J_cl = choi_from_kraus(K_cl)
    J_clc = choi_from_kraus(L_cl)
    J_T_clc = partial_transpose_output(J_clc, 2, 2)
    cptp_cl = verify_choi_cptp(J_cl, 2, 3)
    ppt_clc = verify_choi_cptp(J_T_clc, 2, 2)  # T o Phi^c is CP <=> Phi^c is PPT

    # Explicit transpose-degrading map D_tdeg: trace one cloned qubit + 50% depolarizing
    M0 = np.array([[1.0, 0.0, 0.0], [0.0, 1.0 / math.sqrt(2.0), 0.0]], dtype=np.complex128)
    M1 = np.array([[0.0, 1.0 / math.sqrt(2.0), 0.0], [0.0, 0.0, 1.0]], dtype=np.complex128)
    paulis = [
        np.eye(2, dtype=np.complex128),
        np.array([[0, 1], [1, 0]], dtype=np.complex128),
        np.array([[0, -1j], [1j, 0]], dtype=np.complex128),
        np.array([[1, 0], [0, -1]], dtype=np.complex128),
    ]
    K_tdeg = [
        math.sqrt(pw) * (P @ M)
        for pw, P in zip((5 / 8, 1 / 8, 1 / 8, 1 / 8), paulis)
        for M in (M0, M1)
    ]
    J_tdeg = choi_from_kraus(K_tdeg)
    res_tdeg = verify_degrading_map(J_cl, J_T_clc, J_tdeg, 2, 3, 2)

    # Explicit ordinary degrading map D_deg = T_CP^{(2->1)} (4-outcome tetrahedral SIC measure-and-prepare)
    s2 = math.sqrt(2.0 / 3.0)
    sic_vecs = [
        np.array([1.0, 0.0], dtype=np.complex128),
        np.array([1.0 / math.sqrt(3.0), s2], dtype=np.complex128),
        np.array([1.0 / math.sqrt(3.0), s2 * np.exp(2j * math.pi / 3.0)], dtype=np.complex128),
        np.array([1.0 / math.sqrt(3.0), s2 * np.exp(4j * math.pi / 3.0)], dtype=np.complex128),
    ]
    K_deg = []
    for v in sic_vecs:
        v2 = np.array([v[0] ** 2, math.sqrt(2.0) * v[0] * v[1], v[1] ** 2], dtype=np.complex128)
        K_deg.append(math.sqrt(3.0 / 4.0) * np.outer(v.conj(), v2.conj()))
    J_deg = choi_from_kraus(K_deg)
    res_deg = verify_degrading_map(J_cl, J_clc, J_deg, 2, 3, 2)

    pass_3 = cptp_cl["passed"] and ppt_clc["passed"] and res_tdeg["passed"] and res_deg["passed"]
    all_ok &= pass_3
    print(
        f"[{'PASS' if pass_3 else 'FAIL'}] Calib 3 (1->2 universal qubit cloner W_CP, 2603.23628 Cor. 1): "
        f"Phi^c PPT={ppt_clc['passed']}, transpose-degrading err={res_tdeg['eq_err']:.3e}, "
        f"ordinary degrading (T_CP^{{(2->1)}}) err={res_deg['eq_err']:.3e}"
    )

    # Calib 4: Negative controls
    # (a) Non-CP map (transpose T on qubit, Choi = SWAP with min eig -1) rejected as degrading map
    J_swap = np.array(
        [[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]], dtype=np.complex128
    )
    bad_map = verify_degrading_map(J1, J1c, J_swap, 2, 2, 2)
    # (b) Trying to certify degradable channel Phi_{0.25} as non-degradable using (Z2, H2) fails
    bad_dual = verify_non_degradability_dual_certificate(J1, J1c, Z2, H2, 2, 2, 2)
    pass_4 = (not bad_map["passed"] and bad_map["cptp"]["min_eig"] < -0.5) and (not bad_dual["passed"])
    all_ok &= pass_4
    print(
        f"[{'PASS' if pass_4 else 'FAIL'}] Calib 4 (Negative controls): "
        f"non-CP transpose map rejected (min_eig={bad_map['cptp']['min_eig']:.2f})={not bad_map['passed']}; "
        f"bogus dual certificate for degradable AD(0.25) rejected (min_eig={bad_dual['min_eig_M_dual']:.3f}, "
        f"obj={bad_dual['dual_obj']:.3f})={not bad_dual['passed']}"
    )

    print(f"OVERALL: {'ALL CALIBRATIONS PASSED' if all_ok else 'CALIBRATION FAILED'}")
    return 0 if all_ok else 1


def check_candidate_npz(path: str) -> int:
    """
    Verify a candidate YES witness (strictly transpose-degradable, non-degradable channel)
    stored in an .npz archive containing:
      - kraus: (dE, dB, dA) complex array of Kraus operators for Phi
      - J_D_tdeg: (dB*dE, dB*dE) Choi matrix of CPTP transpose-degrading map (D o Phi = T o Phi^c)
      - Z_dual: (dA*dE, dA*dE) Hermitian matrix for non-degradability dual certificate
      - H_dual: (dB, dB) Hermitian matrix for non-degradability dual certificate
    """
    data = np.load(path)
    kraus_arr = data["kraus"]
    dE, dB, dA = kraus_arr.shape
    kraus = [kraus_arr[e] for e in range(dE)]
    J_Phi = choi_from_kraus(kraus)
    J_Phic = choi_from_kraus(complementary_kraus(kraus))
    J_T_Phic = partial_transpose_output(J_Phic, dA, dE)

    cptp = verify_choi_cptp(J_Phi, dA, dB)
    tdeg = verify_degrading_map(J_Phi, J_T_Phic, data["J_D_tdeg"], dA, dB, dE)
    nondeg = verify_non_degradability_dual_certificate(
        J_Phi, J_Phic, data["Z_dual"], data["H_dual"], dA, dB, dE
    )
    print(f"Dimensions: dA={dA}, dB={dB}, dE={dE}")
    print(f"Phi CPTP:                {cptp['passed']} (min_eig={cptp['min_eig']:.3e}, tp_err={cptp['tp_err']:.3e})")
    print(f"Transpose-degradable:    {tdeg['passed']} (D CPTP={tdeg['cptp']['passed']}, eq_err={tdeg['eq_err']:.3e})")
    print(
        f"Non-degradable (dual):   {nondeg['passed']} "
        f"(min_eig={nondeg['min_eig_M_dual']:.3e}, dual_obj={nondeg['dual_obj']:.3e})"
    )
    ok = cptp["passed"] and tdeg["passed"] and nondeg["passed"]
    print(f"WITNESS VERDICT: {'VALID SEPARATION CERTIFIED' if ok else 'REJECTED'}")
    return 0 if ok else 1


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Verify degradability, transpose-degradability, and SDP dual non-degradability certificates."
    )
    parser.add_argument(
        "--check-npz",
        type=str,
        default=None,
        help="Path to .npz candidate separation witness (kraus, J_D_tdeg, Z_dual, H_dual).",
    )
    args = parser.parse_args()
    if args.check_npz:
        return check_candidate_npz(args.check_npz)
    return run_calibrations()


if __name__ == "__main__":
    sys.exit(main())
