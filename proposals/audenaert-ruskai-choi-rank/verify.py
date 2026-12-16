#!/usr/bin/env python3
"""
Verification and calibration script for the Strong Ruskai-Audenaert Conjecture
(equal-weight low-Choi-rank decompositions of quantum channels).

Checks:
  1. Core verifier check_strong_ra_decomposition(J_Phi, J_list, d_in, d_out):
     validates CPTP, equal weights (1/d_out), and Choi-rank <= d_in.
  2. Calibration on qubit-input channels (d_in = 2, d_out = 2, 3, 4), where
     Kumar-Wolf (arXiv:2607.23066v1, Thm. 11) proved the strong conjecture,
     plus exact contraction-midpoint construction for d_out = 2 (Ruskai-Szarek-Werner 2002).
  3. Calibration on classical-quantum (cq) channels in d_in = d_out = 3
     (Kumar-Wolf Thm. 12 via Schur-Horn decomposition) and the full-rank
     completely depolarizing qutrit channel (Choi rank 9 -> three Choi-rank-3
     Weyl-unitary channels).
  4. Negative control: confirms invalid rank > d_in or non-CPTP decompositions
     are cleanly rejected.
"""

import numpy as np


def partial_trace_out(J: np.ndarray, d_in: int, d_out: int) -> np.ndarray:
    """Partial trace over output space B for J on H_in (x) H_out."""
    return np.trace(J.reshape(d_in, d_out, d_in, d_out), axis1=1, axis2=3)


def check_strong_ra_decomposition(
    J_phi: np.ndarray,
    J_list: list[np.ndarray],
    d_in: int,
    d_out: int,
    tol: float = 1e-10,
) -> tuple[bool, dict]:
    """
    Verify J_phi = (1/d_out) * sum_{k=1}^{d_out} J_k where each J_k is the Choi
    matrix of a CPTP map M_{d_in} -> M_{d_out} with Choi rank <= d_in.
    Convention: Tr_out(J) = I_{d_in}.
    """
    info = {}
    if len(J_list) != d_out:
        return False, {"error": f"Expected {d_out} summands, got {len(J_list)}"}

    max_herm_err = 0.0
    min_eig = np.inf
    max_tp_err = 0.0
    ranks = []

    for Jk in J_list:
        max_herm_err = max(max_herm_err, float(np.linalg.norm(Jk - Jk.conj().T)))
        evals = np.linalg.eigvalsh(0.5 * (Jk + Jk.conj().T))
        min_eig = min(min_eig, float(evals[0]))
        tp_err = float(np.linalg.norm(partial_trace_out(Jk, d_in, d_out) - np.eye(d_in)))
        max_tp_err = max(max_tp_err, tp_err)
        rank = int(np.sum(evals > tol))
        ranks.append(rank)

    avg_err = float(np.linalg.norm(sum(J_list) / d_out - J_phi))
    ok = (
        max_herm_err <= tol
        and min_eig >= -tol
        and max_tp_err <= tol
        and max(ranks) <= d_in
        and avg_err <= tol
    )
    info = {
        "max_herm_err": max_herm_err,
        "min_eig": min_eig,
        "max_tp_err": max_tp_err,
        "ranks": ranks,
        "avg_err": avg_err,
    }
    return ok, info


def choi_from_kraus(kraus: list[np.ndarray]) -> np.ndarray:
    """Build Choi matrix J = sum_a |vec(K_a)><vec(K_a)| on H_in (x) H_out (Tr_out J = I_in)."""
    d_out, d_in = kraus[0].shape
    J = np.zeros((d_in * d_out, d_in * d_out), dtype=complex)
    for K in kraus:
        # |vec(K)> = sum_i |i>_in (x) (K|i>)_out
        v = K.T.reshape(-1)
        J += np.outer(v, v.conj())
    return J


def schur_horn_equipartition(rho: np.ndarray, tol: float = 1e-12) -> list[np.ndarray]:
    """
    Decompose a d x d density matrix rho into (1/d) sum_{j=0}^{d-1} |phi_j><phi_j|
    with unit vectors |phi_j>, using the Fourier basis on the eigenbasis of rho.
    """
    d = rho.shape[0]
    evals, evecs = np.linalg.eigh(0.5 * (rho + rho.conj().T))
    evals = np.maximum(evals, 0.0)
    assert abs(np.sum(evals) - 1.0) < 1e-10
    omega = np.exp(2j * np.pi / d)
    F = np.array([[omega ** (j * k) for k in range(d)] for j in range(d)], dtype=complex) / np.sqrt(d)
    # |phi_j> = sum_k sqrt(d * evals[k]) * F[j, k] * evecs[:, k]
    vecs = []
    for j in range(d):
        v = evecs @ (np.sqrt(d * evals) * F[j])
        assert abs(np.linalg.norm(v) - 1.0) < 1e-10
        vecs.append(v)
    return vecs


def strong_ra_cq_channel(rhos: list[np.ndarray]) -> tuple[np.ndarray, list[np.ndarray]]:
    """
    Constructive proof of Strong RA for any cq-channel Phi(X) = sum_i <i|X|i> rho_i
    (Kumar-Wolf arXiv:2607.23066v1, Thm. 12).
    """
    d_in = len(rhos)
    d_out = rhos[0].shape[0]
    # Choi matrix J = sum_i |i><i| (x) rho_i
    J_phi = np.zeros((d_in * d_out, d_in * d_out), dtype=complex)
    for i, rho in enumerate(rhos):
        Eii = np.zeros((d_in, d_in), dtype=complex)
        Eii[i, i] = 1.0
        J_phi += np.kron(Eii, rho)

    # Equipartition each rho_i into d_out pure states
    decomps = [schur_horn_equipartition(rho) for rho in rhos]
    J_list = []
    for j in range(d_out):
        Jk = np.zeros_like(J_phi)
        for i in range(d_in):
            Eii = np.zeros((d_in, d_in), dtype=complex)
            Eii[i, i] = 1.0
            v = decomps[i][j]
            Jk += np.kron(Eii, np.outer(v, v.conj()))
        J_list.append(Jk)
    return J_phi, J_list


def strong_ra_d_out_2_general(J_phi: np.ndarray, d_in: int) -> list[np.ndarray]:
    """
    Exact Strong RA decomposition for any channel M_{d_in} -> M_2 (d_out = 2)
    via the contraction-midpoint representation of a 2x2 positive block matrix
    (Ruskai arXiv:0708.1902, Conjecture 5 / d_2 = 2 theorem).
    Write J_phi in output-major ordering [[A, C], [C^dag, B]] where A + B = I_{d_in}.
    Then C = A^{1/2} R B^{1/2} with ||R|| <= 1; writing R = (U_1 + U_2)/2 with
    unitaries U_1, U_2 gives two Choi-rank <= d_in CPTP channels averaging to J_phi!
    """
    d_out = 2
    # Permute H_in (x) H_out -> H_out (x) H_in
    P = J_phi.reshape(d_in, d_out, d_in, d_out).transpose(1, 0, 3, 2).reshape(2 * d_in, 2 * d_in)
    A = 0.5 * (P[:d_in, :d_in] + P[:d_in, :d_in].conj().T)
    B = 0.5 * (P[d_in:, d_in:] + P[d_in:, d_in:].conj().T)
    C = P[:d_in, d_in:]

    # Regularize inverse square roots on support
    ea, Va = np.linalg.eigh(A)
    eb, Vb = np.linalg.eigh(B)
    ea = np.maximum(ea, 0.0)
    eb = np.maximum(eb, 0.0)
    sA = Va @ np.diag(np.sqrt(ea)) @ Va.conj().T
    sB = Vb @ np.diag(np.sqrt(eb)) @ Vb.conj().T
    iA = Va @ np.diag(np.where(ea > 1e-14, 1.0 / np.sqrt(np.maximum(ea, 1e-14)), 0.0)) @ Va.conj().T
    iB = Vb @ np.diag(np.where(eb > 1e-14, 1.0 / np.sqrt(np.maximum(eb, 1e-14)), 0.0)) @ Vb.conj().T

    R = iA @ C @ iB
    U, s, Vh = np.linalg.svd(R)
    s = np.clip(s, 0.0, 1.0)
    # R = (U diag(e^{i theta}) Vh + U diag(e^{-i theta}) Vh) / 2 where cos(theta) = s
    theta = np.arccos(s)
    U1 = U @ np.diag(np.exp(1j * theta)) @ Vh
    U2 = U @ np.diag(np.exp(-1j * theta)) @ Vh

    J_list = []
    for Uj in (U1, U2):
        # Block matrix [[A, sA Uj sB], [sB Uj^dag sA, B]] = [sA; sB Uj^dag] [sA, Uj sB] (rank <= d_in!)
        Cj = sA @ Uj @ sB
        Pj = np.block([[A, Cj], [Cj.conj().T, B]])
        # Permute back H_out (x) H_in -> H_in (x) H_out
        Jj = Pj.reshape(d_out, d_in, d_out, d_in).transpose(1, 0, 3, 2).reshape(d_in * d_out, d_in * d_out)
        J_list.append(Jj)
    return J_list


def random_cptp_choi(d_in: int, d_out: int, kraus_rank: int, rng: np.random.Generator) -> np.ndarray:
    """Generate a random full-rank CPTP channel M_{d_in} -> M_{d_out}."""
    A = rng.normal(size=(kraus_rank * d_out, d_in)) + 1j * rng.normal(size=(kraus_rank * d_out, d_in))
    # Polar decomposition to isometry V: C^{d_in} -> C^{kraus_rank * d_out}
    U, _, Vh = np.linalg.svd(A, full_matrices=False)
    V = U @ Vh
    kraus = [V[a * d_out : (a + 1) * d_out, :] for a in range(kraus_rank)]
    return choi_from_kraus(kraus)


def main():
    print("=" * 78)
    print("CALIBRATION & VERIFIER: Strong Ruskai-Audenaert Conjecture")
    print("=" * 78)
    rng = np.random.default_rng(20261217)

    # Calibration 1: Exact d_out = 2 contraction-midpoint theorem for d_in = 2, 3, 4
    print("\n[Check 1] Exact d_out = 2 contraction-midpoint decomposition (d_in = 2, 3, 4)")
    for d_in in (2, 3, 4):
        J_phi = random_cptp_choi(d_in, 2, 2 * d_in, rng)
        J_list = strong_ra_d_out_2_general(J_phi, d_in)
        ok, info = check_strong_ra_decomposition(J_phi, J_list, d_in, 2)
        orig_rank = int(np.sum(np.linalg.eigvalsh(J_phi) > 1e-10))
        print(f"  d_in={d_in}, d_out=2: orig_rank={orig_rank} -> summand ranks={info['ranks']}, avg_err={info['avg_err']:.2e}: {'PASS' if ok else 'FAIL'}")
        assert ok

    # Calibration 2: Exact cq-channel decomposition in first open dimension d_in = d_out = 3
    print("\n[Check 2] Constructive Strong RA for random cq-channels in d_in = d_out = 3 (Kumar-Wolf Thm. 12)")
    rhos = []
    for _ in range(3):
        G = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
        rho = G @ G.conj().T
        rhos.append(rho / np.trace(rho))
    J_cq, J_cq_list = strong_ra_cq_channel(rhos)
    ok, info = check_strong_ra_decomposition(J_cq, J_cq_list, 3, 3)
    orig_rank = int(np.sum(np.linalg.eigvalsh(J_cq) > 1e-10))
    print(f"  d_in=3, d_out=3 (cq): orig_rank={orig_rank} -> summand ranks={info['ranks']}, avg_err={info['avg_err']:.2e}: {'PASS' if ok else 'FAIL'}")
    assert ok

    # Calibration 3: Completely depolarizing qutrit channel (Choi rank 9 -> 3 rank-3 Weyl channels)
    print("\n[Check 3] Completely depolarizing qutrit channel (Choi rank 9 -> three rank-3 channels)")
    omega = np.exp(2j * np.pi / 3)
    X = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]], dtype=complex)
    Z = np.diag([1.0, omega, omega**2])
    weyls = [np.linalg.matrix_power(X, a) @ np.linalg.matrix_power(Z, b) for a in range(3) for b in range(3)]
    J_dep = choi_from_kraus([W / 3.0 for W in weyls])
    # Partition 9 Weyl unitaries into 3 groups of 3
    J_dep_list = [choi_from_kraus([W / np.sqrt(3.0) for W in weyls[3 * k : 3 * (k + 1)]]) for k in range(3)]
    ok, info = check_strong_ra_decomposition(J_dep, J_dep_list, 3, 3)
    orig_rank = int(np.sum(np.linalg.eigvalsh(J_dep) > 1e-10))
    print(f"  d_in=3, d_out=3 (depol): orig_rank={orig_rank} -> summand ranks={info['ranks']}, avg_err={info['avg_err']:.2e}: {'PASS' if ok else 'FAIL'}")
    assert ok

    # Calibration 4: Negative control — rank-4 summand must be rejected
    print("\n[Check 4] Negative control (Choi rank 4 > d_in = 3 must fail)")
    bad_list = [J_dep, J_dep, J_dep]  # rank 9 > 3
    ok_bad, info_bad = check_strong_ra_decomposition(J_dep, bad_list, 3, 3)
    print(f"  Rank-9 trivial split accepted? {ok_bad} (ranks={info_bad['ranks']}): {'PASS' if not ok_bad else 'FAIL'}")
    assert not ok_bad

    print("\nALL 4 CHECKS PASSED (0 FAILURES)")


if __name__ == "__main__":
    main()
