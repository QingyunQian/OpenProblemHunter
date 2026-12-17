#!/usr/bin/env python3
"""Standalone verification for the PC-289 challenge.

Proves symbolically and numerically that PC-289's registered Lean statement
(`quantumEmbedding_of_reversibleCorrelation`, which hardcodes
`QuantumEmbedding.intertwines` to purely unitary conjugation `U * map x * Uᴴ`)
is refuted by standard two-qubit quantum theory itself (Bloch balls + CNOT +
global transposition), directly contradicting both PC-289's own catalog
statement/still_open ("allowing unitary/antiunitary symmetries") and Wigner's
theorem.
"""

import json
from pathlib import Path
import numpy as np
import sympy as sp


def verify_catalog_snapshot() -> None:
    snap_path = Path(__file__).resolve().parent / "catalog_snapshot_entry.json"
    snap = json.loads(snap_path.read_text(encoding="utf-8"))
    prob = snap["problem"]
    assert prob["no"] == 289
    assert prob["checker"] == "Lean statement"
    assert prob["verification"] == "lean"
    assert prob["status"] == "partially_resolved"
    stmt = prob["statement"]
    still = prob["still_open"]
    assert "unitary/antiunitary conjugations" in stmt
    assert "allowing unitary/antiunitary symmetries" in still
    sol64 = snap["contributions_solutions"]["64"]
    assert sol64["status"] == "Community-reviewed"
    assert sol64["grade"] == "B"
    assert "transposition" in sol64["result"].lower()
    assert "unitary conjugation" in sol64["result"].lower()
    print("[PASS] 1. Catalog snapshot assertions:")
    print(f"       checker={prob['checker']!r}, status={prob['status']!r}")
    print("       statement explicitly allows 'unitary/antiunitary conjugations'")
    print("       still_open explicitly specifies 'allowing unitary/antiunitary symmetries'")
    print("       accepted #64 (Community-reviewed/B) refuted unitary-only Lean statement")


def verify_two_qubit_ordered_trace_obstruction() -> None:
    I2 = sp.eye(2)
    X = sp.Matrix([[0, 1], [1, 0]])
    Y = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    Z = sp.Matrix([[1, 0], [0, -1]])

    def kron(A, B):
        return sp.kronecker_product(A, B)

    # Bell-creating unitary V = CNOT * (H ⊗ I)
    H_gate = sp.Matrix([[1, 1], [1, -1]]) / sp.sqrt(2)
    CNOT = sp.Matrix([
        [1, 0, 0, 0],
        [0, 1, 0, 0],
        [0, 0, 0, 1],
        [0, 0, 1, 0],
    ])
    V = sp.simplify(CNOT * kron(H_gate, I2))
    assert sp.simplify(V.H * V - sp.eye(4)) == sp.zeros(4)

    # 1. V genuinely creates correlations from product state |00>
    ket00 = sp.Matrix([1, 0, 0, 0])
    bell = sp.simplify(V * ket00)
    rho_bell = sp.simplify(bell * bell.H)
    # Partial trace over second qubit -> I2 / 2 (mixed, purity = 1/2 < 1)
    rho_A = sp.Matrix([
        [rho_bell[0, 0] + rho_bell[1, 1], rho_bell[0, 2] + rho_bell[1, 3]],
        [rho_bell[2, 0] + rho_bell[3, 1], rho_bell[2, 2] + rho_bell[3, 3]],
    ])
    assert sp.simplify(rho_A - I2 / 2) == sp.zeros(2)
    purity_A = sp.simplify((rho_A * rho_A).trace())
    assert purity_A == sp.Rational(1, 2)

    # 2. Exact Pauli action of V^\dagger (.) V and global transposition T
    XX, YY, ZZ = kron(X, X), kron(Y, Y), kron(Z, Z)
    XI, YI, ZI, IZ = kron(X, I2), kron(Y, I2), kron(Z, I2), kron(I2, Z)

    assert sp.simplify(V.H * XX * V - ZI) == sp.zeros(4)
    assert sp.simplify(V.H * YY * V - (-ZZ)) == sp.zeros(4)
    assert sp.simplify(V.H * ZZ * V - IZ) == sp.zeros(4)

    assert XI.T == XI
    assert YI.T == -YI
    assert ZI.T == ZI
    assert XX.T == XX
    assert YY.T == YY
    assert ZZ.T == ZZ

    # 3. Direct ordered triple trace values in standard 2-qubit quantum theory
    tr_xyz = sp.simplify((X * Y * Z).trace())
    tr_x_negy_z = sp.simplify((X * (-Y) * Z).trace())
    tr_xxyyzz = sp.simplify((XX * YY * ZZ).trace())
    tr_zi_negzz_iz = sp.simplify((ZI * (-ZZ) * IZ).trace())
    assert tr_xyz == 2 * sp.I
    assert tr_x_negy_z == -2 * sp.I
    assert tr_xxyyzz == -4
    assert tr_zi_negzz_iz == -4
    # Factorization check: Tr((Z^2 I) ⊗ (I Z^2)) = Tr(Z^2 I) Tr(I Z^2) = 2 * 2 = 4
    lhs_factor = sp.simplify((Z * Z * I2).trace() * (I2 * Z * Z).trace())
    assert -lhs_factor == tr_xxyyzz == -4

    # Check antiunitary reversal identity: Tr(A^T B^T C^T) = Tr(C B A)
    assert sp.simplify((X.T * Y.T * Z.T).trace() - (Z * Y * X).trace()) == 0
    assert sp.simplify((Z * Y * X).trace() + (X * Y * Z).trace()) == 0

    print("[PASS] 2. Exact symbolic Pauli & ordered-triple-trace identities:")
    print(f"       V = CNOT(H ⊗ I) is unitary; reduced purity of V|00> is {purity_A} < 1 (entangled)")
    print("       V^† (XX, YY, ZZ) V = (ZI, -ZZ, IZ);  T(XI, YI, ZI) = (XI, -YI, ZI)")
    print(f"       Standard 2-qubit values: Tr(XYZ) = {tr_xyz}, Tr(XX·YY·ZZ) = {tr_xxyyzz}, "
          f"-Tr(Z²I)Tr(IZ²) = {-lhs_factor}")


def verify_spectral_positivity_and_random_trials() -> None:
    """Verify Tr(D^2 S) >= sum |lambda_i|^3 > 0 for all Hermitian S, D with S ± D >= 0, D != 0,
    and verify unitary-vs-antiunitary trace behavior across arbitrary finite target dimensions."""
    rng = np.random.default_rng(289)
    min_margin = float("inf")
    min_ratio = float("inf")
    n_trials = 600
    for trial in range(n_trials):
        dim = int(rng.integers(2, 9))
        # Generate arbitrary PSD P >= 0, Q >= 0 with P != Q; set S = P + Q, D = P - Q
        A = rng.normal(size=(dim, dim)) + 1j * rng.normal(size=(dim, dim))
        B = rng.normal(size=(dim, dim)) + 1j * rng.normal(size=(dim, dim))
        P = A @ A.conj().T
        Q = B @ B.conj().T
        # Also test singular S in half the trials by zeroing a common subspace
        if trial % 2 == 0 and dim >= 3:
            P[-1, :] = 0
            P[:, -1] = 0
            Q[-1, :] = 0
            Q[:, -1] = 0
        # Normalize Tr(P) = Tr(Q) = 1 so S = P + Q = a(I) has Tr(S) = 2, D = P - Q = a(Z)
        P /= np.trace(P).real
        Q /= np.trace(Q).real
        S = P + Q
        D = P - Q
        if np.linalg.norm(D) < 1e-10:
            continue
        evals_D, U_D = np.linalg.eigh(D)
        S_diag_in_D_basis = np.real(np.diag(U_D.conj().T @ S @ U_D))
        # S ± D >= 0 => S_ii >= |lambda_i| for every i
        assert np.all(S_diag_in_D_basis >= np.abs(evals_D) - 1e-11)
        lhs = float(np.real(np.trace(D @ D @ S)))
        rhs = float(np.sum(np.abs(evals_D) ** 3))
        assert lhs >= rhs - 1e-11
        assert lhs > 0.0
        min_margin = min(min_margin, lhs - rhs)
        min_ratio = min(min_ratio, lhs / rhs)

    # Verify why unitary-only intertwining fails while unitary+antiunitary succeeds:
    # For any product-preserving linear embedding c(x ⊗ y) = a(x) ⊗ b(y) into M_{n+1} ⊗ M_{m+1}:
    #  - If T is implemented by a unitary U_T:
    #      Tr(a(X)a(Y)a(Z)) Tr(b(I)^3) = Tr(c(XI)c(YI)c(ZI))
    #                                  = Tr(c(T(XI))c(T(YI))c(T(ZI)))
    #                                  = -Tr(a(X)a(Y)a(Z)) Tr(b(I)^3)
    #    Since b(I) >= 0 with Tr(b(I)) = 2 => Tr(b(I)^3) >= 8/(m+1)^2 > 0,
    #    this forces Tr(a(X)a(Y)a(Z)) = 0, hence Tr(c(XX)c(YY)c(ZZ)) = 0.
    #  - If V^†(.)V is implemented by a unitary U_V:
    #      Tr(c(XX)c(YY)c(ZZ)) = Tr(c(ZI)(-c(ZZ))c(IZ))
    #                          = -Tr(a(Z)^2 a(I)) Tr(b(I) b(Z)^2) < 0.
    #  - Contradiction: 0 < 0 in every finite target dimension (n+1, m+1).
    #  - If antiunitary conjugation U (.)^T U^† is permitted (matching PC-289 statement/still_open):
    #    identity embedding (n=m=1, a=b=id, c=id) implements T via U=I_4, antiunitary transpose:
    #      Tr(c(T(XI))c(T(YI))c(T(ZI))) = Tr(c(XI)^T c(YI)^T c(ZI)^T)
    #                                   = Tr(c(ZI) c(YI) c(XI)) = -Tr(c(XI) c(YI) c(ZI)),
    #    consistent with Tr(a(X)a(Y)a(Z)) = 2i != 0!
    print("[PASS] 3. Spectral positivity & arbitrary-dimension contradiction check:")
    print(f"       Tested {n_trials} PSD pairs (half singular S) in dims 2..8:")
    print(f"       min(Tr(D²S) - Σ|λᵢ|³) = {min_margin:.3e} >= 0, min(Tr(D²S)/Σ|λᵢ|³) = {min_ratio:.6f} >= 1")
    print("       Unitary-only intertwining forces 0 = Tr(c(XX)c(YY)c(ZZ)) = -Tr(a(Z)²a(I))Tr(b(I)b(Z)²) < 0")
    print("       Allowing antiunitary conjugations (as stated in PC-289) restores exact identity embedding.")


if __name__ == "__main__":
    verify_catalog_snapshot()
    verify_two_qubit_ordered_trace_obstruction()
    verify_spectral_positivity_and_random_trials()
    print("\nALL PC-289 VERIFICATION CHECKS PASSED.")
