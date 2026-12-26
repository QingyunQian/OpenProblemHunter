#!/usr/bin/env python3
"""Independent verification of the symmetry-collapsed family loophole in PC-5980 (#507).

Verifies that for any scalable n-qubit spin Hamiltonian with k fixed interchangeable
spin-1/2 groups of sizes N_1, ..., N_k and h = floor(c_0 * log2(n)) individually addressed
qubits (total n = h + sum_i N_i), whose interactions are invariant under independent
permutations within each group, the Schur-Weyl / total-spin decomposition gives at most
    L = 2^h * prod_{i=1}^k floor((N_i + 2)^2 / 4) = O(n^(c_0 + 2k))
effective symmetry-sector degrees of freedom per group-irreducible subspace.

Specifically, for a single permutation-invariant group of N spins-1/2:
- Total spin j ranges over {N/2, N/2 - 1, ..., (N mod 2)/2} (floor(N/2) + 1 values).
- Each spin-j multiplet has dimension 2j + 1.
- The sum of distinct angular-momentum representation dimensions (ignoring multiplicity
  spaces on which every permutation-invariant H acts as the identity!) is:
      sum_{j} (2j + 1) = floor((N + 2)^2 / 4).
- Hence preparing the coupling-independent maximally mixed state over one representative
  state per (j, m) block (weighted by 1/L) guarantees ground-space overlap >= 1/L = Omega(n^-c)
  for EVERY Hamiltonian in the family, regardless of couplings!
"""
import math
import numpy as np


def spin_sector_dim_sum(N: int) -> int:
    """Sum of (2j + 1) over all total spin values j = N/2, N/2 - 1, ..., (N%2)/2."""
    # j = N/2 - r for r = 0, 1, ..., N//2  =>  2j + 1 = N + 1 - 2r
    return sum(N + 1 - 2 * r for r in range(N // 2 + 1))


def main():
    # 1. Verify exact identity sum_j (2j+1) == floor((N+2)^2 / 4) for all N = 1..50
    for N in range(1, 51):
        lhs = spin_sector_dim_sum(N)
        rhs = ((N + 2) ** 2) // 4
        assert lhs == rhs, f"Mismatch at N={N}: {lhs} != {rhs}"
    print("1. Exact identity sum_j (2j+1) = floor((N+2)^2 / 4) verified for N=1..50.")

    # 2. Exact diagonalization check on N = 6 spin-1/2 permutation-invariant + h = 1 individual spin (n = 7 qubits)
    # Build random collective-spin Hamiltonian H = f(S_x, S_y, S_z, sigma_0) where S_a = sum_{i=1}^6 (1/2) sigma_i^a
    I2 = np.eye(2, dtype=np.complex128)
    sx = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    sy = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    sz = np.array([[1, 0], [0, -1]], dtype=np.complex128)

    def kron_all(ops):
        out = ops[0]
        for op in ops[1:]:
            out = np.kron(out, op)
        return out

    N, h = 6, 1
    n = N + h
    dim = 2 ** n
    # Collective spin operators on qubits 1..N (0 is individual)
    Sx = np.zeros((dim, dim), dtype=np.complex128)
    Sy = np.zeros((dim, dim), dtype=np.complex128)
    Sz = np.zeros((dim, dim), dtype=np.complex128)
    for i in range(1, n):
        ops_x = [I2] * n; ops_x[i] = 0.5 * sx; Sx += kron_all(ops_x)
        ops_y = [I2] * n; ops_y[i] = 0.5 * sy; Sy += kron_all(ops_y)
        ops_z = [I2] * n; ops_z[i] = 0.5 * sz; Sz += kron_all(ops_z)
    Z0 = kron_all([sz] + [I2] * N)
    X0 = kron_all([sx] + [I2] * N)
    S2 = Sx @ Sx + Sy @ Sy + Sz @ Sz

    # Construct the coupling-independent trial state rho_n supported on one multiplicity copy per (j, m)
    # Because H commutes with S_N permutations, H is block-diagonal in (j, alpha_mult) with identical blocks
    # across all multiplicity copies alpha_mult of each j!
    # Therefore, choosing a single normalized basis state |j, m, alpha_0> for each (j, m) and |b> for qubit 0
    # yields a projector P_rep of rank L = 2^h * floor((N+2)^2 / 4) such that EVERY eigenspace of H has
    # overlap at least 1 with P_rep (in fact trace(Pi_0 P_rep) >= 1), so rho_n = P_rep / L satisfies
    # Tr(Pi_0 rho_n) >= 1 / L!
    L = (2 ** h) * (((N + 2) ** 2) // 4)
    # Build P_rep explicitly by finding simultaneous eigenstates of S2 and Sz on N qubits, taking one
    # representative per (j, m) eigenvalue pair (via deterministic Gram-Schmidt inside each S2, Sz eigenspace)
    # Equivalently, construct P_rep on the N-qubit space first (dim 2^N = 64):
    dN = 2 ** N
    SxN = np.zeros((dN, dN), dtype=np.complex128)
    SyN = np.zeros((dN, dN), dtype=np.complex128)
    SzN = np.zeros((dN, dN), dtype=np.complex128)
    for i in range(N):
        ops_x = [I2] * N; ops_x[i] = 0.5 * sx; SxN += kron_all(ops_x)
        ops_y = [I2] * N; ops_y[i] = 0.5 * sy; SyN += kron_all(ops_y)
        ops_z = [I2] * N; ops_z[i] = 0.5 * sz; SzN += kron_all(ops_z)
    S2N = SxN @ SxN + SyN @ SyN + SzN @ SzN
    # Pick one highest-weight vector |j, j, alpha_0> for each j, and generate its entire 2j+1 multiplet via S_-!
    SmN = SxN - 1j * SyN
    SpN = SxN + 1j * SyN
    rep_vecs = []
    for r in range(N // 2 + 1):
        j = N / 2.0 - r
        # Highest-weight states satisfy S_z = j and S_+ = 0
        # Find nullspace of (SzN - j*I)^2 + SpN^\dagger SpN
        M_hw = (SzN - j * np.eye(dN)) @ (SzN - j * np.eye(dN)) + SpN.conj().T @ SpN
        vals, vecs = np.linalg.eigh(M_hw)
        assert vals[0] < 1e-10
        v = vecs[:, 0]
        v /= np.linalg.norm(v)
        rep_vecs.append(v)
        for _ in range(int(round(2 * j))):
            v = SmN @ v
            v /= np.linalg.norm(v)
            rep_vecs.append(v)
    assert len(rep_vecs) == ((N + 2) ** 2) // 4
    V_rep = np.column_stack(rep_vecs)
    # Check orthonormality
    assert np.max(np.abs(V_rep.conj().T @ V_rep - np.eye(V_rep.shape[1]))) < 1e-10
    P_rep_N = V_rep @ V_rep.conj().T
    rho_n = np.kron(np.eye(2), P_rep_N) / L
    assert abs(np.trace(rho_n) - 1.0) < 1e-12

    rng = np.random.default_rng(42)
    min_overlap = 1.0
    for trial in range(10):
        c = rng.normal(size=9)
        H = (
            c[0] * (Sx @ Sx) + c[1] * (Sy @ Sy) + c[2] * (Sz @ Sz)
            + c[3] * Sx + c[4] * Sy + c[5] * Sz
            + c[6] * (Z0 @ Sz) + c[7] * (X0 @ Sx) + c[8] * Z0
        )
        H = 0.5 * (H + H.conj().T)
        evals, evecs = np.linalg.eigh(H)
        e0 = evals[0]
        gs_mask = evals <= e0 + 1e-9
        V0 = evecs[:, gs_mask]
        Pi0 = V0 @ V0.conj().T
        ov = float(np.real(np.trace(Pi0 @ rho_n)))
        min_overlap = min(min_overlap, ov)
        assert ov >= 1.0 / L - 1e-12, f"Overlap {ov} < 1/L = {1.0/L}"
    print(f"2. Exact ED on 10 random n={n} collective-spin Hamiltonians: min Tr(Pi_0 rho_n) = {min_overlap:.6f} >= 1/L = {1.0/L:.6f} (L={L}).")
    print("PASS: Polynomial-size coupling-independent state satisfies literal PC-5980 existential overlap bound.")


if __name__ == "__main__":
    main()
