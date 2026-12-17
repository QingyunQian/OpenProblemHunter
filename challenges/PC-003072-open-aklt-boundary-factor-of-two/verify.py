#!/usr/bin/env python3
"""Standalone verification for Physics Commons challenge PC-3072.

Demonstrates:
1. In the orthonormal spin-1 basis {|+>, |0>, |->} fixed by the spin-2 AKLT
   projector (|T_{2,0}> = (|+-> + 2|00> + |-+>)/sqrt(6)), the literal PC-3072
   boundary states |+-> - |00> and |-+> - |00> have nonzero spin-2 weight
   ||P_{S=2}(|+-> - |00>)||^2 = 1/6, whereas the true AKLT edge states
   2|+-> - |00> and 2|-+> - |00> lie exactly in ker(P_{S=2}).
2. On open chains of length L = 3, 4, 5, 6:
   - The true open-chain AKLT ground state |psi_{0,up,up}> lies in the common
     kernel of all bulk scar projectors and the corrected boundary projectors,
     but is EXCLUDED from the literal PC-3072 open-chain common kernel.
   - The corrected open-chain common kernel has dimension floor(L/2) + 1
     (even L) and (L+1)/2 (odd L), matching Eq. (D20) of arXiv:2209.03377, with
     S^z_tot spectrum {1, 3, ..., L} (containing >= 3 distinct charges for L >= 4).
   - The literal PC-3072 open-chain common kernel collapses to dimension <= 2
     supported solely on S^z_tot in {L, L-1} (confirming open_charge_support
     in #438's Lean proof).
3. Because the literal open-chain common kernel has at most two S^z_tot values,
   even the non-local Hermitian operator H_nl = (S^z_tot)^2 in alg(B, S^z_tot)
   satisfies H_nl = (2L - 1) S^z_tot + K with K acting as a single scalar
   -L(L-1) on the entire literal kernel, whereas on the corrected kernel (L >= 4)
   (S^z_tot)^2 is strictly non-affine in S^z_tot.
"""

import numpy as np
import sympy as sp


def exact_two_site_sympy_check():
    """Exact rational verification of spin-2 projection and AKLT MPS edge span."""
    # Basis ordering: 0 = |+>, 1 = |0>, 2 = |->; two-site index 3*i + j
    def ket2(i, j):
        v = sp.zeros(9, 1)
        v[3 * i + j, 0] = 1
        return v

    # Spin-2 orthonormal basis matching spinTwoSpace in PC-3072 Lean spec
    t2_p2 = ket2(0, 0)
    t2_p1 = (ket2(0, 1) + ket2(1, 0)) / sp.sqrt(2)
    t2_0 = (ket2(0, 2) + 2 * ket2(1, 1) + ket2(2, 0)) / sp.sqrt(6)
    t2_m1 = (ket2(1, 2) + ket2(2, 1)) / sp.sqrt(2)
    t2_m2 = ket2(2, 2)
    T2 = [t2_p2, t2_p1, t2_0, t2_m1, t2_m2]

    # Verify orthonormality
    for a in range(5):
        for b in range(5):
            assert sp.simplify((T2[a].H * T2[b])[0, 0]) == (1 if a == b else 0)

    P2 = sp.zeros(9, 9)
    for t in T2:
        P2 += t * t.H
    assert sp.simplify(P2 * P2 - P2) == sp.zeros(9, 9)
    assert P2.trace() == 5

    # Compare literal PC-3072 vectors vs true AKLT edge vectors
    lit_l2 = ket2(0, 2) - ket2(1, 1)          # |+-> - |00>
    lit_r2 = ket2(2, 0) - ket2(1, 1)          # |-+> - |00>
    true_l2 = 2 * ket2(0, 2) - ket2(1, 1)     # 2|+-> - |00>
    true_r2 = 2 * ket2(2, 0) - ket2(1, 1)     # 2|-+> - |00>
    singlet_p = ket2(0, 1) - ket2(1, 0)       # |+0> - |0+>

    norm2_lit_l2 = sp.simplify(((P2 * lit_l2).H * (P2 * lit_l2))[0, 0])
    norm2_lit_r2 = sp.simplify(((P2 * lit_r2).H * (P2 * lit_r2))[0, 0])
    norm2_true_l2 = sp.simplify(((P2 * true_l2).H * (P2 * true_l2))[0, 0])
    norm2_true_r2 = sp.simplify(((P2 * true_r2).H * (P2 * true_r2))[0, 0])
    norm2_singlet_p = sp.simplify(((P2 * singlet_p).H * (P2 * singlet_p))[0, 0])

    assert norm2_lit_l2 == sp.Rational(1, 6), f"Unexpected: {norm2_lit_l2}"
    assert norm2_lit_r2 == sp.Rational(1, 6), f"Unexpected: {norm2_lit_r2}"
    assert norm2_true_l2 == 0
    assert norm2_true_r2 == 0
    assert norm2_singlet_p == 0

    # Derive two-site boundary MPS vectors directly from the standard AKLT matrices
    # A^+ = sqrt(2/3) sigma^+, A^0 = -sqrt(1/3) sigma^z, A^- = -sqrt(2/3) sigma^-
    Ap = sp.sqrt(sp.Rational(2, 3)) * sp.Matrix([[0, 1], [0, 0]])
    A0 = -sp.sqrt(sp.Rational(1, 3)) * sp.Matrix([[1, 0], [0, -1]])
    Am = -sp.sqrt(sp.Rational(2, 3)) * sp.Matrix([[0, 0], [1, 0]])
    As = [Ap, A0, Am]

    # Verify two-site AKLT MPS states for all 4 virtual boundary pairs (alpha, beta)
    # lie strictly in ker(P_{S=2})
    mps2 = {}
    for alpha in range(2):
        for beta in range(2):
            v = sp.zeros(9, 1)
            for s1 in range(3):
                for s2 in range(3):
                    v[3 * s1 + s2, 0] = (As[s1] * As[s2])[alpha, beta]
            assert sp.simplify(P2 * v) == sp.zeros(9, 1)
            mps2[(alpha, beta)] = v

    # Left virtual spin fixed to |up> (alpha = 0): beta = 0 gives (1/3)|00> - (2/3)|+->
    # and beta = 1 gives +sqrt(2)/3 (|+0> - |0+>)
    assert sp.simplify(mps2[(0, 0)] + sp.Rational(1, 3) * true_l2) == sp.zeros(9, 1)
    assert sp.simplify(mps2[(0, 1)] - sp.sqrt(2) / 3 * singlet_p) == sp.zeros(9, 1)

    # Right virtual spin fixed to |down> (beta = 1):
    # alpha = 1 gives (1/3)|00> - (2/3)|-+>, alpha = 0 gives +sqrt(2)/3(|+0> - |0+>).
    assert sp.simplify(mps2[(1, 1)] + sp.Rational(1, 3) * true_r2) == sp.zeros(9, 1)
    assert sp.simplify(mps2[(0, 1)] - sp.sqrt(2) / 3 * singlet_p) == sp.zeros(9, 1)

    print("[PASS] Exact SymPy two-site check:")
    print(f"       ||P_{{S=2}}(|+-> - |00>)||^2 = {norm2_lit_l2} (nonzero!)")
    print(f"       ||P_{{S=2}}(|-+> - |00>)||^2 = {norm2_lit_r2} (nonzero!)")
    print(f"       ||P_{{S=2}}(2|+-> - |00>)||^2 = {norm2_true_l2}")
    print(f"       ||P_{{S=2}}(2|-+> - |00>)||^2 = {norm2_true_r2}")
    print("       AKLT MPS left/right boundary states exactly span {|+0>-|0+>, 2|+->-|00>} and {|+0>-|0+>, 2|-+>-|00>}.")


def projector_from_vectors(vecs, dim):
    """Orthogonal projector onto span(vecs) in C^dim."""
    M = np.column_stack(vecs)
    U, s, _ = np.linalg.svd(M, full_matrices=False)
    r = int(np.sum(s > 1e-12))
    Q = U[:, :r]
    return Q @ Q.conj().T


def embed_op(op_local, start, k, L):
    """Embed k-site operator on sites [start, ..., start+k-1] of an L-site spin-1 chain."""
    left = np.eye(3 ** start, dtype=np.complex128)
    right = np.eye(3 ** (L - start - k), dtype=np.complex128)
    return np.kron(np.kron(left, op_local), right)


def build_three_site_scar_projector():
    """Bulk 3-site scar projector Pi = I - P_{scar,3} matching PC-3072."""
    def k2(i, j):
        v = np.zeros(9, dtype=np.complex128)
        v[3 * i + j] = 1.0
        return v

    t2 = [
        k2(0, 0),
        (k2(0, 1) + k2(1, 0)) / np.sqrt(2),
        (k2(0, 2) + 2 * k2(1, 1) + k2(2, 0)) / np.sqrt(6),
        (k2(1, 2) + k2(2, 1)) / np.sqrt(2),
        k2(2, 2),
    ]
    P2 = projector_from_vectors(t2, 9)
    H3_aklt = np.kron(P2, np.eye(3)) + np.kron(np.eye(3), P2)
    evals, evecs = np.linalg.eigh(H3_aklt)
    gs3 = [evecs[:, i] for i in range(27) if evals[i] < 1e-12]
    assert len(gs3) == 4, f"Expected 4 open 3-site AKLT ground states, got {len(gs3)}"

    # (S^+)^2 maps |-> (index 2) to 2|+> (index 0)
    Sp2 = np.zeros((3, 3), dtype=np.complex128)
    Sp2[0, 2] = 2.0
    Q3 = (
        embed_op(Sp2, 0, 1, 3)
        - embed_op(Sp2, 1, 1, 3)
        + embed_op(Sp2, 2, 1, 3)
    )
    scar_vecs = []
    for v in gs3:
        cur = v.copy()
        for _ in range(4):
            if np.linalg.norm(cur) > 1e-12:
                scar_vecs.append(cur)
            cur = Q3 @ cur
    P_scar3 = projector_from_vectors(scar_vecs, 27)
    rank3 = int(np.round(np.trace(P_scar3).real))
    assert rank3 == 8, f"Expected 3-site scar subspace dim 8, got {rank3}"
    return np.eye(27, dtype=np.complex128) - P_scar3


def aklt_open_ground_state(L):
    """Exact open-chain AKLT ground state |psi_{0,up,down}> (S^z_tot = +1)."""
    Ap = np.sqrt(2.0 / 3.0) * np.array([[0, 1], [0, 0]], dtype=np.complex128)
    A0 = -np.sqrt(1.0 / 3.0) * np.array([[1, 0], [0, -1]], dtype=np.complex128)
    Am = -np.sqrt(2.0 / 3.0) * np.array([[0, 0], [1, 0]], dtype=np.complex128)
    As = [Ap, A0, Am]

    psi = np.zeros(3 ** L, dtype=np.complex128)
    for idx in range(3 ** L):
        tmp = idx
        digits = [0] * L
        for pos in range(L - 1, -1, -1):
            digits[pos] = tmp % 3
            tmp //= 3
        M = np.eye(2, dtype=np.complex128)
        for d in digits:
            M = M @ As[d]
        # Left virtual spin |up> (row 0), right virtual spin |down> (col 1) -> S^z_tot = +1
        psi[idx] = M[0, 1]
    norm = np.linalg.norm(psi)
    assert norm > 1e-12
    return psi / norm


def build_Sz_tot(L):
    sz1 = np.diag([1.0, 0.0, -1.0]).astype(np.complex128)
    Sz = np.zeros((3 ** L, 3 ** L), dtype=np.complex128)
    for j in range(L):
        Sz += embed_op(sz1, j, 1, L)
    return Sz


def finite_chain_checks():
    Pi3 = build_three_site_scar_projector()

    def k2(i, j):
        v = np.zeros(9, dtype=np.complex128)
        v[3 * i + j] = 1.0
        return v

    # Literal PC-3072 boundary projectors (missing factor of 2)
    Pl_lit = np.eye(9) - projector_from_vectors([k2(0, 1) - k2(1, 0), k2(0, 2) - k2(1, 1), k2(0, 0)], 9)
    Pr_lit = np.eye(9) - projector_from_vectors([k2(0, 1) - k2(1, 0), k2(2, 0) - k2(1, 1), k2(0, 0)], 9)

    # Corrected AKLT boundary projectors (with factor of 2)
    Pl_cor = np.eye(9) - projector_from_vectors([k2(0, 1) - k2(1, 0), 2 * k2(0, 2) - k2(1, 1), k2(0, 0)], 9)
    Pr_cor = np.eye(9) - projector_from_vectors([k2(0, 1) - k2(1, 0), 2 * k2(2, 0) - k2(1, 1), k2(0, 0)], 9)

    expected_cor_dims = {3: 2, 4: 3, 5: 3, 6: 4}
    expected_lit_dims = {3: 1, 4: 2, 5: 1, 6: 2}

    print("\n[CHECK] Open-chain common kernel comparison (L = 3, 4, 5, 6):")
    for L in [3, 4, 5, 6]:
        dim = 3 ** L
        H_bulk = np.zeros((dim, dim), dtype=np.complex128)
        for j in range(L - 2):
            H_bulk += embed_op(Pi3, j, 3, L)

        H_lit = H_bulk + embed_op(Pl_lit, 0, 2, L) + embed_op(Pr_lit, L - 2, 2, L)
        H_cor = H_bulk + embed_op(Pl_cor, 0, 2, L) + embed_op(Pr_cor, L - 2, 2, L)

        # True open-chain AKLT ground state (S^z = +1)
        psi_aklt = aklt_open_ground_state(L)
        Sz = build_Sz_tot(L)
        sz_aklt = float(np.real(np.vdot(psi_aklt, Sz @ psi_aklt)))
        assert abs(sz_aklt - 1.0) < 1e-12

        viol_cor = np.linalg.norm(H_cor @ psi_aklt)
        viol_lit = np.linalg.norm(H_lit @ psi_aklt)
        assert viol_cor < 1e-13, f"AKLT ground state should lie in corrected kernel, got {viol_cor}"
        assert viol_lit > 0.1, f"AKLT ground state should violate literal kernel, got {viol_lit}"

        # Extract kernels and their S^z_tot eigenvalues
        evals_lit, evecs_lit = np.linalg.eigh(H_lit)
        ker_lit = evecs_lit[:, evals_lit < 1e-10]
        sz_lit = sorted(np.round(np.linalg.eigvalsh(ker_lit.conj().T @ Sz @ ker_lit), 6).tolist())

        evals_cor, evecs_cor = np.linalg.eigh(H_cor)
        ker_cor = evecs_cor[:, evals_cor < 1e-10]
        sz_cor = sorted(np.round(np.linalg.eigvalsh(ker_cor.conj().T @ Sz @ ker_cor), 6).tolist())

        assert ker_lit.shape[1] == expected_lit_dims[L]
        assert ker_cor.shape[1] == expected_cor_dims[L]
        # Verify open_charge_support: literal kernel only has charges in {L, L-1}
        assert all(int(round(z)) in (L, L - 1) for z in sz_lit)
        # Verify corrected kernel matches Eq. (D20): odd S^z in {1, 3, ..., L} plus L (for even L)
        expected_sz_cor = sorted(set(list(range(1, L + 1, 2)) + ([L] if L % 2 == 0 else [])))
        assert [int(round(z)) for z in sz_cor] == expected_sz_cor

        # Non-local (S^z_tot)^2 test on L >= 4
        Sz2 = Sz @ Sz
        K_lit = Sz2 - (2 * L - 1) * Sz + L * (L - 1) * np.eye(dim)
        res_lit = np.linalg.norm(ker_lit.conj().T @ K_lit @ ker_lit)
        assert res_lit < 1e-12, f"Non-local (S^z)^2 should be affine on literal kernel, res={res_lit}"

        if L >= 4:
            # Least-squares best affine fit a + c*z to z^2 on corrected kernel charges
            zs = np.array(sz_cor)
            A_mat = np.column_stack([np.ones_like(zs), zs])
            coeffs, *_ = np.linalg.lstsq(A_mat, zs ** 2, rcond=None)
            affine_err_cor = float(np.linalg.norm(zs ** 2 - A_mat @ coeffs))
            assert affine_err_cor > 0.5, f"Expected strictly non-affine residual on corrected kernel, got {affine_err_cor}"
        else:
            affine_err_cor = 0.0

        print(
            f"  L={L}: literal dim={ker_lit.shape[1]} (S^z={[int(round(z)) for z in sz_lit]}), "
            f"corrected dim={ker_cor.shape[1]} (S^z={[int(round(z)) for z in sz_cor]}), "
            f"||H_lit |AKLT>||={viol_lit:.6f}, ||H_cor |AKLT>||={viol_cor:.2e}, "
            f"non-local (S^z)^2 literal-affine-res={res_lit:.2e}, corrected-affine-err={affine_err_cor:.4f}"
        )

    print("\nALL PC-3072 ASSERTIONS PASSED.")


if __name__ == "__main__":
    exact_two_site_sympy_check()
    finite_chain_checks()
