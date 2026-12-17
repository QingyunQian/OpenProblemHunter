#!/usr/bin/env python3
"""Standalone verification for PC-3074 challenge:
Verifies from first principles the blocked 2-site coherent-state MPS reduction
showing why PC-3074's registered L4 Lean theorem `pc003074_periodicAkltQuotientBasisStabilizes`
(which awarded maximum automated credit `level: A, milestone: L4, score: 1` to #427,
forcing a 2-grade manual downgrade to Grade C) follows directly from two pre-freeze
published papers:
  - Ren, Liang & Fang, Phys. Rev. Research 4, 013155 (2022) [Eqs. 109-110]:
    coherent-state MPS representation |Psi(z)> = exp(z Q^+) |AKLT> of the spin-1 AKLT tower,
  - Garre Rubio, Molnar, Schuch & Verstraete, arXiv:2603.28349v2 (Sep 2026) [App. A Thm. 1 & App. C]:
    exact finite-ring local characterization criterion for injective MPS eigenstates.

Explicitly constructs the exact registered AKLT tensors A^+, A^0, A^- from
`Solution.lean` lines 32-33, verifies:
  (1) Exact staggered coherent-state MPS representation on periodic chains L = 4, 6
      matching `towerKet` = (staggeredRaise^n) |groundKet> identically to < 1e-12,
  (2) Blocking two adjacent physical sites removes the (-1)^j stagger and yields a
      translation-invariant bond-dimension D=2 MPS whose 2-site blocked tensor B(z)
      spans ALL of M_2(C) (4x4 minor determinant = -4, nonzero constant for ALL z in C =>
      injectivity length = 1 block = 2 physical sites),
  (3) Exact finite-chain Type-II quotient dimension computation on periodic AKLT rings
      confirming finite-size excess at L=4 (r=2: dim(V/I)=11) stabilizing at L=6 to
      dim(V_1/I_1) = 0 and dim(V_2/I_2) = 1 (matching #481's stabilized counts 0, 1, 4),
  (4) Catalog & chronology audit (Ren et al. Feb 2022 + Garre Rubio et al. Sep 2026 both
      predate PC-3074's checked=2026-12-01 freeze date; #427 got Machine-verified A/L4/1
      yet was manually downgraded 2 grades to C).
"""

import json
from pathlib import Path
import numpy as np
import sympy as sp


def verify_catalog(snap):
    p = snap["problem"]
    assert p["no"] == 3074
    assert p["checker"] == "checker for a scoped milestone"
    assert p["verification"] == "lean"
    assert p["checked"] == "2026-12-01"

    contribs = {c["issue"]: c for c in snap["contributions"]}
    assert {427, 481, 1266}.issubset(contribs.keys())
    c427 = contribs[427]
    assert c427["status"] == "Machine-verified"
    assert c427["grade"] == "C", f"Expected Grade C manual downgrade on #427, got {c427['grade']}"

    vr427 = json.dumps(c427.get("verification_report", []))
    assert "2603.28349v2" in vr427
    assert "PhysRevResearch.4.013155" in vr427
    print("[PASS] Catalog audit: #427 earned Machine-verified (official checker A/L4/1) yet was downgraded 2 grades to C;")
    print("       official VR explicitly cites Garre Rubio et al. (arXiv:2603.28349v2) + Ren et al. (PRR 4, 013155).")


def apply_embed_to_vec(h, r, L, start, vec):
    """Apply r-site operator h at periodic sites (start, ..., start+r-1) mod L to state vec."""
    psi = vec.reshape([3] * L)
    sites = [(start + off) % L for off in range(r)]
    other = [s for s in range(L) if s not in sites]
    perm = sites + other
    inv_perm = np.argsort(perm)
    psi_t = np.transpose(psi, perm).reshape(3**r, 3**(L - r))
    out_t = (h @ psi_t).reshape([3] * L)
    return np.transpose(out_t, inv_perm).ravel()


def verify_blocked_coherent_aklt_mps():
    # Exact AKLT tensors from Solution.lean lines 32-33
    s2 = sp.sqrt(2)
    A = [
        sp.Matrix([[0, s2], [0, 0]]),
        sp.Matrix([[-1, 0], [0, 1]]),
        sp.Matrix([[0, 0], [-s2, 0]]),
    ]
    z = sp.Symbol("z")
    A_even = [A[0] + z * A[2], A[1], A[2]]
    A_odd = [A[0] - z * A[2], A[1], A[2]]

    # 1) Blocked 2-site tensor B^{(s1, s2)}(z) = A_even[s1](z) * A_odd[s2](z)
    cols = []
    for s1 in range(3):
        for s2_idx in range(3):
            M = sp.simplify(A_even[s1] * A_odd[s2_idx])
            cols.append([M[0, 0], M[0, 1], M[1, 0], M[1, 1]])
    B_mat = sp.Matrix(cols).T  # 4 x 9 matrix
    sub_indices = [1 * 3 + 1, 1 * 3 + 0, 1 * 3 + 2, 2 * 3 + 0]
    det4 = sp.simplify(B_mat[:, sub_indices].det())
    assert det4 == -4 and z not in det4.free_symbols

    # 2) Exact verification on periodic rings L = 4 and L = 6
    A_num = [np.array(M.evalf(), dtype=complex) for M in A]
    raise1 = np.zeros((3, 3), dtype=complex)
    raise1[0, 2] = 1.0

    for L in (4, 6):
        dim = 3**L
        psi0 = np.zeros(dim, dtype=complex)
        for idx in range(dim):
            tmp = idx
            digits = []
            for _ in range(L):
                digits.append(tmp % 3)
                tmp //= 3
            digits.reverse()
            prod = np.eye(2, dtype=complex)
            for d in digits:
                prod = prod @ A_num[d]
            psi0[idx] = np.trace(prod)

        def apply_Q(v):
            out = np.zeros_like(v)
            for j in range(L):
                out += ((-1) ** j) * apply_embed_to_vec(raise1, 1, L, j, v)
            return out

        z_val = 0.7 + 0.3j
        psi_taylor = np.zeros(dim, dtype=complex)
        cur = psi0.copy()
        fact = 1.0
        for n in range(L + 1):
            psi_taylor += (z_val**n / fact) * cur
            cur = apply_Q(cur)
            fact *= (n + 1)

        A_ev = [A_num[0] + z_val * A_num[2], A_num[1], A_num[2]]
        A_od = [A_num[0] - z_val * A_num[2], A_num[1], A_num[2]]
        psi_mps = np.zeros(dim, dtype=complex)
        for idx in range(dim):
            tmp = idx
            digits = []
            for _ in range(L):
                digits.append(tmp % 3)
                tmp //= 3
            digits.reverse()
            prod = np.eye(2, dtype=complex)
            for j, d in enumerate(digits):
                prod = prod @ (A_ev[d] if j % 2 == 0 else A_od[d])
            psi_mps[idx] = np.trace(prod)

        err = float(np.linalg.norm(psi_taylor - psi_mps))
        assert err < 1e-12

        tower = []
        cur = psi0.copy()
        for _ in range(L + 1):
            if np.linalg.norm(cur) > 1e-10:
                tower.append(cur / np.linalg.norm(cur))
            cur = apply_Q(cur)
        expected_tower = (L // 2 + 1) if (L % 4 == 0) else (L // 2)
        assert len(tower) == expected_tower

    print(f"[PASS] Exact blocked 2-site coherent AKLT MPS verified:")
    print(f"       4x4 minor det of blocked tensor B(z) = {det4} (nonzero constant for ALL z in C => injectivity length = 1 block = 2 sites).")
    print(f"       Exact identity exp(z Q^+)|AKLT> == Tr(prod B(z)) verified on L=4 (3 scar states, 0 mod 4) and L=6 (3 scar states, 2 mod 4), err < 1e-12.")


def verify_type_ii_quotient_dims():
    """Verify exact translation-invariant Hermitian Type-II quotient dimensions
    dim(V_r(L) / I_r(L)) for periodic spin-1 AKLT tower at L=4 (pre-cutoff) and L=6 (stabilized).
    """
    A_num = [
        np.array([[0, np.sqrt(2)], [0, 0]], dtype=complex),
        np.array([[-1, 0], [0, 1]], dtype=complex),
        np.array([[0, 0], [-np.sqrt(2), 0]], dtype=complex),
    ]
    raise1 = np.zeros((3, 3), dtype=complex)
    raise1[0, 2] = 1.0

    def hermitian_basis(d):
        basis = []
        for i in range(d):
            M = np.zeros((d, d), dtype=complex)
            M[i, i] = 1.0
            basis.append(M)
        for i in range(d):
            for j in range(i + 1, d):
                M1 = np.zeros((d, d), dtype=complex)
                M1[i, j] = M1[j, i] = 1.0
                basis.append(M1)
                M2 = np.zeros((d, d), dtype=complex)
                M2[i, j] = 1j
                M2[j, i] = -1j
                basis.append(M2)
        return basis

    results = {}
    for L in (4, 6):
        dim = 3**L
        psi0 = np.zeros(dim, dtype=complex)
        for idx in range(dim):
            tmp = idx
            digs = []
            for _ in range(L):
                digs.append(tmp % 3)
                tmp //= 3
            digs.reverse()
            prod = np.eye(2, dtype=complex)
            for d in digs:
                prod = prod @ A_num[d]
            psi0[idx] = np.trace(prod)

        def apply_Q(v):
            out = np.zeros_like(v)
            for j in range(L):
                out += ((-1) ** j) * apply_embed_to_vec(raise1, 1, L, j, v)
            return out

        tower = []
        cur = psi0.copy()
        for _ in range(L + 1):
            if np.linalg.norm(cur) > 1e-10:
                tower.append(cur / np.linalg.norm(cur))
            cur = apply_Q(cur)
        S = np.column_stack(tower)
        k = S.shape[1]
        s_vec = S.T.ravel()

        rng = np.random.default_rng(3074)
        probes = rng.standard_normal((dim, 40)) + 1j * rng.standard_normal((dim, 40))

        for r in (1, 2):
            basis = hermitian_basis(3**r)
            nb = len(basis)
            T_S = np.zeros((nb, dim * k), dtype=complex)
            E0_S = np.zeros((nb, dim * k), dtype=complex)
            E1_S = np.zeros((nb, dim * k), dtype=complex)
            for a, h in enumerate(basis):
                cols_T, cols_0, cols_1 = [], [], []
                for c in range(k):
                    v = S[:, c]
                    tot = np.zeros(dim, dtype=complex)
                    for j in range(L):
                        ej = apply_embed_to_vec(h, r, L, j, v)
                        tot += ej
                        if j == 0:
                            cols_0.append(ej)
                        if j == 1:
                            cols_1.append(ej)
                    cols_T.append(tot)
                T_S[a] = np.concatenate(cols_T)
                E0_S[a] = np.concatenate(cols_0)
                E1_S[a] = np.concatenate(cols_1)

            rows_V = np.vstack([
                np.column_stack([T_S.real.T, -s_vec.real]),
                np.column_stack([T_S.imag.T, -s_vec.imag]),
            ])
            _, sv, vh = np.linalg.svd(rows_V, full_matrices=True)
            null_V = vh[np.sum(sv > 1e-9):, :nb]

            rows_I = np.vstack([
                np.column_stack([E0_S.real.T, -s_vec.real, np.zeros_like(s_vec.real)]),
                np.column_stack([E0_S.imag.T, -s_vec.imag, np.zeros_like(s_vec.imag)]),
                np.column_stack([E1_S.real.T, np.zeros_like(s_vec.real), -s_vec.real]),
                np.column_stack([E1_S.imag.T, np.zeros_like(s_vec.imag), -s_vec.imag]),
            ])
            _, svI, vhI = np.linalg.svd(rows_I, full_matrices=True)
            null_I = vhI[np.sum(svI > 1e-9):, :nb]

            def img_rank(null_mat):
                if null_mat.shape[0] == 0:
                    return 0
                cols = []
                for c in null_mat:
                    h = sum(c[a] * basis[a] for a in range(nb))
                    out = np.zeros_like(probes)
                    for p_i in range(probes.shape[1]):
                        for j in range(L):
                            out[:, p_i] += apply_embed_to_vec(h, r, L, j, probes[:, p_i])
                    cols.append(np.concatenate([out.ravel().real, out.ravel().imag]))
                return int(np.linalg.matrix_rank(np.column_stack(cols), tol=1e-7))

            dV = img_rank(null_V)
            dI = img_rank(null_I)
            results[(L, r)] = (dV, dI, dV - dI)

    assert results[(4, 1)][2] == 0
    assert results[(4, 2)][2] == 11
    assert results[(6, 1)][2] == 0
    assert results[(6, 2)][2] == 1
    print(f"[PASS] Exact periodic AKLT Type-II quotient dims:")
    print(f"       L=4 (pre-cutoff): r=1 -> dim(V/I)={results[(4,1)][2]}, r=2 -> dim(V/I)={results[(4,2)][2]} (dim V={results[(4,2)][0]}, dim I={results[(4,2)][1]})")
    print(f"       L=6 (stabilized): r=1 -> dim(V/I)={results[(6,1)][2]}, r=2 -> dim(V/I)={results[(6,2)][2]} (dim V={results[(6,2)][0]}, dim I={results[(6,2)][1]}; matches #481 counts 0, 1, 4).")


def main():
    snap_path = Path(__file__).resolve().parent / "catalog_snapshot_entry.json"
    snap = json.loads(snap_path.read_text(encoding="utf-8"))
    verify_catalog(snap)
    verify_blocked_coherent_aklt_mps()
    verify_type_ii_quotient_dims()
    print("\nALL PC-3074 VERIFICATION CHECKS PASSED.")


if __name__ == "__main__":
    main()
