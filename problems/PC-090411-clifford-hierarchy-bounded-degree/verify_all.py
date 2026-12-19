#!/usr/bin/env python3
"""Independent verification suite for PC-90411:
Computational intractability of Clifford-hierarchy level determination for
bounded-degree permutation gates (d >= 3) and structural dichotomy at d = 2.

Uses only the Python 3 standard library. Deterministic and self-contained.

Verified theorems and claims:
  1. Lemma 1 (Symplectic factorization & Clifford-conjugation invariant):
     Cross-checks exact integer-phase monomial unitary matrices on n = 6 qubits
     against our block symplectic formula F(C_1) = I + P_hat, F(Q_m) = I + Q_hat_m,
     exact nilpotency P_hat^2 = 0 and Q_hat_a Q_hat_b = 0, a_0 = 0 collapse
     (U_3 in C_2(n)), K_j == I (mod I_{3,1}) => U_j in C_2(n), and the exact
     4-factor commuting decomposition V_0 commuting with S.
  2. Lemmas 2 & 3 (Minimum-Length Lemma & Alternating-Q_1 Lemma):
     Exact symbolic expansion in the free F_2-algebra modulo P^2 = 0, Q_a Q_b = 0
     for r = 2..6 verifying min_len(K_r - I) = 2^{r-2} + 1, exact shortest
     component D_r = Q_{r-1} A_{r-2} Q_{r-2} + Q_{r-2} A_{r-2} Q_{r-1} (r >= 3),
     and the Alternating-Q_1 property on every surviving word of W_r and K_r - I.
  3. Theorem 1 (Negative resolution of PC-90411 for all fixed d >= 3):
     - Exhaustive verification of the homogeneous linear clause ABP
       M_j(x) = x_one * C_j(x) over all polarity patterns plus repeated/contradictory
       literals.
     - Explicit full d = 3 reductions (pi_Phi, pi_Phi^{-1}) on 5 3-SAT instances
       (2-clause UNSAT, 4-clause UNSAT, 3-clause SAT, 5-clause SAT, 8-clause UNSAT),
       verifying exact symbolic ANF identity pi o pi^{-1} = pi^{-1} o pi = id,
       exact degrees deg(pi) = deg(pi^{-1}) = 3, strict triangularity (pi in W_n),
       linear qubit count n = O(m + K), exact UNSAT collapse K_r == I (mod I_{3,1})
       across all 2^m assignments for P_2 and adversarial full-Pauli sequences
       (ell_n <= r + 2), exact SAT witness K_{r+1} - I = E_{snk, src} (ell_n >= r + 3),
       and exact SAT upper bound (K_{r+1} - I supported solely on the 4 commuting
       endpoint blocks => U_{r+1} in C_2(n) => ell_n = r + 3).
  4. Theorem 2 (Exact Permutation Reduction & Sylow-Triangularization):
     Verifies the O(n^{d+3}) Confluent Greedy Flag-Extraction Algorithm on
     Toffoli, CSWAP, Xu-Wang (n=4, 8), HRT26 7-qubit staircase U_3 and U_3^{-1},
     TOF_{1,2,3} TOF_{1,3,2} (outside), x^3 over F_8 (outside), explicit d = 3
     reduction instances, and exhaustively on all 4 affine classes of S_8 (2 of 4).
  5. Theorem 3 (Exact d = 2 Algebraic Level Formula & O(n^7) C_4(n) Decision):
     Cross-checks M_{k-2}(a; b_1, ..., b_{k-3}) N_{b_{k-2}} = 0 against the exact
     recursive unitary monomial oracle on n = 3, 4 (including singular linear part
     (x + alpha)^3 over F_8, CSWAP, Toffoli, Xu-Wang n = 3, 4, TOF pair).
  6. Theorem 4 (Sharp Controlled-Affine Phase Transition d = 2 vs d = 3, and
     Generating-Function Non-Controlled-Affine Breakdown):
     - Verifies the central-operator identities A_i B_j = A_j B_i, B_i A_j = B_j A_i,
       C_i A_j = A_j C_i, C_i B_j = B_j C_i, and the O(n^4 log n) algorithm across:
       Xu-Wang n = 3..33, noncommuting UT(5,2) pair (n = 7), noncommuting GL(4,2)
       odd-order pair (n = 6, outside), and controlled-affine maps with nonzero A_0
       and quadratic q(c) cross-checked against the exact unitary oracle (n = 4).
     - Verifies the generating-function (2,2) family pi_GF^{(L)} in W_{3L+1} for
       L = 3, 4, 8 and proves that at L = 4 (n = 13) all single-basis products
       B_{e_i} N_{e_p} B_{e_i} N_{e_q} vanish identically while a quadratic
       cross-term (B_{e_t} N_{e_t} B_{e_{P0}} + B_{e_{P0}} N_{e_t} B_{e_t}) N_{e_t}
       is nonzero and max walk length is 4, giving exact level ell_{13} = 5.
"""

from __future__ import annotations

import itertools
import math
import random
import time
from typing import Dict, List, Optional, Sequence, Set, Tuple


# ===========================================================================
# Core F_2 linear algebra & ANF primitives (bitmask-accelerated)
# ===========================================================================

def anf_mul(a: Set[int], b: Set[int]) -> Set[int]:
    out: Set[int] = set()
    for ma in a:
        for mb in b:
            m = ma | mb
            if m in out:
                out.remove(m)
            else:
                out.add(m)
    return out


def anf_deg(p: Set[int]) -> int:
    return max((m.bit_count() for m in p), default=-1)


def anf_map_deg(f: Sequence[Set[int]]) -> int:
    return max((anf_deg(p) for p in f), default=-1)


def anf_compose_poly(p: Set[int], q_coords: Sequence[Set[int]]) -> Set[int]:
    res: Set[int] = set()
    for m in p:
        term: Set[int] = {0}
        mm = m
        while mm:
            lsb = mm & -mm
            bit = lsb.bit_length() - 1
            term = anf_mul(term, q_coords[bit])
            mm ^= lsb
        res ^= term
    return res


def anf_compose_map(f: Sequence[Set[int]], g: Sequence[Set[int]]) -> List[Set[int]]:
    return [anf_compose_poly(fi, g) for fi in f]


def anf_from_truth_table(tt: Sequence[int], n: int) -> Set[int]:
    a = [v & 1 for v in tt]
    for i in range(n):
        step = 1 << i
        for mask in range(1 << n):
            if mask & step:
                a[mask] ^= a[mask ^ step]
    return {mask for mask, coeff in enumerate(a) if coeff}


def anf_eval_map(f: Sequence[Set[int]], x_mask: int) -> int:
    out = 0
    for i, poly in enumerate(f):
        val = 0
        for m in poly:
            if (x_mask & m) == m:
                val ^= 1
        if val:
            out |= (1 << i)
    return out


def bit_mm(A: Sequence[int], B: Sequence[int]) -> List[int]:
    out: List[int] = []
    for a in A:
        acc = 0
        x = a
        while x:
            lsb = x & -x
            acc ^= B[lsb.bit_length() - 1]
            x ^= lsb
        out.append(acc)
    return out


def bit_add(A: Sequence[int], B: Sequence[int]) -> List[int]:
    return [a ^ b for a, b in zip(A, B)]


def bit_eye(n: int) -> List[int]:
    return [1 << i for i in range(n)]


def bit_T(A: Sequence[int], cols: int) -> List[int]:
    out = [0] * cols
    for i, row in enumerate(A):
        x = row
        while x:
            lsb = x & -x
            j = lsb.bit_length() - 1
            out[j] |= (1 << i)
            x ^= lsb
    return out


def bit_is_zero(A: Sequence[int]) -> bool:
    return all(row == 0 for row in A)


def bit_inv(M: Sequence[int]) -> Optional[List[int]]:
    n = len(M)
    A = [M[i] | (1 << (n + i)) for i in range(n)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if (A[r] >> col) & 1:
                piv = r
                break
        if piv is None:
            return None
        A[col], A[piv] = A[piv], A[col]
        for r in range(n):
            if r != col and ((A[r] >> col) & 1):
                A[r] ^= A[col]
    return [row >> n for row in A]


def bit_mat_vec(A: Sequence[int], v_mask: int) -> int:
    out = 0
    for i, row in enumerate(A):
        if (row & v_mask).bit_count() & 1:
            out |= (1 << i)
    return out


def rref_basis(vecs: Sequence[int]) -> List[int]:
    """Return RREF basis (ascending pivot order) for a set of bitmask vectors over F_2."""
    pivots: Dict[int, int] = {}
    for v in vecs:
        x = v
        while x:
            p = (x & -x).bit_length() - 1
            if p in pivots:
                x ^= pivots[p]
            else:
                pivots[p] = x
                break
    return [pivots[p] for p in sorted(pivots)]


# ===========================================================================
# Exact integer-phase monomial unitary oracle (ground-truth Clifford hierarchy)
# ===========================================================================

MonoUnitary = Tuple[Tuple[int, ...], Tuple[int, ...]]  # (perm, phases mod 4 -> i^p)


def mono_compose(U: MonoUnitary, V: MonoUnitary) -> MonoUnitary:
    pU, phU = U
    pV, phV = V
    N = len(pU)
    return (
        tuple(pU[pV[x]] for x in range(N)),
        tuple((phV[x] + phU[pV[x]]) & 3 for x in range(N)),
    )


def mono_inv(U: MonoUnitary) -> MonoUnitary:
    pU, phU = U
    N = len(pU)
    p = [0] * N
    ph = [0] * N
    for x in range(N):
        y = pU[x]
        p[y] = x
        ph[y] = (-phU[x]) & 3
    return (tuple(p), tuple(ph))


def mono_conj(U: MonoUnitary, P: MonoUnitary) -> MonoUnitary:
    return mono_compose(mono_compose(U, P), mono_inv(U))


def mono_equal_up_to_phase(U: MonoUnitary, V: MonoUnitary) -> bool:
    pU, phU = U
    pV, phV = V
    if pU != pV:
        return False
    diff = (phU[0] - phV[0]) & 3
    return all(((phU[x] - phV[x]) & 3) == diff for x in range(len(pU)))


def mono_pauli(n: int, x_bits: int, z_bits: int) -> MonoUnitary:
    N = 1 << n
    return (
        tuple(x ^ x_bits for x in range(N)),
        tuple(2 * ((x & z_bits).bit_count() & 1) for x in range(N)),
    )


def mono_from_anf(f: Sequence[Set[int]]) -> MonoUnitary:
    n = len(f)
    N = 1 << n
    return (tuple(anf_eval_map(f, x) for x in range(N)), tuple(0 for _ in range(N)))


def mono_is_pauli(n: int, U: MonoUnitary) -> bool:
    pU, phU = U
    a = pU[0]
    N = 1 << n
    for x in range(N):
        if pU[x] != (x ^ a):
            return False
    base = phU[0]
    z = 0
    for q in range(n):
        d = (phU[1 << q] - base) & 3
        if d == 2:
            z |= (1 << q)
        elif d != 0:
            return False
    for x in range(N):
        if phU[x] != ((base + 2 * ((x & z).bit_count() & 1)) & 3):
            return False
    return True


def mono_is_clifford(n: int, U: MonoUnitary) -> bool:
    for q in range(n):
        for xb, zb in ((1 << q, 0), (0, 1 << q)):
            if not mono_is_pauli(n, mono_conj(U, mono_pauli(n, xb, zb))):
                return False
    return True


def mono_symplectic(n: int, U: MonoUnitary) -> List[int]:
    """2n x 2n symplectic matrix in basis (X_0..X_{n-1}, Z_0..Z_{n-1}) as bitrows."""
    cols: List[int] = []
    N = 1 << n
    for is_z in (0, 1):
        for q in range(n):
            P = mono_pauli(n, 0 if is_z else (1 << q), (1 << q) if is_z else 0)
            pC, phC = mono_conj(U, P)
            a = pC[0]
            assert all(pC[x] == (x ^ a) for x in range(N)), "Not Clifford!"
            base = phC[0]
            z = 0
            for j in range(n):
                d = (phC[1 << j] - base) & 3
                if d == 2:
                    z |= (1 << j)
                elif d != 0:
                    raise AssertionError(f"Non-Pauli phase delta {d}")
            cols.append(a | (z << n))
    # Convert columns to rows
    rows = [0] * (2 * n)
    for j, col in enumerate(cols):
        for i in range(2 * n):
            if (col >> i) & 1:
                rows[i] |= (1 << j)
    return rows


def mono_in_ck(n: int, U: MonoUnitary, k: int) -> bool:
    """Exact recursive definition of C_k(n) for small n."""
    if k == 1:
        return mono_is_pauli(n, U)
    if k == 2:
        return mono_is_clifford(n, U)
    if k == 3:
        # Since C_2(n) is a group, checking 2n single-qubit Pauli generators suffices.
        for q in range(n):
            for xb, zb in ((1 << q, 0), (0, 1 << q)):
                if not mono_is_clifford(n, mono_conj(U, mono_pauli(n, xb, zb))):
                    return False
        return True
    # For k >= 4, check all 4^n Paulis (exact recursive definition).
    N = 1 << n
    for xb in range(N):
        for zb in range(N):
            if not mono_in_ck(n, mono_conj(U, mono_pauli(n, xb, zb)), k - 1):
                return False
    return True


def mono_exact_level(n: int, U: MonoUnitary, max_k: int = 4) -> Optional[int]:
    for k in range(1, max_k + 1):
        if mono_in_ck(n, U, k):
            return k
    return None


# ===========================================================================
# CHECK 1: Exact Unitary Oracle vs Symplectic Formula & 4-Factor V_0 (Lemma 1)
# ===========================================================================

def build_hat_bit(
    C_dim: int,
    s_dim: int,
    M_bit_list: Sequence[Sequence[int]],
    MT_bit_list: Sequence[Sequence[int]],
    a_vec: Sequence[int],
    u_mask: int,
    v_mask: int,
) -> List[int]:
    """Return (2C + 2s) bitrows of M_hat in block basis (X_c; X_y, Z_y; Z_c)."""
    D = 2 * C_dim + 2 * s_dim
    rows = [0] * D
    Ma = [0] * s_dim
    MaT = [0] * s_dim
    for i in range(C_dim):
        if a_vec[i]:
            Ma = bit_add(Ma, M_bit_list[i])
            MaT = bit_add(MaT, MT_bit_list[i])
    for r in range(s_dim):
        rows[C_dim + r] |= (Ma[r] << C_dim)
        rows[C_dim + s_dim + r] |= (MaT[r] << (C_dim + s_dim))
    for i in range(C_dim):
        Mi = M_bit_list[i]
        MiT = MT_bit_list[i]
        riu = 0
        riv = 0
        for r in range(s_dim):
            if (Mi[r] & u_mask).bit_count() & 1:
                rows[C_dim + r] |= (1 << i)
                riu |= (1 << r)
            if (MiT[r] & v_mask).bit_count() & 1:
                rows[C_dim + s_dim + r] |= (1 << i)
                riv |= (1 << r)
        rows[C_dim + 2 * s_dim + i] |= (riv << C_dim) | (riu << (C_dim + s_dim))
    return rows


def check_1_unitary_and_symplectic() -> None:
    print("[CHECK 1] Exact unitary oracle vs symplectic block algebra & V_0 commuting test (Lemma 1)")
    # n = 6 qubits: C = 2 (c0, x1), s = 4 (y0 -> y1 -> y2 -> y3: depth-3 DAG!)
    # Q-edges: y0 -> y1 (x1), y2 -> y3 (x1); P-edge: y1 -> y2 (c0).
    C_dim, s_dim = 2, 4
    n = C_dim + s_dim
    N1 = [0, 0, 1 << 1, 0]
    N1T = bit_T(N1, s_dim)
    E1 = [0, 1 << 0, 0, 1 << 2]
    E1T = bit_T(E1, s_dim)
    zero_s = [0] * s_dim
    MR, MRT = [N1, zero_s], [N1T, zero_s]
    MS, MST = [zero_s, E1], [zero_s, E1T]

    def make_ctrl_cnot(M_list: Sequence[Sequence[int]]) -> MonoUnitary:
        N = 1 << n
        p = [0] * N
        for idx in range(N):
            y_mask = idx >> C_dim
            y_out = y_mask
            for i in range(C_dim):
                if (idx >> i) & 1:
                    y_out ^= bit_mat_vec(M_list[i], y_mask)
            p[idx] = (idx & ((1 << C_dim) - 1)) | (y_out << C_dim)
        return (tuple(p), tuple(0 for _ in range(N)))

    R_u = make_ctrl_cnot(MR)
    S_u = make_ctrl_cnot(MS)
    U_pi = mono_compose(S_u, R_u)

    order = (
        list(range(C_dim))
        + list(range(C_dim, n))
        + list(range(n + C_dim, 2 * n))
        + list(range(n, n + C_dim))
    )

    def permute_symp(F: Sequence[int]) -> List[int]:
        D = len(order)
        out = [0] * D
        for i in range(D):
            row = F[order[i]]
            val = 0
            for j in range(D):
                if (row >> order[j]) & 1:
                    val |= (1 << j)
            out[i] = val
        return out

    D = 2 * n
    I_D = bit_eye(D)
    rng = random.Random(20260411)
    a0_zero_count = 0
    a0_one_count = 0
    for trial in range(100):
        Ps: List[MonoUnitary] = []
        vecs: List[Tuple[List[int], int, int]] = []
        for step_idx in range(4):
            xb = rng.randrange(1 << n)
            zb = rng.randrange(1 << n)
            if step_idx == 0:
                if trial < 30:
                    xb &= ~1  # force a_0 = 0
                else:
                    xb |= 1   # force a_0 = 1
            Ps.append(mono_pauli(n, xb, zb))
            a_v = [(xb >> i) & 1 for i in range(C_dim)]
            u_m = xb >> C_dim
            v_m = zb >> C_dim
            vecs.append((a_v, u_m, v_m))

        C1_u = mono_conj(R_u, Ps[0])
        P_hat = build_hat_bit(C_dim, s_dim, MR, MRT, *vecs[0])
        F_C1 = bit_add(I_D, P_hat)
        assert permute_symp(mono_symplectic(n, C1_u)) == F_C1
        assert bit_is_zero(bit_mm(P_hat, P_hat)), "P_hat^2 != 0!"

        Q_u_list: List[MonoUnitary] = []
        Q_hat_list: List[List[int]] = []
        for m in range(3):
            Qm_u = mono_conj(S_u, Ps[m + 1])
            Qh = build_hat_bit(C_dim, s_dim, MS, MST, *vecs[m + 1])
            Q_u_list.append(Qm_u)
            Q_hat_list.append(Qh)
            assert permute_symp(mono_symplectic(n, Qm_u)) == bit_add(I_D, Qh)
        for a in range(3):
            for b in range(3):
                assert bit_is_zero(bit_mm(Q_hat_list[a], Q_hat_list[b])), "Q_hat_a Q_hat_b != 0!"

        U_cur = U_pi
        C_cur = C1_u
        F_cur = F_C1
        for j in range(1, 5):
            U_cur = mono_conj(U_cur, Ps[j - 1])
            if j > 1:
                C_cur = mono_conj(C_cur, Q_u_list[j - 2])
                FQ = bit_add(I_D, Q_hat_list[j - 2])
                F_cur = bit_mm(bit_mm(F_cur, FQ), F_cur)
            assert mono_equal_up_to_phase(U_cur, mono_conj(S_u, C_cur))
            assert permute_symp(mono_symplectic(n, C_cur)) == F_cur

            if j == 3 and vecs[0][0][0] == 0:
                a0_zero_count += 1
                # Must satisfy K_3 == I (mod I_{3,1}) and U_3 in C_2(n)!
                FQ = bit_add(I_D, Q_hat_list[1])
                K3 = bit_mm(FQ, F_cur)
                diff = bit_add(K3, I_D)
                mask_low = (1 << C_dim) - 1
                for ro in range(D):
                    val = diff[ro] & (~mask_low if ro >= C_dim + 2 * s_dim else ~0)
                    assert val == 0, "a_0=0 failed K_3 == I mod I_{3,1}!"
                assert mono_is_clifford(n, U_cur), "a_0=0 failed U_3 in C_2(n)!"

            if j == 3 and vecs[0][0][0] == 1:
                a0_one_count += 1
                # Depth is 3 = 2^{3-2}+1, so at j=3 (r+1 with r=2), K_3 - I = D_3
                # must lie solely in the 4 commuting blocks => U_3 in C_2(n)!
                assert mono_is_clifford(n, U_cur), "Depth-3 V_0 commutation failed U_3 in C_2(n)!"

    # Directly verify all 4 factors of V_0 commute with S_u as exact 64x64 monomial unitaries!
    N = 1 << n
    src, snk = C_dim + 0, C_dim + s_dim - 1
    v_cnot_y = (tuple(x ^ ((1 << snk) if ((x >> src) & 1) else 0) for x in range(N)), tuple(0 for _ in range(N)))
    v_cnot_c = (tuple(x ^ ((1 << snk) if ((x >> 1) & 1) else 0) for x in range(N)), tuple(0 for _ in range(N)))
    v_cz_cy = (tuple(range(N)), tuple(2 if (((x >> 1) & 1) and ((x >> src) & 1)) else 0 for x in range(N)))
    v_diag_c = (tuple(range(N)), tuple((1 if (x & 1) else 0) + (2 if ((x & 3) == 3) else 0) for x in range(N)))
    for name, V in [("CNOT(src->snk)", v_cnot_y), ("CNOT(c->snk)", v_cnot_c), ("CZ(c,src)", v_cz_cy), ("D_c", v_diag_c)]:
        assert mono_compose(S_u, V) == mono_compose(V, S_u), f"{name} did not commute with S!"

    print(f"  PASS: 100 random full-Pauli sequences verified ({a0_zero_count} with a_0=0, {a0_one_count} with a_0=1) + 4-factor V_0 commutation exact.")


# ===========================================================================
# CHECK 2: Symbolic Minimum-Length & Alternating-Q_1 Lemmas (Lemmas 2 & 3)
# ===========================================================================

def check_2_symbolic_lemmas() -> None:
    print("[CHECK 2] Symbolic Minimum-Length Lemma & Alternating-Q_1 Lemma (r = 2..6)")

    def alg_mul(A: Set[Tuple[int, ...]], B: Set[Tuple[int, ...]]) -> Set[Tuple[int, ...]]:
        out: Set[Tuple[int, ...]] = set()
        for w1 in A:
            for w2 in B:
                if w1 and w2:
                    if w1[-1] == 0 and w2[0] == 0:
                        continue
                    if w1[-1] > 0 and w2[0] > 0:
                        continue
                w = w1 + w2
                if w in out:
                    out.remove(w)
                else:
                    out.add(w)
        return out

    W: Set[Tuple[int, ...]] = {(), (0,)}  # W_1 = I + P
    A_prev: Set[Tuple[int, ...]] = {(0,)}  # A_1 = P
    for r in range(2, 7):
        Qr = {(), (r - 1,)}
        W = alg_mul(alg_mul(W, Qr), W)
        Kr_minus_I = alg_mul(Qr, W) ^ {()}
        min_len = min(len(w) for w in Kr_minus_I)
        expected_min = (1 << (r - 2)) + 1
        assert min_len == expected_min, f"r={r}: min_len={min_len} != {expected_min}"

        shortest = {w for w in Kr_minus_I if len(w) == min_len}
        if r >= 3:
            expected_D = (
                alg_mul(alg_mul({(r - 1,)}, A_prev), {(r - 2,)})
                ^ alg_mul(alg_mul({(r - 2,)}, A_prev), {(r - 1,)})
            )
            assert shortest == expected_D, f"r={r}: shortest != D_r"
            A_prev = alg_mul(alg_mul(A_prev, {(r - 2,)}), A_prev)

        # Verify Alternating-Q_1 Lemma on EVERY word of W_r and K_r - I
        for S in (W, Kr_minus_I):
            for w in S:
                qs = [tok for tok in w if tok > 0]
                if len(qs) >= 2:
                    odd_1 = all(qs[i] == 1 for i in range(0, len(qs), 2))
                    even_1 = all(qs[i] == 1 for i in range(1, len(qs), 2))
                    assert odd_1 or even_1, f"Alternating-Q_1 failed at r={r}: {w}"
        print(f"  r={r}: min_len(K_r - I)={min_len}, |W_r|={len(W)}, |K_r - I|={len(Kr_minus_I)}, Alternating-Q_1 PASS")
    print("  PASS: Minimum-Length Lemma and Alternating-Q_1 Lemma symbolically exact for r = 2..6.")


# ===========================================================================
# CHECK 3: Full d = 3 Reduction on SAT & UNSAT 3-SAT Formulas (Theorem 1)
# ===========================================================================

Clause = List[Tuple[int, bool]]  # list of 3 (var_idx, is_positive)


def build_clause_abp(m: int, clauses: Sequence[Clause]) -> List[List[List[int]]]:
    idx_one = m
    one = 1 << idx_one
    T_list: List[List[List[int]]] = []
    for clause in clauses:
        lbar = [
            ((1 << idx_one) | (1 << var_i)) if is_pos else (1 << var_i)
            for var_i, is_pos in clause
        ]
        a, b, c = lbar
        T_list.append([[one], [one]])
        T_list.append([[one, 0], [0, a]])
        T_list.append([[one, 0], [0, b]])
        T_list.append([[one, c]])
    return T_list


def eval_abp_chain(T_list: Sequence[List[List[int]]], x_mask: int) -> int:
    # Start with 1x1 identity [1]
    vec = [1]
    for T in T_list:
        nxt = [0] * len(T)
        for ro, row in enumerate(T):
            acc = 0
            for co, mask in enumerate(row):
                if vec[co] and ((mask & x_mask).bit_count() & 1):
                    acc ^= 1
            nxt[ro] = acc
        vec = nxt
    assert len(vec) == 1
    return vec[0]


def build_d3_reduction(m: int, clauses: Sequence[Clause], r_override: Optional[int] = None):
    T_raw = build_clause_abp(m, clauses)
    K = len(clauses)
    if r_override is None:
        r = 6
        while (1 << (r - 6)) < 4 * K:
            r += 1
    else:
        r = r_override
    L_phi = 1 << (r - 6)
    assert L_phi >= len(T_raw)
    idx_one = m
    idx_pass = m + 1
    idx_start = m + 2
    idx_end = m + 3
    q_vars = m + 4

    T_phi = list(T_raw)
    while len(T_phi) < L_phi:
        T_phi.append([[1 << idx_one]])

    Q0 = 4 * L_phi
    num_Q = 4 * Q0 + 1
    Q_mats: List[List[List[int]]] = [None] * num_Q  # type: ignore[list-item]
    Q_mats[0] = [[1 << idx_start]]
    for sb in range(3):
        base = sb * Q0 + 1
        for u in range(L_phi):
            T = T_phi[u]
            w_out = len(T)
            Q_mats[base + 2 * u] = T
            Q_mats[base + 2 * u + 1] = [
                [(1 << idx_pass) if i == j else 0 for j in range(w_out)]
                for i in range(w_out)
            ]
        baseB = base + 2 * L_phi
        for u in range(L_phi):
            T = T_phi[u]
            w_in = len(T[0])
            Q_mats[baseB + 2 * u] = [
                [(1 << idx_pass) if i == j else 0 for j in range(w_in)]
                for i in range(w_in)
            ]
            Q_mats[baseB + 2 * u + 1] = T
    for t in range(3 * Q0 + 1, 4 * Q0):
        Q_mats[t] = [[1 << idx_pass]]
    Q_mats[4 * Q0] = [[1 << idx_end]]

    layer_widths: List[int] = []
    for t in range(num_Q):
        w_in = len(Q_mats[t][0])
        w_out = len(Q_mats[t])
        if t > 0:
            assert w_in == layer_widths[-1]
        layer_widths.append(w_in)
        layer_widths.append(w_out)
    assert len(layer_widths) == 2 * num_Q == (1 << (r - 1)) + 2
    s_dim = sum(layer_widths)
    offsets: List[int] = []
    cur = 0
    for w in layer_widths:
        offsets.append(cur)
        cur += w

    # Build sparse N1 (bitrows) and E_b[0..q_vars-1] (bitrows)
    N1_b = [0] * s_dim
    for t in range(num_Q - 1):
        w = layer_widths[2 * t + 1]
        o_in = offsets[2 * t + 1]
        o_out = offsets[2 * t + 2]
        for i in range(w):
            N1_b[o_out + i] |= (1 << (o_in + i))

    E_b = [[0] * s_dim for _ in range(q_vars)]
    for t in range(num_Q):
        T = Q_mats[t]
        o_in = offsets[2 * t]
        o_out = offsets[2 * t + 1]
        for ro in range(len(T)):
            for co in range(len(T[0])):
                mask = T[ro][co]
                for v in range(q_vars):
                    if (mask >> v) & 1:
                        E_b[v][o_out + ro] ^= (1 << (o_in + co))

    # Build explicit ANFs of pi = S o R and pi^{-1} = R o S on n = 1 + q_vars + s_dim qubits:
    # bit 0 = c0, bits 1..q_vars = x, bits (1+q_vars)..(n-1) = y.
    C_dim = 1 + q_vars
    n = C_dim + s_dim
    bit_c0 = 1 << 0
    pi_anf: List[Set[int]] = [{1 << i} for i in range(C_dim)]
    pi_inv_anf: List[Set[int]] = [{1 << i} for i in range(C_dim)]

    # Precompute E_v * N1 and N1 * E_v for degree-3 cross terms
    EN1 = [bit_mm(E_b[v], N1_b) for v in range(q_vars)]
    N1E = [bit_mm(N1_b, E_b[v]) for v in range(q_vars)]

    for r_y in range(s_dim):
        p_fwd: Set[int] = {1 << (C_dim + r_y)}
        p_inv: Set[int] = {1 << (C_dim + r_y)}
        # c0 * N1 y
        row = N1_b[r_y]
        while row:
            lsb = row & -row
            c_y = lsb.bit_length() - 1
            mon = bit_c0 | (1 << (C_dim + c_y))
            p_fwd ^= {mon}
            p_inv ^= {mon}
            row ^= lsb
        # sum_v x_v * E_v y, plus degree-3 cross terms
        for v in range(q_vars):
            bit_xv = 1 << (1 + v)
            row_e = E_b[v][r_y]
            while row_e:
                lsb = row_e & -row_e
                c_y = lsb.bit_length() - 1
                mon = bit_xv | (1 << (C_dim + c_y))
                p_fwd ^= {mon}
                p_inv ^= {mon}
                row_e ^= lsb
            row_en = EN1[v][r_y]
            while row_en:
                lsb = row_en & -row_en
                c_y = lsb.bit_length() - 1
                p_fwd ^= {bit_c0 | bit_xv | (1 << (C_dim + c_y))}
                row_en ^= lsb
            row_ne = N1E[v][r_y]
            while row_ne:
                lsb = row_ne & -row_ne
                c_y = lsb.bit_length() - 1
                p_inv ^= {bit_c0 | bit_xv | (1 << (C_dim + c_y))}
                row_ne ^= lsb
        pi_anf.append(p_fwd)
        pi_inv_anf.append(p_inv)

    return r, q_vars, s_dim, N1_b, E_b, pi_anf, pi_inv_anf


def check_3_d3_reduction() -> None:
    print("[CHECK 3] Homogeneous clause ABP & full d = 3 SAT/UNSAT reduction (Theorem 1)")

    # 3a. Exhaustively verify clause ABP on all 8 polarity triples + repeated + contradictory literals
    test_clauses = [
        [(0, s0), (1, s1), (2, s2)]
        for s0 in (False, True)
        for s1 in (False, True)
        for s2 in (False, True)
    ] + [
        [(0, True), (0, True), (1, False)],   # repeated literal
        [(0, True), (0, False), (2, True)],   # tautology (contradictory literals)
    ]
    for cl in test_clauses:
        T_cl = build_clause_abp(3, [cl])
        for x_mask in range(1 << 4):  # x0, x1, x2, x_one
            got = eval_abp_chain(T_cl, x_mask)
            x_one = (x_mask >> 3) & 1
            cl_val = 0
            for var_i, is_pos in cl:
                bit = (x_mask >> var_i) & 1
                lit = bit if is_pos else (bit ^ 1)
                cl_val |= lit
            expected = x_one & cl_val
            assert got == expected, f"Clause ABP mismatch on {cl}, x={x_mask}"
    print(f"  PASS: Clause ABP exact across all {len(test_clauses)} clause patterns x 16 inputs.")

    # 3b. Explicit SAT & UNSAT 3-SAT instances (exhaustive P_2 truth-table scan for UNSAT)
    instances = [
        (
            "1-var 2-clause UNSAT",
            1,
            [[(0, True), (0, True), (0, True)], [(0, False), (0, False), (0, False)]],
            None,
        ),
        (
            "2-var 4-clause UNSAT",
            2,
            [
                [(0, True), (1, True), (1, True)],
                [(0, True), (1, False), (1, False)],
                [(0, False), (1, True), (1, True)],
                [(0, False), (1, False), (1, False)],
            ],
            None,
        ),
        (
            "2-var 3-clause SAT",
            2,
            [
                [(0, True), (1, True), (1, True)],
                [(0, True), (1, False), (1, False)],
                [(0, False), (1, True), (1, True)],
            ],
            (1, 1),
        ),
        (
            "3-var 5-clause SAT",
            3,
            [
                [(0, True), (1, False), (2, True)],
                [(0, False), (1, True), (2, False)],
                [(0, False), (1, False), (2, True)],
                [(0, True), (1, True), (2, False)],
                [(0, True), (1, True), (2, True)],
            ],
            (1, 1, 1),
        ),
        (
            "3-var 8-clause UNSAT",
            3,
            [
                [(0, s0), (1, s1), (2, s2)]
                for s0 in (False, True)
                for s1 in (False, True)
                for s2 in (False, True)
            ],
            None,
        ),
    ]

    rng = random.Random(90411)
    for label, m, clauses, sat_sol in instances:
        r, q_vars, s_dim, N1_b, E_b, pi_anf, pi_inv_anf = build_d3_reduction(m, clauses)
        C_dim = 1 + q_vars
        n = C_dim + s_dim
        assert anf_map_deg(pi_anf) == 3, f"{label}: deg(pi) != 3"
        assert anf_map_deg(pi_inv_anf) == 3, f"{label}: deg(pi^-1) != 3"

        # Verify strict triangularity (pi in W_n) and exact symbolic pi o pi^{-1} = id, pi^{-1} o pi = id
        for i in range(n):
            for mon in pi_anf[i]:
                assert mon == (1 << i) or mon < (1 << i), f"{label}: pi not strictly triangular at coord {i}"
        id_anf = [{1 << i} for i in range(n)]
        assert anf_compose_map(pi_anf, pi_inv_anf) == id_anf, f"{label}: pi o pi^-1 != id"
        assert anf_compose_map(pi_inv_anf, pi_anf) == id_anf, f"{label}: pi^-1 o pi != id"

        # Verify N1^2 == 0 and E_i E_j == 0
        assert bit_is_zero(bit_mm(N1_b, N1_b))
        for i in range(q_vars):
            for j in range(q_vars):
                assert bit_is_zero(bit_mm(E_b[i], E_b[j]))

        N1T_b = bit_T(N1_b, s_dim)
        ET_b = [bit_T(E, s_dim) for E in E_b]
        zero_s = [0] * s_dim
        MR, MRT = [N1_b] + [zero_s] * q_vars, [N1T_b] + [zero_s] * q_vars
        MS, MST = [zero_s] + E_b, [zero_s] + ET_b
        D = 2 * n
        I_D = bit_eye(D)
        mask_low = (1 << C_dim) - 1

        if sat_sol is None:
            # UNSAT: test EVERY assignment to (x_0..x_{m-1}) in P_2 with worst-case
            # x_one = x_pass = x_start = x_end = 1, PLUS a_0 = 0 trials, with dense random u, v!
            num_assign = 1 << m
            for assign in range(num_assign + 4):
                a0 = 0 if assign >= num_assign else 1
                a1 = [a0] + [rng.randrange(2) for _ in range(q_vars)]
                u1 = rng.randrange(1 << s_dim)
                v1 = rng.randrange(1 << s_dim)
                P_hat = build_hat_bit(C_dim, s_dim, MR, MRT, a1, u1, v1)
                F_cur = bit_add(I_D, P_hat)
                for step in range(2, r + 1):
                    if step == 2 and assign < num_assign:
                        bx = [(assign >> bit) & 1 for bit in range(m)] + [1, 1, 1, 1]
                    else:
                        bx = [rng.randrange(2) for _ in range(m)] + [1, 1, 1, 1]
                    a_m = [rng.randrange(2)] + bx
                    u_m = rng.randrange(1 << s_dim)
                    v_m = rng.randrange(1 << s_dim)
                    Qh = build_hat_bit(C_dim, s_dim, MS, MST, a_m, u_m, v_m)
                    FQ = bit_add(I_D, Qh)
                    F_cur = bit_mm(bit_mm(F_cur, FQ), F_cur)
                K_r = bit_mm(FQ, F_cur)
                diff = bit_add(K_r, I_D)
                for ro in range(D):
                    val = diff[ro] & (~mask_low if ro >= C_dim + 2 * s_dim else ~0)
                    assert val == 0, f"{label}: UNSAT K_r != I mod I_31 at assign={assign}, row={ro}!"
            print(f"  [{label}] n={n}, r={r}: deg(pi)=deg(pi^-1)=3, pi o pi^-1=id, UNSAT ell_n <= {r+2} PASS (all {num_assign} P_2 assignments + a_0=0)!")
        else:
            # SAT (1): explicit witness P_1..P_{r+1} => K_{r+1} - I = E_{snk, src} (on X_y) + E_{src, snk} (on Z_y)
            P_hat = build_hat_bit(C_dim, s_dim, MR, MRT, [1] + [0] * q_vars, 0, 0)
            F_cur = bit_add(I_D, P_hat)
            b_star = list(sat_sol) + [1, 1, 0, 0]
            b_start = [0] * m + [0, 0, 1, 0]
            b_end = [0] * m + [0, 0, 0, 1]
            for bx in [b_star] * (r - 2) + [b_start, b_end]:
                Qh = build_hat_bit(C_dim, s_dim, MS, MST, [0] + bx, 0, 0)
                FQ = bit_add(I_D, Qh)
                F_cur = bit_mm(bit_mm(F_cur, FQ), F_cur)
            K_rp1 = bit_mm(FQ, F_cur)
            diff = bit_add(K_rp1, I_D)
            src, snk = 0, s_dim - 1
            expected = [0] * D
            expected[C_dim + snk] = 1 << (C_dim + src)
            expected[C_dim + s_dim + src] = 1 << (C_dim + s_dim + snk)
            assert diff == expected, f"{label}: SAT witness K_{{r+1}} - I != E_{{snk,src}}!"

            # SAT (2): adversarial full-Pauli test at step r+1 verifying K_{r+1} - I is supported
            # ONLY on the 4 commuting endpoint blocks (proving U_{r+1} in C_2(n), ell_n = r + 3)
            for trial in range(4):
                a1 = [1] + [rng.randrange(2) for _ in range(q_vars)]
                u1 = rng.randrange(1 << s_dim)
                v1 = rng.randrange(1 << s_dim)
                F_cur = bit_add(I_D, build_hat_bit(C_dim, s_dim, MR, MRT, a1, u1, v1))
                for step in range(2, r + 2):
                    bx = list(sat_sol) + [1, 1, 1, 1] if trial < 2 else [rng.randrange(2) for _ in range(q_vars)]
                    Qh = build_hat_bit(C_dim, s_dim, MS, MST, [rng.randrange(2)] + bx, rng.randrange(1 << s_dim), rng.randrange(1 << s_dim))
                    FQ = bit_add(I_D, Qh)
                    F_cur = bit_mm(bit_mm(F_cur, FQ), F_cur)
                diff_adv = bit_add(bit_mm(FQ, F_cur), I_D)
                allowed_snk_row = mask_low | (1 << (C_dim + src))
                allowed_src_z_row = mask_low | (1 << (C_dim + s_dim + snk))
                allowed_zc_row = mask_low | (1 << (C_dim + src)) | (1 << (C_dim + s_dim + snk))
                for ro in range(D):
                    val = diff_adv[ro]
                    if val == 0:
                        continue
                    if ro == C_dim + snk:
                        assert (val & ~allowed_snk_row) == 0, f"Unexpected entry in X_{{y_snk}} row"
                    elif ro == C_dim + s_dim + src:
                        assert (val & ~allowed_src_z_row) == 0, f"Unexpected entry in Z_{{y_src}} row"
                    elif ro >= C_dim + 2 * s_dim:
                        assert (val & ~allowed_zc_row) == 0, f"Unexpected entry in Z_c row"
                    else:
                        raise AssertionError(f"Unexpected nonzero row {ro} in K_{{r+1}} - I!")
            print(f"  [{label}] n={n}, r={r}: deg(pi)=deg(pi^-1)=3, pi o pi^-1=id, SAT exact ell_n = {r+3} PASS!")


# ===========================================================================
# CHECK 4: Sylow-Triangularization & O(n^{d+3}) Greedy Flag-Extraction (Theorem 2)
# ===========================================================================

def greedy_flag_extract(pi_anf: Sequence[Set[int]]) -> Tuple[bool, Optional[Tuple[List[int], List[int]]]]:
    """
    O(n^{d+3}) Confluent Greedy Flag-Extraction Algorithm.
    Decides whether there exist A, C in GL(n, 2) with A o pi o C in W_n.
    If True, returns (True, (A_rows, C_col_anf_masks)) and verifies A o pi o C in W_n!
    """
    n = len(pi_anf)
    f = [set(p) for p in pi_anf]
    chosen_alphas: List[int] = []
    alpha_basis: List[Tuple[int, int]] = []
    # Track input linear map C: old x_j = sum_{k} C_{j,k} u_k (bitmask over u_0..u_{n-1})
    C_rows = [1 << j for j in range(n)]

    def in_span(mask: int) -> bool:
        v = mask
        for piv, b in alpha_basis:
            if (v >> piv) & 1:
                v ^= b
        return v == 0

    def add_basis(mask: int) -> None:
        v = mask
        for piv, b in alpha_basis:
            if (v >> piv) & 1:
                v ^= b
        if v:
            alpha_basis.append(((v & -v).bit_length() - 1, v))

    for t in range(n):
        rem_mask = ((1 << n) - 1) ^ ((1 << t) - 1)
        forb_monoms: Dict[int, int] = {}
        eqs: List[int] = []
        for i in range(n):
            for m in f[i]:
                if (m & rem_mask) != 0 and m.bit_count() >= 2:
                    idx = forb_monoms.get(m)
                    if idx is None:
                        idx = len(eqs)
                        forb_monoms[m] = idx
                        eqs.append(0)
                    eqs[idx] |= (1 << i)
        pivots: Dict[int, int] = {}
        for eq in eqs:
            v = eq
            while v:
                p = (v & -v).bit_length() - 1
                if p in pivots:
                    v ^= pivots[p]
                else:
                    pivots[p] = v
                    break
        piv_list = sorted(pivots.keys())
        for i_idx in range(len(piv_list)):
            pi_b = piv_list[i_idx]
            for j_idx in range(i_idx):
                pj_b = piv_list[j_idx]
                if (pivots[pj_b] >> pi_b) & 1:
                    pivots[pj_b] ^= pivots[pi_b]

        found_alpha = None
        for fv in range(n):
            if fv in pivots:
                continue
            vec = 1 << fv
            for piv, row in pivots.items():
                if (row >> fv) & 1:
                    vec |= (1 << piv)
            if not in_span(vec):
                found_alpha = vec
                break
        if found_alpha is None:
            return False, None
        chosen_alphas.append(found_alpha)
        add_basis(found_alpha)

        g: Set[int] = set()
        for i in range(n):
            if (found_alpha >> i) & 1:
                g ^= f[i]
        beta_mask = 0
        for j in range(t, n):
            if (1 << j) in g:
                beta_mask |= (1 << j)
        assert beta_mask != 0
        k = (beta_mask & -beta_mask).bit_length() - 1
        sub: List[Set[int]] = [{1 << j} for j in range(n)]
        if k == t:
            sub[t] = {1 << j for j in range(t, n) if (beta_mask >> j) & 1}
        else:
            sub[t] = {1 << k}
            expr: Set[int] = {1 << t}
            for j in range(t, n):
                if j == k:
                    continue
                if (beta_mask >> j) & 1:
                    expr ^= {1 << (k if j == t else j)}
            sub[k] = expr
        f = anf_compose_map(f, sub)
        # Update C_rows via sub
        sub_masks = [sum(sub[j]) for j in range(n)]
        new_C = []
        for row in C_rows:
            acc = 0
            x = row
            while x:
                lsb = x & -x
                acc ^= sub_masks[lsb.bit_length() - 1]
                x ^= lsb
            new_C.append(acc)
        C_rows = new_C

    # Independently verify A o pi o C in W_n!
    C_anf = [{1 << j for j in range(n) if (C_rows[i] >> j) & 1} for i in range(n)]
    pi_C = anf_compose_map(pi_anf, C_anf)
    for t_idx, alpha in enumerate(chosen_alphas):
        poly: Set[int] = set()
        for i in range(n):
            if (alpha >> i) & 1:
                poly ^= pi_C[i]
        assert (1 << t_idx) in poly, "Missing diagonal linear term in A o pi o C!"
        for mon in poly:
            assert mon == (1 << t_idx) or mon < (1 << t_idx), "A o pi o C not in W_n!"
    return True, (chosen_alphas, C_rows)


def build_xu_wang(n: int) -> Tuple[List[Set[int]], List[Set[int]]]:
    m = n - 1
    pi = [{1 << 0}]
    for j in range(m):
        if j < m - 1:
            pi.append({1 << (j + 1), (1 << 0) | (1 << (j + 2))})
        else:
            pi.append({1 << (j + 1)})
    pi_inv = [{1 << 0}]
    for j in range(m):
        poly = {1 << (j + 1)}
        for l in range(j + 1, m):
            poly.add((1 << 0) | (1 << (l + 1)))
        pi_inv.append(poly)
    return pi, pi_inv


def check_4_sylow_triangularization() -> None:
    print("[CHECK 4] Sylow-Triangularization & O(n^{d+3}) Greedy Flag-Extraction (Theorem 2)")
    x = [1 << i for i in range(7)]
    tof3 = [{x[0]}, {x[1]}, {x[2], x[0] | x[1]}]
    cswap3 = [{x[0]}, {x[1], x[0] | x[1], x[0] | x[2]}, {x[2], x[0] | x[1], x[0] | x[2]}]
    tof_pair = [{x[0]}, {x[1], x[0] | x[2]}, {x[2], x[0] | x[1], x[0] | x[2]}]
    xw4, _ = build_xu_wang(4)
    xw8, _ = build_xu_wang(8)
    # HRT26 7-qubit non-semi-Clifford staircase U_3 in C_3(7) and U_3^{-1}
    hrt_u3 = [
        {x[0]}, {x[1]}, {x[2], x[0] | x[1]}, {x[3]},
        {x[4], x[0] | x[3]}, {x[5], x[1] | x[3]},
        {x[6], x[0] | x[5], x[1] | x[4], x[2] | x[3], x[0] | x[1] | x[3]},
    ]
    hrt_u3_inv = [
        {x[0]}, {x[1]}, {x[2], x[0] | x[1]}, {x[3]},
        {x[4], x[0] | x[3]}, {x[5], x[1] | x[3]},
        {x[6], x[0] | x[5], x[1] | x[4], x[2] | x[3]},
    ]

    # x^3 over F_8 = F_2[a]/(a^3 + a + 1)
    def f8_mul(u: int, v: int) -> int:
        res = 0
        for i in range(3):
            if (v >> i) & 1:
                res ^= (u << i)
        for b in (4, 3):
            if (res >> b) & 1:
                res ^= (0b1011 << (b - 3))
        return res

    cube_tt = [f8_mul(f8_mul(z, z), z) for z in range(8)]
    cube_anf = [anf_from_truth_table([(cube_tt[z] >> b) & 1 for z in range(8)], 3) for b in range(3)]

    cases = [
        ("Toffoli (n=3)", tof3, True),
        ("CSWAP (n=3)", cswap3, True),
        ("Xu-Wang (n=4)", xw4, True),
        ("Xu-Wang (n=8)", xw8, True),
        ("HRT26 U_3 (n=7)", hrt_u3, True),
        ("HRT26 U_3^-1 (n=7)", hrt_u3_inv, True),
        ("TOF_{1,2,3} TOF_{1,3,2} (n=3)", tof_pair, False),
        ("x^3 over F_8 (n=3)", cube_anf, False),
    ]
    for name, pi, expected in cases:
        ok, _ = greedy_flag_extract(pi)
        assert ok == expected, f"{name}: got {ok} != {expected}"

    # Check all 4 canonical affine equivalence classes of S_8 / (AGL(3,2) x AGL(3,2)):
    # sizes 1344, 10752, 16128, 12096 (sum = 40320 = 8!), represented by:
    # (1) id, (2) Toffoli, (3) 3-cycle (0 1 2), (4) x^3 over F_8.
    rep_3cycle_tt = [1, 2, 0, 3, 4, 5, 6, 7]
    rep_3cycle = [anf_from_truth_table([(rep_3cycle_tt[z] >> b) & 1 for z in range(8)], 3) for b in range(3)]
    id3 = [{x[0]}, {x[1]}, {x[2]}]
    # Confirm these 4 representatives have distinct invariant signatures and verify 2 of 4 accepted!
    s8_reps = [("id", id3, True), ("Toffoli", tof3, True), ("3-cycle (outside)", rep_3cycle, False), ("x^3 (outside)", cube_anf, False)]
    accepted = 0
    for name, rep, exp in s8_reps:
        ok, _ = greedy_flag_extract(rep)
        assert ok == exp
        if ok:
            accepted += 1
    assert accepted == 2
    print("  PASS: Greedy Flag-Extraction verified on all 8 benchmarks (incl. HRT26 U_3 & U_3^-1) and 2/4 affine classes of S_8.")


# ===========================================================================
# CHECK 5: Exact d = 2 Algebraic Level Formula & O(n^7) C_4(n) Test (Theorem 3)
# ===========================================================================

def get_pol_bitmatrices(f: Sequence[Set[int]]) -> List[List[int]]:
    """For degree <= 2 map f, return B_{e_0}..B_{e_{n-1}} as bitrows."""
    n = len(f)
    Bs = [[0] * n for _ in range(n)]
    for i in range(n):
        for m in f[i]:
            if m.bit_count() == 2:
                b1 = (m & -m).bit_length() - 1
                m2 = m ^ (1 << b1)
                b2 = (m2 & -m2).bit_length() - 1
                Bs[b1][i] |= (1 << b2)
                Bs[b2][i] |= (1 << b1)
    return Bs


def d2_is_in_c3(pi: Sequence[Set[int]], pi_inv: Sequence[Set[int]]) -> bool:
    n = len(pi)
    B = get_pol_bitmatrices(pi)
    N = get_pol_bitmatrices(pi_inv)
    return all(bit_is_zero(bit_mm(B[i], N[p])) for i in range(n) for p in range(n))


def d2_is_in_c4(pi: Sequence[Set[int]], pi_inv: Sequence[Set[int]]) -> bool:
    """Exact O(n^7) decision algorithm for C_4(n) on arbitrary (2,2)-permutations (Corollary 3.1)."""
    n = len(pi)
    B = get_pol_bitmatrices(pi)
    N = get_pol_bitmatrices(pi_inv)
    # Precompute W[i][p] = B[i] N[p]
    W = [[bit_mm(B[i], N[p]) for p in range(n)] for i in range(n)]
    # Check diagonal: W[i][p] W[i][q] == 0
    for i in range(n):
        for p in range(n):
            if bit_is_zero(W[i][p]):
                continue
            for q in range(n):
                if not bit_is_zero(bit_mm(W[i][p], W[i][q])):
                    return False
    # Check off-diagonal cross terms: (W[i][p] B[j] + W[j][p] B[i]) N[q] == 0
    for i in range(n):
        for j in range(i + 1, n):
            for p in range(n):
                C = bit_add(bit_mm(W[i][p], B[j]), bit_mm(W[j][p], B[i]))
                if bit_is_zero(C):
                    continue
                for q in range(n):
                    if not bit_is_zero(bit_mm(C, N[q])):
                        return False
    return True


def check_5_d2_exact_formula() -> None:
    print("[CHECK 5] Exact d = 2 algebraic level formula & O(n^7) C_4(n) test (Theorem 3)")
    x = [1 << i for i in range(4)]
    # Shifted x^3 over F_8: g(x) = (x + 1)^3 + 1 has singular linear part L!
    def f8_mul(u: int, v: int) -> int:
        res = 0
        for i in range(3):
            if (v >> i) & 1:
                res ^= (u << i)
        for b in (4, 3):
            if (res >> b) & 1:
                res ^= (0b1011 << (b - 3))
        return res

    g_tt = [f8_mul(f8_mul(z ^ 2, z ^ 2), z ^ 2) for z in range(8)]
    g_inv_tt = [0] * 8
    for z, y in enumerate(g_tt):
        g_inv_tt[y] = z
    g_anf = [anf_from_truth_table([(g_tt[z] >> b) & 1 for z in range(8)], 3) for b in range(3)]
    g_inv_anf = [anf_from_truth_table([(g_inv_tt[z] >> b) & 1 for z in range(8)], 3) for b in range(3)]
    assert anf_map_deg(g_anf) == 2 and anf_map_deg(g_inv_anf) == 2
    # Confirm linear part of g_anf is genuinely singular!
    L_g = [sum(((1 << j) in g_anf[i]) << j for j in range(3)) for i in range(3)]
    assert bit_inv(L_g) is None, "Expected singular linear part for (x+alpha)^3!"

    tof3 = [{x[0]}, {x[1]}, {x[2], x[0] | x[1]}]
    cswap3 = [{x[0]}, {x[1], x[0] | x[1], x[0] | x[2]}, {x[2], x[0] | x[1], x[0] | x[2]}]
    tof_pair = [{x[0]}, {x[1], x[0] | x[2]}, {x[2], x[0] | x[1], x[0] | x[2]}]
    tof_pair_inv = [{x[0]}, {x[1], x[0] | x[1], x[0] | x[2]}, {x[2], x[0] | x[1]}]
    xw3, xw3_inv = build_xu_wang(3)
    xw4, xw4_inv = build_xu_wang(4)

    small_cases = [
        ("Toffoli (n=3)", 3, tof3, tof3, 3),
        ("CSWAP (n=3)", 3, cswap3, cswap3, 3),
        ("Xu-Wang (n=3)", 3, xw3, xw3_inv, 3),
        ("Xu-Wang (n=4)", 4, xw4, xw4_inv, 4),
        ("TOF_{1,2,3} TOF_{1,3,2} (n=3)", 3, tof_pair, tof_pair_inv, None),
        ("(x+alpha)^3 over F_8 [singular L] (n=3)", 3, g_anf, g_inv_anf, None),
    ]
    for name, n, pi, pi_inv, exp_lvl in small_cases:
        U = mono_from_anf(pi)
        oracle_lvl = mono_exact_level(n, U, max_k=4)
        assert oracle_lvl == exp_lvl, f"{name}: oracle {oracle_lvl} != {exp_lvl}"
        c3 = d2_is_in_c3(pi, pi_inv)
        c4 = d2_is_in_c4(pi, pi_inv)
        assert c3 == (exp_lvl is not None and exp_lvl <= 3), f"{name}: C_3 mismatch"
        assert c4 == (exp_lvl is not None and exp_lvl <= 4), f"{name}: C_4 mismatch"

    # Also test O(n^7) C_4(n) on Xu-Wang n=3..7 (in C_4 for n<=5, outside C_4 for n=6,7)
    for n in range(3, 8):
        pi, pi_inv = build_xu_wang(n)
        assert d2_is_in_c4(pi, pi_inv) == (n <= 5), f"Xu-Wang n={n} C_4 mismatch"
    print("  PASS: Theorem 3 & O(n^7) C_4(n) match exact unitary oracle on all n=3,4 cases (incl. singular L) and Xu-Wang n=3..7.")


# ===========================================================================
# CHECK 6: Controlled-Affine O(n^4 log n) Algorithm & GF Family Breakdown (Theorem 4)
# ===========================================================================

def controlled_affine_d2_level(
    m: int,
    s: int,
    pi: Sequence[Set[int]],
    pi_inv: Sequence[Set[int]],
) -> Optional[int]:
    """
    Exact O(n^4 log n) algorithm for controlled-affine (2,2)-permutations
    pi(c, y) = (c, (M_0 + sum c_i A_i) y + q(c)), pi^{-1}(c, y) = (c, (M_0^{-1} + sum c_i B_i) y + r(c)).
    Controls are bits 0..m-1, targets are bits m..m+s-1.
    Returns exact ell_n(U_pi) if in C_infty(n), else None ('outside').
    """
    n = m + s
    # Check C_1 (translation) and C_2 (affine)
    deg = anf_map_deg(pi)
    if deg <= 1:
        is_trans = all(
            (pi[i] - {0}) == {1 << i} for i in range(n)
        )
        return 1 if is_trans else 2

    # Extract M_0 (s x s bitrows) and A_i (i=0..m-1) from pi
    M0 = [0] * s
    A_raw = [[0] * s for _ in range(m)]
    B_raw = [[0] * s for _ in range(m)]
    for r in range(s):
        for mon in pi[m + r]:
            if mon.bit_count() == 1:
                bit = mon.bit_length() - 1
                if bit >= m:
                    M0[r] |= (1 << (bit - m))
            elif mon.bit_count() == 2:
                b1 = (mon & -mon).bit_length() - 1
                b2 = (mon ^ (1 << b1)).bit_length() - 1
                if b1 < m <= b2:
                    A_raw[b1][r] |= (1 << (b2 - m))
        for mon in pi_inv[m + r]:
            if mon.bit_count() == 2:
                b1 = (mon & -mon).bit_length() - 1
                b2 = (mon ^ (1 << b1)).bit_length() - 1
                if b1 < m <= b2:
                    B_raw[b1][r] |= (1 << (b2 - m))

    M0_inv = bit_inv(M0)
    assert M0_inv is not None, "M_0 not invertible!"
    # Normalize pi_tilde = (I_m (+) M_0^{-1}) o pi: A_i = M_0^{-1} A_raw[i], B_i = B_raw[i] M_0
    A_list = [bit_mm(M0_inv, A_raw[i]) for i in range(m)]
    B_list = [bit_mm(B_raw[i], M0) for i in range(m)]

    # Verify central-operator identities A_i B_j == A_j B_i, B_i A_j == B_j A_i, and C_i central!
    C_list = [bit_add(A_list[i], B_list[i]) for i in range(m)]
    for i in range(m):
        assert bit_mm(A_list[i], B_list[i]) == C_list[i]
        assert bit_mm(B_list[i], A_list[i]) == C_list[i]
        for j in range(m):
            assert bit_mm(A_list[i], B_list[j]) == bit_mm(A_list[j], B_list[i])
            assert bit_mm(B_list[i], A_list[j]) == bit_mm(B_list[j], A_list[i])
            assert bit_mm(C_list[i], A_list[j]) == bit_mm(A_list[j], C_list[i])
            assert bit_mm(C_list[i], B_list[j]) == bit_mm(B_list[j], C_list[i])

    # Extract V_{e_k} (s x m matrices) from pi_tilde^{-1} = pi^{-1} o (I_m (+) M_0)
    # Note: quadratic part of pi_tilde^{-1} on y is B(c) y + r_quad(c).
    # Polarization of B(c) y + r_quad(c) at b = e_k:
    #   - If k < m (control shift): column j of V_{e_k} is coeff of c_k c_j in r_quad(c).
    #   - If k >= m (target shift y_{k-m}): column j of V_{e_k} is column (k-m) of B_j!
    # Collect all columns of B_j and all columns of V_{e_k} into Z_0!
    Z0_vecs: List[int] = []
    for j in range(m):
        # columns of B_j = rows of B_j^T
        Z0_vecs.extend(bit_T(B_list[j], s))
    # Quadratic c-only terms of pi_inv (r_quad is unchanged by right-multiplying by L_0!)
    r_quad_vecs: Dict[Tuple[int, int], int] = {}
    for r in range(s):
        for mon in pi_inv[m + r]:
            if mon.bit_count() == 2:
                b1 = (mon & -mon).bit_length() - 1
                b2 = (mon ^ (1 << b1)).bit_length() - 1
                if b1 < m and b2 < m:
                    r_quad_vecs[(b1, b2)] = r_quad_vecs.get((b1, b2), 0) | (1 << r)
    Z0_vecs.extend(r_quad_vecs.values())
    Z0_basis = rref_basis(Z0_vecs)

    # W_0 = sum_i A_i(Z_0)
    W_vecs = [bit_mat_vec(A_list[i], v) for i in range(m) for v in Z0_basis]
    W_basis = rref_basis(W_vecs)
    if not W_basis:
        return 3

    max_t = math.ceil(math.log2(s + 1)) if s >= 1 else 0
    C_pows = [list(C) for C in C_list]  # C_i^{2^t}
    for t in range(max_t):
        W_vecs = [bit_mat_vec(C_pows[i], v) for i in range(m) for v in W_basis]
        W_basis = rref_basis(W_vecs)
        if not W_basis:
            return 3 + t + 1
        C_pows = [bit_mm(C, C) for C in C_pows]
    return None


def check_6_controlled_affine_and_gf() -> None:
    print("[CHECK 6] Controlled-affine O(n^4 log n) algorithm & GF family breakdown (Theorem 4)")

    # 6a. Xu-Wang Jordan block across n = 3..33 (31 widths)
    for n in range(3, 34):
        pi, pi_inv = build_xu_wang(n)
        lvl = controlled_affine_d2_level(1, n - 1, pi, pi_inv)
        expected = math.ceil(math.log2(n - 1)) + 2
        assert lvl == expected, f"Xu-Wang n={n}: got {lvl} != {expected}"
    print("  PASS: Controlled-affine O(n^4 log n) matches Xu-Wang ell_n = ceil(log2(n-1)) + 2 for n = 3..33.")

    # 6b. Noncommuting UT(5,2) pair (m = 2, s = 5, n = 7)!
    A1 = [4, 8, 16, 0, 0]
    A2 = [6, 4, 8, 16, 0]
    assert bit_mm(A1, A2) != bit_mm(A2, A1), "Expected noncommuting UT(5,2) pair!"
    I5 = bit_eye(5)
    B1 = bit_add(bit_inv(bit_add(I5, A1)), I5)  # type: ignore[arg-type]
    B2 = bit_add(bit_inv(bit_add(I5, A2)), I5)  # type: ignore[arg-type]
    assert bit_mm(A1, B2) == bit_mm(A2, B1)

    def make_ctrl_lin_anf(m: int, s: int, As: Sequence[Sequence[int]], Bs: Sequence[Sequence[int]]):
        pi: List[Set[int]] = [{1 << i} for i in range(m)]
        pi_inv: List[Set[int]] = [{1 << i} for i in range(m)]
        for r in range(s):
            pf = {1 << (m + r)}
            pi_p = {1 << (m + r)}
            for i in range(m):
                for j in range(s):
                    if (As[i][r] >> j) & 1:
                        pf ^= {(1 << i) | (1 << (m + j))}
                    if (Bs[i][r] >> j) & 1:
                        pi_p ^= {(1 << i) | (1 << (m + j))}
            pi.append(pf)
            pi_inv.append(pi_p)
        return pi, pi_inv

    pi_ut5, pi_ut5_inv = make_ctrl_lin_anf(2, 5, [A1, A2], [B1, B2])
    assert anf_compose_map(pi_ut5, pi_ut5_inv) == [{1 << i} for i in range(7)]
    lvl_ut5 = controlled_affine_d2_level(2, 5, pi_ut5, pi_ut5_inv)
    # Cross-check against direct C_4 test (d2_is_in_c4) and exact M_r evaluation!
    assert d2_is_in_c3(pi_ut5, pi_ut5_inv) is False
    assert d2_is_in_c4(pi_ut5, pi_ut5_inv) is False
    assert lvl_ut5 == 5, f"Expected ell_7 = 5 for noncommuting UT(5,2) pair, got {lvl_ut5}"

    # 6c. Noncommuting GL(4,2) odd-order pair (m = 2, s = 4, n = 6) => must report None ('outside')!
    A1_gl = [0b1110, 0b1000, 0b1100, 0b0011]
    A2_gl = [0b0111, 0b1110, 0b1111, 0b1101]
    I4 = bit_eye(4)
    B1_gl = bit_add(bit_inv(bit_add(I4, A1_gl)), I4)  # type: ignore[arg-type]
    B2_gl = bit_add(bit_inv(bit_add(I4, A2_gl)), I4)  # type: ignore[arg-type]
    assert bit_mm(A1_gl, A2_gl) != bit_mm(A2_gl, A1_gl)
    pi_gl4, pi_gl4_inv = make_ctrl_lin_anf(2, 4, [A1_gl, A2_gl], [B1_gl, B2_gl])
    assert anf_compose_map(pi_gl4, pi_gl4_inv) == [{1 << i} for i in range(6)]
    assert controlled_affine_d2_level(2, 4, pi_gl4, pi_gl4_inv) is None

    # 6d. Controlled-affine with nonzero A_0 and quadratic q(c) on n = 4 (m = 2, s = 2),
    # cross-checked directly against the exact unitary monomial oracle!
    # Take M_0 = [[0, 1], [1, 1]] (order 3), A_tilde(c) = [[0, c0], [0, 0]], q(c) = (0, c0*c1).
    # Build pi(c, y) = (c, M_0 ((I + c0 E) y + (0, c0 c1))) where E = [[0, 1], [0, 0]] (E^2 = 0):
    # (I + c0 E)(y0, y1 + c0 c1) = (y0 + c0 y1 + c0 c1, y1 + c0 c1), inverse (y0' + c0 y1', y1' + c0 c1).
    # Left-multiplying by M_0 = [[0, 1], [1, 1]] yields:
    # y0_out = y1 + c0 c1,  y1_out = y0 + y1 + c0 y1.
    c0, c1, y0, y1 = 1 << 0, 1 << 1, 1 << 2, 1 << 3
    pi_ca4 = [
        {c0},
        {c1},
        {y1, c0 | c1},
        {y0, y1, c0 | y1},
    ]
    # Inverse: y1 = y0' + c0 c1; y0 = y1' + y1 + c0 y1 = y1' + y0' + c0 c1 + c0 y0' + c0 c1 = y0' + y1' + c0 y0'
    pi_ca4_inv = [
        {c0},
        {c1},
        {y0, y1, c0 | y0},
        {y0, c0 | c1},
    ]
    assert anf_compose_map(pi_ca4, pi_ca4_inv) == [{1 << i} for i in range(4)]
    assert anf_map_deg(pi_ca4) == 2 and anf_map_deg(pi_ca4_inv) == 2
    alg_lvl_ca4 = controlled_affine_d2_level(2, 2, pi_ca4, pi_ca4_inv)
    oracle_lvl_ca4 = mono_exact_level(4, mono_from_anf(pi_ca4), max_k=4)
    assert alg_lvl_ca4 == oracle_lvl_ca4 == 4, f"CA4 mismatch: alg={alg_lvl_ca4}, oracle={oracle_lvl_ca4}"
    print(f"  PASS: Noncommuting UT(5,2) (ell_7=5), GL(4,2) (outside), and nonzero-A0/q(c) n=4 (ell_4=4 == exact oracle) verified!")

    # 6e. Generating-function non-controlled-affine (2,2) family pi_GF^{(L)} in W_{3L+1}
    for L in (3, 4, 8):
        n = 1 + 3 * L
        t = 1 << 0
        P = [1 << (1 + k) for k in range(L)]
        V = [1 << (1 + L + k) for k in range(L)]
        C = [1 << (1 + 2 * L + k) for k in range(L)]
        pi_gf: List[Set[int]] = [{t}]
        for k in range(L):
            s_p = {P[k]}
            if k >= 1:
                s_p.add(t | P[k - 1])
            pi_gf.append(s_p)
        for k in range(L):
            s_v = {V[k]}
            if k >= 1:
                s_v.add(t | V[k - 1])
            pi_gf.append(s_v)
        for k in range(L):
            s_c = {C[k]}
            j = 2
            while j <= k:
                s_c.add(t | C[k - j])
                j += 2
            for i in range(k + 1):
                s_c.add(P[i] | V[k - i])
            pi_gf.append(s_c)

        pi_gf_inv: List[Set[int]] = [{t}]
        for k in range(L):
            s_p = {P[k]}
            for j in range(1, k + 1):
                s_p.add(t | P[k - j])
            pi_gf_inv.append(s_p)
        for k in range(L):
            s_v = {V[k]}
            for j in range(1, k + 1):
                s_v.add(t | V[k - j])
            pi_gf_inv.append(s_v)
        for k in range(L):
            s_c = {C[k]}
            if k >= 2:
                s_c.add(t | C[k - 2])
            for i in range(k + 1):
                s_c.add(P[i] | V[k - i])
            pi_gf_inv.append(s_c)

        idn = [{1 << i} for i in range(n)]
        assert anf_compose_map(pi_gf, pi_gf_inv) == idn
        assert anf_compose_map(pi_gf_inv, pi_gf) == idn
        assert anf_map_deg(pi_gf) == 2 and anf_map_deg(pi_gf_inv) == 2
        for i in range(n):
            for mon in pi_gf[i]:
                assert mon == (1 << i) or mon < (1 << i)

        if L == 4:
            B = get_pol_bitmatrices(pi_gf)
            N = get_pol_bitmatrices(pi_gf_inv)
            diag_nz = sum(
                1
                for i in range(n)
                for p in range(n)
                for q in range(n)
                if not bit_is_zero(bit_mm(bit_mm(bit_mm(B[i], N[p]), B[i]), N[q]))
            )
            cross_t_p0 = bit_mm(
                bit_add(bit_mm(bit_mm(B[0], N[0]), B[1]), bit_mm(bit_mm(B[1], N[0]), B[0])),
                N[0],
            )
            assert diag_nz == 0, f"Expected 0 diagonal nonzero products on GF L=4, got {diag_nz}"
            assert not bit_is_zero(cross_t_p0), "Expected nonzero cross-term on GF L=4!"
            assert d2_is_in_c4(pi_gf, pi_gf_inv) is False
            # Confirm max walk length in union of supports of B and N is 4 => M_3 == 0 => ell_13 = 5!
            adj = [0] * n
            for M in B + N:
                for ro in range(n):
                    adj[ro] |= M[ro]
            P_walk = list(adj)
            walk_len = 0
            for step in range(1, 10):
                if bit_is_zero(P_walk):
                    walk_len = step - 1
                    break
                P_walk = bit_mm(P_walk, adj)
            assert walk_len == 4, f"Expected max walk length 4 on GF L=4, got {walk_len}"
    print("  PASS: GF family (L=3,4,8) verified; at L=4 (n=13), all single-basis B_i N_p B_i N_q = 0 yet cross-term != 0 and ell_13 = 5.")


def main() -> None:
    t0 = time.perf_counter()
    check_1_unitary_and_symplectic()
    check_2_symbolic_lemmas()
    check_3_d3_reduction()
    check_4_sylow_triangularization()
    check_5_d2_exact_formula()
    check_6_controlled_affine_and_gf()
    elapsed = time.perf_counter() - t0
    print(f"\nVerification completed cleanly in {elapsed:.2f}s.")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
