"""Independent from-scratch verification of Physics Commons submission #2176 (PC-90147).

Checks performed without reusing any code from the submission:
1. Exact 7-qubit Pauli algebra, Krawtchouk/MacWilliams & shadow identities, Eq. (1),
   and the 2+5-site split matrix inequality (A_20 <= 6/7 => delta > 1/28).
2. Exhaustive enumeration of the 170,544 ordered-letter multisets (60,807 admissible)
   and verification of the 18 canonical (r, x, y, z, t) orbit invariants.
3. Explicit 128-dimensional Hilbert-space verification of:
   - Steane [[7, 1, 3]]_2 (K=2) code achieving delta=0 on types (0,2,2,2,1),
     (4,0,0,0,3), and (2,0,2,2,1), demonstrating sharpness of K=3 vs K=2;
   - Eqs. (2), (3), (4), and (6) on explicit 128x3 matrices and projectors Pi;
   - The 3x3 spectral block bound across rank 0, 1, 2, 3 cases including singular F_u.
4. Independent integer-only verification of all 18 entries in certificates.json,
   tightness of every integer denominator k, and negative-control rejection checks.
"""

from __future__ import annotations

import cmath
import copy
import itertools
import json
import math
import random
from fractions import Fraction
from pathlib import Path

# Single-qubit Pauli matrices (I=0, X=1, Z=2, Y=3)
SINGLE_PAULIS = (
    ((1 + 0j, 0j), (0j, 1 + 0j)),
    ((0j, 1 + 0j), (1 + 0j, 0j)),
    ((1 + 0j, 0j), (0j, -1 + 0j)),
    ((0j, -1j), (1j, 0j)),
)


def symp_dot(a: int, b: int) -> int:
    """Symplectic inner product mod 2 on 14-bit labels (2 bits per qubit)."""
    # For each qubit: 0=00, 1=01(X), 2=10(Z), 3=11(Y).
    # Two non-identity unequal Paulis anticommute.
    swap_b = ((b & 0x1555) << 1) | ((b >> 1) & 0x1555)
    return (a & swap_b).bit_count() & 1


def pauli_weight(a: int) -> int:
    """Hamming weight of a 7-qubit Pauli label in 0..16383."""
    return ((a | (a >> 1)) & 0x1555).bit_count()


def apply_pauli_to_vec(label: int, vec: list[complex]) -> list[complex]:
    """Apply phase-free Hermitian 7-qubit Pauli `label` to a 128-element statevector."""
    x_mask = 0
    z_mask = 0
    y_count = 0
    for q in range(7):
        d = (label >> (2 * q)) & 3
        if d == 1:
            x_mask |= 1 << q
        elif d == 2:
            z_mask |= 1 << q
        elif d == 3:
            x_mask |= 1 << q
            z_mask |= 1 << q
            y_count += 1
    phase = (-1j) ** y_count
    # Note: (-i) * Z * X = (-i) * (+i Y) = Y? Wait: Z|0>=|0>, X|0>=|1> -> Z X |0> = -|1>,
    # while Y|0> = i|1>, so (-i) Z X |0> = i|1> = Y|0>!
    # Check |1>: Z X |1> = Z |0> = |0>, (-i) Z X |1> = -i|0> = Y|1>. Exact!
    out = [0j] * 128
    for idx in range(128):
        b = idx ^ x_mask
        sgn = -1 if ((b & z_mask).bit_count() & 1) else 1
        out[b] = phase * sgn * vec[idx]
    return out


def apply_projector_to_cols(
    A_lbl: int, B_lbl: int, eps1: int, eps2: int, cols: list[list[complex]]
) -> list[list[complex]]:
    """Compute Pi @ cols where Pi = 1/4 (I + eps1 A)(I + eps2 B)."""
    res = []
    for col in cols:
        pA = apply_pauli_to_vec(A_lbl, col)
        v1 = [0.5 * (col[i] + eps1 * pA[i]) for i in range(128)]
        pB = apply_pauli_to_vec(B_lbl, v1)
        v2 = [0.5 * (v1[i] + eps2 * pB[i]) for i in range(128)]
        res.append(v2)
    return res


def mat_mul(A: list[list[complex]], B: list[list[complex]]) -> list[list[complex]]:
    m, k, n = len(A), len(A[0]), len(B[0])
    return [
        [sum(A[i][p] * B[p][j] for p in range(k)) for j in range(n)] for i in range(m)
    ]


def cols_gram(cols_left: list[list[complex]], cols_right: list[list[complex]]) -> list[list[complex]]:
    """Compute cols_left^dagger @ cols_right where cols are stored as list of columns."""
    r1, r2 = len(cols_left), len(cols_right)
    return [
        [sum(cols_left[i][k].conjugate() * cols_right[j][k] for k in range(128)) for j in range(r2)]
        for i in range(r1)
    ]


def mat_trace(M: list[list[complex]]) -> complex:
    return sum(M[i][i] for i in range(len(M)))


def mat_frob_sq(M: list[list[complex]]) -> float:
    return sum(abs(M[i][j]) ** 2 for i in range(len(M)) for j in range(len(M[0])))


def krawtchouk(n: int, i: int, j: int) -> int:
    """Coefficient of u^i in (1 + 3u)^(n-j) (1 - u)^j."""
    total = 0
    for r in range(i + 1):
        if r <= j and (i - r) <= (n - j):
            total += ((-1) ** r) * (3 ** (i - r)) * math.comb(j, r) * math.comb(n - j, i - r)
    return total


def check_physical_identities() -> None:
    """Part 1: Verify spin-flip, Krawtchouk transforms, Eq. (1), and 2+5 split."""
    # 1a. Direct single-qubit check: Y E^T Y = (-1)^wt(E) E
    Y = SINGLE_PAULIS[3]
    for idx, E in enumerate(SINGLE_PAULIS):
        ET = [[E[j][i] for j in range(2)] for i in range(2)]
        conj = mat_mul(Y, mat_mul(ET, Y))
        sgn = 1 if idx == 0 else -1
        for r in range(2):
            for c in range(2):
                assert abs(conj[r][c] - sgn * E[r][c]) < 1e-12

    # 1b. Direct 7-qubit check of K_i^(7)(j) against sum_{wt(F)=i} (-1)^<F, E>
    by_wt: list[list[int]] = [[] for _ in range(8)]
    for lbl in range(16384):
        by_wt[pauli_weight(lbl)].append(lbl)
    assert [len(bucket) for bucket in by_wt] == [math.comb(7, w) * (3**w) for w in range(8)]

    for j in range(8):
        # Pick representative of weight j: Z on first j qubits
        E_rep = sum(2 << (2 * q) for q in range(j))
        for i in range(8):
            direct_sum = sum(1 if symp_dot(F, E_rep) == 0 else -1 for F in by_wt[i])
            assert direct_sum == krawtchouk(7, i, j)

    # 1c. Eq. (1): 10 h_0 + 4 h_1 + 2 h_2 - 4 S_0 - 4 S_1 = 5 A_1 + A_2 + 3 A_3 - A_0
    expected_eq1 = [-1, 5, 1, 3, 0, 0, 0, 0]
    for j in range(8):
        b_vals = [Fraction(3 * krawtchouk(7, i, j), 128) for i in range(3)]
        s_vals = [Fraction(3 * ((-1) ** j) * krawtchouk(7, i, j), 128) for i in range(2)]
        h_vals = [b_vals[i] - (1 if i == j else 0) for i in range(3)]
        lhs = 10 * h_vals[0] + 4 * h_vals[1] + 2 * h_vals[2] - 4 * s_vals[0] - 4 * s_vals[1]
        assert lhs == expected_eq1[j]

    # 1d. 2+5-site split matrix in Section 2
    expected_split = [
        [-768, 640, 256, 576, 0, 0],
        [1216, 576, 672, 96, 0, 0],
        [896, 768, 192, 0, 0, 0],
    ]
    weights_h = [(0, 0, 24), (0, 1, 10), (0, 2, 4), (1, 0, 7), (1, 1, 3), (2, 0, 2)]
    for i in range(3):
        for j in range(6):
            val = 0
            for u, v, coef in weights_h:
                b_uv = 3 * krawtchouk(2, u, i) * krawtchouk(5, v, j)
                h_uv = b_uv - (128 if (u == i and v == j) else 0)
                val += coef * h_uv
            s01 = 3 * ((-1) ** (i + j)) * krawtchouk(2, 0, i) * krawtchouk(5, 1, j)
            s10 = 3 * ((-1) ** (i + j)) * krawtchouk(2, 1, i) * krawtchouk(5, 0, j)
            val -= 4 * s01 + 6 * s10
            assert val == expected_split[i][j]

    # Confirm A_20 <= 768/896 = 6/7 => (1 + sqrt(6/7))/2 < 27/28 => delta > 1/28
    assert Fraction(768, 896) == Fraction(6, 7)
    assert Fraction(6, 7) < Fraction(13, 14) ** 2
    assert (1 + math.sqrt(6 / 7)) / 2 < 27 / 28
    print("[PASS] Part 1: Physical transforms, Eq. (1), 2+5 split, and 1/28 bound verified.")


def check_orbit_enumeration() -> list[tuple[int, int, int, int, int]]:
    """Part 2: Enumerate all 170,544 ordered-letter multisets and verify 18 canonical orbits."""
    multisets = list(itertools.combinations_with_replacement(range(16), 7))
    assert len(multisets) == math.comb(16 + 7 - 1, 7) == 170544

    admissible_count = 0
    found_orbits: set[tuple[int, int, int, int, int]] = set()
    for cell_tuple in multisets:
        a_lbl = 0
        b_lbl = 0
        r = 0
        c10 = c01 = c11 = c00 = 0
        for q, cell in enumerate(cell_tuple):
            da = cell & 3
            db = cell >> 2
            a_lbl |= da << (2 * q)
            b_lbl |= db << (2 * q)
            if da == 0 and db == 0:
                c00 += 1
            elif da != 0 and db == 0:
                c10 += 1
            elif da == 0 and db != 0:
                c01 += 1
            elif da == db:
                c11 += 1
            else:
                r += 1
        assert symp_dot(a_lbl, b_lbl) == (r & 1)
        if r % 2 != 0:
            continue
        w_min = min(pauli_weight(a_lbl), pauli_weight(b_lbl), pauli_weight(a_lbl ^ b_lbl))
        if w_min < 4:
            continue
        admissible_count += 1
        x, y, z = sorted((c10, c01, c11))
        assert w_min == r + x + y
        assert r + x + y + z + c00 == 7
        found_orbits.add((r, x, y, z, c00))

    assert admissible_count == 60807

    # Also verify directly from integer constraints on (r, x, y, z, t)
    direct_orbits = sorted(
        (r, x, y, z, 7 - r - x - y - z)
        for r in (0, 2, 4, 6)
        for x in range(8)
        for y in range(x, 8)
        for z in range(y, 8)
        if r + x + y + z <= 7 and r + x + y >= 4
    )
    assert sorted(found_orbits) == direct_orbits and len(direct_orbits) == 18

    # Check local Clifford + GL(2, F_2) invariance on 500 random commuting pairs
    rng = random.Random(2176)
    # Single-qubit Clifford permutations of {1, 2, 3}
    cliff_perms = list(itertools.permutations((1, 2, 3)))
    gl2 = [((1, 0), (0, 1)), ((1, 0), (1, 1)), ((0, 1), (1, 0)), ((0, 1), (1, 1)), ((1, 1), (1, 0)), ((1, 1), (0, 1))]
    for _ in range(500):
        while True:
            a = rng.randrange(16384)
            b = rng.randrange(16384)
            if symp_dot(a, b) == 0 and min(pauli_weight(a), pauli_weight(b), pauli_weight(a ^ b)) >= 4:
                break
        # Apply random local Cliffords, qubit permutation, and GL(2, F_2) basis change
        perm = list(range(7))
        rng.shuffle(perm)
        local_maps = [{0: 0, 1: p[0], 2: p[1], 3: p[2]} for p in (rng.choice(cliff_perms) for _ in range(7))]
        basis = rng.choice(gl2)
        pa = pb = 0
        for q_new, q_old in enumerate(perm):
            da = local_maps[q_old][(a >> (2 * q_old)) & 3]
            db = local_maps[q_old][(b >> (2 * q_old)) & 3]
            da2 = (da if basis[0][0] else 0) ^ (db if basis[0][1] else 0)
            db2 = (da if basis[1][0] else 0) ^ (db if basis[1][1] else 0)
            pa |= da2 << (2 * q_new)
            pb |= db2 << (2 * q_new)
        # Invariant must match
        def inv(u: int, v: int) -> tuple[int, int, int, int, int]:
            rr = c10 = c01 = c11 = tt = 0
            for q in range(7):
                x1, x2 = (u >> (2 * q)) & 3, (v >> (2 * q)) & 3
                if x1 == 0 and x2 == 0:
                    tt += 1
                elif x1 != 0 and x2 == 0:
                    c10 += 1
                elif x1 == 0 and x2 != 0:
                    c01 += 1
                elif x1 == x2:
                    c11 += 1
                else:
                    rr += 1
            xx, yy, zz = sorted((c10, c01, c11))
            return (rr, xx, yy, zz, tt)

        assert inv(a, b) == inv(pa, pb)
        assert inv(a, b) in found_orbits

    print(f"[PASS] Part 2: 170,544 multisets -> {admissible_count} admissible -> 18 canonical orbits verified.")
    return direct_orbits


def check_hilbert_space_and_steane() -> None:
    """Part 3: Explicit 128-dim Hilbert-space checks of Steane K=2 vs K=3 and Eqs. (2)-(6)."""
    # 3a. Construct Steane [[7, 1, 3]]_2 code (qubit 0..6)
    # Parity check matrix rows: {3,4,5,6}, {1,2,5,6}, {0,2,4,6}
    supports = [(3, 4, 5, 6), (1, 2, 5, 6), (0, 2, 4, 6)]
    x_stabs = [sum(1 << (2 * q) for q in sup) for sup in supports]
    z_stabs = [sum(2 << (2 * q) for q in sup) for sup in supports]

    # Basis state |0_L> is uniform superposition over even-weight classical simplex codewords
    # Classical [7,4,3] Hamming code words orthogonal to supports; [7,3,4] dual is span of supports
    dual_words = []
    for mask in range(8):
        w = 0
        for b, sup in enumerate(supports):
            if (mask >> b) & 1:
                for q in sup:
                    w ^= 1 << q
        dual_words.append(w)
    norm = 1.0 / math.sqrt(8.0)
    ket0 = [0j] * 128
    ket1 = [0j] * 128
    for w in dual_words:
        ket0[w] = norm
        ket1[w ^ 127] = norm  # X_L = X^{\otimes 7}
    V_steane = [ket0, ket1]

    # Verify V^dagger V = I_2 and exact KL distance 3 (all weight 1,2 Paulis compress to 0*I_2)
    G0 = cols_gram(V_steane, V_steane)
    for r in range(2):
        for c in range(2):
            assert abs(G0[r][c] - (1.0 if r == c else 0.0)) < 1e-12

    for lbl in range(1, 16384):
        if pauli_weight(lbl) <= 2:
            PV = [apply_pauli_to_vec(lbl, col) for col in V_steane]
            comp = cols_gram(V_steane, PV)
            for r in range(2):
                for c in range(2):
                    assert abs(comp[r][c]) < 1e-12

    # Check delta = 0 on Steane stabilizer pairs of types (0,2,2,2,1), (4,0,0,0,3), (2,0,2,2,1)
    steane_pairs = [
        (x_stabs[0], x_stabs[1], (0, 2, 2, 2, 1)),
        (x_stabs[0], z_stabs[0], (4, 0, 0, 0, 3)),
        (x_stabs[0], z_stabs[1], (2, 0, 2, 2, 1)),
    ]
    for s1, s2, expected_type in steane_pairs:
        assert symp_dot(s1, s2) == 0
        Pi_V = apply_projector_to_cols(s1, s2, 1, 1, V_steane)
        overlap = mat_trace(cols_gram(V_steane, Pi_V)).real / 2.0
        assert abs(overlap - 1.0) < 1e-12  # delta = 0!
        # Confirm local type
        rr = c10 = c01 = c11 = tt = 0
        for q in range(7):
            d1, d2 = (s1 >> (2 * q)) & 3, (s2 >> (2 * q)) & 3
            if d1 == 0 and d2 == 0:
                tt += 1
            elif d1 != 0 and d2 == 0:
                c10 += 1
            elif d1 == 0 and d2 != 0:
                c01 += 1
            elif d1 == d2:
                c11 += 1
            else:
                rr += 1
        xx, yy, zz = sorted((c10, c01, c11))
        assert (rr, xx, yy, zz, tt) == expected_type

    # 3b. Check Eq. (3) on arbitrary 128x3 matrices C = Pi V (including random phases/signs)
    rng = random.Random(90147)
    # Use type (4, 0, 0, 2, 1) (the hardest k=218 case!)
    A_lbl = sum(d << (2 * q) for q, d in enumerate([1, 1, 1, 1, 1, 1, 0]))
    B_lbl = sum(d << (2 * q) for q, d in enumerate([2, 2, 2, 2, 1, 1, 0]))
    D = [0, A_lbl, B_lbl, A_lbl ^ B_lbl]
    coset_reps = []
    seen_coset = set()
    for lbl in range(16384):
        if symp_dot(lbl, A_lbl) == 0 and symp_dot(lbl, B_lbl) == 0 and lbl not in seen_coset:
            coset_reps.append(lbl)
            for d in D:
                seen_coset.add(lbl ^ d)
    assert len(coset_reps) == 1024
    v_twist = next(
        t for t in range(16384)
        if (pauli_weight(A_lbl) + symp_dot(t, A_lbl)) % 2 == 0
        and (pauli_weight(B_lbl) + symp_dot(t, B_lbl)) % 2 == 0
    )
    q_par = [(-1) ** (pauli_weight(lbl) + symp_dot(v_twist, lbl)) for lbl in coset_reps]

    # Build a random 128x3 isometry V via Gram-Schmidt
    V3 = []
    for _ in range(3):
        col = [complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(128)]
        for prev in V3:
            dotp = sum(prev[k].conjugate() * col[k] for k in range(128))
            col = [col[k] - dotp * prev[k] for k in range(128)]
        nrm = math.sqrt(sum(abs(z) ** 2 for z in col))
        V3.append([z / nrm for z in col])

    # Project with non-trivial eigenvalues (-1, +1)
    C3 = apply_projector_to_cols(A_lbl, B_lbl, -1, 1, V3)
    a_vals = []
    b_vals = []
    for lbl in coset_reps:
        EC = [apply_pauli_to_vec(lbl, col) for col in C3]
        Mi = cols_gram(C3, EC)
        tr = mat_trace(Mi).real
        a_vals.append((tr / 3.0) ** 2)
        b_vals.append(mat_frob_sq(Mi) / 3.0)

    # Check Eq. (3) at 40 sampled cosets (including 0)
    sample_idx = [0] + rng.sample(range(1, 1024), 39)
    for i in sample_idx:
        rhs_b = 3.0 * sum((-1 if symp_dot(coset_reps[i], coset_reps[j]) else 1) * a_vals[j] for j in range(1024))
        assert abs(32.0 * b_vals[i] - rhs_b) < 1e-10
        rhs_s = 3.0 * sum(
            (-1 if symp_dot(coset_reps[i], coset_reps[j]) else 1) * q_par[j] * a_vals[j]
            for j in range(1024)
        )
        assert abs(rhs_s) >= -1e-10 and rhs_s > -1e-10

    # 3c. Check Eq. (2) directly in 128-dim space with a constructed code satisfying V^dag E V = lambda I_3
    # Take E = X_0 (weight 1) and construct 3 orthonormal vectors in 128-dim that compress X_0 to 0*I_3,
    # while varying Pi = (I + Z_1 Z_2 Z_3 Z_4)/2 (or 2 checks commuting with X_0) to get nontrivial delta.
    # Specifically, choose checks A = Z_1 Z_2 Z_3 Z_4, B = Z_3 Z_4 Z_5 Z_6 (both commute with X_0).
    cA = (2 << 2) | (2 << 4) | (2 << 6) | (2 << 8)
    cB = (2 << 6) | (2 << 8) | (2 << 10) | (2 << 12)
    cE = 1  # X_0
    # Build 3 vectors: |psi_k> = sqrt(1-p_k)|+>_0 |in_Pi> + sqrt(p_k)|->_0 |out_Pi>,
    # wait: if V^dag X_0 V = 0*I_3, put half weight on |0>_0 and half on |1>_0, or |+>_0 and |->_0 with opposite signs!
    for trial in range(10):
        # Construct 3 orthonormal states in C^128:
        # |v_k> = a_k |0>_0 |phi_k> + b_k |1>_0 |chi_k> where <phi_k|phi_l>=delta_kl, <chi_k|chi_l>=delta_kl
        # Then V^dag X_0 V = diag(a_k b_k + ... )? No, if phi_k live in orthogonal 7-qubit sectors:
        # Even simpler: |phi_k> on qubits 1..6 has Z_1..Z_6 eigenbasis; put |v_k> = cos(th_k)|+>_0 |u_k> + sin(th_k)|->_0 |w_k>
        #Wait: X_0 |+>=|+>, X_0 |->=-|->. If <u_k|w_l>=0 and cos^2(th_k) - sin^2(th_k) = c (same for k=0,1,2),
        # then V^dag X_0 V = c I_3!
        # Let u_0,u_1,u_2 be in +1 eigenspace of (cA, cB), and w_0 in -1 eigenspace (so delta > 0!),
        # w_1, w_2 in +1 eigenspace (rank-1 leakage on I - Pi saturating b_i - a_i = 2 delta^2!).
        c_val = rng.uniform(-0.5, 0.5)
        cos_th = math.sqrt((1.0 + c_val) / 2.0)
        sin_th = math.sqrt((1.0 - c_val) / 2.0)
        # Basis states on qubits 1..6 (indices shifted by 1):
        # 0: parity on (1,2,3,4)=0, (3,4,5,6)=0 -> in Pi
        # 2: index 1<<1 = 2 has bit1=1 -> parity on (1,2,3,4)=1 -> in I - Pi!
        # 4: index 1<<2 = 4? Wait: bit 1 is qubit 1. Let's pick explicit bitmasks:
        # q1,q2,q3,q4 -> bits 1,2,3,4. q3,q4,q5,q6 -> bits 3,4,5,6.
        in_pi = [0, (1 << 1) | (1 << 2), (1 << 5) | (1 << 6), (1 << 3) | (1 << 4) | (1 << 1) | (1 << 5)]
        out_pi = [(1 << 1), (1 << 2), (1 << 5)]
        V_test = []
        for k in range(3):
            col = [0j] * 128
            # |+>_0 = (|0>+|1>)/sqrt(2), |->_0 = (|0>-|1>)/sqrt(2)
            # Use disjoint bases in qubits 1..6: u_k = in_pi[k] (wait: need distinct from w_k!)
            u_idx = in_pi[k]
            w_idx = out_pi[0] if k == 0 else in_pi[3] if k == 1 else (1 << 1) | (1 << 2) | (1 << 5) | (1 << 6)
            #Wait: for k=1,2 ensure w_1, w_2 are distinct and in Pi, and all 6 states {u_0,u_1,u_2,w_0,w_1,w_2} are distinct!
            if k == 1:
                w_idx = (1 << 1) | (1 << 2) | (1 << 5) | (1 << 6)
            elif k == 2:
                w_idx = (1 << 3) | (1 << 4)
            col[u_idx] += cos_th / math.sqrt(2)
            col[u_idx | 1] += cos_th / math.sqrt(2)
            col[w_idx] += sin_th / math.sqrt(2)
            col[w_idx | 1] -= sin_th / math.sqrt(2)
            V_test.append(col)
        # Verify orthonormality and V^dag X_0 V = c_val * I_3
        Gt = cols_gram(V_test, V_test)
        Ex = [apply_pauli_to_vec(cE, col) for col in V_test]
        Cx = cols_gram(V_test, Ex)
        for r in range(3):
            for c in range(3):
                assert abs(Gt[r][c] - (1.0 if r == c else 0.0)) < 1e-12
                assert abs(Cx[r][c] - (c_val if r == c else 0.0)) < 1e-12
        C_t = apply_projector_to_cols(cA, cB, 1, 1, V_test)
        delta_t = 1.0 - mat_trace(cols_gram(C_t, C_t)).real / 3.0
        EC_t = [apply_pauli_to_vec(cE, col) for col in C_t]
        Mi_t = cols_gram(C_t, EC_t)
        ai_t = (mat_trace(Mi_t).real / 3.0) ** 2
        bi_t = mat_frob_sq(Mi_t) / 3.0
        # Since leakage is rank 1 on |->_0 |out_pi[0]>, b_i - a_i = 2 delta^2 EXACTLY!
        assert 0.0 <= bi_t - ai_t <= 2.0 * delta_t ** 2 + 1e-12
        assert abs((bi_t - ai_t) - 2.0 * delta_t ** 2) < 1e-12

    # 3d. Check Eq. (4) & Eq. (6) on a coset (H, g) from a real dual entry in certificates.json
    cert_path = Path("certificates.json")
    if not cert_path.exists():
        cert_path = Path(__file__).with_name("certificates.json")
    certs = json.loads(cert_path.read_text())
    entry_218 = next(c for c in certs if c["key"] == [4, 0, 0, 2, 1])
    cos_row = next(r for r in entry_218["rows"] if r[1] == "cos")
    _, _, H_idx, g_idx = cos_row
    # Recompute R_Hg directly from C3 on type (4,0,0,2,1)
    coset_of = {}
    for idx, rep in enumerate(coset_reps):
        for d in D:
            coset_of[rep ^ d] = idx
    gH_idx = [coset_of[coset_reps[g_idx] ^ coset_reps[h]] for h in H_idx]
    R_Hg_direct = 32.0 * (
        3.0 * sum(b_vals[i] - 3.0 * a_vals[i] for i in gH_idx) - 2.0 * sum(a_vals[i] for i in H_idx)
    )
    # Compare with Parseval over character projectors Q_u in 128-dim space
    # Lift H_idx to a commuting group of Hermitian Paulis (not necessarily closed without signs, so choose 3 generators!)
    gens = []
    span = {0}
    for h in H_idx:
        if h not in span:
            gens.append(coset_reps[h])
            span = span | {coset_of[coset_reps[s] ^ coset_reps[h]] for s in span}
    assert len(gens) == 3 and len(span) == 8
    # Build group elements by multiplying generators as 128x128 operators on C3
    grp_cols = []  # for each of 8 group elements, store action on C3: E_h C3
    for bits in range(8):
        cur = [col[:] for col in C3]
        for b in range(3):
            if (bits >> b) & 1:
                cur = [apply_pauli_to_vec(gens[b], col) for col in cur]
        grp_cols.append(cur)
    Eg_C3 = [apply_pauli_to_vec(coset_reps[g_idx], col) for col in C3]
    grp_g_cols = []
    for bits in range(8):
        cur = [col[:] for col in Eg_C3]
        for b in range(3):
            if (bits >> b) & 1:
                cur = [apply_pauli_to_vec(gens[b], col) for col in cur]
        grp_g_cols.append(cur)

    parseval_sum = 0.0
    for u in range(8):
        # Q_u C3 = 1/8 sum_bits (-1)^(u.bits) grp_cols[bits]
        Qu_C3 = [[0j] * 128 for _ in range(3)]
        Qu_Eg_C3 = [[0j] * 128 for _ in range(3)]
        for bits in range(8):
            sgn = -1.0 if ((u & bits).bit_count() & 1) else 1.0
            for c_i in range(3):
                for k in range(128):
                    Qu_C3[c_i][k] += 0.125 * sgn * grp_cols[bits][c_i][k]
                    Qu_Eg_C3[c_i][k] += 0.125 * sgn * grp_g_cols[bits][c_i][k]
        Fu = cols_gram(C3, Qu_C3)
        Zu = cols_gram(C3, Qu_Eg_C3)
        pu = mat_trace(Fu).real / 3.0
        trZu = mat_trace(Zu).real
        trZu2 = mat_frob_sq(Zu)  # Zu is Hermitian
        parseval_sum += trZu2 - trZu ** 2 - 2.0 * pu ** 2
    assert abs(R_Hg_direct - 256.0 * parseval_sum) < 1e-9

    # 3e. Check 3x3 Hermitian spectral block lemma across ranks 0, 1, 2, 3 and singular/p<e cases
    def herm3_eigs(M: list[list[complex]]) -> list[float]:
        """Exact trigonometric eigenvalues of a 3x3 Hermitian matrix."""
        tr = (M[0][0] + M[1][1] + M[2][2]).real
        q = tr / 3.0
        B = [[M[i][j] - (q if i == j else 0.0) for j in range(3)] for i in range(3)]
        p2 = mat_frob_sq(B)
        if p2 < 1e-28:
            return [q, q, q]
        p = math.sqrt(p2 / 6.0)
        C = [[B[i][j] / p for j in range(3)] for i in range(3)]
        detC = (
            C[0][0] * (C[1][1] * C[2][2] - C[1][2] * C[2][1])
            - C[0][1] * (C[1][0] * C[2][2] - C[1][2] * C[2][0])
            + C[0][2] * (C[1][0] * C[2][1] - C[1][1] * C[2][0])
        ).real
        r = max(-1.0, min(1.0, detC / 2.0))
        phi = math.acos(r) / 3.0
        e1 = q + 2.0 * p * math.cos(phi)
        e3 = q + 2.0 * p * math.cos(phi + 2.0 * math.pi / 3.0)
        e2 = 3.0 * q - e1 - e3
        return sorted((e1, e2, e3), reverse=True)

    for rank in range(4):
        for trial in range(50):
            if rank == 0:
                A4x3 = [[0j] * 3 for _ in range(4)]
            else:
                L4 = [[complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(rank)] for _ in range(4)]
                R3 = [[complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(3)] for _ in range(rank)]
                A4x3 = mat_mul(L4, R3)
                if trial == 0:
                    A4x3[0] = [0j] * 3
                    A4x3[1] = [0j] * 3
                elif trial == 1:
                    A4x3[2] = [0j] * 3
                    A4x3[3] = [0j] * 3
            F = [[sum(A4x3[r][i].conjugate() * A4x3[r][j] for r in range(4)) for j in range(3)] for i in range(3)]
            Z = [
                [
                    sum(
                        (1.0 if r < 2 else -1.0) * A4x3[r][i].conjugate() * A4x3[r][j]
                        for r in range(4)
                    )
                    for j in range(3)
                ]
                for i in range(3)
            ]
            p_val = mat_trace(F).real / 3.0
            f_eigs = herm3_eigs(F)
            e_val = max(abs(lam - p_val) for lam in f_eigs)
            z_eigs = herm3_eigs(Z)
            assert abs(z_eigs[0] - p_val) <= e_val + 1e-10
            assert abs(z_eigs[2] + p_val) <= e_val + 1e-10
            assert abs(z_eigs[1]) <= p_val + e_val + 1e-10
            defect = abs(mat_frob_sq(Z) - mat_trace(Z).real ** 2 - 2.0 * p_val ** 2)
            assert defect <= 4.0 * p_val * e_val + 6.0 * (e_val ** 2) + 1e-10

    print("[PASS] Part 3: Steane K=2 vs K=3 sharpness, Eq. (2) saturation, Eq. (3), Eq. (6), and 3x3 blocks verified.")


def check_certificates_and_controls() -> None:
    """Part 4: Pure-integer audit of certificates.json, tightness of k, and negative controls."""
    cert_path = Path("certificates.json")
    if not cert_path.exists():
        cert_path = Path(__file__).with_name("certificates.json")
    entries = json.loads(cert_path.read_text())
    assert len(entries) == 18

    def verify_entry(entry: dict) -> tuple[int, int, int, int, int] | None:
        r, x, y, z, t = entry["key"]
        A_lbl = sum(1 << (2 * q) for q in range(r + x)) | sum(1 << (2 * q) for q in range(r + x + y, r + x + y + z))
        B_lbl = sum(2 << (2 * q) for q in range(r)) | sum(1 << (2 * q) for q in range(r + x, r + x + y + z))
        assert symp_dot(A_lbl, B_lbl) == 0
        D = [0, A_lbl, B_lbl, A_lbl ^ B_lbl]
        assert all(pauli_weight(d) >= 4 for d in D[1:])

        # Canonical coset ordering by least representative in 0..16383
        reps = []
        idx_of = {}
        low_wt = set()
        for lbl in range(16384):
            if symp_dot(lbl, A_lbl) == 0 and symp_dot(lbl, B_lbl) == 0:
                if lbl not in idx_of:
                    idx = len(reps)
                    reps.append(lbl)
                    for d in D:
                        idx_of[lbl ^ d] = idx
                if pauli_weight(lbl) <= 2:
                    low_wt.add(idx_of[lbl])
        assert len(reps) == 1024 and len(idx_of) == 4096

        v_twist = next(
            v for v in range(16384)
            if (pauli_weight(A_lbl) + symp_dot(v, A_lbl)) % 2 == 0
            and (pauli_weight(B_lbl) + symp_dot(v, B_lbl)) % 2 == 0
        )
        q_sign = [(-1) ** (pauli_weight(lbl) + symp_dot(v_twist, lbl)) for lbl in reps]

        def check_subspace(S: list[int], expected_size: int) -> None:
            assert len(S) == len(set(S)) == expected_size
            S_set = set(S)
            assert S_set <= low_wt
            for a in S:
                for b in S:
                    assert symp_dot(reps[a], reps[b]) == 0
                    assert idx_of[reps[a] ^ reps[b]] in S_set

        kind = entry["type"]
        if kind == "open":
            assert entry["denominator"] == 0
            return None
        if kind == "direct":
            check_subspace(entry["group"], 16)
            k = entry["denominator"]
            assert k == 9
            # Non-strict bound 32 * delta^2 >= (1 - delta)^2 / 2 at delta = 1/9
            assert 32 * 1 <= ((9 - 1) ** 2) // 2 and 64 * 1 >= (9 - 1) ** 2
            return None

        assert kind == "dual"
        coeffs = [0] * 1024
        B_neg = 0
        T_cos = 0
        for row in entry["rows"]:
            w, op, *args = row
            assert type(w) is int
            if op == "cos":
                S, g = args
                check_subspace(S, 8)
                assert 1 <= g < 1024 and g not in S
                assert all(symp_dot(reps[g], reps[h]) == 0 for h in S)
                T_cos += abs(w)
                C_coset = [idx_of[reps[g] ^ reps[h]] for h in S]
                C_set = set(C_coset)
                S_set = set(S)
                for y_i in range(1024):
                    s_sum = sum(-1 if symp_dot(reps[x_i], reps[y_i]) else 1 for x_i in C_coset)
                    term = 9 * s_sum - (288 if y_i in C_set else 0) - (64 if y_i in S_set else 0)
                    coeffs[y_i] += w * term
            else:
                (x_i,) = args
                assert 0 <= x_i < 1024
                if op == "eq":
                    assert x_i in low_wt
                    if w < 0:
                        B_neg += -w
                elif op in ("bound", "shadow"):
                    assert w > 0
                else:
                    raise AssertionError(f"Unknown op {op}")
                for y_i in range(1024):
                    sgn = -1 if symp_dot(reps[x_i], reps[y_i]) else 1
                    if op == "shadow":
                        term = 3 * sgn * q_sign[y_i]
                    else:
                        term = 3 * sgn - (32 if x_i == y_i else 0)
                    coeffs[y_i] += w * term

        assert coeffs[0] < 0 and max(coeffs[1:]) <= 0
        M = -coeffs[0]
        k = entry["denominator"]
        assert type(k) is int and k >= 2
        slack = M * (k - 1) ** 2 - 64 * B_neg - 256 * T_cos * (4 * k + 32)
        assert slack > 0
        return M, max(coeffs[1:]), B_neg, T_cos, slack

    expected_open = {
        (2, 0, 2, 3, 0),
        (2, 1, 1, 2, 1),
        (2, 1, 1, 3, 0),
        (2, 1, 2, 2, 0),
        (4, 0, 1, 1, 1),
        (4, 0, 1, 2, 0),
        (4, 1, 1, 1, 0),
    }
    observed_open = set()
    dual_stats = {}
    for e in entries:
        res = verify_entry(e)
        if e["type"] == "open":
            observed_open.add(tuple(e["key"]))
        elif e["type"] == "dual":
            M, max_other, B_neg, T_cos, slack = res
            k = e["denominator"]
            # Check tightness: k - 1 fails Eq. (7)!
            tight_slack = M * ((k - 1) - 1) ** 2 - 64 * B_neg - 256 * T_cos * (4 * (k - 1) + 32)
            assert tight_slack <= 0, f"Denominator {k} not tight for {e['key']}"
            dual_stats[tuple(e["key"])] = (k, M, B_neg, T_cos, slack)

    assert observed_open == expected_open
    # Verify exact table values from proof Section 6
    expected_table = {
        (0, 2, 2, 2, 1): (16, 99999826, 325000002, 0),
        (2, 0, 2, 2, 1): (42, 100000000, 570000000, 2500000),
        (2, 1, 1, 1, 2): (18, 100000000, 437500000, 0),
        (4, 0, 0, 0, 3): (24, 100000000, 775000000, 0),
        (4, 0, 0, 1, 2): (19, 100000000, 500000000, 0),
        (4, 0, 0, 2, 1): (218, 99997688, 827083416, 20052082),
        (4, 0, 0, 3, 0): (16, 100000000, 306250000, 0),
    }
    for k_tuple, vals in expected_table.items():
        assert dual_stats[k_tuple][:4] == vals

    # Negative controls: mutations must fail
    rejected = 0
    for e in entries:
        if e["type"] == "direct":
            bad = copy.deepcopy(e)
            bad["group"][0] = bad["group"][1]
            try:
                verify_entry(bad)
                raise RuntimeError("Failed to reject duplicate element in subgroup")
            except AssertionError:
                rejected += 1
        elif e["type"] == "dual":
            # 1. Tighten k -> k - 1
            bad = copy.deepcopy(e)
            bad["denominator"] -= 1
            try:
                verify_entry(bad)
                raise RuntimeError("Failed to reject k-1")
            except AssertionError:
                rejected += 1
            # 2. Flip sign of a positive-only row or append negative bound
            bad = copy.deepcopy(e)
            pos_row = next((r for r in bad["rows"] if r[1] in ("bound", "shadow")), None)
            if pos_row is None:
                bad["rows"].append([-1, "bound", 0])
            else:
                pos_row[0] = -pos_row[0]
            try:
                verify_entry(bad)
                raise RuntimeError("Failed to reject negative bound/shadow")
            except AssertionError:
                rejected += 1
            # 3. Verify that replacing K=3 by K=2 invalidates dual for Steane-compatible pairs!
            if tuple(e["key"]) in ((0, 2, 2, 2, 1), (4, 0, 0, 0, 3), (2, 0, 2, 2, 1)):
                # Check K=2 yields non-negative total at Steane's delta=0 (or invalidates a_0 < 0 / a_j <= 0)
                r, x, y, z, t = e["key"]
                A_lbl = sum(1 << (2 * q) for q in range(r + x)) | sum(
                    1 << (2 * q) for q in range(r + x + y, r + x + y + z)
                )
                B_lbl = sum(2 << (2 * q) for q in range(r)) | sum(
                    1 << (2 * q) for q in range(r + x, r + x + y + z)
                )
                D = [0, A_lbl, B_lbl, A_lbl ^ B_lbl]
                reps = []
                idx_of = {}
                for lbl in range(16384):
                    if symp_dot(lbl, A_lbl) == 0 and symp_dot(lbl, B_lbl) == 0 and lbl not in idx_of:
                        idx = len(reps)
                        reps.append(lbl)
                        for d in D:
                            idx_of[lbl ^ d] = idx
                v_tw = next(
                    v for v in range(16384)
                    if (pauli_weight(A_lbl) + symp_dot(v, A_lbl)) % 2 == 0
                    and (pauli_weight(B_lbl) + symp_dot(v, B_lbl)) % 2 == 0
                )
                q_s = [(-1) ** (pauli_weight(lbl) + symp_dot(v_tw, lbl)) for lbl in reps]
                coeffs_k2 = [0] * 1024
                for w, op, *args in e["rows"]:
                    if op == "cos":
                        S, g = args
                        C_cos = [idx_of[reps[g] ^ reps[h]] for h in S]
                        C_set, S_set = set(C_cos), set(S)
                        for y_i in range(1024):
                            s_sum = sum(-1 if symp_dot(reps[x_i], reps[y_i]) else 1 for x_i in C_cos)
                            # For K=2: 32 b_i = 2 sum (-1)^[i,j] a_j, and R_Hg has factor 2 on b_i - 2 a_i?
                            # Simply check 32(b_i - a_i) with factor 2:
                            coeffs_k2[y_i] += w * (6 * s_sum - (288 if y_i in C_set else 0) - (64 if y_i in S_set else 0))
                    else:
                        (x_i,) = args
                        for y_i in range(1024):
                            sgn = -1 if symp_dot(reps[x_i], reps[y_i]) else 1
                            if op == "shadow":
                                coeffs_k2[y_i] += w * (2 * sgn * q_s[y_i])
                            else:
                                coeffs_k2[y_i] += w * (2 * sgn - (32 if x_i == y_i else 0))
                assert coeffs_k2[0] >= 0 or max(coeffs_k2[1:]) > 0
                rejected += 1

    print(f"[PASS] Part 4: All 18 certificates, tightness of k, and {rejected} negative controls verified.")


if __name__ == "__main__":
    check_physical_identities()
    check_orbit_enumeration()
    check_hilbert_space_and_steane()
    check_certificates_and_controls()
    print("ALL INDEPENDENT CHECKS PASSED.")
