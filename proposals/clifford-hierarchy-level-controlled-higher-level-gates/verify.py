#!/usr/bin/env python3
"""Deterministic calibration and verification suite for QIQCOP op_e432fc5ff73e63be:
Highest Clifford-hierarchy level L(n, k, m) of controlled gates CU with
higher-level targets U in C_k(n) and Pauli periodicity m(U) = m.

Pure Python 3 standard library. Deterministic, zero external dependencies.
"""

from __future__ import annotations

import argparse
import cmath
import json
import math
import sys
import time
from typing import Dict, List, Optional, Sequence, Tuple

Matrix = List[List[complex]]
TOL = 1e-10
SQRT1_2 = math.sqrt(0.5)


# ---------------------------------------------------------------------------
# Basic complex matrix algebra (pure stdlib)
# ---------------------------------------------------------------------------

def mat_eye(dim: int) -> Matrix:
    return [[1.0 + 0.0j if i == j else 0.0j for j in range(dim)] for i in range(dim)]


def mat_mul(A: Matrix, B: Matrix) -> Matrix:
    n = len(A)
    m = len(B[0])
    k = len(B)
    Bt = [[B[r][c] for r in range(k)] for c in range(m)]
    out: Matrix = [[0.0j] * m for _ in range(n)]
    for i in range(n):
        Ai = A[i]
        oi = out[i]
        for j in range(m):
            Bj = Bt[j]
            s = 0.0j
            for t in range(k):
                a = Ai[t]
                if a != 0.0j:
                    b = Bj[t]
                    if b != 0.0j:
                        s += a * b
            oi[j] = s
    return out


def mat_dag(A: Matrix) -> Matrix:
    n = len(A)
    m = len(A[0])
    return [[A[r][c].conjugate() for r in range(n)] for c in range(m)]


def mat_scale(c: complex, A: Matrix) -> Matrix:
    return [[c * x for x in row] for row in A]


def mat_kron(A: Matrix, B: Matrix) -> Matrix:
    ra, ca = len(A), len(A[0])
    rb, cb = len(B), len(B[0])
    out: Matrix = [[0.0j] * (ca * cb) for _ in range(ra * rb)]
    for i in range(ra):
        for j in range(ca):
            a = A[i][j]
            if a == 0.0j:
                continue
            r0 = i * rb
            c0 = j * cb
            for p in range(rb):
                Bp = B[p]
                op = out[r0 + p]
                for q in range(cb):
                    op[c0 + q] = a * Bp[q]
    return out


def mat_diff_max(A: Matrix, B: Matrix) -> float:
    return max(
        abs(A[i][j] - B[i][j])
        for i in range(len(A))
        for j in range(len(A[0]))
    )


def is_unitary(U: Matrix, tol: float = TOL) -> Tuple[bool, float]:
    dim = len(U)
    err = mat_diff_max(mat_mul(mat_dag(U), U), mat_eye(dim))
    return (err <= tol, err)


def controlled_gate(U: Matrix) -> Matrix:
    """CU = |0><0| tensor I + |1><1| tensor U on n+1 qubits."""
    dim = len(U)
    out: Matrix = [[0.0j] * (2 * dim) for _ in range(2 * dim)]
    for i in range(dim):
        out[i][i] = 1.0 + 0.0j
        for j in range(dim):
            out[dim + i][dim + j] = U[i][j]
    return out


def embed_single_qubit(G: Matrix, qubit: int, n: int) -> Matrix:
    """Embed 1-qubit gate G on 0-indexed qubit (MSB = qubit 0)."""
    I2 = mat_eye(2)
    M = [[1.0 + 0.0j]]
    for q in range(n):
        M = mat_kron(M, G if q == qubit else I2)
    return M


def two_qubit_controlled(G: Matrix, ctrl: int, tgt: int, n: int) -> Matrix:
    """Build controlled-G from ctrl to tgt on n qubits (MSB = qubit 0)."""
    dim = 1 << n
    out: Matrix = [[0.0j] * dim for _ in range(dim)]
    cbit = 1 << (n - 1 - ctrl)
    tbit = 1 << (n - 1 - tgt)
    for col in range(dim):
        if not (col & cbit):
            out[col][col] = 1.0 + 0.0j
        else:
            tb = 1 if (col & tbit) else 0
            col0 = col & ~tbit
            col1 = col | tbit
            out[col0][col] += G[0][tb]
            out[col1][col] += G[1][tb]
    return out


# Standard gates
I2: Matrix = [[1.0 + 0.0j, 0.0j], [0.0j, 1.0 + 0.0j]]
X_G: Matrix = [[0.0j, 1.0 + 0.0j], [1.0 + 0.0j, 0.0j]]
Y_G: Matrix = [[0.0j, -1.0j], [1.0j, 0.0j]]
Z_G: Matrix = [[1.0 + 0.0j, 0.0j], [0.0j, -1.0 + 0.0j]]
H_G: Matrix = [[SQRT1_2 + 0j, SQRT1_2 + 0j], [SQRT1_2 + 0j, -SQRT1_2 + 0j]]
S_G: Matrix = [[1.0 + 0.0j, 0.0j], [0.0j, 1.0j]]


def phase_gate(theta: float) -> Matrix:
    return [[1.0 + 0.0j, 0.0j], [0.0j, cmath.exp(1j * theta)]]


def multi_controlled_z(n: int) -> Matrix:
    """C^{n-1}Z on n qubits: flips sign of |11...1>."""
    dim = 1 << n
    M = mat_eye(dim)
    M[dim - 1][dim - 1] = -1.0 + 0.0j
    return M


# ---------------------------------------------------------------------------
# Strict Pauli group P_n (phases in {+1, -1, +i, -i}) and Clifford hierarchy
# ---------------------------------------------------------------------------

PAULI_PHASES = (1.0 + 0.0j, -1.0 + 0.0j, 1.0j, -1.0j)


def popcount(x: int) -> int:
    return x.bit_count()


def check_pauli(M: Matrix, n: int, tol: float = TOL) -> Tuple[bool, bool, Optional[complex], Optional[Tuple[int, int]]]:
    """Check if M = omega * P_{x,z} where P_{x,z} in {I,X,Y,Z}^{tensor n}.

    Returns (in_Pn_strict, in_Pn_up_to_phase, omega, (x, z)).
    Strict P_n requires omega in {+1, -1, +i, -i}.
    """
    dim = 1 << n
    # Find nonzero column x in row 0
    x = -1
    v = 0.0j
    row0 = M[0]
    for c in range(dim):
        if abs(row0[c]) > tol:
            if x != -1:
                return (False, False, None, None)
            x = c
            v = row0[c]
    if x == -1 or abs(abs(v) - 1.0) > tol:
        return (False, False, None, None)

    # Read z bits from single-bit rows r = 1 << b
    z = 0
    for b in range(n):
        r = 1 << b
        val = M[r][r ^ x]
        ratio = val / v
        if abs(ratio - 1.0) <= tol:
            pass
        elif abs(ratio + 1.0) <= tol:
            z |= r
        else:
            return (False, False, None, None)

    # Verify every entry of M matches v * (-1)^{popcount(r & z)} * delta_{c, r ^ x}
    for r in range(dim):
        expected_col = r ^ x
        expected_val = -v if (popcount(r & z) & 1) else v
        Mr = M[r]
        for c in range(dim):
            target = expected_val if c == expected_col else 0.0j
            if abs(Mr[c] - target) > tol:
                return (False, False, None, None)

    # Convert row-0 entry v of omega * P_{x,z} into omega:
    # Each Y position (bit in x & z) contributes (-i) to row 0, so omega = v * i^{popcount(x & z)}.
    y_cnt = popcount(x & z) & 3
    omega = v * (1.0j ** y_cnt)
    strict = any(abs(omega - ph) <= tol for ph in PAULI_PHASES)
    return (strict, True, omega, (x, z))


def pauli_label(x: int, z: int, n: int) -> str:
    chars = []
    for q in range(n):
        bit = 1 << (n - 1 - q)
        xb = bool(x & bit)
        zb = bool(z & bit)
        if not xb and not zb:
            chars.append("I")
        elif xb and not zb:
            chars.append("X")
        elif not xb and zb:
            chars.append("Z")
        else:
            chars.append("Y")
    return "".join(chars)


def conj_by_pauli_unsigned(U: Matrix, x: int, z: int, n: int) -> Matrix:
    """Compute U * P_{x,z} * U^dagger exploiting row sparsity of U (exact)."""
    dim = 1 << n
    pref = (-1.0j) ** (popcount(x & z) & 3)
    signs = [(-pref if (popcount(r & z) & 1) else pref) for r in range(dim)]

    # Extract nonzero entries (col, val) per row of U
    nz_rows: List[List[Tuple[int, complex]]] = []
    for i in range(dim):
        Ui = U[i]
        nz_rows.append([(r, Ui[r]) for r in range(dim) if Ui[r] != 0.0j])

    out: Matrix = [[0.0j] * dim for _ in range(dim)]
    for i in range(dim):
        nzi = nz_rows[i]
        oi = out[i]
        for j in range(dim):
            Uj = U[j]
            s = 0.0j
            for r, a in nzi:
                b = Uj[r ^ x]
                if b != 0.0j:
                    s += a * signs[r] * b.conjugate()
            oi[j] = s
    return out


def is_in_clifford_level(U: Matrix, n: int, k: int, tol: float = TOL) -> bool:
    """Exact recursive membership test U in C_k(n) under strict P_n convention.

    For k=1: strict P_n membership (phases in {+-1, +-i}).
    For k=2: C_1 = P_n is a group, so checking the 2n Pauli generators {X_j, Z_j} suffices.
    For k=3: C_2 is a group, so checking the 2n Pauli generators {X_j, Z_j} suffices.
    For k>=4: C_{k-1} is NOT a group, so all 4^n - 1 nontrivial unsigned Paulis are checked.
    """
    if k == 1:
        return check_pauli(U, n, tol)[0]
    if k in (2, 3):
        for q in range(n):
            bit = 1 << (n - 1 - q)
            for (x, z) in ((bit, 0), (0, bit)):
                W = conj_by_pauli_unsigned(U, x, z, n)
                if not is_in_clifford_level(W, n, k - 1, tol):
                    return False
        return True
    # k >= 4: check all 4^n - 1 nontrivial unsigned Pauli strings
    dim = 1 << n
    for x in range(dim):
        for z in range(dim):
            if x == 0 and z == 0:
                continue
            W = conj_by_pauli_unsigned(U, x, z, n)
            if not is_in_clifford_level(W, n, k - 1, tol):
                return False
    return True


def exact_clifford_level(U: Matrix, n: int, max_k: int = 5, tol: float = TOL) -> Optional[int]:
    for k in range(1, max_k + 1):
        if is_in_clifford_level(U, n, k, tol):
            return k
    return None


def pauli_periodicity(U: Matrix, n: int, max_t: int = 10, tol: float = TOL) -> Optional[int]:
    """Compute m(U) = min{t >= 0 : U^{2^t} in P_n} under strict P_n phase convention."""
    cur = U
    for t in range(max_t + 1):
        if check_pauli(cur, n, tol)[0]:
            return t
        cur = mat_mul(cur, cur)
    return None


def diagonal_exact_level_cgk(diag_phases_over_pi: Sequence[float], n: int, tol: float = 1e-10) -> int:
    """Exact Clifford-hierarchy level of diagonal n-qubit gate diag(exp(i*pi*phi(x)))
    via Cui-Gottesman-Krishna (PRA 95, 012329, Theorem 3) Mobius-transformed phase polynomial.
    """
    dim = 1 << n
    assert len(diag_phases_over_pi) == dim
    # Mobius inversion over subsets S in {0, ..., 2^n - 1}:
    # phi(x) = sum_{S <= x} alpha_S  =>  alpha_S = sum_{T <= S} (-1)^{|S\T|} phi(T) (mod 2)
    max_level = 1
    for S in range(dim):
        alpha = 0.0
        # iterate over submasks T of S
        T = S
        while True:
            sign = -1.0 if ((popcount(S ^ T)) & 1) else 1.0
            alpha += sign * diag_phases_over_pi[T]
            if T == 0:
                break
            T = (T - 1) & S
        # Reduce alpha mod 2 into (-1, 1]
        alpha = ((alpha + 1.0) % 2.0) - 1.0
        if abs(alpha) <= tol or abs(abs(alpha) - 2.0) <= tol:
            continue
        if S == 0:
            # Global phase e^{i*pi*alpha}: in P_n iff 2*alpha in Z
            if abs(2.0 * alpha - round(2.0 * alpha)) > tol:
                max_level = max(max_level, 2)
        else:
            d = popcount(S)
            # Find smallest r >= 0 such that 2^r * alpha is an integer
            r_found = None
            for r in range(25):
                val = (1 << r) * alpha
                if abs(val - round(val)) <= tol:
                    r_found = r
                    break
            if r_found is None:
                return -1  # Not in C_infty
            max_level = max(max_level, d + r_found)
    return max_level


# ---------------------------------------------------------------------------
# He-Robitaille-Tan C_3 staircase Toffoli permutation family U_r (n = 2^r - 1)
# ---------------------------------------------------------------------------

def hrt_toffoli_gates(r: int) -> List[Tuple[int, int, int]]:
    """Proposition 5.2 / Remark 5.3 of He-Robitaille-Tan (arXiv:2510.04993v1):
    Qubits indexed 1..(2^r - 1). For each 1 <= i < j with (i & j) == 0, apply TOF_{i, j, i+j}
    in nondecreasing order of target t = i + j.
    """
    n = (1 << r) - 1
    gates: List[Tuple[int, int, int]] = []
    for t in range(3, n + 1):
        # Partition nonempty bits of t into unordered disjoint nonempty pairs i < j
        # Iterate over nonempty proper submasks i of t with i < (t ^ i)
        sub = (t - 1) & t
        while sub > 0:
            other = t ^ sub
            if sub < other:
                gates.append((sub, other, t))
            sub = (sub - 1) & t
    # Sort deterministically by (target, i, j)
    gates.sort(key=lambda g: (g[2], g[0], g[1]))
    return gates


def apply_hrt_ur(state: int, gates: Sequence[Tuple[int, int, int]]) -> int:
    """Apply U_r to bitstring state (bit (idx-1) holds qubit idx in 1..n)."""
    s = state
    for i, j, t in gates:
        if ((s >> (i - 1)) & 1) and ((s >> (j - 1)) & 1):
            s ^= 1 << (t - 1)
    return s


def apply_hrt_ur_inv(state: int, gates: Sequence[Tuple[int, int, int]]) -> int:
    """Apply U_r^{-1} (reverse order of self-inverse Toffoli gates)."""
    s = state
    for i, j, t in reversed(gates):
        if ((s >> (i - 1)) & 1) and ((s >> (j - 1)) & 1):
            s ^= 1 << (t - 1)
    return s


def permutation_order_exhaustive(r: int) -> Tuple[int, int, int]:
    """Exhaustively compute the exact order of U_r on all 2^{2^r - 1} basis states."""
    n = (1 << r) - 1
    gates = hrt_toffoli_gates(r)
    N = 1 << n
    max_ord = 1
    lcm_ord = 1
    visited = bytearray(N)
    for x in range(N):
        if visited[x]:
            continue
        cur = x
        cyc = 0
        while not visited[cur]:
            visited[cur] = 1
            cur = apply_hrt_ur(cur, gates)
            cyc += 1
        if cyc > max_ord:
            max_ord = cyc
        lcm_ord = math.lcm(lcm_ord, cyc)
    return (n, len(gates), lcm_ord)


def anf_top_monomial_coeff(r: int, use_inverse: bool = False) -> int:
    """Evaluate the coefficient of the degree-r monomial a_{1} a_{2} a_{4} ... a_{2^{r-1}}
    in coordinate t = 2^r - 1 of U_r (or U_r^{-1}) by exact Mobius summation over the
    2^r singleton subcube (all other input bits set to 0).
    """
    gates = hrt_toffoli_gates(r)
    singletons = [1 << b for b in range(r)]  # qubit indices 1, 2, 4, ..., 2^{r-1}
    top_bit = ((1 << r) - 1) - 1  # bit position of qubit 2^r - 1
    parity = 0
    for mask in range(1 << r):
        x = 0
        for b in range(r):
            if (mask >> b) & 1:
                x |= 1 << (singletons[b] - 1)
        y = apply_hrt_ur_inv(x, gates) if use_inverse else apply_hrt_ur(x, gates)
        parity ^= (y >> top_bit) & 1
    return parity


# ---------------------------------------------------------------------------
# De Silva-Lautsch 5-qubit counterexample (arXiv:2609.11903v1, Thms 8.1 & 8.2)
# ---------------------------------------------------------------------------

def build_dsl_gate() -> Tuple[Matrix, Matrix, Matrix]:
    """Construct A = CX_{2->3} CZ_{2,3}, B = CX_{2->3} CX_{1->2} H_1 on 3 target qubits
    (indexed 0,1,2 corresponding to qubits 1,2,3) and U = ctrl_c(B) ctrl_d(A) on 5 qubits
    ordered (c, d, 1, 2, 3).
    """
    cx_23 = two_qubit_controlled(X_G, 1, 2, 3)
    cz_23 = two_qubit_controlled(Z_G, 1, 2, 3)
    cx_12 = two_qubit_controlled(X_G, 0, 1, 3)
    h_1 = embed_single_qubit(H_G, 0, 3)

    A = mat_mul(cx_23, cz_23)
    B = mat_mul(cx_23, mat_mul(cx_12, h_1))

    # Block diagonal on (c, d) in {(0,0), (0,1), (1,0), (1,1)}:
    # ctrl_d(A) acts as A when d=1; ctrl_c(B) acts as B when c=1.
    # So U = ctrl_c(B) ctrl_d(A) has 8x8 blocks:
    # (0,0) -> I, (0,1) -> A, (1,0) -> B, (1,1) -> B A.
    I8 = mat_eye(8)
    BA = mat_mul(B, A)
    blocks = [I8, A, B, BA]
    U: Matrix = [[0.0j] * 32 for _ in range(32)]
    for b_idx, blk in enumerate(blocks):
        off = b_idx * 8
        for i in range(8):
            for j in range(8):
                U[off + i][off + j] = blk[i][j]
    return (A, B, U)


def clifford_symplectic_matrix(C: Matrix, n: int) -> List[List[int]]:
    """Extract 2n x 2n binary symplectic matrix F over F_2 for Clifford C:
    columns correspond to images of X_0, ..., X_{n-1}, Z_0, ..., Z_{n-1}.
    Vector representation: (x_0,...,x_{n-1}, z_0,...,z_{n-1}).
    """
    cols: List[List[int]] = []
    for is_z in (0, 1):
        for q in range(n):
            bit = 1 << (n - 1 - q)
            x_in, z_in = (0, bit) if is_z else (bit, 0)
            W = conj_by_pauli_unsigned(C, x_in, z_in, n)
            strict, up_phase, _omega, xz = check_pauli(W, n)
            assert strict and up_phase and xz is not None
            x_out, z_out = xz
            vec = [((x_out >> (n - 1 - j)) & 1) for j in range(n)] + [
                ((z_out >> (n - 1 - j)) & 1) for j in range(n)
            ]
            cols.append(vec)
    # Transpose cols into 2n x 2n matrix
    m = 2 * n
    return [[cols[c][r] for c in range(m)] for r in range(m)]


def f2_mat_mul(A: List[List[int]], B: List[List[int]]) -> List[List[int]]:
    n = len(A)
    return [
        [sum(A[i][k] & B[k][j] for k in range(n)) & 1 for j in range(n)]
        for i in range(n)
    ]


def f2_mat_vec(A: List[List[int]], v: List[int]) -> List[int]:
    return [sum(A[i][k] & v[k] for k in range(len(v))) & 1 for i in range(len(A))]


def f2_mat_order(A: List[List[int]], max_ord: int = 128) -> int:
    n = len(A)
    eye = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    cur = [row[:] for row in A]
    for k in range(1, max_ord + 1):
        if cur == eye:
            return k
        cur = f2_mat_mul(cur, A)
    return -1


# ---------------------------------------------------------------------------
# Verification suites
# ---------------------------------------------------------------------------

def run_suite() -> bool:
    t0 = time.perf_counter()
    print("=" * 78)
    print("CALIBRATION SUITE: Clifford-Hierarchy Level of Controlled Higher-Level Gates")
    print("QIQCOP op_e432fc5ff73e63be | Pure Python 3 standard library")
    print("=" * 78)

    # ------------------------------------------------------------------
    # CHECK 1: m = 0 closure & Clifford jump criterion (XW26 Thm 3, SDK26 Lem 1)
    # ------------------------------------------------------------------
    print("\n[Check 1] m = 0 closure and Clifford jump criterion l_{n+1}(CU) = m(U) + 2")
    # 1a. m(U) = 0 <=> U in P_n, giving L(n, k, 0) = 2
    pauli_1q = [
        ("I", I2, 1),
        ("-I", mat_scale(-1.0, I2), 1),
        ("iI", mat_scale(1.0j, I2), 2),
        ("-iI", mat_scale(-1.0j, I2), 2),
        ("X", X_G, 2),
        ("Y", Y_G, 2),
        ("Z", Z_G, 2),
    ]
    for name, U, exp_cu_lvl in pauli_1q:
        m = pauli_periodicity(U, 1)
        lu = exact_clifford_level(U, 1, max_k=3)
        lcu = exact_clifford_level(controlled_gate(U), 2, max_k=4)
        assert m == 0 and lu == 1 and lcu == exp_cu_lvl, (name, m, lu, lcu)
    print("  1-qubit Pauli targets (m=0): C(+-I) in C_1, C(+-iI, X, Y, Z) in C_2\\C_1 => L(n,k,0) = 2  [OK]")

    # 1b. 1-qubit and 2-qubit Cliffords (including phase-normalization caveat & non-2-power order)
    # 2-qubit Clifford saturating XW26 Thm 4 (m = ceil(log2(4)) = 2):
    # U_2sat = CX_{1->2} (H_1 tensor I) (S_1 tensor I) -> let's test explicit symplectic order 4 Clifford
    # Consider U_2q = (H tensor I) * CX_{0->1} * (I tensor H) * CZ? Let's use exact U_2sat = CX_{1->0} * H_1 * CX_{0->1}
    # Better: build explicit 2-qubit phase-normalized Clifford with m = 2:
    # U_2q = CX_{0->1} * (S_0 tensor I) * (H_0 tensor I)? Let's check exact symplectic order-4 Clifford:
    # F on 2 qubits with Jordan block on X_0 -> X_0 X_1, X_1 -> X_1 Z_0, Z_0 -> Z_0, Z_1 -> Z_0 Z_1:
    # Explicit gate: U_2sat = CZ_{0,1} * CX_{0->1} * (I tensor H) ... let's test S_0 * CX_{1->0} * H_0 * CX_{0->1}?
    # Actually simplest 2-qubit Clifford of symplectic order 4:
    # U_2sat = CX_{0->1} * (H_0 tensor I) * (S_0 tensor I) * (H_0 tensor I) * CZ_{0,1} — wait, check directly!
    # Even simpler: CNOT_{0->1} * SWAP has order 3, whereas U_2sat = (H_0 tensor I) * CZ_{0,1} * CX_{1->0} has:
    # Let's construct the exact symplectic Jordan-4 gate U_J4 = CX_{0->1} * (S_0 tensor S_1) * (H_0 tensor H_1)?
    # Even simpler: on 2 qubits, U_2sat = CX_{0->1} * CZ_{0,1} * (I tensor H) * (I tensor S) -> test U_2sat = CX_{0->1} * (H_1) * CZ_{0,1} * (H_1)? No, CX*CZ = diag+perm.
    # Exact 2-qubit Clifford with symplectic order 4 (satisfies (F-I)^3 != 0, (F-I)^4 = 0):
    # Gate: G2 = (I tensor H) * CX_{0->1} * (I tensor S) * CX_{1->0}? Let's verify our exact gate:
    # Take U_2sat = CZ_{0,1} * (H_0 tensor I) * CX_{1->0}:
    # Track Paulis under U_2sat:
    #   X_0 -> H_0: Z_0 -> CZ: Z_0 (wait: order 4 needs 4-step chain!)
    # Classic 4-step symplectic chain on 2 qubits:
    #   X_0 -> Z_0 -> Z_0 X_1 -> Z_0 Z_1 -> X_0? No, unipotent chain:
    #   e1 -> e1 + e2, e2 -> e2 + e3, e3 -> e3 + e4, e4 -> e4.
    #   With symplectic basis (X_0, X_1, Z_1, Z_0):
    #   Let A = CX_{0->1} * S_1 * CX_{0->1} * ... wait:
    #   Look at CX_{0->1} (maps X_0 -> X_0 X_1, Z_1 -> Z_0 Z_1) composed with S_1 (maps X_1 -> Y_1 = i X_1 Z_1):
    #   Under U = S_1 * CX_{0->1}:
    #     X_0 -> X_0 X_1 -> X_0 Y_1 (changes X_0 by X_1 Z_1)
    #     X_1 -> X_1 -> Y_1 (changes X_1 by Z_1)
    #     Z_1 -> Z_0 Z_1 -> Z_0 Z_1 (changes Z_1 by Z_0)
    #     Z_0 -> Z_0 -> Z_0 (fixed!)
    #   Look at the chain! Z_0 <- Z_1 <- X_1 <- X_0! Length 4 nilpotent Jordan block!!
    #   Check F - I: X_0 -> X_1 + Z_1, X_1 -> Z_1, Z_1 -> Z_0, Z_0 -> 0 => (F-I)^3(X_0) = Z_0 != 0, (F-I)^4 = 0!
    #   So F^2 != I, F^4 = I!! Exact Pauli periodicity m = 2 = ceil(log2(2*2))!!
    U_2sat = mat_mul(embed_single_qubit(S_G, 1, 2), two_qubit_controlled(X_G, 0, 1, 2))
    # 3-qubit Jordan-block CNOT string (XW26 Section 3.1 / Corollary 2):
    # U_JB3 = CX_{1->2} CX_{0->1} (in 0-indexed qubits 0,1,2)
    U_JB3 = mat_mul(two_qubit_controlled(X_G, 1, 2, 3), two_qubit_controlled(X_G, 0, 1, 3))

    clifford_cases = [
        ("H (n=1)", 1, H_G, 2, 1, 3),
        ("S (n=1)", 1, S_G, 2, 1, 3),
        ("exp(i*pi/4)*I (n=1)", 1, mat_scale(cmath.exp(1j * math.pi / 4), I2), 2, 1, 3),
        ("exp(i*pi/8)*I (n=1)", 1, mat_scale(cmath.exp(1j * math.pi / 8), I2), 2, 2, 4),
        ("exp(i*pi/16)*I (n=1, phase-caveat)", 1, mat_scale(cmath.exp(1j * math.pi / 16), I2), 2, 3, 5),
        ("CX (n=2)", 2, two_qubit_controlled(X_G, 0, 1, 2), 2, 1, 3),
        ("CZ (n=2)", 2, two_qubit_controlled(Z_G, 0, 1, 2), 2, 1, 3),
        ("S_1 * CX_{0->1} (n=2, saturates Thm 4)", 2, U_2sat, 2, 2, 4),
        ("U_JB3 = CX_{1->2} CX_{0->1} (n=3, Cor 2)", 3, U_JB3, 2, 2, 4),
    ]
    for name, n, U, exp_lu, exp_m, exp_lcu in clifford_cases:
        ok_u, err_u = is_unitary(U)
        assert ok_u, (name, err_u)
        lu = exact_clifford_level(U, n, max_k=3)
        m = pauli_periodicity(U, n, max_t=8)
        CU = controlled_gate(U)
        lcu = exact_clifford_level(CU, n + 1, max_k=exp_lcu)
        assert lu == exp_lu and m == exp_m and lcu == exp_lcu and lcu == m + 2, (
            name, lu, m, lcu, exp_lu, exp_m, exp_lcu
        )
        print(f"  {name:42s}: l_{n}(U)={lu}, m(U)={m}, l_{n+1}(CU)={lcu} (= m+2)  [OK]")

    # Non-2-power Clifford control: HS has projective order 3 => m(HS) = inf, C(HS) not in C_infty
    HS = mat_mul(H_G, S_G)
    m_hs = pauli_periodicity(HS, 1, max_t=10)
    l_chs = exact_clifford_level(controlled_gate(HS), 2, max_k=5)
    # Verify (HS)^3 = exp(i*pi/4) I
    HS3 = mat_mul(HS, mat_mul(HS, HS))
    err_hs3 = mat_diff_max(HS3, mat_scale(cmath.exp(1j * math.pi / 4), I2))
    assert m_hs is None and l_chs is None and err_hs3 < TOL
    print(f"  HS (n=1, order 3 mod phase, err={err_hs3:.2e}): m(HS)=inf, C(HS) not in C_5(2)  [OK]")

    # Verify symplectic order of U_2sat and U_JB3
    F_2sat = clifford_symplectic_matrix(U_2sat, 2)
    F_jb3 = clifford_symplectic_matrix(U_JB3, 3)
    ord_2sat = f2_mat_order(F_2sat)
    ord_jb3 = f2_mat_order(F_jb3)
    assert ord_2sat == 4 and ord_jb3 == 4
    print(f"  Symplectic orders: ord(F(S_1 CX_{{0->1}}))={ord_2sat}, ord(F(U_JB3))={ord_jb3}  [OK]")

    # ------------------------------------------------------------------
    # CHECK 2: Conjugation identity, universal lower bound & diagonal families (CGK17 Thm 3)
    # ------------------------------------------------------------------
    print("\n[Check 2] Universal lower bound & diagonal non-Clifford benchmarks (CGK17 Thm 3)")
    # 2a. Verify CU (X tensor I) CU^dagger = (X tensor I) (|0><0| tensor U + |1><1| tensor U^dagger)
    for label, n, U in [("T (n=1)", 1, phase_gate(math.pi / 4)), ("CCZ (n=3)", 3, multi_controlled_z(3)), ("U_JB3 (n=3)", 3, U_JB3)]:
        CU = controlled_gate(U)
        XI = mat_kron(X_G, mat_eye(1 << n))
        lhs = mat_mul(CU, mat_mul(XI, mat_dag(CU)))
        # |0><0| tensor U + |1><1| tensor U^dagger
        dim = 1 << n
        blk = [[0.0j] * (2 * dim) for _ in range(2 * dim)]
        Udag = mat_dag(U)
        for i in range(dim):
            for j in range(dim):
                blk[i][j] = U[i][j]
                blk[dim + i][dim + j] = Udag[i][j]
        rhs = mat_mul(XI, blk)
        err_id = mat_diff_max(lhs, rhs)
        assert err_id < TOL
        print(f"  Control-X conjugation identity on {label:12s}: max_err = {err_id:.3e}  [OK]")

    # 2b. Diagonal families: C^{k-1}Z, Z^{1/2^{k-1}}, and hybrids exp(i*pi/2^{m+1}) * C^{k-1}Z
    # Cross-check exact matrix level vs CGK17 formula for small n <= 3 (CU on n+1 <= 4)
    diag_matrix_cases = [
        ("Z^{1/2} = S (k=2, m=1)", 1, [0.0, 0.5], 2, 1, 3),
        ("Z^{1/4} = T (k=3, m=2)", 1, [0.0, 0.25], 3, 2, 4),
        ("Z^{1/8} (k=4, m=3)", 1, [0.0, 0.125], 4, 3, 5),
        ("CZ (k=2, m=1)", 2, [0.0, 0.0, 0.0, 1.0], 2, 1, 3),
        ("CCZ (k=3, m=1)", 3, [0.0] * 7 + [1.0], 3, 1, 4),
        ("exp(i*pi/8)*CCZ (k=3, m=2)", 3, [0.125] * 7 + [1.125], 3, 2, 4),
    ]
    for name, n, phases, exp_lu, exp_m, exp_lcu in diag_matrix_cases:
        dim = 1 << n
        U = mat_eye(dim)
        for idx, ph in enumerate(phases):
            U[idx][idx] = cmath.exp(1j * math.pi * ph)
        cu_phases = [0.0] * dim + list(phases)
        cgk_lu = diagonal_exact_level_cgk(phases, n)
        cgk_lcu = diagonal_exact_level_cgk(cu_phases, n + 1)
        m = pauli_periodicity(U, n, max_t=8)
        mat_lu = exact_clifford_level(U, n, max_k=exp_lu)
        # For n+1 <= 4 and level <= 4 (or n+1 <= 2 and level <= 5), cross-check via exact matrix recursion
        if (n + 1 <= 2) or (n + 1 <= 4 and exp_lcu <= 4):
            mat_lcu = exact_clifford_level(controlled_gate(U), n + 1, max_k=exp_lcu)
            assert mat_lcu == exp_lcu, (name, mat_lcu, exp_lcu)
        assert cgk_lu == exp_lu and mat_lu == exp_lu and m == exp_m and cgk_lcu == exp_lcu
        lb = max(m + 2, cgk_lu + 1)
        assert cgk_lcu >= lb
        print(f"  {name:30s}: l_{n}(U)={cgk_lu}, m={m}, l_{n+1}(CU)={cgk_lcu} (matrix & CGK17 match)  [OK]")

    # Hybrid lower-bound grid via exact CGK17 formula for k in {3, 4, 5}, m in {1, 2, 3, 4}:
    # U = exp(i*pi/2^{m+1}) * C^{k-1}Z on k qubits has l_k(U) = k, m(U) = m, l_{k+1}(CU) = max(m+2, k+1).
    print("  Hybrid diagonal lower bound L(n, k, m) >= max(m+2, k+1) for n >= k, m >= 1:")
    for k in (3, 4, 5):
        dim = 1 << k
        row_vals = []
        for m in (1, 2, 3, 4):
            alpha0 = 1.0 / (1 << (m + 1))
            phases = [alpha0] * (dim - 1) + [alpha0 + 1.0]
            cu_phases = [0.0] * dim + phases
            lu = diagonal_exact_level_cgk(phases, k)
            lcu = diagonal_exact_level_cgk(cu_phases, k + 1)
            # Check Pauli periodicity algebraically:
            # U^{2^t} = exp(i*pi*2^t/2^{m+1}) * (C^{k-1}Z)^{2^t}. Since (C^{k-1}Z)^2 = I and m >= 1:
            # for t=0: C^{k-1}Z not Pauli (k>=3); for 1<=t<m: exp(i*pi/2^{m+1-t}) I not in P_k;
            # for t=m: exp(i*pi/2) I = i I in P_k. Thus exact m(U) = m.
            assert lu == k and lcu == max(m + 2, k + 1), (k, m, lu, lcu)
            row_vals.append(f"m={m}->l={lcu}")
        print(f"    k={k} (n={k}): " + ", ".join(row_vals) + "  [OK]")

    # ------------------------------------------------------------------
    # CHECK 3: He-Robitaille-Tan C_3 staircase Toffoli permutations U_r (HRT26 Prop 5.2, Thm 5.4)
    # ------------------------------------------------------------------
    print("\n[Check 3] He-Robitaille-Tan C_3 permutation family U_r (n = 2^r - 1 qubits)")
    for r in (3, 4):
        n, ngates, order = permutation_order_exhaustive(r)
        # Since U_r fixes |0...0>, any nonidentity power U_r^{2^t} fixes |0...0> and is a nonidentity
        # permutation, hence cannot be a Pauli string (the only Pauli strings fixing |0...0> are Z-strings,
        # which are diagonal, never nonidentity permutations). Thus U_r^{2^t} in P_n <=> U_r^{2^t} = I.
        assert (order & (order - 1)) == 0, f"Order {order} not power of 2"
        m_ur = order.bit_length() - 1
        # Verify ANF degree: top monomial a_1 a_2 ... a_{2^{r-1}} has coeff 1 in U_r and 0 in U_r^{-1}
        coeff_fwd = anf_top_monomial_coeff(r, use_inverse=False)
        coeff_inv = anf_top_monomial_coeff(r, use_inverse=True)
        assert m_ur == 2 and coeff_fwd == 1 and coeff_inv == 0
        print(
            f"  U_{r} (n={n:2d}, {ngates:3d} Toffolis, exhaustive {1<<n:5d} states): "
            f"ord(U_{r})={order}, m(U_{r})={m_ur}, deg(U_{r})>={r} (coeff={coeff_fwd}), "
            f"inv top-coeff={coeff_inv}  [OK]"
        )

    # Check r = 5 (n = 31) and r = 6 (n = 63) on exact low-weight / singleton-sum states
    for r in (5, 6):
        n = (1 << r) - 1
        gates = hrt_toffoli_gates(r)
        # State x_s with all singletons 1, 2, 4, ..., 2^{r-1} set to 1
        x_singletons = sum(1 << ((1 << b) - 1) for b in range(r))
        # Compute exact cycle length of x_singletons under U_r
        cur = x_singletons
        cyc = 0
        while True:
            cur = apply_hrt_ur(cur, gates)
            cyc += 1
            if cur == x_singletons:
                break
        # Check U_r fixes 0
        assert apply_hrt_ur(0, gates) == 0
        coeff_fwd = anf_top_monomial_coeff(r, use_inverse=False)
        coeff_inv = anf_top_monomial_coeff(r, use_inverse=True)
        assert coeff_fwd == 1 and coeff_inv == 0
        # Minimum t with 2^t divisible by cyc gives lower bound on m(U_r)
        min_t = 0
        while (1 << min_t) % cyc != 0:
            min_t += 1
            if min_t > 20:
                break
        print(
            f"  U_{r} (n={n:2d}, {len(gates):3d} Toffolis): "
            f"cycle_len(singletons)={cyc} => m(U_{r})>={min_t}, "
            f"U_{r}^4(x)!=x: {cyc > 4}, top-monomial coeff(U_{r})={coeff_fwd}  [OK]"
        )
    # Explicitly verify U_6^4(x_singletons) != x_singletons => m(U_6) >= 3
    g6 = hrt_toffoli_gates(6)
    x6 = sum(1 << ((1 << b) - 1) for b in range(6))
    y6 = x6
    for _ in range(4):
        y6 = apply_hrt_ur(y6, g6)
    assert y6 != x6 and apply_hrt_ur(0, g6) == 0

    # ------------------------------------------------------------------
    # CHECK 4: De Silva-Lautsch 5-qubit counterexample (dSL26 Thms 8.1 & 8.2)
    # ------------------------------------------------------------------
    print("\n[Check 4] De Silva-Lautsch 5-qubit counterexample U_dSL (dSL26 Thms 8.1 & 8.2)")
    A, B, U_dsl = build_dsl_gate()
    ok_dsl, err_dsl = is_unitary(U_dsl)
    assert ok_dsl
    # Verify A, B are 3-qubit Cliffords
    assert exact_clifford_level(A, 3, max_k=3) == 2
    assert exact_clifford_level(B, 3, max_k=3) == 2
    # Verify exact powers of U_dsl: U^4 not in P_5, U^8 = I_32 => m(U_dsl) = 3
    U2 = mat_mul(U_dsl, U_dsl)
    U4 = mat_mul(U2, U2)
    U8 = mat_mul(U4, U4)
    err_u8 = mat_diff_max(U8, mat_eye(32))
    in_p5_u4, up_p5_u4, _, _ = check_pauli(U4, 5)
    m_dsl = pauli_periodicity(U_dsl, 5, max_t=5)
    assert err_u8 < TOL and (not in_p5_u4) and (not up_p5_u4) and m_dsl == 3
    print(f"  U_dSL (32x32 unitary, err={err_dsl:.2e}): ||U^8 - I||={err_u8:.2e}, U^4 not in P_5 => m(U_dSL)={m_dsl}  [OK]")

    # Verify dSL26 Theorem 8.2 symplectic order-3 obstruction for U_dSL^dagger:
    # K_0 = A^{-1} B^{-1} A B, K_1 = A^{-1} B A B^{-1}, R = K_1 K_0^{-1}
    Ainv = mat_dag(A)
    Binv = mat_dag(B)
    K0 = mat_mul(Ainv, mat_mul(Binv, mat_mul(A, B)))
    K1 = mat_mul(Ainv, mat_mul(B, mat_mul(A, Binv)))
    R = mat_mul(K1, mat_dag(K0))
    # Also directly verify K0 and K1 appear as the (0,0) and (1,0) target blocks of
    # T = Delta_{X_d}(Delta_{X_c}(U_dSL^dagger)) where Delta_P(V) = P V P V^dagger
    Udag = mat_dag(U_dsl)
    Xc = embed_single_qubit(X_G, 0, 5)
    Xd = embed_single_qubit(X_G, 1, 5)
    D1 = mat_mul(Xc, mat_mul(Udag, mat_mul(Xc, U_dsl)))
    T_dsl = mat_mul(Xd, mat_mul(D1, mat_mul(Xd, mat_dag(D1))))
    block_00 = [[T_dsl[i][j] for j in range(8)] for i in range(8)]
    block_10 = [[T_dsl[16 + i][16 + j] for j in range(8)] for i in range(8)]
    err_k0 = mat_diff_max(block_00, K0)
    err_k1 = mat_diff_max(block_10, K1)
    assert err_k0 < TOL and err_k1 < TOL

    # Extract binary symplectic matrix M_R in Sp(6, F_2) and verify order-3 action on E = span{p_2, p_{-1}}
    # Vectors in (x_1, x_2, x_3, z_1, z_2, z_3) order:
    # p_2  = [Z_1 Y_3]     = (0, 0, 1, 1, 0, 1)
    # p_-1 = [X_1 Z_2 Y_3] = (1, 0, 1, 0, 1, 1)
    M_R = clifford_symplectic_matrix(R, 3)
    ord_MR = f2_mat_order(M_R)
    p2 = [0, 0, 1, 1, 0, 1]
    pm1 = [1, 0, 1, 0, 1, 1]
    p_sum = [(p2[i] ^ pm1[i]) for i in range(6)]
    img_p2 = f2_mat_vec(M_R, p2)
    img_pm1 = f2_mat_vec(M_R, pm1)
    img_sum = f2_mat_vec(M_R, p_sum)
    assert img_p2 == pm1 and img_pm1 == p_sum and img_sum == p2
    assert (ord_MR % 3) == 0
    print(
        f"  T = Delta_{{X_d}}(Delta_{{X_c}}(U_dSL^dag)) blocks match K_0, K_1 (err <= {max(err_k0, err_k1):.2e}); "
        f"ord(M_R)={ord_MR}, M_R|_E = [[0,1],[1,1]] (order 3) => U_dSL^dag not in C_inf(5), CU_dSL not in C_inf(6)  [OK]"
    )

    # Also verify forward property of U_dSL: A, B are involutions/order-4 Cliffords and
    # Delta_{X_d}(U_dSL) and Delta_{X_c}(U_dSL) have blocks whose repeated commutators terminate
    # Specifically verify Delta_{X_c}(U_dSL) has blocks (B, B A^{-1} B A? Let's verify exact level of B and A)
    # Wait: check exact order of A and B and their commutator [A, B]
    F_A = clifford_symplectic_matrix(A, 3)
    F_B = clifford_symplectic_matrix(B, 3)
    F_AB = clifford_symplectic_matrix(mat_mul(A, B), 3)
    print(
        f"  Target Cliffords: ord(F_A)={f2_mat_order(F_A)}, ord(F_B)={f2_mat_order(F_B)}, "
        f"ord(F_AB)={f2_mat_order(F_AB)} (all powers of 2, consistent with U_dSL^8 = I)  [OK]"
    )
    assert f2_mat_order(F_A) == 2 and f2_mat_order(F_B) == 8 and f2_mat_order(F_AB) == 8

    # ------------------------------------------------------------------
    # CHECK 5: Summary of known bounds vs open gap
    # ------------------------------------------------------------------
    elapsed = time.perf_counter() - t0
    print("\n[Summary]")
    print("  Settled regimes:")
    print("    - k = 2 (Clifford targets): L(n, 2, m) = m + 2 for all n >= 1, m >= 0 (XW26 Thm 3).")
    print("    - m = 0 (Pauli targets):    L(n, k, 0) = 2 for all n >= 1, k >= 2.")
    print("  Open regime (k >= 3, m >= 1):")
    print("    - Universal lower bound:    l_{n+1}(CU) >= max(m(U)+2, l_n(U)+1, l_n(U^dag)+1) when CU in C_inf.")
    print("    - Explicit diagonal bound:  L(n, k, m) >= max(m+2, k+1) for n >= k, m >= 1.")
    print("    - HRT26 dichotomy (k=3):    either CU_r not in C_inf(2^r) or l_{2^r}(CU_r) >= r+2 (m(U_3)=m(U_4)=2).")
    print("    - Necessity of CU in C_inf: U_dSL in C_5(5) has m=3 yet U_dSL^dag not in C_inf(5) => CU_dSL not in C_inf(6).")
    print(f"\nALL CHECKS PASSED in {elapsed:.4f} s.")
    return True


def check_candidate_json(path: str) -> None:
    """Check a JSON candidate unitary U:
    Format: {"n": int, "matrix": [[[re, im], ...], ...], "max_level": int (optional, default 4)}
    """
    data = json.load(open(path))
    n = int(data["n"])
    raw = data["matrix"]
    dim = 1 << n
    assert len(raw) == dim and all(len(row) == dim for row in raw), "Matrix dimension mismatch"
    U: Matrix = [[complex(cell[0], cell[1]) for cell in row] for row in raw]
    max_k = int(data.get("max_level", 4))
    ok_u, err_u = is_unitary(U)
    if not ok_u:
        print(f"REJECT: matrix is not unitary (||U^dag U - I||_max = {err_u:.3e})")
        sys.exit(1)
    m = pauli_periodicity(U, n, max_t=10)
    lu = exact_clifford_level(U, n, max_k=max_k)
    lud = exact_clifford_level(mat_dag(U), n, max_k=max_k)
    CU = controlled_gate(U)
    lcu = exact_clifford_level(CU, n + 1, max_k=max_k + 1)
    print(json.dumps({
        "n": n,
        "unitary_err": err_u,
        "pauli_periodicity_m": m,
        "level_U": lu,
        "level_U_dag": lud,
        "level_CU": lcu,
        "universal_lower_bound": (
            max([v for v in [m + 2 if m is not None else None,
                             lu + 1 if lu is not None else None,
                             lud + 1 if lud is not None else None] if v is not None])
            if (m is not None or lu is not None or lud is not None) else None
        ),
    }, indent=2))


def main() -> None:
    parser = argparse.ArgumentParser(description="Calibration suite for controlled Clifford-hierarchy levels.")
    parser.add_argument("--check-json", type=str, default=None, help="Path to JSON candidate unitary U to check.")
    args = parser.parse_args()
    if args.check_json:
        check_candidate_json(args.check_json)
    else:
        ok = run_suite()
        sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
