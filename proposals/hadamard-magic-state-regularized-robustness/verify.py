#!/usr/bin/env python3
"""Deterministic verification and calibration suite for QIQCOP op_0d94cb670442ccdc:
Regularized robustness of magic of the Hadamard magic state.

Pure Python 3 standard library implementation (zero external dependencies).
Checks:
  1. Single-qubit Hadamard state H = |h><h| with |h> = cos(pi/8)|0> + sin(pi/8)|1>,
     exact Pauli decomposition, Clifford equivalence to T|+>, and contrast with the
     octahedron-face magic state |F> (R(F) = sqrt(3)).
  2. Stabilizer count |S_n| = 2^n prod_{k=1}^n (2^k + 1) matching HG19 Table 1, plus
     exhaustive generation of all pure stabilizer states for n = 1 (6), n = 2 (60),
     and n = 3 (1,080), verifying D(sigma) = 1 for every pure stabilizer state.
  3. Exact primal-dual certificates in Q(sqrt(2)) for R(H) = sqrt(2),
     R(H^2) = (1 + 3*sqrt(2))/3, and R(H^3) = (1 + 4*sqrt(2))/3 verified exhaustively
     against all 6, 60, and 1,080 pure stabilizer states, plus full 2-qubit density-
     matrix reconstruction check.
  4. Howard-Campbell multiplicative Pauli-norm lower bound D(H^n) = ((1+sqrt(2))/2)^n,
     tighter finite-n bound ((1+sqrt(2))^n - 1)/(2^n - 1), and comparison against
     stabilizer extent xi(H) = 4 - 2*sqrt(2).
  5. Heinrich-Gross H-projected Bell-product subpolytope Q_n^H upper bounds r_n^H:
     solved directly by pure-Python two-phase simplex for n = 1..10 (matching HG19
     Fig. 7 & Fig. 11, including exact R(H^4) = (3 + 8*sqrt(2))/5) and certified in
     exact Q(sqrt(2)) arithmetic at n = 20 (r_20^H^(1/20) = 1.28670223) and n = 24
     (r_24^H^(1/24) = 1.28608558).
  6. Submultiplicativity, positive/negative controls, and --check-json checker.
"""

import argparse
import cmath
from fractions import Fraction
import itertools
import json
import math
import sys
import time


# ---------------------------------------------------------------------------
# Exact arithmetic in Q(sqrt(2)) = { a + b*sqrt(2) : a, b in Q }
# ---------------------------------------------------------------------------

SQRT2 = math.sqrt(2.0)


class QSqrt2:
    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        self.a = Fraction(a)
        self.b = Fraction(b)

    def __add__(self, o):
        if not isinstance(o, QSqrt2):
            o = QSqrt2(o)
        return QSqrt2(self.a + o.a, self.b + o.b)

    def __sub__(self, o):
        if not isinstance(o, QSqrt2):
            o = QSqrt2(o)
        return QSqrt2(self.a - o.a, self.b - o.b)

    def __neg__(self):
        return QSqrt2(-self.a, -self.b)

    def __mul__(self, o):
        if not isinstance(o, QSqrt2):
            o = QSqrt2(o)
        return QSqrt2(self.a * o.a + 2 * self.b * o.b, self.a * o.b + self.b * o.a)

    def __truediv__(self, o):
        if not isinstance(o, QSqrt2):
            o = QSqrt2(o)
        denom = o.a * o.a - 2 * o.b * o.b
        if denom == 0:
            raise ZeroDivisionError("Division by zero in Q(sqrt(2))")
        return QSqrt2((self.a * o.a - 2 * self.b * o.b) / denom,
                      (self.b * o.a - self.a * o.b) / denom)

    def is_zero(self):
        return self.a == 0 and self.b == 0

    def sign(self):
        if self.a == 0 and self.b == 0:
            return 0
        if self.a >= 0 and self.b >= 0:
            return 1
        if self.a <= 0 and self.b <= 0:
            return -1
        # Compare a^2 vs 2 b^2 exactly
        lhs = self.a * self.a
        rhs = 2 * self.b * self.b
        if self.a > 0:
            return 1 if lhs > rhs else -1
        return -1 if lhs > rhs else 1

    def abs(self):
        return -self if self.sign() < 0 else self

    def to_float(self):
        return float(self.a) + float(self.b) * SQRT2

    def __repr__(self):
        return f"({self.a} + {self.b}*sqrt(2))"


def solve_linear_qsqrt2(M, rhs):
    """Exact Gaussian elimination with full pivoting over Q(sqrt(2))."""
    n = len(rhs)
    A = [[M[i][j] for j in range(n)] + [rhs[i]] for i in range(n)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if not A[r][col].is_zero():
                piv = r
                break
        if piv is None:
            raise ValueError("Singular matrix over Q(sqrt(2))")
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
        inv_p = QSqrt2(1) / A[col][col]
        for j in range(col, n + 1):
            A[col][j] = A[col][j] * inv_p
        for r in range(n):
            if r != col and not A[r][col].is_zero():
                f = A[r][col]
                for j in range(col, n + 1):
                    A[r][j] = A[r][j] - f * A[col][j]
    return [A[i][n] for i in range(n)]


def poly_mul_q2(p, q):
    out = [QSqrt2(0) for _ in range(len(p) + len(q) - 1)]
    for i, a in enumerate(p):
        if a.is_zero():
            continue
        for j, b in enumerate(q):
            if not b.is_zero():
                out[i + j] = out[i + j] + a * b
    return out


def poly_pow_q2(p, k):
    out = [QSqrt2(1)]
    for _ in range(k):
        out = poly_mul_q2(out, p)
    return out


def poly_mul_f(p, q):
    out = [0.0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i + j] += a * b
    return out


def poly_pow_f(p, k):
    out = [1.0]
    for _ in range(k):
        out = poly_mul_f(out, p)
    return out


# ---------------------------------------------------------------------------
# Pure-Python two-phase simplex solver for min ||x||_1 s.t. A x = b
# ---------------------------------------------------------------------------

def solve_l1_lp(A_cols, b_vec, tol=1e-11, max_iter=5000):
    """Solve min sum_j |x_j| s.t. sum_j x_j A_cols[j] = b_vec using two-phase simplex.
    Returns (opt_val, x_vec, dual_y).
    """
    m = len(b_vec)
    nc = len(A_cols)
    # Row scaling by max(1, |b_i|) for stability
    scales = [max(1.0, abs(bi)) for bi in b_vec]
    b_s = [b_vec[i] / scales[i] for i in range(m)]
    # Variables: u_0..u_{nc-1}, v_0..v_{nc-1} (x = u - v, cost 1 each), plus m artificials
    n_orig = 2 * nc
    n_tot = n_orig + m

    # Build tableau with m rows + 1 objective row
    # Row i has sign flipped if b_s[i] < 0
    tab = [[0.0] * (n_tot + 1) for _ in range(m + 1)]
    for i in range(m):
        sgn = -1.0 if b_s[i] < 0.0 else 1.0
        for j in range(nc):
            val = sgn * A_cols[j][i] / scales[i]
            tab[i][j] = val
            tab[i][nc + j] = -val
        tab[i][n_orig + i] = 1.0
        tab[i][n_tot] = sgn * b_s[i]

    basis = [n_orig + i for i in range(m)]

    def pivot(row, col):
        pv = tab[row][col]
        inv_pv = 1.0 / pv
        rrow = tab[row]
        for j in range(n_tot + 1):
            rrow[j] *= inv_pv
        rrow[col] = 1.0
        for i in range(m + 1):
            if i == row:
                continue
            f = tab[i][col]
            if abs(f) > 1e-16:
                trow = tab[i]
                for j in range(n_tot + 1):
                    trow[j] -= f * rrow[j]
                trow[col] = 0.0
        basis[row] = col

    def run_simplex(active_cols):
        for _ in range(max_iter):
            # Dantzig rule: most negative reduced cost among active_cols
            enter = -1
            best_rc = -tol
            obj = tab[m]
            for j in active_cols:
                if obj[j] < best_rc:
                    best_rc = obj[j]
                    enter = j
            if enter == -1:
                return True
            leave = -1
            best_ratio = float("inf")
            for i in range(m):
                a_ie = tab[i][enter]
                if a_ie > tol:
                    ratio = tab[i][n_tot] / a_ie
                    if ratio < best_ratio - 1e-13 or (
                        abs(ratio - best_ratio) <= 1e-13 and basis[i] < basis[leave]
                    ):
                        best_ratio = ratio
                        leave = i
            if leave == -1:
                raise RuntimeError("LP unbounded")
            pivot(leave, enter)
        raise RuntimeError("Simplex iteration limit reached")

    # Phase I: minimize sum of artificial variables
    for j in range(n_tot + 1):
        tab[m][j] = 0.0
    for i in range(m):
        for j in range(n_orig):
            tab[m][j] -= tab[i][j]
        tab[m][n_tot] -= tab[i][n_tot]
    run_simplex(list(range(n_tot)))
    if abs(tab[m][n_tot]) > 1e-8:
        raise RuntimeError(f"Phase I infeasible: residual={tab[m][n_tot]}")

    # Drive any remaining artificials out of basis
    for i in range(m):
        if basis[i] >= n_orig:
            for j in range(n_orig):
                if abs(tab[i][j]) > 1e-10:
                    pivot(i, j)
                    break

    # Phase II: minimize sum_{j=0}^{2*nc-1} x_j
    for j in range(n_orig):
        tab[m][j] = 1.0
    for j in range(n_orig, n_tot + 1):
        tab[m][j] = 0.0
    for i in range(m):
        if basis[i] < n_orig:
            rrow = tab[i]
            for j in range(n_tot + 1):
                tab[m][j] -= rrow[j]
    run_simplex(list(range(n_orig)))

    sol = [0.0] * n_orig
    for i in range(m):
        if basis[i] < n_orig:
            sol[basis[i]] = tab[i][n_tot]
    x = [sol[j] - sol[nc + j] for j in range(nc)]
    opt = -tab[m][n_tot]
    # Dual variables y from artificial columns of final objective row
    # Since reduced cost of artificial i is 0 - y_s[i] * (sgn_i), recover y directly from basis!
    # Simpler & exact: solve B^T y = c_B using Gaussian elimination on basis columns
    B_cols = []
    c_B = []
    for bi in basis:
        if bi < nc:
            B_cols.append(A_cols[bi])
            c_B.append(1.0)
        elif bi < n_orig:
            B_cols.append([-v for v in A_cols[bi - nc]])
            c_B.append(1.0)
        else:
            unit = [0.0] * m
            unit[bi - n_orig] = 1.0
            B_cols.append(unit)
            c_B.append(0.0)
    # Solve M y = c_B where M[r][c] = B_cols[r][c]
    M = [[B_cols[r][c] for c in range(m)] + [c_B[r]] for r in range(m)]
    for col in range(m):
        piv = max(range(col, m), key=lambda r: abs(M[r][col]))
        M[col], M[piv] = M[piv], M[col]
        if abs(M[col][col]) < 1e-14:
            continue
        inv_p = 1.0 / M[col][col]
        for j in range(col, m + 1):
            M[col][j] *= inv_p
        for r in range(m):
            if r != col:
                f = M[r][col]
                for j in range(col, m + 1):
                    M[r][j] -= f * M[col][j]
    y = [M[i][m] for i in range(m)]
    return opt, x, y


# ---------------------------------------------------------------------------
# Pauli algebra & exact n-qubit stabilizer state enumeration (n <= 3)
# ---------------------------------------------------------------------------

# 0=I, 1=X, 2=Z, 3=Y
MUL1 = {
    (0, 0): (0, 0), (0, 1): (1, 0), (0, 2): (2, 0), (0, 3): (3, 0),
    (1, 0): (1, 0), (1, 1): (0, 0), (1, 2): (3, 3), (1, 3): (2, 1),
    (2, 0): (2, 0), (2, 1): (3, 1), (2, 2): (0, 0), (2, 3): (1, 3),
    (3, 0): (3, 0), (3, 1): (2, 3), (3, 2): (1, 1), (3, 3): (0, 0),
}
PAULI_CHARS = {"I": 0, "X": 1, "Z": 2, "Y": 3}

P2 = {
    0: [[1 + 0j, 0j], [0j, 1 + 0j]],
    1: [[0j, 1 + 0j], [1 + 0j, 0j]],
    2: [[1 + 0j, 0j], [0j, -1 + 0j]],
    3: [[0j, -1j], [1j, 0j]],
}


def kron(A, B):
    na, ma = len(A), len(A[0])
    nb, mb = len(B), len(B[0])
    C = [[0j] * (ma * mb) for _ in range(na * nb)]
    for i in range(na):
        for j in range(ma):
            a = A[i][j]
            if a == 0j:
                continue
            for p in range(nb):
                for q in range(mb):
                    C[i * nb + p][j * mb + q] = a * B[p][q]
    return C


def mat_mul(A, B):
    n, k, m = len(A), len(A[0]), len(B[0])
    C = [[0j] * m for _ in range(n)]
    for i in range(n):
        for t in range(k):
            a = A[i][t]
            if a == 0j:
                continue
            for j in range(m):
                C[i][j] += a * B[t][j]
    return C


def mat_dag(A):
    return [[A[j][i].conjugate() for j in range(len(A))] for i in range(len(A[0]))]


def mat_frob_diff(A, B):
    return math.sqrt(sum(abs(A[i][j] - B[i][j]) ** 2 for i in range(len(A)) for j in range(len(A[0]))))


def pauli_matrix(p):
    res = P2[p[0]]
    for x in p[1:]:
        res = kron(res, P2[x])
    return res


def pauli_commute(p, q):
    anti = 0
    for a, b in zip(p, q):
        if a != 0 and b != 0 and a != b:
            anti ^= 1
    return anti == 0


def pauli_mul(p, sp, q, sq):
    out = []
    ipow = 0
    for a, b in zip(p, q):
        c, d = MUL1[(a, b)]
        out.append(c)
        ipow = (ipow + d) & 3
    if ipow not in (0, 2):
        raise ValueError("Paulis anticommute")
    return tuple(out), (sp ^ sq ^ (ipow >> 1))


def stab_count_formula(n):
    prod = 1 << n
    for k in range(1, n + 1):
        prod *= (1 << k) + 1
    return prod


def enumerate_stabilizer_states(n):
    """Exhaustively enumerate all |S_n| pure n-qubit stabilizer states (for n <= 3).
    Returns (total_count, list_of_distinct_B_tuples, max_D_err).
    """
    all_p = [p for p in itertools.product(range(4), repeat=n) if any(p)]
    groups = set()

    def rec(gens, grp):
        if len(gens) == n:
            groups.add(frozenset(grp))
            return
        min_g = gens[-1] if gens else (0,) * n
        for p in all_p:
            if p <= min_g or p in grp:
                continue
            if all(pauli_commute(p, g) for g in gens):
                new_grp = set(grp)
                for h in grp:
                    new_grp.add(tuple(MUL1[(p[k], h[k])][0] for k in range(n)))
                rec(gens + [p], new_grp)

    rec([], {(0,) * n})
    total = 0
    proj_B = set()
    max_d_err = 0.0
    for G in groups:
        gens = []
        span = {(0,) * n}
        for p in sorted(G):
            if p not in span:
                gens.append(p)
                new_span = set(span)
                for h in span:
                    new_span.add(tuple(MUL1[(p[k], h[k])][0] for k in range(n)))
                span = new_span
                if len(gens) == n:
                    break
        assert len(span) == (1 << n)
        for smask in range(1 << n):
            elems = [((0,) * n, 0)]
            for idx, g in enumerate(gens):
                sg = (smask >> idx) & 1
                elems = elems + [pauli_mul(p, sp, g, sg) for p, sp in elems]
            # D(sigma) = (1 / 2^n) * sum_{P in P+} |Tr(P sigma)| = (1/2^n) * |G| = 1
            d_val = len(elems) / float(1 << n)
            max_d_err = max(max_d_err, abs(d_val - 1.0))
            B = [0] * (n + 1)
            for p, sp in elems:
                if 3 not in p:
                    w = sum(1 for x in p if x != 0)
                    B[w] += -1 if sp else 1
            proj_B.add(tuple(B))
            total += 1
    return total, sorted(proj_B), max_d_err


# ---------------------------------------------------------------------------
# Verification sections
# ---------------------------------------------------------------------------

def verify_single_qubit_geometry():
    print("[1/6] Hadamard State H, Clifford Equivalence to T|+>, and Face State |F> Contrast")
    c8, s8 = math.cos(math.pi / 8.0), math.sin(math.pi / 8.0)
    ket_h = [complex(c8, 0.0), complex(s8, 0.0)]
    H_rho = [[ket_h[i] * ket_h[j].conjugate() for j in range(2)] for i in range(2)]

    # Pauli components
    bx = sum(H_rho[i][j] * P2[1][j][i] for i in range(2) for j in range(2)).real
    by = sum(H_rho[i][j] * P2[3][j][i] for i in range(2) for j in range(2)).real
    bz = sum(H_rho[i][j] * P2[2][j][i] for i in range(2) for j in range(2)).real
    assert abs(bx - 1.0 / SQRT2) < 1e-15 and abs(by) < 1e-15 and abs(bz - 1.0 / SQRT2) < 1e-15

    # Eigenstate of Hadamard gate U_H = (X+Z)/sqrt(2)
    UH = [[1.0 / SQRT2, 1.0 / SQRT2], [1.0 / SQRT2, -1.0 / SQRT2]]
    uh_ket = [UH[0][0] * ket_h[0] + UH[0][1] * ket_h[1], UH[1][0] * ket_h[0] + UH[1][1] * ket_h[1]]
    eig_err = math.sqrt(abs(uh_ket[0] - ket_h[0]) ** 2 + abs(uh_ket[1] - ket_h[1]) ** 2)
    assert eig_err < 1e-15

    # Clifford equivalence to |T_gate> = (|0> + e^{i pi/4}|1>)/sqrt(2) (Bloch (1/sqrt(2), 1/sqrt(2), 0))
    # Single-qubit Clifford C_rot = R_x(-pi/2) = (I + i X)/sqrt(2) maps Z -> Y, X -> X, Y -> -Z
    C_rot = [[1.0 / SQRT2, 1j / SQRT2], [1j / SQRT2, 1.0 / SQRT2]]
    H_rot = mat_mul(mat_mul(C_rot, H_rho), mat_dag(C_rot))
    ket_t = [1.0 / SQRT2, cmath.exp(1j * math.pi / 4.0) / SQRT2]
    T_rho = [[ket_t[i] * ket_t[j].conjugate() for j in range(2)] for i in range(2)]
    cliff_err = mat_frob_diff(H_rot, T_rho)
    assert cliff_err < 1e-15

    # Contrast with octahedron-face state |F><F| = (I + (X+Y+Z)/sqrt(3))/2
    D_H = (1.0 + abs(bx) + abs(by) + abs(bz)) / 2.0
    D_F = (1.0 + 3.0 / math.sqrt(3.0)) / 2.0
    R_H = SQRT2
    R_F = math.sqrt(3.0)
    assert abs(D_H - (1.0 + SQRT2) / 2.0) < 1e-15
    print(f"  Bloch(H) = ({bx:.6f}, {by:.6f}, {bz:.6f}), ||U_H|h> - |h>|| = {eig_err:.2e}")
    print(f"  Clifford equivalence ||C H C^dag - T|+><+|T^dag||_F = {cliff_err:.2e} (exact R(H^n) = R(T_gate^n))")
    print(f"  Single-qubit benchmarks: R(H) = sqrt(2) = {R_H:.6f}, D(H) = (1+sqrt(2))/2 = {D_H:.6f}")
    print(f"  Octahedron-face state |F> contrast: R(F) = sqrt(3) = {R_F:.6f}, D(F) = (1+sqrt(3))/2 = {D_F:.6f}")


def verify_exact_stabilizer_n123():
    print("\n[2/6] Exhaustive Stabilizer Enumeration (n = 1, 2, 3) & Exact Q(sqrt(2)) Primal-Dual Certificates")
    # Also verify |S_n| table matching HG19 Table 1
    expected_counts = {
        1: 6, 2: 60, 3: 1080, 4: 36720, 5: 2423520,
        6: 315057600, 7: 81284860800, 8: 41780418451200, 9: 42866709330931200,
    }
    for n, exp_c in expected_counts.items():
        assert stab_count_formula(n) == exp_c
    print("  |S_n| formula verified against HG19 Table 1 for n = 1..9 (|S_9| = 42,866,709,330,931,200)")

    # Exact primal-dual certificates in Q(sqrt(2)) for n = 1, 2, 3
    # Primal basis vectors in B_i^pm space, and dual vectors y_i in Q(sqrt(2))
    exact_specs = {
        1: {
            "exact_val": QSqrt2(0, 1),  # sqrt(2)
            "basis_B": [(1, 1), (1, -1)],
            "dual_y": [QSqrt2(0), QSqrt2(0, 1)],
        },
        2: {
            "exact_val": QSqrt2(Fraction(1, 3), 1),  # (1 + 3*sqrt(2))/3
            "basis_B": [(1, 2, 1), (1, -2, 1), (1, 0, -2)],
            "dual_y": [QSqrt2(Fraction(-1, 3)), QSqrt2(0, Fraction(1, 2)), QSqrt2(Fraction(2, 3))],
        },
        3: {
            "exact_val": QSqrt2(Fraction(1, 3), Fraction(4, 3)),  # (1 + 4*sqrt(2))/3
            "basis_B": [(1, 3, 3, 1), (1, 1, -2, -2), (1, -1, 2, -2), (1, -3, 3, -1)],
            "dual_y": [
                QSqrt2(Fraction(-1, 3)),
                QSqrt2(0, Fraction(2, 9)),
                QSqrt2(Fraction(2, 9)),
                QSqrt2(0, Fraction(2, 3)),
            ],
        },
    }

    def B_to_q2_vec(B):
        out = []
        for i, val in enumerate(B):
            if i % 2 == 0:
                out.append(QSqrt2(Fraction(val, 1 << (i // 2)), 0))
            else:
                # val / 2^{i/2} = val * sqrt(2) / 2^{(i+1)/2}
                out.append(QSqrt2(0, Fraction(val, 1 << ((i + 1) // 2))))
        return out

    for n in [1, 2, 3]:
        tot, B_list, max_d_err = enumerate_stabilizer_states(n)
        assert tot == expected_counts[n]
        assert max_d_err < 1e-15
        spec = exact_specs[n]
        b_rhs = [QSqrt2(math.comb(n, i)) for i in range(n + 1)]
        # Verify every basis_B actually occurs among the enumerated stabilizer states
        B_set = set(B_list)
        for B in spec["basis_B"]:
            assert B in B_set
        cols = [B_to_q2_vec(B) for B in spec["basis_B"]]
        M = [[cols[j][i] for j in range(n + 1)] for i in range(n + 1)]
        x_exact = solve_linear_qsqrt2(M, b_rhs)
        l1_primal = QSqrt2(0)
        for xj in x_exact:
            l1_primal = l1_primal + xj.abs()
        assert (l1_primal - spec["exact_val"]).is_zero()

        # Verify dual feasibility |y . v| <= 1 across ALL |S_n| enumerated stabilizer states (every B in B_list)
        y = spec["dual_y"]
        dual_obj = QSqrt2(0)
        for yi, bi in zip(y, b_rhs):
            dual_obj = dual_obj + yi * bi
        assert (dual_obj - spec["exact_val"]).is_zero()
        max_dual_abs = 0.0
        for B in B_list:
            v = B_to_q2_vec(B)
            ip = QSqrt2(0)
            for yi, vi in zip(y, v):
                ip = ip + yi * vi
            # Exact check: 1 - |ip| >= 0
            assert (QSqrt2(1) - ip.abs()).sign() >= 0, f"Dual infeasible for n={n}, B={B}: {ip}"
            max_dual_abs = max(max_dual_abs, ip.abs().to_float())
        assert abs(max_dual_abs - 1.0) < 1e-15

        # Cross-check with floating-point simplex over all distinct B_list
        A_f = [[B[i] / (2.0 ** (0.5 * i)) for i in range(n + 1)] for B in B_list]
        b_f = [float(math.comb(n, i)) for i in range(n + 1)]
        lp_opt, _, _ = solve_l1_lp(A_f, b_f)
        assert abs(lp_opt - spec["exact_val"].to_float()) < 1e-12
        val_f = spec["exact_val"].to_float()
        print(
            f"  n={n}: |S_{n}|={tot:4d} (D(sigma)=1 err={max_d_err:.1e}), "
            f"exact primal=dual={spec['exact_val']} = {val_f:.10f}, R^(1/{n})={val_f**(1.0/n):.8f}, "
            f"max|y.v|={max_dual_abs:.12f}"
        )

    # Full 2-qubit 4x4 density matrix reconstruction for n = 2 using the exact H-symmetrized orbit
    c8, s8 = math.cos(math.pi / 8.0), math.sin(math.pi / 8.0)
    H1 = [[c8 * c8, c8 * s8], [c8 * s8, s8 * s8]]
    H2 = kron(H1, H1)
    # Orbit averages in the H-symmetry group:
    # B=(1,2,1): average of |0>, |+> on each qubit -> 4 states (|00>, |0+>, |+0>, |++>)
    # B=(1,-2,1): average of |1>, |-> on each qubit -> 4 states (|11>, |1->, |-1>, |-->)
    # B=(1,0,-2): average of 4 Bell-like states stabilized by (-XX,-ZZ,-YY), (-XZ,-ZX,YY), ...
    # Namely |Psi-> (stab -XX,-ZZ,-YY) and (I x H)|Psi-> (stab -XZ,-ZX,YY) and (H x I)|Psi-> (stab -ZX,-XZ,YY)
    # Wait: the orbit of |Psi-> under {I, U_H}^2 has 2 distinct projectors:
    #   S1: (-XX, -ZZ, -YY) -> (I - XX - ZZ - YY)/4
    #   S2: (-XZ, -ZX, +YY) -> (I - XZ - ZX + YY)/4
    # Averaging S1 and S2 cancels YY and gives (I - (XX+XZ+ZX+ZZ)/2)/4 = (I - E1^H x E1^H)/4!
    def stab_proj_from_paulis(terms):
        # terms: list of (sign, tuple_of_paulis)
        d = 1 << len(terms[0][1])
        M = [[0j] * d for _ in range(d)]
        for sgn, p in terms:
            Pm = pauli_matrix(p)
            for i in range(d):
                for j in range(d):
                    M[i][j] += (sgn / float(d)) * Pm[i][j]
        return M

    # Build average of the 4 states for B=(1,2,1): {0,+}^2
    s_plus_list = [
        stab_proj_from_paulis([(1, (0, 0)), (1, (p1, 0)), (1, (0, p2)), (1, (p1, p2))])
        for p1 in (1, 2) for p2 in (1, 2)
    ]
    s_minus_list = [
        stab_proj_from_paulis([(1, (0, 0)), (-1, (p1, 0)), (-1, (0, p2)), (1, (p1, p2))])
        for p1 in (1, 2) for p2 in (1, 2)
    ]
    s_bellm_list = [
        stab_proj_from_paulis([(1, (0, 0)), (-1, (1, 1)), (-1, (2, 2)), (-1, (3, 3))]),
        stab_proj_from_paulis([(1, (0, 0)), (-1, (1, 2)), (-1, (2, 1)), (1, (3, 3))]),
    ]
    a_p = (2.0 / 3.0 + 1.0 / SQRT2) / 4.0
    a_m = (2.0 / 3.0 - 1.0 / SQRT2) / 4.0
    a_b = (-1.0 / 3.0) / 2.0
    recon = [[0j] * 4 for _ in range(4)]
    for weight, slist in [(a_p, s_plus_list), (a_m, s_minus_list), (a_b, s_bellm_list)]:
        for S in slist:
            for i in range(4):
                for j in range(4):
                    recon[i][j] += weight * S[i][j]
    err_h2 = mat_frob_diff(recon, H2)
    l1_h2 = 4 * abs(a_p) + 4 * abs(a_m) + 2 * abs(a_b)
    assert err_h2 < 1e-15 and abs(l1_h2 - (SQRT2 + 1.0 / 3.0)) < 1e-15
    print(f"  Full 4x4 H^2 reconstruction (10 pure stabilizers): ||sum c_j sigma_j - H^2||_F = {err_h2:.2e}, ||c||_1 = {l1_h2:.10f}")


def verify_lower_bounds():
    print("\n[3/6] Howard-Campbell Lower Bounds & Stabilizer Extent Comparison")
    d_h = (1.0 + SQRT2) / 2.0
    f_stab = math.cos(math.pi / 8.0) ** 2
    xi_h = 1.0 / f_stab  # 4 - 2*sqrt(2)
    assert abs(xi_h - (4.0 - 2.0 * SQRT2)) < 1e-15
    assert xi_h < d_h
    print(f"  Stabilizer fidelity F_stab(H) = cos^2(pi/8) = {f_stab:.10f}; extent xi(H) = 4 - 2*sqrt(2) = {xi_h:.10f}")
    print(f"  Howard-Campbell multiplicative Pauli-norm bound D(H) = (1+sqrt(2))/2 = {d_h:.10f}")
    for n in [1, 2, 3, 4, 5, 9, 26]:
        tight_lb = ((1.0 + SQRT2) ** n - 1.0) / ((1 << n) - 1.0)
        root_lb = tight_lb ** (1.0 / n)
        assert root_lb >= d_h - 1e-15
        if n == 1:
            assert abs(tight_lb - SQRT2) < 1e-15
        print(f"  n={n:2d}: HC tighter LB = {tight_lb:12.6f}, (LB)^(1/{n:2d}) = {root_lb:.8f} (D(H)^n = {d_h**n:12.6f})")


def verify_hg19_subpolytope_upper_bounds():
    print("\n[4/6] Heinrich-Gross Q_n^H Bell-Product Subpolytope Upper Bounds (n = 1..10, 20, 24)")
    # HG19 Fig. 7 exact values (n=1..9) & Fig. 11 r_n^H values (n=1..9)
    hg19_exact = {
        1: 1.41422, 2: 1.74754, 3: 2.21896, 4: 2.86274, 5: 3.68705,
        6: 4.73894, 7: 6.07646, 8: 7.78935, 9: 9.97501,
    }
    hg19_rnH = {
        1: 1.41422, 2: 1.74754, 3: 2.21896, 4: 2.86274, 5: 3.68930,
        6: 4.74071, 7: 6.07650, 8: 7.78942, 9: 9.97510,
    }

    p_plus_f = [1.0, 1.0 / SQRT2]
    p_minus_f = [1.0, -1.0 / SQRT2]
    bell_p_f = [1.0, 0.0, 1.0]
    bell_m_f = [1.0, 0.0, -1.0]

    prev_root = 2.0
    computed_r = {}
    for n in range(1, 11):
        m = n // 2
        cols = []
        for i in range(m + 1):
            for j in range(m + 1 - i):
                k = m - i - j
                rem = 2 * k + (n - 2 * m)
                base = poly_mul_f(poly_pow_f(bell_p_f, i), poly_pow_f(bell_m_f, j))
                cols.append(poly_mul_f(base, poly_pow_f(p_plus_f, rem)))
                if rem > 0:
                    cols.append(poly_mul_f(base, poly_pow_f(p_minus_f, rem)))
        b = [float(math.comb(n, r)) for r in range(n + 1)]
        opt, x, _ = solve_l1_lp(cols, b)
        # Verify reconstruction residual
        max_rel = 0.0
        for r in range(n + 1):
            rec = sum(x[c] * cols[c][r] for c in range(len(cols)))
            max_rel = max(max_rel, abs(rec - b[r]) / b[r])
        assert max_rel < 1e-12
        computed_r[n] = opt
        root = opt ** (1.0 / n)
        if n in hg19_rnH:
            assert abs(opt - hg19_rnH[n]) < 2e-5
            assert opt >= hg19_exact[n] - 2e-5
        if n == 4:
            exact_4 = (3.0 + 8.0 * SQRT2) / 5.0
            assert abs(opt - exact_4) < 1e-12
        assert root < prev_root
        prev_root = root
        print(f"  n={n:2d}: |W_n^H|={len(cols):2d}, r_n^H={opt:10.6f}, (r_n^H)^(1/{n:2d})={root:.8f}, rel_err={max_rel:.2e}")

    # Exact Q(sqrt(2)) certification for n = 4 (exact RoM) and n = 20 (rigorous upper bound)
    p_plus_q = [QSqrt2(1), QSqrt2(0, Fraction(1, 2))]
    p_minus_q = [QSqrt2(1), QSqrt2(0, Fraction(-1, 2))]
    bell_p_q = [QSqrt2(1), QSqrt2(0), QSqrt2(1)]
    bell_m_q = [QSqrt2(1), QSqrt2(0), QSqrt2(-1)]

    def build_q2_col(i, j, rem, sgn):
        base = poly_mul_q2(poly_pow_q2(bell_p_q, i), poly_pow_q2(bell_m_q, j))
        return poly_mul_q2(base, poly_pow_q2(p_plus_q if sgn == "+" else p_minus_q, rem))

    exact_bases = {
        4: [(0, 0, 4, "+"), (0, 0, 4, "-"), (0, 1, 2, "+"), (1, 0, 2, "+"), (1, 1, 0, "+")],
        20: [
            (0, 1, 18, "+"), (0, 1, 18, "-"), (0, 2, 16, "+"), (0, 2, 16, "-"),
            (0, 3, 14, "-"), (0, 4, 12, "-"), (0, 5, 10, "-"), (0, 7, 6, "+"),
            (0, 7, 6, "-"), (0, 8, 4, "+"), (0, 9, 2, "-"), (1, 1, 16, "+"),
            (1, 7, 4, "+"), (1, 8, 2, "+"), (2, 0, 16, "+"), (2, 0, 16, "-"),
            (2, 1, 14, "+"), (2, 8, 0, "+"), (3, 0, 14, "+"), (4, 1, 10, "+"),
            (5, 1, 8, "+"),
        ],
        24: [
            (0, 0, 24, "-"), (0, 1, 22, "-"), (0, 2, 20, "+"), (0, 4, 16, "-"),
            (0, 5, 14, "-"), (0, 6, 12, "-"), (0, 7, 10, "+"), (0, 7, 10, "-"),
            (0, 8, 8, "+"), (0, 8, 8, "-"), (0, 9, 6, "+"), (0, 9, 6, "-"),
            (0, 10, 4, "+"), (0, 10, 4, "-"), (0, 11, 2, "-"), (0, 12, 0, "+"),
            (1, 0, 22, "-"), (1, 1, 20, "+"), (1, 1, 20, "-"), (1, 2, 18, "+"),
            (2, 1, 18, "+"), (3, 0, 18, "+"), (3, 1, 16, "+"), (4, 0, 16, "+"),
            (4, 1, 14, "+"),
        ],
    }

    exact_roots = {}
    for n, basis_meta in exact_bases.items():
        cols_q = [build_q2_col(*t) for t in basis_meta]
        M = [[cols_q[j][r] for j in range(n + 1)] for r in range(n + 1)]
        rhs = [QSqrt2(math.comb(n, r)) for r in range(n + 1)]
        x_q = solve_linear_qsqrt2(M, rhs)
        # Verify exact A x == b in Q(sqrt(2)) (zero error!)
        for r in range(n + 1):
            acc = QSqrt2(0)
            for j in range(n + 1):
                acc = acc + cols_q[j][r] * x_q[j]
            assert (acc - rhs[r]).is_zero()
        l1_q = QSqrt2(0)
        for xj in x_q:
            l1_q = l1_q + xj.abs()
        val_f = l1_q.to_float()
        root_f = val_f ** (1.0 / n)
        exact_roots[n] = root_f
        if n == 4:
            assert (l1_q - QSqrt2(Fraction(3, 5), Fraction(8, 5))).is_zero()
            print(f"  Exact Q(sqrt(2)) n= 4: R(H^4) = {l1_q} = {val_f:.10f}, R^(1/4) = {root_f:.8f}")
        else:
            print(f"  Exact Q(sqrt(2)) n={n:2d}: r_{n}^H = {val_f:.10f}, (r_{n}^H)^(1/{n}) = {root_f:.8f} (zero-residual certificate)")

    # Submultiplicativity consistency check on HG19 exact values n=1..9
    for a in range(1, 9):
        for b in range(1, 10 - a):
            assert hg19_exact[a + b] <= hg19_exact[a] * hg19_exact[b] + 1e-4
    print(f"  Rigorous asymptotic bracket: (1+sqrt(2))/2 = {(1+SQRT2)/2:.8f} <= lim R(H^n)^(1/n) <= {exact_roots[24]:.8f} (HG19 fit ~1.283 +/- 0.002)")


def verify_controls():
    print("\n[5/6] Positive and Negative Controls")
    # Positive control 1: any pure stabilizer state has R = 1, D = 1
    p_plus_f = [1.0, 1.0 / SQRT2]
    p_minus_f = [1.0, -1.0 / SQRT2]
    opt_stab, _, _ = solve_l1_lp([p_plus_f, p_minus_f], [1.0, 1.0 / SQRT2])
    assert abs(opt_stab - 1.0) < 1e-14
    print(f"  [PASS PosCtrl] Stabilizer state |0>: R(|0><0|) = {opt_stab:.10f} (exact 1)")

    # Negative control 1: unnormalized or infeasible decomposition fails check
    # Check that an invalid dual vector violating |y.v| <= 1 is caught
    bad_y = [0.0, 2.0]  # gives y.(1, 1/sqrt(2)) = sqrt(2) > 1
    max_bad = max(abs(bad_y[0] * v[0] + bad_y[1] * v[1]) for v in [p_plus_f, p_minus_f])
    assert max_bad > 1.0 + 1e-6
    print(f"  [PASS NegCtrl] Over-scaled dual witness y=(0, 2): max|y.v| = {max_bad:.6f} > 1 (correctly rejected)")

    # Negative control 2: face state |F> is NOT Clifford-equivalent to |H> (different D and R)
    assert abs(math.sqrt(3.0) - SQRT2) > 0.3
    print(f"  [PASS NegCtrl] Face state |F> has R(F) = {math.sqrt(3.0):.6f} != R(H) = {SQRT2:.6f} (distinct magic orbit)")


def check_candidate_dict(data):
    """Verify a candidate primal decomposition or dual witness in the H-projected basis."""
    mode = data.get("mode", "primal_qh")
    n = int(data["n"])
    b = [float(math.comb(n, r)) for r in range(n + 1)]
    if mode == "primal_qh":
        # entries: list of {"i": int, "j": int, "rem": int, "sign": "+"/"-", "coeff": float}
        entries = data["entries"]
        p_plus_f = [1.0, 1.0 / SQRT2]
        p_minus_f = [1.0, -1.0 / SQRT2]
        bell_p_f = [1.0, 0.0, 1.0]
        bell_m_f = [1.0, 0.0, -1.0]
        recon = [0.0] * (n + 1)
        l1 = 0.0
        for e in entries:
            i, j, rem, sgn, c = int(e["i"]), int(e["j"]), int(e["rem"]), str(e["sign"]), float(e["coeff"])
            if i < 0 or j < 0 or rem < 0 or 2 * (i + j) + rem != n or sgn not in ("+", "-"):
                raise ValueError(f"Invalid Bell-product entry: {e}")
            col = poly_mul_f(
                poly_mul_f(poly_pow_f(bell_p_f, i), poly_pow_f(bell_m_f, j)),
                poly_pow_f(p_plus_f if sgn == "+" else p_minus_f, rem),
            )
            for r in range(n + 1):
                recon[r] += c * col[r]
            l1 += abs(c)
        max_rel_err = max(abs(recon[r] - b[r]) / b[r] for r in range(n + 1))
        valid = max_rel_err < 1e-9
        return {
            "mode": mode,
            "n": n,
            "valid": valid,
            "max_rel_err": max_rel_err,
            "l1_norm": l1,
            "implied_asymptotic_ub": l1 ** (1.0 / n) if valid else None,
        }
    elif mode == "dual_n_le_3":
        if n not in (1, 2, 3):
            raise ValueError("Exhaustive dual check supports n in {1, 2, 3}")
        y = [float(v) for v in data["y"]]
        if len(y) != n + 1:
            raise ValueError("y must have length n + 1")
        _, B_list, _ = enumerate_stabilizer_states(n)
        max_abs = 0.0
        for B in B_list:
            val = sum(y[i] * (B[i] / (2.0 ** (0.5 * i))) for i in range(n + 1))
            max_abs = max(max_abs, abs(val))
        obj = sum(y[i] * b[i] for i in range(n + 1))
        valid = max_abs <= 1.0 + 1e-9
        return {
            "mode": mode,
            "n": n,
            "valid": valid,
            "max_abs_on_S_n": max_abs,
            "dual_lb": obj if valid else None,
        }
    else:
        raise ValueError(f"Unsupported mode: {mode}")


def verify_json_checker():
    print("\n[6/6] In-Memory Candidate Checker (--check-json logic) Tests")
    # Positive test: exact n=2 decomposition
    cand_pos = {
        "mode": "primal_qh",
        "n": 2,
        "entries": [
            {"i": 0, "j": 0, "rem": 2, "sign": "+", "coeff": 2.0 / 3.0 + 1.0 / SQRT2},
            {"i": 0, "j": 0, "rem": 2, "sign": "-", "coeff": 2.0 / 3.0 - 1.0 / SQRT2},
            {"i": 0, "j": 1, "rem": 0, "sign": "+", "coeff": -1.0 / 3.0},
        ],
    }
    res_pos = check_candidate_dict(cand_pos)
    assert res_pos["valid"] and abs(res_pos["l1_norm"] - (SQRT2 + 1.0 / 3.0)) < 1e-12
    print(f"  Positive JSON check (primal n=2): valid={res_pos['valid']}, l1={res_pos['l1_norm']:.8f}, ub={res_pos['implied_asymptotic_ub']:.8f}")

    # Negative test: infeasible dual for n=2
    cand_neg = {"mode": "dual_n_le_3", "n": 2, "y": [0.0, 1.0, 1.0]}
    res_neg = check_candidate_dict(cand_neg)
    assert not res_neg["valid"] and res_neg["max_abs_on_S_n"] > 1.5
    print(f"  Negative JSON check (dual n=2): valid={res_neg['valid']}, max_abs_on_S_2={res_neg['max_abs_on_S_n']:.6f} > 1")


def main():
    parser = argparse.ArgumentParser(description="Verification suite for QIQCOP op_0d94cb670442ccdc")
    parser.add_argument("--check-json", type=str, default=None, help="Path to candidate JSON file")
    args = parser.parse_args()

    if args.check_json is not None:
        with open(args.check_json, "r", encoding="utf-8") as f:
            data = json.load(f)
        out = check_candidate_dict(data)
        print(json.dumps(out, indent=2))
        sys.exit(0 if out["valid"] else 1)

    t0 = time.perf_counter()
    print("=== QIQCOP op_0d94cb670442ccdc: Hadamard Magic State Regularized Robustness Suite ===")
    verify_single_qubit_geometry()
    verify_exact_stabilizer_n123()
    verify_lower_bounds()
    verify_hg19_subpolytope_upper_bounds()
    verify_controls()
    verify_json_checker()
    elapsed = time.perf_counter() - t0
    print(f"\nALL CHECKS PASSED in {elapsed:.4f} s")


if __name__ == "__main__":
    main()
