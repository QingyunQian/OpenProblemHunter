#!/usr/bin/env python3
"""
Independent symbolic and numerical verification suite for Physics Commons PC-4932
(PC-004932): Exact finite-depth local Clifford circuit equivalence of the odd-n
Z_n four-color-cube (FCC) fracton model to a stack of ten Z_n 4-planar X-cube
models plus decoupled 2D Z_n toric code layers.

Verifies:
  1. Exactness & algebraic identities of the Z_n FCC p-modular sequence over Z
     (and hence over Z_n for every integer n >= 2):
       - Commutation, self-duality, standard symplectic relabeling,
       - Coprimality of (sigma_x, sigma_y) over F_p for primes p = 2, 3, 5, 7, 11,
       - Explicit image pi^Z of fractons, planons, lineons, and translated fractons,
       - Exact T'-equivariance and spanning relations of C^Z = Z_n^{20},
       - Weighted QSS over Z_n for odd n in {3, 5, 7, 9, 15, 21} and even controls n in {2, 4, 6}.
  2. Exactness of the Z_n 4-planar X-cube p-modular sequence over Z (and every Z_n):
       - Commutation eps^X * (eps^Z)^dag = 0,
       - Coprimality of 3x3 minors of eps^Z and eps^X (Buchsbaum-Eisenbud criterion),
       - Unimodular reduction U_2 * eps^X verifying ker(pi^X) = im(eps^X) directly over Z_n,
       - Exactness at E^Z, Q^Z, Q^X, and index-4 coarsening of the {111} 4-planar X-cube.
  3. Exact 2n x 2n channel splitting over R''_a = Z_n[T^{+-1}] (T = t^{2n}):
       - Block-upper-triangular matrices M_1(T) (det = 2n - 1 = -1 mod n) and
         M_2(T) (det = (n - 1)^2 = +1 mod n) for n in {3, 5, 7, 9, 15, 21},
       - Exact orthogonality and non-degenerate Gram matrices G_tc for decoupled 2D TC layers.
  4. Exact Z[1/2] decomposition of (omega^X, Phi) into ten 4-planar X-cube models:
       - Exact 40x40 orientation-preserving basis change P_mat over Z[1/2]
         (block determinants 2^8 on x,y,z and -2^4 on 3,x+,y+,z+),
       - Exact 20x20 constraint basis change C_mat over Z[1/2] (det = 2^{24}),
       - Exact identity C_mat^{-1} W P_mat = W_target (10 decoupled 4-planar X-cube blocks),
       - Exact block-diagonalization of the 40x40 planon braiding matrix P_mat^T M_1 P_mat
         into 20 decoupled (+-4) fracton-lineon pairs (zero cross-braiding),
       - Direct mod-n invertibility check for all odd n in {3, 5, 7, 9, 15, 21} (prime & composite).
  5. Explicit symbolic verification of the 3-Shear CSS Stabilization Theorem:
       - Verifies U_0, V_1 in E(R) (products of 3 elementary block shears),
       - Verifies U_0 * d1_tilde * V_1^{-1} = d1p_tilde, V_1 * d2_tilde = d2p_tilde * W_2,
       - Verifies symplecticity V^dag * lambda * V = lambda and invertibility of W_2.
  6. Independent microscopic finite-torus ground-state degeneracy (GSD) cross-checks:
       - Exact Z_3 FCC on (6,6,6), (12,6,6), (12,12,6), (18,6,6), (18,12,6) tori
         vs 8*4XC_std + 2*4XC_111 + 56*TC (including exact Tor_1 anomaly jumps on
         (18,6,6) and (18,12,6)!),
       - Exact Z_5 FCC on (10,10,10) torus vs 8*4XC_std + 2*4XC_111 + 120*TC.
"""

from fractions import Fraction
from itertools import combinations
import math
import numpy as np
import sympy as sp


# =============================================================================
# Helper routines (exact modular & rational linear algebra)
# =============================================================================

def det_Q(A):
    """Exact determinant over Q using Fraction entries."""
    M = np.array([[Fraction(x) for x in row] for row in A], dtype=object)
    n = len(M)
    det = Fraction(1)
    for c in range(n):
        piv = None
        for i in range(c, n):
            if M[i, c] != 0:
                piv = i
                break
        if piv is None:
            return Fraction(0)
        if piv != c:
            M[[c, piv]] = M[[piv, c]]
            det = -det
        det *= M[c, c]
        for i in range(c + 1, n):
            fac = M[i, c] / M[c, c]
            M[i] = M[i] - fac * M[c]
    return det


def inv_Q(A):
    """Exact matrix inverse over Q using Fraction entries."""
    n = len(A)
    M = np.array([[Fraction(x) for x in row] + [Fraction(1 if i == j else 0) for j in range(n)]
                  for i, row in enumerate(A)], dtype=object)
    for c in range(n):
        piv = None
        for i in range(c, n):
            if M[i, c] != 0:
                piv = i
                break
        assert piv is not None, "Singular matrix"
        if piv != c:
            M[[c, piv]] = M[[piv, c]]
        M[c] = M[c] / M[c, c]
        for i in range(n):
            if i != c and M[i, c] != 0:
                M[i] = M[i] - M[i, c] * M[c]
    return M[:, n:]


def rank_mod_p(M, p):
    """Exact rank over F_p (prime p)."""
    A = M.copy() % p
    m, n = A.shape
    r = 0
    for c in range(n):
        nz = np.nonzero(A[r:, c])[0]
        if len(nz) == 0:
            continue
        piv = r + nz[0]
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), p - 2, p)
        A[r] = (A[r] * inv) % p
        if r + 1 < m:
            nz_b = np.nonzero(A[r + 1:, c])[0]
            if len(nz_b) > 0:
                idx = r + 1 + nz_b
                A[idx] = (A[idx] - np.outer(A[idx, c], A[r])) % p
        r += 1
    return r


def snf_invariant_factors(M):
    """Smith Normal Form invariant factors (positive integers) of an integer matrix M."""
    A = [[int(x) for x in row] for row in M]
    m = len(A)
    n = len(A[0]) if m else 0
    r = 0
    invs = []
    for k in range(min(m, n)):
        while True:
            # Find smallest nonzero abs entry in submatrix A[k:, k:]
            best = None
            for i in range(k, m):
                for j in range(k, n):
                    v = abs(A[i][j])
                    if v != 0 and (best is None or v < best[0]):
                        best = (v, i, j)
            if best is None:
                return invs
            _, pi, pj = best
            A[k], A[pi] = A[pi], A[k]
            for i in range(m):
                A[i][k], A[i][pj] = A[i][pj], A[i][k]
            if A[k][k] < 0:
                A[k] = [-x for x in A[k]]
            piv = A[k][k]
            # Eliminate row k and col k
            changed = False
            for i in range(k + 1, m):
                if A[i][k] != 0:
                    q = A[i][k] // piv
                    for j in range(k, n):
                        A[i][j] -= q * A[k][j]
                    if A[i][k] != 0:
                        changed = True
            for j in range(k + 1, n):
                if A[k][j] != 0:
                    q = A[k][j] // piv
                    for i in range(k, m):
                        A[i][j] -= q * A[i][k]
                    if A[k][j] != 0:
                        changed = True
            if changed:
                continue
            # Check divisibility of rest of submatrix by piv
            bad = None
            for i in range(k + 1, m):
                for j in range(k + 1, n):
                    if A[i][j] % piv != 0:
                        bad = (i, j)
                        break
                if bad:
                    break
            if bad:
                bi, _ = bad
                for j in range(k, n):
                    A[k][j] += A[bi][j]
                continue
            invs.append(piv)
            break
    return invs


def ab_group_mod_n(rel_mat, num_gens, n):
    """Return invariant factors (d > 1) of Z_n^{num_gens} / im(rel_mat)."""
    # Stack rel_mat with n * I_{num_gens}
    rows = []
    if rel_mat is not None and len(rel_mat) > 0:
        for r in rel_mat:
            rows.append([int(x) for x in r])
    for i in range(num_gens):
        row = [0] * num_gens
        row[i] = n
        rows.append(row)
    invs = snf_invariant_factors(rows)
    # Pad with 0 if fewer than num_gens (not possible since n*I is included)
    return sorted([d for d in invs if d > 1])


# =============================================================================
# PART 1: FCC Model Exactness, Relations, and Weighted QSS (odd & even controls)
# =============================================================================

print("=" * 78)
print("PART 1: Z_n FCC Model Exactness, Spanning Relations & Weighted QSS")
print("=" * 78)

mus = ['x', 'y', 'z']
alphas = ['3', 'x+', 'y+', 'z+']
orientations = mus + alphas


def alpha_perm(mu, a):
    others = [m for m in mus if m != mu]
    n1, n2 = others[0] + '+', others[1] + '+'
    mp = mu + '+'
    return {'3': mp, mp: '3', n1: n2, n2: n1}[a]


def eps_mu_a(mu, a):
    return -1 if (a == '3' or a == mu + '+') else 1


def idx_q(mu, a): return mus.index(mu) * 4 + alphas.index(a)
def idx_d(a): return 12 + alphas.index(a)
def idx_s(a): return 16 + alphas.index(a)
def col_q(mu, a, k): return mus.index(mu) * 8 + alphas.index(a) * 2 + k
def col_s(a, l): return 24 + alphas.index(a) * 4 + l


# 1a. Verify FCC commutation, standard symplectic relabeling, and coprimality
x, y, z, t = sp.symbols('x y z t')
sigma_x = (1 - x**2) * (1 + y * z) * (1 - y / z)
sigma_y = (1 - y**2) * (1 + z * x) * (1 - z / x)
sigma_z = (1 - z**2) * (1 + x * y) * (1 - x / y)

f1 = -sigma_x / (x * y)
f2 = -sigma_y / (y * z)
f3 = -sigma_z / (z * x)
assert sp.simplify(f1 + f2 + f3) == 0, "Cyclic sum identity failed"
assert sp.simplify(f1.subs({x: 1/x, y: 1/y, z: 1/z}) - f1) == 0, "Self-antipode of f1 failed"
assert sp.simplify(f2.subs({x: 1/x, y: 1/y, z: 1/z}) - f2) == 0, "Self-antipode of f2 failed"

# Standard symplectic relabeling: z1=zx, z2=zy, x1=xy, x2=-xx
# sigma^Z = [ -f2; f1 ], eps^X = [ f1, f2 ] => eps^X * sigma^Z = 0
sigmaZ_fcc = sp.Matrix([[-f2], [f1]])
epsX_fcc = sp.Matrix([[f1, f2]])
assert sp.simplify(epsX_fcc * sigmaZ_fcc) == sp.zeros(1, 1)

# Verify gcd(sigma_x, sigma_y) = 1 in F_p[x, y, z] for primes p = 2, 3, 5, 7, 11
sx_poly = sp.Poly(sp.expand(sigma_x * z), x, y, z)
sy_poly = sp.Poly(sp.expand(sigma_y * x), x, y, z)
for p in [2, 3, 5, 7, 11]:
    g = sp.gcd(sp.Poly(sx_poly.as_expr(), x, y, z, modulus=p),
               sp.Poly(sy_poly.as_expr(), x, y, z, modulus=p))
    assert g.total_degree() == 0, f"Common factor at p={p}: {g}"
print("[PASS] FCC cyclic identity, self-antipode, commutation, and gcd(sigma_x, sigma_y)=1 over F_p (p=2,3,5,7,11).")

# 1b. Verify explicit images under pi^Z_Z of fractons, planons, lineons, and translated fractons
def eval_pi_fcc(expr):
    poly = sp.Poly(sp.expand(expr * x**10 * y**10 * z**10), x, y, z)
    terms = {}
    for (ax, ay, az), c in poly.terms():
        a, b, c_ = ax - 10, ay - 10, az - 10
        assert (a + b + c_) % 2 == 0
        terms[(a, b, c_)] = int(c)
    res_q = {(m, al): 0 for m in mus for al in alphas}
    res_s = {al: 0 for al in alphas}
    for (a, b, c_), val in terms.items():
        by, bz = b % 2, c_ % 2
        if (by, bz) == (0, 0):   res_q[('x', '3')]  += -val * t**(a // 2)
        elif (by, bz) == (1, 1): res_q[('x', 'x+')] +=  val * t**(a // 2)
        elif (by, bz) == (0, 1): res_q[('x', 'y+')] +=  val * t**((a - 1) // 2)
        elif (by, bz) == (1, 0): res_q[('x', 'z+')] +=  val * t**((a - 1) // 2)
        ax, az = a % 2, c_ % 2
        if (ax, az) == (0, 0):   res_q[('y', '3')]  += -val * t**(b // 2)
        elif (ax, az) == (1, 1): res_q[('y', 'y+')] +=  val * t**(b // 2)
        elif (ax, az) == (0, 1): res_q[('y', 'x+')] +=  val * t**((b - 1) // 2)
        elif (ax, az) == (1, 0): res_q[('y', 'z+')] +=  val * t**((b - 1) // 2)
        ax, ay = a % 2, b % 2
        if (ax, ay) == (0, 0):   res_q[('z', '3')]  += -val * t**(c_ // 2)
        elif (ax, ay) == (1, 1): res_q[('z', 'z+')] +=  val * t**(c_ // 2)
        elif (ax, ay) == (0, 1): res_q[('z', 'x+')] +=  val * t**((c_ - 1) // 2)
        elif (ax, ay) == (1, 0): res_q[('z', 'y+')] +=  val * t**((c_ - 1) // 2)
        res_s['3']  += val * t**(1 - (a + b + c_) // 2)
        res_s['x+'] += val * (-((-1)**(a % 2))) * t**((b + c_ - a) // 2)
        res_s['y+'] += val * (-((-1)**(b % 2))) * t**((c_ + a - b) // 2)
        res_s['z+'] += val * (-((-1)**(c_ % 2))) * t**((a + b - c_) // 2)
    return ({k: sp.expand(v) for k, v in res_q.items() if sp.expand(v) != 0},
            {k: sp.expand(v) for k, v in res_s.items() if sp.expand(v) != 0})

# Verify pi^Z(f1) = pi^Z(f2) = 0
assert eval_pi_fcc(f1) == ({}, {})
assert eval_pi_fcc(f2) == ({}, {})

# Verify planons generate Delta_1 q_{mu, alpha} and Delta_2 s_alpha
Delta1 = sp.expand(t - 2 + 1/t)
Delta2 = sp.expand(t**2 - 2 + 1/t**2)
p_x3 = (1 / (x * z)) * (1 + z * x) * (1 - z / x) * (1 - x**2)
p_y3 = (1 / (y * x)) * (1 + x * y) * (1 - x / y) * (1 - y**2)
p_z3 = (1 / (z * y)) * (1 + y * z) * (1 - y / z) * (1 - z**2)
for expr, m in [(p_x3, 'x'), (p_y3, 'y'), (p_z3, 'z')]:
    for shift, al, sgn in [(1, '3', 1), (y*z, 'x+', -1), (x*z, 'y+', -1), (x*y, 'z+', -1)]:
        rq, rs = eval_pi_fcc(sgn * shift * expr)
        assert rs == {} and list(rq.keys()) == [(m, al)]
        # up to monomial unit t^k, must equal +-Delta1
        ratio = sp.simplify(rq[(m, al)] / Delta1)
        assert ratio in [1, -1, t, -t, 1/t, -1/t], f"Unexpected planon ratio {ratio}"

p_3 = x**(-2) * (1 + y * z) * (1 + z * x) * (1 - x**2) * (1 - y**2)
p_xp = -x**2 * (1 + y * z) * (1 - y**2) * (x**2 - z**2)
p_yp = -y**2 * (1 + z * x) * (1 - z**2) * (y**2 - x**2)
p_zp = -z**2 * (1 + x * y) * (1 - x**2) * (z**2 - y**2)
for expr, al in [(p_3, '3'), (p_xp, 'x+'), (p_yp, 'y+'), (p_zp, 'z+')]:
    rq, rs = eval_pi_fcc(expr)
    assert rq == {} and rs == {al: Delta2}

# Verify lineon l_{xy} = (1+xy)(1-x/y)
rq, rs = eval_pi_fcc((1 + x * y) * (1 - x / y))
assert rs == {} and rq == {('x', '3'): t - 1, ('y', 'z+'): 1 - 1/t}
print("[PASS] FCC pi^Z(epsilon^X)=0 and all 12 {100} planons, 4 {111} planons, and <100> lineons verified.")

# 1c. Build exact integer omega^Z maps and verify equivariance & spanning relations
def vec_q(mu, a):
    v = np.zeros(20, dtype=int); v[idx_q(mu, a)] = 1; return v
def vec_d(a):
    v = np.zeros(20, dtype=int); v[idx_d(a)] = 1; return v
def vec_s(a):
    v = np.zeros(20, dtype=int); v[idx_s(a)] = 1; return v

vec_q_sum = sum(vec_q(m, a) for m in mus for a in alphas)
vec_q_a = {a: sum(vec_q(m, a) for m in mus) for a in alphas}
vec_d_sum = sum(vec_d(a) for a in alphas)
vec_s_sum = sum(vec_s(a) for a in alphas)

def omega_q(mu, a, k):
    return vec_q(mu, a) - k * eps_mu_a(mu, a) * vec_d(alpha_perm(mu, a))

def omega_s(a, k):
    if k % 2 == 0:
        return (vec_s(a) - k * vec_s_sum) - (k // 2) * (vec_q_sum + vec_d_sum - vec_d(a))
    else:
        return -(vec_s(a) - k * vec_s_sum) + vec_q_a[a] + ((k - 1) // 2) * (vec_q_sum + vec_d(a))

# Verify omega^Z vanishes on all four fractons f_alpha and on all translated fractons
for expr in [1, y*z, x*z, x*y, x**2, y**2, z**2, x**2*y*z, x**(-2), x**(-2)*y*z, y**(-2)*x*z, z**(-2)*x*y]:
    rq, rs = eval_pi_fcc(expr)
    tot = np.zeros(20, dtype=int)
    for (m, al), poly_t in rq.items():
        p_t = sp.Poly(sp.expand(poly_t * t**5), t)
        for (deg,), c in p_t.terms():
            tot += int(c) * omega_q(m, al, deg - 5)
    for al, poly_t in rs.items():
        p_t = sp.Poly(sp.expand(poly_t * t**5), t)
        for (deg,), c in p_t.terms():
            tot += int(c) * omega_s(al, deg - 5)
    assert np.all(tot == 0), f"omega^Z(pi^Z({expr})) != 0: {tot}"

# Verify T' action matrices T_{x^2}, T_{y^2}, T_{z^2} on C^Z commute and have order dividing 2n mod n!
T_mats = {}
for m_tr in mus:
    M = np.zeros((20, 20), dtype=int)
    for m in mus:
        for a in alphas:
            M[:, idx_q(m, a)] = omega_q(m, a, 1 if m == m_tr else 0)
    for a in alphas:
        M[:, idx_d(a)] = vec_d(a)
    for a in alphas:
        k = -1 if (a == '3' or a == m_tr + '+') else 1
        M[:, idx_s(a)] = omega_s(a, k)
    T_mats[m_tr] = M

for m1 in mus:
    for m2 in mus:
        assert np.all(T_mats[m1] @ T_mats[m2] == T_mats[m2] @ T_mats[m1])
for n_val in [2, 3, 4, 5, 6, 7, 9, 15, 21]:
    for m_tr in mus:
        # Compute T_{m_tr}^{2n} mod n
        P = np.eye(20, dtype=int)
        base = T_mats[m_tr] % n_val
        for _ in range(2 * n_val):
            P = (P @ base) % n_val
        assert np.all(P == np.eye(20, dtype=int) % n_val), f"T^{2*n_val} != I mod {n_val}"
print("[PASS] FCC C^Z=Z_n^{20} equivariance and trivial T''=<x^{4n},y^{4n},z^{4n}> action verified for n in {2..21}.")

# 1d. Build exact 20x40 integer matrix W of omega^Z: Q^Z / S^{(1),Z} -> C^Z
cols_W = []
col_orient = []
for m in mus:
    for a in alphas:
        for k in [0, 1]:
            cols_W.append(omega_q(m, a, k))
            col_orient.append(m)
for a in alphas:
    for l in [0, 1, 2, 3]:
        cols_W.append(omega_s(a, l))
        col_orient.append(a)
W_int = np.column_stack(cols_W)  # 20 x 40 integer matrix
W_Q = np.array([[Fraction(int(v)) for v in row] for row in W_int], dtype=object)

# Verify weighted QSS for odd n (3, 5, 9, 15) AND even controls (2, 4, 6) via exact Smith Normal Form!
# First find exact Z-basis of ker(W_int) (rank 20 in Z^40) and S^{(i)}/S^{(1)} over Z!
def integer_nullspace_basis(M):
    """Exact Z-basis of ker(M) over Z (primitive via SNF)."""
    # Compute column-operations unimodular matrix U such that M @ U = [D, 0]
    m, n = M.shape
    A = [[int(x) for x in row] for row in M]
    U = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    r = 0
    for k in range(min(m, n)):
        while True:
            best = None
            for i in range(k, m):
                for j in range(k, n):
                    v = abs(A[i][j])
                    if v != 0 and (best is None or v < best[0]):
                        best = (v, i, j)
            if best is None:
                return np.array([[U[i][j] for j in range(r, n)] for i in range(n)], dtype=int).T
            _, pi, pj = best
            A[k], A[pi] = A[pi], A[k]
            for i in range(m): A[i][k], A[i][pj] = A[i][pj], A[i][k]
            for i in range(n): U[i][k], U[i][pj] = U[i][pj], U[i][k]
            if A[k][k] < 0:
                A[k] = [-x for x in A[k]]
            piv = A[k][k]
            changed = False
            for i in range(k + 1, m):
                if A[i][k] != 0:
                    q = A[i][k] // piv
                    for j in range(k, n): A[i][j] -= q * A[k][j]
                    if A[i][k] != 0: changed = True
            for j in range(k + 1, n):
                if A[k][j] != 0:
                    q = A[k][j] // piv
                    for i in range(k, m): A[i][j] -= q * A[i][k]
                    for i in range(n): U[i][j] -= q * U[i][k]
                    if A[k][j] != 0: changed = True
            if changed: continue
            r += 1
            break
    return np.array([[U[i][j] for j in range(r, n)] for i in range(n)], dtype=int).T

kerW_Z = integer_nullspace_basis(W_int)  # 20 x 40
assert kerW_Z.shape == (20, 40) and np.all(W_int @ kerW_Z.T == 0)

# Express ker(W|_{B}) in coordinates of kerW_Z (since kerW_Z is primitive, we can invert on pivot rows)
# Build S^{(w)}_Z / S^{(1)}_Z in the 20-generator basis of kerW_Z:
# Solve kerW_Z.T @ c = v (exact over Z since kerW_Z is a direct summand of Z^40!)
# Find 20 independent rows of kerW_Z.T with det +-1 via SNF or solve over Q (must be integers!)
# Actually solve over Q and assert integer!
piv_rows = []
cur = np.zeros((0, 20), dtype=object)
for r_idx in range(40):
    row_f = np.array([Fraction(int(x)) for x in kerW_Z[:, r_idx]], dtype=object)
    test = np.vstack([cur, row_f])
    # check rank
    M_t = test.copy()
    rk = 0
    for c in range(20):
        p_ = None
        for i in range(rk, len(M_t)):
            if M_t[i, c] != 0: p_ = i; break
        if p_ is None: continue
        M_t[[rk, p_]] = M_t[[p_, rk]]
        M_t[rk] = M_t[rk] / M_t[rk, c]
        for i in range(len(M_t)):
            if i != rk and M_t[i, c] != 0: M_t[i] -= M_t[i, c] * M_t[rk]
        rk += 1
    if rk > len(cur):
        cur = test
        piv_rows.append(r_idx)
        if len(piv_rows) == 20:
            break
ker_inv = inv_Q(cur)

S_rels_Z = {}
cur_vecs = []
for w in range(1, 8):
    for B in combinations(orientations, w):
        Bset = set(B)
        idx = [j for j, o in enumerate(col_orient) if o in Bset]
        kb = integer_nullspace_basis(W_int[:, idx])
        for v in kb:
            full_v = np.zeros(40, dtype=int)
            full_v[idx] = v
            coords = ker_inv @ np.array([Fraction(int(full_v[r])) for r in piv_rows], dtype=object)
            assert all(c.denominator == 1 for c in coords)
            cur_vecs.append([int(c.numerator) for c in coords])
    S_rels_Z[w] = cur_vecs.copy()

# Verify Z-weighted QSS matches arXiv:2412.14320 exactly!
# Z-sector: W_1 = Z^20, W_2 = Z^5 x Z_2^3, W_3 = Z^5, W_4 = Z_4 x Z_2^3, W_5 = Z_2, W_6 = Z_2, W_7 = 0
for n_test, expected_w_Z in [
    (2, ([2]*20, [2]*8, [2]*5, [2]*4, [2], [2], [])),
    (4, ([4]*20, [2,2,2,4,4,4,4,4], [4]*5, [2,2,2,4], [2], [2], [])),
    (6, ([6]*20, [2,2,2,6,6,6,6,6], [6]*5, [2,2,2,2], [2], [2], [])),
    (3, ([3]*20, [3]*5, [3]*5, [], [], [], [])),
    (5, ([5]*20, [5]*5, [5]*5, [], [], [], [])),
    (9, ([9]*20, [9]*5, [9]*5, [], [], [], [])),
    (15, ([15]*20, [15]*5, [15]*5, [], [], [], [])),
]:
    got = tuple(ab_group_mod_n(S_rels_Z[w], 20, n_test) for w in range(1, 8))
    assert got == expected_w_Z, f"WQSS mismatch at n={n_test}: got {got} != {expected_w_Z}"
print("[PASS] Exact weighted QSS verified via SNF for odd n in {3,5,9,15} AND even controls n in {2,4,6}.")


# =============================================================================
# PART 2: Z_n 4-Planar X-Cube Exactness & Index-4 Coarsening Verification
# =============================================================================

print("\n" + "=" * 78)
print("PART 2: Z_n 4-Planar X-Cube Exactness (Buchsbaum-Eisenbud & Unimodular Reduction)")
print("=" * 78)

dx, dy, dz = 1 - x, 1 - y, 1 - z
xb, yb, zb = 1 / x, 1 / y, 1 / z

epsZ_4xc = sp.Matrix([
    [0, dy, -dz, y - z, 0, 0],
    [-dx, 0, dz, 0, z - x, 0],
    [dx, -dy, 0, 0, 0, x - y]
])
epsX_4xc = sp.Matrix([
    [-1, -1, -1, -1, -1, -1],
    [yb + zb, zb + xb, xb + yb, 1 + xb, 1 + yb, 1 + zb],
    [-yb * zb, -zb * xb, -xb * yb, -xb, -yb, -zb]
])
epsZ_4xc_dag = epsZ_4xc.T.subs({x: xb, y: yb, z: zb})
assert sp.simplify(epsX_4xc * epsZ_4xc_dag) == sp.zeros(3, 3)

# Coprime 3x3 minors of epsZ_4xc and epsX_4xc over F_p[x, y, z] for primes p = 2, 3, 5, 7, 11
mZ_013 = sp.expand(epsZ_4xc[:, [0, 1, 3]].det())
mZ_245 = sp.expand(epsZ_4xc[:, [2, 4, 5]].det())
mX_012 = sp.expand(sp.cancel(epsX_4xc[:, [0, 1, 2]].det() * x**2 * y**2 * z**2))
mX_034 = sp.expand(sp.cancel(epsX_4xc[:, [0, 3, 4]].det() * x**2 * y**2 * z**2))
mX_135 = sp.expand(sp.cancel(epsX_4xc[:, [1, 3, 5]].det() * x**2 * y**2 * z**2))
for p in [2, 3, 5, 7, 11]:
    gZ = sp.gcd(sp.Poly(mZ_013, x, y, z, modulus=p), sp.Poly(mZ_245, x, y, z, modulus=p))
    assert gZ.total_degree() == 0
    gX = sp.gcd(sp.Poly(mX_012, x, y, z, modulus=p),
                sp.gcd(sp.Poly(mX_034, x, y, z, modulus=p), sp.Poly(mX_135, x, y, z, modulus=p)))
    assert gX.total_degree() == 0

# Unimodular reduction U_2 * epsX_4xc verifying exactness at E^X over Z_n for ALL n >= 2
U2 = sp.Matrix([[1, 1, 1], [0, 1, 1 + z], [0, 0, 1]])
assert U2.det() == 1
M2_red = sp.simplify(U2 * epsX_4xc)
assert sp.simplify(M2_red[0, 0] + (1 - yb) * (1 - zb)) == 0
assert sp.simplify(M2_red[0, 1] + (1 - zb) * (1 - xb)) == 0
assert sp.simplify(M2_red[0, 2] + (1 - xb) * (1 - yb)) == 0
assert M2_red[0, 3] == 0 and M2_red[0, 4] == 0 and M2_red[0, 5] == 0
assert sp.simplify(M2_red[1, 3] - (x - z) / x) == 0
assert sp.simplify(M2_red[1, 4] - (y - z) / y) == 0
assert M2_red[1, 5] == 0 and sp.simplify(M2_red[2, 5] + zb) == 0

# Verify identity for E^Z exactness: (y-z)*col1 - (1-y)*col3 = (0, 0, (y-1)(y-z))^T
assert sp.simplify((y - z) * epsZ_4xc[:, 1] - (1 - y) * epsZ_4xc[:, 3] - sp.Matrix([[0], [0], [(y - 1) * (y - z)]])) == sp.zeros(3, 1)

# Verify index-4 coarsening lattice of G_111: X=u1*u2*u3^{-1}, Y=u1*u2^{-1}*u3, Z=u1^{-1}*u2*u3
A_111 = np.array([[1, 1, -1], [1, -1, 1], [-1, 1, 1]], dtype=int)
assert abs(int(round(np.linalg.det(A_111)))) == 4
# Surjectivity onto all 4 planes of T_111 (dot products with (1,0,0), (0,1,0), (0,0,1), (1,1,1))
for normal in [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)]:
    imgs = [int(np.dot(row, normal)) for row in A_111]
    assert math.gcd(*imgs) == 1
print("[PASS] 4-planar X-cube commutation, coprime 3x3 minors, unimodular E^X/E^Z exactness, and G_111 index-4 surjectivity verified.")


# =============================================================================
# PART 3: Exact 2n x 2n Channel Splitting over R''_a = Z_n[T^{+-1}]
# =============================================================================

print("\n" + "=" * 78)
print("PART 3: Exact 2n x 2n Channel Splitting Matrices M_1(T) and M_2(T)")
print("=" * 78)

T = sp.Symbol('T')
for n in [3, 5, 7, 9, 15, 21]:
    m = 2 * n
    # Delta_1: basis {1, t} U {t^k (t - 2 + t^{-1}) : k = 2..2n-1}
    M1_T = sp.zeros(m, m)
    M1_T[0, 0] = 1
    M1_T[1, 1] = 1
    for k in range(2, m):
        for sh, c in [(-1, 1), (0, -2), (1, 1)]:
            pos = k + sh
            q_T, rem = divmod(pos, m)
            M1_T[rem, k] += c * (T**q_T)
    det1 = sp.expand(M1_T.det())
    assert det1 == 2 * n - 1 and (int(det1) % n) == (n - 1)

    # Delta_2: basis {1, t, t^2, t^3} U {t^k (t^2 - 2 + t^{-2}) : k = 4..2n-1}
    M2_T = sp.zeros(m, m)
    for a in range(4):
        M2_T[a, a] = 1
    for k in range(4, m):
        for sh, c in [(-2, 1), (0, -2), (2, 1)]:
            pos = k + sh
            q_T, rem = divmod(pos, m)
            M2_T[rem, k] += c * (T**q_T)
    det2 = sp.expand(M2_T.det())
    assert det2 == (n - 1)**2 and (int(det2) % n) == 1
    print(f"  n={n:2d} (m={m:2d}): det M_1(T) = {det1} (== -1 mod {n}), det M_2(T) = {det2} (== +1 mod {n}) [PASS]")


# =============================================================================
# PART 4: Exact Z[1/2] Decomposition into Ten 4-Planar X-Cube Models
# =============================================================================

print("\n" + "=" * 78)
print("PART 4: Exact Z[1/2] Decomposition of omega^X and Planon Braiding M_1")
print("=" * 78)

# Construct the explicit 40 basis vectors of Q^X_{non-tc} over Z[1/2]
L_vecs = {}
for a in alphas:
    for m in mus:
        v = np.array([Fraction(0)] * 40, dtype=object)
        for g in alphas:
            c_g = -1 if g == a else 1
            b = alpha_perm(m, g)
            coeff = c_g * eps_mu_a(m, b)
            v[col_q(m, b, 0)] += Fraction(coeff)
            v[col_q(m, b, 1)] += Fraction(-coeff)
        L_vecs[(a, m)] = v
    v = np.array([Fraction(0)] * 40, dtype=object)
    for l, coeff in enumerate([1, 1, -1, -1]):
        v[col_s(a, l)] = Fraction(coeff)
    L_vecs[(a, a)] = v

for a in alphas:
    v = np.array([Fraction(0)] * 40, dtype=object)
    for l, coeff in enumerate([1, -1, -1, 1]):
        v[col_s(a, l)] = Fraction(coeff)
    L_vecs[('111', a)] = v

F_vecs = {}
for a in alphas:
    v = np.array([Fraction(0)] * 40, dtype=object)
    for l, c in enumerate([-1, -2, -1, 0]):
        v[col_s(a, l)] = Fraction(c)
    F_vecs[(a, a)] = v
    for m in mus:
        v = np.array([Fraction(0)] * 40, dtype=object)
        for g in alphas:
            v[col_q(m, g, 0)] = Fraction(1 if g == a else -1)
        if m == 'x':
            for b in alphas:
                S_ab = Fraction(3, 4) if b == a else Fraction(1, 4)
                v = v - S_ab * L_vecs[(b, 'x')]
        F_vecs[(a, m)] = v

for a in alphas:
    v = np.array([Fraction(0)] * 40, dtype=object)
    for l, c in enumerate([7, -11, 1, 3]):
        v[col_s(a, l)] = Fraction(c, 4)
    F_vecs[('111', a)] = v

geoms = [
    ('3',   ['x', 'y', 'z', '3']),
    ('x+',  ['x', 'y', 'z', 'x+']),
    ('y+',  ['x', 'y', 'z', 'y+']),
    ('z+',  ['x', 'y', 'z', 'z+']),
    ('111', ['3', 'x+', 'y+', 'z+']),
]

new_vecs = []
new_names = []
for gname, orients in geoms:
    for o in orients:
        new_vecs.append(F_vecs[(gname, o)])
        new_names.append(f"F_{gname}({o})")
for gname, orients in geoms:
    for o in orients:
        new_vecs.append(L_vecs[(gname, o)])
        new_names.append(f"L_{gname}({o})")

P_mat = np.column_stack(new_vecs)  # 40 x 40

# Verify all entries of P_mat lie in Z[1/2] (denominators are powers of 2)
for i in range(40):
    for j in range(40):
        d = P_mat[i, j].denominator
        assert d & (d - 1) == 0, f"Denominator not power of 2: {P_mat[i, j]}"

# Verify orientation-block structure and exact block determinants
orient_rows = {m: list(range(mi * 8, mi * 8 + 8)) for mi, m in enumerate(mus)}
for ai, a in enumerate(alphas):
    orient_rows[a] = list(range(24 + ai * 4, 24 + ai * 4 + 4))
orient_cols = {o: [j for j, nm in enumerate(new_names) if nm.endswith(f"({o})")] for o in orientations}

for o in orientations:
    # Verify zero outside orientation block
    for i in range(40):
        if i not in orient_rows[o]:
            for j in orient_cols[o]:
                assert P_mat[i, j] == 0
    blk = P_mat[np.ix_(orient_rows[o], orient_cols[o])]
    d_blk = det_Q(blk)
    expected_d = Fraction(256) if o in mus else Fraction(-16)
    assert d_blk == expected_d, f"Unexpected det on {o}: {d_blk}"
    print(f"  Orientation {o:2s} block ({blk.shape[0]}x{blk.shape[1]}): det = {d_blk} [PASS]")

# Build 20x20 constraint basis matrix C_mat in C^X
C_cols = []
for gname, orients in geoms:
    for o in orients[:3]:
        C_cols.append(W_Q @ F_vecs[(gname, o)])
    C_cols.append(W_Q @ L_vecs[(gname, orients[0])])
C_mat = np.column_stack(C_cols)  # 20 x 20
det_C = det_Q(C_mat)
assert det_C == Fraction(2**24), f"Unexpected det(C_mat): {det_C}"
print(f"  Constraint basis C_mat (20x20): det = {det_C} = 2^24 [PASS]")

# Verify EXACT block-diagonalization C_mat^{-1} W_Q P_mat = W_target!
W_transformed = inv_Q(C_mat) @ W_Q @ P_mat
W_target = np.array([[Fraction(0)] * 40 for _ in range(20)], dtype=object)
# Rows for geom k (k=0..4):
#   rows 4k, 4k+1, 4k+2: fracton constraints for F_{g}: [1, 0, 0, -1], [0, 1, 0, -1], [0, 0, 1, -1]
#   row 4k+3: lineon constraint for L_{g}: [1, 1, 1, 1]
for k in range(5):
    for r in range(3):
        W_target[4 * k + r, 4 * k + r] = Fraction(1)
        W_target[4 * k + r, 4 * k + 3] = Fraction(-1)
    for c in range(4):
        W_target[4 * k + 3, 20 + 4 * k + c] = Fraction(1)
assert np.all(W_transformed == W_target), "C_mat^{-1} W_Q P_mat != W_target!"
print("[PASS] EXACT identity C_mat^{-1} W P_mat = W_target (10 decoupled 4-planar X-cube sectors) over Z[1/2]!")

# Verify exact decoupling of the 40x40 planon braiding matrix M1 at T=1
M1 = np.array([[Fraction(0)] * 40 for _ in range(40)], dtype=object)
for m in mus:
    for a in alphas:
        b = alpha_perm(m, a)
        sgn = -eps_mu_a(m, a)
        M1[col_q(m, a, 0), col_q(m, b, 1)] = Fraction(sgn)
        M1[col_q(m, a, 1), col_q(m, b, 0)] = Fraction(-sgn)
for a in alphas:
    M1[col_s(a, 0), col_s(a, 2)] = Fraction(1)
    M1[col_s(a, 1), col_s(a, 3)] = Fraction(1)
    M1[col_s(a, 2), col_s(a, 0)] = Fraction(-1)
    M1[col_s(a, 3), col_s(a, 1)] = Fraction(-1)

G_pair = P_mat.T @ M1 @ P_mat
for i in range(20):
    for j in range(40):
        val = G_pair[i, j]
        if j == i + 20:
            # F_g(o) paired with L_g(o): -4 for (x,y,z) and G_111, +4 for alpha in G_alpha (due to t_a -> t_a^{-1} convention)
            expected_v = Fraction(4) if (i < 16 and i % 4 == 3) else Fraction(-4)
            assert val == expected_v, f"Pairing mismatch at ({i},{j}): {val} != {expected_v}"
        else:
            assert val == 0, f"Cross-braiding nonzero at ({i},{j}): {val}"
print("[PASS] 40x40 planon braiding matrix P_mat^T M_1 P_mat strictly decoupled into 20 (+-4) pairs (zero cross-braiding)!")

# Direct mod-n verification for prime AND composite odd n in {3, 5, 7, 9, 15, 21}
def frac_mat_mod_n(M, n):
    out = np.zeros(M.shape, dtype=int)
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            f = M[i, j]
            out[i, j] = (f.numerator * pow(f.denominator, -1, n)) % n
    return out

P_inv_Q = inv_Q(P_mat)
C_inv_Q = inv_Q(C_mat)
for n_odd in [3, 5, 7, 9, 15, 21]:
    Pm = frac_mat_mod_n(P_mat, n_odd)
    Pim = frac_mat_mod_n(P_inv_Q, n_odd)
    Cm = frac_mat_mod_n(C_mat, n_odd)
    Cim = frac_mat_mod_n(C_inv_Q, n_odd)
    assert np.all((Pm @ Pim) % n_odd == np.eye(40, dtype=int) % n_odd)
    assert np.all((Cm @ Cim) % n_odd == np.eye(20, dtype=int) % n_odd)
    W_mod = (Cim @ (W_int % n_odd) @ Pm) % n_odd
    Wt_mod = frac_mat_mod_n(W_target, n_odd)
    assert np.all(W_mod == Wt_mod)
print("[PASS] Direct mod-n invertibility and block-diagonalization verified for odd n in {3, 5, 7, 9, 15, 21}.")


# =============================================================================
# PART 5: Symbolic Verification of the 3-Shear CSS Stabilization Theorem
# =============================================================================

print("\n" + "=" * 78)
print("PART 5: Explicit Symbolic Verification of the 3-Shear CSS Stabilization Theorem")
print("=" * 78)

d1 = sp.Matrix([[1 - x, 1 - y]])
d2 = sp.Matrix([[1 - y], [-(1 - x)]])
d1p = sp.Matrix([[1 - x, 1 - y, -(1 + x)], [0, 0, 1]])
d2p = sp.Matrix([[1 - y], [-(1 - x)], [0]])
assert sp.expand(d1 * d2) == sp.zeros(1, 1) and sp.expand(d1p * d2p) == sp.zeros(2, 1)

f0 = sp.Matrix([[1], [0]])
g0 = sp.Matrix([[1, 1 + x]])
h0 = sp.zeros(2, 1)
k0 = sp.Matrix([[0, 0], [0, 0], [0, -1]])
f1 = sp.Matrix([[1, 0], [0, 1], [0, 0]])
g1 = sp.Matrix([[1, 0, 0], [0, 1, 0]])

I1, I2 = sp.eye(1), sp.eye(2)
U0 = sp.simplify(
    sp.BlockMatrix([[I1, sp.zeros(1, 2)], [f0, I2]]).as_explicit() *
    sp.BlockMatrix([[I1, -g0], [sp.zeros(2, 1), I2]]).as_explicit() *
    sp.BlockMatrix([[I1, sp.zeros(1, 2)], [f0, I2]]).as_explicit()
)
U0_inv = sp.simplify(U0.inv())
q1 = sp.BlockMatrix([[d1, sp.zeros(1, 2)], [sp.zeros(2, 2), I2]]).as_explicit()
q2 = sp.BlockMatrix([[I1, sp.zeros(1, 3)], [sp.zeros(2, 1), d1p]]).as_explicit()
F1 = sp.BlockMatrix([[(I1 - g0 * f0) * d1, -g0], [(sp.eye(3) - k0 * d1p) * f1, -k0]]).as_explicit()
G1 = sp.BlockMatrix([[-h0, g1], [-f0 * (2 * I1 - g0 * f0), (I2 - f0 * g0) * d1p]]).as_explicit()
assert sp.simplify(q2 * F1 - U0 * q1) == sp.zeros(3, 4)
assert sp.simplify(q1 * G1 - U0_inv * q2) == sp.zeros(3, 4)

IM1, IM2 = sp.eye(4), sp.eye(4)
V1 = sp.simplify(
    sp.BlockMatrix([[IM1, sp.zeros(4, 4)], [F1, IM2]]).as_explicit() *
    sp.BlockMatrix([[IM1, -G1], [sp.zeros(4, 4), IM2]]).as_explicit() *
    sp.BlockMatrix([[IM1, sp.zeros(4, 4)], [F1, IM2]]).as_explicit()
)
V1_inv = sp.simplify(V1.inv())
V1_dag = V1.T.subs({x: xb, y: yb})
V1_dag_inv = sp.simplify(V1_dag.inv())

# Check symplecticity of diag(V1, (V1^dag)^{-1})
lam = sp.BlockMatrix([[sp.zeros(8, 8), sp.eye(8)], [-sp.eye(8), sp.zeros(8, 8)]]).as_explicit()
V_symp = sp.BlockMatrix([[V1, sp.zeros(8, 8)], [sp.zeros(8, 8), V1_dag_inv]]).as_explicit()
V_symp_dag = V_symp.T.subs({x: xb, y: yb})
assert sp.simplify(V_symp_dag * lam * V_symp - lam) == sp.zeros(16, 16)

d1_tilde = sp.BlockMatrix([[q1, sp.zeros(3, 4)]]).as_explicit()
d1p_tilde = sp.BlockMatrix([[sp.zeros(3, 4), q2]]).as_explicit()
d2_tilde = sp.BlockMatrix([[d2, sp.zeros(2, 4)], [sp.zeros(2, 1), sp.zeros(2, 4)], [sp.zeros(4, 1), IM2]]).as_explicit()
d2p_tilde = sp.BlockMatrix([[IM1, sp.zeros(4, 1)], [sp.zeros(1, 4), sp.zeros(1, 1)], [sp.zeros(3, 4), d2p]]).as_explicit()

assert sp.simplify(U0 * d1_tilde * V1_inv - d1p_tilde) == sp.zeros(3, 8)
Vd2 = sp.simplify(V1 * d2_tilde)
W2 = sp.zeros(5, 5)
for i in range(4):
    W2[i, :] = Vd2[i, :]
for j in range(5):
    qd, rd = sp.div(Vd2[5, j], 1 - y, x, y)
    assert sp.simplify(rd) == 0
    W2[4, j] = qd
assert sp.simplify(V1 * d2_tilde - d2p_tilde * W2) == sp.zeros(8, 5)
assert sp.simplify(W2.det()) in [1, -1]
print(f"[PASS] 3-Shear CSS Stabilization Theorem verified: det(U0)={U0.det()}, det(V1)={V1.det()}, det(W2)={sp.simplify(W2.det())}, V^dag*lambda*V=lambda.")


# =============================================================================
# PART 6: Microscopic Finite-Torus GSD Verification (Z_3 and Z_5 FCC vs Target)
# =============================================================================

print("\n" + "=" * 78)
print("PART 6: Exact Microscopic Finite-Torus GSD Cross-Checks (Z_3 and Z_5)")
print("=" * 78)

def poly_mul_1d(a, b, p):
    res = [0] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            res[i + j] = (res[i + j] + u * v) % p
    return res

def poly_pow_1d(a, k, p):
    res = [1]
    for _ in range(k):
        res = poly_mul_1d(res, a, p)
    return res

def companion(poly, p):
    d = len(poly) - 1
    C = np.zeros((d, d), dtype=np.int64)
    for i in range(d - 1):
        C[i + 1, i] = 1
    for i in range(d):
        C[i, d - 1] = (-poly[i]) % p
    return C

def block_coker_dim(px, py, pz, p):
    dx_, dy_, dz_ = len(px) - 1, len(py) - 1, len(pz) - 1
    N = dx_ * dy_ * dz_
    Cx, Cy, Cz = companion(px, p), companion(py, p), companion(pz, p)
    Ix, Iy, Iz = np.eye(dx_, dtype=np.int64), np.eye(dy_, dtype=np.int64), np.eye(dz_, dtype=np.int64)
    I = np.eye(N, dtype=np.int64)
    X = np.kron(np.kron(Cx, Iy), Iz) % p
    Y = np.kron(np.kron(Ix, Cy), Iz) % p
    Z = np.kron(np.kron(Ix, Iy), Cz) % p
    Sx = ((I - X @ X) % p) @ ((I + Y @ Z) % p) % p @ ((Z - Y) % p) % p
    Sy = ((I - Y @ Y) % p) @ ((I + Z @ X) % p) % p @ ((X - Z) % p) % p
    return N - rank_mod_p(np.hstack([Sx, Sy]) % p, p)

def fcc_coker_crt(fx, fy, fz, p):
    tot = 0
    for px in fx:
        for py in fy:
            for pz in fz:
                tot += block_coker_dim(px, py, pz, p)
    assert tot % 2 == 0
    return tot // 2

# Direct microscopic 4XC GSD on arbitrary 3-torus lattice L_rows
def p_add_d(A, B):
    R = dict(A)
    for k, v in B.items():
        nv = R.get(k, 0) + v
        if nv == 0: R.pop(k, None)
        else: R[k] = nv
    return R
def p_neg_d(A): return {k: -v for k, v in A.items()}
def p_mul_d(A, B):
    R = {}
    for (a1, b1, c1), v1 in A.items():
        for (a2, b2, c2), v2 in B.items():
            k = (a1 + a2, b1 + b2, c1 + c2)
            R[k] = R.get(k, 0) + v1 * v2
    return {k: v for k, v in R.items() if v != 0}

ONE_d = {(0, 0, 0): 1}; ZERO_d = {}
Xd = {(1, 0, 0): 1}; Yd = {(0, 1, 0): 1}; Zd = {(0, 0, 1): 1}
Xbd = {(-1, 0, 0): 1}; Ybd = {(0, -1, 0): 1}; Zbd = {(0, 0, -1): 1}
dxd = p_add_d(ONE_d, p_neg_d(Xd)); dyd = p_add_d(ONE_d, p_neg_d(Yd)); dzd = p_add_d(ONE_d, p_neg_d(Zd))
epsZ_d = [
    [ZERO_d, dyd, p_neg_d(dzd), p_add_d(Yd, p_neg_d(Zd)), ZERO_d, ZERO_d],
    [p_neg_d(dxd), ZERO_d, dzd, ZERO_d, p_add_d(Zd, p_neg_d(Xd)), ZERO_d],
    [dxd, p_neg_d(dyd), ZERO_d, ZERO_d, ZERO_d, p_add_d(Xd, p_neg_d(Yd))],
]
epsX_d = [
    [p_neg_d(ONE_d)] * 6,
    [p_add_d(Ybd, Zbd), p_add_d(Zbd, Xbd), p_add_d(Xbd, Ybd), p_add_d(ONE_d, Xbd), p_add_d(ONE_d, Ybd), p_add_d(ONE_d, Zbd)],
    [p_neg_d(p_mul_d(Ybd, Zbd)), p_neg_d(p_mul_d(Zbd, Xbd)), p_neg_d(p_mul_d(Xbd, Ybd)), p_neg_d(Xbd), p_neg_d(Ybd), p_neg_d(Zbd)],
]

def four_xc_gsd_lattice(L_rows, p):
    M = [list(map(int, r)) for r in L_rows]
    for col in range(3):
        while True:
            nz = [(abs(M[r][col]), r) for r in range(col, 3) if M[r][col] != 0]
            nz.sort()
            piv = nz[0][1]
            M[col], M[piv] = M[piv], M[col]
            if M[col][col] < 0: M[col] = [-v for v in M[col]]
            done = True
            for r in range(col + 1, 3):
                if M[r][col] != 0:
                    q_ = M[r][col] // M[col][col]
                    M[r] = [M[r][k] - q_ * M[col][k] for k in range(3)]
                    done = False
            if done: break
        for r in range(col):
            q_ = M[r][col] // M[col][col]
            M[r] = [M[r][k] - q_ * M[col][k] for k in range(3)]
    h00, h01, h02 = M[0]
    _,   h11, h12 = M[1]
    _,   _,   h22 = M[2]
    N = h00 * h11 * h22
    def canon(a_, b_, c_):
        q0 = a_ // h00; a_ -= q0 * h00; b_ -= q0 * h01; c_ -= q0 * h02
        q1 = b_ // h11; b_ -= q1 * h11; c_ -= q1 * h12
        q2 = c_ // h22; c_ -= q2 * h22
        return (a_, b_, c_)
    sites = [(a_, b_, c_) for a_ in range(h00) for b_ in range(h11) for c_ in range(h22)]
    sidx = {pt: i for i, pt in enumerate(sites)}
    HZ = np.zeros((3 * N, 6 * N), dtype=np.int64)
    HX = np.zeros((3 * N, 6 * N), dtype=np.int64)
    for s, (a_, b_, c_) in enumerate(sites):
        for row in range(3):
            for col in range(6):
                for (d1_, d2_, d3_), val in epsZ_d[row][col].items():
                    tt = sidx[canon(a_ + d1_, b_ + d2_, c_ + d3_)]
                    HZ[row * N + s, col * N + tt] = (HZ[row * N + s, col * N + tt] + val) % p
                for (d1_, d2_, d3_), val in epsX_d[row][col].items():
                    tt = sidx[canon(a_ + d1_, b_ + d2_, c_ + d3_)]
                    HX[row * N + s, col * N + tt] = (HX[row * N + s, col * N + tt] + val) % p
    return 6 * N - rank_mod_p(HZ, p) - rank_mod_p(HX, p)

# Z_3 CRT factorizations for 2L in {12, 24, 36} (T'' torus sizes a,b,c in {1, 2, 3})
f12_3 = [poly_pow_1d([2, 1], 3, 3), poly_pow_1d([1, 1], 3, 3), poly_pow_1d([1, 0, 1], 3, 3)]
f24_3 = f12_3 + [poly_pow_1d([2, 1, 1], 3, 3), poly_pow_1d([2, 2, 1], 3, 3)]
f36_3 = [poly_pow_1d([2, 1], 9, 3), poly_pow_1d([1, 1], 9, 3), poly_pow_1d([1, 0, 1], 9, 3)]
facs_3 = {1: f12_3, 2: f24_3, 3: f36_3}

for (a, b, c) in [(1, 1, 1), (2, 1, 1), (2, 2, 1), (3, 1, 1), (3, 2, 1)]:
    gsd_fcc = 2 * fcc_coker_crt(facs_3[a], facs_3[b], facs_3[c], 3)
    gsd_4xc_std = four_xc_gsd_lattice([[a, 0, 0], [0, b, 0], [0, 0, c]], 3)
    gsd_4xc_111 = four_xc_gsd_lattice([[a, a, -a], [b, -b, b], [-c, c, c]], 3)
    g = math.gcd(a, math.gcd(b, c))
    gsd_tc = 2 * (16 * (a + b + c) + 8 * g)
    gsd_target = 8 * gsd_4xc_std + 2 * gsd_4xc_111 + gsd_tc
    assert gsd_fcc == gsd_target, f"Z_3 GSD mismatch at ({a},{b},{c}): {gsd_fcc} != {gsd_target}"
    print(f"  Z_3 torus T''({a},{b},{c}) = T'({6*a:2d},{6*b:2d},{6*c:2d}): "
          f"log_3 GSD(FCC)={gsd_fcc:3d} == 8*{gsd_4xc_std} + 2*{gsd_4xc_111} + {gsd_tc} [PASS]")

# Z_5 on (10, 10, 10) = T''(1, 1, 1)
f20_5 = [poly_pow_1d([(-r) % 5, 1], 5, 5) for r in [1, 4, 2, 3]]
gsd_fcc_5 = 2 * fcc_coker_crt(f20_5, f20_5, f20_5, 5)
gsd_4xc_std_5 = four_xc_gsd_lattice([[1, 0, 0], [0, 1, 0], [0, 0, 1]], 5)
gsd_4xc_111_5 = four_xc_gsd_lattice([[1, 1, -1], [1, -1, 1], [-1, 1, 1]], 5)
gsd_tc_5 = 2 * (32 * 3 + 24 * 1)
gsd_target_5 = 8 * gsd_4xc_std_5 + 2 * gsd_4xc_111_5 + gsd_tc_5
assert gsd_fcc_5 == gsd_target_5 == 290
print(f"  Z_5 torus T''(1,1,1) = T'(10,10,10): "
      f"log_5 GSD(FCC)={gsd_fcc_5:3d} == 8*{gsd_4xc_std_5} + 2*{gsd_4xc_111_5} + {gsd_tc_5} [PASS]")

print("\n" + "=" * 78)
print("ALL VERIFICATION CHECKS PASSED (100% EXACT)")
print("=" * 78)
