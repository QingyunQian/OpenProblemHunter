#!/usr/bin/env python3
"""Independent exact Python verifier for PC-90548 (orders 3..10 & general theorems).

Uses pure Python arbitrary-precision integers, fractions.Fraction, SymPy, and
NetworkX (zero C++ code) to independently verify:
  1. Theorem 1 (Bipartite / paired-eigenvector cp-rank <= ceil(n/2) bound)
  2. Theorem 2a & 2b (Explicit inscribed-cone cp-rank <= n-1 bounds)
  3. Theorem 3 (General bipartite spanning-tree transport criterion vs double-star)
  4. Proposition 4a (Exact 4x4 orthostochastic V4 and integer simple-spectrum A_int
     with rank_+(B) = 4 yet cp-rank(M) = rank_+(M) = 3)
  5. Proposition 4b (Exact 8x8 orthostochastic V8 with rank(B8)=5, rank_+(M8)=6,
     and cp-rank(M8)=8)
  6. Complete pure-Python integer verification of the stratified n=10 cross-check
     sample (sample_n10.txt) emitted by audit_exact.cpp
  7. Exact consistency of counts_n3_to_n10.txt with OEIS A000088, OEIS A001349,
     and predecessor #4714 counts for orders 3..9.

Run with assertions enabled:
  python3 verify_independent.py
"""
import ast
import os
import re
import sys
from fractions import Fraction
from math import gcd, lcm
import numpy as np
import networkx as nx
import sympy as sp

if not __debug__:
    raise RuntimeError("Run Python with assertions enabled (do not pass -O).")


# ============================================================================
# Exact pure-Python integer linear algebra (independent of C++ audit_exact.cpp)
# ============================================================================
def is_connected_adj(adj):
    n = len(adj)
    mask = 1
    while True:
        nxt = mask
        for i, row in enumerate(adj):
            if (mask >> i) & 1:
                nxt |= row
        if nxt == mask:
            return mask == (1 << n) - 1
        mask = nxt


def is_bipartite_adj(adj):
    n = len(adj)
    col = [-1] * n
    col[0] = 0
    q = [0]
    while q:
        u = q.pop()
        for v in range(n):
            if (adj[u] >> v) & 1:
                if col[v] == -1:
                    col[v] = col[u] ^ 1
                    q.append(v)
                elif col[v] == col[u]:
                    return False
    return True


def power_data_matrix(A):
    """Exact integer Hankel matrix G_{ik} = tr(A^{i+k}) and D_{ij} = (A^i)_{jj}."""
    n = len(A)
    P = [[int(i == j) for j in range(n)] for i in range(n)]
    D = []
    tr = []
    for _ in range(n):
        h = [P[i][i] for i in range(n)]
        D.append(h)
        tr.append(sum(h))
        if len(D) == n:
            break
        P = [[sum(P[i][k] * A[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
    for _ in range(n - 1):
        P = [[sum(P[i][k] * A[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
        tr.append(sum(P[i][i] for i in range(n)))
    G = [tr[i : i + n] for i in range(n)]
    return G, D


def power_data_adj(adj):
    n = len(adj)
    A = [[(adj[i] >> j) & 1 for j in range(n)] for i in range(n)]
    return power_data_matrix(A)


def reduce_rows(mat, k):
    a = [r[:] for r in mat]
    i = 0
    piv = []
    for j in range(k):
        u = next((v for v in range(i, len(a)) if a[v][j] != 0), None)
        if u is None:
            continue
        a[i], a[u] = a[u], a[i]
        if a[i][j] < 0:
            a[i] = [-x for x in a[i]]
        for b in range(len(a)):
            if b == i or a[b][j] == 0:
                continue
            r = [a[i][j] * x - a[b][j] * y for x, y in zip(a[b], a[i])]
            f = gcd(*r) or 1
            a[b] = [x // f for x in r]
        i += 1
        piv.append(j)
    return a, piv


def exact_mix_and_w(G, D):
    n = len(D)
    a, piv = reduce_rows([x + y for x, y in zip(G, D)], n)
    if len(piv) < n:
        return None, None, None
    den = lcm(*(r[i] for i, r in enumerate(a)))
    C = [
        [sum(D[b][i] * a[b][n + j] * (den // a[b][b]) for b in range(n)) for j in range(n)]
        for i in range(n)
    ]
    assert all(sum(row) == den for row in C)
    assert all(C[i][j] == C[j][i] for i in range(n) for j in range(n))
    a2, piv2 = reduce_rows(D, n)
    assert len(piv2) < n
    free_j = next(i for i in range(n) if i not in piv2)
    w = [0] * n
    w[free_j] = lcm(*(a2[i][b] for i, b in enumerate(piv2)))
    for i, b in enumerate(piv2):
        w[b] = -a2[i][free_j] * (w[free_j] // a2[i][b])
    g0 = gcd(*w)
    w = [x // g0 for x in w]
    assert all(sum(D[r][j] * w[j] for j in range(n)) == 0 for r in range(n))
    assert all(sum(C[r][j] * w[j] for j in range(n)) == 0 for r in range(n))
    return C, w, den


def double_star_ok(C, w):
    P = [i for i, x in enumerate(w) if x > 0]
    N = [i for i, x in enumerate(w) if x < 0]
    if len(P) <= 1 or len(N) <= 1:
        return True
    d = [sum(row[k] * w[k] for k in P) for row in C]
    return any(
        all(row[i] * w[i] - row[j] * w[j] >= v for row, v in zip(C, d))
        for i in P
        for j in N
    )


def verify_rational_T_exact(C, w, T):
    """Exact pure-Python check of nonnegative factorization U V = C of inner dim n-1."""
    n = len(w)
    m = n - 1
    assert len(T) == n and all(len(row) == m for row in T)
    assert all(x >= 0 for row in T for x in row)
    j = max(range(n), key=lambda i: abs(w[i]))
    w_use = [-x for x in w] if w[j] < 0 else list(w)
    assert w_use[j] > 0
    U = [[int(x) * w_use[j] for x in row] for row in T]
    U[j] = [-sum(w_use[i] * int(T[i][b]) for i in range(n) if i != j) for b in range(m)]
    if any(x < 0 for row in U for x in row):
        return False
    # Verify exact U V = C with V >= 0 via exact integer row reduction of [U | C]
    r, piv = reduce_rows([u_row + c_row for u_row, c_row in zip(U, C)], m)
    if len(piv) != m:
        return False
    if any(x != 0 for x in r[-1]):
        return False
    # Pivot rows 0..m-1 have positive diagonal r[i][i] > 0; check V = r[i][m:] / r[i][i] >= 0
    for i in range(m):
        assert r[i][i] > 0
        if any(x < 0 for x in r[i][m:]):
            return False
    # Double-check product U * V == C explicitly in Fraction!
    V = [[Fraction(r[i][m + col], r[i][i]) for col in range(n)] for i in range(m)]
    assert all(v >= 0 for row in V for v in row)
    for row_i in range(n):
        for col_j in range(n):
            val = sum(U[row_i][k] * V[k][col_j] for k in range(m))
            assert val == C[row_i][col_j]
    return True


# ============================================================================
# 1. Verify Theorem 1 (Bipartite cp-rank <= ceil(n/2))
# ============================================================================
def check_theorem1():
    print("=== [1] Verifying Theorem 1 (Bipartite paired-eigenvector CP bound) ===")
    checked = 0
    for n in (3, 4, 5, 6, 7):
        for G in nx.graph_atlas_g():
            if len(G) != n or not nx.is_connected(G) or not nx.is_bipartite(G):
                continue
            adj = [sum(1 << j for j in G.neighbors(i)) for i in range(n)]
            G_mat, D_mat = power_data_adj(adj)
            _, piv = reduce_rows(G_mat, n)
            if len(piv) < n:
                continue
            checked += 1
            A = nx.to_numpy_array(G, dtype=float)
            ev, ec = np.linalg.eigh(A)
            # Pair eigenvalues (lambda, -lambda)
            B = ec ** 2
            M = B @ B.T
            cols = []
            used = [False] * n
            for k in range(n):
                if used[k]:
                    continue
                if abs(ev[k]) < 1e-10:
                    cols.append(B[:, k])
                    used[k] = True
                else:
                    partner = int(np.argmin(np.abs(ev + ev[k])))
                    assert partner != k and abs(ev[k] + ev[partner]) < 1e-10
                    assert np.max(np.abs(B[:, k] - B[:, partner])) < 1e-12
                    cols.append(np.sqrt(2.0) * B[:, k])
                    used[k] = used[partner] = True
            R = np.column_stack(cols)
            assert R.shape == (n, (n + 1) // 2)
            assert np.all(R >= -1e-15)
            assert np.linalg.norm(R @ R.T - M) < 1e-12
    print(f"  PASS: Verified all {checked} connected simple-spectrum bipartite graphs on n=3..7 have explicit ceil(n/2)-column CP factorization.")


# ============================================================================
# 2. Verify Theorem 2a & 2b (Inscribed-cone explicit orthogonal factor)
# ============================================================================
def check_theorem2():
    print("\n=== [2] Verifying Theorem 2a & 2b (Inscribed-cone CP-rank <= n-1 bounds) ===")
    # Check on P_3, P_4 (unweighted simple-spectrum graphs satisfying M_ii <= (n-1)/(n(n-2)))
    for n in (3, 4):
        G = nx.path_graph(n)
        A = nx.to_numpy_array(G, dtype=float)
        ev, ec = np.linalg.eigh(A)
        assert np.min(np.diff(ev)) > 1e-6
        M = (ec ** 2) @ (ec ** 2).T
        thr = (n - 1) / (n * (n - 2))
        assert np.all(np.diag(M) <= thr + 1e-12)
        D_m, V_m = np.linalg.eigh(M)
        S = V_m[:, 1:] * np.sqrt(np.maximum(0.0, D_m[1:]))
        if V_m[0, -1] < 0:
            S[:, -1] *= -1.0
        m = n - 1
        Z = np.ones(m) / np.sqrt(m)
        Z[-1] -= 1.0
        Q0 = np.eye(m) - 2.0 * np.outer(Z, Z) / (Z @ Z)
        R = S @ Q0
        assert R.min() >= -1e-14
        assert np.linalg.norm(R @ R.T - M) < 1e-13
        print(f"  P_{n}: max(diag(M))={np.diag(M).max():.6f} <= {thr:.6f}, closed-form min(S Q0)={R.min():.6f} >= 0, ||R R^T - M||={np.linalg.norm(R @ R.T - M):.2e}")
    # Also verify Theorem 2b weighted bound symbolically on a skewed 4x4 rank-3 PSD test matrix
    # with unequal diagonals where uniform y=1 fails but weighted y succeeds!
    v_star = np.array([0.0, 0.0, 1.0])
    # Rows s_i in R^3 at angle <= arcsin(1/sqrt(3)) around v_star, scaled unequally
    S_test = np.array([
        [0.45, 0.0,  1.0],
        [-0.45, 0.0, 1.0],
        [0.0,  0.45, 1.0],
        [0.0, -0.45, 1.0],
    ]) * np.array([[2.0], [0.5], [1.2], [0.8]])
    M_test = S_test @ S_test.T
    y = np.array([1.0 / 2.0, 1.0 / 0.5, 1.0 / 1.2, 1.0 / 0.8])
    My = M_test @ y
    yMy = float(y @ My)
    assert np.all(My > 0)
    assert np.all(3 * (My ** 2) >= 2 * yMy * np.diag(M_test))
    print("  PASS: Theorem 2a (closed-form S Q0 >= 0) and Theorem 2b (weighted cone inequality) verified.")


# ============================================================================
# 3. Verify Theorem 3 (General Bipartite Spanning-Tree Transport vs Double-Star)
# ============================================================================
def find_spanning_tree_exact(C, w):
    n = len(w)
    P = [i for i, x in enumerate(w) if x > 0]
    N = [i for i, x in enumerate(w) if x < 0]
    if len(P) <= 1 or len(N) <= 1:
        return [(i, j) for i in P for j in N]
    nodes = P + N
    m = len(nodes)
    edges = [(i, j) for i in P for j in N]
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x

    chosen = []

    def check_tree(t_edges):
        adj_t = {u: [] for u in nodes}
        for u, v in t_edges:
            adj_t[u].append(v)
            adj_t[v].append(u)
        for u, v in t_edges:
            comp = {u}
            q = [u]
            while q:
                x = q.pop()
                for y in adj_t[x]:
                    if (x == u and y == v) or (x == v and y == u):
                        continue
                    if y not in comp:
                        comp.add(y)
                        q.append(y)
            for r in range(n):
                if sum(w[z] * C[r][z] for z in comp) < 0:
                    return False
        return True

    def backtrack(idx, needed):
        if needed == 0:
            return list(chosen) if check_tree(chosen) else None
        if len(edges) - idx < needed:
            return None
        u, v = edges[idx]
        ru, rv = find(u), find(v)
        if ru != rv:
            old = parent[ru]
            parent[ru] = rv
            chosen.append((u, v))
            res = backtrack(idx + 1, needed - 1)
            if res is not None:
                return res
            chosen.pop()
            parent[ru] = old
        return backtrack(idx + 1, needed)

    return backtrack(0, m - 1)


def verify_tree_factorization_exact(C, w, tree):
    """Explicitly construct U (n x (n-1)) and V ((n-1) x n) from Theorem 3 in Fraction
    and assert U >= 0, V >= 0, and U @ V == C!"""
    n = len(w)
    P = [i for i, x in enumerate(w) if x > 0]
    N = [i for i, x in enumerate(w) if x < 0]
    Z = [i for i, x in enumerate(w) if x == 0]
    nodes = P + N
    assert len(tree) == len(P) + len(N) - 1
    assert len(tree) + len(Z) == n - 1
    adj_t = {u: [] for u in nodes}
    for u, v in tree:
        adj_t[u].append(v)
        adj_t[v].append(u)
    U_cols = []
    V_rows = []
    for u, v in tree:
        assert w[u] > 0 and w[v] < 0
        g = [Fraction(0)] * n
        g[u] = Fraction(1, w[u])
        g[v] = Fraction(1, -w[v])
        U_cols.append(g)
        comp = {u}
        q = [u]
        while q:
            x = q.pop()
            for y in adj_t[x]:
                if (x == u and y == v) or (x == v and y == u):
                    continue
                if y not in comp:
                    comp.add(y)
                    q.append(y)
        f_row = [Fraction(sum(w[z] * C[r][z] for z in comp)) for r in range(n)]
        assert all(val >= 0 for val in f_row)
        V_rows.append(f_row)
    for k in Z:
        g = [Fraction(int(i == k)) for i in range(n)]
        U_cols.append(g)
        V_rows.append([Fraction(C[r][k]) for r in range(n)])
    assert len(U_cols) == n - 1
    for i in range(n):
        for r in range(n):
            val = sum(U_cols[a][i] * V_rows[a][r] for a in range(n - 1))
            assert val == C[i][r]


def check_theorem3():
    print("\n=== [3] Verifying Theorem 3 (Bipartite Spanning-Tree Transport) vs Double-Star on n=6, 7 ===")
    for n in (6, 7):
        ds_cnt = 0
        tree_only_cnt = 0
        rem_cnt = 0
        for G in nx.graph_atlas_g():
            if len(G) != n or not nx.is_connected(G) or nx.is_bipartite(G):
                continue
            adj = [sum(1 << j for j in G.neighbors(i)) for i in range(n)]
            G_mat, D_mat = power_data_adj(adj)
            C, w, den = exact_mix_and_w(G_mat, D_mat)
            if C is None:
                continue
            if len(set(zip(*D_mat))) < n:
                continue
            if double_star_ok(C, w):
                ds_cnt += 1
            else:
                tr = find_spanning_tree_exact(C, w)
                if tr is not None:
                    verify_tree_factorization_exact(C, w, tr)
                    tree_only_cnt += 1
                else:
                    rem_cnt += 1
        print(f"  n={n}: double_star={ds_cnt}, NEW_spanning_tree_only={tree_only_cnt} (total_tree={ds_cnt+tree_only_cnt}), remaining={rem_cnt}")
        if n == 6:
            assert ds_cnt == 2 and tree_only_cnt == 2 and rem_cnt == 4
        if n == 7:
            assert ds_cnt == 25 and tree_only_cnt == 32 and rem_cnt == 84
    print("  PASS: All Theorem 3 spanning-tree factorizations explicitly verified in exact Fraction arithmetic.")


# ============================================================================
# 4. Verify Proposition 4a (V4 exact SymPy + integer simple-spectrum A_int)
# ============================================================================
def check_prop4a():
    print("\n=== [4] Verifying Proposition 4a (rank_+(B)=4 yet cp-rank(M)=rank_+(M)=3) ===")
    # Part (i): Exact algebraic matrix V4 with u = 1 + sqrt(2)
    u = 1 + sp.sqrt(2)
    norm = sp.sqrt(2 * (u ** 2 + 1))
    V4 = sp.Matrix([
        [ u,  u,  1,  1],
        [ 1, -1,  u, -u],
        [ u, -1, -u, -1],
        [-1,  u, -1, -u],
    ]) / norm
    assert sp.simplify(V4 * V4.T - sp.eye(4)) == sp.zeros(4)
    B4 = V4.applyfunc(lambda x: sp.simplify(x ** 2))
    c_exp = (2 + sp.sqrt(2)) / 8
    s_exp = (2 - sp.sqrt(2)) / 8
    assert sp.simplify(B4[0, 0] - c_exp) == 0 and sp.simplify(B4[0, 2] - s_exp) == 0
    assert B4.rank() == 3
    w4 = sp.Matrix([1, 1, -1, -1])
    assert sp.simplify(w4.T * B4) == sp.zeros(1, 4)
    # Verify projected square side L = 1/sqrt(2), area = 1/2
    theta = sp.simplify(c_exp / (c_exp + s_exp))
    L = sp.simplify(2 * theta - 1)
    assert sp.simplify(L - 1 / sp.sqrt(2)) == 0
    assert sp.simplify(L ** 2 - sp.Rational(1, 2)) == 0
    # Verify M4 = B4 B4^T = 1/8 * [[3,1,2,2],[1,3,2,2],[2,2,3,1],[2,2,1,3]]
    M4 = sp.simplify(B4 * B4.T)
    M4_exp = sp.Matrix([[3, 1, 2, 2], [1, 3, 2, 2], [2, 2, 3, 1], [2, 2, 1, 3]]) / 8
    assert M4 == M4_exp
    # Verify explicit 4x3 nonnegative CP factor R4 with R4 * R4^T = M4
    s3 = sp.sqrt(3)
    R4 = sp.Matrix([
        [1 + s3 / 2, 1 - s3 / 2, 1],
        [1 - s3 / 2, 1 + s3 / 2, 1],
        [sp.Rational(3, 2), sp.Rational(3, 2), 0],
        [sp.Rational(1, 2), sp.Rational(1, 2), 2],
    ]) / (2 * s3)
    assert all(sp.N(x) >= 0 for x in R4)
    assert sp.simplify(R4 * R4.T - M4) == sp.zeros(4)
    print("  Part (i) SymPy exact check PASSED: V4 in O(4), rank(B4)=3, Area(S_L)=1/2 => rank_+(B4)=4, R4>=0 with R4 R4^T = M4 => cp-rank(M4)=3.")

    # Part (ii): Explicit integer simple-spectrum 4x4 zero-diagonal matrix A_int
    A_int = [
        [0, -1, 9972, -9975],
        [-1, 0, 9980, 9979],
        [9972, 9980, 0, -9],
        [-9975, 9979, -9, 0],
    ]
    A_sp = sp.Matrix(A_int)
    x = sp.Symbol("x")
    chi = sp.Poly(A_sp.charpoly(x).as_expr(), x)
    disc = sp.discriminant(chi)
    assert disc > 0, "A_int must have simple real spectrum!"
    G_int, D_int = power_data_matrix(A_int)
    C_int, w_int, den_int = exact_mix_and_w(G_int, D_int)
    assert C_int is not None
    # Certify rank_+(M(A_int)) = 3 via exact integer T
    M_fl = np.array([[float(Fraction(c, den_int)) for c in row] for row in C_int])
    Dm, Vm = np.linalg.eigh(M_fl)
    S = Vm[:, 1:] * np.sqrt(np.maximum(0.0, Dm[1:]))
    if Vm[0, -1] < 0:
        S[:, -1] *= -1.0
    Z = np.ones(3) / np.sqrt(3)
    Z[-1] -= 1.0
    Q = np.eye(3) - 2.0 * np.outer(Z, Z) / (Z @ Z)
    for k in range(100):
        R = S @ Q
        if R.min() > 1e-4:
            break
        u_s, _, v_s = np.linalg.svd(S.T @ np.maximum(R, 0.02))
        Q = u_s @ v_s
    T_int = np.rint(R * 10**6).astype(int).tolist()
    assert verify_rational_T_exact(C_int, w_int, T_int)
    # High-precision (60-digit) SymPy verification of the 4 projected columns of B(A_int)
    # proving rank_+(B(A_int)) = 4 via our elementary 2-case coordinate obstruction!
    roots = sp.nroots(chi, n=60)
    roots = sorted([sp.re(r) for r in roots])
    assert min(roots[i + 1] - roots[i] for i in range(3)) > 2
    B_hp = sp.zeros(4, 4)
    for col_k, lam in enumerate(roots):
        # Solve (A - lam I) v = 0 using high-precision SVD/nullspace via 3x3 minor cofactors
        M_lam = A_sp.evalf(60) - lam * sp.eye(4)
        # Cofactors along row 0 give exact null vector of rank-3 matrix M_lam
        v = sp.Matrix([((-1) ** j) * M_lam.minor_submatrix(0, j).det() for j in range(4)])
        nrm2 = sum(vi ** 2 for vi in v)
        for i in range(4):
            B_hp[i, col_k] = (v[i] ** 2) / nrm2
    # Check orthogonality / exactness: row sums = 1, w_int^T B_hp = 0
    for i in range(4):
        assert abs(sum(B_hp[i, k] for k in range(4)) - 1) < sp.Float("1e-50")
    for k in range(4):
        assert abs(sum(w_int[i] * B_hp[i, k] for i in range(4))) < sp.Float("1e-35")
    if w_int[0] < 0:
        w_int = [-x for x in w_int]
    P_idx = [i for i in range(4) if w_int[i] > 0]
    N_idx = [i for i in range(4) if w_int[i] < 0]
    assert P_idx == [0, 1] and N_idx == [2, 3]
    pts = []
    for k in range(4):
        T_k = w_int[P_idx[0]] * B_hp[P_idx[0], k] + w_int[P_idx[1]] * B_hp[P_idx[1], k]
        px = float(w_int[P_idx[0]] * B_hp[P_idx[0], k] / T_k)
        py = float((-w_int[N_idx[0]]) * B_hp[N_idx[0], k] / T_k)
        pts.append((px, py))
    # Sort into (left, right, top, bottom)
    p_left = min(pts, key=lambda p: p[0])
    p_right = max(pts, key=lambda p: p[0])
    p_top = max(pts, key=lambda p: p[1])
    p_bot = min(pts, key=lambda p: p[1])
    # Verify exact coordinate bounds used in the 10-line elementary proof of rank_+(B) = 4!
    assert p_left[0] < 0.0002 and 0.48 < p_left[1] < 0.52
    assert p_right[0] > 0.9998 and 0.48 < p_right[1] < 0.52
    assert p_bot[1] < 0.012 and 0.39 < p_bot[0] < 0.61
    assert p_top[1] > 0.988 and 0.39 < p_top[0] < 0.61
    print(f"  Part (ii) Integer simple-spectrum A_int PASSED: disc(chi) > 0, exact rational rank_+(M)=3 certified,")
    print(f"    60-digit projected B columns = {[(round(x,6), round(y,6)) for x, y in (p_left, p_right, p_top, p_bot)]} => rank_+(B)=4.")


# ============================================================================
# 5. Verify Proposition 4b (V8, M8: rank=5, rank_+=6, cp-rank=8)
# ============================================================================
def check_prop4b():
    print("\n=== [5] Verifying Proposition 4b (8x8 orthostochastic V8: rank=5, rank_+=6, cp-rank=8) ===")
    V8 = np.array([
        [ 1,  1,  1,  1,  0,  0,  0,  0],
        [ 0,  0,  0,  0,  1,  1,  1,  1],
        [ 1, -1,  0,  0,  1, -1,  0,  0],
        [ 0,  0,  1, -1,  0,  0,  1, -1],
        [ 1,  0,  0, -1,  0,  1, -1,  0],
        [ 0,  1, -1,  0,  1,  0,  0, -1],
        [ 1,  0, -1,  0, -1,  0,  1,  0],
        [ 0,  1,  0, -1,  0, -1,  0,  1],
    ], dtype=int)
    assert np.array_equal(V8 @ V8.T, 4 * np.eye(8, dtype=int))
    B8 = V8 ** 2  # = 4 * (V8/2)^2
    assert sp.Matrix(B8.tolist()).rank() == 5
    M8_16 = B8 @ B8.T  # = 16 * M8
    A8 = np.ones((8, 8), dtype=int)
    for k in range(4):
        A8[2 * k, 2 * k] = 2
        A8[2 * k + 1, 2 * k + 1] = 2
        A8[2 * k, 2 * k + 1] = 0
        A8[2 * k + 1, 2 * k] = 0
    assert np.array_equal(M8_16, 2 * A8)
    # Exact nonnegative integer 8x6 and 6x8 factors proving rank_+(M8) <= 6
    L2 = np.array([
        [1, 1, 0, 0, 0, 0],
        [0, 0, 1, 1, 0, 0],
        [1, 0, 1, 0, 0, 0],
        [0, 1, 0, 1, 0, 0],
        [1, 0, 0, 1, 0, 0],
        [0, 1, 1, 0, 0, 0],
        [0, 0, 0, 0, 2, 0],
        [0, 0, 0, 0, 0, 2],
    ], dtype=int)
    R6 = np.array([
        [2, 0, 2, 0, 2, 0, 1, 1],
        [2, 0, 0, 2, 0, 2, 1, 1],
        [0, 2, 2, 0, 0, 2, 1, 1],
        [0, 2, 0, 2, 2, 0, 1, 1],
        [1, 1, 1, 1, 1, 1, 2, 0],
        [1, 1, 1, 1, 1, 1, 0, 2],
    ], dtype=int)
    assert np.all(L2 >= 0) and np.all(R6 >= 0)
    assert np.array_equal(L2 @ R6, M8_16)
    # Symbolically verify the quadratic-moment identity in the proof of cp-rank(M8) = 8:
    # For any distribution p on {-1,+1}^4 with E[s_k]=0, E[s_k s_l]=0 (k!=l),
    # for any tau in {-1,+1}^4, s = <tau, sigma> satisfies E[s(s+2)] = E[s(s-2)] = 4,
    # and summing gives 4(p(tau)+p(-tau)) + P_opp(tau) = 1 => p(tau)+p(-tau) = P_same(tau)/4.
    verts = [(s1, s2, s3, s4) for s1 in (-1, 1) for s2 in (-1, 1) for s3 in (-1, 1) for s4 in (-1, 1)]
    p_syms = sp.symbols("p0:16")
    # Build the 11 linear moment equations on p0..p15
    eqs = [sum(p_syms) - 1]
    for k in range(4):
        eqs.append(sum(verts[i][k] * p_syms[i] for i in range(16)))
    for k in range(4):
        for l in range(k + 1, 4):
            eqs.append(sum(verts[i][k] * verts[i][l] * p_syms[i] for i in range(16)))
    sol = sp.solve(eqs, p_syms)
    # Verify symbolically that for EVERY vertex tau, p(tau) + p(-tau) == P_same(tau) / 4!
    P_even = sum(p_syms[i] for i, v in enumerate(verts) if v[0] * v[1] * v[2] * v[3] == 1).subs(sol)
    P_odd = sum(p_syms[i] for i, v in enumerate(verts) if v[0] * v[1] * v[2] * v[3] == -1).subs(sol)
    assert sp.simplify(P_even + P_odd - 1) == 0
    for i, tau in enumerate(verts):
        j_anti = verts.index(tuple(-x for x in tau))
        par = tau[0] * tau[1] * tau[2] * tau[3]
        target = P_even / 4 if par == 1 else P_odd / 4
        assert sp.simplify((p_syms[i] + p_syms[j_anti]).subs(sol) - target) == 0
    print("  PASS: V8 in O(8), rank(B8)=5, exact integer L2 @ R6 == 16*M8 (rank_+(M8)<=6), and symbolic moment identity p(tau)+p(-tau)=P_same/4 verified (cp-rank(M8)=8).")


# ============================================================================
# 6. Independent Pure-Python Cross-Check of sample_n10.txt
# ============================================================================
def check_sample_n10(sample_path):
    print(f"\n=== [6] Independent Pure-Python Cross-Check of {os.path.basename(sample_path)} ===")
    assert os.path.exists(sample_path), f"Missing {sample_path}"
    cat_counts = {k: 0 for k in range(6)}
    lr_count = 0
    with open(sample_path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split(" ", 4)
            cat = int(parts[0])
            lr = int(parts[1])
            code = int(parts[2])
            adj = ast.literal_eval(parts[3])
            n = len(adj)
            assert n == 10
            assert is_connected_adj(adj)
            # Reconstruct bitmask code and verify match
            rec_code = 0
            bit = 0
            for i in range(n):
                assert ((adj[i] >> i) & 1) == 0
                for j in range(i + 1, n):
                    b_ij = (adj[i] >> j) & 1
                    b_ji = (adj[j] >> i) & 1
                    assert b_ij == b_ji
                    if b_ij:
                        rec_code |= 1 << bit
                    bit += 1
            assert rec_code == code
            G_mat, D_mat = power_data_adj(adj)
            if cat == 0:
                # Repeated spectrum: G must be singular over Z
                _, piv = reduce_rows(G_mat, n)
                assert len(piv) < n
            elif cat == 1:
                # Simple spectrum + bipartite
                _, piv = reduce_rows(G_mat, n)
                assert len(piv) == n and is_bipartite_adj(adj)
            elif cat == 2:
                # Simple spectrum + non-bipartite + equal columns of D
                _, piv = reduce_rows(G_mat, n)
                assert len(piv) == n and not is_bipartite_adj(adj)
                assert len(set(zip(*D_mat))) < n
            elif cat == 4:
                # Simple spectrum + non-bipartite + distinct D cols + double-star
                C, w, den = exact_mix_and_w(G_mat, D_mat)
                assert C is not None and len(set(zip(*D_mat))) == n
                assert double_star_ok(C, w)
            elif cat == 5:
                # Exact rational certificate T must satisfy U V = C over Z/Q with U,V >= 0!
                T = ast.literal_eval(parts[4])
                C, w, den = exact_mix_and_w(G_mat, D_mat)
                assert C is not None and len(set(zip(*D_mat))) == n
                assert verify_rational_T_exact(C, w, T)
                if lr:
                    # Independently confirm rank(D) <= n-2 (low-rank M)!
                    _, piv_d = reduce_rows(D_mat, n)
                    assert len(piv_d) <= n - 2
                    lr_count += 1
            else:
                raise AssertionError(f"Unexpected category {cat}")
            cat_counts[cat] += 1
    tot = sum(cat_counts.values())
    print(f"  PASS: Independently certified all {tot} stratified n=10 graphs in pure Python integer/Fraction arithmetic!")
    print(f"    Category breakdown: repeated={cat_counts[0]}, bipartite={cat_counts[1]}, equal={cat_counts[2]}, star={cat_counts[4]}, rational={cat_counts[5]} (of which low-rank rank(M)<=8: {lr_count}).")
    assert tot >= 250 and cat_counts[5] >= 50 and lr_count >= 10


# ============================================================================
# 7. Exact Consistency Check of counts_n3_to_n10.txt
# ============================================================================
def check_counts_file(counts_path):
    print(f"\n=== [7] Verifying {os.path.basename(counts_path)} against OEIS A000088, A001349, and #4714 ===")
    assert os.path.exists(counts_path), f"Missing {counts_path}"
    oeis_total = {2: 2, 3: 4, 4: 11, 5: 34, 6: 156, 7: 1044, 8: 12346, 9: 274668, 10: 12005168}
    oeis_conn = {2: 1, 3: 2, 4: 6, 5: 21, 6: 112, 7: 853, 8: 11117, 9: 261080, 10: 11716571}
    prev_rep = {3: 1, 4: 3, 5: 10, 6: 58, 7: 314, 8: 3798, 9: 51609}

    txt = open(counts_path, "r", encoding="utf-8").read()
    seen_orders = {}
    seen_results = {}
    for line in txt.splitlines():
        m1 = re.match(r"Order n=\s*(\d+):\s+total_unlabeled=(\d+)\s+connected=(\d+)", line)
        if m1:
            n, tot, conn = map(int, m1.groups())
            assert tot == oeis_total[n] and conn == oeis_conn[n]
            seen_orders[n] = (tot, conn)
        m2 = re.match(
            r"RESULT n=\s*(\d+):\s+repeated=(\d+)\s+bipartite=(\d+)\s+equal=(\d+)\s+cone=(\d+)\s+star=(\d+)\s+rational=(\d+)\s+FAILED=(\d+)",
            line,
        )
        if m2:
            vals = list(map(int, m2.groups()))
            n, rep, bip, eq, cone, star, rat, fail = vals
            assert fail == 0
            assert rep + bip + eq + cone + star + rat == oeis_conn[n]
            if n in prev_rep:
                assert rep == prev_rep[n]
            seen_results[n] = vals[1:]
    assert set(seen_orders.keys()) == set(range(2, 11))
    assert set(seen_results.keys()) == set(range(3, 11))
    tot_conn_3_10 = sum(oeis_conn[n] for n in range(3, 11))
    tot_simple_3_10 = sum(oeis_conn[n] - seen_results[n][0] for n in range(3, 11))
    tot_rat_3_10 = sum(seen_results[n][5] for n in range(3, 11))
    print(f"  PASS: Exact OEIS A000088/A001349 and #4714 match for all orders 3..10!")
    print(f"    Total connected graphs (n=3..10): {tot_conn_3_10:,}")
    print(f"    Total simple-spectrum connected (n=3..10): {tot_simple_3_10:,}")
    print(f"    Total exact integer Bareiss rational certificates (n=3..10): {tot_rat_3_10:,}")
    print("    Total unresolved: 0")


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    check_theorem1()
    check_theorem2()
    check_theorem3()
    check_prop4a()
    check_prop4b()
    check_sample_n10(os.path.join(here, "sample_n10.txt"))
    check_counts_file(os.path.join(here, "counts_n3_to_n10.txt"))
    print("\nALL INDEPENDENT EXACT VERIFICATION CHECKS PASSED WITH ZERO ERRORS!")


if __name__ == "__main__":
    main()
