#!/usr/bin/env python3
"""
Standalone verification suite for Physics Commons PC-14472 (PC-014472):
"Agreement-only soundness for the hidden-parity concordant circuit" (arXiv:2610.08185).

Verifies:
  1. Exact algebraic factorization B_t = L_u^dag (I x W) CCZ L_u and CCZ Pauli structure.
  2. Exhaustive spectral-gap theorem for M_1^(i)(G_t) across all 7 x 168 x 3 = 3,528
     configurations, plus U(2)^{x3} invariance, SO(3) covariance, and shift invariance.
  3. Exhaustive sector-parity identification theorem across all 7 x 168 = 1,176 pairs (u, K_t).
  4. Exact statevector honest quantum simulation vs classical polynomial-time decompiling server
     (both agreement test and weighted collision test, with and without untouched qubits).
  5. Large-n scaling (n up to 100, L up to 400), unsorted supports, untouched qubits,
     varied weight classes, and finite-precision gate perturbation robustness.
  6. Negative controls (Haar-random 3-qubit gates, uniform-random and echo classical servers).
"""

import itertools
import time
import numpy as np
from scipy.stats import unitary_group

I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)
H = np.array([[1, 1], [1, -1]], dtype=complex) / np.sqrt(2.0)
SIGMA = [X, Y, Z]
CZ = np.diag([1.0, 1.0, 1.0, -1.0]).astype(complex)
CCZ = np.diag([1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, -1.0]).astype(complex)


def kron3(A, B, C):
    return np.kron(np.kron(A, B), C)


def build_W_sector():
    phi_plus = np.array([1.0, 0.0, 0.0, 1.0], dtype=complex) / np.sqrt(2.0)
    W_B = np.zeros((4, 4), dtype=complex)
    for j in range(2):
        for k in range(2):
            op = np.kron(Z if j else I2, X if k else I2)
            W_B[:, 2 * j + k] = op @ phi_plus
    W = np.kron(I2, H) @ W_B
    return W_B, W, W @ CZ


W_B_SEC, W_SEC, W_SEC_CZ = build_W_sector()


def build_B(u_bits):
    even = [
        x for x in range(8)
        if ((u_bits[0] * ((x >> 2) & 1) + u_bits[1] * ((x >> 1) & 1) + u_bits[2] * (x & 1)) & 1) == 0
    ]
    odd = [
        x for x in range(8)
        if ((u_bits[0] * ((x >> 2) & 1) + u_bits[1] * ((x >> 1) & 1) + u_bits[2] * (x & 1)) & 1) == 1
    ]
    B = np.zeros((8, 8), dtype=complex)
    for i, r in enumerate(even):
        for j, c in enumerate(even):
            B[r, c] = W_SEC[i, j]
    for i, r in enumerate(odd):
        for j, c in enumerate(odd):
            B[r, c] = W_SEC_CZ[i, j]
    return B


def build_Lu(u_bits):
    p = max(idx for idx in range(3) if u_bits[idx] == 1)
    ab = [idx for idx in range(3) if idx != p]
    L = np.zeros((8, 8), dtype=complex)
    for x in range(8):
        xb = [(x >> 2) & 1, (x >> 1) & 1, x & 1]
        c = (u_bits[0] * xb[0] + u_bits[1] * xb[1] + u_bits[2] * xb[2]) & 1
        y = c * 4 + xb[ab[0]] * 2 + xb[ab[1]]
        L[y, x] = 1.0
    return L


def all_GL3():
    mats = []
    for rows in itertools.product(range(1, 8), repeat=3):
        M = np.array([[(r >> 2) & 1, (r >> 1) & 1, r & 1] for r in rows], dtype=int)
        if round(np.linalg.det(M)) % 2 == 1:
            mats.append(M)
    return mats


GL3_ALL = all_GL3()


def gf2_inv3(K):
    for M in GL3_ALL:
        if np.all((M @ K) % 2 == np.eye(3, dtype=int)):
            return M
    raise ValueError("Matrix not invertible over F_2")


def build_P(K, c=(0, 0, 0)):
    P = np.zeros((8, 8), dtype=complex)
    c_arr = np.array(c, dtype=int)
    for x in range(8):
        v = np.array([(x >> 2) & 1, (x >> 1) & 1, x & 1], dtype=int)
        y = (K @ v + c_arr) % 2
        P[int(y[0] * 4 + y[1] * 2 + y[2]), x] = 1.0
    return P


def matricize(Q, j):
    T = Q.reshape(2, 2, 2, 2, 2, 2)
    if j == 0:
        return T.transpose(0, 3, 1, 2, 4, 5).reshape(4, 16)
    elif j == 1:
        return T.transpose(1, 4, 0, 2, 3, 5).reshape(4, 16)
    else:
        return T.transpose(2, 5, 0, 1, 3, 4).reshape(4, 16)


def compute_M1(G, i):
    Qs = []
    for a in range(3):
        if i == 0:
            H_op = kron3(SIGMA[a], I2, I2)
        elif i == 1:
            H_op = kron3(I2, SIGMA[a], I2)
        else:
            H_op = kron3(I2, I2, SIGMA[a])
        Qs.append(G @ H_op @ G.conj().T)
    M1 = np.zeros((3, 3), dtype=float)
    for j in range(3):
        Rs = [matricize(Qs[a], j) / np.sqrt(8.0) for a in range(3)]
        A = [[Rs[a] @ Rs[b].conj().T for b in range(3)] for a in range(3)]
        S_tr = A[0][0] + A[1][1] + A[2][2]
        for a in range(3):
            for b in range(3):
                S_ab = 0.5 * (A[a][b] + A[b][a])
                M1[a, b] += np.real(np.trace(S_ab @ S_tr)) / 3.0
    return M1


def bloch_rotation(U):
    R = np.zeros((3, 3), dtype=float)
    for a in range(3):
        for b in range(3):
            R[a, b] = np.real(np.trace(SIGMA[a] @ U @ SIGMA[b] @ U.conj().T)) / 2.0
    return R


def exp_tilt(theta, nvec):
    ns = nvec[0] * X + nvec[1] * Y + nvec[2] * Z
    return np.cos(theta) * I2 - 1j * np.sin(theta) * ns


def recover_input_z_axes(G):
    axes = []
    min_gap = 1e9
    for i in range(3):
        M1 = compute_M1(G, i)
        evals, evecs = np.linalg.eigh(M1)
        min_gap = min(min_gap, float(evals[2] - evals[1]))
        r = evecs[:, 2]
        axes.append(r[0] * X + r[1] * Y + r[2] * Z)
    return axes, min_gap


def factor_product_operator(Q, tol=1e-2):
    factors = []
    max_sv_ratio = 0.0
    for j in range(3):
        R = matricize(Q, j)
        u_svd, s_svd, _ = np.linalg.svd(R, full_matrices=False)
        max_sv_ratio = max(max_sv_ratio, float(s_svd[1] / s_svd[0]))
        if s_svd[1] > tol * s_svd[0]:
            raise ValueError(f"Operator is not a product operator: sv_ratio={s_svd[1]/s_svd[0]:.4f}")
        F = u_svd[:, 0].reshape(2, 2)
        if abs(np.trace(F)) > 0.5:
            F = I2.copy()
        else:
            F = F - 0.5 * np.trace(F) * I2
            c2 = np.trace(F @ F) / 2.0
            c = np.sqrt(c2)
            F = F / c
            F = 0.5 * (F + F.conj().T)
            F = F / np.sqrt(np.real(np.trace(F @ F)) / 2.0)
        factors.append(F)
    prod = kron3(factors[0], factors[1], factors[2])
    gamma_c = np.trace(Q @ prod) / 8.0
    gamma = 1 if gamma_c.real >= 0 else -1
    return gamma, factors, max_sv_ratio


def decompile_public_circuit(n, gates, supports, M_list, sv_tol=1e-2):
    L = len(gates)
    input_axes = []
    min_spec_gap = 1e9
    for t in range(L):
        axes, gap = recover_input_z_axes(gates[t])
        input_axes.append(axes)
        min_spec_gap = min(min_spec_gap, gap)

    next_ref = [{} for _ in range(L)]
    last_seen = {}
    for t in range(L - 1, -1, -1):
        b = supports[t]
        for j, q in enumerate(b):
            if q in last_seen:
                t_next, pos_next = last_seen[q]
                next_ref[t][j] = input_axes[t_next][pos_next]
            else:
                next_ref[t][j] = M_list[q] @ Z @ M_list[q].conj().T
            last_seen[q] = (t, j)

    v_stars = []
    min_score_gap = 1e9
    for t in range(L):
        scores = []
        for v in itertools.product([0, 1], repeat=3):
            if v == (0, 0, 0):
                continue
            H_in = kron3(
                input_axes[t][0] if v[0] else I2,
                input_axes[t][1] if v[1] else I2,
                input_axes[t][2] if v[2] else I2,
            )
            Q = gates[t] @ H_in @ gates[t].conj().T
            _, factors, _ = factor_product_operator(Q, tol=sv_tol)
            overlaps = []
            for j in range(3):
                if abs(np.trace(factors[j])) < 1.0:
                    ov = abs(np.real(np.trace(factors[j] @ next_ref[t][j])) / 2.0)
                    overlaps.append(ov)
            scores.append((min(overlaps), v))
        scores.sort(reverse=True)
        min_score_gap = min(min_score_gap, float(scores[0][0] - scores[1][0]))
        v_stars.append(scores[0][1])

    touched = set()
    s_T = {}
    for t in range(L):
        for j, q in enumerate(supports[t]):
            if q not in touched:
                touched.add(q)
                s_T[q] = v_stars[t][j]

    alpha = 1
    O_cur = {q: (Z.copy() if s_T[q] == 1 else I2.copy()) for q in touched}
    for t in range(L):
        b = supports[t]
        K_in = kron3(O_cur[b[0]], O_cur[b[1]], O_cur[b[2]])
        K_out = gates[t] @ K_in @ gates[t].conj().T
        gamma_t, factors, _ = factor_product_operator(K_out, tol=sv_tol)
        alpha *= gamma_t
        for j, q in enumerate(b):
            O_cur[q] = factors[j]

    uL_T = {}
    prod_d = float(alpha)
    for q in touched:
        if abs(np.trace(O_cur[q])) > 1.0:
            uL_T[q] = 0
            prod_d *= 1.0 if np.real(np.trace(O_cur[q])) >= 0 else -1.0
        else:
            uL_T[q] = 1
            d_q = float(np.real(np.trace(O_cur[q] @ (M_list[q] @ Z @ M_list[q].conj().T)) / 2.0))
            prod_d *= d_q

    beta_rec = 0 if prod_d > 0 else 1
    A_T_rec = min(1.0, abs(prod_d))
    untouched = sorted(set(range(n)) - touched)
    return {
        "touched": sorted(touched),
        "untouched": untouched,
        "s_T": s_T,
        "uL_T": uL_T,
        "beta": beta_rec,
        "A_T": A_T_rec,
        "min_spec_gap": min_spec_gap,
        "min_score_gap": min_score_gap,
    }


def build_instance(n, L, theta, rng, weight_mode="ge3", force_untouched=0, shuffle_support=False):
    assert n % 2 == 0 and n >= 6
    allowed_left = list(range(0, n // 2 - force_untouched // 2))
    allowed_right = list(range(n // 2, n - (force_untouched - force_untouched // 2)))
    allowed_all = allowed_left + allowed_right

    while True:
        if weight_mode == "ge3":
            s = rng.integers(0, 2, size=n)
            ok = int(s.sum()) >= 3
        elif weight_mode == "exact3":
            s = np.zeros(n, dtype=int)
            s[rng.choice(n, size=3, replace=False)] = 1
            ok = True
        elif weight_mode == "half":
            s = np.zeros(n, dtype=int)
            s[rng.choice(n, size=n // 2, replace=False)] = 1
            ok = True
        else:
            raise ValueError(weight_mode)
        if ok and sum(int(s[q]) for q in allowed_all) > 0:
            break

    u = s.copy()
    beta = 0
    U = [I2.copy() for _ in range(n)]
    gates = []
    supports = []

    for _ in range(L):
        while True:
            if rng.random() < 0.5:
                b_l = list(rng.choice(allowed_left, size=2, replace=False))
                b_r = list(rng.choice(allowed_right, size=1, replace=False))
            else:
                b_l = list(rng.choice(allowed_left, size=1, replace=False))
                b_r = list(rng.choice(allowed_right, size=2, replace=False))
            b = sorted(b_l + b_r)
            if shuffle_support:
                rng.shuffle(b)
            u_b = tuple(int(u[q]) for q in b)
            if any(u_b):
                break
        B = build_B(u_b)
        K = GL3_ALL[int(rng.integers(0, len(GL3_ALL)))]
        c = rng.integers(0, 2, size=3)
        P = build_P(K, c)
        U_prev_b = kron3(U[b[0]], U[b[1]], U[b[2]])
        U_new_list = [unitary_group.rvs(2, random_state=rng) for _ in range(3)]
        U_new_b = kron3(U_new_list[0], U_new_list[1], U_new_list[2])
        G = U_new_b @ P @ B @ U_prev_b.conj().T
        gates.append(G)
        supports.append(b)
        u_b_new = (gf2_inv3(K).T @ np.array(u_b, dtype=int)) % 2
        beta = (beta + int(np.dot(u_b_new, c) % 2)) % 2
        for idx, q in enumerate(b):
            u[q] = u_b_new[idx]
            U[q] = U_new_list[idx]

    M_list = []
    a_list = []
    for q in range(n):
        v = rng.normal(size=3)
        v /= np.linalg.norm(v)
        Omega = exp_tilt(theta, v)
        M_list.append(U[q] @ Omega)
        a_list.append(float(np.real((Omega.conj().T @ Z @ Omega)[0, 0])))

    A = 1.0
    for q in range(n):
        if u[q] == 1:
            A *= a_list[q]

    return {
        "n": n, "L": L, "theta": theta,
        "gates": gates, "supports": supports, "M": M_list,
        "s": s, "uL": u, "beta": beta, "U": U, "A": A, "a": a_list,
    }


def apply_3q_gate_statevector(psi, G, b, n):
    # Apply 8x8 gate G on ordered 3-qubit tuple b = (q0, q1, q2) of an n-qubit statevector
    psi_t = psi.reshape([2] * n)
    b_list = list(b)
    rest = [q for q in range(n) if q not in b_list]
    perm = b_list + rest
    inv_perm = np.argsort(perm)
    mat = psi_t.transpose(perm).reshape(8, -1)
    out = (G @ mat).reshape([2] * n).transpose(inv_perm).reshape(-1)
    return out


def apply_1q_all_statevector(psi, ops, n):
    psi_t = psi.reshape([2] * n)
    for q in range(n):
        psi_t = np.tensordot(ops[q], psi_t, axes=([1], [q]))
        psi_t = np.moveaxis(psi_t, 0, q)
    return psi_t.reshape(-1)


def classical_server_answer_iid(x_bits, rec, M_list, rng):
    n = len(x_bits)
    y = np.zeros(n, dtype=int)
    # 1. Touched qubits T
    touched = rec["touched"]
    s_T = rec["s_T"]
    uL_T = rec["uL_T"]
    A_T = rec["A_T"]
    target_class = (sum(s_T[q] * int(x_bits[q]) for q in touched) + rec["beta"]) & 1
    eta = 0 if rng.random() < 0.5 * (1.0 + A_T) else 1
    desired_y_parity = target_class ^ eta
    pivots = [q for q in touched if uL_T[q] == 1]
    assert len(pivots) >= 1
    pivot = pivots[0]
    acc = 0
    for q in touched:
        if q == pivot:
            continue
        bit = int(rng.integers(0, 2))
        y[q] = bit
        if uL_T[q] == 1:
            acc ^= bit
    y[pivot] = desired_y_parity ^ acc

    # 2. Untouched qubits U: exact 1-qubit Born sampling
    for q in rec["untouched"]:
        xq = int(x_bits[q])
        p0 = float(abs(M_list[q][xq, 0]) ** 2)  # |<0|M_q^dag|xq>|^2 = |(M_q^dag)_{0,xq}|^2 = |M_q[xq,0]|^2
        y[q] = 0 if rng.random() < p0 else 1
    return y


def classical_server_run_greedy(X_batch, rec, rng):
    # Used when untouched == empty: maintains running discrepancy |sum g_r - k*A| <= 1
    assert len(rec["untouched"]) == 0
    R, n = X_batch.shape
    touched = rec["touched"]
    s_T = rec["s_T"]
    uL_T = rec["uL_T"]
    A = rec["A_T"]
    pivots = [q for q in touched if uL_T[q] == 1]
    pivot = pivots[0]
    Y_out = np.zeros((R, n), dtype=int)
    running_sum = 0.0
    for r in range(R):
        x_bits = X_batch[r]
        target_class = (sum(s_T[q] * int(x_bits[q]) for q in touched) + rec["beta"]) & 1
        eta = 0 if running_sum < (r + 1) * A else 1
        running_sum += 1.0 if eta == 0 else -1.0
        desired = target_class ^ eta
        acc = 0
        for q in touched:
            if q == pivot:
                continue
            bit = int(rng.integers(0, 2))
            Y_out[r, q] = bit
            if uL_T[q] == 1:
                acc ^= bit
        Y_out[r, pivot] = desired ^ acc
    return Y_out


def agreement_stat(X_batch, Y_batch, s, uL, beta):
    c_in = (X_batch @ s) % 2
    c_out = ((Y_batch @ uL) + beta) % 2
    g = 1.0 - 2.0 * ((c_in ^ c_out).astype(float))
    return float(np.mean(g))


def weighted_collision_stat(X_batch, Y_batch, s, uL, beta, A, lam=1.0):
    R, n = X_batch.shape
    D = float(1 << n)
    c_in = (X_batch @ s) % 2
    w = 1.0 + lam * (1.0 - 2.0 * c_in.astype(float))
    c_out = ((Y_batch @ uL) + beta) % 2
    xi = 1.0 - 2.0 * c_out.astype(float)
    S1 = {}
    S2 = {}
    p_map = {}
    for r in range(R):
        key = bytes(Y_batch[r].tolist())
        wr = float(w[r])
        S1[key] = S1.get(key, 0.0) + wr
        S2[key] = S2.get(key, 0.0) + wr * wr
        if key not in p_map:
            p_map[key] = (1.0 + lam * A * float(xi[r])) / D
    tot = 0.0
    for key, s1 in S1.items():
        num = s1 * s1 - S2[key]
        if num != 0.0:
            tot += num / ((R - 1) * p_map[key])
    W_tot = float(np.sum(w))
    Zw = tot - R - 2.0 * (W_tot - R)
    F_plus = ((1.0 + lam * lam + 2.0 * lam * A) / (1.0 + lam * A)) ** 2
    F_minus = ((1.0 + lam * lam - 2.0 * lam * A) / (1.0 - lam * A)) ** 2
    sigma_Z = np.sqrt((2.0 * R / (R - 1.0)) * (0.5 * D * (F_plus + F_minus) - 1.0 - 2.0 * lam * lam))
    return Zw, sigma_Z


def main():
    t0 = time.time()
    print("=" * 78)
    print("VERIFICATION SUITE FOR PC-14472 (PC-014472)")
    print("Refuting agreement-only soundness of the hidden-parity concordant circuit")
    print("=" * 78)

    # ------------------------------------------------------------------
    # TEST 1: Exact algebraic factorization and CCZ Pauli support
    # ------------------------------------------------------------------
    print("\n[TEST 1] Exact algebraic factorization B_t = L_u^dag (I x W) CCZ L_u")
    w_err = float(np.max(np.abs(W_SEC - CZ @ np.kron(H, H))))
    assert w_err < 1e-15
    print(f"  W == CZ (H x H) max entrywise error: {w_err:.2e}")

    max_B_err = 0.0
    for u in itertools.product([0, 1], repeat=3):
        if u == (0, 0, 0):
            continue
        B = build_B(u)
        Lu = build_Lu(u)
        B_fact = Lu.conj().T @ np.kron(I2, W_SEC) @ CCZ @ Lu
        max_B_err = max(max_B_err, float(np.max(np.abs(B - B_fact))))
    assert max_B_err < 1e-15
    print(f"  All 7 nonzero u in F_2^3: max ||B_t - L_u^dag (I x W) CCZ L_u||_max = {max_B_err:.2e}")

    for g in itertools.product([0, 1], repeat=3):
        if g == (0, 0, 0):
            continue
        Xg = kron3(X if g[0] else I2, X if g[1] else I2, X if g[2] else I2)
        Dg = Xg @ CCZ @ Xg @ CCZ
        coeffs = {}
        for w in itertools.product([0, 1], repeat=3):
            Zw = kron3(Z if w[0] else I2, Z if w[1] else I2, Z if w[2] else I2)
            c = np.real(np.trace(Zw @ Dg) / 8.0)
            if abs(c) > 1e-12:
                coeffs[w] = round(c, 6)
        expected_supp = {w for w in itertools.product([0, 1], repeat=3) if ((w[0]*g[0]+w[1]*g[1]+w[2]*g[2]) & 1) == 0}
        assert set(coeffs.keys()) == expected_supp
        assert all(abs(abs(v) - 0.5) < 1e-12 for v in coeffs.values())
        prod_signs = 1
        for v in coeffs.values():
            prod_signs *= (1 if v > 0 else -1)
        assert prod_signs == -1
    print("  All 7 nonzero gamma in F_2^3: CCZ X^gamma CCZ = X^gamma D_gamma has exact support gamma^perp,")
    print("  4 coefficients of modulus 1/2, and product of signs = -1. [PASS]")

    # ------------------------------------------------------------------
    # TEST 2: Exhaustive spectral-gap theorem across all 7 x 168 x 3 = 3,528 cases
    # ------------------------------------------------------------------
    print("\n[TEST 2] Exhaustive M_1^(i) spectral-gap theorem (all 7 u x 168 K x 3 qubits = 3,528 cases)")
    max_offdiag = 0.0
    min_gap = 1e9
    max_gap = 0.0
    spectra_set = set()
    for u in itertools.product([0, 1], repeat=3):
        if u == (0, 0, 0):
            continue
        B = build_B(u)
        for K in GL3_ALL:
            PB = build_P(K) @ B
            for i in range(3):
                M1 = compute_M1(PB, i)
                off = float(np.max(np.abs(M1 - np.diag(np.diag(M1)))))
                gap = float(M1[2, 2] - max(M1[0, 0], M1[1, 1]))
                max_offdiag = max(max_offdiag, off)
                min_gap = min(min_gap, gap)
                max_gap = max(max_gap, gap)
                spectra_set.add(tuple(round(float(M1[a, a]), 6) for a in range(3)))
    assert max_offdiag < 1e-14
    assert abs(min_gap - 0.5) < 1e-12
    print(f"  Max off-diagonal entry across 3,528 cases: {max_offdiag:.2e}")
    print(f"  Exact sharp minimum spectral gap (lambda_z - max(lambda_x, lambda_y)): {min_gap:.6f} (max: {max_gap:.6f})")
    print(f"  Distinct exact diagonal spectra ({len(spectra_set)}): {sorted(spectra_set)}")

    # Check exact U(2)^{x3} invariance, c_t shift invariance, and SO(3) right-covariance
    rng = np.random.default_rng(14472)
    max_cov_err = 0.0
    for _ in range(100):
        u = tuple(int(x) for x in rng.integers(0, 2, size=3))
        while u == (0, 0, 0):
            u = tuple(int(x) for x in rng.integers(0, 2, size=3))
        K = GL3_ALL[int(rng.integers(0, len(GL3_ALL)))]
        c = tuple(int(x) for x in rng.integers(0, 2, size=3))
        U_in = [unitary_group.rvs(2, random_state=rng) for _ in range(3)]
        U_out = [unitary_group.rvs(2, random_state=rng) for _ in range(3)]
        B = build_B(u)
        G = kron3(*U_out) @ build_P(K, c) @ B @ kron3(*U_in).conj().T
        KB = build_P(K) @ B
        for i in range(3):
            R_i = bloch_rotation(U_in[i])
            err = float(np.max(np.abs(compute_M1(G, i) - R_i @ compute_M1(KB, i) @ R_i.T)))
            max_cov_err = max(max_cov_err, err)
    assert max_cov_err < 1e-13
    print(f"  SO(3) covariance + U(2)^3 & shift c_t invariance (100 random trials): max err = {max_cov_err:.2e} [PASS]")

    # ------------------------------------------------------------------
    # TEST 3: Exhaustive sector-parity identification (all 7 u x 168 K = 1,176 pairs)
    # ------------------------------------------------------------------
    print("\n[TEST 3] Exhaustive sector-parity identification (all 7 u x 168 K = 1,176 pairs)")
    for u in itertools.product([0, 1], repeat=3):
        if u == (0, 0, 0):
            continue
        B = build_B(u)
        for K in GL3_ALL:
            KB = build_P(K) @ B
            expected_out_u = tuple(int(x) for x in (gf2_inv3(K).T @ np.array(u, dtype=int)) % 2)
            assert any(expected_out_u)
            for v in itertools.product([0, 1], repeat=3):
                if v == (0, 0, 0):
                    continue
                Zv = kron3(Z if v[0] else I2, Z if v[1] else I2, Z if v[2] else I2)
                Q = KB @ Zv @ KB.conj().T
                _, factors, sv_ratio = factor_product_operator(Q, tol=1e-10)
                assert sv_ratio < 1e-12
                is_pure_Z = True
                out_supp = []
                for j in range(3):
                    if abs(np.trace(factors[j])) > 1.0:
                        out_supp.append(0)
                    else:
                        out_supp.append(1)
                        # Check if proportional to Z
                        z_ov = abs(np.real(np.trace(factors[j] @ Z)) / 2.0)
                        if z_ov < 0.5:
                            assert z_ov < 1e-12
                            is_pure_Z = False
                        else:
                            assert abs(z_ov - 1.0) < 1e-12
                if v == u:
                    assert is_pure_Z and tuple(out_supp) == expected_out_u
                else:
                    assert not is_pure_Z
    print("  All 1,176 pairs (u, K_t): K_t B_t Z^v B_t^dag K_t^dag is ALWAYS a single Pauli product,")
    print("  and is a pure Z-Pauli (matching (K_t^-1)^T u) IF AND ONLY IF v == u. [PASS]")

    # ------------------------------------------------------------------
    # TEST 4: Exact statevector honest quantum device vs classical decompiling server
    # ------------------------------------------------------------------
    print("\n[TEST 4] Exact statevector honest quantum device vs classical decompiling server")
    for n, L, force_u in [(6, 24, 0), (8, 32, 0), (8, 24, 2)]:
        theta = 0.15
        inst = build_instance(n, L, theta, rng, weight_mode="ge3", force_untouched=force_u)
        rec = decompile_public_circuit(n, inst["gates"], inst["supports"], inst["M"])
        assert all(rec["s_T"][q] == inst["s"][q] for q in rec["touched"])
        assert all(rec["uL_T"][q] == inst["uL"][q] for q in rec["touched"])
        assert rec["beta"] == inst["beta"]

        # Exact full statevector simulation over ALL 2^n inputs x!
        D = 1 << n
        M_dags = [M_q.conj().T for M_q in inst["M"]]
        p_honest = np.zeros((D, D), dtype=float)
        for x_int in range(D):
            psi = np.zeros(D, dtype=complex)
            psi[x_int] = 1.0
            for G, b in zip(inst["gates"], inst["supports"]):
                psi = apply_3q_gate_statevector(psi, G, b, n)
            psi_m = apply_1q_all_statevector(psi, M_dags, n)
            p_honest[x_int, :] = np.abs(psi_m) ** 2

        # Compute exact honest expected agreement & weighted distribution p_tilde_honest(y)
        xs = np.array([[(x >> (n - 1 - q)) & 1 for q in range(n)] for x in range(D)], dtype=int)
        c_in_all = (xs @ inst["s"]) % 2
        c_out_all = ((xs @ inst["uL"]) + inst["beta"]) % 2
        sign_mat = 1.0 - 2.0 * (c_in_all[:, None] ^ c_out_all[None, :]).astype(float)
        A_exact_sv = float(np.mean(np.sum(p_honest * sign_mat, axis=1)))
        assert abs(A_exact_sv - inst["A"]) < 1e-13

        # Exact classical decompiler conditional distribution p_class(y|x)
        # On T: p_T(y_T | x_T) = (1 + A_T * (-1)^{<s_T,x_T> + <uL_T,y_T> + beta}) / 2^{|T|}
        # On U: prod_{q in U} |<y_q|M_q^dag|x_q>|^2
        T_idx = rec["touched"]
        U_idx = rec["untouched"]
        sT_vec = np.array([rec["s_T"][q] for q in T_idx], dtype=int)
        uLT_vec = np.array([rec["uL_T"][q] for q in T_idx], dtype=int)
        c_in_T = (xs[:, T_idx] @ sT_vec) % 2
        c_out_T = ((xs[:, T_idx] @ uLT_vec) + rec["beta"]) % 2
        sign_T = 1.0 - 2.0 * (c_in_T[:, None] ^ c_out_T[None, :]).astype(float)
        p_class = (1.0 + rec["A_T"] * sign_T) / float(1 << len(T_idx))
        for q in U_idx:
            # Factor |<y_q | M_q^dag | x_q>|^2 = |M_q[x_q, y_q]|^2
            prob_2x2 = np.abs(inst["M"][q]) ** 2
            p_class *= prob_2x2[xs[:, q][:, None], xs[:, q][None, :]]

        A_exact_cl = float(np.mean(np.sum(p_class * sign_mat, axis=1)))
        # Exact weighted output distribution p_tilde(y) and m_2(y) at lambda=1
        lam = 1.0
        w_all = 1.0 + lam * (1.0 - 2.0 * c_in_all.astype(float))
        p_target = (1.0 + lam * inst["A"] * (1.0 - 2.0 * c_out_all.astype(float))) / D
        p_tilde_honest = (w_all @ p_honest) / D
        p_tilde_class = (w_all @ p_class) / D
        m2_honest = ((w_all ** 2) @ p_honest) / D
        m2_class = ((w_all ** 2) @ p_class) / D

        tv_honest = 0.5 * float(np.sum(np.abs(p_tilde_honest - p_target)))
        tv_class = 0.5 * float(np.sum(np.abs(p_tilde_class - p_target)))
        m2_diff = float(np.max(np.abs(m2_class - m2_honest)))
        assert abs(A_exact_cl - inst["A"]) < 1e-13
        assert tv_honest < 1e-13 and tv_class < 1e-13 and m2_diff < 1e-13
        print(
            f"  n={n}, L={L}, |U|={len(U_idx)}: A_true={inst['A']:.6f}, A_sv={A_exact_sv:.6f}, "
            f"A_classical={A_exact_cl:.6f}, TV(p_tilde_cl, p_lam)={tv_class:.2e}, max|m2_diff|={m2_diff:.2e} [PASS]"
        )

        # Monte Carlo protocol acceptance comparison (N_trials=200, R=500, tau=2.0)
        R = 500
        tau = 2.0
        N_trials = 200
        thresh = tau * np.sqrt((1.0 - inst["A"] ** 2) / R)
        acc_hon = 0
        acc_cl_iid = 0
        acc_cl_greedy = 0
        acc_unif = 0
        acc_echo = 0
        zw_hon_list = []
        zw_cl_list = []
        cdf_honest = np.cumsum(p_honest, axis=1)
        cdf_honest[:, -1] = 1.0

        for _ in range(N_trials):
            x_ints = rng.integers(0, D, size=R)
            X_b = xs[x_ints]
            # Honest quantum sampling
            u_rand = rng.random(R)
            y_hon_ints = np.array([int(np.searchsorted(cdf_honest[x_ints[r]], u_rand[r])) for r in range(R)])
            Y_hon = xs[y_hon_ints]
            # Classical i.i.d. decompiler
            Y_cl = np.array([classical_server_answer_iid(X_b[r], rec, inst["M"], rng) for r in range(R)])
            # Uniform & echo baselines
            Y_unif = rng.integers(0, 2, size=(R, n))
            Y_echo = X_b.copy()

            S_hon = agreement_stat(X_b, Y_hon, inst["s"], inst["uL"], inst["beta"])
            S_cl = agreement_stat(X_b, Y_cl, inst["s"], inst["uL"], inst["beta"])
            S_unif = agreement_stat(X_b, Y_unif, inst["s"], inst["uL"], inst["beta"])
            S_echo = agreement_stat(X_b, Y_echo, inst["s"], inst["uL"], inst["beta"])

            if abs(S_hon - inst["A"]) <= thresh:
                acc_hon += 1
            if abs(S_cl - inst["A"]) <= thresh:
                acc_cl_iid += 1
            if abs(S_unif - inst["A"]) <= thresh:
                acc_unif += 1
            if abs(S_echo - inst["A"]) <= thresh:
                acc_echo += 1

            if len(U_idx) == 0:
                Y_gr = classical_server_run_greedy(X_b, rec, rng)
                S_gr = agreement_stat(X_b, Y_gr, inst["s"], inst["uL"], inst["beta"])
                if abs(S_gr - inst["A"]) <= thresh:
                    acc_cl_greedy += 1

            zw_h, sig_z = weighted_collision_stat(X_b, Y_hon, inst["s"], inst["uL"], inst["beta"], inst["A"], lam=1.0)
            zw_c, _ = weighted_collision_stat(X_b, Y_cl, inst["s"], inst["uL"], inst["beta"], inst["A"], lam=1.0)
            zw_hon_list.append(zw_h / sig_z)
            zw_cl_list.append(zw_c / sig_z)

        greedy_str = f"{acc_cl_greedy/N_trials:.3f}" if len(U_idx) == 0 else "N/A(|U|>0)"
        print(
            f"    MC acceptance (R={R}, tau={tau}, {N_trials} runs): honest={acc_hon/N_trials:.3f}, "
            f"classical_iid={acc_cl_iid/N_trials:.3f}, classical_greedy={greedy_str}, "
            f"uniform={acc_unif/N_trials:.3f}, echo={acc_echo/N_trials:.3f}"
        )
        print(
            f"    Weighted collision Z_w/sigma_Z: honest mean={np.mean(zw_hon_list):+.3f} (std={np.std(zw_hon_list):.3f}), "
            f"classical_iid mean={np.mean(zw_cl_list):+.3f} (std={np.std(zw_cl_list):.3f})"
        )
        assert acc_cl_iid / N_trials > 0.85
        assert acc_unif / N_trials < 0.05
        if len(U_idx) == 0:
            assert acc_cl_greedy == N_trials

    # ------------------------------------------------------------------
    # TEST 5: Large-n scaling, unsorted supports, untouched qubits, weight classes, & noise
    # ------------------------------------------------------------------
    print("\n[TEST 5] Large-n scaling, edge cases, and finite-precision noise robustness")
    configs = [
        (6, 24, "exact3", 0, True, 0.0),
        (10, 40, "half", 0, True, 0.0),
        (20, 80, "ge3", 0, True, 0.0),
        (20, 30, "ge3", 6, True, 0.0),
        (50, 200, "half", 0, True, 0.0),
        (100, 400, "ge3", 0, True, 0.0),
        (100, 200, "half", 20, True, 0.0),
        (20, 80, "ge3", 0, False, 1e-6),
        (20, 80, "ge3", 0, False, 1e-4),
    ]
    for n, L, wmode, force_u, shuf, noise in configs:
        theta = 0.4 / np.sqrt(n)
        inst = build_instance(n, L, theta, rng, weight_mode=wmode, force_untouched=force_u, shuffle_support=shuf)
        gates_pub = inst["gates"]
        M_pub = inst["M"]
        if noise > 0.0:
            gates_pub = []
            for G in inst["gates"]:
                E = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
                E = E / np.linalg.norm(E, 2) * noise
                # Re-unitarize via polar decomposition to represent finite-precision unitary gates
                U_p, _, Vh_p = np.linalg.svd(G + E)
                gates_pub.append(U_p @ Vh_p)
            M_pub = []
            for Mq in inst["M"]:
                E = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
                E = E / np.linalg.norm(E, 2) * noise
                U_p, _, Vh_p = np.linalg.svd(Mq + E)
                M_pub.append(U_p @ Vh_p)

        t_dec = time.time()
        rec = decompile_public_circuit(n, gates_pub, inst["supports"], M_pub, sv_tol=0.05 if noise > 0 else 1e-6)
        dt = time.time() - t_dec

        s_ok = all(rec["s_T"][q] == inst["s"][q] for q in rec["touched"])
        uL_ok = all(rec["uL_T"][q] == inst["uL"][q] for q in rec["touched"])
        beta_ok = (rec["beta"] == inst["beta"])
        true_A_T = 1.0
        for q in rec["touched"]:
            if inst["uL"][q] == 1:
                true_A_T *= inst["a"][q]
        A_err = abs(rec["A_T"] - true_A_T)
        tol_A = 1e-11 if noise == 0.0 else 50.0 * L * noise
        assert s_ok and uL_ok and beta_ok and A_err < tol_A
        print(
            f"  n={n:3d}, L={L:3d}, w={wmode:6s}, |U|={len(rec['untouched']):2d}, noise={noise:.0e}: "
            f"exact_bits=True, A_T_err={A_err:.2e}, gap={rec['min_spec_gap']:.4f}, "
            f"score_gap={rec['min_score_gap']:.4f}, time={dt:.3f}s [PASS]"
        )

    # ------------------------------------------------------------------
    # TEST 6: Negative control — Haar-random 3-qubit gates
    # ------------------------------------------------------------------
    print("\n[TEST 6] Negative control: Haar-random 3-qubit gates in U(8)")
    haar_sv_ratios = []
    haar_gaps = []
    for _ in range(50):
        G_haar = unitary_group.rvs(8, random_state=rng)
        axes, gap = recover_input_z_axes(G_haar)
        haar_gaps.append(gap)
        Q = G_haar @ kron3(axes[0], I2, I2) @ G_haar.conj().T
        # Compute minimum bipartition sv_ratio
        ratios = []
        for j in range(3):
            sv = np.linalg.svd(matricize(Q, j), compute_uv=False)
            ratios.append(float(sv[1] / sv[0]))
        haar_sv_ratios.append(max(ratios))
    min_haar_sv = min(haar_sv_ratios)
    max_haar_gap = max(haar_gaps)
    assert min_haar_sv > 0.35
    print(f"  50 random U(8) gates: min product-defect (sigma_2/sigma_1) = {min_haar_sv:.4f} (vs 0.0000 for concordant gates),")
    print(f"  mean M_1 spectral gap = {np.mean(haar_gaps):.4f}, max = {max_haar_gap:.4f} (vs universal >= 0.5000). [PASS]")

    elapsed = time.time() - t0
    print("\n" + "=" * 78)
    print(f"ALL 6 VERIFICATION SUITES PASSED SUCCESSFULLY in {elapsed:.2f}s!")
    print("=" * 78)


if __name__ == "__main__":
    main()
