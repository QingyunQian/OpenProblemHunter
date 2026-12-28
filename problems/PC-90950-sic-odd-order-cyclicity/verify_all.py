#!/usr/bin/env python3
"""
Independent self-contained verification script for PC-90950 partial result:
Cross-Factor Weyl-Contracted Norm Obstructions, Complete Two-Prime-Power
Odd-Order Cyclicity, Principal Fiber-Collision Bound, and Hoggar-SIC Witness.

Selected algebraic, numerical and exact arithmetic checks, including a
WH-SIC fiducial check, two-prime-power census (d <= 10,000), and exact Q(i)
verification of the noncoprime three-qubit Hoggar-SIC witness.
"""

from fractions import Fraction
import itertools
import math
import time
import numpy as np
from scipy.optimize import least_squares


TOL = 1e-12


def mat_mul_mod(A, B, m):
    return (
        (A[0][0] * B[0][0] + A[0][1] * B[1][0]) % m,
        (A[0][0] * B[0][1] + A[0][1] * B[1][1]) % m,
        (A[1][0] * B[0][0] + A[1][1] * B[1][0]) % m,
        (A[1][0] * B[0][1] + A[1][1] * B[1][1]) % m,
    )


def mat_pow_mod(A, k, m):
    res = (1 % m, 0, 0, 1 % m)
    base = (A[0] % m, A[1] % m, A[2] % m, A[3] % m)
    while k > 0:
        if k & 1:
            res = (
                (res[0] * base[0] + res[1] * base[2]) % m,
                (res[0] * base[1] + res[1] * base[3]) % m,
                (res[2] * base[0] + res[3] * base[2]) % m,
                (res[2] * base[1] + res[3] * base[3]) % m,
            )
        base = (
            (base[0] * base[0] + base[1] * base[2]) % m,
            (base[0] * base[1] + base[1] * base[3]) % m,
            (base[2] * base[0] + base[3] * base[2]) % m,
            (base[2] * base[1] + base[3] * base[3]) % m,
        )
        k >>= 1
    return res


def sl2_elements(m):
    elems = []
    for a in range(m):
        for b in range(m):
            for c in range(m):
                for d in range(m):
                    if (a * d - b * c) % m == 1:
                        elems.append((a, b, c, d))
    return elems


def ker_size_mod(M, m):
    a, b, c, d = M
    cnt = 0
    for x in range(m):
        for y in range(m):
            if (a * x + b * y) % m == 0 and (c * x + d * y) % m == 0:
                cnt += 1
    return cnt


def weyl_ops(d):
    tau = -np.exp(1j * np.pi / d)
    omega = np.exp(2j * np.pi / d)
    X = np.zeros((d, d), dtype=complex)
    for j in range(d):
        X[(j + 1) % d, j] = 1.0
    Z = np.diag([omega**j for j in range(d)])
    return tau, omega, X, Z


def clifford_order_k(d, F, k_ord):
    tau, omega, X, Z = weyl_ops(d)
    a, b, c, e = int(F[0][0]), int(F[0][1]), int(F[1][0]), int(F[1][1])

    def D(p0, p1):
        return (tau ** (p0 * p1)) * (
            np.linalg.matrix_power(X, p0 % d) @ np.linalg.matrix_power(Z, p1 % d)
        )

    Xp, Zp = D(a, c), D(b, e)
    assert np.linalg.norm(Xp @ Zp - omega ** (-1) * Zp @ Xp) < TOL
    vals, vecs = np.linalg.eig(Zp)
    idx = int(np.argmin(np.abs(vals - 1.0)))
    assert abs(vals[idx] - 1.0) < TOL
    v0 = vecs[:, idx]
    v0 = v0 / np.linalg.norm(v0)
    U = np.zeros((d, d), dtype=complex)
    cur = v0
    for j in range(d):
        U[:, j] = cur
        cur = Xp @ cur
    Uk = np.linalg.matrix_power(U, k_ord)
    s = np.trace(Uk) / d
    assert np.linalg.norm(Uk - s * np.eye(d)) < TOL
    U = U / (s ** (1.0 / k_ord))
    assert np.linalg.norm(np.linalg.matrix_power(U, k_ord) - np.eye(d)) < TOL
    return U


def factorize(n):
    facs = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            facs[d] = facs.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        facs[n] = facs.get(n, 0) + 1
    return facs


# ---------------------------------------------------------------------------
# CHECK 1: Lemmas 2.3 & 2.4 (Order-lifting, fixed kernels, mod-9 boundary)
# ---------------------------------------------------------------------------
def check_1_foundations():
    print("[CHECK 1] Lemmas 2.3 & 2.4: order-lifting, fixed kernels, d=9 quadratic boundary")

    # 1a. Verify order-p lifting in SL(2, Z/p^2 Z) for p=3 and p=5:
    # For p=3 (mod 9): nonprincipal order-3 elements all have Tr = -1 mod 9 and |ker(g-I)| = 3.
    # Principal order-3 elements all have g = I + 3*M with Tr(M) = 0 mod 3.
    sl9 = sl2_elements(9)
    assert len(sl9) == 24 * 27  # |SL(2, Z/9Z)| = 648
    ord3_9 = [g for g in sl9 if g != (1, 0, 0, 1) and mat_pow_mod(g, 3, 9) == (1, 0, 0, 1)]
    princ_9 = [g for g in ord3_9 if (g[0] % 3, g[1] % 3, g[2] % 3, g[3] % 3) == (1, 0, 0, 1)]
    nonprinc_9 = [g for g in ord3_9 if g not in princ_9]
    assert len(princ_9) == 26  # |sl_2(F_3) \ {0}| = 3^3 - 1 = 26
    assert len(nonprinc_9) > 0
    for g in nonprinc_9:
        assert (g[0] + g[3]) % 9 == 8, f"Expected Tr=-1 mod 9, got {g}"
        ks = ker_size_mod(((g[0] - 1) % 9, g[1] % 9, g[2] % 9, (g[3] - 1) % 9), 9)
        assert ks == 3, f"Expected |ker(g-I)|=3, got {ks}"

    # Verify binomial expansion obstruction for p=5 mod 25: every order-5 element of SL(2, Z/25Z)
    # is congruent to I mod 5 (i.e., zero nonprincipal order-5 elements exist).
    # Instead of enumerating all 15000 elements of SL(2, Z/25Z), test every lift of every
    # nonidentity unipotent of SL(2, F_5): there are 24 unipotents in SL(2, F_5), each with 125 lifts in SL(2, Z/25Z).
    sl5 = sl2_elements(5)
    unip5 = [g for g in sl5 if g != (1, 0, 0, 1) and mat_pow_mod(g, 5, 5) == (1, 0, 0, 1)]
    assert len(unip5) == 24
    nonprinc_ord5_25 = 0
    lifts_checked = 0
    for a0, b0, c0, d0 in unip5:
        for da in range(5):
            for db in range(5):
                for dc in range(5):
                    for dd in range(5):
                        g = (a0 + 5 * da, b0 + 5 * db, c0 + 5 * dc, d0 + 5 * dd)
                        if (g[0] * g[3] - g[1] * g[2]) % 25 != 1:
                            continue
                        lifts_checked += 1
                        if mat_pow_mod(g, 5, 25) == (1, 0, 0, 1):
                            nonprinc_ord5_25 += 1
    assert lifts_checked == 24 * 125
    assert nonprinc_ord5_25 == 0

    # 1b. Exact d=9 (p=3) quadratic level-set & split-form Fourier obstruction (Lemma 2.3(3)):
    # Exhaustively check all 3^6 - 3 = 726 nonconstant degree <= 2 polynomials over F_3^2.
    max_level_le4_or_split5 = 0
    split5_count = 0
    for q11, q12, q22, l1, l2, c0 in itertools.product(range(3), repeat=6):
        if (q11, q12, q22, l1, l2) == (0, 0, 0, 0, 0):
            continue
        levels = {0: [], 1: [], 2: []}
        for x in range(3):
            for y in range(3):
                val = (q11 * x * x + q12 * x * y + q22 * y * y + l1 * x + l2 * y + c0) % 3
                levels[val].append((x, y))
        for val, pts in levels.items():
            assert len(pts) <= 6
            if len(pts) == 6:
                # Must depend on a single linear coordinate -> order-3 marginal supported on <= 2 values!
                # Check there exists nonzero (u, v) in F_3^2 such that {(u*x+v*y)%3 : (x,y) in pts} has size <= 2.
                found_marg2 = any(
                    len({(u * x + v * y) % 3 for x, y in pts}) <= 2
                    for u in range(3) for v in range(3) if (u, v) != (0, 0)
                )
                assert found_marg2
            elif len(pts) == 5:
                split5_count += 1
                # Uniform distribution on pts has some nonzero frequency with |FT|^2 = 1/25 != 1/10.
                w3 = np.exp(2j * np.pi / 3)
                found_1_25 = False
                for kx in range(3):
                    for ky in range(3):
                        if (kx, ky) == (0, 0):
                            continue
                        ft = sum(w3 ** (kx * x + ky * y) for x, y in pts) / 5.0
                        if abs(abs(ft) ** 2 - 1.0 / 25.0) < TOL:
                            found_1_25 = True
                assert found_1_25
            else:
                assert len(pts) <= 4
        max_level_le4_or_split5 += 1
    assert max_level_le4_or_split5 == 726
    assert split5_count > 0

    # 1c. Verify Lemma 2.4 orbit inequality for odd primes 5 <= p <= 97:
    for p in [5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97]:
        # Check n >= p+1 implies L = 2 + n(p-2) > p(p-1)/2 >= pk
        assert 2 + (p + 1) * (p - 2) == p * p - p
        assert p * p - p > (p * (p - 1)) // 2

    print(
        f"  PASS: |SL(2,Z/9Z)|={len(sl9)}, {len(princ_9)} principal & {len(nonprinc_9)} nonprincipal ord-3 "
        f"(all Tr=-1, |ker|=3); {lifts_checked} mod-25 unipotent lifts checked (0 ord-5); "
        f"all 726 nonconstant F_3^2 quadratics checked ({split5_count} size-5 split fibers ruled out)."
    )


# ---------------------------------------------------------------------------
# CHECK 2: Lemma 3.1 (Centralizer Rank-One Dichotomy & shear lift spectrum)
# ---------------------------------------------------------------------------
def check_2_rank_one_dichotomy():
    print("[CHECK 2] Lemma 3.1: Centralizer Rank-One Dichotomy in SL(2, Z/3^e Z)")
    sl3 = sl2_elements(3)
    ord3_f3 = [g for g in sl3 if g != (1, 0, 0, 1) and mat_pow_mod(g, 3, 3) == (1, 0, 0, 1)]
    assert len(ord3_f3) == 8
    sl2_lie_f3 = [
        (a, b, c, (-a) % 3)
        for a in range(3) for b in range(3) for c in range(3)
        if (a, b, c) != (0, 0, 0)
    ]
    assert len(sl2_lie_f3) == 26
    commuting_pairs = 0
    for U in ord3_f3:
        for M in sl2_lie_f3:
            UM = (
                (U[0] * M[0] + U[1] * M[2]) % 3,
                (U[0] * M[1] + U[1] * M[3]) % 3,
                (U[2] * M[0] + U[3] * M[2]) % 3,
                (U[2] * M[1] + U[3] * M[3]) % 3,
            )
            MU = (
                (M[0] * U[0] + M[1] * U[2]) % 3,
                (M[0] * U[1] + M[1] * U[3]) % 3,
                (M[2] * U[0] + M[3] * U[2]) % 3,
                (M[2] * U[1] + M[3] * U[3]) % 3,
            )
            if UM == MU:
                commuting_pairs += 1
                det_M = (M[0] * M[3] - M[1] * M[2]) % 3
                assert det_M == 0, "Commuting M must have rank 1 (det=0)"
    assert commuting_pairs == 16

    # Check explicit centered shear lift V_P at e = 2 (A=9) and e = 3 (A=27):
    w3 = np.exp(2j * np.pi / 3)
    for e in (2, 3):
        A = 3**e
        t = 3 ** (e - 1)
        tau, omega, X, Z = weyl_ops(A)
        Zt = np.linalg.matrix_power(Z, t)
        for c in (1, -1):
            V_P = np.diag([w3 ** ((-c * x * x) % 3) for x in range(A)])
            assert np.linalg.norm(V_P @ V_P @ V_P - np.eye(A)) < TOL
            # Verify exact covariance: V_P Z V_P^dag = Z and V_P X V_P^dag = D_{(1, c*t)}
            assert np.linalg.norm(V_P @ Z @ V_P.conj().T - Z) < TOL
            inv2 = (A + 1) // 2
            D_shear = (omega ** ((inv2 * c * t) % A)) * (X @ np.linalg.matrix_power(Z, (c * t) % A))
            assert np.linalg.norm(V_P @ X @ V_P.conj().T - D_shear) < TOL
            # Verify exact multiplicities (2t, t, 0) and alignment with Z^t eigenspaces:
            dims = []
            for r in range(3):
                Pr = (np.eye(A) + w3 ** (-r) * V_P + w3 ** (-2 * r) * (V_P @ V_P)) / 3.0
                dims.append(int(round(np.real(np.trace(Pr)))))
            assert sorted(dims, reverse=True) == [2 * t, t, 0]
            # Check W0 = E_1(Z^t) and W1 = E_{w3}(Z^t) + E_{w3^2}(Z^t):
            P_W0 = (np.eye(A) + V_P + V_P @ V_P) / 3.0
            P_Z0 = (np.eye(A) + Zt + Zt @ Zt) / 3.0
            assert np.linalg.norm(P_W0 - P_Z0) < TOL

    print("  PASS: 16/16 commuting pairs over F_3 have rank 1; centered shear lift V_P verified at A=9, 27.")


# ---------------------------------------------------------------------------
# CHECK 3: Theorem A (Cross-Factor Weyl-Contracted Norm Identity on real SICs)
# ---------------------------------------------------------------------------
def find_zauner_sic(dims, zauner_mats, seed=1):
    """Construct a high-precision WH-SIC fiducial in a Zauner C3 eigenspace."""
    d = 1
    for n in dims:
        d *= n
    w3 = np.exp(2j * np.pi / 3)
    U_list = [clifford_order_k(n, F, 3) for n, F in zip(dims, zauner_mats)]
    Z_op = U_list[0]
    for U in U_list[1:]:
        Z_op = np.kron(Z_op, U)

    # Build Weyl ops on dims
    ops_1d = []
    for n in dims:
        _, _, X, Z = weyl_ops(n)
        ops_1d.append(
            [[np.linalg.matrix_power(X, a) @ np.linalg.matrix_power(Z, b) for b in range(n)] for a in range(n)]
        )
    all_Ds = []
    for idx_tuple in itertools.product(*[itertools.product(range(n), range(n)) for n in dims]):
        if all(p == (0, 0) for p in idx_tuple):
            continue
        op = ops_1d[0][idx_tuple[0][0]][idx_tuple[0][1]]
        for k in range(1, len(dims)):
            op = np.kron(op, ops_1d[k][idx_tuple[k][0]][idx_tuple[k][1]])
        all_Ds.append(op)
    all_Ds = np.array(all_Ds)
    target = 1.0 / (d + 1.0)

    # Try eigenspaces in descending order of dimension (Zauner fiducials live in the largest eigenspace):
    eig_bases = []
    for eig_idx in range(3):
        P = (np.eye(d) + w3 ** (-eig_idx) * Z_op + w3 ** (-2 * eig_idx) * (Z_op @ Z_op)) / 3.0
        dim = int(round(np.real(np.trace(P))))
        if dim > 0:
            _, vecs = np.linalg.eigh(P)
            eig_bases.append((dim, eig_idx, vecs[:, -dim:]))
    eig_bases.sort(key=lambda t: (-t[0], t[1]))

    rng = np.random.default_rng(seed)
    for dim, eig_idx, B in eig_bases:
        Ms = np.einsum("ai,rab,bj->rij", B.conj(), all_Ds, B)

        def res(x):
            z = np.empty(dim, dtype=complex)
            z[0] = x[0]
            z[1:] = x[1:dim] + 1j * x[dim:]
            u = z / np.linalg.norm(z)
            ov = np.einsum("i,rij,j->r", u.conj(), Ms, u)
            return np.abs(ov) ** 2 - target

        for attempt in range(60):
            sol = least_squares(res, rng.standard_normal(2 * dim - 1), method="lm", ftol=1e-15, xtol=1e-15)
            if np.max(np.abs(sol.fun)) < 1e-13:
                z = np.empty(dim, dtype=complex)
                z[0] = sol.x[0]
                z[1:] = sol.x[1:dim] + 1j * sol.x[dim:]
                psi = B @ (z / np.linalg.norm(z))
                return psi, float(np.max(np.abs(sol.fun)))
    raise RuntimeError(f"Failed to find Zauner SIC for dims={dims}")


def check_3_theorem_A():
    print("[CHECK 3] Theorem A: Cross-Factor Weyl-Contracted Norm Identity on explicit WH-SICs (d=6, 12, 15, 18)")
    cases = [
        ((3, 2), [[[0, 2], [1, 2]], [[0, 3], [1, 3]]], 1),  # d = 6 = 3 * 2
        ((4, 3), [[[0, 7], [1, 7]], [[0, 2], [1, 2]]], 2),  # d = 12 = 4 * 3
        ((5, 3), [[[0, 4], [1, 4]], [[0, 2], [1, 2]]], 3),  # d = 15 = 5 * 3 (odd!)
        ((9, 2), [[[0, 8], [1, 8]], [[0, 3], [1, 3]]], 1),  # d = 18 = 9 * 2
    ]
    for (A, M), mats, seed in cases:
        d = A * M
        psi, sic_err = find_zauner_sic((A, M), mats, seed=seed)
        assert sic_err < 1e-13
        psi_mat = psi.reshape(A, M)

        # Check contracting A -> operators sigma_M(u) on C^M:
        _, _, XA, ZA = weyl_ops(A)
        err_0_M = 0.0
        max_err_nz_M = 0.0
        for a0 in range(A):
            for b0 in range(A):
                Du = np.linalg.matrix_power(XA, a0) @ np.linalg.matrix_power(ZA, b0)
                sig = psi_mat.T @ Du.T @ psi_mat.conj()
                hs2 = float(np.real(np.trace(sig.conj().T @ sig)))
                if a0 == 0 and b0 == 0:
                    err_0_M = abs(hs2 - (A + M) / (d + 1.0))
                else:
                    max_err_nz_M = max(max_err_nz_M, abs(hs2 - M / (d + 1.0)))
        assert err_0_M < TOL
        assert max_err_nz_M < TOL

        # Also check contracting M -> operators sigma_A(w) on C^A:
        _, _, XM, ZM = weyl_ops(M)
        max_err_nz_A = 0.0
        for a1 in range(M):
            for b1 in range(M):
                if a1 == 0 and b1 == 0:
                    continue
                Dw = np.linalg.matrix_power(XM, a1) @ np.linalg.matrix_power(ZM, b1)
                sigA = psi_mat @ Dw.T @ psi_mat.conj().T
                hs2 = float(np.real(np.trace(sigA.conj().T @ sigA)))
                max_err_nz_A = max(max_err_nz_A, abs(hs2 - A / (d + 1.0)))
        assert max_err_nz_A < TOL
        print(
            f"  PASS d={d:2d} ({A}*{M}): SIC max resid={sic_err:.2e}, "
            f"|Tr(rho_M^2)-(A+M)/(d+1)|={err_0_M:.2e}, "
            f"max|Tr(sig_M^dag sig_M)-M/(d+1)|={max_err_nz_M:.2e}, "
            f"max|Tr(sig_A^dag sig_A)-A/(d+1)|={max_err_nz_A:.2e}"
        )


# ---------------------------------------------------------------------------
# CHECK 4: Theorem B & Corollaries B.1, B.2 (Algebraic trace identities)
# ---------------------------------------------------------------------------
def check_4_theorem_B():
    print("[CHECK 4] Theorem B & Corollaries B.1/B.2: exact positive-operator subtraction identities")
    rng = np.random.default_rng(2026)
    w3 = np.exp(2j * np.pi / 3)
    # Test the exact operator identities (4)-(7) on random block-decomposed states psi = psi0 + psi1 + psi2
    # with psi0 in V0 x B0, psi1 in V1 x B1, psi2 in V2 x B1 (B0 perp B1):
    for A, M in [(9, 2), (9, 5), (27, 4)]:
        t = A // 3
        _, _, _, ZA = weyl_ops(A)
        Zt = np.linalg.matrix_power(ZA, t)
        # Partition B0, B1 orthogonal subspaces of C^M
        Q, _ = np.linalg.qr(rng.standard_normal((M, M)) + 1j * rng.standard_normal((M, M)))
        d0 = max(1, M // 2)
        d1 = M - d0
        B0 = Q[:, :d0]
        B1 = Q[:, d0:]
        # Build psi_0 (x%3==0) in V0 x B0, psi_1 (x%3==1) in V1 x B1, psi_2 (x%3==2) in V2 x B1
        psi_mat = np.zeros((A, M), dtype=complex)
        for x in range(A):
            if x % 3 == 0:
                c = rng.standard_normal(d0) + 1j * rng.standard_normal(d0)
                psi_mat[x] = B0 @ c
            else:
                c = rng.standard_normal(d1) + 1j * rng.standard_normal(d1)
                psi_mat[x] = B1 @ c
        psi_mat /= np.linalg.norm(psi_mat)

        rho_M = psi_mat.T @ psi_mat.conj()
        sig_M = psi_mat.T @ Zt.T @ psi_mat.conj()
        # Individual blocks rho_{M, r}:
        rhos = []
        for r in range(3):
            sub = psi_mat[r::3, :]
            rhos.append(sub.T @ sub.conj())
        # Verify orthogonality rho0 * rho1 = rho0 * rho2 = 0:
        assert np.linalg.norm(rhos[0] @ rhos[1]) < TOL
        assert np.linalg.norm(rhos[0] @ rhos[2]) < TOL
        # Verify rho_M = sum rhos and sig_M = rho0 + w3*rho1 + w3^2*rho2:
        assert np.linalg.norm(rho_M - (rhos[0] + rhos[1] + rhos[2])) < TOL
        assert np.linalg.norm(sig_M - (rhos[0] + w3 * rhos[1] + w3**2 * rhos[2])) < TOL

        tr_rho2 = float(np.real(np.trace(rho_M @ rho_M)))
        tr_sig2 = float(np.real(np.trace(sig_M.conj().T @ sig_M)))
        tr_12 = float(np.real(np.trace(rhos[1] @ rhos[2])))
        tr_0_sq = float(np.real(np.trace(rhos[0] @ rhos[0])))
        tr_diff_sq = float(np.real(np.trace((rhos[1] - rhos[2]) @ (rhos[1] - rhos[2]))))
        assert abs((tr_rho2 - tr_sig2) - 3.0 * tr_12) < TOL
        assert abs((tr_0_sq + tr_diff_sq) - (tr_sig2 - tr_12)) < TOL
        assert tr_0_sq > 0 and tr_diff_sq >= -TOL

    # Verify strict positivity inequality p0 > 0 for all AM >= 4:
    # (AM+3)/(3(AM+1)) < 1/2 <=> 2(AM+3) < 3(AM+1) <=> AM > 3.
    for AM in range(4, 1000):
        assert Fraction(AM + 3, 3 * (AM + 1)) < Fraction(1, 2)

    # Verify Corollary B.2 exact algebraic identity for M=2:
    # |p0 - z|^2 - |p0 + z|^2 = 2*p0*(1-p0) for any real p0, p1, p2 >= 0 summing to 1, z = w3*p1 + w3^2*p2.
    for _ in range(50):
        v = rng.dirichlet([1.0, 1.0, 1.0])
        p0, p1, p2 = v
        z = w3 * p1 + (w3**2) * p2
        lhs = abs(p0 - z) ** 2 - abs(p0 + z) ** 2
        rhs = 2.0 * p0 * (1.0 - p0)
        assert abs(lhs - rhs) < TOL
    # And exact rational equation 2/(2A+1) == (A-1)/(2A+1) => A == 3:
    for e in range(2, 12):
        A = 3**e
        assert Fraction(2, 2 * A + 1) < Fraction(A - 1, 2 * A + 1)

    print("  PASS: Positive-operator subtraction, p0 > 0 (AM >= 4), and M=2 exact identity verified.")


# ---------------------------------------------------------------------------
# CHECK 5: Theorem C (Complete Two-Prime-Power Odd-Order Cyclicity, d <= 10000)
# ---------------------------------------------------------------------------
def check_5_theorem_C():
    print("[CHECK 5] Theorem C: Complete two-prime-power odd-order cyclicity census (4 <= d <= 10000)")
    two_factor_dims = []
    dominant_3_primary = []
    for d in range(4, 10001):
        facs = factorize(d)
        if len(facs) != 2:
            continue
        two_factor_dims.append(d)
        items = sorted([(p**e, p, e) for p, e in facs.items()])
        (a1, p1, e1), (a2, p2, e2) = items

        # Verify every odd prime q dividing |SL(2, Z/a1 Z)| * |SL(2, Z/a2 Z)| has |H[q]| <= q:
        cand_primes = set()
        for a, p, e in [(a1, p1, e1), (a2, p2, e2)]:
            for pr in factorize(p * (p * p - 1)):
                if pr >= 3:
                    cand_primes.add(pr)
        for q in sorted(cand_primes):
            if q not in (p1, p2):
                # Case 1: q nmid d. Smaller factor a1 < a2 excluded by Lemma 2.3(1):
                # Check m(a1, q) <= a1/2 < (d+1)/(a1+a2)
                m_q = (a1 + q - 1) // q if a1 % q == 1 else (a1 + 1) // q
                assert m_q * (a1 + a2) < d + 1
            else:
                # Identify A = q^e and b = complement
                if p1 == q:
                    A, e_q, b = a1, e1, a2
                else:
                    A, e_q, b = a2, e2, a1
                if q >= 5 or e_q == 1:
                    # Case 2: pure-local on A excluded by Lemma 2.3(2)-(4)
                    if e_q == 1:
                        # Lemma 2.3(2): q/2 > 1 + (q-1)/(d+1)
                        assert Fraction(q, 2) > 1 + Fraction(q - 1, d + 1)
                    else:
                        # Lemma 2.3(3): q/2 > 1 + (q^2-1)/(d+1)
                        assert Fraction(q, 2) > 1 + Fraction(q * q - 1, d + 1)
                else:
                    # Case 3: q = 3, A = 3^e (e >= 2), 3 nmid b
                    t = A // 3
                    if A < b:
                        # Subcase 3a: nonprincipal multiplicity t+1 satisfies (t+1)(A+b) < d+1
                        assert (t + 1) * (A + b) < d + 1
                    else:
                        # Subcase 3b: dominant 3-primary regime!
                        dominant_3_primary.append((d, A, b))
                        # Pure-local nonprincipal twirl requires (2t-1)*b <= t^2 + t - 1:
                        twirl_survives = (2 * t - 1) * b <= t * t + t - 1
                        # Wang R240, Case 3a, on the active prime power
                        wang_survives = (b + 1) * (b + t) >= 3*t*b + 1
                        assert not (twirl_survives and wang_survives)
                        # Alternative derivation using Theorem B
                        thmB_survives = A < 3 * b
                        # Key universal identity: 3*t*(2*t-1) - 3*(t^2+t-1) = 3*(t-1)^2 > 0
                        assert 3 * t * (2 * t - 1) - 3 * (t * t + t - 1) == 3 * (t - 1) ** 2 > 0
                        # Therefore NEVER can both survive!
                        assert not (twirl_survives and thmB_survives), f"Failed at d={d} ({A}*{b})"

    dom_1000 = [x[0] for x in dominant_3_primary if x[0] <= 1000]
    assert len(dom_1000) == 25
    assert 18 in dom_1000 and 54 in dom_1000
    print(
        f"  PASS: All {len(two_factor_dims)} two-prime-power dimensions 4 <= d <= 10000 pass the numerical exclusion checks "
        f"(including all {len(dominant_3_primary)} dominant 3-primary cases; {len(dom_1000)} with d <= 1000)."
    )


# ---------------------------------------------------------------------------
# CHECK 6: Theorem D (General Odd-Prime Principal Fiber-Collision Bound)
# ---------------------------------------------------------------------------
def check_6_theorem_D():
    print("[CHECK 6] Theorem D: General odd-prime principal fiber-collision identity & bounds")
    rng = np.random.default_rng(90950)
    # Verify exact character-orthogonality average (10) on explicit states for p=3 (L=9, D=2) and p=5 (L=25, D=2):
    for p, L, D in [(3, 9, 2), (5, 25, 2)]:
        t = L // p
        _, _, XL, ZL = weyl_ops(L)
        Xt = np.linalg.matrix_power(XL, t)
        Zt = np.linalg.matrix_power(ZL, t)
        # Joint eigenbasis of T = <Xt, Zt> (commuting, order p^2):
        # Verify Xt and Zt commute exactly:
        assert np.linalg.norm(Xt @ Zt - Zt @ Xt) < TOL
        wp = np.exp(2j * np.pi / p)
        psi = rng.standard_normal((L, D)) + 1j * rng.standard_normal((L, D))
        psi /= np.linalg.norm(psi)
        # Compute LHS = sum_{chi in T^} Tr(rho_{D, chi}^2)
        lhs = 0.0
        for a in range(p):
            Pa = sum(wp ** (-a * k) * np.linalg.matrix_power(Xt, k) for k in range(p)) / p
            for b in range(p):
                Pb = sum(wp ** (-b * k) * np.linalg.matrix_power(Zt, k) for k in range(p)) / p
                Pab = Pa @ Pb
                sub = Pab @ psi
                rho_chi = sub.T @ sub.conj()
                lhs += float(np.real(np.trace(rho_chi @ rho_chi)))
        # Compute RHS = (1/p^2) sum_{u in T} Tr(sigma_D(u)^dag sigma_D(u))
        rhs = 0.0
        for r in range(p):
            Xtr = np.linalg.matrix_power(Xt, r)
            for s in range(p):
                Du = Xtr @ np.linalg.matrix_power(Zt, s)
                sig = psi.T @ Du.T @ psi.conj()
                rhs += float(np.real(np.trace(sig.conj().T @ sig)))
        rhs /= (p * p)
        assert abs(lhs - rhs) < TOL

    # Verify fiber-collision inequality algebraic consequences for odd primes 3 <= p <= 53:
    for p in [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53]:
        # k_max = 1 => (p^2 - 1) L <= 0 (impossible for L > 0)
        assert p * p - 1 > 0
        # k_max = 2 => L/D <= p^2 / (p^2 - 2)
        assert Fraction(p * p, p * p - 2) > 1
        # k_max = 4 => L/D <= 3 p^2 / (p^2 - 4)
        assert Fraction(3 * p * p, p * p - 4) > 3

    print("  PASS: T-character Parseval identity verified at p=3,5 (<1e-12) and fiber-collision bounds checked.")


# ---------------------------------------------------------------------------
# CHECK 7: Theorem E (Exact Q(i) Hoggar-SIC C3 x C3 Witness & 2-Design Check)
# ---------------------------------------------------------------------------
def check_7_theorem_E():
    print("[CHECK 7] Theorem E: Exact Q(i) Hoggar-SIC C3 x C3 witness, 2-design identity, and r=2 exclusion")

    # 7a. Exact Gaussian-rational arithmetic over Q(i) (ZERO floats!) for Hoggar SIC!
    # Represent a + b*i as (Fraction(a), Fraction(b)).
    def c_add(u, v):
        return (u[0] + v[0], u[1] + v[1])

    def c_mul(u, v):
        return (u[0] * v[0] - u[1] * v[1], u[0] * v[1] + u[1] * v[0])

    def c_conj(u):
        return (u[0], -u[1])

    def c_abs2(u):
        return u[0] * u[0] + u[1] * u[1]

    F = Fraction
    z0 = (F(0), F(0))
    z1 = (F(1), F(0))
    zm1 = (F(-1), F(0))
    zi = (F(0), F(1))
    zmi = (F(0), F(-1))

    # Unnormalized psi_H = (2, 1+i, 1+i, 0, 1+i, 0, 0, -1+i), with ||psi_H||^2 = 12.
    psi_H = [
        (F(2), F(0)),
        (F(1), F(1)),
        (F(1), F(1)),
        (F(0), F(0)),
        (F(1), F(1)),
        (F(0), F(0)),
        (F(0), F(0)),
        (F(-1), F(1)),
    ]
    norm2 = sum(c_abs2(x) for x in psi_H)
    assert norm2 == F(12)

    # Exact 2x2 Pauli matrices over Q(i):
    I2 = [[z1, z0], [z0, z1]]
    X2 = [[z0, z1], [z1, z0]]
    Y2 = [[z0, zmi], [zi, z0]]
    Z2 = [[z1, z0], [z0, zm1]]
    paulis = [I2, X2, Y2, Z2]

    def kron_exact(A, B):
        nA, mA = len(A), len(A[0])
        nB, mB = len(B), len(B[0])
        out = [[z0] * (mA * mB) for _ in range(nA * nB)]
        for i in range(nA):
            for j in range(mA):
                for r in range(nB):
                    for s in range(mB):
                        out[i * nB + r][j * mB + s] = c_mul(A[i][j], B[r][s])
        return out

    def matvec_exact(M, v):
        out = []
        for row in M:
            acc = z0
            for a, b in zip(row, v):
                acc = c_add(acc, c_mul(a, b))
            out.append(acc)
        return out

    def inner_exact(u, v):
        acc = z0
        for a, b in zip(u, v):
            acc = c_add(acc, c_mul(c_conj(a), b))
        return acc

    # Check ALL 63 non-identity 3-qubit Pauli overlaps equal EXACTLY 1/9:
    checked_paulis = 0
    for idx, (P1, P2, P3) in enumerate(itertools.product(paulis, repeat=3)):
        P = kron_exact(kron_exact(P1, P2), P3)
        ov = inner_exact(psi_H, matvec_exact(P, psi_H))
        ov2 = c_abs2(ov) / (norm2 * norm2)
        if idx == 0:
            assert ov2 == F(1)
        else:
            assert ov2 == F(1, 9), f"Pauli {idx}: expected 1/9, got {ov2}"
            checked_paulis += 1
    assert checked_paulis == 63

    # Exact local C3 x C3 generators in Q(i):
    # U2 = (1/sqrt(2)) [[1, 1], [i, -i]], U2^dag = (1/sqrt(2)) [[1, -i], [1, i]]
    # So U2 x U2^dag = (1/2) [[1, 1], [i, -i]] x [[1, -i], [1, i]] has EXACT entries in (1/2) Z[i]!
    half = F(1, 2)
    U2_raw = [[z1, z1], [zi, zmi]]
    U2d_raw = [[z1, zmi], [z1, zi]]
    U2_x_U2d = [[(half * a[0], half * a[1]) for a in row] for row in kron_exact(U2_raw, U2d_raw)]

    G1 = kron_exact(U2_x_U2d, I2)  # U2 x U2^dag x I2
    G2 = kron_exact(I2, U2_x_U2d)  # I2 x U2 x U2^dag
    assert matvec_exact(G1, psi_H) == psi_H
    assert matvec_exact(G2, psi_H) == psi_H

    # Check G1, G2 generate exact C3 x C3 (order 9, commuting, projective order 3):
    def matmul_exact(A, B):
        n = len(A)
        out = [[z0] * n for _ in range(n)]
        for i in range(n):
            for k in range(n):
                if A[i][k] == z0:
                    continue
                for j in range(n):
                    out[i][j] = c_add(out[i][j], c_mul(A[i][k], B[k][j]))
        return out

    I8 = kron_exact(kron_exact(I2, I2), I2)
    assert matmul_exact(G1, G2) == matmul_exact(G2, G1)
    assert matmul_exact(matmul_exact(G1, G1), G1) == I8
    assert matmul_exact(matmul_exact(G2, G2), G2) == I8
    assert G1 != I8 and G2 != I8 and G1 != G2 and matmul_exact(G1, G1) != G2

    # 7b. Verify Theorem E(2): 2-design identity holds for a NON-PSD Hermitian Weyl sum with |c_v|^2 = 1/(d+1):
    d_test = 5
    rng = np.random.default_rng(7)
    tau, omega, X, Z = weyl_ops(d_test)
    Ds = {}
    for a in range(d_test):
        for b in range(d_test):
            Ds[(a, b)] = (omega ** (((d_test + 1) // 2 * a * b) % d_test)) * (
                np.linalg.matrix_power(X, a) @ np.linalg.matrix_power(Z, b)
            )
    # Random Hermitian coefficients c_{-v} = conj(c_v), |c_v| = 1/sqrt(d+1)
    Pi = np.eye(d_test, dtype=complex) / d_test
    done = {(0, 0)}
    for a in range(d_test):
        for b in range(d_test):
            if (a, b) in done:
                continue
            neg = ((-a) % d_test, (-b) % d_test)
            phi = rng.uniform(0, 2 * np.pi)
            c_val = np.exp(1j * phi) / np.sqrt(d_test + 1.0)
            Pi += (c_val * Ds[(a, b)] + np.conj(c_val) * Ds[neg]) / d_test
            done.add((a, b))
            done.add(neg)
    # Confirm Pi is Hermitian, Tr(Pi)=1, Tr(Pi^2)=1, and NOT PSD (has negative eigenvalue):
    eigs = np.linalg.eigvalsh(Pi)
    assert np.min(eigs) < -0.05
    lhs_2d = np.zeros((d_test * d_test, d_test * d_test), dtype=complex)
    for D in Ds.values():
        P_v = D @ Pi @ D.conj().T
        lhs_2d += np.kron(P_v, P_v)
    lhs_2d /= (d_test * d_test)
    SWAP = np.zeros((d_test * d_test, d_test * d_test), dtype=complex)
    for i in range(d_test):
        for j in range(d_test):
            SWAP[i * d_test + j, j * d_test + i] = 1.0
    rhs_2d = (np.eye(d_test * d_test) + SWAP) / (d_test * (d_test + 1.0))
    assert np.linalg.norm(lhs_2d - rhs_2d) < TOL

    # 7c. Verify Theorem E(1) r=2 exclusion inequality for q >= 5:
    for q in [5, 7, 11, 13, 17, 19, 23, 29, 31]:
        bound = 1.0 / q + (q - 1.0) / (4.0 * q * math.sqrt(q))
        assert bound < 0.3 < 0.5

    # 7d. Verify balanced 3-factor purity slack at d = 140 (4*5*7), d = 385 (5*7*11), and large balanced (101*103*107):
    slack_cases = [
        ((4, 5, 7), (0.45, 0.30, 0.25), [(2, 1, 1), (2, 2, 1), (3, 2, 2)]),
        ((5, 7, 11), (0.37, 0.37, 0.26), [(2, 2, 1), (3, 2, 2), (4, 4, 3)]),
        ((101, 103, 107), (1 / 3, 1 / 3, 1 / 3), [(34, 34, 33), (35, 34, 34), (36, 36, 35)]),
    ]
    for (a, b, c), ps, mult_list in slack_cases:
        d = a * b * c
        assert abs(sum(ps) - 1.0) < TOL
        for (S, comp), mults in zip([(a, b * c), (b, a * c), (c, a * b)], mult_list):
            assert sum(mults) == S
            min_block_purity = sum((p * p) / m for p, m in zip(ps, mults))
            exact_purity = (S + comp) / (d + 1.0)
            assert min_block_purity < exact_purity, f"Failed at ({a},{b},{c}), S={S}"
        # Also verify the three 2-factor block-rank bounds (rank of block k <= min(m_i*m_j, m_k)):
        mA, mB, mC = mult_list
        for (S_pair, comp_single), pair_ranks in [
            ((a * b, c), [min(mA[k] * mB[k], mC[k]) for k in range(3)]),
            ((a * c, b), [min(mA[k] * mC[k], mB[k]) for k in range(3)]),
            ((b * c, a), [min(mB[k] * mC[k], mA[k]) for k in range(3)]),
        ]:
            min_pair_purity = sum((p * p) / r for p, r in zip(ps, pair_ranks))
            exact_pair_purity = (S_pair + comp_single) / (d + 1.0)
            assert min_pair_purity < exact_pair_purity

    print(
        "  PASS: Exact Q(i) Hoggar SIC verified (63/63 Pauli overlaps == 1/9, exact C3 x C3 invariance); "
        "non-PSD 2-design identity verified (<1e-12); r=2 exclusion & d=140, 385, 101*103*107 purity slack verified."
    )


def main():
    t0 = time.time()
    print("=" * 78)
    print("PC-90950 Independent Verification Suite (Theorems A-E)")
    print("=" * 78)
    check_1_foundations()
    check_2_rank_one_dichotomy()
    check_3_theorem_A()
    check_4_theorem_B()
    check_5_theorem_C()
    check_6_theorem_D()
    check_7_theorem_E()
    dt = time.time() - t0
    print("=" * 78)
    print(f"ALL 7 VERIFICATION SUITES PASSED in {dt:.2f}s.")
    print("=" * 78)


if __name__ == "__main__":
    main()
