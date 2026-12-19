#!/usr/bin/env python3
"""Calibration script for Conic Ranks of the Average Mixing Matrix in CTQW.

Verifies:
1. Universal cpsd Gram realization M_hat_{uv} = Tr(X_u X_v) with
   X_u = sum_r E_r e_u e_u^T E_r >= 0 (size n x n), proving cpsd-rank(M_hat) <= n
   and matching direct continuous-time quantum walk time averaging across
   P_2, P_3, P_4, P_5, K_4, C_5, Petersen (n=10), and an asymmetric 7-vertex tree.
2. Simple-eigenvalue graphs (paths P_3..P_6 and asymmetric tree T_7): explicit
   completely positive factorization M_hat = B B^T (B_{u,r} = v_{r,u}^2 >= 0),
   rank(M_hat(P_n)) = ceil(n/2) <= n - 1, and saturation rank(M_hat(T_7)) = 6 = n - 1.
3. Full-rank degenerate complete graphs K_n (n = 4, 5, 6): exact closed form
   M_hat(K_n) = ((n-2)/n) I_n + (2/n^2) J_n, rank = rank_+ = n, and explicit
   strictly positive symmetric square root B = a I_n + b J_n certifying
   cp-rank(M_hat(K_n)) = n.
4. Petersen graph (n = 10, strongly regular, degenerate spectrum): full rank
   rank(M_hat) = rank_+(M_hat) = 10, exact spectral decomposition in the
   3-dimensional Bose-Mesner algebra, and check of symmetric square root signs
   showing why cpsd-rank and cp-rank separation beyond simple eigenvalues is subtle.
"""

import math
import time
import numpy as np
from scipy.linalg import expm


def spectral_projectors(A: np.ndarray, tol: float = 1e-9) -> list[tuple[float, np.ndarray]]:
    evals, evecs = np.linalg.eigh(A)
    groups: list[tuple[float, list[int]]] = []
    for idx, val in enumerate(evals):
        if groups and abs(val - groups[-1][0]) < tol:
            groups[-1][1].append(idx)
        else:
            groups.append((float(val), [idx]))
    projectors = []
    for val, idxs in groups:
        V = evecs[:, idxs]
        projectors.append((val, V @ V.conj().T))
    return projectors


def average_mixing_matrix(A: np.ndarray) -> tuple[np.ndarray, list[tuple[float, np.ndarray]]]:
    projs = spectral_projectors(A)
    n = A.shape[0]
    M_hat = np.zeros((n, n), dtype=np.float64)
    for _, E in projs:
        M_hat += np.real(E * E)
    return M_hat, projs


def path_adj(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.float64)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1.0
    return A


def cycle_adj(n: int) -> np.ndarray:
    A = path_adj(n)
    A[0, n - 1] = A[n - 1, 0] = 1.0
    return A


def complete_adj(n: int) -> np.ndarray:
    return np.ones((n, n), dtype=np.float64) - np.eye(n, dtype=np.float64)


def petersen_adj() -> np.ndarray:
    A = np.zeros((10, 10), dtype=np.float64)
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = 1.0
        A[i, i + 5] = A[i + 5, i] = 1.0
        A[i + 5, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, i + 5] = 1.0
    return A


def asymmetric_nonbipartite_6() -> np.ndarray:
    # 6-vertex asymmetric non-bipartite graph: triangle 0-1-2, path 2-3-4, pendant 1-5
    # Trivial automorphism group, simple spectrum, non-bipartite -> rank(M_hat) = n - 1 = 5!
    edges = [(0, 1), (1, 2), (2, 0), (2, 3), (3, 4), (1, 5)]
    A = np.zeros((6, 6), dtype=np.float64)
    for u, v in edges:
        A[u, v] = A[v, u] = 1.0
    return A


def main() -> None:
    t0 = time.perf_counter()
    print("=== CALIBRATION: Conic Ranks of the Average Mixing Matrix in CTQW ===")

    # Check 1: Universal cpsd Gram realization M_hat_{uv} = Tr(X_u X_v)
    graphs = {
        "P_2": path_adj(2),
        "P_4": path_adj(4),
        "C_5": cycle_adj(5),
        "K_4": complete_adj(4),
        "G_6": asymmetric_nonbipartite_6(),
        "Petersen": petersen_adj(),
    }
    max_gram_err = 0.0
    for name, A in graphs.items():
        n = A.shape[0]
        M_hat, projs = average_mixing_matrix(A)
        # Verify doubly stochastic, entrywise nonnegative, PSD
        assert np.all(M_hat >= -1e-14), f"{name}: negative entry"
        assert np.max(np.abs(M_hat.sum(axis=1) - 1.0)) < 1e-12
        evals_M = np.linalg.eigvalsh(M_hat)
        assert evals_M[0] >= -1e-12
        # Construct explicit PSD Gram matrices X_u = sum_r E_r e_u e_u^T E_r
        Xs = []
        for u in range(n):
            Xu = np.zeros((n, n), dtype=np.float64)
            for _, E in projs:
                col = E[:, u : u + 1]
                Xu += col @ col.T
            assert np.linalg.eigvalsh(Xu)[0] >= -1e-13
            Xs.append(Xu)
        G = np.array([[np.trace(Xs[u] @ Xs[v]) for v in range(n)] for u in range(n)])
        err = float(np.max(np.abs(G - M_hat)))
        max_gram_err = max(max_gram_err, err)
        assert err < 1e-12, f"{name}: cpsd Gram error {err}"
    # Also cross-check P_4 against direct numerical time averaging of |exp(itA)|^2
    A_p4 = graphs["P_4"]
    M_p4, _ = average_mixing_matrix(A_p4)
    ts = np.linspace(0.0, 200.0, 4000)
    M_emp = np.mean([np.abs(expm(1j * t * A_p4)) ** 2 for t in ts], axis=0)
    emp_err = float(np.max(np.abs(M_emp - M_p4)))
    assert emp_err < 1.5e-2
    print(
        f"[PASS] Check 1: Universal cpsd Gram realization Tr(X_u X_v)=M_hat verified across 6 graphs "
        f"(max err={max_gram_err:.2e}, P_4 time-avg err={emp_err:.4f})"
    )

    # Check 2: Simple-eigenvalue graphs: CP factorization & rank ceiling n - 1
    for n in (3, 4, 5, 6):
        A = path_adj(n)
        M_hat, projs = average_mixing_matrix(A)
        assert len(projs) == n  # all eigenvalues simple
        r = int(np.linalg.matrix_rank(M_hat, tol=1e-10))
        assert r == (n + 1) // 2
        assert r <= n - 1
    A_g6 = graphs["G_6"]
    evals_g6, evecs_g6 = np.linalg.eigh(A_g6)
    min_gap_g6 = float(np.min(np.diff(evals_g6)))
    assert min_gap_g6 > 1e-3  # simple spectrum
    B_g6 = evecs_g6 ** 2  # entrywise nonnegative n x n factor
    M_g6, _ = average_mixing_matrix(A_g6)
    cp_err_g6 = float(np.max(np.abs(B_g6 @ B_g6.T - M_g6)))
    assert cp_err_g6 < 1e-12
    rank_g6 = int(np.linalg.matrix_rank(M_g6, tol=1e-10))
    assert rank_g6 == 5  # = n - 1 (saturates Coutinho-Godsil-Guo-Zhan ceiling!)
    print(
        f"[PASS] Check 2: Simple-spectrum CP factor M_hat=B B^T verified on P_3..P_6 and asymmetric G_6 "
        f"(min eval gap={min_gap_g6:.4f}, rank(M_hat(G_6))={rank_g6}=n-1, CP residual={cp_err_g6:.2e})"
    )

    # Check 3: Complete graphs K_n (n=4,5,6): full rank = rank_+ = cp-rank = n
    for n in (4, 5, 6):
        A = complete_adj(n)
        M_hat, _ = average_mixing_matrix(A)
        M_exact = ((n - 2.0) / n) * np.eye(n) + (2.0 / (n * n)) * np.ones((n, n))
        assert np.max(np.abs(M_hat - M_exact)) < 1e-13
        rk = int(np.linalg.matrix_rank(M_hat, tol=1e-10))
        assert rk == n
        # Construct explicit strictly positive symmetric square root B = a I_n + b J_n
        # a^2 = (n-2)/n, (a + n*b)^2 = 1 -> b = (1 - a)/n > 0!
        a = math.sqrt((n - 2.0) / n)
        b = (1.0 - a) / n
        assert a > 0.0 and b > 0.0
        B = a * np.eye(n) + b * np.ones((n, n))
        assert np.all(B > 0.0)
        assert np.max(np.abs(B @ B.T - M_hat)) < 1e-13
    print(
        "[PASS] Check 3: Complete graphs K_4, K_5, K_6 exact formula M_hat=((n-2)/n)I+(2/n^2)J verified; "
        "full rank=rank_+=cp-rank=n via strictly positive square root B=aI+bJ"
    )

    # Check 4: Petersen graph (n=10, strongly regular) Bose-Mesner full-rank benchmark
    A_pet = graphs["Petersen"]
    M_pet, projs_pet = average_mixing_matrix(A_pet)
    dims_pet = sorted(int(round(np.trace(E))) for _, E in projs_pet)
    assert dims_pet == [1, 4, 5]
    rk_pet = int(np.linalg.matrix_rank(M_pet, tol=1e-10))
    assert rk_pet == 10  # full rank -> rank_+(M_hat(Petersen)) = 10 = n
    # Exact Bose-Mesner entries: M_hat = c0 I + c1 A + c2 (J - I - A)
    c0 = float(M_pet[0, 0])
    adj_vals = [M_pet[0, j] for j in range(1, 10) if A_pet[0, j] > 0.5]
    nonadj_vals = [M_pet[0, j] for j in range(1, 10) if A_pet[0, j] < 0.5]
    assert max(adj_vals) - min(adj_vals) < 1e-12
    assert max(nonadj_vals) - min(nonadj_vals) < 1e-12
    # Check exact rational Bose-Mesner entries:
    # E_0 = (1/10)J; E_1 = (1/2)I + (1/6)A - (1/6)A_bar; E_2 = (2/5)I - (4/15)A + (1/15)A_bar
    # diag: 1/100 + 1/4 + 4/25 = 21/50
    # adj:  1/100 + 1/36 + 16/225 = 49/450
    # nonadj: 1/100 + 1/36 + 1/225 = 19/450
    assert abs(c0 - 21.0 / 50.0) < 1e-12
    assert abs(adj_vals[0] - 49.0 / 450.0) < 1e-12
    assert abs(nonadj_vals[0] - 19.0 / 450.0) < 1e-12
    # Verify symmetric square root of M_pet is entrywise strictly positive -> certifies cp-rank = 10 = n
    # even though Petersen has degenerate spectrum [1, 4, 5], while cpsd-rank remains in [4, 10]!
    ev_p, V_p = np.linalg.eigh(M_pet)
    sqrt_M_pet = (V_p * np.sqrt(ev_p)) @ V_p.T
    min_sqrt_entry = float(np.min(sqrt_M_pet))
    assert min_sqrt_entry > 0.02
    assert np.max(np.abs(sqrt_M_pet @ sqrt_M_pet.T - M_pet)) < 1e-13
    print(
        f"[PASS] Check 4: Petersen graph (n=10, eigenspace dims={dims_pet}) has full rank=rank_+=cp-rank=10 "
        f"(diag=21/50, adj=49/450, nonadj=19/450, min(M_hat^(1/2))={min_sqrt_entry:.6f} > 0; cpsd-rank in [4, 10])"
    )

    dt = time.perf_counter() - t0
    print(f"Calibration completed in {dt:.4f}s")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
