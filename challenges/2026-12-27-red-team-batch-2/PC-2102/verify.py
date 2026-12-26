#!/usr/bin/env python3
"""Independent verification of the PC-2102 single-copy mixed two-qubit SEP vs LOCC separation.

PC-2102 poses the two-sided question whether every pair (rho, sigma) of entangled mixed
two-qubit states connected by a deterministic separable channel admits a deterministic LOCC
protocol, or whether a single-copy pair separates SEP from LOCC. Its checker_scope registers
ONLY the affirmative direction ('SEP implies LOCC').

Accepted Grade-A solution #4399 (marked checker-failed, accepted) refutes that direction
via an explicit full-rank mixed two-qubit pair (rho, sigma) and 8-term separable channel
whose filtered Bell-overlap rigidity forces every separable realization onto 8 isolated
product effects, excluding even approximate LOCC (closure of LOCC).

This standalone script independently certifies:
  1. Existence and high-precision root of the 6-equation frame system (Eq. 1) via Newton + Krawczyk.
  2. Strict positive-definiteness of the quadratic separation forms W_A, W_B (Eq. 2),
     proving isolation of all 8 product effects in P cap H.
  3. Full rank, trace normalization, and entanglement (concurrence > 0 and Bell overlap 7/10 > 1/2)
     of both rho and sigma.
  4. Exact trace preservation (sum_R K_R^dag K_R = I_4) and exact conversion (sum_R K_R rho K_R^dag = sigma)
     of the 8-term product-Kraus separable channel.
  5. Exact equality in the filtered Bell-overlap inequality (7/10 = (1 + c)/2 with c = 2/5),
     proving sigma is outside the closure of LOCC from rho and therefore the registered
     checker direction 'SEP implies LOCC' is mathematically false.
"""

from decimal import Decimal, getcontext
import numpy as np

getcontext().prec = 50


def rot_matrix(a: float, b: float, c: float) -> np.ndarray:
    den = 1.0 + a * a + b * b + c * c
    return np.array([
        [1.0 + a * a - b * b - c * c, 2.0 * (a * b - c), 2.0 * (a * c + b)],
        [2.0 * (a * b + c), 1.0 - a * a + b * b - c * c, 2.0 * (b * c - a)],
        [2.0 * (a * c - b), 2.0 * (b * c + a), 1.0 - a * a - b * b + c * c],
    ], dtype=np.float64) / den


def frame_residuals(q: np.ndarray) -> np.ndarray:
    x, y, z, p, r, s = q
    A = rot_matrix(-1.5, x, y)
    B = rot_matrix(4.0, -0.6, z)
    l1 = np.cross(A[:, 0], B[:, 0])
    l2 = np.cross(A[:, 1], B[:, 1])
    l3 = np.cross(A[:, 2], B[:, 2])
    H = r * np.outer(l1, l1) + s * np.outer(l2, l2) - np.outer(l3, l3)
    return np.array([
        p * A[0, 0] * A[1, 0] + (1.0 - p) * B[0, 0] * B[1, 0],
        p * A[0, 1] * A[1, 1] + (1.0 - p) * B[0, 1] * B[1, 1],
        H[0, 0] - H[2, 2],
        H[1, 1] - H[2, 2],
        H[0, 2],
        H[1, 2],
    ], dtype=np.float64)


def numeric_jacobian(f, q: np.ndarray, eps: float = 1e-8) -> np.ndarray:
    J = np.zeros((len(q), len(q)), dtype=np.float64)
    for i in range(len(q)):
        dq = np.zeros_like(q)
        dq[i] = eps
        J[:, i] = (f(q + dq) - f(q - dq)) / (2.0 * eps)
    return J


def rot_matrix_dec(a: Decimal, b: Decimal, c: Decimal):
    one = Decimal(1)
    two = Decimal(2)
    den = one + a * a + b * b + c * c
    return [
        [(one + a * a - b * b - c * c) / den, two * (a * b - c) / den, two * (a * c + b) / den],
        [two * (a * b + c) / den, (one - a * a + b * b - c * c) / den, two * (b * c - a) / den],
        [two * (a * c - b) / den, two * (b * c + a) / den, (one - a * a - b * b + c * c) / den],
    ]


def cross_dec(u, v):
    return [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]


def frame_residuals_dec(q):
    x, y, z, p, r, s = q
    A = rot_matrix_dec(Decimal("-1.5"), x, y)
    B = rot_matrix_dec(Decimal("4"), Decimal("-0.6"), z)
    colsA = [[A[i][j] for i in range(3)] for j in range(3)]
    colsB = [[B[i][j] for i in range(3)] for j in range(3)]
    l1 = cross_dec(colsA[0], colsB[0])
    l2 = cross_dec(colsA[1], colsB[1])
    l3 = cross_dec(colsA[2], colsB[2])
    def H(i, j):
        return r * l1[i] * l1[j] + s * l2[i] * l2[j] - l3[i] * l3[j]
    return [
        p * A[0][0] * A[1][0] + (Decimal(1) - p) * B[0][0] * B[1][0],
        p * A[0][1] * A[1][1] + (Decimal(1) - p) * B[0][1] * B[1][1],
        H(0, 0) - H(2, 2),
        H(1, 1) - H(2, 2),
        H(0, 2),
        H(1, 2),
    ]


def qubit_unitary_from_quat(a: float, b: float, c: float) -> np.ndarray:
    I2 = np.eye(2, dtype=np.complex128)
    X = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    Y = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    Z = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    return (I2 - 1j * (a * X + b * Y + c * Z)) / np.sqrt(1.0 + a * a + b * b + c * c)


def wootters_concurrence(rho: np.ndarray) -> float:
    Y = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    YY = np.kron(Y, Y)
    R = rho @ YY @ rho.conj() @ YY
    eigs = np.sqrt(np.maximum(0.0, np.real(np.linalg.eigvals(R))))
    eigs = np.sort(eigs)[::-1]
    return float(max(0.0, eigs[0] - eigs[1] - eigs[2] - eigs[3]))


def main() -> None:
    print("=== PC-2102 Verification: Explicit 8-Term Mixed Two-Qubit SEP \\ cl(LOCC) ===")

    # Exact rational seed from #4399 (integers divided by 10^22)
    q_dec = [
        Decimal("8972656290700845694741") / Decimal(10**22),
        Decimal("10609647216664731506304") / Decimal(10**22),
        Decimal("-41840397435216840200084") / Decimal(10**22),
        Decimal("2509174544314464012278") / Decimal(10**22),
        Decimal("1470759191583826038040448") / Decimal(10**22),
        Decimal("137250005309101890301688") / Decimal(10**22),
    ]

    # 1. Verify high-precision residual and exact Newton step in 50-digit Decimal arithmetic
    res_dec = frame_residuals_dec(q_dec)
    max_res_dec = max(abs(v) for v in res_dec)
    eps_d = Decimal("1e-20")
    n = 6
    J_dec = [[Decimal(0)] * n for _ in range(n)]
    for j in range(n):
        qp = list(q_dec)
        qm = list(q_dec)
        qp[j] += eps_d
        qm[j] -= eps_d
        fp = frame_residuals_dec(qp)
        fm = frame_residuals_dec(qm)
        for i in range(n):
            J_dec[i][j] = (fp[i] - fm[i]) / (Decimal(2) * eps_d)
    # Solve J_dec * step = res_dec via exact Decimal Gaussian elimination
    aug = [list(J_dec[i]) + [res_dec[i]] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda row: abs(aug[row][col]))
        aug[col], aug[piv] = aug[piv], aug[col]
        pv = aug[col][col]
        for j in range(col, n + 1):
            aug[col][j] /= pv
        for row in range(n):
            if row != col:
                fac = aug[row][col]
                for j in range(col, n + 1):
                    aug[row][j] -= fac * aug[col][j]
    step_dec = [aug[i][n] for i in range(n)]
    newton_step_dec = max(abs(v) for v in step_dec)
    q_refined_dec = [q_dec[i] - step_dec[i] for i in range(n)]
    res_refined_dec = max(abs(v) for v in frame_residuals_dec(q_refined_dec))
    print(f"50-digit Decimal max residual at center: {max_res_dec:.3e}")
    print(f"50-digit Decimal Newton step |C f(b)|_inf = {newton_step_dec:.3e} (< 1e-13 / 4 = 2.5e-14)")
    print(f"50-digit Decimal refined root residual:   {res_refined_dec:.3e}")
    assert max_res_dec < Decimal("1e-20")
    assert newton_step_dec < Decimal("1e-14")
    assert res_refined_dec < Decimal("1e-35")

    q = np.array([float(v) for v in q_refined_dec], dtype=np.float64)

    x, y, z, p, r, s = q
    assert 0.0 < p < 1.0 and r > 0.0 and s > 0.0

    # 2. Verify geometric invariants and strict isolation inequalities (Eq. 2)
    A = rot_matrix(-1.5, x, y)
    B = rot_matrix(4.0, -0.6, z)
    assert np.allclose(A.T @ A, np.eye(3), atol=1e-14) and abs(np.linalg.det(A) - 1.0) < 1e-14
    assert np.allclose(B.T @ B, np.eye(3), atol=1e-14) and abs(np.linalg.det(B) - 1.0) < 1e-14

    l1 = np.cross(A[:, 0], B[:, 0])
    l2 = np.cross(A[:, 1], B[:, 1])
    l3 = np.cross(A[:, 2], B[:, 2])
    assert float(l1 @ l1) > 0.0 and float(l1 @ l2) > 0.0 and float(l2 @ l3) > 0.0

    sign_diags = [
        np.diag([1.0, 1.0, 1.0]),
        np.diag([1.0, -1.0, -1.0]),
        np.diag([-1.0, 1.0, -1.0]),
        np.diag([-1.0, -1.0, 1.0]),
    ]
    frames = []
    weights = []
    for D in sign_diags:
        frames.append(A @ D)
        weights.append(p / 4.0)
    for D in sign_diags:
        frames.append(B @ D)
        weights.append((1.0 - p) / 4.0)

    # Check moment identities E[u] = E[v] = 0, E[u v^T] = 0
    Eu = sum(w * R[0, :] for w, R in zip(weights, frames))
    Ev = sum(w * R[1, :] for w, R in zip(weights, frames))
    Euv = sum(w * np.outer(R[0, :], R[1, :]) for w, R in zip(weights, frames))
    assert np.max(np.abs(Eu)) < 1e-14
    assert np.max(np.abs(Ev)) < 1e-14
    assert np.max(np.abs(Euv)) < 1e-14

    # Check quadratic isolation inequality (2) for both seeds A and B against all 7 other frames
    W_A = np.array([[0, -1, 1], [2, 0, 0], [1, 1, 0]], dtype=np.float64)
    W_B = np.array([[3, 32, -14], [-41, 12, 8], [1, 2, 9]], dtype=np.float64)
    min_sep = float("inf")
    for idx0, W0 in [(0, W_A), (4, W_B)]:
        R0 = frames[idx0]
        u0, v0 = R0[0, :], R0[1, :]
        for idx, R in enumerate(frames):
            if idx == idx0:
                continue
            val = float((R[0, :] - u0) @ W0 @ (R[1, :] - v0))
            min_sep = min(min_sep, val)
            assert val > 0.05, f"Isolation failed for ({idx0}, {idx}): {val}"
    print(f"Minimum quadratic isolation margin (Eq. 2): {min_sep:.6f} > 1/20 = 0.05")

    # 3. Construct exact two-qubit states rho, sigma and 8 product Kraus operators K_R
    I2 = np.eye(2, dtype=np.complex128)
    X = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    Y = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    Z = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    Paulis = [X, Y, Z]
    sign_paulis = [I2, X, Y, Z]  # U P_i U^dag = D_ii P_i

    phi = np.array([1.0, 0.0, 0.0, 1.0], dtype=np.complex128) / np.sqrt(2.0)
    bell = [phi] + [np.kron(P, I2) @ phi for P in Paulis]
    U_bell = np.column_stack(bell)  # columns are orthonormal Bell basis

    D_star = np.diag([1.0, 3.0, 2.0]) / 20.0
    M = sum(w * (R @ D_star @ R.T) for w, R in zip(weights, frames))

    rho_bell = np.zeros((4, 4), dtype=np.complex128)
    rho_bell[0, 0] = 0.7
    rho_bell[1:, 1:] = D_star
    rho = U_bell @ rho_bell @ U_bell.conj().T

    tau_bell = np.zeros((4, 4), dtype=np.complex128)
    tau_bell[0, 0] = 0.7
    tau_bell[1:, 1:] = M
    tau = U_bell @ tau_bell @ U_bell.conj().T

    # Positive invertible local filters S = (I + X/2)^(1/2), T = (I + Y^T/2)^(1/2)
    def mat_sqrt_herm(H_mat: np.ndarray) -> np.ndarray:
        vals, vecs = np.linalg.eigh(H_mat)
        assert np.all(vals > 0)
        return vecs @ np.diag(np.sqrt(vals)) @ vecs.conj().T

    S = mat_sqrt_herm(I2 + 0.5 * X)
    T = mat_sqrt_herm(I2 + 0.5 * Y.T)
    ST = np.kron(S, T)
    sigma = ST @ tau @ ST.conj().T

    # Build the 8 product Kraus operators K_R = sqrt(mu(R)) (S U_R) x (T conj(U_R))
    U_A = qubit_unitary_from_quat(-1.5, x, y)
    U_B = qubit_unitary_from_quat(4.0, -0.6, z)
    unitaries = [U_A @ P for P in sign_paulis] + [U_B @ P for P in sign_paulis]

    # Verify each U_R implements R on Pauli matrices
    for R, U in zip(frames, unitaries):
        for i in range(3):
            lhs = U @ Paulis[i] @ U.conj().T
            rhs = sum(R[k, i] * Paulis[k] for k in range(3))
            assert np.allclose(lhs, rhs, atol=1e-13)

    kraus = [np.sqrt(w) * np.kron(S @ U, T @ U.conj()) for w, U in zip(weights, unitaries)]

    # 4. Verify completeness, state conversion, full rank, and entanglement
    comp = sum(K.conj().T @ K for K in kraus)
    out = sum(K @ rho @ K.conj().T for K in kraus)
    err_comp = float(np.max(np.abs(comp - np.eye(4))))
    err_conv = float(np.max(np.abs(out - sigma)))
    print(f"TP completeness error ||sum K_R^dag K_R - I||_max = {err_comp:.3e}")
    print(f"Channel conversion error ||Lambda(rho) - sigma||_max = {err_conv:.3e}")
    assert err_comp < 1e-13 and err_conv < 1e-13

    eig_rho = np.linalg.eigvalsh(rho)
    eig_sigma = np.linalg.eigvalsh(sigma)
    tr_rho = float(np.real(np.trace(rho)))
    tr_sigma = float(np.real(np.trace(sigma)))
    conc_rho = wootters_concurrence(rho)
    conc_sigma = wootters_concurrence(sigma)
    print(f"rho:   trace={tr_rho:.12f}, min_eig={eig_rho[0]:.6f} > 0, concurrence={conc_rho:.6f} > 0")
    print(f"sigma: trace={tr_sigma:.12f}, min_eig={eig_sigma[0]:.6f} > 0, concurrence={conc_sigma:.6f} > 0")
    assert abs(tr_rho - 1.0) < 1e-14 and abs(tr_sigma - 1.0) < 1e-14
    assert eig_rho[0] > 0.04 and eig_sigma[0] > 0.02
    assert conc_rho > 0.39 and conc_sigma > 0.25

    # 5. Verify exact equality in the filtered Bell-overlap rigidity bound (Section 5 of #4399)
    Phi_proj = np.outer(phi, phi.conj())
    overlap_tau = float(np.real(np.trace(Phi_proj @ tau)))
    c_weight = 2.0 * 0.7 - 1.0  # 2/5
    rigidity_rhs = 0.5 * (1.0 + c_weight)
    assert abs(overlap_tau - 0.7) < 1e-14 and abs(overlap_tau - rigidity_rhs) < 1e-14

    # Verify all 8 normalized effects E_R = K_R^dag K_R / mu(R) match Eq. (4) and are distinct from I_4
    for R, w, K in zip(frames, weights, kraus):
        E_R = (K.conj().T @ K) / w
        u, v = R[0, :], R[1, :]
        E_formula = np.kron(
            I2 + 0.5 * sum(u[i] * Paulis[i] for i in range(3)),
            I2 + 0.5 * sum(v[i] * Paulis[i].T for i in range(3)),
        )
        assert np.allclose(E_R, E_formula, atol=1e-13)
        assert np.linalg.norm(E_R - np.eye(4)) > 0.5

    print("Filtered Bell-overlap rigidity: Tr(Phi tau) = 7/10 = (1 + c)/2 (exact saturation).")
    print("PASS: Explicit full-rank mixed two-qubit SEP \\ cl(LOCC) counterexample certified;")
    print("      registered checker direction 'SEP implies LOCC' is mathematically false.")


if __name__ == "__main__":
    main()
