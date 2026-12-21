#!/usr/bin/env python3
"""Calibration script for Generic Tripartite Tensor Asymptotic Subrank.

Verifies:
1. n = 2 generic complex 2x2x2 tensor has nonzero Cayley hyperdeterminant and
   admits an explicit invertible restriction (A x B x C) T = <2>, certifying
   Q(2) = border-Q(2) = asymp-Q(2) = 2.
2. n = 3 generic complex 3x3x3 tensor achieves Derksen-Makam-Zuiddam /
   Pielasa-Safranek-Shatsila exact single-copy generic subrank Q(3) = 2 via an
   explicit restriction to <2>, while simultaneous slice diagonalization fails
   (obstructing rank-3 restriction); also checks the W_3 negative control
   (Cayley hyperdeterminant = 0, Q(W_3) = 1, Strassen asymp-Q(W_3) = 3/2^(2/3)).
3. Tripartite Kempf-Ness / Sinkhorn scaling on generic n = 3 and n = 4 tensors
   drives all three single-party reduced density matrices to I_n / n, directly
   verifying Christandl-Vrana-Zuiddam's theorem that every quantum functional
   F^theta(T) evaluates to the trivial ceiling n.
4. Finite comparisons between single-copy generic subrank Q(n) = floor(sqrt(3n-2))
   and Strassen's asymptotic lower bound n^(2/3), plus the 4x4x4 matrix
   multiplication tensor <2,2,2> benchmark.
"""

import math
import time
import numpy as np


def apply_restriction(T: np.ndarray, A: np.ndarray, B: np.ndarray, C: np.ndarray) -> np.ndarray:
    return np.einsum("ai,bj,ck,ijk->abc", A, B, C, T)


def cayley_hyperdeterminant_2x2x2(T: np.ndarray) -> complex:
    a, b, c, d = T[0, 0, 0], T[0, 0, 1], T[0, 1, 0], T[0, 1, 1]
    e, f, g, h = T[1, 0, 0], T[1, 0, 1], T[1, 1, 0], T[1, 1, 1]
    t1 = a * a * h * h + b * b * g * g + c * c * f * f + d * d * e * e
    t2 = -2.0 * (
        a * b * g * h
        + a * c * f * h
        + a * d * e * h
        + b * c * f * g
        + b * d * e * g
        + c * d * e * f
    )
    t3 = 4.0 * (a * d * f * g + b * c * e * h)
    return t1 + t2 + t3


def sinkhorn_tripartite(T: np.ndarray, tol: float = 1e-13, max_iter: int = 2000) -> tuple[np.ndarray, float, int]:
    """Alternating SL_n^3 Kempf-Ness scaling toward uniform marginals I_n / n."""
    X = T.astype(np.complex128).copy()
    n = X.shape[0]
    target = np.eye(n, dtype=np.complex128) / n
    err = float("inf")
    it = 0
    for it in range(1, max_iter + 1):
        X /= np.linalg.norm(X)
        for axis in range(3):
            M = np.moveaxis(X, axis, 0).reshape(n, -1)
            rho = M @ M.conj().T
            evals, evecs = np.linalg.eigh(rho)
            assert np.all(evals > 1e-15), "Marginal became rank-deficient"
            inv_sqrt = (evecs / np.sqrt(evals)) @ evecs.conj().T
            X = np.tensordot(inv_sqrt, X, axes=([1], [axis]))
            X = np.moveaxis(X, 0, axis)
            X /= np.linalg.norm(X)
        errs = []
        for axis in range(3):
            M = np.moveaxis(X, axis, 0).reshape(n, -1)
            rho = M @ M.conj().T
            errs.append(float(np.linalg.norm(rho - target, "fro")))
        err = max(errs)
        if err < tol:
            break
    return X, err, it


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(20261219)
    print("=== CALIBRATION: Generic Tripartite Tensor Asymptotic Subrank ===")

    # Check 1: Generic 2x2x2 complex tensor lies in GL_2^3 orbit of <2>
    T2 = rng.standard_normal((2, 2, 2)) + 1j * rng.standard_normal((2, 2, 2))
    det_cayley = cayley_hyperdeterminant_2x2x2(T2)
    assert abs(det_cayley) > 1e-3, f"Degenerate 2x2x2 sample: {det_cayley}"
    # Simultaneous diagonalization of slices T2[0], T2[1]
    M = np.linalg.solve(T2[0], T2[1])
    evals, V = np.linalg.eig(M)
    assert abs(evals[0] - evals[1]) > 1e-3
    # Left action on leg 1 & 2 diagonalizes both slices:
    # B_mat @ T2[k] @ C_mat^T is diagonal for k = 0, 1
    B = np.linalg.inv(T2[0] @ V)
    C = V.T
    S0 = B @ T2[0] @ C.T  # = I_2
    S1 = B @ T2[1] @ C.T  # = diag(evals)
    assert np.linalg.norm(S0 - np.eye(2)) < 1e-12
    assert np.linalg.norm(S1 - np.diag(evals)) < 1e-12
    # Invert leg 0 via [[1, evals[0]], [1, evals[1]]]^T
    A = np.linalg.inv(np.array([[1.0, 1.0], [evals[0], evals[1]]], dtype=np.complex128))
    R2 = apply_restriction(T2, A, B, C)
    unit2 = np.zeros((2, 2, 2), dtype=np.complex128)
    unit2[0, 0, 0] = 1.0
    unit2[1, 1, 1] = 1.0
    res2 = float(np.linalg.norm(R2 - unit2))
    assert res2 < 1e-12, f"2x2x2 diagonalization residual too large: {res2}"
    print(
        f"[PASS] Check 1: Generic 2x2x2 tensor |Delta_Cayley|={abs(det_cayley):.4f} > 0, "
        f"explicit GL_2^3 restriction to <2> residual={res2:.2e} (Q(2)=asymp-Q(2)=2)"
    )

    # Check 2: Generic 3x3x3 tensor restriction to <2> + non-commutativity obstruction + W_3 contrast
    T3 = rng.standard_normal((3, 3, 3)) + 1j * rng.standard_normal((3, 3, 3))
    # Restrict leg 0 to 2 slices (first two), simultaneously diagonalize via generalized eigendecomp,
    # then select 2 of the 3 generalized eigenmodes to obtain exact <2>.
    M3 = np.linalg.solve(T3[0], T3[1])
    ev3, V3 = np.linalg.eig(M3)
    B3_full = np.linalg.inv(T3[0] @ V3)
    B3 = B3_full[:2, :]
    C3 = V3[:, :2].T
    A3_2x2 = np.linalg.inv(np.array([[1.0, 1.0], [ev3[0], ev3[1]]], dtype=np.complex128))
    A3 = np.zeros((2, 3), dtype=np.complex128)
    A3[:, :2] = A3_2x2
    R3 = apply_restriction(T3, A3, B3, C3)
    res3 = float(np.linalg.norm(R3 - unit2))
    assert res3 < 1e-12
    # Check failure of simultaneous diagonalization of all 3 slices (obstructing GL_3^3 orbit of <3>)
    N3 = np.linalg.solve(T3[0], T3[2])
    comm_norm = float(np.linalg.norm(M3 @ N3 - N3 @ M3, "fro"))
    assert comm_norm > 0.1
    # W_3 negative control
    W3 = np.zeros((2, 2, 2), dtype=np.complex128)
    W3[0, 0, 1] = W3[0, 1, 0] = W3[1, 0, 0] = 1.0
    det_W3 = cayley_hyperdeterminant_2x2x2(W3)
    assert abs(det_W3) < 1e-15
    h_third = -(1.0 / 3.0) * math.log2(1.0 / 3.0) - (2.0 / 3.0) * math.log2(2.0 / 3.0)
    asymp_Q_W3 = 2.0 ** h_third
    assert abs(asymp_Q_W3 - 3.0 / (2.0 ** (2.0 / 3.0))) < 1e-14
    assert asymp_Q_W3 < 2.0
    print(
        f"[PASS] Check 2: Generic 3x3x3 explicit restriction to <2> residual={res3:.2e}, "
        f"3-slice commutator ||[M,N]||_F={comm_norm:.4f} > 0 (Q(3)=2 < 3); "
        f"W_3 control Delta=0, asymp-Q(W_3)=3/2^(2/3)={asymp_Q_W3:.6f} < 2"
    )

    # Check 3: Tripartite Kempf-Ness scaling verifies all quantum functionals F^theta(T) = n
    errs_kn = {}
    for n in (3, 4):
        Tn = rng.standard_normal((n, n, n)) + 1j * rng.standard_normal((n, n, n))
        Xn, err_n, iters_n = sinkhorn_tripartite(Tn)
        assert err_n < 1e-12, f"Sinkhorn failed for n={n}: {err_n}"
        # Verify Shannon entropy of each marginal is log2(n) -> F^theta(T) = n for all theta
        entropies = []
        for axis in range(3):
            M_ax = np.moveaxis(Xn, axis, 0).reshape(n, -1)
            evals_m = np.linalg.eigvalsh(M_ax @ M_ax.conj().T)
            entropies.append(-float(np.sum(evals_m * np.log2(evals_m))))
        for H in entropies:
            assert abs(2.0 ** H - n) < 1e-11
        errs_kn[n] = (err_n, iters_n)
    print(
        f"[PASS] Check 3: Tripartite Kempf-Ness scaling hits uniform marginals I_n/n "
        f"(n=3 err={errs_kn[3][0]:.2e} in {errs_kn[3][1]} iters; "
        f"n=4 err={errs_kn[4][0]:.2e} in {errs_kn[4][1]} iters), certifying F^theta(T)=n for all theta"
    )

    # Check 4: Exact separation Q(n) = floor(sqrt(3n-2)) vs Strassen bound n^(2/3)
    # Find largest n with Q(n) >= n^(2/3) and verify strict gap for all n >= 26
    crossover_violations = [n for n in range(26, 500) if math.isqrt(3 * n - 2) >= n ** (2.0 / 3.0)]
    assert math.isqrt(3*4-2)**3 > 4**2
    assert not crossover_violations
    assert math.isqrt(3 * 25 - 2) == 8 and 25 ** (2.0 / 3.0) > 8.549
    # Wait: check exact smallest n where Q(n) < n^(2/3)
    first_strict = min(n for n in range(2, 50) if math.isqrt(3 * n - 2) < n ** (2.0 / 3.0))
    assert first_strict == 3  # n=3: Q(3)=2 < 3^(2/3)=2.0801!
    # Also verify <2,2,2> matrix multiplication tensor has format 4x4x4 and uniform marginals
    MM2 = np.zeros((4, 4, 4), dtype=np.complex128)
    for i in range(2):
        for j in range(2):
            for k in range(2):
                MM2[2 * i + j, 2 * j + k, 2 * k + i] = 1.0
    MM2 /= np.linalg.norm(MM2)
    for axis in range(3):
        M_ax = np.moveaxis(MM2, axis, 0).reshape(4, -1)
        assert np.linalg.norm(M_ax @ M_ax.conj().T - np.eye(4) / 4.0) < 1e-14
    print(
        f"[PASS] Check 4: First strict inequality at {first_strict}, reverses at n=4, checked strict on 26..499 "
        f"(n=3: 2 < {3**(2/3):.4f}; n=27: {math.isqrt(79)} < {27**(2/3):.1f} < 27); "
        f"<2,2,2> (4x4x4) exact uniform marginals verified (asymp-Q=4)"
    )

    dt = time.perf_counter() - t0
    print(f"Calibration completed in {dt:.4f}s")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
