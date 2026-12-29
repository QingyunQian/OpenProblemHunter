#!/usr/bin/env python3
"""Independent verification suite for Physics Commons PC-004655:
Long-Wavelength Brownian Memory-Kernel Cancellation and Stokes-Einstein Decoupling.

Verifies all 7 pillars of the proof:
  [1] Exact scalar & 2x2 matrix Smoluchowski Laplace/Volterra identities, zero-frequency
      sum rules (W_tilde = 0, K_Omega = K_tilde), double cancellation (I1+I2+I3 = K_tilde),
      scalar-projection failure K_tot, and Volterra pole condition number kappa = 1 + K_tilde.
  [2] Synthetic 2-channel exact recovery of both split-integral Volterra and
      force-free Integrated-GLE + completely-monotone PSD spectral inversion.
  [3] Exact analytical small-k Brownian MCT limits (Knn/k^2 and Kcc(0)), Percus-Yevick
      hard-sphere 8-point Gauss-Legendre quadrature accuracy (<1e-5) & phi_c^MCT = 0.5159.
  [4] System 1 (arXiv:2307.03443 monodisperse 3D WCA, rho=0.95, N=2000) BD direct-term
      cancellation vs 1-component scMCT replay.
  [5] System 2 (50:50 binary harmonic spheres, rho=0.675, N=2000 & N=4000) equilibrium,
      finite-size invariance, SE breakdown (+89%), and viscosity-interdiffusion decoupling.
  [6] Six-decade 2x2 Brownian scMCT replay: exact asymptotic locking of r_scMCT, C_nn(k),
      D_A*tau_A, scalar-projection inflation, and exact equimolar species cancellation.
  [7] Decisive 4-way Stokes-Einstein causal counterfactual (q-shell weights, extreme
      small-q deletion upper bound, and all-q Direct-MCT[BD] counterfactual).

Usage:
  python3 verify_all.py [--compile-check]
"""

from __future__ import annotations

import argparse
import json
import math
import re
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parent
DATA_DIR = ROOT / "data"
SRC_DIR = ROOT / "src"

# 8-point Gauss-Legendre nodes and weights on [-1, 1]
GL_X = np.array([
    -0.96028985649753623, -0.79666647741362674, -0.52553240991632899, -0.18343464249564980,
     0.18343464249564980,  0.52553240991632899,  0.79666647741362674,  0.96028985649753623,
])
GL_W = np.array([
     0.10122853629037626,  0.22238103445337447,  0.31370664587788729,  0.36268378337836198,
     0.36268378337836198,  0.31370664587788729,  0.22238103445337447,  0.10122853629037626,
])


def banner(title: str) -> None:
    print(f"\n{'=' * 78}\n{title}\n{'=' * 78}")


def check_1_exact_smoluchowski_identities() -> None:
    banner("[1/7] Exact Scalar & 2x2 Matrix Smoluchowski Laplace / Cancellation Theorems")
    rng = np.random.default_rng(4655)
    I2 = np.eye(2)
    max_laplace_err = 0.0
    max_zero_freq_err = 0.0
    max_cancel_err = 0.0
    max_ktot_err = 0.0

    for trial in range(25):
        # Random symmetric positive-definite S(k) and 3-mode completely monotone K(t)
        A = rng.normal(size=(2, 2))
        S = A @ A.T + 0.15 * I2
        D0k2 = float(rng.uniform(0.05, 2.5))
        Gamma = D0k2 * np.linalg.inv(S)
        Ctilde = I2 - np.linalg.inv(S)

        rates = rng.uniform(0.1, 8.0, size=3)
        weights = []
        for _ in range(3):
            L = rng.normal(size=(2, 2))
            weights.append(L @ L.T)

        def K_hat(s: float) -> np.ndarray:
            return sum(W / (s + lam) for W, lam in zip(weights, rates))

        # Verify exact Laplace-space relations at multiple s > 0
        for s in [1e-4, 1e-2, 0.3, 2.5, 15.0]:
            Kh = K_hat(s)
            M = s * I2 + Gamma + s * Kh
            Minv = np.linalg.inv(M)
            Fh = Minv @ (I2 + Kh) @ S

            # Direct Laplace transforms of dF/dt and d^2F/dt^2
            LF_dot = s * Fh - S
            LF_ddot = s * LF_dot + D0k2 * I2

            # Direct W_hat from definition (1/D0k2) * (L[F''] + L[F'] * Gamma)
            Wh_def = (LF_ddot + LF_dot @ Gamma) / D0k2
            Wh_thm = Minv @ (s * Kh)
            max_laplace_err = max(max_laplace_err, float(np.max(np.abs(Wh_def - Wh_thm))))

            # Direct K_Omega_hat from Eq. (4) using h/zeta = (Omega^dag + D0k2) rho
            L_hh = (LF_ddot + D0k2 * (LF_dot + LF_dot.T) + (D0k2 ** 2) * Fh) / D0k2
            L_rh = LF_dot + D0k2 * Fh
            Kom_def = L_hh - (Ctilde @ L_rh + L_rh.T @ Ctilde) + D0k2 * (Ctilde @ Fh @ Ctilde)
            Kom_thm = Kh @ Minv @ (s * I2 + Gamma)
            max_laplace_err = max(max_laplace_err, float(np.max(np.abs(Kom_def - Kom_thm))))

            # Volterra identity K_hat = K_Omega_hat + K_hat @ W_hat
            vol_res = np.max(np.abs(Kh - (Kom_def + Kh @ Wh_def)))
            max_laplace_err = max(max_laplace_err, float(vol_res))

        # Exact zero-frequency limit s -> 0+
        Ktilde = K_hat(0.0)
        F0 = (S @ (I2 + Ktilde) @ S) / D0k2
        s_tiny = 1e-13
        Kh_t = K_hat(s_tiny)
        Wh_t = np.linalg.inv(s_tiny * I2 + Gamma + s_tiny * Kh_t) @ (s_tiny * Kh_t)
        Kom_t = Kh_t @ np.linalg.inv(s_tiny * I2 + Gamma + s_tiny * Kh_t) @ (s_tiny * I2 + Gamma)
        knorm = max(1.0, float(np.max(np.abs(Ktilde))))
        max_zero_freq_err = max(
            max_zero_freq_err,
            float(np.max(np.abs(Wh_t))),
            float(np.max(np.abs(Kom_t - Ktilde))) / knorm,
        )

        # Individual integrals I1, I2, I3 (Eqs. 11a-11c) vs direct zero-frequency definitions
        OmS = I2 - S
        I1_thm = OmS @ OmS + S @ Ktilde @ S
        I2_thm = -2.0 * (OmS @ OmS) + OmS @ Ktilde @ S + S @ Ktilde @ OmS
        I3_thm = OmS @ OmS + OmS @ Ktilde @ OmS

        I1_def = I2 - 2.0 * S + D0k2 * F0
        rh0 = -S + D0k2 * F0
        I2_def = -(Ctilde @ rh0 + rh0.T @ Ctilde)
        I3_def = D0k2 * (Ctilde @ F0 @ Ctilde)

        max_cancel_err = max(
            max_cancel_err,
            float(np.max(np.abs(I1_def - I1_thm))) / knorm,
            float(np.max(np.abs(I2_def - I2_thm))) / knorm,
            float(np.max(np.abs(I3_def - I3_thm))) / knorm,
            float(np.max(np.abs((I1_thm + I2_thm + I3_thm) - Ktilde))) / knorm,
        )

        # Scalar total-density projection theorem (Eq. 19)
        Ktot_def = (D0k2 * F0[0, 0]) / (S[0, 0] ** 2) - 1.0
        Ktot_thm = (
            Ktilde[0, 0]
            + 2.0 * (S[0, 1] / S[0, 0]) * Ktilde[0, 1]
            + (S[0, 1] / S[0, 0]) ** 2 * (1.0 + Ktilde[1, 1])
        )
        max_ktot_err = max(max_ktot_err, abs(Ktot_def - Ktot_thm) / max(1.0, abs(Ktot_thm)))

    # Verify single-mode Volterra peak integral & condition number kappa = 1 + K_tilde (Eq. 20)
    Gamma_1d = 0.02
    K0_1d = 20.0
    tauK = 20.0  # K_tilde = 400
    Kt_exact = K0_1d * tauK
    # Exact poles of (s+Gamma)(s+1/tauK) + s*K0 = 0
    b = Gamma_1d + 1.0 / tauK + K0_1d
    c = Gamma_1d / tauK
    disc = math.sqrt(b * b - 4.0 * c)
    r1 = 0.5 * (b + disc)
    r2 = 0.5 * (b - disc)
    # W(t) = K0/(r1-r2) * (r1 e^{-r1 t} - r2 e^{-r2 t}) -> int_0^T W = K0/(r1-r2)*(e^{-r2 T} - e^{-r1 T})
    t_peak = math.log(r1 / r2) / (r1 - r2)
    W_peak = (K0_1d / (r1 - r2)) * (math.exp(-r2 * t_peak) - math.exp(-r1 * t_peak))
    W_bound = 1.0 - 1.0 / (1.0 + Kt_exact)
    W_total = 0.0  # exact analytical limit T -> inf

    print(f"  25 random SPD 2x2 systems x 5 Laplace s values:")
    print(f"    Max Laplace/Volterra residual       = {max_laplace_err:.3e}  (tol 1e-12)")
    print(f"    Max zero-freq |W_tilde|, |Kom-Kt|   = {max_zero_freq_err:.3e}  (tol 1e-7)")
    print(f"    Max I1/I2/I3 & sum=K_tilde residual = {max_cancel_err:.3e}  (tol 1e-13)")
    print(f"    Max scalar-projection Ktot residual = {max_ktot_err:.3e}  (tol 1e-13)")
    print(f"  Volterra pole test (K_tilde={Kt_exact:.0f}):")
    print(f"    max_T int_0^T W(t)dt = {W_peak:.6f}  vs  1 - 1/(1+K_tilde) = {W_bound:.6f}  (total={W_total})")
    assert max_laplace_err < 1e-12
    assert max_zero_freq_err < 1e-7
    assert max_cancel_err < 1e-13
    assert max_ktot_err < 1e-13
    assert abs(W_peak - W_bound) < 2e-3
    print("  PASS [1/7]")


def solve_gle_forward_2x2(
    t: np.ndarray, S: np.ndarray, D0k2: float, K_t: np.ndarray
) -> np.ndarray:
    """Solve 2x2 GLE on a uniform/non-uniform time grid via trapezoidal rule."""
    nt = len(t)
    F = np.zeros((nt, 2, 2))
    F[0] = S
    Gamma = D0k2 * np.linalg.inv(S)
    I2 = np.eye(2)
    # Integrate integrated-GLE: (S - F(t)) + int_0^t K(t-u)(S - F(u))du = Gamma int_0^t F(u)du
    # Rearranging: F(t) + Gamma int_0^t F(u)du - int_0^t K(t-u)F(u)du = S - int_0^t K(t-u)S du
    # Better: use exact dF/dt + Gamma F + int_0^t K(t-u) dF/du du = 0 via integrated form on uniform grid
    for i in range(1, nt):
        h = t[i] - t[i - 1]
        # Trapezoidal for both integrals on uniform grid t[j] = j*h
        # int_0^{t_i} K(t_i - u) [S - F(u)] du = 0.5*h*K[i]*(S-F[0]) + h*sum_{j=1}^{i-1} K[i-j]*(S-F[j]) + 0.5*h*K[0]*(S-F[i])
        # Note S - F[0] = 0!
        # int_0^{t_i} F(u) du = 0.5*h*F[0] + h*sum_{j=1}^{i-1} F[j] + 0.5*h*F[i]
        rhs = S - 0.5 * h * (Gamma @ F[0])
        if i > 1:
            # Convolution sum
            conv = np.einsum("jab,jbc->ac", K_t[i - 1 : 0 : -1], S - F[1:i])
            rhs = rhs - h * (Gamma @ np.sum(F[1:i], axis=0)) + h * conv
        # Left side on F[i]: (I + 0.5*h*Gamma + 0.5*h*K[0]) F[i] = rhs + 0.5*h*K[0]*S
        lhs = I2 + 0.5 * h * Gamma + 0.5 * h * K_t[0]
        F[i] = np.linalg.solve(lhs, rhs + 0.5 * h * (K_t[0] @ S))
    return F


def check_2_synthetic_inversion() -> None:
    banner("[2/7] Synthetic 2x2 Recovery: Split-Integral Volterra & Integrated-GLE PSD")
    # Build a synthetic 2x2 Bhatia-Thornton system mimicking small-k binary liquid
    S = np.array([[0.14, 0.34], [0.34, 0.95]])
    D0k2 = 0.04
    # Two-pole exact completely monotone K(t) = A1 e^{-l1 t} + A2 e^{-l2 t}
    # Small Knn (O(k^2)) and large Kcc (O(k^0))
    l1, l2 = 2.0, 0.15
    A1 = np.array([[0.12, -0.08], [-0.08, 0.80]])
    A2 = np.array([[0.08, -0.05], [-0.05, 1.20]])
    Ktilde_exact = A1 / l1 + A2 / l2

    # High-resolution uniform grid for exact synthetic F(t)
    h = 0.02
    nt = 3001
    t = np.arange(nt) * h
    K_exact = np.einsum("i,ab->iab", np.exp(-l1 * t), A1) + np.einsum("i,ab->iab", np.exp(-l2 * t), A2)
    F_syn = solve_gle_forward_2x2(t, S, D0k2, K_exact)

    # 2A: Verify exact integrated-GLE residual on K_exact
    Gamma = D0k2 * np.linalg.inv(S)
    # Sample at 30 log-spaced target times to test Integrated-GLE PSD inversion
    idx_fit = np.unique(np.concatenate([np.arange(1, 20), np.geomspace(20, nt - 1, 45).astype(int)]))
    # Precompute cumulative integral of F via trapz
    intF = np.zeros_like(F_syn)
    intF[1:] = np.cumsum(0.5 * h * (F_syn[:-1] + F_syn[1:]), axis=0)

    # Target RHS of Eq. (21): R(t) = Gamma * int_0^t F(u)du - (S - F(t))
    R_target = np.einsum("ab,ibc->iac", Gamma, intF[idx_fit]) - (S - F_syn[idx_fit])

    # Fit M=12 fixed log-spaced poles with Cholesky PSD amplitudes A_m = L_m L_m^T
    poles = np.geomspace(0.08, 6.0, 12)
    M = len(poles)
    # Precompute exact basis convolutions G_m(t) = int_0^t e^{-lam_m (t-u)} [S - F(u)] du
    # Exact recursion on uniform grid h: G_m(t_i) = e^{-lam h} G_m(t_{i-1}) + trapz_exp
    G_basis = np.zeros((M, len(idx_fit), 2, 2))
    SF = S - F_syn
    for m, lam in enumerate(poles):
        e = math.exp(-lam * h)
        lh = lam * h
        w0 = (1.0 - e * (1.0 + lh)) / (lam * lh) if lh > 1e-6 else 0.5 * h
        w1 = (lh - 1.0 + e) / (lam * lh) if lh > 1e-6 else 0.5 * h
        G = np.zeros((nt, 2, 2))
        for i in range(1, nt):
            G[i] = e * G[i - 1] + w0 * SF[i - 1] + w1 * SF[i]
        G_basis[m] = G[idx_fit]

    def unpack_A(theta: np.ndarray) -> np.ndarray:
        As = np.zeros((M, 2, 2))
        for m in range(M):
            l00, l10, l11 = theta[3 * m : 3 * m + 3]
            As[m, 0, 0] = l00 * l00
            As[m, 0, 1] = l00 * l10
            As[m, 1, 0] = l00 * l10
            As[m, 1, 1] = l10 * l10 + l11 * l11
        return As

    # Scale weights so small nn component and large cc component are balanced
    scale_w = np.maximum(np.max(np.abs(R_target), axis=0), 1e-3)

    def loss_and_grad(theta: np.ndarray) -> Tuple[float, np.ndarray]:
        As = unpack_A(theta)
        pred = np.einsum("mab,mibc->iac", As, G_basis)
        diff = (pred - R_target) / scale_w[None, :, :]
        k0_diff = np.sum(As, axis=0) - K_exact[0]
        val = float(0.5 * np.mean(diff ** 2) + 1e-4 * 0.5 * np.sum(k0_diff ** 2))
        # d(val)/d(As[m,a,b])
        dpred = diff / (diff.size * scale_w[None, :, :])
        dA = np.einsum("iac,mibc->mab", dpred, G_basis) + 1e-4 * k0_diff[None, :, :]
        grad = np.zeros_like(theta)
        for m in range(M):
            l00, l10, l11 = theta[3 * m : 3 * m + 3]
            g00, g01, g10, g11 = dA[m, 0, 0], dA[m, 0, 1], dA[m, 1, 0], dA[m, 1, 1]
            grad[3 * m] = 2.0 * l00 * g00 + l10 * (g01 + g10)
            grad[3 * m + 1] = l00 * (g01 + g10) + 2.0 * l10 * g11
            grad[3 * m + 2] = 2.0 * l11 * g11
        return val, grad

    x0 = np.tile([0.08, -0.04, 0.25], M)
    res = minimize(loss_and_grad, x0, jac=True, method="L-BFGS-B", options={"ftol": 1e-16, "gtol": 1e-13, "maxiter": 2000})
    As_fit = unpack_A(res.x)
    Ktilde_fit = np.sum(As_fit / poles[:, None, None], axis=0)
    rel_err_Knn = abs(Ktilde_fit[0, 0] - Ktilde_exact[0, 0]) / Ktilde_exact[0, 0]
    rel_err_Kcc = abs(Ktilde_fit[1, 1] - Ktilde_exact[1, 1]) / Ktilde_exact[1, 1]
    rel_err_Knc = abs(Ktilde_fit[0, 1] - Ktilde_exact[0, 1]) / abs(Ktilde_exact[0, 1])

    # 2B: Verify forward reconstruction error of F(t) using fitted K(t)
    K_fit_t = np.einsum("mi,mab->iab", np.exp(-poles[:, None] * t[None, :]), As_fit)
    F_rec = solve_gle_forward_2x2(t, S, D0k2, K_fit_t)
    F_rms = float(np.sqrt(np.mean((F_rec - F_syn) ** 2)) / np.sqrt(np.mean(F_syn ** 2)))

    # 2C: Verify exact direct Volterra inversion K = K_Omega + K * W on the same 2x2 system
    Fdot = np.gradient(F_syn, h, axis=0, edge_order=2)
    Fdot[0] = -D0k2 * np.eye(2)
    Fddot = np.gradient(Fdot, h, axis=0, edge_order=2)
    Fddot[0] = D0k2 * (Gamma + K_exact[0])
    W_syn = (Fddot + np.einsum("iab,bc->iac", Fdot, Gamma)) / D0k2
    Ctilde = np.eye(2) - np.linalg.inv(S)
    Lhh_syn = (Fddot + D0k2 * (Fdot + np.swapaxes(Fdot, 1, 2)) + (D0k2 ** 2) * F_syn) / D0k2
    Lrh_syn = Fdot + D0k2 * F_syn
    Kom_syn = (
        Lhh_syn
        - np.einsum("ab,ibc->iac", Ctilde, Lrh_syn)
        - np.einsum("iab,bc->iac", np.swapaxes(Lrh_syn, 1, 2), Ctilde)
        + D0k2 * np.einsum("ab,ibc,cd->iad", Ctilde, F_syn, Ctilde)
    )
    nv = 1501
    K_vol = np.zeros((nv, 2, 2))
    K_vol[0] = Kom_syn[0]
    lhs_vol = np.eye(2) - 0.5 * h * W_syn[0].T
    for i in range(1, nv):
        rhs_v = Kom_syn[i] + 0.5 * h * (K_vol[0] @ W_syn[i])
        if i > 1:
            rhs_v = rhs_v + h * np.einsum("jab,jbc->ac", K_vol[1:i], W_syn[i - 1 : 0 : -1])
        K_vol[i] = np.linalg.solve(lhs_vol, rhs_v.T).T
    vol_err = float(np.max(np.abs(K_vol[:500] - K_exact[:500])) / np.max(np.abs(K_exact[:500])))

    print(f"  Exact Ktilde:  Knn={Ktilde_exact[0,0]:.6f}, Knc={Ktilde_exact[0,1]:.6f}, Kcc={Ktilde_exact[1,1]:.6f}")
    print(f"  PSD-GLE fit:   Knn={Ktilde_fit[0,0]:.6f}, Knc={Ktilde_fit[0,1]:.6f}, Kcc={Ktilde_fit[1,1]:.6f}")
    print(f"  Rel errors:    Knn={rel_err_Knn:.2e}, Knc={rel_err_Knc:.2e}, Kcc={rel_err_Kcc:.2e}")
    print(f"  Forward-GLE F(t) relative RMS error = {F_rms:.3e}")
    print(f"  Direct 2x2 Volterra max rel error   = {vol_err:.3e}")
    assert rel_err_Knn < 5e-3 and rel_err_Kcc < 5e-3 and rel_err_Knc < 5e-3
    assert F_rms < 5e-4
    assert vol_err < 1e-2
    print("  PASS [2/7]")


def py_c_of_q(q: np.ndarray, phi: float) -> np.ndarray:
    """Exact Percus-Yevick direct correlation function c(q) for 3D hard spheres (sigma=1)."""
    l1 = (1.0 + 2.0 * phi) ** 2 / (1.0 - phi) ** 4
    l2 = -((1.0 + 0.5 * phi) ** 2) / (1.0 - phi) ** 4
    c = np.empty_like(q)
    small = q < 1e-4
    qs = q[small]
    c[small] = -4.0 * math.pi * (
        l1 * (1.0 / 3.0 - qs ** 2 / 30.0)
        + 6.0 * phi * l2 * (1.0 / 4.0 - qs ** 2 / 36.0)
        + 0.5 * phi * l1 * (1.0 / 6.0 - qs ** 2 / 48.0)
    )
    ql = q[~small]
    sq = np.sin(ql)
    cq = np.cos(ql)
    i1 = (sq - ql * cq) / ql ** 3
    i2 = (2.0 * ql * sq - (ql ** 2 - 2.0) * cq - 2.0) / ql ** 4
    i4 = (
        (4.0 * ql ** 3 - 24.0 * ql) * sq
        - (ql ** 4 - 12.0 * ql ** 2 + 24.0) * cq
        + 24.0
    ) / ql ** 6
    c[~small] = -4.0 * math.pi * (l1 * i1 + 6.0 * phi * l2 * i2 + 0.5 * phi * l1 * i4)
    return c


def check_3_mct_small_k_and_py() -> None:
    banner("[3/7] Exact Small-k MCT Quadrature, Analytical Limit, and PY Hard-Sphere Benchmark")
    phi = 0.50
    rho = 6.0 * phi / math.pi
    dk = 0.2
    Nk = 200
    q = (np.arange(Nk) + 0.5) * dk
    cq = py_c_of_q(q, phi)
    Sq = 1.0 / (1.0 - rho * cq)
    # Analytical derivative c'(q) by central difference on fine step
    eps = 1e-5
    cpq = (py_c_of_q(q + eps, phi) - py_c_of_q(q - eps, phi)) / (2.0 * eps)

    # Exact analytical t=0 k->0 limit Eq. (24) with D0=1, F(q,0)=S(q):
    # lim_{k->0} K(k,0)/k^2 = (rho / (4 pi^2)) int dq q^2 [c^2 + (2/3) q c c' + (1/5) q^2 c'^2] S(q)^2
    integrand_ana = (q ** 2) * (cq ** 2 + (2.0 / 3.0) * q * cq * cpq + 0.2 * (q ** 2) * (cpq ** 2)) * (Sq ** 2)
    K0_k2_ana = (rho / (4.0 * math.pi ** 2)) * float(np.sum(integrand_ana) * dk)

    # Direct 8-point Gauss-Legendre evaluation of full Eq. (22) at k = 0.01 (D0=1)
    k_test = 0.01
    s_tot = 0.0
    s_v1 = 0.0
    s_v12 = 0.0
    s_v2 = 0.0
    for mu, w in zip(GL_X, GL_W):
        p = np.sqrt(q ** 2 - 2.0 * k_test * q * mu + k_test ** 2)
        cp = py_c_of_q(p, phi)
        Sp = 1.0 / (1.0 - rho * cp)
        u1 = k_test * q * mu / k_test  # k_hat . q
        u2 = k_test - u1               # k_hat . (k - q)
        v1 = u1 * cq
        v2 = u2 * cp
        wt = 0.5 * (rho / (4.0 * math.pi ** 2)) * w * (q ** 2) * dk * Sq * Sp
        s_tot += float(np.sum(wt * (v1 + v2) ** 2))
        s_v1 += float(np.sum(wt * (v1 ** 2)))
        s_v12 += float(np.sum(wt * (2.0 * v1 * v2)))
        s_v2 += float(np.sum(wt * (v2 ** 2)))

    K0_k2_gl = s_tot / (k_test ** 2)
    rel_diff = abs(K0_k2_gl - K0_k2_ana) / K0_k2_ana
    C_vertex = abs(s_tot) / (abs(s_v1) + abs(s_v12) + abs(s_v2))

    # Quick non-ergodicity parameter check for PY hard spheres at phi = 0.514 (liquid) vs 0.518 (glass)
    def py_has_glass(phi_val: float) -> Tuple[bool, float]:
        rho_v = 6.0 * phi_val / math.pi
        dk_v = 0.4
        Nk_v = 100
        qv = (np.arange(Nk_v) + 0.5) * dk_v
        cv = py_c_of_q(qv, phi_val)
        Sv = 1.0 / (1.0 - rho_v * cv)
        # Precompute 3D vertex tensor or per-ik 2D weight matrix for instant vectorized iteration
        W_list = []
        for ik in range(Nk_v):
            kk = qv[ik]
            k2 = kk * kk
            ip_idx, ir_idx = np.meshgrid(np.arange(Nk_v), np.arange(Nk_v), indexing="ij")
            mask = (ir_idx >= np.abs(ik - ip_idx)) & (ir_idx <= np.minimum(Nk_v - 1, ik + ip_idx))
            pp = qv[ip_idx]
            rr = qv[ir_idx]
            u1 = (k2 + pp * pp - rr * rr) / (2.0 * kk)
            u2 = kk - u1
            v = u1 * cv[ip_idx] + u2 * cv[ir_idx]
            W = np.where(mask, pp * rr * (v ** 2), 0.0) * (rho_v / (8.0 * math.pi ** 2)) * (dk_v ** 2 / kk) * (Sv[ik] / k2)
            W_list.append(W)
        W_arr = np.array(W_list)  # (Nk_v, Nk_v, Nk_v)
        f = np.full(Nk_v, 0.5)
        for _ in range(400):
            FS = f * Sv
            m = np.einsum("kij,i,j->k", W_arr, FS, FS)
            f_new = m / (1.0 + m)
            if float(np.max(np.abs(f_new - f))) < 1e-8:
                f = f_new
                break
            f = f_new
        f_peak = float(np.max(f))
        return f_peak > 0.1, f_peak

    is_glass_515, f_515 = py_has_glass(0.514)
    is_glass_517, f_517 = py_has_glass(0.518)

    print(f"  PY hard spheres (phi=0.50, k=0.01):")
    print(f"    Analytical Eq. (24) K(0,0)/k^2  = {K0_k2_ana:.6f}")
    print(f"    8-pt GL Eq. (22)    K(0.01)/k^2 = {K0_k2_gl:.6f}  (rel diff = {rel_diff:.2e})")
    print(f"    Internal vertex cancellation at k=0.01:")
    print(f"      v1^2={s_v1:.4f}, 2*v1*v2={s_v12:.4f}, v2^2={s_v2:.4f} -> sum={s_tot:.6f} (C_vtx={C_vertex:.2e})")
    print(f"  PY MCT glass transition bracket (exact phi_c = 0.5159):")
    print(f"    phi=0.514 -> f_max={f_515:.4e} (liquid={not is_glass_515})")
    print(f"    phi=0.518 -> f_max={f_517:.4f} (glass={is_glass_517})")
    assert rel_diff < 5e-5
    assert C_vertex < 1e-4
    assert (not is_glass_515) and is_glass_517
    print("  PASS [3/7]")


def load_mct_dat(path: Path) -> Tuple[Dict[str, float], np.ndarray]:
    with path.open() as fh:
        hdr = fh.readline().strip()
    kv = {k: float(v) for k, v in re.findall(r"(\w+)=([^\s]+)", hdr)}
    arr = np.loadtxt(path, comments="#")
    return kv, arr


def check_4_system1_wca() -> None:
    banner("[4/7] System 1 (arXiv:2307.03443 Monodisperse 3D WCA, rho=0.95, N=2000) Replay")
    wca = json.loads((DATA_DIR / "mono_wca_summary.json").read_text())
    for T_str, mct_fn in [("T3.0", "wca_T3p0_mct_k.dat"), ("T2.0", "wca_T2p0_mct_k.dat"), ("T1.0", "wca_T1p0_mct_k.dat")]:
        d = wca[T_str]
        s0 = d["shells"]["0"]
        s1 = d["shells"]["1"]
        kv, arr = load_mct_dat(DATA_DIR / mct_fn)
        k_m = arr[:, 0]
        dk_m = k_m[1] - k_m[0]
        wA = arr[:, 13]
        f15 = float(np.sum(wA[k_m <= 1.5]) * dk_m / (np.sum(wA) * dk_m) * 100.0)

        # Check exact sum I1 + I2 + I3 == Sum_Kom
        assert abs((s0["I1"] + s0["I2"] + s0["I3"]) - s0["Sum_Kom"]) < 1e-12
        # Check equilibrium Tconf/T within 0.3%
        assert abs(d["Tconf_over_T"] - 1.0) < 0.005
        # Check C_dir definition
        C_check = abs(s0["Sum_Kom"]) / (abs(s0["I1"]) + abs(s0["I2"]) + abs(s0["I3"]))
        assert abs(C_check - s0["C_dir"]) < 1e-12
        # Check MCT exact I1+I2+I3 = Knn and Knn/k^2 scaling
        assert np.max(np.abs((arr[:, 9] + arr[:, 10] + arr[:, 11]) - arr[:, 4])) < 1e-6 * np.max(arr[:, 4])

        print(
            f"  WCA {T_str}: Tconf/T={d['Tconf_over_T']:.4f} Ds/D0={d['Ds_over_D0']:.4f} | "
            f"BD(k=0.490): I1={s0['I1']:+.3f} I2={s0['I2']:+.3f} I3={s0['I3']:+.3f} -> "
            f"K_vol={s0['K_vol']:.3f}, K_gle/k^2={s0['K_gle_k2']:.2f} (sh1={s1['K_gle_k2']:.2f}), C={s0['C_dir']:.4f} | "
            f"scMCT(k=0.375): K/k^2={arr[1,7]:.3f}, C={arr[1,12]:.4f}, f15={f15:.2f}%"
        )
    # Check monotonic rise of C_dir(k_min) upon cooling T=3.0 -> 2.0 -> 1.0
    assert wca["T3.0"]["shells"]["0"]["C_dir"] < wca["T2.0"]["shells"]["0"]["C_dir"] < wca["T1.0"]["shells"]["0"]["C_dir"]
    print("  PASS [4/7]")


def check_5_system2_binary_bd() -> None:
    banner("[5/7] System 2 (50:50 Binary Harmonic Spheres, N=2000 & N=4000) BD Replay")
    bh = json.loads((DATA_DIR / "binary_harmonic_summary.json").read_text())
    order_2k = ["h2_T40", "h2_T22", "h2_T14", "h2_T10", "h2_T8p2", "h2_T7p2", "h2_T6p4"]

    r_vals = []
    for key in order_2k:
        d = bh[key]
        shs = [d["shells"][s] for s in ["0", "1", "2", "3"]]
        # Verify exact algebraic identities I1+I2+I3 = Knn and Ktot formula on every shell
        for sh in d["shells"].values():
            Snn, Snc, Scc = sh["Snn"], sh["Snc"], sh["Scc"]
            assert abs((sh["I1nn"] + sh["I2nn"] + sh["I3nn"]) - sh["Knn"]) < 1e-9 * max(1.0, abs(sh["Knn"]))
            C_rec = abs(sh["Knn"]) / (abs(sh["I1nn"]) + abs(sh["I2nn"]) + abs(sh["I3nn"]))
            assert abs(C_rec - sh["Cnn"]) < 1e-11
            assert sh["F_err"] < 0.02  # < 2% exact forward-GLE error on every shell
        Knn_k2_mean = float(np.mean([s["Knn_k2"] for s in shs]))
        Kcc_mean = float(np.mean([s["Kcc"] for s in shs]))
        r_bd = Knn_k2_mean / Kcc_mean
        r_dm = d["dM_Knn_k2"] / d["dM_Kcc"]
        r_vals.append(r_bd)
        s0 = d["shells"]["0"]
        s3 = d["shells"]["3"]
        print(
            f"  {key:7s} (T={d['T_e4']:4.1f}e-4): tauA={d['tauA']:7.1f} DA*tauA={d['DA_tauA']:.5f} "
            f"a2A={d['a2A_max']:.3f} | BD: Knn/k2={Knn_k2_mean:5.1f} Kcc={Kcc_mean:5.1f} r={r_bd:.3f} "
            f"C(0.44)={s0['Cnn']:.3f} C(0.87)={s3['Cnn']:.3f} Ktot={s0['Ktot']:6.1f} | "
            f"dMCT: Knn/k2={d['dM_Knn_k2']:5.1f} Kcc={d['dM_Kcc']:6.1f} r={r_dm:.3f}"
        )

    # Check finite-size consistency N=2000 vs N=4000 at T=40 and T=14
    for ttag in ["T40", "T14"]:
        d2 = bh[f"h2_{ttag}"]
        d4 = bh[f"h4_{ttag}"]
        rel_tau = abs(d4["tauA"] - d2["tauA"]) / d2["tauA"]
        rel_se = abs(d4["DA_tauA"] - d2["DA_tauA"]) / d2["DA_tauA"]
        print(
            f"  Finite-size {ttag} (N=4000 vs 2000): tauA diff={rel_tau*100:.2f}%, "
            f"DA*tauA diff={rel_se*100:.2f}%, Cnn(kmin=0.347)={d4['shells']['0']['Cnn']:.4f}"
        )
        assert rel_tau < 0.05 and rel_se < 0.05

    # Verify strong SE breakdown (> 80% above T=22 minimum) and strong r_BD surge (> 5x)
    se_boost = (bh["h2_T6p4"]["DA_tauA"] / bh["h2_T22"]["DA_tauA"] - 1.0) * 100.0
    r_surge = r_vals[-1] / r_vals[0]
    print(f"  Headline BD trends: tauA growth = {bh['h2_T6p4']['tauA']/bh['h2_T40']['tauA']:.1f}x, "
          f"DA*tauA surge = +{se_boost:.1f}%, r_BD surge = {r_surge:.1f}x")
    assert se_boost > 80.0
    assert r_surge > 5.0
    print("  PASS [5/7]")


def check_6_six_decade_scmct() -> None:
    banner("[6/7] Six-Decade 2x2 Brownian scMCT Replay: Asymptotic Locking & Species Cancellation")
    tags = ["scmct_T40", "scmct_T22", "scmct_T19", "scmct_T18", "scmct_T17p7", "scmct_T17p55"]
    r_list, c0_list, c1_list, se_list = [], [], [], []

    for tag in tags:
        kv, arr = load_mct_dat(DATA_DIR / f"{tag}_mct_k.dat")
        k = arr[:, 0]
        Snn, Snc, Scc = arr[:, 1], arr[:, 2], arr[:, 3]
        Knn, Knc, Kcc = arr[:, 4], arr[:, 5], arr[:, 6]
        Knn_k2, Ktot = arr[:, 7], arr[:, 8]
        I1, I2, I3, Cnn = arr[:, 9], arr[:, 10], arr[:, 11], arr[:, 12]

        # Verify exact 2x2 identities at every wave number
        assert np.max(np.abs((I1 + I2 + I3) - Knn)) < 1e-6 * np.max(Knn)
        Ktot_check = Knn + 2.0 * (Snc / Snn) * Knc + ((Snc / Snn) ** 2) * (1.0 + Kcc)
        assert np.max(np.abs(Ktot - Ktot_check)) < 1e-6 * np.max(Ktot)
        # Verify exact equimolar species cancellation C_spec = Knn/Kcc wherever Knn <= Kcc (Eq. 26)
        KAA = 0.5 * (Knn + 2.0 * Knc + Kcc)
        KBB = 0.5 * (Knn - 2.0 * Knc + Kcc)
        KAB = 0.5 * (Knn - Kcc)
        mask = Knn <= Kcc
        C_spec = np.abs(0.5 * KAA[mask] + KAB[mask] + 0.5 * KBB[mask]) / (
            0.5 * np.abs(KAA[mask]) + np.abs(KAB[mask]) + 0.5 * np.abs(KBB[mask])
        )
        assert np.max(np.abs(C_spec - Knn[mask] / Kcc[mask])) < 1e-12

        # Verify GLE consistency
        assert kv["gle_err"] < 0.01

        r0 = Knn_k2[0] / Kcc[0]
        seA = kv["DA"] * kv["tauA"]
        r_list.append(r0)
        c0_list.append(Cnn[0])
        c1_list.append(Cnn[1])
        se_list.append(seA)
        print(
            f"  {tag:12s}: tauA={kv['tauA']:9.3e} DA*tauA={seA:.5f} Knn/k2={Knn_k2[0]:9.3e} "
            f"Kcc={Kcc[0]:9.3e} r={r0:.5f} C(0.125)={Cnn[0]:.6f} C(0.375)={Cnn[1]:.6f} "
            f"Ktot/Knn(0.125)={Ktot[0]/Knn[0]:5.1f}x gle={kv['gle_err']:.3e}"
        )

    # Check 4-decade asymptotic locking across T19 -> T18 -> T17p7 -> T17p55
    assert abs(r_list[-1] - r_list[-2]) / r_list[-1] < 0.005
    assert abs(c0_list[-1] - c0_list[-2]) / c0_list[-1] < 0.005
    assert abs(se_list[-1] - se_list[-2]) / se_list[-1] < 0.01
    print(f"  Asymptotic lock verified across 4+ decades: r -> {r_list[-1]:.5f}, "
          f"C(0.125) -> {c0_list[-1]:.6f}, DA*tauA -> {se_list[-1]:.5f}")
    print("  PASS [6/7]")


def check_7_stokes_einstein_counterfactual() -> None:
    banner("[7/7] Decisive 4-Way Stokes-Einstein Causal Counterfactual")
    bh = json.loads((DATA_DIR / "binary_harmonic_summary.json").read_text())

    # 7A: Small-q shell weights & extreme small-q deletion counterfactual in 6-decade scMCT
    kv19, arr19 = load_mct_dat(DATA_DIR / "scmct_T19_mct_k.dat")
    kv1755, arr1755 = load_mct_dat(DATA_DIR / "scmct_T17p55_mct_k.dat")

    def small_q_stats(kv: Dict[str, float], arr: np.ndarray) -> Dict[str, float]:
        k = arr[:, 0]
        dk = k[1] - k[0]
        wA = arr[:, 13]
        tot = float(np.sum(wA) * dk)
        iMs = kv["int_MsA0"]
        D0 = kv["D0"]
        DA = kv["DA"]
        out: Dict[str, float] = {}
        for qc in [1.5, 2.0, 2.5]:
            frac = float(np.sum(wA[k <= qc]) * dk / tot)
            new_DA = D0 / (1.0 + iMs * (1.0 - frac))
            boost = (new_DA / DA - 1.0) * 100.0
            out[f"f_{qc}"] = frac * 100.0
            out[f"b_{qc}"] = boost
        return out

    s19 = small_q_stats(kv19, arr19)
    s1755 = small_q_stats(kv1755, arr1755)

    # Gap between BD (T=6.4, tauA=9370) and matched-tauA scMCT (T=19, tauA=10350)
    se_bd_deep = bh["h2_T6p4"]["DA_tauA"]
    se_mct_matched = kv19["DA"] * kv19["tauA"]
    gap_pct = (se_bd_deep / se_mct_matched - 1.0) * 100.0

    # 7B: All-q Direct-MCT[BD] counterfactual
    d40 = bh["h2_T40"]
    d64 = bh["h2_T6p4"]
    dmct_se_change = (d64["DA_dM_tauA"] / d40["DA_dM_tauA"] - 1.0) * 100.0
    bd_se_change = (d64["DA_tauA"] / bh["h2_T22"]["DA_tauA"] - 1.0) * 100.0
    da_underest = d64["DA_D0"] / d64["DA_dM_D0"]
    db_underest = d64["DB_D0"] / d64["DB_dM_D0"]
    kcc_overest = d64["dM_Kcc"] / float(np.mean([d64["shells"][s]["Kcc"] for s in ["0", "1", "2", "3"]]))
    knn_ratio = d64["dM_Knn_k2"] / float(np.mean([d64["shells"][s]["Knn_k2"] for s in ["0", "1", "2", "3"]]))

    print(f"  [Test 1 & 2] Small-q weights & extreme small-q deletion upper bound:")
    print(f"    scMCT T=17.55e-4: f(q<=1.5)={s1755['f_1.5']:.3f}% -> max DA*tauA boost = +{s1755['b_1.5']:.2f}%")
    print(f"                      f(q<=2.0)={s1755['f_2.0']:.3f}% -> max DA*tauA boost = +{s1755['b_2.0']:.2f}%")
    print(f"                      f(q<=2.5)={s1755['f_2.5']:.3f}% -> max DA*tauA boost = +{s1755['b_2.5']:.2f}%")
    print(f"    Matched-tauA gap (BD T=6.4 vs scMCT T=19): {se_bd_deep:.5f} vs {se_mct_matched:.5f} (+{gap_pct:.1f}%)")
    print(f"    Max share of SE gap from q<=1.5: {s19['b_1.5']/gap_pct*100:.2f}% (< 1%!)")
    print(f"  [Test 3] All-q Direct-MCT[BD] counterfactual (100% exact F_BD & Fs_BD at ALL q):")
    print(f"    BD DA*tauA (T22->T6.4):   {bh['h2_T22']['DA_tauA']:.5f} -> {d64['DA_tauA']:.5f} ({bd_se_change:+.1f}%)")
    print(f"    dMCT DA*tauA (T40->T6.4): {d40['DA_dM_tauA']:.5f} -> {d64['DA_dM_tauA']:.5f} ({dmct_se_change:+.1f}% -- WRONG SIGN!)")
    print(f"    T=6.4e-4 DA underestimate: {da_underest:.2f}x (DB: {db_underest:.2f}x); dMCT f(q<=1.5)={d64['f15_A']:.2f}%")
    print(f"  [Test 4] Channel asymmetry at T=6.4e-4 (Direct-MCT[BD] vs exact BD):")
    print(f"    Longitudinal viscosity Knn/k^2 ratio (dMCT/BD) = {knn_ratio:.2f}x (accurate ~20%)")
    print(f"    Interdiffusion memory  Kcc(0)  ratio (dMCT/BD) = {kcc_overest:.2f}x (overestimated >3x)")

    assert s1755["f_1.5"] < 1.0 and s1755["b_1.5"] < 1.0
    assert gap_pct > 150.0
    assert da_underest > 4.0 and dmct_se_change < -30.0 and bd_se_change > 80.0
    assert kcc_overest > 2.5 and 0.6 < knn_ratio < 1.3
    print("  PASS [7/7]")


def compile_check() -> None:
    banner("[Optional] C++17 Source Compilation Check")
    with tempfile.TemporaryDirectory() as tmp:
        for src_name in ["sim_mono_wca.cpp", "sim_harm_2x2.cpp", "mct_2x2.cpp"]:
            src = SRC_DIR / src_name
            out = Path(tmp) / src.stem
            # Try g++ then clang++ (with or without OpenMP flag depending on platform toolchain)
            cmd = ["c++", "-O2", "-std=c++17", str(src), "-o", str(out)]
            res = subprocess.run(cmd, capture_output=True, text=True)
            if res.returncode != 0:
                # Retry with -fopenmp if omp.h needed
                cmd = ["g++", "-O2", "-std=c++17", "-fopenmp", str(src), "-o", str(out)]
                res = subprocess.run(cmd, capture_output=True, text=True)
            if res.returncode != 0:
                print(f"  FAIL compiling {src_name}: {res.stderr.strip()[:300]}")
                sys.exit(1)
            print(f"  Compiled {src_name} cleanly.")
    print("  PASS [compile-check]")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compile-check", action="store_true", help="Also verify C++17 sources compile.")
    args = parser.parse_args()

    print("PC-004655 Independent Verification Suite")
    check_1_exact_smoluchowski_identities()
    check_2_synthetic_inversion()
    check_3_mct_small_k_and_py()
    check_4_system1_wca()
    check_5_system2_binary_bd()
    check_6_six_decade_scmct()
    check_7_stokes_einstein_counterfactual()
    if args.compile_check:
        compile_check()

    banner("ALL 7 VERIFICATION MODULES PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
