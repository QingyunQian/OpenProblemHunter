#!/usr/bin/env python3
"""
Verification, calibration, and candidate-checking suite for QIQCOP op_62429171778f2136:
"Exact error exponent for quantum state exclusion"

Self-tests (default `python3 -B verify.py`):
  1. Binary exactness (m = 2) and non-tightness of log-Euclidean Chernoff C^flat
     on noncommuting full-rank qubits (strict gap xi < C^flat < -ln kappa), plus
     finite-n Helstrom trace-norm vs primal-dual SDP consistency and commuting check.
  2. Commuting / classical exactness (m = 3, d = 3): Mishra-Nussbaum-Wilde (2024)
     Example 8 (err_n = 3^{-(n+1)}, xi_cl = ln 3 > ln 2) and a full-rank commuting
     qutrit ensemble showing convergence to xi_cl = C^flat strictly between
     max pairwise Chernoff and -ln kappa.
  3. Pure-state boundary contrast (arXiv:2407.13728v4 Proposition 47): symmetric pure
     qubit triple with pairwise overlap 3/4 has P_err^(n) > 0 for n <= 4 and exact
     zero-error orthogonal projective POVM at n = 5 (E_excl = inf), contrasted with
     the full-rank ceiling E_excl <= -ln(d * lambda_min) < inf.
  4. Noncommuting full-rank multi-state calibration (m = 3 noisy trine qubits,
     m = 3 asymmetric complex qutrits, and m = 4 tetrahedral qubits): full-tensor vs
     Schur-Weyl spin-J block SDP consistency, single-copy measurement lower bound
     beating pairwise Chernoff on noisy trine, and primal/dual minimax agreement
     for C^flat and kappa.
  5. Positive and negative controls for candidate checking (--check-json).

Candidate-checking mode:
  python3 -B verify.py --check-json candidate.json

Supported JSON schemas:
  - finite_exclusion:
      {"mode": "finite_exclusion", "n": int, "rhos": [...],
       "povm": [...] (optional), "dual_Y": ... (optional)}
  - measurement_lower_bound:
      {"mode": "measurement_lower_bound", "ell": int, "rhos": [...], "povm": [...]}
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from scipy.optimize import minimize

TOL = 1e-9
TIGHT_TOL = 1e-11


def _herm(A: np.ndarray) -> np.ndarray:
    return 0.5 * (A + A.conj().T)


def tensor_power(A: np.ndarray, n: int) -> np.ndarray:
    out = np.asarray(A, dtype=np.complex128)
    for _ in range(1, n):
        out = np.kron(out, A)
    return out


def trace_norm(A: np.ndarray) -> float:
    s = np.linalg.svd(A, compute_uv=False)
    return float(np.sum(s))


def validate_full_rank_ensemble(rhos: List[np.ndarray]) -> Tuple[bool, str, float]:
    """Check m >= 3, same dimension d >= 2, Hermitian, unit trace, strictly full-rank, distinct."""
    m = len(rhos)
    if m < 3:
        return False, f"Need m >= 3 states, got m={m}", 0.0
    d = rhos[0].shape[0]
    if d < 2 or rhos[0].shape != (d, d):
        return False, f"Invalid state shape {rhos[0].shape}", 0.0
    lam_min = float("inf")
    for idx, r in enumerate(rhos):
        if r.shape != (d, d):
            return False, f"State {idx} shape {r.shape} != ({d}, {d})", 0.0
        herm_err = float(np.linalg.norm(r - r.conj().T, ord=np.inf))
        if herm_err > 1e-9:
            return False, f"State {idx} not Hermitian (err={herm_err:.2e})", 0.0
        tr_err = abs(float(np.real(np.trace(r))) - 1.0)
        if tr_err > 1e-9:
            return False, f"State {idx} trace != 1 (err={tr_err:.2e})", 0.0
        ev = np.linalg.eigvalsh(_herm(r))
        if ev[0] <= 1e-10:
            return False, f"State {idx} not full-rank (min_eig={ev[0]:.3e})", 0.0
        lam_min = min(lam_min, float(ev[0]))
    for i in range(m):
        for j in range(i + 1, m):
            dist = float(np.linalg.norm(rhos[i] - rhos[j], ord="fro"))
            if dist <= 1e-9:
                return False, f"States {i} and {j} are not distinct (||rho_i-rho_j||_F={dist:.2e})", 0.0
    return True, "ok", lam_min


def sdp_exclusion_primal_dual(As: List[np.ndarray], tol: float = 1e-11) -> Tuple[float, float, List[np.ndarray], np.ndarray]:
    """
    Solve min sum_j Tr(M_j A_j) s.t. M_j >= 0, sum_j M_j = I_D
    Dual: max Tr(Y) s.t. Y <= A_j for all j.
    Returns strictly feasible (primal_ub, dual_lb, Ms, Y).
    """
    m = len(As)
    D = As[0].shape[0]
    scale_A = max(1e-30, sum(float(np.real(np.trace(A))) for A in As) / m)
    As_s = [A / scale_A for A in As]
    is_real = all(np.max(np.abs(A.imag)) < 1e-13 for A in As_s)
    As_w = [np.real(0.5 * (A + A.T)) for A in As_s] if is_real else [_herm(A) for A in As_s]

    basis: List[np.ndarray] = []
    for i in range(D):
        E = np.zeros((D, D), dtype=float if is_real else np.complex128)
        E[i, i] = 1.0
        basis.append(E)
        for j in range(i + 1, D):
            Er = np.zeros((D, D), dtype=float if is_real else np.complex128)
            Er[i, j] = Er[j, i] = 1.0 / math.sqrt(2.0)
            basis.append(Er)
            if not is_real:
                Ei = np.zeros((D, D), dtype=np.complex128)
                Ei[i, j] = 1j / math.sqrt(2.0)
                Ei[j, i] = -1j / math.sqrt(2.0)
                basis.append(Ei)
    K = len(basis)
    B_arr = np.array(basis)
    B_T_flat = B_arr.conj().reshape(K, D * D)

    min_ev = min(float(np.min(np.linalg.eigvalsh(A))) for A in As_w)
    Y = (min_ev - 0.5) * np.eye(D, dtype=float if is_real else np.complex128)
    mu = 0.5

    def eval_barrier(Y_mat: np.ndarray, mu_val: float) -> Tuple[float, Any, Any]:
        val = -float(np.real(np.trace(Y_mat)))
        grad = -np.eye(D, dtype=Y_mat.dtype)
        Sinvs = []
        for A in As_w:
            S = _herm(A - Y_mat)
            ev, U = np.linalg.eigh(S)
            if ev[0] <= 0.0:
                return float("inf"), None, None
            val -= mu_val * float(np.sum(np.log(ev)))
            Sinv = _herm((U / ev) @ U.conj().T)
            Sinvs.append(Sinv)
            grad = grad + mu_val * Sinv
        return val, grad, Sinvs

    for _ in range(25):
        for _ in range(15):
            val, grad, Sinvs = eval_barrier(Y, mu)
            g_vec = np.real(B_T_flat @ grad.reshape(D * D))
            H = np.zeros((K, K), dtype=float)
            for Sinv in Sinvs:
                SB = (Sinv @ B_arr.transpose(1, 0, 2).reshape(D, K * D)).reshape(D, K, D).transpose(1, 0, 2)
                H += mu * np.real(SB.reshape(K, D * D) @ SB.transpose(0, 2, 1).reshape(K, D * D).T)
            H = 0.5 * (H + H.T) + 1e-15 * np.eye(K)
            step_vec = -np.linalg.solve(H, g_vec)
            dec2 = -float(np.dot(g_vec, step_vec))
            if dec2 / mu < 1e-6:
                break
            dY = _herm(np.tensordot(step_vec, B_arr, axes=(0, 0)))
            t = 1.0
            while t > 1e-10:
                v_try, _, _ = eval_barrier(Y + t * dY, mu)
                if v_try < val - 1e-4 * t * dec2:
                    break
                t *= 0.5
            Y = Y + t * dY
        if m * D * mu < tol:
            break
        mu *= 0.12

    _, _, Sinvs = eval_barrier(Y, mu)
    Ms = [mu * Sinv for Sinv in Sinvs]
    Ssum = _herm(sum(Ms))
    ev_s, U_s = np.linalg.eigh(Ssum)
    Sinv_half = (U_s / np.sqrt(ev_s)) @ U_s.conj().T
    Ms = [_herm(Sinv_half @ M @ Sinv_half) for M in Ms]
    worst_shift = 0.0
    for A in As_w:
        min_e = float(np.min(np.linalg.eigvalsh(_herm(A - Y))))
        if min_e < 0.0:
            worst_shift = min(worst_shift, min_e)
    Y_feas = Y + (worst_shift - 1e-15) * np.eye(D, dtype=Y.dtype)
    primal = scale_A * sum(float(np.real(np.trace(M @ A))) for M, A in zip(Ms, As_w))
    dual = scale_A * float(np.real(np.trace(Y_feas)))
    return primal, dual, [M.astype(np.complex128) for M in Ms], (scale_A * Y_feas).astype(np.complex128)


def sdp_kappa(rhos: List[np.ndarray], tol: float = 1e-9) -> Tuple[float, float]:
    """
    Compute certified interval (kappa_lb, kappa_ub) for MNW24 SDP quantity:
      kappa(rho_1,...,rho_m) = sup { Tr(Y) : -rho_j <= Y <= rho_j for all j }.
    """
    m = len(rhos)
    D = rhos[0].shape[0]
    is_real = all(np.max(np.abs(r.imag)) < 1e-13 for r in rhos)
    rhos_w = [np.real(0.5 * (r + r.T)) for r in rhos] if is_real else [_herm(r) for r in rhos]
    basis: List[np.ndarray] = []
    for i in range(D):
        E = np.zeros((D, D), dtype=float if is_real else np.complex128)
        E[i, i] = 1.0
        basis.append(E)
        for j in range(i + 1, D):
            Er = np.zeros((D, D), dtype=float if is_real else np.complex128)
            Er[i, j] = Er[j, i] = 1.0 / math.sqrt(2.0)
            basis.append(Er)
            if not is_real:
                Ei = np.zeros((D, D), dtype=np.complex128)
                Ei[i, j] = 1j / math.sqrt(2.0)
                Ei[j, i] = -1j / math.sqrt(2.0)
                basis.append(Ei)
    K = len(basis)
    B_arr = np.array(basis)
    B_T_flat = B_arr.conj().reshape(K, D * D)
    Y = np.zeros((D, D), dtype=float if is_real else np.complex128)
    mu = 0.25

    def eval_barrier(Y_mat: np.ndarray, mu_val: float) -> Tuple[float, Any, Any, Any]:
        val = -float(np.real(np.trace(Y_mat)))
        grad = -np.eye(D, dtype=Y_mat.dtype)
        Sps, Sms = [], []
        for r in rhos_w:
            Sp = _herm(r - Y_mat)
            Sm = _herm(r + Y_mat)
            evp, Up = np.linalg.eigh(Sp)
            evm, Um = np.linalg.eigh(Sm)
            if evp[0] <= 0.0 or evm[0] <= 0.0:
                return float("inf"), None, None, None
            val -= mu_val * float(np.sum(np.log(evp)) + np.sum(np.log(evm)))
            Sp_inv = _herm((Up / evp) @ Up.conj().T)
            Sm_inv = _herm((Um / evm) @ Um.conj().T)
            Sps.append(Sp_inv)
            Sms.append(Sm_inv)
            grad = grad + mu_val * (Sp_inv - Sm_inv)
        return val, grad, Sps, Sms

    for outer in range(20):
        for _ in range(12):
            val, grad, Sps, Sms = eval_barrier(Y, mu)
            g_vec = np.real(B_T_flat @ grad.reshape(D * D))
            if np.linalg.norm(g_vec) < 1e-7 and outer > 0:
                break
            H = np.zeros((K, K), dtype=float)
            for Sinv in Sps + Sms:
                SB = (Sinv @ B_arr.transpose(1, 0, 2).reshape(D, K * D)).reshape(D, K, D).transpose(1, 0, 2)
                H += mu * np.real(SB.reshape(K, D * D) @ SB.transpose(0, 2, 1).reshape(K, D * D).T)
            H = 0.5 * (H + H.T) + 1e-16 * np.eye(K)
            step_vec = -np.linalg.solve(H, g_vec)
            dec2 = -float(np.dot(g_vec, step_vec))
            if dec2 / mu < 1e-7:
                break
            dY = _herm(np.tensordot(step_vec, B_arr, axes=(0, 0)))
            t = 1.0
            while t > 1e-10:
                v_try, _, _, _ = eval_barrier(Y + t * dY, mu)
                if v_try < val - 1e-4 * t * dec2:
                    break
                t *= 0.5
            Y = Y + t * dY
        if 2 * m * D * mu < tol:
            break
        mu *= 0.15

    _, _, Sps, Sms = eval_barrier(Y, mu)
    Z2 = [mu * Sp for Sp in Sps]
    Z1 = [mu * Sm for Sm in Sms]
    res = _herm(sum(Z2) - sum(Z1) - np.eye(D, dtype=Y.dtype))
    ev_r, Ur = np.linalg.eigh(res)
    Z2[0] = Z2[0] + Ur @ np.diag(np.maximum(-ev_r, 0.0)) @ Ur.conj().T
    Z1[0] = Z1[0] + Ur @ np.diag(np.maximum(ev_r, 0.0)) @ Ur.conj().T
    kappa_ub = sum(float(np.real(np.trace((z1 + z2) @ r))) for z1, z2, r in zip(Z1, Z2, rhos_w))

    scale_y = 1.0
    for r in rhos_w:
        ev_r, Ur = np.linalg.eigh(r)
        r_inv_half = (Ur / np.sqrt(ev_r)) @ Ur.conj().T
        nrm = float(np.linalg.norm(r_inv_half @ Y @ r_inv_half, ord=2))
        if nrm > 1.0:
            scale_y = min(scale_y, (1.0 - 1e-14) / nrm)
    kappa_lb = scale_y * float(np.real(np.trace(Y)))
    return kappa_lb, kappa_ub


def pairwise_chernoff(rho: np.ndarray, sigma: np.ndarray) -> float:
    """Compute binary quantum Chernoff divergence xi(rho, sigma) = -ln min_{s in [0,1]} Tr(rho^s sigma^{1-s})."""
    ev1, U1 = np.linalg.eigh(_herm(rho))
    ev2, U2 = np.linalg.eigh(_herm(sigma))
    ev1 = np.maximum(ev1, 1e-300)
    ev2 = np.maximum(ev2, 1e-300)

    def Q(s: float) -> float:
        r_s = (U1 * (ev1 ** s)) @ U1.conj().T
        s_s = (U2 * (ev2 ** (1.0 - s))) @ U2.conj().T
        return float(np.real(np.trace(r_s @ s_s)))

    best = min(Q(0.0), Q(0.5), Q(1.0))
    res = minimize(lambda x: Q(float(x[0])), [0.5], bounds=[(0.0, 1.0)], method="L-BFGS-B", options={"ftol": 1e-14})
    best = min(best, float(res.fun))
    return -math.log(best)


def max_pairwise_chernoff(rhos: List[np.ndarray]) -> float:
    m = len(rhos)
    return max(pairwise_chernoff(rhos[i], rhos[j]) for i in range(m) for j in range(i + 1, m))


def log_euclidean_chernoff(rhos: List[np.ndarray]) -> Tuple[float, float]:
    """
    Compute both minimax sides of multivariate log-Euclidean Chernoff divergence C^flat:
      C_primal_lb = sup_s -ln Tr exp(sum s_j ln rho_j)
      C_dual_ub   = inf_tau max_j D(tau || rho_j)   (evaluated at Gibbs-like tau*(s*))
    """
    m = len(rhos)
    logs = []
    for r in rhos:
        ev, U = np.linalg.eigh(_herm(r))
        logs.append((U * np.log(np.maximum(ev, 1e-300))) @ U.conj().T)

    def val_grad(s: np.ndarray) -> Tuple[float, np.ndarray]:
        H = _herm(sum(float(s[i]) * logs[i] for i in range(m)))
        ev, U = np.linalg.eigh(H)
        mx = float(np.max(ev))
        w = np.exp(ev - mx)
        Z = float(np.sum(w))
        tau = _herm((U * (w / Z)) @ U.conj().T)
        val = mx + math.log(Z)
        grad = np.array([float(np.real(np.trace(tau @ L))) for L in logs], dtype=float)
        return val, grad

    cons = {"type": "eq", "fun": lambda s: float(np.sum(s) - 1.0), "jac": lambda s: np.ones(m, dtype=float)}
    bounds = [(0.0, 1.0)] * m
    inits = [np.ones(m) / m] + [0.9 * np.eye(m)[i] + 0.1 / m for i in range(m)]
    best_val, _ = val_grad(inits[0])
    s_star = inits[0].copy()
    for init in inits:
        res = minimize(
            lambda s: val_grad(s)[0],
            init,
            jac=lambda s: val_grad(s)[1],
            method="SLSQP",
            bounds=bounds,
            constraints=cons,
            options={"ftol": 1e-14, "maxiter": 200},
        )
        s_cand = np.maximum(res.x, 0.0)
        s_cand = s_cand / np.sum(s_cand)
        v_cand, _ = val_grad(s_cand)
        if v_cand < best_val:
            best_val = v_cand
            s_star = s_cand

    # Polish active coordinates (s_j > 1e-9) with unconstrained BFGS in softmax coordinates
    active = [i for i in range(m) if s_star[i] > 1e-9]
    if len(active) >= 2:
        logs_act = [logs[i] for i in active]
        k_act = len(active)
        u0 = np.log(s_star[active[:-1]] / s_star[active[-1]])

        def u_val_grad(u_sub: np.ndarray) -> Tuple[float, np.ndarray]:
            u = np.append(u_sub, 0.0)
            w = np.exp(u - np.max(u))
            sa = w / np.sum(w)
            H = _herm(sum(float(sa[i]) * logs_act[i] for i in range(k_act)))
            ev, U = np.linalg.eigh(H)
            mx = float(np.max(ev))
            ew = np.exp(ev - mx)
            Z = float(np.sum(ew))
            tau = _herm((U * (ew / Z)) @ U.conj().T)
            val = mx + math.log(Z)
            g_s = np.array([float(np.real(np.trace(tau @ L))) for L in logs_act], dtype=float)
            dot = float(np.dot(sa, g_s))
            g_u = (sa * (g_s - dot))[:-1]
            return val, g_u

        res_b = minimize(
            lambda x: u_val_grad(x)[0],
            u0,
            jac=lambda x: u_val_grad(x)[1],
            method="BFGS",
            options={"gtol": 1e-13, "maxiter": 200},
        )
        u_cur = res_b.x.copy()
        # 4 damped Newton steps on g_u(u) = 0 to eliminate O(1e-8) primal-vs-dual slope mismatch
        dim_u = k_act - 1
        h_fd = 1e-6
        for _ in range(5):
            v_cur, g_cur = u_val_grad(u_cur)
            if float(np.linalg.norm(g_cur)) < 1e-13:
                break
            J_u = np.zeros((dim_u, dim_u), dtype=float)
            for col in range(dim_u):
                du = np.zeros(dim_u, dtype=float)
                du[col] = h_fd
                _, gp = u_val_grad(u_cur + du)
                _, gm = u_val_grad(u_cur - du)
                J_u[:, col] = (gp - gm) / (2.0 * h_fd)
            J_u = 0.5 * (J_u + J_u.T) + 1e-14 * np.eye(dim_u)
            step_u = -np.linalg.solve(J_u, g_cur)
            step_alpha = 1.0
            nrm_cur = float(np.linalg.norm(g_cur))
            while step_alpha > 1e-6:
                _, g_try = u_val_grad(u_cur + step_alpha * step_u)
                if float(np.linalg.norm(g_try)) < nrm_cur:
                    break
                step_alpha *= 0.5
            u_cur = u_cur + step_alpha * step_u

        u = np.append(u_cur, 0.0)
        w = np.exp(u - np.max(u))
        sa = w / np.sum(w)
        s_pol = np.zeros(m, dtype=float)
        for idx, i_act in enumerate(active):
            s_pol[i_act] = float(sa[idx])
        v_pol, _ = val_grad(s_pol)
        if v_pol <= best_val + 1e-15:
            best_val = min(best_val, v_pol)
            s_star = s_pol

    C_primal_lb = -best_val
    H_star = _herm(sum(float(s_star[i]) * logs[i] for i in range(m)))
    ev, U = np.linalg.eigh(H_star)
    exp_ev = np.exp(ev - np.max(ev))
    tau_star = _herm((U * (exp_ev / np.sum(exp_ev))) @ U.conj().T)
    ev_t = np.linalg.eigvalsh(tau_star)
    S_tau = -float(np.sum(ev_t * np.log(np.maximum(ev_t, 1e-300))))
    C_dual_ub = max(float(np.real(-S_tau - np.trace(tau_star @ logs[j]))) for j in range(m))
    return C_primal_lb, C_dual_ub


def classical_chernoff(probs: List[np.ndarray]) -> float:
    """Multivariate classical Chernoff divergence xi_cl(P_1,...,P_m) = sup_s -ln sum_y prod_j P_j(y)^{s_j}."""
    m = len(probs)
    P = np.array(probs, dtype=float)
    # Zero out outcomes where all distributions vanish; handle 0^0 = 1 convention for boundary support
    def hellinger(s: np.ndarray) -> float:
        # Handle s_j == 0 with 0^0 = 1
        out = np.ones(P.shape[1], dtype=float)
        for j in range(m):
            if s[j] > 1e-15:
                out *= np.power(np.maximum(P[j], 0.0), s[j])
        return float(np.sum(out))

    def obj(u: np.ndarray) -> float:
        w = np.exp(u - np.max(u))
        s = w / np.sum(w)
        return hellinger(s)

    best = hellinger(np.ones(m) / m)
    for init in [np.zeros(m)] + [np.eye(m)[i] * 5.0 for i in range(m)]:
        res = minimize(obj, init, method="BFGS", options={"gtol": 1e-12})
        best = min(best, float(res.fun))
    return -math.log(max(best, 1e-300))


def wigner_d(J: float, theta: float) -> np.ndarray:
    """Real spin-J rotation matrix exp(-i * theta * J_y) in |J, m> basis."""
    dim = int(round(2 * J)) + 1
    ms = [J - k for k in range(dim)]
    Jy = np.zeros((dim, dim), dtype=np.complex128)
    for idx in range(dim - 1):
        m_low = ms[idx + 1]
        c = math.sqrt(J * (J + 1) - m_low * (m_low + 1))
        Jy[idx, idx + 1] = c / (2j)
        Jy[idx + 1, idx] = -c / (2j)
    ev, V = np.linalg.eigh(Jy)
    U = V @ np.diag(np.exp(-1j * theta * ev)) @ V.conj().T
    return np.real(U)


def spin_J_rho_real(rho: np.ndarray, n: int, J: float) -> np.ndarray:
    """Spin-J block of rho^{otimes n} for real qubit density matrix rho."""
    ev, V = np.linalg.eigh(np.real(0.5 * (rho + rho.T)))
    v0 = V[:, 1]
    theta = 2.0 * math.atan2(v0[1], v0[0])
    DJ = wigner_d(J, theta)
    lp, lm = float(ev[1]), float(ev[0])
    dim = int(round(2 * J)) + 1
    k_int = int(round(n / 2.0 - J))
    diag_vals = np.array([(lp * lm) ** k_int * (lp ** (dim - 1 - r)) * (lm ** r) for r in range(dim)])
    return DJ @ np.diag(diag_vals) @ DJ.T


def schur_mult_qubit(n: int, J: float) -> int:
    k = int(round(n / 2.0 - J))
    return 1 if k == 0 else math.comb(n, k) - math.comb(n, k - 1)


def trine_states(eps: float) -> List[np.ndarray]:
    rhos = []
    for k in range(3):
        th = k * math.pi / 3.0
        v = np.array([math.cos(th), math.sin(th)], dtype=np.complex128)
        rhos.append((1.0 - eps) * np.outer(v, v.conj()) + eps * 0.5 * np.eye(2, dtype=np.complex128))
    return rhos


def test_1_binary_exactness_and_gap() -> None:
    """Verify m=2 exact quantum Chernoff vs strict gap xi < C^flat < -ln kappa, plus commuting check."""
    U2 = np.array([[math.cos(0.35), -math.sin(0.35)], [math.sin(0.35), math.cos(0.35)]], dtype=np.complex128)
    rho1 = np.diag([0.85, 0.15]).astype(np.complex128)
    rho2 = U2 @ np.diag([0.20, 0.80]) @ U2.conj().T

    for n in (1, 2):
        r1n = tensor_power(rho1, n)
        r2n = tensor_power(rho2, n)
        helstrom = 0.5 * (1.0 - 0.5 * trace_norm(r1n - r2n))
        p_n, d_n, _, _ = sdp_exclusion_primal_dual([0.5 * r1n, 0.5 * r2n])
        assert abs(p_n - helstrom) < 1e-8 and abs(d_n - helstrom) < 1e-8

    xi = pairwise_chernoff(rho1, rho2)
    cf_lb, cf_ub = log_euclidean_chernoff([rho1, rho2])
    klb, kub = sdp_kappa([rho1, rho2])
    neg_ln_k_lb = -math.log(kub)
    neg_ln_k_ub = -math.log(klb)
    assert abs(cf_lb - cf_ub) < 1e-8
    assert xi < cf_lb - 1e-3
    assert cf_ub < neg_ln_k_lb - 1e-2

    # Commuting binary control: xi == C^flat
    c1 = np.diag([0.85, 0.15]).astype(np.complex128)
    c2 = np.diag([0.20, 0.80]).astype(np.complex128)
    xi_c = pairwise_chernoff(c1, c2)
    cf_c_lb, cf_c_ub = log_euclidean_chernoff([c1, c2])
    assert abs(xi_c - cf_c_lb) < 1e-10 and abs(cf_c_lb - cf_c_ub) < 1e-10

    print(
        f"[PASS] Test 1 (m=2): Noncommuting xi={xi:.8f} < C^flat={cf_lb:.8f} "
        f"< -ln(kappa) in [{neg_ln_k_lb:.6f}, {neg_ln_k_ub:.6f}]; commuting control |xi-C^flat|<1e-10"
    )


def test_2_commuting_classical_exactness() -> None:
    """Verify MNW24 Example 8 and a full-rank commuting qutrit ensemble."""
    # MNW24 Example 8: err_n = 3^{-(n+1)}, xi_cl = ln 3 > max pairwise = ln 2
    p1 = np.array([0.5, 0.5, 0.0])
    p2 = np.array([0.5, 0.0, 0.5])
    p3 = np.array([1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0])
    for n in (1, 2, 3, 4):
        err_cl = 0.0
        for idx in np.ndindex(*(3,) * n):
            q1 = math.prod(p1[x] for x in idx)
            q2 = math.prod(p2[x] for x in idx)
            q3 = math.prod(p3[x] for x in idx)
            err_cl += min(q1, q2, q3)
        err_cl /= 3.0
        assert abs(err_cl - (3.0 ** -(n + 1))) < 1e-12
    xi_ex8 = classical_chernoff([p1, p2, p3])
    assert abs(xi_ex8 - math.log(3.0)) < 1e-8

    # Full-rank commuting qutrit ensemble: diag(0.49, 0.49, 0.02) and cyclic permutations
    v = np.array([0.49, 0.49, 0.02])
    q_probs = [np.roll(v, k) for k in range(3)]
    q_rhos = [np.diag(p).astype(np.complex128) for p in q_probs]
    ok, msg, _ = validate_full_rank_ensemble(q_rhos)
    assert ok, msg

    # Match quantum SDP at n=1,2 against classical minimum-likelihood rule
    for n in (1, 2):
        err_cl = 0.0
        for idx in np.ndindex(*(3,) * n):
            vals = [math.prod(p[x] for x in idx) for p in q_probs]
            err_cl += min(vals) / 3.0
        As = [tensor_power(r, n) / 3.0 for r in q_rhos]
        pn, dn, _, _ = sdp_exclusion_primal_dual(As)
        assert abs(pn - err_cl) < 1e-8 and abs(dn - err_cl) < 1e-8

    # Exact multinomial evaluation up to n=24
    n_big = 24
    err_24 = 0.0
    fact_n = math.factorial(n_big)
    for k0 in range(n_big + 1):
        for k1 in range(n_big - k0 + 1):
            k2 = n_big - k0 - k1
            cnt = fact_n // (math.factorial(k0) * math.factorial(k1) * math.factorial(k2))
            vals = [
                (p[0] ** k0) * (p[1] ** k1) * (p[2] ** k2)
                for p in q_probs
            ]
            err_24 += cnt * min(vals) / 3.0
    rate_24 = -math.log(err_24) / n_big

    xi_full = classical_chernoff(q_probs)
    xi_analytic = -math.log(3.0 * (0.49 * 0.49 * 0.02) ** (1.0 / 3.0))
    pw = max_pairwise_chernoff(q_rhos)
    cf_lb, cf_ub = log_euclidean_chernoff(q_rhos)
    klb, kub = sdp_kappa(q_rhos)
    neg_ln_k = -math.log(0.5 * (klb + kub))
    assert abs(xi_full - xi_analytic) < 1e-8
    assert abs(cf_lb - xi_analytic) < 1e-8 and abs(cf_ub - xi_analytic) < 1e-8
    assert abs(0.5 * (klb + kub) - 3.0 * 0.02) < 1e-6
    assert pw < xi_analytic < neg_ln_k

    print(
        f"[PASS] Test 2 (Commuting): MNW24 Ex.8 exact 3^(-(n+1)) (xi_cl={xi_ex8:.6f}); "
        f"full-rank qutrit pw={pw:.6f} < xi_cl=C^flat={xi_analytic:.6f} < -ln(kappa)={neg_ln_k:.6f} "
        f"(n=24 rate={rate_24:.6f})"
    )


def test_3_pure_state_threshold_vs_full_rank() -> None:
    """
    Verify arXiv:2407.13728v4 Prop. 47 boundary: 3 pure qubit states with overlap a=b=c=3/4
    have P_err^(n) > 0 for n <= 4 and exact P_err^(5) = 0, while full-rank ensembles obey
    P_err^(n) >= (1/m)*(d*lam_min)^n > 0 for all n.
    """
    alpha = 0.5 * math.asin(math.sqrt(1.0 / 3.0))
    vecs = [
        np.array([math.cos(alpha), math.sin(alpha) * np.exp(2j * math.pi * k / 3.0)], dtype=np.complex128)
        for k in range(3)
    ]

    def sym_vec(psi: np.ndarray, n: int) -> np.ndarray:
        a, b = psi[0], psi[1]
        v = np.zeros(n + 1, dtype=np.complex128)
        for r in range(n + 1):
            v[r] = math.sqrt(math.comb(n, r)) * (a ** (n - r)) * (b ** r)
        return v

    # For n=1..4 in symmetric subspace (with tiny regularizer for dual barrier), P_err^(n) > 0
    pure_errs: List[float] = []
    for n in (1, 2, 3, 4):
        svs = [sym_vec(v, n) for v in vecs]
        As = [((1.0 - 1e-12) * np.outer(sv, sv.conj()) + 1e-12 * np.eye(n + 1) / (n + 1)) / 3.0 for sv in svs]
        pn, dn, _, _ = sdp_exclusion_primal_dual(As, tol=1e-11)
        assert dn > 1e-3
        pure_errs.append(0.5 * (pn + dn))

    # At n=5, construct explicit rank-1 orthogonal projective POVM inside 6D symmetric subspace
    svs5 = [sym_vec(v, 5) for v in vecs]
    u_secs = []
    for q in range(3):
        uq = np.zeros(6, dtype=np.complex128)
        for r in range(6):
            if r % 3 == q:
                uq[r] = svs5[0][r]
        u_secs.append(uq)
    s_norms = [float(np.linalg.norm(uq)) for uq in u_secs]
    c0 = -1.0 / math.sqrt(3.0)
    cos_p1 = (s_norms[0] ** 2 + s_norms[1] ** 2 - s_norms[2] ** 2) / (2.0 * s_norms[0] * s_norms[1])
    sin_p1 = math.sqrt(max(0.0, 1.0 - cos_p1 ** 2))
    c1 = (cos_p1 + 1j * sin_p1) / math.sqrt(3.0)
    c2 = (s_norms[0] / math.sqrt(3.0) - c1 * s_norms[1]) / s_norms[2]
    coeffs = (c0, c1, c2)
    e_vecs = [
        sum((coeffs[q] / s_norms[q]) * np.exp(2j * math.pi * k * q / 3.0) * u_secs[q] for q in range(3))
        for k in range(3)
    ]
    # Check orthonormality and zero exclusion error, plus complement P_perp
    P_sum = sum(np.outer(ek, ek.conj()) for ek in e_vecs)
    P_comp = np.eye(6, dtype=np.complex128) - P_sum
    assert np.min(np.linalg.eigvalsh(_herm(P_comp))) >= -1e-12
    M0 = np.outer(e_vecs[0], e_vecs[0].conj()) + P_comp
    M1 = np.outer(e_vecs[1], e_vecs[1].conj())
    M2 = np.outer(e_vecs[2], e_vecs[2].conj())
    assert float(np.linalg.norm(M0 + M1 + M2 - np.eye(6), ord=np.inf)) < 1e-12
    err_n5 = sum(float(np.real(np.vdot(svs5[k], M @ svs5[k]))) for k, M in enumerate((M0, M1, M2))) / 3.0
    assert abs(err_n5) < 1e-12

    # Full-rank positive lower bound check: eps_n >= (1/m)*(d*lam_min)^n
    trine05 = trine_states(0.05)
    ok, _, lam_min = validate_full_rank_ensemble(trine05)
    assert ok and abs(lam_min - 0.025) < 1e-12
    p1, d1, _, _ = sdp_exclusion_primal_dual([r / 3.0 for r in trine05])
    assert d1 >= (2.0 * lam_min) / 3.0 - 1e-12

    print(
        f"[PASS] Test 3 (Pure vs Full-Rank): Pure a=b=c=3/4 errs(n=1..4)={[round(x, 5) for x in pure_errs]}, "
        f"|P_err^(5)|={abs(err_n5):.2e} -> E=inf; full-rank lam_min={lam_min:.3f} bounds E<={-math.log(2*lam_min):.4f}"
    )


def test_4_noncommuting_multistate_calibration() -> None:
    """Calibrate open gaps on noisy trine qubits (m=3), asymmetric complex qutrits (m=3), and tetrahedral qubits (m=4)."""
    # (a) Noisy trine qubits (eps = 0.05)
    rhos_tr = trine_states(0.05)
    # Full vs Schur-Weyl check at n=1,2
    for n in (1, 2):
        pf, df, _, _ = sdp_exclusion_primal_dual([tensor_power(r, n) / 3.0 for r in rhos_tr], tol=1e-10)
        ps, ds = 0.0, 0.0
        for k in range(n // 2 + 1):
            J = n / 2.0 - k
            mJ = schur_mult_qubit(n, J)
            pJ, dJ, _, _ = sdp_exclusion_primal_dual([spin_J_rho_real(r, n, J) / 3.0 for r in rhos_tr], tol=1e-10)
            ps += mJ * pJ
            ds += mJ * dJ
        assert abs(pf - ps) < 1e-7 and abs(df - ds) < 1e-7

    # Schur-Weyl finite-n rates up to n=5
    tr_rates: Dict[int, float] = {}
    for n in (1, 3, 5):
        ps = 0.0
        for k in range(n // 2 + 1):
            J = n / 2.0 - k
            mJ = schur_mult_qubit(n, J)
            pJ, _, _, _ = sdp_exclusion_primal_dual([spin_J_rho_real(r, n, J) / 3.0 for r in rhos_tr], tol=1e-10)
            ps += mJ * pJ
        tr_rates[n] = -math.log(ps) / n

    pw_tr = max_pairwise_chernoff(rhos_tr)
    # 1-copy anti-trine POVM measurement lower bound
    M_tr = []
    for k in range(3):
        th = k * math.pi / 3.0
        v_perp = np.array([-math.sin(th), math.cos(th)], dtype=np.complex128)
        M_tr.append((2.0 / 3.0) * np.outer(v_perp, v_perp.conj()))
    P_tr = [np.array([float(np.real(np.trace(M @ r))) for M in M_tr]) for r in rhos_tr]
    xi_1copy_tr = classical_chernoff(P_tr)
    cf_tr_lb, cf_tr_ub = log_euclidean_chernoff(rhos_tr)
    klb_tr, kub_tr = sdp_kappa(rhos_tr)
    neg_ln_k_tr = -math.log(0.5 * (klb_tr + kub_tr))
    assert pw_tr < xi_1copy_tr < cf_tr_lb < neg_ln_k_tr
    assert abs(cf_tr_lb - (-0.5 * math.log(1.0 - 0.95 ** 2))) < 1e-8

    # (b) Asymmetric complex qutrits (m=3, d=3)
    def ry3(a: int, b: int, th: float) -> np.ndarray:
        U = np.eye(3, dtype=np.complex128)
        c, s = math.cos(th), math.sin(th)
        U[a, a] = c
        U[a, b] = -s
        U[b, a] = s
        U[b, b] = c
        return U

    U1 = np.eye(3, dtype=np.complex128)
    U2 = ry3(0, 1, 0.7) @ ry3(1, 2, 0.4)
    U3 = np.diag([1.0, np.exp(1j * 0.9), np.exp(-1j * 0.5)]) @ ry3(0, 2, 0.8) @ ry3(0, 1, -0.5)
    q3 = [
        U1 @ np.diag([0.75, 0.20, 0.05]) @ U1.conj().T,
        U2 @ np.diag([0.70, 0.24, 0.06]) @ U2.conj().T,
        U3 @ np.diag([0.65, 0.25, 0.10]) @ U3.conj().T,
    ]
    ok_q3, _, _ = validate_full_rank_ensemble(q3)
    assert ok_q3
    pw_q3 = max_pairwise_chernoff(q3)
    cf_q3_lb, cf_q3_ub = log_euclidean_chernoff(q3)
    klb_q3, kub_q3 = sdp_kappa(q3)
    p1_q3, d1_q3, _, _ = sdp_exclusion_primal_dual([r / 3.0 for r in q3])
    assert abs(cf_q3_lb - cf_q3_ub) < 1e-7
    assert pw_q3 < cf_q3_lb < -math.log(kub_q3)
    assert abs(p1_q3 - d1_q3) < 1e-8

    # (c) Four-state tetrahedral qubits (m=4, d=2, r=0.90)
    sx = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    sy = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    sz = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    I2 = np.eye(2, dtype=np.complex128)
    tet_vecs = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    tet_rhos = [0.5 * (I2 + (0.90 / math.sqrt(3.0)) * (nx * sx + ny * sy + nz * sz)) for nx, ny, nz in tet_vecs]
    pw_tet = max_pairwise_chernoff(tet_rhos)
    cf_tet_lb, cf_tet_ub = log_euclidean_chernoff(tet_rhos)
    klb_tet, kub_tet = sdp_kappa(tet_rhos)
    p1_tet, d1_tet, _, _ = sdp_exclusion_primal_dual([r / 4.0 for r in tet_rhos])
    assert abs(cf_tet_lb - cf_tet_ub) < 1e-7
    assert abs(p1_tet - 0.025) < 1e-8 and abs(d1_tet - 0.025) < 1e-8
    assert pw_tet < cf_tet_lb < -math.log(kub_tet)

    print(
        f"[PASS] Test 4: Noisy trine (eps=0.05) pw={pw_tr:.6f} < 1-copy-POVM={xi_1copy_tr:.6f} <= E_excl "
        f"<= C^flat={cf_tr_lb:.6f} < -ln(kappa)={neg_ln_k_tr:.6f} "
        f"(n=5 rate={tr_rates[5]:.5f}); "
        f"qutrit gap=[{pw_q3:.5f}, {cf_q3_lb:.5f}]; tet gap=[{pw_tet:.5f}, {cf_tet_lb:.5f}]"
    )


def _to_complex_array(obj: Any) -> np.ndarray:
    arr = np.asarray(obj)
    if arr.ndim == 3 and arr.shape[-1] == 2 and np.issubdtype(arr.dtype, np.number):
        # Accept [re, im] pair encoding for 2D complex matrices of shape (D, D, 2)
        return arr[..., 0].astype(float) + 1j * arr[..., 1].astype(float)
    return arr.astype(np.complex128)


def verify_finite_exclusion_candidate(
    n: int,
    rhos: List[np.ndarray],
    povm: Optional[List[np.ndarray]] = None,
    dual_Y: Optional[np.ndarray] = None,
) -> Tuple[bool, str, Dict[str, float]]:
    if not (1 <= n <= 4):
        return False, f"n={n} outside supported exact check range [1, 4]", {}
    ok, msg, lam_min = validate_full_rank_ensemble(rhos)
    if not ok:
        return False, f"Ensemble check failed: {msg}", {}
    m = len(rhos)
    d = rhos[0].shape[0]
    D = d ** n
    if D > 64:
        return False, f"Hilbert dimension d^n={D} > 64 exceeds fast verification limit", {}

    rho_ns = [tensor_power(r, n) for r in rhos]
    metrics: Dict[str, float] = {
        "m": float(m),
        "d": float(d),
        "n": float(n),
        "lam_min": lam_min,
        "pw_lb": max_pairwise_chernoff(rhos),
    }
    cf_lb, cf_ub = log_euclidean_chernoff(rhos)
    metrics["C_flat"] = 0.5 * (cf_lb + cf_ub)

    if povm is not None:
        if len(povm) != m:
            return False, f"POVM length {len(povm)} != m={m}", {}
        M_sum = np.zeros((D, D), dtype=np.complex128)
        err = 0.0
        for idx, M in enumerate(povm):
            if M.shape != (D, D):
                return False, f"POVM element {idx} shape {M.shape} != ({D}, {D})", {}
            if float(np.linalg.norm(M - M.conj().T, ord=np.inf)) > TOL:
                return False, f"POVM element {idx} not Hermitian", {}
            min_e = float(np.min(np.linalg.eigvalsh(_herm(M))))
            if min_e < -TOL:
                return False, f"POVM element {idx} not PSD (min_eig={min_e:.2e})", {}
            M_sum += M
            err += float(np.real(np.trace(M @ rho_ns[idx]))) / m
        comp_err = float(np.linalg.norm(M_sum - np.eye(D, dtype=np.complex128), ord=np.inf))
        if comp_err > TOL:
            return False, f"POVM does not sum to I (err={comp_err:.2e})", {}
        metrics["povm_err"] = err

    if dual_Y is not None:
        if dual_Y.shape != (D, D):
            return False, f"dual_Y shape {dual_Y.shape} != ({D}, {D})", {}
        if float(np.linalg.norm(dual_Y - dual_Y.conj().T, ord=np.inf)) > TOL:
            return False, "dual_Y not Hermitian", {}
        for idx, r_n in enumerate(rho_ns):
            min_e = float(np.min(np.linalg.eigvalsh(_herm(r_n / m - dual_Y))))
            if min_e < -TOL:
                return False, f"dual_Y violates Y <= rho_{idx}^n / m (min_eig={min_e:.2e})", {}
        metrics["dual_lb"] = float(np.real(np.trace(dual_Y)))

    if povm is not None and dual_Y is not None and metrics["dual_lb"] > metrics["povm_err"] + 1e-7:
        return False, "Inconsistent dual_lb > povm_err", {}

    summary_parts = [f"VALID finite_exclusion (m={m}, d={d}, n={n})"]
    if "povm_err" in metrics:
        summary_parts.append(f"eps_n <= {metrics['povm_err']:.10f}")
    if "dual_lb" in metrics:
        summary_parts.append(f"eps_n >= {metrics['dual_lb']:.10f}")
    summary_parts.append(f"pw_lb={metrics['pw_lb']:.6f}, C^flat={metrics['C_flat']:.6f}")
    return True, "; ".join(summary_parts), metrics


def verify_measurement_lower_bound_candidate(
    ell: int,
    rhos: List[np.ndarray],
    povm: List[np.ndarray],
) -> Tuple[bool, str, Dict[str, float]]:
    if not (1 <= ell <= 4):
        return False, f"ell={ell} outside supported range [1, 4]", {}
    ok, msg, _ = validate_full_rank_ensemble(rhos)
    if not ok:
        return False, f"Ensemble check failed: {msg}", {}
    m = len(rhos)
    d = rhos[0].shape[0]
    D = d ** ell
    if D > 64:
        return False, f"Hilbert dimension d^ell={D} > 64 exceeds fast verification limit", {}
    if not povm:
        return False, "Empty POVM", {}

    M_sum = np.zeros((D, D), dtype=np.complex128)
    for idx, M in enumerate(povm):
        if M.shape != (D, D):
            return False, f"POVM element {idx} shape {M.shape} != ({D}, {D})", {}
        if float(np.linalg.norm(M - M.conj().T, ord=np.inf)) > TOL:
            return False, f"POVM element {idx} not Hermitian", {}
        min_e = float(np.min(np.linalg.eigvalsh(_herm(M))))
        if min_e < -TOL:
            return False, f"POVM element {idx} not PSD (min_eig={min_e:.2e})", {}
        M_sum += M
    comp_err = float(np.linalg.norm(M_sum - np.eye(D, dtype=np.complex128), ord=np.inf))
    if comp_err > TOL:
        return False, f"POVM does not sum to I (err={comp_err:.2e})", {}

    rho_ells = [tensor_power(r, ell) for r in rhos]
    probs = [np.array([max(0.0, float(np.real(np.trace(M @ r_l)))) for M in povm]) for r_l in rho_ells]
    xi_meas = classical_chernoff(probs) / ell
    pw = max_pairwise_chernoff(rhos)
    cf_lb, cf_ub = log_euclidean_chernoff(rhos)
    c_flat = 0.5 * (cf_lb + cf_ub)
    msg_out = (
        f"VALID measurement_lower_bound (m={m}, d={d}, ell={ell}, K={len(povm)}): "
        f"E_excl >= xi_cl/ell={xi_meas:.8f} (pw={pw:.8f}, C^flat={c_flat:.8f})"
    )
    return True, msg_out, {"xi_meas": xi_meas, "pw_lb": pw, "C_flat": c_flat}


def test_5_candidate_checker_controls() -> None:
    """Exercise positive and negative controls for candidate checking."""
    rhos = trine_states(0.05)
    M_tr = []
    for k in range(3):
        th = k * math.pi / 3.0
        v_perp = np.array([-math.sin(th), math.cos(th)], dtype=np.complex128)
        M_tr.append((2.0 / 3.0) * np.outer(v_perp, v_perp.conj()))
    Y_opt = (0.05 / 6.0) * np.eye(2, dtype=np.complex128)

    # Positive control 1: exact n=1 finite_exclusion on noisy trine (including real 2x2 JSON array round-trip)
    rhos_json = [_to_complex_array(np.real(r).tolist()) for r in rhos]
    ok1, _, m1 = verify_finite_exclusion_candidate(1, rhos_json, povm=M_tr, dual_Y=Y_opt)
    assert ok1 and abs(m1["povm_err"] - 1.0 / 60.0) < 1e-11 and abs(m1["dual_lb"] - 1.0 / 60.0) < 1e-11
    # Also check (D, D, 2) [re, im] complex matrix parsing
    r0_reim = np.stack([np.real(rhos[0]), np.imag(rhos[0])], axis=-1).tolist()
    assert float(np.linalg.norm(_to_complex_array(r0_reim) - rhos[0])) < 1e-12

    # Positive control 2: 1-copy anti-trine measurement lower bound beating pairwise Chernoff
    ok2, _, m2 = verify_measurement_lower_bound_candidate(1, rhos, M_tr)
    assert ok2 and m2["xi_meas"] > m2["pw_lb"] + 1e-2

    # Negative control 1: rank-deficient state rejected
    bad_rank = [np.array([[1.0, 0.0], [0.0, 0.0]], dtype=np.complex128), rhos[1], rhos[2]]
    ok_b1, _, _ = verify_finite_exclusion_candidate(1, bad_rank, povm=M_tr)
    assert not ok_b1

    # Negative control 2: duplicate states rejected
    ok_b2, _, _ = verify_finite_exclusion_candidate(1, [rhos[0], rhos[0], rhos[2]], povm=M_tr)
    assert not ok_b2

    # Negative control 3: incomplete POVM rejected
    ok_b3, _, _ = verify_finite_exclusion_candidate(1, rhos, povm=[0.5 * M_tr[0], M_tr[1], M_tr[2]])
    assert not ok_b3

    # Negative control 4: infeasible dual certificate Y > rho_j / m rejected
    ok_b4, _, _ = verify_finite_exclusion_candidate(1, rhos, dual_Y=0.5 * np.eye(2, dtype=np.complex128))
    assert not ok_b4

    print(
        f"[PASS] Test 5: Positive controls (finite_exclusion err=dual={m1['povm_err']:.6f}, "
        f"measurement_lb={m2['xi_meas']:.6f} > pw={m2['pw_lb']:.6f}) and 4 negative controls passed"
    )


def run_check_json(path: Path) -> int:
    data = json.loads(path.read_text(encoding="utf-8"))
    mode = data.get("mode", "")
    rhos = [_to_complex_array(r) for r in data["rhos"]]
    if mode == "finite_exclusion":
        n = int(data["n"])
        povm = [_to_complex_array(M) for M in data["povm"]] if "povm" in data and data["povm"] is not None else None
        dual_Y = _to_complex_array(data["dual_Y"]) if "dual_Y" in data and data["dual_Y"] is not None else None
        ok, msg, _ = verify_finite_exclusion_candidate(n, rhos, povm=povm, dual_Y=dual_Y)
    elif mode == "measurement_lower_bound":
        ell = int(data["ell"])
        povm = [_to_complex_array(M) for M in data["povm"]]
        ok, msg, _ = verify_measurement_lower_bound_candidate(ell, rhos, povm)
    else:
        print(f"[FAIL] Unknown candidate mode: {mode!r}")
        return 1
    print(("[PASS] " if ok else "[FAIL] ") + msg)
    return 0 if ok else 1


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify bounds and candidate certificates for QIQCOP op_62429171778f2136.")
    parser.add_argument("--check-json", type=Path, default=None, help="Path to JSON candidate certificate.")
    args = parser.parse_args()

    t0 = time.perf_counter()
    if args.check_json is not None:
        return run_check_json(args.check_json)

    print("=" * 78)
    print("QIQCOP op_62429171778f2136 Verification Suite (Quantum State Exclusion Exponent)")
    print("=" * 78)
    test_1_binary_exactness_and_gap()
    test_2_commuting_classical_exactness()
    test_3_pure_state_threshold_vs_full_rank()
    test_4_noncommuting_multistate_calibration()
    test_5_candidate_checker_controls()
    dt = time.perf_counter() - t0
    print("-" * 78)
    print(f"ALL CHECKS PASSED in {dt:.4f}s")
    print("=" * 78)
    return 0


if __name__ == "__main__":
    sys.exit(main())
