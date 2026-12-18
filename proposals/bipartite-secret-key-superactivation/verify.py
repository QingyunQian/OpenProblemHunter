#!/usr/bin/env python3
r"""Calibration suite and candidate-witness validator for:
"Superactivation of bipartite classical secret-key rates" (QIQCOP op_2778126c209a3d49).

Conventions:
  - A finite classical source is a joint probability mass function p_{ABE} on finite
    alphabets A x B x E, represented as a 3D nonnegative array of shape (|A|, |B|, |E|)
    summing to 1.
  - K_cl(p) (also written S(A; B || E)_p) denotes the asymptotic secret-key rate in bits
    per i.i.d. copy under arbitrary local randomness and unlimited authenticated
    interactive public discussion, with Eve holding E^n and the full public transcript
    (no quantum purification).
  - Intrinsic information: I(A; B \downarrow E)_p = min_{E -> Ebar} I(A; B | Ebar).
    By Maurer-Wolf (1999) and Renner-Wolf (2003),
        K_cl(p) <= I(A; B \downarrow \downarrow E)_p <= I(A; B \downarrow E)_p <= I_form(p).
  - GGK (2020) positive-rate criterion (Theorem 4): K_cl(p) > 0 if and only if for
    some finite blocklength n >= 1 there exist disjoint nonempty A1, A2 <= A^n and
    disjoint nonempty B1, B2 <= B^n with
        sum_{z^n} sqrt(P(z^n, A1, B1) P(z^n, A2, B2)) > sqrt(P(A1, B2) P(A2, B1)).
  - Less-noisy converse (GGK 2020 Prop. 1; Pauwels-Gisin-Renner 2026): if there exists
    an auxiliary variable J satisfying A perp B | J and P_{E|AB} >=_ln P_{J|AB}
    (i.e. I(U; E) >= I(U; J) for all joint laws P_{UAB}), then K_cl(p) = 0.
    Moreover, this class C_ln is closed under independent products p x q.

Calibrations executed by default (`python3 -B verify.py`):
  1. Pauwels-Gisin-Renner (2026) explicit bound-information source p_* and two-parameter
     family: latent bit L, BEC(1/2) vs BSC(1/5), rank-1 separator A, B, determinant
     rigidity det(aA + bB) = ab/36, less-noisy contraction 1/2 > 9/25, LP non-simulation
     proof, analytical Pinsker lower bound + numerical minimum of I(A; B \downarrow E),
     and zero-unique-information verification (Correia 2026).
  2. Tensor-product closure of C_ln and structural no-go checks: less-noisy preservation
     on p_* x p_{t=1/4, eps=0.3}, subadditivity of intrinsic information, zero-intrinsic
     factor closure, and exhaustive subset GGK checks on p_*, p_*^{x2}, and
     p_* x p_{t=1/4, eps=0.3}.
  3. Prettico-Acin (2013) classical activation test vs. PGR26 Horodecki and Renner-Wolf
     analyses: individual vs. combined advantage-distillation thresholds (p_c ~ 0.5136),
     Horodecki alpha=4 2-copy coset certificate (48 > 12*sqrt(15)), parity-code
     recurrence (alpha=18/5), alpha-adapted POVM bound information, and Renner-Wolf
     deterministic-E threshold.
  4. Acin-Cirac-Masanes (2004) multipartite bound-information and activation contrast.
  5. Positive and negative controls for `--check-json` / `--check-npz`.

Candidate validation CLI:
  python3 -B verify.py --check-json candidate.json
  python3 -B verify.py --check-npz candidate.npz
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import sys
import time
from typing import Any

import numpy as np
from scipy.optimize import brentq, linprog, minimize, minimize_scalar

TOL = 1e-11


# ---------------------------------------------------------------------------
# Basic information-theoretic and source primitives
# ---------------------------------------------------------------------------

def validate_pmf(arr: np.ndarray, name: str = "pmf") -> np.ndarray:
    """Validate that an array is finite, nonnegative, and sums to 1."""
    p = np.asarray(arr, dtype=float)
    if p.ndim != 3:
        raise ValueError(f"{name}: expected 3D array (|A|, |B|, |E|), got shape {p.shape}")
    if not np.all(np.isfinite(p)):
        raise ValueError(f"{name}: contains non-finite entries")
    if float(np.min(p)) < -1e-12:
        raise ValueError(f"{name}: contains negative entry {float(np.min(p)):.3e}")
    p = np.maximum(p, 0.0)
    total = float(np.sum(p))
    if abs(total - 1.0) > 1e-9:
        raise ValueError(f"{name}: probabilities sum to {total:.12f}, expected 1.0")
    return p / total


def mutual_info_2d(joint: np.ndarray) -> float:
    """Mutual information I(A; B) in bits for an unnormalized or normalized 2D array."""
    s = float(np.sum(joint))
    if s <= 1e-15:
        return 0.0
    p = joint / s
    pa = np.sum(p, axis=1, keepdims=True)
    pb = np.sum(p, axis=0, keepdims=True)
    prod = pa * pb
    mask = (p > 1e-15) & (prod > 1e-15)
    return float(np.sum(p[mask] * np.log2(p[mask] / prod[mask])))


def cond_mutual_info(p_abe: np.ndarray) -> float:
    """Conditional mutual information I(A; B | E) in bits for shape (|A|, |B|, |E|)."""
    val = 0.0
    for e in range(p_abe.shape[2]):
        sl = p_abe[:, :, e]
        pe = float(np.sum(sl))
        if pe > 1e-15:
            val += pe * mutual_info_2d(sl)
    return float(val)


def apply_eve_channel(p_abe: np.ndarray, W: np.ndarray) -> np.ndarray:
    """Apply row-stochastic channel W[e, ebar] = P(Ebar=ebar | E=e) to p_{ABE}."""
    return np.einsum("abe,ek->abk", p_abe, W)


def intrinsic_information_approx(
    p_abe: np.ndarray,
    n_restarts: int = 12,
    seed: int = 42,
    extra_channels: list[np.ndarray] | None = None,
) -> tuple[float, np.ndarray]:
    """Upper bound (and numerical estimate) on I(A; B \\downarrow E) via |Ebar| = |E|."""
    d_e = p_abe.shape[2]
    best_val = cond_mutual_info(p_abe)
    best_W = np.eye(d_e, dtype=float)

    # Trivial constant-output channel gives I(A; B)
    p_ab = np.sum(p_abe, axis=2)
    mi_ab = mutual_info_2d(p_ab)
    if mi_ab < best_val:
        best_val = mi_ab
        W0 = np.zeros((d_e, d_e), dtype=float)
        W0[:, 0] = 1.0
        best_W = W0

    def obj(x: np.ndarray) -> float:
        X = x.reshape(d_e, d_e)
        X = X - np.max(X, axis=1, keepdims=True)
        W = np.exp(X)
        W /= np.sum(W, axis=1, keepdims=True)
        return cond_mutual_info(apply_eve_channel(p_abe, W))

    if extra_channels:
        for W_init in extra_channels:
            val = cond_mutual_info(apply_eve_channel(p_abe, W_init))
            if val < best_val:
                best_val = val
                best_W = W_init.copy()

    rng = np.random.default_rng(seed)
    for r in range(n_restarts):
        if r == 0 and extra_channels:
            x0 = np.log(np.maximum(extra_channels[0], 1e-6)).ravel()
        else:
            x0 = rng.normal(scale=1.8, size=d_e * d_e)
        res = minimize(obj, x0, method="L-BFGS-B", options={"maxiter": 120, "ftol": 1e-13})
        if res.fun < best_val:
            X = res.x.reshape(d_e, d_e)
            X -= np.max(X, axis=1, keepdims=True)
            W = np.exp(X)
            W /= np.sum(W, axis=1, keepdims=True)
            best_val = float(res.fun)
            best_W = W
    return max(0.0, float(best_val)), best_W


def tensor_product_sources(p: np.ndarray, q: np.ndarray) -> np.ndarray:
    """Compute independent product source (p x q) with grouped axes (AA', BB', EE')."""
    dA, dB, dE = p.shape
    dAp, dBp, dEp = q.shape
    prod = np.einsum("abe,ijk->aibjek", p, q)
    return prod.reshape(dA * dAp, dB * dBp, dE * dEp)


def n_copy_source(p: np.ndarray, n: int) -> np.ndarray:
    """Build exact n-copy product source with grouped axes (A^n, B^n, E^n)."""
    out = p
    for _ in range(1, n):
        out = tensor_product_sources(out, p)
    return out


def ggk_bhattacharyya_margin(
    p_abe: np.ndarray,
    A1: list[int],
    A2: list[int],
    B1: list[int],
    B2: list[int],
) -> tuple[float, float, float]:
    """Evaluate GGK positive-rate Bhattacharyya inequality on a single grouped source p_abe.

    Returns (lhs, rhs, lhs - rhs) where:
      lhs = sum_e sqrt(P(e, A1, B1) * P(e, A2, B2))
      rhs = sqrt(P(A1, B2) * P(A2, B1))
    """
    dA, dB, _ = p_abe.shape
    a1, a2 = set(A1), set(A2)
    b1, b2 = set(B1), set(B2)
    if not a1 or not a2 or not b1 or not b2:
        raise ValueError("All GGK subsets A1, A2, B1, B2 must be nonempty")
    if a1 & a2:
        raise ValueError("GGK sets A1 and A2 must be disjoint")
    if b1 & b2:
        raise ValueError("GGK sets B1 and B2 must be disjoint")
    if max(a1 | a2) >= dA or min(a1 | a2) < 0:
        raise ValueError("GGK A-indices out of alphabet range")
    if max(b1 | b2) >= dB or min(b1 | b2) < 0:
        raise ValueError("GGK B-indices out of alphabet range")

    A1_idx, A2_idx = sorted(a1), sorted(a2)
    B1_idx, B2_idx = sorted(b1), sorted(b2)
    p11_e = np.sum(p_abe[np.ix_(A1_idx, B1_idx, range(p_abe.shape[2]))], axis=(0, 1))
    p22_e = np.sum(p_abe[np.ix_(A2_idx, B2_idx, range(p_abe.shape[2]))], axis=(0, 1))
    lhs = float(np.sum(np.sqrt(np.maximum(p11_e, 0.0) * np.maximum(p22_e, 0.0))))
    p12 = float(np.sum(p_abe[np.ix_(A1_idx, B2_idx, range(p_abe.shape[2]))]))
    p21 = float(np.sum(p_abe[np.ix_(A2_idx, B1_idx, range(p_abe.shape[2]))]))
    rhs = math.sqrt(max(p12, 0.0) * max(p21, 0.0))
    return lhs, rhs, lhs - rhs


def check_less_noisy_channel(
    W_Z: np.ndarray,
    W_J: np.ndarray,
    n_samples: int = 120,
    seed: int = 11,
) -> float:
    """Stress-test P_{Z|T} >=_ln P_{J|T}: return min_{U, T} [I(U; Z) - I(U; J)].

    W_Z has shape (|T|, |Z|), W_J has shape (|T|, |J|) (row-stochastic channels).
    """
    d_t = W_Z.shape[0]
    rng = np.random.default_rng(seed)
    min_diff = float("inf")

    # Deterministic extreme laws + random multi-symbol U laws
    for s in range(n_samples):
        if s < d_t * (d_t - 1) // 2:
            # Pairwise uniform binary U -> T tests
            pairs = list(itertools.combinations(range(d_t), 2))
            i, j = pairs[s]
            p_ut = np.zeros((2, d_t), dtype=float)
            p_ut[0, i] = 0.5
            p_ut[1, j] = 0.5
        elif s < d_t * (d_t - 1) // 2 + 20:
            # Dirichlet binary U
            p_ut = rng.dirichlet(0.4 * np.ones(d_t), size=2)
            p_ut *= rng.uniform(0.1, 0.9, size=(2, 1))
            p_ut /= np.sum(p_ut)
        else:
            d_u = 4
            p_ut = rng.dirichlet(0.5 * np.ones(d_t * d_u)).reshape(d_u, d_t)
        p_uz = p_ut @ W_Z
        p_uj = p_ut @ W_J
        diff = mutual_info_2d(p_uz) - mutual_info_2d(p_uj)
        if diff < min_diff:
            min_diff = diff
    return float(min_diff)


# ---------------------------------------------------------------------------
# Literature source constructors
# ---------------------------------------------------------------------------

def pgr26_family_source(t: float, eps: float) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Construct PGR26 (arXiv:2607.25838v2 Appendix G) two-parameter source.

    Returns (p_abe, P_{E|AB}, P_{J|AB}, delta) where A,B in {0,1}, E in {0,1,bot}, J in {0,1}.
    For p_*: t = 1/3, eps = 1/2, delta = 1/5.
    """
    d = t * t + (1.0 - t) ** 2
    delta = (t * t) / d
    C0 = np.array([[0.5 * d, 0.5 * t * (1.0 - t)], [0.5 * t * (1.0 - t), 0.0]], dtype=float)
    C1 = np.array([[0.0, 0.5 * t * (1.0 - t)], [0.5 * t * (1.0 - t), 0.5 * d]], dtype=float)
    M0 = (1.0 - eps) * C0
    M1 = (1.0 - eps) * C1
    Mb = eps * (C0 + C1)
    p_abe = np.stack([M0, M1, Mb], axis=2)

    p_ab = C0 + C1
    # Channel from (A, B) flattened in row-major order (00, 01, 10, 11) to L in {0, 1}:
    p_l_given_ab = np.stack([C0 / p_ab, C1 / p_ab], axis=2).reshape(4, 2)
    W_bec = np.array([[1.0 - eps, 0.0, eps], [0.0, 1.0 - eps, eps]], dtype=float)
    W_bsc = np.array([[1.0 - delta, delta], [delta, 1.0 - delta]], dtype=float)
    W_e_given_ab = p_l_given_ab @ W_bec
    W_j_given_ab = p_l_given_ab @ W_bsc
    return p_abe, W_e_given_ab, W_j_given_ab, float(delta)


def prettico_acin_werner(p: float) -> tuple[np.ndarray, float, float, float]:
    """Prettico-Acin (2013, arXiv:1203.1445 Table I) qutrit Werner-state distribution."""
    l1 = (1.0 - p) / 6.0
    l2 = p / 3.0
    dZ = (math.sqrt(l1) - math.sqrt(l2)) ** 2 / (2.0 * (l1 + l2))
    P = np.zeros((3, 3, 9), dtype=float)
    for i in range(3):
        for j in range(3):
            if i == j:
                P[i, j, 3 * i + i] = l1
            else:
                w = 0.5 * (l1 + l2)
                P[i, j, 3 * i + j] += w * (1.0 - dZ)
                P[i, j, 3 * j + i] += w * dZ
    beta = 2.0 * l1 / (3.0 * l1 + l2)
    return P, float(beta), float(dZ), float(l1)


def prettico_acin_qstar_binaryzed(p: float, q: float = 0.2) -> tuple[np.ndarray, float, float]:
    """Prettico-Acin (2013, arXiv:1203.1445 Table III) filtered & binaryzed Q*(X2, Y2, E).

    Returns (Q_star, ad_lhs, ad_rhs) where ad_lhs = beta/(1-beta) and ad_rhs is Eve's
    Bhattacharyya error factor on diagonal pairs.
    """
    l1 = (1.0 - p) / 6.0
    l2 = p / 3.0
    dZ = (math.sqrt(l1) - math.sqrt(l2)) ** 2 / (2.0 * (l1 + l2))
    alpha = math.sqrt(8.0 * q / (1.0 + 7.0 * q))
    gamma = math.sqrt((1.0 - q) / (2.0 * (1.0 + 7.0 * q)))
    PG = (alpha + 2.0 * gamma) ** 2 / 6.0
    PB = (-alpha + 2.0 * gamma) ** 2 / 6.0
    PL = (alpha - gamma) ** 2 / 6.0
    PH = (alpha + gamma) ** 2 / 6.0

    cN = (l1 + l2) * (5.0 + 11.0 * q) / 48.0 + 5.0 * l1 * (1.0 - q) / 24.0
    sN = (1.0 + 7.0 * q) / (144.0 * cN)

    # Eve alphabet:
    # - 3*3 = 9 entries for (z_ii, ~z_{ii,00/11/22}) -> 9 symbols
    # - 3*2 = 6 entries for (z_ii, ~z_{ii,01/10}) -> 6 symbols
    # - 3 pairs (s<t) * 12 entries on diag -> 36 symbols
    # - 3 pairs (s<t) * 4 pairs on off-diag * 2 (01 vs 10) -> 24 symbols
    # Total = 75 Eve symbols
    Q = np.zeros((2, 2, 75), dtype=float)
    idx = 0
    w1 = l1 * (1.0 - q) / (72.0 * cN)
    for _ in range(3):
        Q[0, 0, idx] = w1 * (2.0 / 3.0)
        Q[1, 1, idx] = w1 * (1.0 / 6.0)
        idx += 1
        Q[0, 0, idx] = w1 * (1.0 / 6.0)
        Q[1, 1, idx] = w1 * (2.0 / 3.0)
        idx += 1
        Q[0, 0, idx] = w1 * (1.0 / 6.0)
        Q[1, 1, idx] = w1 * (1.0 / 6.0)
        idx += 1
    w1_off = l1 * (1.0 - q) / (48.0 * cN)
    for _ in range(3):
        Q[0, 1, idx] = w1_off
        idx += 1
        Q[1, 0, idx] = w1_off
        idx += 1

    w2 = 0.5 * (l1 + l2) * sN
    a_GB = dZ * PG + (1.0 - dZ) * PB
    b_BG = dZ * PB + (1.0 - dZ) * PG
    a_LH = dZ * PL + (1.0 - dZ) * PH
    b_HL = dZ * PH + (1.0 - dZ) * PL
    for _ in range(3):
        for g_val, h_val in [(a_GB, a_LH), (b_BG, b_HL), (b_BG, b_HL), (a_GB, a_LH)]:
            Q[0, 0, idx] = w2 * g_val
            Q[1, 1, idx] = w2 * h_val
            idx += 1
            Q[0, 0, idx] = w2 * h_val
            Q[1, 1, idx] = w2 * g_val
            idx += 1
            Q[0, 0, idx] = w2 * h_val
            Q[1, 1, idx] = w2 * h_val
            idx += 1
    w2_off = (l1 + l2) * (1.0 - q) / (192.0 * cN)
    for _ in range(3):
        for _ in range(4):
            Q[0, 1, idx] = 0.5 * w2_off
            idx += 1
            Q[1, 0, idx] = 0.5 * w2_off
            idx += 1
    assert idx == 75
    Q = validate_pmf(Q, "PA13_Q*")

    beta = float(Q[0, 1, :].sum() + Q[1, 0, :].sum())
    ad_lhs = beta / (1.0 - beta)
    p00 = float(Q[0, 0, :].sum())
    ad_rhs = float(np.sum(np.sqrt(Q[0, 0, :] * Q[1, 1, :])) / p00)
    return Q, ad_lhs, ad_rhs


def gw_horodecki_standard(alpha: float) -> np.ndarray:
    """Gisin-Wolf Example 3 / Horodecki standard-basis source (PGR26 Table II)."""
    beta = 5.0 - alpha
    P = np.zeros((3, 3, 7), dtype=float)
    # E=0..5 for off-diagonal pairs, E=6 for diagonal bot
    e_map = {(0, 1): 0, (1, 2): 1, (2, 0): 2, (1, 0): 3, (2, 1): 4, (0, 2): 5}
    for x in range(3):
        for y in range(3):
            if x == y:
                P[x, y, 6] = 2.0 / 21.0
            elif (y - x) % 3 == 1:
                P[x, y, e_map[(x, y)]] = alpha / 21.0
            else:
                P[x, y, e_map[(x, y)]] = beta / 21.0
    return validate_pmf(P, "GW_Ex3")


def renner_wolf_candidate(a: float) -> np.ndarray:
    """Renner-Wolf (2003) deterministic-E candidate (PGR26 Appendix H)."""
    ca = 1.0 / (1.0 + 8.0 * a)
    P = np.zeros((4, 4, 10), dtype=float)
    # E=0, 1 shared slices; E=2..9 cross-block deterministic cells
    M0 = ca * np.array([
        [1/8, 0, 0, 0],
        [0, 1/8, 0, 0],
        [0, 0, 1/4, 0],
        [0, 0, 0, 0],
    ], dtype=float)
    M1 = ca * np.array([
        [0, 1/8, 0, 0],
        [1/8, 0, 0, 0],
        [0, 0, 0, 0],
        [0, 0, 0, 1/4],
    ], dtype=float)
    P[:, :, 0] = M0
    P[:, :, 1] = M1
    cross = [(x, y) for x in (0, 1) for y in (2, 3)] + [(x, y) for x in (2, 3) for y in (0, 1)]
    for k, (x, y) in enumerate(cross):
        P[x, y, 2 + k] = ca * a
    return validate_pmf(P, "RennerWolf_candidate")


def acm04_tripartite_sources() -> tuple[np.ndarray, np.ndarray]:
    """Acin-Cirac-Masanes (2004, quant-ph/0311064) tripartite P_1 and P_mix."""
    # P_1 on (A, B, C, E) with A,B,C in {0,1} and E in {0,1,2,3,4}
    P1 = np.zeros((2, 2, 2, 5), dtype=float)
    entries_1 = [
        (0, 0, 0, 0, 1/6),
        (0, 0, 1, 1, 1/6),
        (0, 1, 0, 2, 1/6),
        (1, 0, 1, 3, 1/6),
        (1, 1, 0, 4, 1/6),
        (1, 1, 1, 0, 1/6),
    ]
    for a, b, c, e, val in entries_1:
        P1[a, b, c, e] = val

    Pmix = np.zeros((2, 2, 2, 7), dtype=float)
    entries_mix = [
        (0, 0, 0, 0, 1/6),
        (0, 0, 1, 1, 1/9),
        (0, 1, 0, 2, 1/9),
        (0, 1, 1, 3, 1/9),
        (1, 0, 0, 4, 1/9),
        (1, 0, 1, 5, 1/9),
        (1, 1, 0, 6, 1/9),
        (1, 1, 1, 0, 1/6),
    ]
    for a, b, c, e, val in entries_mix:
        Pmix[a, b, c, e] = val
    return P1, Pmix


# ---------------------------------------------------------------------------
# Calibration suite
# ---------------------------------------------------------------------------

def run_calibrations() -> int:
    t0 = time.perf_counter()

    print("=== Calibration 1: Pauwels-Gisin-Renner (2026) bound-information source p_* ===")
    p_star, W_e, W_j, delta_star = pgr26_family_source(1.0 / 3.0, 0.5)
    p_star = validate_pmf(p_star, "p_*")
    p_ab = np.sum(p_star, axis=2)
    mi_ab = mutual_info_2d(p_ab)
    cmi_e = cond_mutual_info(p_star)

    # Verify rank-1 separator slices A, B and determinant identity
    A_slice = (4.0 / 5.0) * (2.0 * p_star[:, :, 0]) + (1.0 / 5.0) * (2.0 * p_star[:, :, 1])
    B_slice = (1.0 / 5.0) * (2.0 * p_star[:, :, 0]) + (4.0 / 5.0) * (2.0 * p_star[:, :, 1])
    A_exp = np.outer([2.0, 1.0], [2.0, 1.0]) / 18.0
    B_exp = np.outer([1.0, 2.0], [1.0, 2.0]) / 18.0
    assert np.max(np.abs(A_slice - A_exp)) < 1e-15
    assert np.max(np.abs(B_slice - B_exp)) < 1e-15
    assert np.linalg.svd(A_slice, compute_uv=False)[1] < 1e-15
    assert np.linalg.svd(B_slice, compute_uv=False)[1] < 1e-15
    assert np.max(np.abs(p_star[:, :, 0] - ((2/3)*A_slice - (1/6)*B_slice))) < 1e-15
    assert np.max(np.abs(p_star[:, :, 1] - (-(1/6)*A_slice + (2/3)*B_slice))) < 1e-15
    assert np.max(np.abs(p_star[:, :, 2] - 0.5*(A_slice + B_slice))) < 1e-15
    for a_val, b_val in [(1.0, 1.0), (2.5, -0.7), (0.3, 1.4)]:
        assert abs(np.linalg.det(a_val * A_slice + b_val * B_slice) - a_val * b_val / 36.0) < 1e-14

    # Less-noisy contraction check: 1 - eps = 1/2 > (1 - 2*delta)^2 = 9/25
    assert 0.5 > (1.0 - 2.0 * delta_star) ** 2
    ln_margin = check_less_noisy_channel(W_e, W_j, n_samples=200, seed=1)
    assert ln_margin >= -1e-13

    # Exact LP proof that no stochastic channel E -> J exists (r_1 - r_0 = 6/5 > 1)
    # Variables: [r_0, r_1, r_bot] in [0, 1]^3; (r_0 + r_bot)/2 = 1/5, (r_1 + r_bot)/2 = 4/5
    lp_res = linprog(
        c=[0.0, 0.0, 0.0],
        A_eq=[[0.5, 0.0, 0.5], [0.0, 0.5, 0.5]],
        b_eq=[0.2, 0.8],
        bounds=[(0.0, 1.0)] * 3,
        method="highs",
    )
    assert not lp_res.success

    # Analytical Pinsker lower bound + numerical intrinsic information minimum
    pinsker_floor = 1.0 / (23328.0 * math.log(2.0))
    sym_res = minimize_scalar(
        lambda q: cond_mutual_info(
            apply_eve_channel(
                p_star,
                np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [q, q, 1.0 - 2.0 * q]]),
            )
        ),
        bounds=(0.0, 0.5),
        method="bounded",
        options={"xatol": 1e-13},
    )
    W_sym = np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [sym_res.x, sym_res.x, 1.0 - 2.0 * sym_res.x]])
    imin_val, _ = intrinsic_information_approx(p_star, n_restarts=10, seed=42, extra_channels=[W_sym])
    assert imin_val >= pinsker_floor

    # Two-parameter family check (t=1/4, eps=0.3)
    p_fam, W_ef, W_jf, d_fam = pgr26_family_source(0.25, 0.30)
    assert 2.0 * d_fam < 0.30 <= 4.0 * d_fam * (1.0 - d_fam)
    assert check_less_noisy_channel(W_ef, W_jf, n_samples=120, seed=2) >= -1e-13
    imin_fam, _ = intrinsic_information_approx(p_fam, n_restarts=8, seed=7)
    assert imin_fam > 1e-5

    # Zero-unique-information calibration on p_* (Correia 2026)
    K_be = np.array([[0.7, 0.3], [0.3, 0.7], [0.5, 0.5]], dtype=float)
    p_ae = np.sum(p_star, axis=1)
    assert np.max(np.abs(p_ae @ K_be - p_ab)) < 1e-15

    print(f"  p_*: I(A;B) = {mi_ab:.12f}, I(A;B|E) = {cmi_e:.12f}, I(A;B \\downarrow E) ~= {imin_val:.12f} bits")
    print(f"  p_* analytical Pinsker floor = {pinsker_floor:.8e} bits; E->J LP feasible = {lp_res.success}")
    print(f"  p_* less-noisy min [I(U;E)-I(U;J)] = {ln_margin:+.3e} (>= 0); UI marginal-sim err = 0.00e+00")
    print(f"  Family member (t=1/4, delta={d_fam:.3f}, eps=0.30): I(A;B \\downarrow E) ~= {imin_fam:.9f} bits")
    print("  PASS: PGR26 bound-information source, less-noisy zero-key proof, and intrinsic gap verified.")

    print("\n=== Calibration 2: Closure of C_ln under p x q and exhaustive subset GGK checks ===")
    # Tensor product p_* x p_fam stays in C_ln
    W_ee = np.einsum("ij,kl->ikjl", W_e, W_ef).reshape(16, 9)
    W_jj = np.einsum("ij,kl->ikjl", W_j, W_jf).reshape(16, 4)
    ln_prod_margin = check_less_noisy_channel(W_ee, W_jj, n_samples=100, seed=9)
    assert ln_prod_margin >= -1e-13

    # Independent product intrinsic information upper bound (subadditivity)
    p_prod = tensor_product_sources(p_star, p_fam)
    W_sep = np.kron(W_sym, np.eye(3))
    cmi_sep = cond_mutual_info(apply_eve_channel(p_prod, W_sep))
    assert cmi_sep <= imin_val + cond_mutual_info(p_fam) + 1e-12

    # Exhaustive check of ALL disjoint nonempty subsets A1, A2 <= {0,1}^2 and B1, B2 <= {0,1}^2
    def all_disjoint_subset_pairs(n_els: int) -> list[tuple[list[int], list[int]]]:
        out = []
        for mask1 in range(1, 1 << n_els):
            comp = ((1 << n_els) - 1) ^ mask1
            for mask2 in range(1, 1 << n_els):
                if (mask2 & mask1) == 0 and mask1 < mask2:
                    s1 = [i for i in range(n_els) if (mask1 >> i) & 1]
                    s2 = [i for i in range(n_els) if (mask2 >> i) & 1]
                    out.append((s1, s2))
        return out

    pairs_4 = all_disjoint_subset_pairs(4)
    assert len(pairs_4) == 25  # (3^4 - 2*2^4 + 1)/2 = 25
    p_star_2 = n_copy_source(p_star, 2)
    max_ggk_1 = ggk_bhattacharyya_margin(p_star, [0], [1], [0], [1])[2]
    max_ggk_2 = max(ggk_bhattacharyya_margin(p_star_2, a1, a2, b1, b2)[2] for a1, a2 in pairs_4 for b1, b2 in pairs_4)
    max_ggk_prod = max(ggk_bhattacharyya_margin(p_prod, a1, a2, b1, b2)[2] for a1, a2 in pairs_4 for b1, b2 in pairs_4)
    assert max_ggk_1 <= 1e-14 and max_ggk_2 <= 1e-14 and max_ggk_prod <= 1e-14

    print(f"  p_* x p_(1/4,0.30) less-noisy min [I(U;EE')-I(U;JJ')] = {ln_prod_margin:+.3e} (>= 0)")
    print(f"  Exhaustive GGK margin: 1-copy p_*={max_ggk_1:+.6e}, 2-copy p_*={max_ggk_2:+.6e}, p_* x p_fam={max_ggk_prod:+.6e}")
    print("  PASS: C_ln tensor-product closure and negative GGK margins verified.")

    print("\n=== Calibration 3: Prettico-Acin (2013), PGR26 Horodecki & Renner-Wolf analyses ===")
    # Prettico-Acin (2013) Werner and Q* thresholds
    _, beta_55, dZ_55, _ = prettico_acin_werner(0.55)
    assert beta_55 / (1.0 - beta_55) > 2.0 * math.sqrt(dZ_55 * (1.0 - dZ_55))  # Individual AD fails at p=0.55 < 0.6
    _, beta_65, dZ_65, _ = prettico_acin_werner(0.65)
    assert beta_65 / (1.0 - beta_65) < 2.0 * math.sqrt(dZ_65 * (1.0 - dZ_65))  # Individual AD succeeds at p=0.65 > 0.6

    pc_pa13 = brentq(
        lambda pv: (lambda res: res[1] - res[2])(prettico_acin_qstar_binaryzed(pv, 0.2)),
        0.50,
        0.55,
        xtol=1e-13,
    )
    Q_50, lhs_50, rhs_50 = prettico_acin_qstar_binaryzed(0.50, 0.2)
    Q_55, lhs_55, rhs_55 = prettico_acin_qstar_binaryzed(0.55, 0.2)
    assert lhs_50 > rhs_50 and lhs_55 < rhs_55
    # Verify 1-copy GGK on binaryzed Q*(0.55, 0.2) matches AD positivity
    ggk_pa_55 = ggk_bhattacharyya_margin(Q_55, [0], [1], [0], [1])
    assert ggk_pa_55[2] > 0.0

    # PGR26 Horodecki standard-basis alpha=4 2-copy parity-coset filter (m=2, r=1, c=1)
    P_gw4 = gw_horodecki_standard(4.0)
    P_gw4_2 = n_copy_source(P_gw4, 2)
    # Coset indexing in F_3^2: 3*x0 + x1; L={00->0, 12->5, 21->7}, L+e={01->1, 10->3, 22->8}, L+2e={02->2, 11->4, 20->6}
    L0 = [0, 5, 7]
    L1 = [1, 3, 8]
    L2 = [2, 4, 6]
    lhs_gw4, rhs_gw4, margin_gw4 = ggk_bhattacharyya_margin(P_gw4_2, L0, L1, L1, L2)
    assert abs(lhs_gw4 * 441.0 - 48.0) < 1e-11
    assert abs(rhs_gw4 * 441.0 - 12.0 * math.sqrt(15.0)) < 1e-11
    assert margin_gw4 > 0.0

    # PGR26 Appendix I.6 exact integer recurrence at alpha = 18/5 (m=5, r=3, c=1)
    A_r, B_r, C_r = (2 * 5) ** 3, 18 ** 3, (5 * 5 - 18) ** 3
    all_res, full_sup = (1, 0, 0), (1, 0, 0)
    for _ in range(5):
        all_res = tuple(sum(all_res[r] * [A_r, B_r, C_r][(k - r) % 3] for r in range(3)) for k in range(3))
        full_sup = tuple(sum(full_sup[r] * [0, B_r, C_r][(k - r) % 3] for r in range(3)) for k in range(3))
    good_ov = all_res[1] - full_sup[1]
    assert good_ov * good_ov > all_res[2] * all_res[0]

    # PGR26 Appendix J alpha-adapted POVM equivalence to two-parameter family
    t_j = 0.5 - math.sqrt(21.0) / 42.0
    p_povm, _, _, d_povm = pgr26_family_source(t_j, 0.8)
    assert abs(p_povm[0, 0, 0] - 11.0 / 210.0) < 1e-15
    assert abs(p_povm[0, 1, 0] - 1.0 / 42.0) < 1e-15
    assert abs(p_povm[0, 0, 2] - 22.0 / 105.0) < 1e-15
    assert 2.0 * d_povm < 0.8 < 4.0 * d_povm * (1.0 - d_povm)

    # Renner-Wolf candidate: a=0.15 < sqrt(2)/8 passes 1-copy GGK; a=0.25 > sqrt(2)/8 fails 1-copy singleton GGK
    P_rw_lo = renner_wolf_candidate(0.15)
    assert ggk_bhattacharyya_margin(P_rw_lo, [0], [2], [0], [2])[2] > 0.0
    P_rw_hi = renner_wolf_candidate(0.25)
    assert ggk_bhattacharyya_margin(P_rw_hi, [0], [2], [0], [2])[2] < 0.0

    # Correia (Dec 2026, doi:10.5281/zenodo.24991410) ternary source: K_cl = 0 via C_ln, UI > 8e-7
    p_cor_j = np.array([56, 32, 12], dtype=float) / 100.0
    A_cor = np.array([[65, 26, 9], [50, 31, 19], [66, 24, 10]], dtype=float) / 100.0
    B_cor = np.array([[71, 5, 24], [20, 70, 10], [68, 8, 24]], dtype=float) / 100.0
    M_cor = np.array([[119, -7, -12], [-5, 105, 0], [8, 26, 66]], dtype=float) / 100.0
    c_cor = np.einsum("j,ja,jb->abj", p_cor_j, A_cor, B_cor).reshape(9, 3)
    p_cor_abz = validate_pmf((c_cor @ M_cor).reshape(3, 3, 3), "Correia26_Thm1")
    assert cond_mutual_info(c_cor.reshape(3, 3, 3)) < 1e-15
    p_cor_ab_row = np.sum(c_cor, axis=1, keepdims=True)
    W_j_cor = c_cor / p_cor_ab_row
    W_e_cor = W_j_cor @ M_cor
    ln_cor = check_less_noisy_channel(W_e_cor, W_j_cor, n_samples=120, seed=17)
    assert ln_cor >= -1e-13
    # Verify Correia dual floor on UI(S; Y \ Z) >= sum_s P_{SY}(s,1) log2(1 - w_s/(300 D))
    w_cor = np.array([3865711, -14005564, 12460661], dtype=float)
    D_cor = float(np.max(np.abs(w_cor)))
    p_cor_sy = np.sum(p_cor_abz, axis=2)
    ui_dual_cor = float(np.sum(p_cor_sy[:, 1] * np.log2(1.0 - w_cor / (300.0 * D_cor))))
    assert ui_dual_cor > 80.0 / 1e8

    print(f"  PA13 Q* crossover p_c = {pc_pa13:.9f} (p=0.50: {lhs_50:.4f}>{rhs_50:.4f}; p=0.55: {lhs_55:.4f}<{rhs_55:.4f})")
    print(f"  GW Ex.3 alpha=4 2-copy coset: 441*LHS={lhs_gw4*441:.6f} > 441*RHS={rhs_gw4*441:.6f} (positive K_cl)")
    print(f"  GW Ex.3 recurrence (alpha=18/5, m=5, r=3, c=1): margin ratio B^2/(PQ) = {good_ov**2/(all_res[2]*all_res[0]):.6f} > 1")
    print(f"  Correia 2026 ternary C_ln witness: min [I(U;E)-I(U;J)] = {ln_cor:+.3e}, UI dual >= {ui_dual_cor:.9e} > 8.0e-7")
    print("  PASS: Prettico-Acin thresholds, Horodecki coset filters, POVM family, RW transition, and Correia 2026 verified.")

    print("\n=== Calibration 4: Acin-Cirac-Masanes (2004) multipartite activation contrast ===")
    P1, Pmix = acm04_tripartite_sources()
    # Across AB : C, grouping A and B yields (4 x 2 x 5) array; mapping E=1,4 -> 0 gives I(AB; C | Ebar) = 0
    P1_ab_c = P1.reshape(4, 2, 5)
    W_acm = np.array([
        [1, 0, 0, 0, 0],
        [1, 0, 0, 0, 0],
        [0, 0, 1, 0, 0],
        [0, 0, 0, 1, 0],
        [1, 0, 0, 0, 0],
    ], dtype=float)
    assert cond_mutual_info(apply_eve_channel(P1_ab_c, W_acm)) < 1e-15
    # Across A : BC, grouping B and C yields (2 x 4 x 5) array; filtering BC in {00, 11} extracts 1/3 sbit
    P1_a_bc = np.transpose(P1, (0, 2, 1, 3)).reshape(2, 4, 5)
    assert ggk_bhattacharyya_margin(P1_a_bc, [0], [1], [0], [3])[2] > 0.0
    # In P_mix, all three honest-cut bipartitions A:BC, B:AC, C:AB achieve positive 1-copy GGK margin
    Pmix_a_bc = Pmix.reshape(2, 4, 7)
    Pmix_b_ac = np.transpose(Pmix, (1, 0, 2, 3)).reshape(2, 4, 7)
    Pmix_c_ab = np.transpose(Pmix, (2, 0, 1, 3)).reshape(2, 4, 7)
    m_a = ggk_bhattacharyya_margin(Pmix_a_bc, [0], [1], [0], [3])[2]
    m_b = ggk_bhattacharyya_margin(Pmix_b_ac, [0], [1], [0], [3])[2]
    m_c = ggk_bhattacharyya_margin(Pmix_c_ab, [0], [1], [0], [3])[2]
    assert m_a > 0.0 and m_b > 0.0 and m_c > 0.0
    print(f"  ACM04 P_1: I(AB;C \\downarrow E) = 0; P_mix 1-copy GGK margins (A:BC, B:AC, C:AB) = ({m_a:.4f}, {m_b:.4f}, {m_c:.4f})")
    print("  PASS: Multipartite bipartition-cut mechanism verified.")

    print("\n=== Calibration 5: Candidate validator positive & negative controls ===")
    # Positive control: GW Ex.3 alpha=4 2-copy witness
    rc_pos = check_candidate_data({
        "mode": "ggk_source",
        "p_abe": P_gw4.tolist(),
        "n": 2,
        "A1": L0,
        "A2": L1,
        "B1": L1,
        "B2": L2,
    }, "PC1_GW_alpha4_2copy")
    assert rc_pos == 0

    # Negative controls
    rc_nc1 = check_candidate_data({
        "mode": "ggk_source",
        "p_abe": np.array([[[-0.1, 0.6], [0.25, 0.25]], [[0.0, 0.0], [0.0, 0.0]]]).tolist(),
        "n": 1, "A1": [0], "A2": [1], "B1": [0], "B2": [1],
    }, "NC1_negative_pmf")
    assert rc_nc1 == 1

    # NC2: Zero-intrinsic factor q cannot activate p_*
    q_zero_int = np.zeros((2, 2, 2), dtype=float)
    q_zero_int[:, :, 0] = 0.5 * np.outer([0.7, 0.3], [0.6, 0.4])
    q_zero_int[:, :, 1] = 0.5 * np.outer([0.2, 0.8], [0.3, 0.7])
    rc_nc2 = check_candidate_data({
        "mode": "superactivation_pair",
        "p_abe": p_star.tolist(),
        "q_abe": q_zero_int.tolist(),
        "p_ln_separator": {"W_e": W_e.tolist(), "W_j": W_j.tolist()},
    }, "NC2_zero_intrinsic_factor")
    assert rc_nc2 == 1

    # NC3: Pair of C_ln less-noisy-separable sources (p_* x p_fam)
    rc_nc3 = check_candidate_data({
        "mode": "superactivation_pair",
        "p_abe": p_star.tolist(),
        "q_abe": p_fam.tolist(),
        "p_ln_separator": {"W_e": W_e.tolist(), "W_j": W_j.tolist()},
        "q_ln_separator": {"W_e": W_ef.tolist(), "W_j": W_jf.tolist()},
    }, "NC3_both_in_Cln")
    assert rc_nc3 == 1

    # NC4: Single-source regrouping p_* x p_*
    rc_nc4 = check_candidate_data({
        "mode": "superactivation_pair",
        "p_abe": p_star.tolist(),
        "q_abe": p_star.tolist(),
    }, "NC4_identical_factors")
    assert rc_nc4 == 1

    # NC5: Overlapping GGK subsets
    rc_nc5 = check_candidate_data({
        "mode": "ggk_source",
        "p_abe": P_gw4.tolist(),
        "n": 2,
        "A1": L0,
        "A2": [0, 3, 8],
        "B1": L1,
        "B2": L2,
    }, "NC5_overlapping_subsets")
    assert rc_nc5 == 1

    elapsed = time.perf_counter() - t0
    print(f"\nALL CALIBRATIONS AND CONTROLS PASSED in {elapsed:.3f}s.")
    return 0


# ---------------------------------------------------------------------------
# Candidate validator (--check-json / --check-npz)
# ---------------------------------------------------------------------------

def _verify_ln_separator(
    p_abe: np.ndarray,
    sep_dict: dict[str, Any],
    label: str,
) -> tuple[bool, str]:
    """Check whether supplied (W_e, W_j) certifies K_cl(p) = 0 via C_ln."""
    W_e = np.asarray(sep_dict["W_e"], dtype=float)
    W_j = np.asarray(sep_dict["W_j"], dtype=float)
    dA, dB, dE = p_abe.shape
    p_ab = np.sum(p_abe, axis=2)
    if W_e.shape[0] != dA * dB or W_e.shape[1] != dE or W_j.shape[0] != dA * dB:
        return False, f"{label}: separator matrix shape mismatch"
    # Verify W_e reproduces p_{ABE} on positive-(A,B) pairs and W_j makes A perp B | J
    p_ab_flat = p_ab.ravel()
    rebuilt_e = (p_ab_flat[:, None] * W_e).reshape(dA, dB, dE)
    if float(np.max(np.abs(rebuilt_e - p_abe))) > 1e-9:
        return False, f"{label}: W_e does not reproduce source p_abe"
    p_abj = (p_ab_flat[:, None] * W_j).reshape(dA, dB, W_j.shape[1])
    if cond_mutual_info(p_abj) > 1e-10:
        return False, f"{label}: separator J fails conditional independence I(A;B|J) = 0"
    ln_diff = check_less_noisy_channel(W_e, W_j, n_samples=120, seed=5)
    if ln_diff < -1e-10:
        return False, f"{label}: W_e fails less-noisy dominance over W_j (min={ln_diff:.3e})"
    return True, f"{label}: verified C_ln zero-key certificate (min I(U;E)-I(U;J)={ln_diff:+.3e})"


def check_candidate_data(data: dict[str, Any], label: str) -> int:
    """Validate a candidate positive-key or superactivation witness."""
    mode = str(data.get("mode", "superactivation_pair"))
    print(f"Checking candidate {label} [mode={mode}]:")

    if mode == "ggk_source":
        try:
            p_abe = validate_pmf(np.asarray(data["p_abe"], dtype=float), "p_abe")
            n = int(data.get("n", 1))
            if n < 1:
                raise ValueError("n must be >= 1")
            p_n = n_copy_source(p_abe, n)
            lhs, rhs, margin = ggk_bhattacharyya_margin(
                p_n,
                list(map(int, data["A1"])),
                list(map(int, data["A2"])),
                list(map(int, data["B1"])),
                list(map(int, data["B2"])),
            )
        except Exception as exc:
            print(f"  REJECT: {exc}")
            return 1
        print(f"  GGK (n={n}): LHS={lhs:.9f}, RHS={rhs:.9f}, margin={margin:+.9e}")
        if margin > 1e-12:
            print("  VERDICT: VALID GGK POSITIVE-RATE CERTIFICATE (K_cl > 0).")
            return 0
        print("  REJECT: GGK Bhattacharyya margin <= 0.")
        return 1

    if mode == "superactivation_pair":
        try:
            p_abe = validate_pmf(np.asarray(data["p_abe"], dtype=float), "p_abe")
            q_abe = validate_pmf(np.asarray(data["q_abe"], dtype=float), "q_abe")
        except Exception as exc:
            print(f"  REJECT: {exc}")
            return 1

        if p_abe.shape == q_abe.shape and float(np.max(np.abs(p_abe - q_abe))) < 1e-12:
            print("  REJECT: p and q are identical; K_cl(p^{x2}) = 2 K_cl(p) = 0 by block regrouping.")
            return 1

        ip_est, _ = intrinsic_information_approx(p_abe, n_restarts=6, seed=3)
        iq_est, _ = intrinsic_information_approx(q_abe, n_restarts=6, seed=4)
        print(f"  Factor intrinsic estimates: I_downarrow(p) <= {ip_est:.9f}, I_downarrow(q) <= {iq_est:.9f}")
        if ip_est < 1e-11 or iq_est < 1e-11:
            print("  REJECT: at least one factor has vanishing intrinsic information (LOPC-preparable, cannot activate).")
            return 1

        p_in_cln = False
        q_in_cln = False
        if "p_ln_separator" in data and data["p_ln_separator"] is not None:
            ok, msg = _verify_ln_separator(p_abe, data["p_ln_separator"], "p")
            print(f"  {msg}")
            if not ok:
                return 1
            p_in_cln = True
        if "q_ln_separator" in data and data["q_ln_separator"] is not None:
            ok, msg = _verify_ln_separator(q_abe, data["q_ln_separator"], "q")
            print(f"  {msg}")
            if not ok:
                return 1
            q_in_cln = True

        if p_in_cln and q_in_cln:
            print("  REJECT: both p and q lie in C_ln; by less-noisy tensorization, K_cl(p x q) = 0.")
            return 1

        if "ggk_witness" in data and data["ggk_witness"] is not None:
            gw = data["ggk_witness"]
            n = int(gw.get("n", 1))
            pq = tensor_product_sources(p_abe, q_abe)
            pq_n = n_copy_source(pq, n)
            try:
                lhs, rhs, margin = ggk_bhattacharyya_margin(
                    pq_n,
                    list(map(int, gw["A1"])),
                    list(map(int, gw["A2"])),
                    list(map(int, gw["B1"])),
                    list(map(int, gw["B2"])),
                )
            except Exception as exc:
                print(f"  REJECT invalid ggk_witness: {exc}")
                return 1
            print(f"  Joint GGK (n={n}): LHS={lhs:.9f}, RHS={rhs:.9f}, margin={margin:+.9e}")
            if margin <= 1e-12:
                print("  REJECT: joint GGK margin <= 0.")
                return 1
            print("  VERDICT: VALID POSITIVE JOINT RATE K_cl(p x q) > 0 (both zero-key converses still require proof unless certified).")
            return 0

        print("  REJECT: missing joint positive-rate witness (ggk_witness).")
        return 1

    print(f"  REJECT: unknown mode '{mode}'.")
    return 1


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Calibration and candidate validator for op_2778126c209a3d49."
    )
    parser.add_argument("--check-json", type=str, default=None, help="Path to JSON candidate file")
    parser.add_argument("--check-npz", type=str, default=None, help="Path to NPZ candidate file")
    args = parser.parse_args()

    if args.check_json is not None:
        with open(args.check_json, "r", encoding="utf-8") as f:
            data = json.load(f)
        return check_candidate_data(data, args.check_json)

    if args.check_npz is not None:
        npz = np.load(args.check_npz, allow_pickle=False)
        data = {k: npz[k].item() if npz[k].ndim == 0 else npz[k] for k in npz.files}
        if "ggk_A1" in data and "ggk_witness" not in data:
            data["ggk_witness"] = {
                "n": int(data.get("ggk_n", 1)),
                "A1": data["ggk_A1"],
                "A2": data["ggk_A2"],
                "B1": data["ggk_B1"],
                "B2": data["ggk_B2"],
            }
        if "p_W_e" in data and "p_W_j" in data and "p_ln_separator" not in data:
            data["p_ln_separator"] = {"W_e": data["p_W_e"], "W_j": data["p_W_j"]}
        if "q_W_e" in data and "q_W_j" in data and "q_ln_separator" not in data:
            data["q_ln_separator"] = {"W_e": data["q_W_e"], "W_j": data["q_W_j"]}
        return check_candidate_data(data, args.check_npz)

    return run_calibrations()


if __name__ == "__main__":
    sys.exit(main())
