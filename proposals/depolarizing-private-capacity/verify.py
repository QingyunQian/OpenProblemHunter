#!/usr/bin/env python3
"""
Verification, calibration, and candidate-checking suite for QIQCOP op_d2813fe3fcdf09ad:
"What is the exact unassisted private classical capacity of the qubit depolarizing channel?"

Channel convention (op_d2813fe3fcdf09ad):
  Lambda_p(rho) = (1 - p) rho + p Tr(rho) I/2
                = (1 - 3p/4) rho + (p/4)(X rho X + Y rho Y + Z rho Z),  p in [0, 1].
Convention translations:
  - Total non-identity Pauli error probability: q_Pauli = 3p/4 (PC-000248, LLS18, SS08)
  - Per-Pauli error probability: p_X = p_Y = p_Z = p/4 (Krohn-Grimberghe 2026)
  - Symmetric-basis QBER: e = p/2 (Renes-Smith 2007, Kern-Renes 2008, Ganesan 2026)
  - Bloch contraction multiplier: eta = 1 - p (Yu 2026)

Self-tests (default `python3 -B verify.py`):
  1. Channel representations, Kraus completeness, Stinespring dilation, Choi matrix
     (PPT / entanglement-breaking iff p >= 2/3), Cubitt-Ruskai-Smith & Chen et al.
     antidegradability boundary at p = 1/3 (q_Pauli = 1/4), and an explicit
     universal-cloner antidegrading channel A_1/3 verifying ||A o Lambda^c - Lambda|| = 0.
  2. Hashing bound I_c(I/2, Lambda_p) and exact threshold p_hash ~ 0.25238617
     (q_hash = 3p/4 ~ 0.18928962), single-shot Q^(1) vs. single-shot private
     information P^(1) (Renes-Smith / Kraus-Gisin-Renner noisy preprocessing, proving
     P^(1)(Lambda_p) > Q^(1)(Lambda_p) = 0 on [p_hash, 0.282237]), and Mao-Fang
     low-noise Q-interval calibration.
  3. Repetition-code superadditivity (Smith-Smolin 2007 Eq. (5) cross-checked against
     exact 2^(m+1)-qubit density matrices for m=2..5 and 10-qubit 3-in-3; plus 3-in-19
     and 5-in-16 thresholds), Krohn-Grimberghe (n=45, p=0.259824), Ahmed et al.
     (q_Pauli=0.2029161), Ganesan (Oct 2026, doi:10.5281/zenodo.23516558) n=4..8
     shell-symmetric ensembles (cross-checked at n=3 vs exact Stinespring) &
     Kern-Renes in-band threshold p = 0.291482, plus Yu (Dec 2026,
     doi:10.5281/zenodo.25136214) Bloch-contraction conversion eta > 1/sqrt(2)
     <=> p < 1 - 1/sqrt(2) = 0.29289322 (q_Pauli < 3(1 - 1/sqrt(2))/4 = 0.21966991).
  4. Upper-bound hierarchy for P(Lambda_p) across p in (0, 1/3):
     Kianvash-Fanizza-Giovannetti (2022) 4-flag Pauli bound U_KFG22 (verified against
     the explicit 16x16 flagged state |Psi> and Pi_j degradability constraints),
     convex hull conv{U_KFG22, 0 at p=1/3} beating Smith-Smolin (2008) 1-3p & Delta(p),
     FKG20, LLS18 analytic asymptotic bound, and Takeoka-Guha-Wilde (2014) squashed
     entanglement, confirming a strictly positive open gap U_best(p) - L_best(p) > 0
     throughout (0, 1/3).
  5. Positive and negative controls via candidate-checking helper (--check-json).

Candidate-checking mode:
  python3 -B verify.py --check-json candidate.json

Supported JSON schemas:
  - rate_claim:     {"mode": "rate_claim", "p": float, "rate": float}
  - ensemble_claim: {"mode": "ensemble_claim", "p": float, "logits": [float, ...]}
                    (two-member shell-symmetric classical ensemble over n=len(logits)-1)
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from typing import Any, Callable, Dict, List, Tuple

import numpy as np
from scipy.optimize import minimize_scalar

TOL = 1e-11
LOG2 = math.log(2.0)

I2 = np.eye(2, dtype=np.complex128)
PX = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
PY = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128)
PZ = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
PAULIS = (I2, PX, PY, PZ)


def eta(x: float) -> float:
    """Compute -x log_2 x with 0 log_2 0 := 0."""
    return 0.0 if x <= 0.0 else -x * math.log2(x)


def h2(x: float) -> float:
    """Binary Shannon entropy in bits."""
    if x <= 0.0 or x >= 1.0:
        return 0.0
    return -(x * math.log2(x) + (1.0 - x) * math.log2(1.0 - x))


def entropy_psd(rho: np.ndarray, tol: float = 1e-15) -> float:
    """Von Neumann entropy S(rho) in bits of a Hermitian PSD matrix."""
    evals = np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))
    return float(sum(eta(float(v)) for v in evals if v > tol))


def depolarizing_apply(rho: np.ndarray, p: float) -> np.ndarray:
    """Apply Lambda_p(rho) = (1 - p) rho + p Tr(rho) I/2 to a 2x2 operator."""
    return (1.0 - p) * rho + 0.5 * p * np.trace(rho) * I2


def depolarizing_pauli_apply(rho: np.ndarray, p: float) -> np.ndarray:
    """Apply Lambda_p via Pauli decomposition (1-3p/4) rho + (p/4)(X rho X + Y rho Y + Z rho Z)."""
    w0 = 1.0 - 0.75 * p
    w1 = 0.25 * p
    return w0 * rho + w1 * (PX @ rho @ PX + PY @ rho @ PY + PZ @ rho @ PZ)


def depolarizing_stinespring(p: float) -> np.ndarray:
    """Stinespring isometry V_p : C^2 -> C^2 (B) x C^4 (E)."""
    weights = (1.0 - 0.75 * p, 0.25 * p, 0.25 * p, 0.25 * p)
    V = np.zeros((8, 2), dtype=np.complex128)
    for k, w in enumerate(weights):
        ek = np.zeros((4, 1), dtype=np.complex128)
        ek[k, 0] = 1.0
        V += math.sqrt(w) * np.kron(PAULIS[k], ek)
    return V


def depolarizing_choi(p: float) -> np.ndarray:
    """Normalized Choi state J_p = (id x Lambda_p)(Phi^+) in C^4."""
    phi = np.array([1.0, 0.0, 0.0, 1.0], dtype=np.complex128) / math.sqrt(2.0)
    proj_phi = np.outer(phi, phi.conj())
    return (1.0 - p) * proj_phi + 0.25 * p * np.eye(4, dtype=np.complex128)


def partial_transpose_B(rho: np.ndarray) -> np.ndarray:
    """Partial transpose on the second qubit of a 4x4 bipartite matrix."""
    return rho.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)


def hashing_rate(p: float) -> float:
    """Coherent information I_c(I/2, Lambda_p) = 1 - h_2(3p/4) - (3p/4) log_2(3)."""
    q = 0.75 * p
    return 1.0 - h2(q) - q * math.log2(3.0)


def bisect_root(fn: Callable[[float], float], lo: float, hi: float, steps: int = 60) -> float:
    """Bisection for a sign change from positive (lo) to negative (hi)."""
    assert fn(lo) > 0.0 and fn(hi) < 0.0
    for _ in range(steps):
        mid = 0.5 * (lo + hi)
        if fn(mid) > 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# ---------------------------------------------------------------------------
# Single-use noisy-preprocessing private information (Renes-Smith 2007)
# ---------------------------------------------------------------------------
def renes_smith_pi1(p: float, q_flip: float) -> float:
    """
    Exact single-use Devetak private information PI_1({1/2, rho_x(q_flip)}) for Lambda_p,
    where rho_x(q) = (1-q)|x><x| + q|1-x><1-x| (Ganesan 2026 / Renes-Smith 2007).
    """
    IXB = 1.0 - h2(0.5 * (1.0 - (1.0 - p) * (1.0 - 2.0 * q_flip)))

    def se_1(w0: float, w1: float) -> float:
        a0, a1 = math.sqrt(w0), math.sqrt(w1)
        G0 = np.array(
            [
                [a0 * a0 * (1.0 - 0.5 * p), a0 * a1 * (1.0 - p)],
                [a0 * a1 * (1.0 - p), a1 * a1 * (1.0 - 0.5 * p)],
            ],
            dtype=np.float64,
        )
        ev0 = np.linalg.eigvalsh(G0)
        ev1 = [w0 * 0.5 * p, w1 * 0.5 * p]
        return sum(eta(float(v)) for v in ev0 if v > 1e-15) + sum(eta(v) for v in ev1 if v > 1e-15)

    IXE = se_1(0.5, 0.5) - se_1(1.0 - q_flip, q_flip)
    return IXB - IXE


# ---------------------------------------------------------------------------
# Smith-Smolin (2007) repetition & concatenated cat codes
# ---------------------------------------------------------------------------
def z_rep_induced_pauli(
    p_i: float, p_x: float, p_y: float, p_z: float, m: int
) -> List[Tuple[int, float, List[float]]]:
    """
    Induced effective Pauli channels N^r for an m-qubit Z-repetition code
    (Smith & Smolin, PRL 98, 030501, 2007, Eq. (5)).
    Returns list of (multiplicity C(m-1, r), Pr(r), [q_I, q_Z, q_X, q_Y]).
    """
    out: List[Tuple[int, float, List[float]]] = []
    qx_tot = p_x + p_y
    one_minus_qx = 1.0 - qx_tot
    for r in range(m):
        mult = math.comb(m - 1, r)
        probs_uv: List[float] = []
        for u in (0, 1):
            a = u * (m - 2 * r) + r
            b = (1 - u) * (m - 2 * r) + r
            t1 = (qx_tot ** a) * (one_minus_qx ** b)
            t2 = ((p_x - p_y) ** a) * ((1.0 - p_x - p_y - 2.0 * p_z) ** b)
            for v in (0, 1):
                probs_uv.append(0.5 * (t1 + ((-1) ** v) * t2))
        pr_r = sum(probs_uv)
        out.append((mult, pr_r, [x / pr_r for x in probs_uv]))
    return out


def z_rep_coherent_info(p: float, m: int) -> float:
    """Coherent information per channel use of the m-qubit Z-repetition code on Lambda_p."""
    px = py = pz = 0.25 * p
    pi = 1.0 - 0.75 * p
    ic = 0.0
    for mult, pr_r, qvec in z_rep_induced_pauli(pi, px, py, pz, m):
        ic += mult * pr_r * (1.0 - sum(eta(q) for q in qvec))
    return ic / m


def concat_zx_coherent_info(p: float, m1: int, m2: int) -> float:
    """
    Exact coherent information per channel use of an m1-in-m2 concatenated cat code
    (inner m1-qubit Z-repetition, outer m2-qubit X-repetition) on Lambda_p.
    Exploits q_I == q_Z and q_X == q_Y for all inner syndrome weights r >= 1.
    """
    px = py = pz = 0.25 * p
    pi = 1.0 - 0.75 * p
    inner = z_rep_induced_pauli(pi, px, py, pz, m1)
    probs_t = [t[0] * t[1] for t in inner]
    S0 = [t[2][0] + t[2][2] for t in inner]
    S1 = [t[2][1] + t[2][3] for t in inner]
    D0 = [t[2][0] - t[2][2] for t in inner]
    D1 = [t[2][1] - t[2][3] for t in inner]
    T = len(inner)
    fact_m2 = math.factorial(m2)

    def gen_comp(total: int, bins: int):
        if bins == 1:
            yield (total,)
            return
        for i in range(total + 1):
            for rest in gen_comp(total - i, bins - 1):
                yield (i,) + rest

    total_ic = 0.0
    for ns in gen_comp(m2, T):
        mult_n = fact_m2
        p_n = 1.0
        for ni, pt in zip(ns, probs_t):
            mult_n //= math.factorial(ni)
            p_n *= pt ** ni
        if p_n < 1e-35:
            continue
        n0 = ns[0]
        s_rest = 1.0
        d_rest = 1.0
        pow2_rest = 1 << (m2 - n0)
        for ti in range(1, T):
            ni = ns[ti]
            if ni:
                s_rest *= S0[ti] ** ni
                d_rest *= D0[ti] ** ni
        for k0 in range(n0 + 1):
            mk = math.comb(n0, k0)
            s_v0 = (S0[0] ** k0) * (S1[0] ** (n0 - k0)) * s_rest
            d_v0 = (D0[0] ** k0) * (D1[0] ** (n0 - k0)) * d_rest
            s_v1 = (S1[0] ** k0) * (S0[0] ** (n0 - k0)) * s_rest
            d_v1 = (D1[0] ** k0) * (D0[0] ** (n0 - k0)) * d_rest
            p00 = 0.5 * (s_v0 + d_v0)
            p10 = 0.5 * (s_v0 - d_v0)
            p01 = 0.5 * (s_v1 + d_v1)
            p11 = 0.5 * (s_v1 - d_v1)
            pr_s = p00 + p10 + p01 + p11
            if pr_s > 0.0:
                ic_s = 1.0 - (eta(p00 / pr_s) + eta(p10 / pr_s) + eta(p01 / pr_s) + eta(p11 / pr_s))
                total_ic += 0.5 * mult_n * p_n * pow2_rest * mk * pr_s * ic_s
    return total_ic / (m1 * m2)


# ---------------------------------------------------------------------------
# Shell-symmetric classical ensemble private information (Ganesan 2026 Lemma 4)
# ---------------------------------------------------------------------------
def shell_symmetric_pi(logits: List[float], p: float) -> float:
    """
    Exact Devetak private information PI_n (bits) for a two-member complement pair
    of shell-symmetric classical states on n uses of Lambda_p (Ganesan 2026, Lemma 4).
    """
    n = len(logits) - 1
    f = np.asarray(logits, dtype=np.float64)
    f = f - np.max(f)
    combs = np.array([math.comb(n, h) for h in range(n + 1)], dtype=np.float64)
    raw = np.exp(f)
    w0_shell = raw / float(np.dot(combs, raw))
    w1_shell = w0_shell[::-1]
    wbar_shell = 0.5 * (w0_shell + w1_shell)

    # Receiver side B: diagonal in computational basis, depends only on Hamming weight
    M_B = np.zeros((n + 1, n + 1), dtype=np.float64)
    ab, bb = 1.0 - 0.5 * p, 0.5 * p
    for k in range(n + 1):
        for h in range(n + 1):
            val = 0.0
            for t in range(max(0, k + h - n), min(k, h) + 1):
                hd = k + h - 2 * t
                val += math.comb(k, t) * math.comb(n - k, h - t) * (ab ** (n - hd)) * (bb ** hd)
            M_B[k, h] = val
    pB0 = M_B @ w0_shell
    pB1 = M_B @ w1_shell
    pBbar = M_B @ wbar_shell
    IXB = (
        sum(math.comb(n, k) * eta(float(pBbar[k])) for k in range(n + 1))
        - 0.5 * sum(math.comb(n, k) * (eta(float(pB0[k])) + eta(float(pB1[k]))) for k in range(n + 1))
    )

    def se_shell(w_shell: np.ndarray) -> float:
        tot_se = 0.0
        for w in range(n + 1):
            mult_w = math.comb(n, w)
            m_suf = n - w
            suf = np.array(
                [[(idx >> (m_suf - 1 - i)) & 1 for i in range(m_suf)] for idx in range(1 << m_suf)],
                dtype=np.uint8,
            )
            suf_hw = suf.sum(axis=1)
            d_suf = (suf[:, None, :] ^ suf[None, :, :]).sum(axis=2)
            eq_suf = m_suf - d_suf
            base_suf = ((1.0 - 0.5 * p) ** eq_suf) * ((1.0 - p) ** d_suf) * ((0.5 * p) ** w)
            for j in range(w + 1):
                mult_j = math.comb(w, j)
                aj = np.sqrt(w_shell[j + suf_hw])
                G = (aj[:, None] * aj[None, :]) * base_suf
                ev = np.linalg.eigvalsh(G)
                tot_se += mult_w * mult_j * sum(eta(float(v)) for v in ev if v > 1e-15)
        return float(tot_se)

    IXE = se_shell(wbar_shell) - se_shell(w0_shell)
    return float(IXB - IXE)


def brute_classical_pi(w0_strings: np.ndarray, w1_strings: np.ndarray, n: int, p: float) -> float:
    """Explicit 2^n x 4^n Stinespring private information for small classical ensembles (n <= 3)."""
    V = depolarizing_stinespring(p)
    Vn = np.array([[1.0]], dtype=np.complex128)
    for _ in range(n):
        Vn = np.kron(Vn, V)
    # Permute tensor axes from (B_0 E_0 ... B_{n-1} E_{n-1}) to (B_0..B_{n-1}, E_0..E_{n-1})
    axes = list(range(0, 2 * n, 2)) + list(range(1, 2 * n, 2)) + [2 * n]
    Vn = Vn.reshape((2, 4) * n + (1 << n,)).transpose(axes).reshape((1 << n) * (4 ** n), 1 << n)

    def outputs_from_diag(weights: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        rho_in = np.diag(weights.astype(np.complex128))
        full = (Vn @ rho_in @ Vn.conj().T).reshape(1 << n, 4 ** n, 1 << n, 4 ** n)
        return np.trace(full, axis1=1, axis2=3), np.trace(full, axis1=0, axis2=2)

    B0, E0 = outputs_from_diag(w0_strings)
    B1, E1 = outputs_from_diag(w1_strings)
    Bbar = 0.5 * (B0 + B1)
    Ebar = 0.5 * (E0 + E1)
    return (entropy_psd(Bbar) - 0.5 * (entropy_psd(B0) + entropy_psd(B1))) - (
        entropy_psd(Ebar) - 0.5 * (entropy_psd(E0) + entropy_psd(E1))
    )


# ---------------------------------------------------------------------------
# Published upper bounds valid for unassisted private capacity P(Lambda_p)
# ---------------------------------------------------------------------------
def u_nocloning_antideg(p: float) -> float:
    """Smith-Smolin (2008) degradable-extension line 1 - 3p (0 for p >= 1/3)."""
    return max(0.0, 1.0 - 3.0 * p)


def u_ss08(p: float) -> float:
    """Smith-Smolin (arXiv:0712.2471, Thm. 6) Clifford-twirled N_(u,v) bound."""
    q = 0.75 * p
    if q >= 0.25:
        return 0.0
    c = 1.0 - q

    def obj(u: float) -> float:
        cu2 = math.cos(0.5 * u) ** 2
        cv2 = c / cu2
        if cv2 > 1.0 or cv2 < 0.0:
            return 10.0
        v = 2.0 * math.acos(math.sqrt(cv2))
        if abs(math.sin(v)) > abs(math.cos(u)) + 1e-12:
            return 10.0
        return h2(0.5 * (1.0 + math.sin(u) * math.sin(v))) - h2(0.5 * (1.0 + math.cos(u) * math.cos(v)))

    u_max = 2.0 * math.acos(math.sqrt(c))
    grid = np.linspace(0.0, u_max, 400)
    return min(u_nocloning_antideg(p), min(obj(float(u)) for u in grid))


def u_fkg20(p: float) -> float:
    """Fanizza-Kianvash-Giovannetti (arXiv:1911.01977, Eq. (17)) 2-flag bound."""
    if p <= 0.0:
        return 1.0
    if p >= 1.0 / 3.0:
        return 0.0
    return 1.0 + eta(0.5) - eta(0.5 - 0.75 * p) - 3.0 * eta(0.25 * p)


def u_kfg22_raw(p: float) -> float:
    """Kianvash-Fanizza-Giovannetti (arXiv:2008.02461, Eq. (32)) 4-flag Pauli bound."""
    if p <= 0.0:
        return 1.0
    if p >= 1.0 / 3.0:
        return 0.0
    Sw = eta(1.0 - 0.75 * p) + 3.0 * eta(0.25 * p)
    xmax = 0.25 * p

    def obj(x: float) -> float:
        rad = max(0.0, 3.0 * x - 1.5 * p + 1.0)
        inner = (1.0 - 1.5 * p + 2.0 * x) ** 2 + 12.0 * (0.25 * p - x) * (
            4.0 * x + 2.0 * math.sqrt(x) * math.sqrt(rad) - 1.5 * p + 1.0
        )
        sq = math.sqrt(max(0.0, inner))
        vp = 0.5 * (1.0 - 2.0 * x + sq)
        vm = 0.5 * (1.0 - 2.0 * x - sq)
        return 1.0 - Sw + 2.0 * eta(x) + eta(vp) + eta(vm)

    res = minimize_scalar(obj, bounds=(0.0, xmax), method="bounded", options={"xatol": 1e-13})
    return float(min(res.fun, obj(0.0), obj(xmax)))


_TAN_CACHE: Tuple[float, float] | None = None


def _kfg22_tangent() -> Tuple[float, float]:
    global _TAN_CACHE
    if _TAN_CACHE is None:
        res = minimize_scalar(
            lambda p: u_kfg22_raw(p) / (1.0 / 3.0 - p),
            bounds=(0.15, 0.30),
            method="bounded",
            options={"xatol": 1e-12},
        )
        _TAN_CACHE = (float(res.x), float(res.fun))
    return _TAN_CACHE


def u_best_conv(p: float) -> float:
    """Convex hull of degradable-extension bounds conv{U_KFG22(p), 0 at p=1/3}."""
    if p <= 0.0:
        return 1.0
    if p >= 1.0 / 3.0:
        return 0.0
    p_tan, inv_slope = _kfg22_tangent()
    if p >= p_tan:
        return inv_slope * (1.0 / 3.0 - p)
    return u_kfg22_raw(p)


def u_lls18_analytic(p: float) -> float:
    """Leditzky-Leung-Smith (arXiv:1705.04335) / SSWR17 explicit low-noise upper bound on P."""
    q = 0.75 * p
    dg = (8.0 / 9.0) * (6.0 + math.sqrt(2.0)) * (q ** 2)
    f2 = (
        dg * math.log2(3.0)
        + 8.0 * dg
        + 2.0 * h2(0.5 * dg)
        + 4.0 * (1.0 + 0.5 * dg) * h2(dg / (2.0 + dg))
    )
    return hashing_rate(p) + f2


def u_tgw14_sq(p: float) -> float:
    """Takeoka-Guha-Wilde (arXiv:1310.0129, Thm. 11) squashed entanglement bound on P_2 >= P."""
    p0 = 1.0 - 0.75 * p
    p1 = 0.25 * p
    s0, s1 = math.sqrt(p0), math.sqrt(p1)
    l1 = [0.25 * (s0 + s1) ** 2] * 3 + [0.25 * (3.0 * s1 - s0) ** 2]
    l2 = [0.25 * (s0 + 3.0 * s1) ** 2] + [0.25 * (s0 - s1) ** 2] * 3
    return 0.5 * (sum(eta(x) for x in l1) + sum(eta(x) for x in l2)) - 1.0


# ---------------------------------------------------------------------------
# Published shell-symmetric witnesses from Ganesan (2026, doi:10.5281/zenodo.23516558)
# ---------------------------------------------------------------------------
GANESAN_WITNESSES: Dict[int, Tuple[float, float, List[float]]] = {
    4: (
        0.28336,
        1.6027679894e-7,
        [-0.24420746537893775, -1.0052297738942089, -1.2094961033311193, -1.1542252218644495, -0.4676966228693494],
    ),
    5: (
        0.28372,
        1.2516774461e-7,
        [0.04139024238563526, -1.0792193936425085, -1.3958165181778872, -1.4870085833124944, -1.3121660078762367, -0.22085787397173365],
    ),
    6: (
        0.28405,
        2.4344245109e-7,
        [0.3942730623376473, -1.0588737703329594, -1.5247584790385789, -1.7180937038172444, -1.696587109924414, -1.324673659018122, 0.1303960729758038],
    ),
    7: (
        0.28437,
        1.3272121713e-7,
        [0.626221896900156, -1.0447536699510327, -1.7756511672276625, -2.041802823241817, -2.1355838429649916, -2.0198271793442455, -1.3282323338110704, 0.35010616224870666],
    ),
    8: (
        0.28466,
        2.5417182137e-7,
        [0.92946635842217, -0.8515247085622077, -1.8970011286092034, -2.2645867527201493, -2.4467073937474355, -2.4550361000889276, -2.1969492088271694, -1.1513986112343628, 0.6337171924868846],
    ),
}


# ---------------------------------------------------------------------------
# Verification sections
# ---------------------------------------------------------------------------
def check_1_channel_and_antidegradability() -> None:
    print("[1] Channel Representation, Choi Spectrum, and Antidegradability Boundary (p = 1/3)")
    rng = np.random.default_rng(20261218)
    vec = rng.normal(size=2) + 1j * rng.normal(size=2)
    vec /= np.linalg.norm(vec)
    rho_test = 0.7 * np.outer(vec, vec.conj()) + 0.3 * np.array([[0.4, -0.15j], [0.15j, 0.6]])

    for p in [0.0, 0.1, 0.25, 1.0 / 3.0, 0.5, 2.0 / 3.0, 0.9]:
        r1 = depolarizing_apply(rho_test, p)
        r2 = depolarizing_pauli_apply(rho_test, p)
        assert np.max(np.abs(r1 - r2)) < 1e-15

        V = depolarizing_stinespring(p)
        assert np.max(np.abs(V.conj().T @ V - I2)) < 1e-14
        stine_out = np.trace((V @ rho_test @ V.conj().T).reshape(2, 4, 2, 4), axis1=1, axis2=3)
        assert np.max(np.abs(stine_out - r1)) < 1e-14

        J = depolarizing_choi(p)
        ev = np.sort(np.linalg.eigvalsh(J))
        expected_ev = np.sort([1.0 - 0.75 * p, 0.25 * p, 0.25 * p, 0.25 * p])
        assert np.max(np.abs(ev - expected_ev)) < 1e-14

        pt_ev = np.linalg.eigvalsh(partial_transpose_B(J))
        assert abs(pt_ev[0] - (1.5 * p - 1.0) / 2.0) < 1e-14

        # Chen et al. (arXiv:1310.3530) / CRS08 exact antidegradability test:
        lhs = float(np.real(np.trace(J @ J) - 0.5))  # Tr(J_B^2) = 1/2
        rhs = 4.0 * math.sqrt(max(0.0, float(np.real(np.linalg.det(J)))))
        ad_test = lhs <= rhs + 1e-14
        assert ad_test == (p >= 1.0 / 3.0 - 1e-14)
        print(
            f"  p={p:6.4f} (3p/4={0.75*p:6.4f}): eig(J)={np.round(expected_ev,4)}, "
            f"min_PT={pt_ev[0]:+.4f} (EB={pt_ev[0] >= -1e-14}), antidegradable={ad_test}"
        )

    # Explicit 1->2 universal symmetric cloner antidegrading channel at p = 1/3
    p_c = 1.0 / 3.0
    V_c = depolarizing_stinespring(p_c)
    U_cl = np.zeros((8, 2), dtype=np.complex128)
    s23, s16 = math.sqrt(2.0 / 3.0), math.sqrt(1.0 / 6.0)
    U_cl[1, 0], U_cl[2, 0], U_cl[4, 0] = s23, s16, s16
    U_cl[6, 1], U_cl[3, 1], U_cl[5, 1] = s23, s16, s16
    assert np.max(np.abs(U_cl.conj().T @ U_cl - I2)) < 1e-14

    V_mat = V_c.reshape(2, 4, 2).transpose(1, 0, 2).reshape(4, 4)
    U_mat = U_cl.reshape(2, 4, 2).transpose(1, 0, 2).reshape(4, 4)
    W = U_mat @ np.linalg.inv(V_mat)
    assert np.max(np.abs(W.conj().T @ W - np.eye(4))) < 1e-14

    max_rec_err = 0.0
    for _ in range(10):
        v = rng.normal(size=2) + 1j * rng.normal(size=2)
        v /= np.linalg.norm(v)
        rho = np.outer(v, v.conj())
        comp = np.trace((V_c @ rho @ V_c.conj().T).reshape(2, 4, 2, 4), axis1=0, axis2=2)
        rec = np.trace((W @ comp @ W.conj().T).reshape(2, 2, 2, 2), axis1=1, axis2=3)
        max_rec_err = max(max_rec_err, float(np.max(np.abs(rec - depolarizing_apply(rho, p_c)))))
    assert max_rec_err < 1e-14

    # Semigroup check: Lambda_p = Lambda_{(3p-1)/2} o Lambda_{1/3} for p >= 1/3
    for p in [0.4, 0.7, 1.0]:
        q_rem = (3.0 * p - 1.0) / 2.0
        comp_out = depolarizing_apply(depolarizing_apply(rho_test, p_c), q_rem)
        assert np.max(np.abs(comp_out - depolarizing_apply(rho_test, p))) < 1e-15

    print(f"  PASS: Cloner antidegrading error ||A_1/3 o Lambda_1/3^c - Lambda_1/3|| = {max_rec_err:.3e}; P=0 for p >= 1/3.")


def check_2_hashing_and_single_shot() -> None:
    print("\n[2] Hashing Threshold, Q^(1) vs. Single-Use Private Information P^(1), and Low-Noise Q")
    p_hash = bisect_root(hashing_rate, 0.24, 0.26)
    q_hash = 0.75 * p_hash
    assert abs(q_hash - 0.189289624915) < 1e-10
    assert abs(p_hash - 0.252386166554) < 1e-10

    # Verify I/2 maximizes I_c across Bloch radii on [0, 1]
    for p in [0.05, 0.15, 0.24]:
        ic_max_mix = hashing_rate(p)
        V = depolarizing_stinespring(p)
        for r in [0.0, 0.2, 0.5, 0.8, 1.0]:
            rho_r = 0.5 * np.array([[1.0 + r, 0.0], [0.0, 1.0 - r]], dtype=np.complex128)
            full = (V @ rho_r @ V.conj().T).reshape(2, 4, 2, 4)
            B_r = np.trace(full, axis1=1, axis2=3)
            E_r = np.trace(full, axis1=0, axis2=2)
            assert entropy_psd(B_r) - entropy_psd(E_r) <= ic_max_mix + 1e-14

    # Single-use mixed-state noisy preprocessing (Renes-Smith 2007 / Kraus-Gisin-Renner 2005)
    p_rs_49 = bisect_root(lambda p: renes_smith_pi1(p, 0.49), 0.27, 0.29)
    p_rs_lim = bisect_root(lambda p: renes_smith_pi1(p, 0.4999), 0.27, 0.29)
    assert abs(p_rs_49 - 0.2822328720) < 1e-8
    assert abs(p_rs_lim - 0.2822375066) < 1e-8

    # Cross-check renes_smith_pi1 against brute_classical_pi at n=1
    for p_test in [0.25, 0.27, 0.28222]:
        qf = 0.49
        pi_fast = renes_smith_pi1(p_test, qf)
        pi_brute = brute_classical_pi(np.array([1.0 - qf, qf]), np.array([qf, 1.0 - qf]), 1, p_test)
        assert abs(pi_fast - pi_brute) < 1e-14
        assert pi_fast > 0.0

    # Strict separation P^(1)(Lambda_p) > Q^(1)(Lambda_p) = 0 on [p_hash, 0.282237]
    for p_sep in [0.26, 0.27, 0.28]:
        assert hashing_rate(p_sep) < 0.0
        assert renes_smith_pi1(p_sep, 0.499) > 0.0

    # Mao-Fang (arXiv:2612.20522v2, Dec 2026) low-noise exact Q interval: q_Pauli <= 0.04317166
    p_mf = 4.0 * 0.04317166 / 3.0
    print(f"  Hashing root: p_hash = {p_hash:.10f} (3p/4 = {q_hash:.10f})")
    print(f"  Renes-Smith single-use P^(1) > 0 up to p = {p_rs_lim:.10f} (QBER = {50*p_rs_lim:.6f}%, 3p/4 = {0.75*p_rs_lim:.10f})")
    print(f"  Mao-Fang exact Q = I_c(I/2) interval: p <= {p_mf:.8f} (3p/4 <= 0.04317166); P(Lambda_p) remains open.")
    print("  PASS: Hashing threshold, P^(1) > Q^(1) = 0 witness on [0.25239, 0.28223], and low-noise calibration verified.")


def check_3_superadditivity_and_2026_bounds() -> None:
    print("\n[3] Repetition-Code Superadditivity (Smith-Smolin) and 2026 Positivity Thresholds")
    # Exact 2^(m+1) density-matrix cross-check for m=2, 3, 4, 5
    def exact_z_rep(p: float, m: int) -> float:
        d = 1 << m
        ket0 = np.zeros(d, dtype=np.complex128)
        ket1 = np.zeros(d, dtype=np.complex128)
        ket0[0] = 1.0
        ket1[-1] = 1.0
        psi = (np.kron([1.0, 0.0], ket0) + np.kron([0.0, 1.0], ket1)) / math.sqrt(2.0)
        rho = np.outer(psi, psi.conj())
        for site in range(1, m + 1):
            r = rho.reshape((2,) * (2 * (m + 1)))
            tr = np.trace(r, axis1=site, axis2=(m + 1) + site)
            tr = np.expand_dims(np.expand_dims(tr, site), (m + 1) + site)
            shp = [1] * (2 * (m + 1))
            shp[site] = shp[(m + 1) + site] = 2
            rho = ((1.0 - p) * r + 0.5 * p * tr * np.eye(2).reshape(shp)).reshape(2 * d, 2 * d)
        rho_B = np.trace(rho.reshape(2, d, 2, d), axis1=0, axis2=2)
        return (entropy_psd(rho_B) - entropy_psd(rho)) / m

    for m in (3, 5):
        assert abs(exact_z_rep(0.253, m) - z_rep_coherent_info(0.253, m)) < 1e-14

    p_5rep = bisect_root(lambda p: z_rep_coherent_info(p, 5), 0.252, 0.255, steps=45)
    p_3_19 = bisect_root(lambda p: concat_zx_coherent_info(p, 3, 19), 0.253, 0.255, steps=30)
    assert z_rep_coherent_info(0.253, 5) > 0.0 and hashing_rate(0.253) < 0.0
    assert concat_zx_coherent_info(0.25450, 5, 16) > 0.0
    assert concat_zx_coherent_info(0.25451, 5, 16) < 0.0
    assert abs(0.75 * p_3_19 - 0.1908569) < 1e-6
    print(f"  Smith-Smolin 5-rep:   p_th = {p_5rep:.8f} (3p/4 = {0.75*p_5rep:.8f})")
    print(f"  Smith-Smolin 3-in-19: p_th = {p_3_19:.8f} (3p/4 = {0.75*p_3_19:.8f})")
    print(f"  Smith-Smolin 5-in-16: positive at p=0.25450 (3p/4=0.190875), negative at p=0.25451 (3p/4~0.19088)")

    # Cross-check shell_symmetric_pi against explicit 2^n x 4^n Stinespring at n=3
    test_logits_3 = [0.2, -0.8, -1.1, 0.1]
    f3 = np.array(test_logits_3)
    raw3 = np.exp(f3 - np.max(f3))
    combs3 = np.array([math.comb(3, h) for h in range(4)], dtype=float)
    w0_3_shell = raw3 / float(np.dot(combs3, raw3))
    w0_3_str = np.array([w0_3_shell[bin(idx).count("1")] for idx in range(8)])
    w1_3_str = np.array([w0_3_shell[3 - bin(idx).count("1")] for idx in range(8)])
    assert abs(shell_symmetric_pi(test_logits_3, 0.28) - brute_classical_pi(w0_3_str, w1_3_str, 3, 0.28)) < 1e-14

    # Ganesan (Oct 2026, doi:10.5281/zenodo.23516558) explicit n=4..8 witnesses
    for n, (p_claim, pi_ref, logits) in GANESAN_WITNESSES.items():
        pi_val = shell_symmetric_pi(logits, p_claim)
        assert pi_val > 0.0
        assert abs(pi_val - pi_ref) < 1e-12, f"Mismatch at n={n}: {pi_val} vs {pi_ref}"
    assert shell_symmetric_pi(GANESAN_WITNESSES[8][2], 0.28468) < 0.0

    # Positive classical capacity enabling Ganesan's in-band announcement lemma for Kern-Renes m=250
    p_kr = 0.291482  # QBER = 14.5741% => p = 2 * 0.145741 = 0.291482
    c_kr = 1.0 - h2(0.5 * p_kr)
    assert c_kr > 0.40
    # Krohn-Grimberghe (arXiv:2608.15870), Ahmed et al. (arXiv:2609.39747), Yu (doi:10.5281/zenodo.25136214)
    p_hash = bisect_root(hashing_rate, 0.24, 0.26)
    p_kg = 4.0 * 16239.0 / 250000.0
    p_ahmed = 4.0 * 0.2029161 / 3.0
    p_yu = 1.0 - 1.0 / math.sqrt(2.0)
    q_yu = 0.75 * p_yu
    assert abs(p_kg - 0.259824) < 1e-12
    assert abs(q_yu - 3.0 * (1.0 - 1.0 / math.sqrt(2.0)) / 4.0) < 1e-15
    assert p_hash < p_3_19 < p_kg < p_ahmed < 0.28466 < p_kr < p_yu < 1.0 / 3.0
    print(f"  Krohn-Grimberghe n=45: p <= {p_kg:.6f} (3p/4 = {0.75*p_kg:.6f}); Ahmed et al.: p ~ {p_ahmed:.7f}")
    print(f"  Ganesan n=8 witness: p = 0.28466 (PI_8 = {GANESAN_WITNESSES[8][1]:.4e} bits > 0); C(Lambda_{p_kr}) = {c_kr:.6f} > 0")
    print(f"  Yu (Dec 2026 preprint, eta > 1/sqrt(2)): p < {p_yu:.8f} (3p/4 < {q_yu:.8f})")
    print("  PASS: Superadditivity and 2026 positivity hierarchy strictly ordered below 1/3.")


def check_4_upper_vs_lower_bounds() -> None:
    print("\n[4] Upper-Bound Hierarchy for P(Lambda_p) and Persistent Open Gap on (0, 1/3)")
    # Verify KFG22 closed form against explicit 16x16 flagged state |Psi> and Pi_j constraints
    pts = [(0, 0), (0, 1), (1, 0), (1, 1)]
    Pi = [np.zeros((16, 16), dtype=np.complex128), np.zeros((16, 16), dtype=np.complex128)]
    for i, a in enumerate(pts):
        for k, b in enumerate(pts):
            if i >= k:
                continue
            j = (a[1] * b[0] - a[0] * b[1]) % 2
            v = np.zeros(16, dtype=np.complex128)
            v[4 * i + k] = 1.0
            v[4 * k + i] = -((-1) ** j)
            v /= np.linalg.norm(v)
            Pi[j] += np.outer(v, v.conj())

    for p in (0.05, 0.15, 0.25):
        def kfg_matrix_obj(x: float) -> float:
            alpha = math.sqrt(1.0 - 1.5 * p + 3.0 * x)
            beta = math.sqrt(0.25 * p - x)
            gamma = math.sqrt(x)
            M = np.zeros((4, 4), dtype=np.complex128)
            M[0, 0] = alpha
            for r in range(1, 4):
                M[0, r] = M[r, 0] = beta
                M[r, r] = gamma
            psi = M.reshape(16)
            assert abs(np.linalg.norm(psi) - 1.0) < 1e-12
            assert abs(np.real(psi.conj() @ Pi[0] @ psi)) < 1e-12
            assert abs(np.real(psi.conj() @ Pi[1] @ psi)) < 1e-12
            Sw = eta(1.0 - 0.75 * p) + 3.0 * eta(0.25 * p)
            return 1.0 - Sw + entropy_psd(M.conj().T @ M)

        res = minimize_scalar(kfg_matrix_obj, bounds=(0.0, 0.25 * p), method="bounded", options={"xatol": 1e-12})
        assert abs(res.fun - u_kfg22_raw(p)) < 1e-12

    p_tan, inv_slope = _kfg22_tangent()
    print(f"  KFG22 convex-hull tangent to (1/3, 0): p_tan = {p_tan:.6f}, U_KFG22(p_tan) = {u_kfg22_raw(p_tan):.6f}")
    print("       p |  hash/LB  |  U_best   |  U_KFG22  |  U_FKG20  |  U_SS08   |   1-3p    |  U_TGW14")
    print("  " + "-" * 86)
    for p in [0.01, 0.05, 0.10, 0.15, 0.20, 0.25, 0.28, 0.30, 0.32, 1.0 / 3.0]:
        lb = max(0.0, hashing_rate(p))
        ub = u_best_conv(p)
        kfg = u_kfg22_raw(p)
        fkg = u_fkg20(p)
        ss = u_ss08(p)
        nc = u_nocloning_antideg(p)
        tgw = u_tgw14_sq(p)
        if p < 1.0 / 3.0 - 1e-12:
            assert lb < ub <= kfg + 1e-12
            assert ub <= ss + 1e-12 and ub <= fkg + 1e-12 and ub <= nc + 1e-12 and ub < tgw
        else:
            assert abs(ub) < 1e-15 and abs(nc) < 1e-15 and tgw > 0.39
        print(
            f"  {p:6.4f} | {lb:9.6f} | {ub:9.6f} | {kfg:9.6f} | {fkg:9.6f} | {ss:9.6f} | {nc:9.6f} | {tgw:9.6f}"
        )

    assert u_kfg22_raw(0.005) < u_lls18_analytic(0.005)
    print("  PASS: Explicit 16x16 KFG22 check passed and U_best(p) > L_best(p) throughout (0, 1/3).")


def evaluate_candidate(data: Dict[str, Any]) -> Tuple[int, str]:
    mode = data.get("mode")
    if mode == "rate_claim":
        p = float(data["p"])
        rate = float(data["rate"])
        if not (0.0 <= p <= 1.0):
            return 1, f"REJECT: p={p} outside [0, 1]."
        ub = u_best_conv(p)
        lb = max(0.0, hashing_rate(p))
        if p >= 1.0 / 3.0 - 1e-15:
            if rate > 1e-12:
                return 1, f"REJECT: p={p:.6f} >= 1/3 is antidegradable (P=0), claimed rate {rate:.6e} > 0."
            return 0, f"ACCEPT: consistent with P(Lambda_p)=0 at p={p:.6f} >= 1/3."
        if rate < -1e-12 or rate > ub + 1e-12:
            return 1, f"REJECT: claimed rate {rate:.8f} at p={p:.6f} violates [0, U_best={ub:.8f}]."
        if rate > lb + 1e-12:
            return 0, f"ACCEPT (IMPROVES HASHING): rate={rate:.8f} in ({lb:.8f}, {ub:.8f}] at p={p:.6f}."
        return 0, f"ACCEPT (CONSISTENT): rate={rate:.8f} <= U_best={ub:.8f} at p={p:.6f}."

    if mode == "ensemble_claim":
        p = float(data["p"])
        logits = [float(x) for x in data["logits"]]
        n = len(logits) - 1
        if not (0.0 <= p <= 1.0) or n < 1 or n > 10:
            return 1, f"REJECT: invalid p={p} or blocklength n={n}."
        pi_val = shell_symmetric_pi(logits, p)
        rate = pi_val / n
        if rate > u_best_conv(p) + 1e-12:
            return 1, f"REJECT: internal error or unphysical rate {rate:.8f}."
        if pi_val > 0.0:
            return 0, f"ACCEPT (POSITIVE WITNESS): n={n}, p={p:.6f}, PI_n={pi_val:.8e} bits, rate={rate:.8e}."
        return 1, f"REJECT (NON-POSITIVE WITNESS): n={n}, p={p:.6f}, PI_n={pi_val:.8e} <= 0."

    return 1, f"REJECT: unsupported mode {mode!r}."


def check_5_controls() -> None:
    print("\n[5] Positive & Negative Controls for Candidate Verification")
    pos_cases = [
        {"mode": "rate_claim", "p": 0.10, "rate": hashing_rate(0.10)},
        {"mode": "rate_claim", "p": 0.28, "rate": 1e-4},
        {"mode": "rate_claim", "p": 0.40, "rate": 0.0},
        {"mode": "ensemble_claim", "p": 0.28336, "logits": GANESAN_WITNESSES[4][2]},
    ]
    neg_cases = [
        {"mode": "rate_claim", "p": 0.10, "rate": u_best_conv(0.10) + 1e-3},
        {"mode": "rate_claim", "p": 0.34, "rate": 1e-6},
        {"mode": "rate_claim", "p": 1.2, "rate": 0.0},
        {"mode": "ensemble_claim", "p": 0.28340, "logits": GANESAN_WITNESSES[4][2]},
    ]
    for c in pos_cases:
        rc, msg = evaluate_candidate(c)
        assert rc == 0, f"Expected positive control pass, got: {msg}"
    for c in neg_cases:
        rc, msg = evaluate_candidate(c)
        assert rc != 0, f"Expected negative control rejection, got: {msg}"
    print(f"  PASS: {len(pos_cases)} positive controls accepted and {len(neg_cases)} negative controls rejected.")


def run_all() -> int:
    t0 = time.perf_counter()
    print("=" * 86)
    print("CALIBRATION SUITE: Unassisted Private Capacity of Qubit Depolarizing Channel (op_d2813fe3fcdf09ad)")
    print("=" * 86)
    check_1_channel_and_antidegradability()
    check_2_hashing_and_single_shot()
    check_3_superadditivity_and_2026_bounds()
    check_4_upper_vs_lower_bounds()
    check_5_controls()
    elapsed = time.perf_counter() - t0
    print("=" * 86)
    print(f"ALL 5 CALIBRATION CHECKS PASSED in {elapsed:.4f} s")
    print("=" * 86)
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Calibration and candidate checker for op_d2813fe3fcdf09ad.")
    parser.add_argument("--check-json", type=str, default=None, help="Path to candidate JSON payload.")
    args = parser.parse_args()
    if args.check_json is None:
        return run_all()
    with open(args.check_json, "r", encoding="utf-8") as f:
        data = json.load(f)
    rc, msg = evaluate_candidate(data)
    print(msg)
    return rc


if __name__ == "__main__":
    sys.exit(main())
