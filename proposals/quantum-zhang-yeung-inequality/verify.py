#!/usr/bin/env python3
"""
Verification, calibration, and candidate-checking suite for QIQCOP op_42d3766b44e3a89b:
"Quantum validity of the Zhang--Yeung inequality"

Self-tests (default `python3 -B verify.py`):
  1. Exact algebraic equivalence of the QIQCOP / Zhang-Yeung (1998) form
       Delta_ZY = I(A:B) + I(A:CD) + 3*I(C:D|A) + I(C:D|B) - 2*I(C:D) >= 0
     with the 11-term marginal-entropy expansion, the swapped Dougherty-Freiling-Zeger
     form, balancedness (modular invariance), the Ingleton + SSA identity, the exact
     pure-state identity Delta_ZY(psi_ABCD) = I(A:B|C)+I(A:C|B)+I(A:D|B)+2*I(C:D|A),
     and trivial-subsystem reductions to SSA.
  2. Known quantum-valid classes across all 24 party permutations:
     - Classical 4-variable distributions (including tight GHZ_4 classical bits).
     - Stabilizer states (Gross-Walter 2013; Linden-Matus-Ruskai-Winter 2013): GHZ_4,
       4-qubit linear cluster and ring graph states, and mixed stabilizer projections.
     - Symmetric / Dicke / W states (pure and depolarized W_4, D_4^2, GHZ_4).
     - Haar-random pure and mixed 4-party quantum states (qubit & (2,2,2,3) qudit).
     - Bosonic Gaussian covariance matrices (Rubboli et al. 2026 / Chan 2003) via
       exact symplectic eigenvalues and the bosonic entropy function g(nu - 1/2).
  3. Ingleton separation and 5-party vs 4-party distinction:
     - Classical 4-atom distribution violating Ingleton (< 0) while satisfying ZY (> 0).
     - NPT-entangled 4-qubit mixed state violating Ingleton (< 0) while satisfying ZY (> 0).
     - Dec 2026 5-party conditioned counterexamples (Sun arXiv:2612.03820 Remark 1;
       Fanizza arXiv:2612.06097 Thm 1.1 / Sec 3), verifying negative 5-party conditioned
       values while the unconditioned 4-party marginals satisfy Delta_ZY >= 0.
  4. Basic von Neumann cone Sigma_4 vs Delta_ZY >= 0 independence:
     - Complete 40-inequality H-representation of Sigma_4 (5-party elemental SSA).
     - LP minimization over Sigma_4 vs Sigma_4^pure, and verification that Bao-Cao-
       Walter-Wang (2015) Table 1 Family 7 (corrected S(CD)=4) and Family 8 lie in
       Sigma_4 yet violate Delta_ZY >= 0 under permutation (Delta_ZY = -2 < 0).
  5. Positive and negative controls for candidate checking (--check-json).

Candidate-checking mode:
  python3 -B verify.py --check-json candidate.json

Supported JSON schemas:
  - density_matrix: {"mode": "density_matrix", "dims": [dA,dB,dC,dD],
                     "rho_real": [[...]], "rho_imag": [[...]] (optional)}
  - pure_state:     {"mode": "pure_state", "dims": [dA,dB,dC,dD] or [dA,dB,dC,dD,dE],
                     "psi_real": [...], "psi_imag": [...] (optional)}
  - entropy_vector: {"mode": "entropy_vector", "S": {"A": ..., ..., "ABCD": ...}}
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from scipy.optimize import linprog

TOL = 1e-11
PARTIES = ("A", "B", "C", "D")

# Subset bitmasks for (A=1, B=2, C=4, D=8) -> indices 0..14 (mask 1..15)
MASK_NAMES: Dict[int, str] = {}
for _m in range(1, 16):
    MASK_NAMES[_m] = "".join(PARTIES[i] for i in range(4) if (_m >> i) & 1)
NAME_TO_MASK: Dict[str, int] = {v: k for k, v in MASK_NAMES.items()}

# Marginal entropy coefficients of:
# Delta_ZY = I(A:B) + I(A:CD) + 3*I(C:D|A) + I(C:D|B) - 2*I(C:D)
ZY_COEFFS: Dict[int, float] = {
    NAME_TO_MASK["A"]: -1.0,
    NAME_TO_MASK["C"]: -2.0,
    NAME_TO_MASK["D"]: -2.0,
    NAME_TO_MASK["AB"]: -1.0,
    NAME_TO_MASK["AC"]: 3.0,
    NAME_TO_MASK["AD"]: 3.0,
    NAME_TO_MASK["BC"]: 1.0,
    NAME_TO_MASK["BD"]: 1.0,
    NAME_TO_MASK["CD"]: 3.0,
    NAME_TO_MASK["ACD"]: -4.0,
    NAME_TO_MASK["BCD"]: -1.0,
}

ZY_VEC = np.zeros(15, dtype=float)
for _m, _c in ZY_COEFFS.items():
    ZY_VEC[_m - 1] = _c


def vn_entropy_bits(rho: np.ndarray, tol: float = 1e-15) -> float:
    """Von Neumann entropy S(rho) = -Tr(rho log2 rho) in bits."""
    herm = 0.5 * (rho + rho.conj().T)
    evals = np.linalg.eigvalsh(herm)
    evals = evals[evals > tol]
    return float(-np.sum(evals * np.log2(evals)))


def shannon_entropy_bits(probs: np.ndarray) -> float:
    """Shannon entropy H(P) in bits."""
    p = np.asarray(probs, dtype=float).ravel()
    p = p[p > 1e-15]
    return float(-np.sum(p * np.log2(p)))


def shannon_entropy_nats(probs: np.ndarray) -> float:
    """Shannon entropy H(P) in nats."""
    p = np.asarray(probs, dtype=float).ravel()
    p = p[p > 1e-15]
    return float(-np.sum(p * np.log(p)))


def bosonic_g_bits(x: float) -> float:
    """Bosonic entropy function g(x) = (x+1)log2(x+1) - x log2(x) in bits."""
    if x <= 1e-15:
        return 0.0
    return float((x + 1.0) * math.log2(x + 1.0) - x * math.log2(x))


def entropies_from_density_matrix(rho: np.ndarray, dims: Tuple[int, int, int, int]) -> np.ndarray:
    """Compute the 15 marginal von Neumann entropies (masks 1..15) in bits."""
    dA, dB, dC, dD = dims
    rho_t = rho.reshape(dA, dB, dC, dD, dA, dB, dC, dD)
    in_k = ["a", "b", "c", "d"]
    in_b = ["A", "B", "C", "D"]
    s_vec = np.zeros(15, dtype=float)
    for m in range(1, 16):
        keep = [i for i in range(4) if (m >> i) & 1]
        drop = [i for i in range(4) if not ((m >> i) & 1)]
        bra = list(in_b)
        for d in drop:
            bra[d] = in_k[d]
        out = [in_k[k] for k in keep] + [bra[k] for k in keep]
        dim = 1
        for k in keep:
            dim *= dims[k]
        red = np.einsum("".join(in_k + bra) + "->" + "".join(out), rho_t).reshape(dim, dim)
        s_vec[m - 1] = vn_entropy_bits(red)
    return s_vec


def entropies_from_pure_state(psi: np.ndarray, dims: Sequence[int]) -> np.ndarray:
    """Compute 4-party marginal entropies (masks 1..15) from a 4- or 5-party pure state."""
    if len(dims) == 4:
        psi_t = psi.reshape(*dims)
        d_list = list(dims)
    elif len(dims) == 5:
        psi_t = psi.reshape(*dims)
        d_list = list(dims)
    else:
        raise ValueError("Pure state must have 4 or 5 parties.")

    n_total = len(d_list)
    s_vec = np.zeros(15, dtype=float)
    for m in range(1, 16):
        keep = [i for i in range(4) if (m >> i) & 1]
        drop = [i for i in range(n_total) if i not in keep]
        perm = keep + drop
        dim_keep = 1
        for k in keep:
            dim_keep *= d_list[k]
        dim_drop = psi.size // dim_keep
        mat = np.transpose(psi_t, perm).reshape(dim_keep, dim_drop)
        # Squared singular values are the eigenvalues of rho_keep
        sv = np.linalg.svd(mat, compute_uv=False)
        evals = sv ** 2
        evals = evals[evals > 1e-15]
        s_vec[m - 1] = float(-np.sum(evals * np.log2(evals)))
    return s_vec


def permute_entropy_vector(s_vec: np.ndarray, perm: Tuple[int, int, int, int]) -> np.ndarray:
    """Relabel parties so new party i corresponds to old party perm[i]."""
    out = np.zeros(15, dtype=float)
    for m in range(1, 16):
        old_m = 0
        for i in range(4):
            if (m >> i) & 1:
                old_m |= 1 << perm[i]
        out[m - 1] = s_vec[old_m - 1]
    return out


def mi(s_vec: np.ndarray, x: int, y: int) -> float:
    """Mutual information I(X:Y) = S(X) + S(Y) - S(XY)."""
    sx = s_vec[x - 1] if x else 0.0
    sy = s_vec[y - 1] if y else 0.0
    sxy = s_vec[(x | y) - 1] if (x | y) else 0.0
    return float(sx + sy - sxy)


def cmi(s_vec: np.ndarray, x: int, y: int, z: int) -> float:
    """Conditional mutual information I(X:Y|Z) = S(XZ) + S(YZ) - S(Z) - S(XYZ)."""
    sxz = s_vec[(x | z) - 1] if (x | z) else 0.0
    syz = s_vec[(y | z) - 1] if (y | z) else 0.0
    sz = s_vec[z - 1] if z else 0.0
    sxyz = s_vec[(x | y | z) - 1] if (x | y | z) else 0.0
    return float(sxz + syz - sz - sxyz)


def delta_zy_terms(s_vec: np.ndarray) -> float:
    """Evaluate I(A:B) + I(A:CD) + 3*I(C:D|A) + I(C:D|B) - 2*I(C:D)."""
    a, b, c, d = 1, 2, 4, 8
    return float(
        mi(s_vec, a, b)
        + mi(s_vec, a, c | d)
        + 3.0 * cmi(s_vec, c, d, a)
        + cmi(s_vec, c, d, b)
        - 2.0 * mi(s_vec, c, d)
    )


def ingleton_cd_ab(s_vec: np.ndarray) -> float:
    """Ingleton(C,D;A,B) = I(C:D|A) + I(C:D|B) + I(A:B) - I(C:D)."""
    a, b, c, d = 1, 2, 4, 8
    return float(cmi(s_vec, c, d, a) + cmi(s_vec, c, d, b) + mi(s_vec, a, b) - mi(s_vec, c, d))


def min_over_permutations(s_vec: np.ndarray) -> Tuple[float, Tuple[int, ...], float]:
    """Return (min Delta_ZY, argmin permutation, min Ingleton) over all 24 permutations."""
    best_zy = float("inf")
    best_perm: Tuple[int, ...] = (0, 1, 2, 3)
    best_ing = float("inf")
    for perm in itertools.permutations(range(4)):
        sp = permute_entropy_vector(s_vec, perm)
        zy = float(ZY_VEC @ sp)
        ing = ingleton_cd_ab(sp)
        if zy < best_zy:
            best_zy = zy
            best_perm = perm
        if ing < best_ing:
            best_ing = ing
    return best_zy, best_perm, best_ing


def sigma4_inequalities() -> np.ndarray:
    r"""
    Return matrix A of shape (40, 15) such that s in Sigma_4 iff A @ s <= 0.
    Uses the 40 distinct 5-party elemental SSA inequalities (with party E eliminated
    via S(X U {E}) = S(ABCD \ X)), which minimally generate all 4-party SSA + WMO.
    """
    def map5_to_4(m5: int) -> int:
        if m5 == 0 or m5 == 31:
            return 0
        return (31 ^ m5) if (m5 & 16) else m5

    rows = []
    seen = set()
    for i in range(5):
        for j in range(i + 1, 5):
            for k_mask in range(32):
                if (k_mask & (1 << i)) or (k_mask & (1 << j)):
                    continue
                row = np.zeros(15, dtype=float)
                for m5, sgn in [
                    ((1 << i) | k_mask, 1.0),
                    ((1 << j) | k_mask, 1.0),
                    (k_mask, -1.0),
                    ((1 << i) | (1 << j) | k_mask, -1.0),
                ]:
                    m4 = map5_to_4(m5)
                    if m4:
                        row[m4 - 1] += sgn
                key = tuple(row)
                if key not in seen:
                    seen.add(key)
                    rows.append(-row)
    mat = np.array(rows, dtype=float)
    assert mat.shape == (40, 15)
    return mat


SIGMA4_A = sigma4_inequalities()


def check_sigma4(s_vec: np.ndarray, tol: float = 1e-10) -> Tuple[bool, float]:
    """Return (True, min_slack) if s_vec satisfies all 40 Sigma_4 inequalities."""
    slacks = -(SIGMA4_A @ s_vec)
    min_slack = float(np.min(slacks))
    return bool(min_slack >= -tol), min_slack


def test_1_algebraic_identities() -> str:
    """Verify exact expansions, balancedness, DFZ equivalence, Ingleton and pure identities."""
    rng = np.random.default_rng(101)
    max_err_terms = 0.0
    max_err_dfz = 0.0
    max_err_mod = 0.0
    max_err_ing = 0.0

    # Balance check: sum_{R ni x} c_R == 0 for x in {A,B,C,D}, and sum_R c_R == 0
    for i in range(4):
        bal = sum(c for m, c in ZY_COEFFS.items() if (m >> i) & 1)
        assert abs(bal) == 0.0, f"Unbalanced at party {i}: {bal}"
    assert abs(sum(ZY_COEFFS.values())) == 0.0

    for _ in range(50):
        s = rng.normal(size=15)
        v_terms = delta_zy_terms(s)
        v_vec = float(ZY_VEC @ s)
        max_err_terms = max(max_err_terms, abs(v_terms - v_vec))

        # Swapped DFZ form: 2I(A:B|C) + I(A:C|B) + I(B:C|A) + I(A:B|D) + I(C:D) - I(A:B)
        # under (A,B,C,D) -> (C,D,A,B)
        s_swap = permute_entropy_vector(s, (2, 3, 0, 1))
        a, b, c, d = 1, 2, 4, 8
        dfz = (
            2.0 * cmi(s_swap, a, b, c)
            + cmi(s_swap, a, c, b)
            + cmi(s_swap, b, c, a)
            + cmi(s_swap, a, b, d)
            + mi(s_swap, c, d)
            - mi(s_swap, a, b)
        )
        max_err_dfz = max(max_err_dfz, abs(dfz - v_vec))

        # Modular invariance
        shifts = rng.normal(size=4)
        s_mod = s.copy()
        for m in range(1, 16):
            s_mod[m - 1] += sum(shifts[i] for i in range(4) if (m >> i) & 1)
        max_err_mod = max(max_err_mod, abs(float(ZY_VEC @ s_mod) - v_vec))

        # Ingleton + SSA identity: Delta_ZY = Ing(C,D;A,B) + I(C:D|A) + I(A:C|D) + I(A:D|C)
        ing_rhs = ingleton_cd_ab(s) + cmi(s, c, d, a) + cmi(s, a, c, d) + cmi(s, a, d, c)
        max_err_ing = max(max_err_ing, abs(ing_rhs - v_vec))

        # Pure 4-party identity check (impose S(R) = S(R^c), S(ABCD) = 0)
        s_pure = s.copy()
        s_pure[14] = 0.0
        for m in range(1, 8):
            s_pure[(15 ^ m) - 1] = s_pure[m - 1]
        pure_rhs = (
            cmi(s_pure, a, b, c)
            + cmi(s_pure, a, c, b)
            + cmi(s_pure, a, d, b)
            + 2.0 * cmi(s_pure, c, d, a)
        )
        assert abs(pure_rhs - float(ZY_VEC @ s_pure)) < 1e-13

    assert max(max_err_terms, max_err_dfz, max_err_mod, max_err_ing) < 1e-12

    # Trivial-party reductions: setting party x trivial in Sigma_4 gives min Delta_ZY == 0
    for drop_party in range(4):
        A_eq = []
        for m in range(1, 16):
            if (m >> drop_party) & 1:
                row = np.zeros(15)
                row[m - 1] = 1.0
                without = m ^ (1 << drop_party)
                if without:
                    row[without - 1] = -1.0
                A_eq.append(row)
        res = linprog(
            ZY_VEC,
            A_ub=SIGMA4_A,
            b_ub=np.zeros(len(SIGMA4_A)),
            A_eq=np.array(A_eq),
            b_eq=np.zeros(len(A_eq)),
            bounds=[(-5.0, 5.0)] * 15,
            method="highs",
        )
        assert res.status == 0 and abs(res.fun) < 1e-10

    return (
        f"Algebraic & pure/trivial identities exact "
        f"(max diff {max(max_err_terms, max_err_dfz, max_err_mod, max_err_ing):.2e})"
    )


def random_gaussian_cov(n_modes: int, rng: np.random.Generator) -> np.ndarray:
    """Generate a random mixed n_modes bosonic Gaussian covariance V + (i/2)Omega >= 0."""
    # Random unitary U = X + iY -> orthogonal symplectic matrix S0 = [[X, -Y], [Y, X]]
    A = rng.normal(size=(n_modes, n_modes)) + 1j * rng.normal(size=(n_modes, n_modes))
    q_mat, r_mat = np.linalg.qr(A)
    phases = np.diag(np.diag(r_mat) / np.abs(np.diag(r_mat)))
    U = q_mat @ phases
    X, Y = U.real, U.imag
    # Interleaved mode ordering (q1, p1, q2, p2, ...)
    S0 = np.zeros((2 * n_modes, 2 * n_modes), dtype=float)
    for j in range(n_modes):
        for k in range(n_modes):
            S0[2 * j, 2 * k] = X[j, k]
            S0[2 * j, 2 * k + 1] = -Y[j, k]
            S0[2 * j + 1, 2 * k] = Y[j, k]
            S0[2 * j + 1, 2 * k + 1] = X[j, k]
    sq = np.diag(np.concatenate([[math.exp(r), math.exp(-r)] for r in rng.uniform(-0.8, 0.8, n_modes)]))
    # Second orthogonal symplectic
    B = rng.normal(size=(n_modes, n_modes)) + 1j * rng.normal(size=(n_modes, n_modes))
    q2, r2 = np.linalg.qr(B)
    U2 = q2 @ np.diag(np.diag(r2) / np.abs(np.diag(r2)))
    S1 = np.zeros((2 * n_modes, 2 * n_modes), dtype=float)
    for j in range(n_modes):
        for k in range(n_modes):
            S1[2 * j, 2 * k] = U2.real[j, k]
            S1[2 * j, 2 * k + 1] = -U2.imag[j, k]
            S1[2 * j + 1, 2 * k] = U2.imag[j, k]
            S1[2 * j + 1, 2 * k + 1] = U2.real[j, k]
    S = S0 @ sq @ S1
    nus = rng.uniform(0.55, 2.5, n_modes)
    D = np.diag(np.repeat(nus, 2))
    V = S @ D @ S.T
    return 0.5 * (V + V.T)


def gaussian_vn_entropies(V: np.ndarray, party_modes: Tuple[int, int, int, int]) -> np.ndarray:
    """Compute exact 15 marginal von Neumann entropies of a 4-party bosonic Gaussian state."""
    offsets = []
    cur = 0
    for nm in party_modes:
        offsets.append(list(range(2 * cur, 2 * (cur + nm))))
        cur += nm
    omega1 = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=float)
    s_vec = np.zeros(15, dtype=float)
    for m in range(1, 16):
        idxs = []
        n_m = 0
        for i in range(4):
            if (m >> i) & 1:
                idxs.extend(offsets[i])
                n_m += party_modes[i]
        Vm = V[np.ix_(idxs, idxs)]
        ev, vec = np.linalg.eigh(Vm)
        assert np.all(ev > 1e-12)
        V_half = (vec * np.sqrt(ev)) @ vec.T
        Om = np.kron(np.eye(n_m), omega1)
        symp_herm = V_half @ (1j * Om) @ V_half
        symp_herm = 0.5 * (symp_herm + symp_herm.conj().T)
        seigs = np.linalg.eigvalsh(symp_herm)
        nus = seigs[n_m:]
        assert np.all(nus >= 0.5 - 1e-10)
        s_vec[m - 1] = sum(bosonic_g_bits(max(0.0, float(nu - 0.5))) for nu in nus)
    return s_vec


def test_2_valid_families() -> str:
    """Test classical, stabilizer, Dicke/W/GHZ, Haar pure/mixed, and Gaussian states."""
    rng = np.random.default_rng(2026)

    # 2a. Classical distributions (including GHZ_4 classical bit 0000/1111 tight at 0)
    ghz_cl = np.zeros((16, 16), dtype=complex)
    ghz_cl[0, 0] = 0.5
    ghz_cl[15, 15] = 0.5
    zy_cl_tight, _, ing_cl_tight = min_over_permutations(entropies_from_density_matrix(ghz_cl, (2, 2, 2, 2)))
    assert abs(zy_cl_tight) < 1e-14 and abs(ing_cl_tight) < 1e-14

    min_cl = float("inf")
    for _ in range(30):
        p = rng.dirichlet(np.ones(16))
        s_cl = entropies_from_density_matrix(np.diag(p).astype(complex), (2, 2, 2, 2))
        zy, _, _ = min_over_permutations(s_cl)
        min_cl = min(min_cl, zy)
    assert min_cl >= -TOL

    # 2b. Stabilizer states (4-qubit linear cluster, ring graph, and mixed Bell-product)
    ket_plus = np.array([1.0, 1.0], dtype=complex) / math.sqrt(2.0)
    # Prepare |++++>
    plus4 = ket_plus
    for _ in range(3):
        plus4 = np.kron(plus4, ket_plus)

    def apply_cz(state: np.ndarray, q1: int, q2: int) -> np.ndarray:
        out = state.copy()
        for idx in range(16):
            b1 = (idx >> (3 - q1)) & 1
            b2 = (idx >> (3 - q2)) & 1
            if b1 and b2:
                out[idx] *= -1.0
        return out

    lin_cluster = apply_cz(apply_cz(apply_cz(plus4, 0, 1), 1, 2), 2, 3)
    ring_cluster = apply_cz(lin_cluster, 3, 0)
    phi_p = np.array([1, 0, 0, 1], dtype=complex) / math.sqrt(2)
    psi_p = np.array([0, 1, 1, 0], dtype=complex) / math.sqrt(2)
    stab_mix = 0.5 * np.outer(np.kron(phi_p, phi_p), np.kron(phi_p, phi_p)) + 0.5 * np.outer(
        np.kron(psi_p, psi_p), np.kron(psi_p, psi_p)
    )

    min_stab_zy = float("inf")
    min_stab_ing = float("inf")
    for st, is_pure in [(lin_cluster, True), (ring_cluster, True), (stab_mix, False)]:
        s_vec = entropies_from_pure_state(st, (2, 2, 2, 2)) if is_pure else entropies_from_density_matrix(st, (2, 2, 2, 2))
        zy, _, ing = min_over_permutations(s_vec)
        min_stab_zy = min(min_stab_zy, zy)
        min_stab_ing = min(min_stab_ing, ing)
    assert min_stab_zy >= -TOL and min_stab_ing >= -TOL

    # 2c. Symmetric / Dicke / W_4 states (pure and mixed)
    w4 = np.zeros(16, dtype=complex)
    w4[[1, 2, 4, 8]] = 0.5
    d42 = np.zeros(16, dtype=complex)
    d42[[3, 5, 6, 9, 10, 12]] = 1.0 / math.sqrt(6.0)
    ghz4 = np.zeros(16, dtype=complex)
    ghz4[[0, 15]] = 1.0 / math.sqrt(2.0)
    for vec in (w4, d42, ghz4):
        s_p = entropies_from_pure_state(vec, (2, 2, 2, 2))
        zy_p, _, _ = min_over_permutations(s_p)
        assert zy_p >= -TOL
        rho_m = 0.6 * np.outer(vec, vec.conj()) + 0.4 * np.eye(16) / 16.0
        s_m = entropies_from_density_matrix(rho_m, (2, 2, 2, 2))
        zy_m, _, _ = min_over_permutations(s_m)
        assert zy_m >= -TOL

    # 2d. Haar-random pure (confirming exact SSA identity) and mixed 4-party states
    max_pure_id_err = 0.0
    min_haar_zy = float("inf")
    for _ in range(25):
        psi = rng.normal(size=16) + 1j * rng.normal(size=16)
        psi /= np.linalg.norm(psi)
        s_p = entropies_from_pure_state(psi, (2, 2, 2, 2))
        zy, _, _ = min_over_permutations(s_p)
        min_haar_zy = min(min_haar_zy, zy)
        rhs = cmi(s_p, 1, 2, 4) + cmi(s_p, 1, 4, 2) + cmi(s_p, 1, 8, 2) + 2.0 * cmi(s_p, 4, 8, 1)
        max_pure_id_err = max(max_pure_id_err, abs(rhs - float(ZY_VEC @ s_p)))
    assert max_pure_id_err < 1e-12 and min_haar_zy >= -TOL

    for dims, rank in [((2, 2, 2, 2), 2), ((2, 2, 2, 2), 4), ((2, 2, 2, 2), 8), ((2, 2, 2, 3), 3)]:
        d_tot = math.prod(dims)
        for _ in range(15):
            g_mat = rng.normal(size=(d_tot, rank)) + 1j * rng.normal(size=(d_tot, rank))
            rho = g_mat @ g_mat.conj().T
            rho /= np.trace(rho)
            s_m = entropies_from_density_matrix(rho, dims)
            zy, _, _ = min_over_permutations(s_m)
            min_haar_zy = min(min_haar_zy, zy)
    assert min_haar_zy >= -TOL

    # 2e. Bosonic Gaussian covariance matrices (4-mode and 5-mode (1,1,1,2))
    min_gauss_zy = float("inf")
    for party_modes in [(1, 1, 1, 1), (1, 1, 1, 2)]:
        n_m = sum(party_modes)
        for _ in range(12):
            V = random_gaussian_cov(n_m, rng)
            s_g = gaussian_vn_entropies(V, party_modes)
            ok_s4, _ = check_sigma4(s_g, tol=1e-9)
            assert ok_s4
            zy, _, _ = min_over_permutations(s_g)
            min_gauss_zy = min(min_gauss_zy, zy)
    assert min_gauss_zy >= -1e-9

    return (
        f"Classical(min={min_cl:.4f}, tight={zy_cl_tight:.1e}), "
        f"Stabilizer(min_ZY={min_stab_zy:.1e}, min_Ing={min_stab_ing:.1e}), "
        f"Haar(min={min_haar_zy:.4f}, pure_id_err={max_pure_id_err:.2e}), "
        f"Gaussian(min={min_gauss_zy:.4f}) all >= 0"
    )


def test_3_ingleton_and_five_party_contrast() -> str:
    """Verify Ingleton violation vs ZY satisfaction and Dec 2026 5-party counterexamples."""
    # 3a. Classical 4-atom distribution on {0000, 0101, 1010, 1100}
    rho_cl = np.zeros((16, 16), dtype=complex)
    for idx in (0, 5, 10, 12):
        rho_cl[idx, idx] = 0.25
    s_cl = entropies_from_density_matrix(rho_cl, (2, 2, 2, 2))
    zy_cl = float(ZY_VEC @ s_cl)
    ing_cl = ingleton_cd_ab(s_cl)
    expected_ing_cl = -(2.5 - 1.5 * math.log2(3.0))
    expected_zy_cl = 3.0 * math.log2(3.0) - 4.5
    assert abs(ing_cl - expected_ing_cl) < 1e-12 and ing_cl < -0.12
    assert abs(zy_cl - expected_zy_cl) < 1e-12 and zy_cl > 0.25

    # 3b. Entangled 4-qubit mixed state violating Ingleton while satisfying ZY
    ghz4 = np.zeros(16, dtype=complex)
    ghz4[[0, 15]] = 1.0 / math.sqrt(2.0)
    rho_ent = 0.99 * rho_cl + 0.01 * np.outer(ghz4, ghz4.conj())
    # Partial transpose across A:BCD confirms NPT entanglement
    rho_pt = rho_ent.reshape(2, 8, 2, 8).transpose(0, 3, 2, 1).reshape(16, 16)
    min_pt = float(np.min(np.linalg.eigvalsh(0.5 * (rho_pt + rho_pt.conj().T))))
    assert abs(min_pt - (-0.005)) < 1e-12
    s_ent = entropies_from_density_matrix(rho_ent, (2, 2, 2, 2))
    zy_ent_min, _, _ = min_over_permutations(s_ent)
    ing_ent = ingleton_cd_ab(s_ent)
    assert ing_ent < -0.08 and zy_ent_min > 0.30

    # 3c. Hua Sun (arXiv:2612.03820, Remark 1) 5-party pure state (3,2,2,3,10)
    outcomes = [
        ((0, 0, 0, 0), 5),
        ((1, 0, 0, 0), 1),
        ((1, 0, 0, 1), 240),
        ((1, 1, 0, 0), 3),
        ((2, 0, 0, 0), 1),
        ((0, 1, 1, 0), 5),
        ((1, 1, 1, 0), 1),
        ((2, 0, 1, 0), 3),
        ((2, 1, 1, 0), 1),
        ((2, 1, 1, 2), 240),
    ]
    s_wlk_bits = np.zeros(15, dtype=float)
    s_wlk_nats = np.zeros(15, dtype=float)
    for m in range(1, 16):
        counts: Dict[Tuple[int, ...], int] = {}
        for x, cnt in outcomes:
            key = tuple(x[i] for i in range(4) if (m >> i) & 1)
            counts[key] = counts.get(key, 0) + cnt
        probs = np.array(list(counts.values()), dtype=float) / 500.0
        s_wlk_bits[m - 1] = shannon_entropy_bits(probs)
        s_wlk_nats[m - 1] = shannon_entropy_nats(probs)

    # Check 4-party marginal of Sun's state (= classical WLK distribution) satisfies ZY
    zy_wlk_4, _, _ = min_over_permutations(s_wlk_bits)
    assert zy_wlk_4 > 0.0
    # Check 5-party conditioned Z_E(Psi) in nats using Remark 1 formula:
    # Z_E = <c_DFZ, h^perp> where c_DFZ is ZY under (A,B)<->(C,D)
    s_wlk_swap = permute_entropy_vector(s_wlk_nats, (2, 3, 0, 1))
    # Polymatroid dual h^perp(J) = h(J^c) - h(ABCD) + sum_{j in J} h({j}), balanced cancels modular part
    s_dual = np.zeros(15, dtype=float)
    for m in range(1, 15):
        s_dual[m - 1] = s_wlk_nats[(15 ^ m) - 1] - s_wlk_nats[14]
    s_dual[14] = -s_wlk_nats[14]
    s_dual_swap = permute_entropy_vector(s_dual, (2, 3, 0, 1))
    ze_sun_nats = float(ZY_VEC @ s_dual_swap)
    assert abs(ze_sun_nats - (-2.87911934e-4)) < 1e-10

    # 3d. Marco Fanizza (arXiv:2612.06097, Thm 1.1 / Sec 3) 5-qubit 6-product-state mixture
    rows_f = [
        ((0, 1, 0, 0), 2.0 / 7.0, 1.0),
        ((0, 0, 1, 0), 1.0 / 7.0, None),
        ((0, 1, 1, 0), 1.0 / 7.0, -2.0),
        ((1, 1, 1, 0), 1.0 / 7.0, 0.0),
        ((1, 1, 0, 1), 1.0 / 7.0, 2.0),
        ((0, 1, 1, 1), 1.0 / 7.0, 2.0),
    ]

    def fanizza_zq_exact_blocks(eps: float) -> float:
        # Fanizza c_I coefficients on subsets of {A,B,C,D} for DFZ Z_Q
        cI = {1: -2, 2: -2, 4: -1, 3: 3, 5: 3, 6: 3, 9: 1, 10: 1, 12: -1, 7: -4, 11: -1}
        total = 0.0
        for m, coeff in cI.items():
            # Group rows by projection onto subset m
            groups: Dict[Tuple[int, ...], List[Tuple[float, Any]]] = {}
            for bits, w, t in rows_f:
                key = tuple(bits[i] for i in range(4) if (m >> i) & 1)
                groups.setdefault(key, []).append((w, t))
            s_iq = 0.0
            for grp in groups.values():
                m00 = 0.0
                m01 = 0.0
                m11 = 0.0
                for w, t in grp:
                    if t is None:
                        m00 += w
                    else:
                        denom = 1.0 + (eps * t) ** 2
                        m00 += w * (eps * t) ** 2 / denom
                        m01 += w * (eps * t) / denom
                        m11 += w / denom
                tr = m00 + m11
                det = max(0.0, m00 * m11 - m01 * m01)
                disc = math.sqrt(max(0.0, tr * tr - 4.0 * det))
                lam1 = 0.5 * (tr + disc)
                lam2 = (2.0 * det / (tr + disc)) if det > 0.0 else 0.0
                for lam in (lam1, lam2):
                    if lam > 1e-30:
                        s_iq -= lam * math.log(lam)
            total += coeff * s_iq
        return float(total)

    zq_1e5 = fanizza_zq_exact_blocks(1e-5)
    assert zq_1e5 < -7e-12
    # Check 4-party classical marginal of Fanizza state satisfies ZY
    p_fan = np.zeros(16, dtype=float)
    for (a, b, c, d), w, _ in rows_f:
        p_fan[(a << 3) | (b << 2) | (c << 1) | d] = w
    zy_fan_4, _, _ = min_over_permutations(entropies_from_density_matrix(np.diag(p_fan).astype(complex), (2, 2, 2, 2)))
    assert zy_fan_4 >= -TOL

    return (
        f"Ingleton-violating classical(Ing={ing_cl:.4f}, ZY={zy_cl:.4f}) & "
        f"NPT-entangled(min_PT={min_pt:.3f}, Ing={ing_ent:.4f}, min_ZY={zy_ent_min:.4f}); "
        f"5-party Sun Z_E={ze_sun_nats:.4e} nats & Fanizza Z_Q(1e-5)={zq_1e5:.3e} nats (<0) "
        f"while 4-party marginals >= 0"
    )


def test_4_sigma4_cone_and_bcww() -> str:
    """Verify Sigma_4 LP unboundedness of ZY, pure Sigma_4 nonnegativity, and BCWW rays."""
    # 4a. Unconstrained LP on Sigma_4 (with bounded box to witness negative ray)
    res_gen = linprog(
        ZY_VEC,
        A_ub=SIGMA4_A,
        b_ub=np.zeros(len(SIGMA4_A)),
        bounds=[(-10.0, 10.0)] * 15,
        method="highs",
    )
    assert res_gen.status == 0 and res_gen.fun < -1.0

    # 4b. Pure 4-party LP on Sigma_4^pure
    A_eq_pure = [np.eye(15)[14]]
    for m in range(1, 8):
        r = np.zeros(15)
        r[m - 1] = 1.0
        r[(15 ^ m) - 1] = -1.0
        A_eq_pure.append(r)
    res_pure = linprog(
        ZY_VEC,
        A_ub=SIGMA4_A,
        b_ub=np.zeros(len(SIGMA4_A)),
        A_eq=np.array(A_eq_pure),
        b_eq=np.zeros(len(A_eq_pure)),
        bounds=[(-10.0, 10.0)] * 15,
        method="highs",
    )
    assert res_pure.status == 0 and abs(res_pure.fun) < 1e-10

    # 4c. BCWW Table 1 Family 7 (corrected S(CD)=4) and Family 8 in 5-party pure notation
    def make_4vec_from_5pure(singles: Sequence[float], pairs: Dict[Tuple[int, int], float]) -> np.ndarray:
        s5 = {0: 0.0, 31: 0.0}
        for i in range(5):
            s5[1 << i] = float(singles[i])
            s5[31 ^ (1 << i)] = float(singles[i])
        for (i, j), val in pairs.items():
            m = (1 << i) | (1 << j)
            s5[m] = float(val)
            s5[31 ^ m] = float(val)
        return np.array([s5[m] for m in range(1, 16)], dtype=float)

    fam7 = make_4vec_from_5pure(
        [3, 3, 2, 2, 2],
        {(0, 1): 4, (0, 2): 3, (0, 3): 3, (0, 4): 3, (1, 2): 3, (1, 3): 3, (1, 4): 3, (2, 3): 4, (2, 4): 4, (3, 4): 4},
    )
    fam8 = make_4vec_from_5pure(
        [3, 3, 3, 3, 2],
        {(0, 1): 4, (0, 2): 4, (0, 3): 4, (0, 4): 5, (1, 2): 4, (1, 3): 4, (1, 4): 5, (2, 3): 6, (2, 4): 5, (3, 4): 5},
    )
    ok7, sl7 = check_sigma4(fam7)
    ok8, sl8 = check_sigma4(fam8)
    assert ok7 and ok8
    sl7 = 0.0 if abs(sl7) < 1e-12 else sl7
    sl8 = 0.0 if abs(sl8) < 1e-12 else sl8
    zy7, perm7, _ = min_over_permutations(fam7)
    zy8, perm8, _ = min_over_permutations(fam8)
    assert abs(zy7 - (-2.0)) < 1e-12 and abs(zy8 - (-2.0)) < 1e-12

    return (
        f"Sigma_4 LP min={res_gen.fun:.2f} (<0), Sigma_4^pure min={res_pure.fun:.2e}; "
        f"BCWW Fam7(min_slack={sl7:.1f}, min_ZY={zy7:.1f} at {perm7}) & "
        f"Fam8(min_slack={sl8:.1f}, min_ZY={zy8:.1f} at {perm8})"
    )


def evaluate_candidate(data: Dict[str, Any]) -> Dict[str, Any]:
    """Validate and evaluate a candidate JSON dictionary."""
    mode = data.get("mode")
    if mode == "density_matrix":
        dims = tuple(int(x) for x in data["dims"])
        if len(dims) != 4 or any(d < 1 for d in dims):
            raise ValueError("dims must be 4 positive integers.")
        d_tot = math.prod(dims)
        rho_r = np.asarray(data["rho_real"], dtype=float)
        rho_i = np.asarray(data.get("rho_imag", np.zeros_like(rho_r)), dtype=float)
        if rho_r.shape != (d_tot, d_tot) or rho_i.shape != (d_tot, d_tot):
            raise ValueError(f"Expected matrix shape {(d_tot, d_tot)}.")
        rho = rho_r + 1j * rho_i
        herm_err = float(np.max(np.abs(rho - rho.conj().T)))
        if herm_err > 1e-10:
            raise ValueError(f"Density matrix not Hermitian (err={herm_err:.2e}).")
        rho_h = 0.5 * (rho + rho.conj().T)
        tr = float(np.trace(rho_h).real)
        if abs(tr - 1.0) > 1e-10:
            raise ValueError(f"Density matrix trace {tr:.10f} != 1.")
        min_ev = float(np.min(np.linalg.eigvalsh(rho_h)))
        if min_ev < -1e-11:
            raise ValueError(f"Density matrix not PSD (min eigenvalue {min_ev:.3e}).")
        s_vec = entropies_from_density_matrix(rho_h, dims)  # type: ignore[arg-type]
        kind = "quantum_state"

    elif mode == "pure_state":
        dims = tuple(int(x) for x in data["dims"])
        if len(dims) not in (4, 5) or any(d < 1 for d in dims):
            raise ValueError("dims must be 4 or 5 positive integers.")
        d_tot = math.prod(dims)
        psi_r = np.asarray(data["psi_real"], dtype=float)
        psi_i = np.asarray(data.get("psi_imag", np.zeros_like(psi_r)), dtype=float)
        if psi_r.shape != (d_tot,) or psi_i.shape != (d_tot,):
            raise ValueError(f"Expected state vector length {d_tot}.")
        psi = psi_r + 1j * psi_i
        norm = float(np.linalg.norm(psi))
        if abs(norm - 1.0) > 1e-10:
            raise ValueError(f"Pure state norm {norm:.10f} != 1.")
        s_vec = entropies_from_pure_state(psi, dims)
        kind = "quantum_state"

    elif mode == "entropy_vector":
        s_dict = data["S"]
        s_vec = np.zeros(15, dtype=float)
        for m, name in MASK_NAMES.items():
            if name not in s_dict:
                raise ValueError(f"Missing subset entropy S[{name!r}].")
            s_vec[m - 1] = float(s_dict[name])
        kind = "entropy_vector"

    else:
        raise ValueError(f"Unsupported mode: {mode!r}")

    ok_s4, min_slack = check_sigma4(s_vec)
    if not ok_s4:
        raise ValueError(f"Entropy vector violates basic Sigma_4 (SSA/WMO) by {-min_slack:.3e}.")

    min_zy, best_perm, min_ing = min_over_permutations(s_vec)
    return {
        "kind": kind,
        "sigma4_min_slack": min_slack,
        "min_delta_zy": min_zy,
        "argmin_perm": [PARTIES[i] for i in best_perm],
        "min_ingleton": min_ing,
        "zy_violated": bool(min_zy < -1e-10),
    }


def test_5_candidate_controls() -> str:
    """Test --check-json evaluator on positive and negative controls."""
    # Positive control 1: NPT-entangled 4-qubit state violating Ingleton, satisfying ZY
    rho_cl = np.zeros((16, 16), dtype=complex)
    for idx in (0, 5, 10, 12):
        rho_cl[idx, idx] = 0.25
    ghz4 = np.zeros(16, dtype=complex)
    ghz4[[0, 15]] = 1.0 / math.sqrt(2.0)
    rho_ent = 0.99 * rho_cl + 0.01 * np.outer(ghz4, ghz4.conj())
    res1 = evaluate_candidate({
        "mode": "density_matrix",
        "dims": [2, 2, 2, 2],
        "rho_real": rho_ent.real.tolist(),
        "rho_imag": rho_ent.imag.tolist(),
    })
    assert res1["kind"] == "quantum_state" and not res1["zy_violated"] and res1["min_ingleton"] < -0.08

    # Positive control 2: 5-party pure state |GHZ4> (x) |0>_E
    psi5 = np.zeros(32, dtype=float)
    psi5[0] = 1.0 / math.sqrt(2.0)
    psi5[30] = 1.0 / math.sqrt(2.0)  # 11110 in ABCD E
    res2 = evaluate_candidate({
        "mode": "pure_state",
        "dims": [2, 2, 2, 2, 2],
        "psi_real": psi5.tolist(),
    })
    assert abs(res2["min_delta_zy"]) < 1e-14 and not res2["zy_violated"]

    # Negative control 1: non-PSD matrix
    bad_psd = np.diag([1.1, -0.1] + [0.0] * 14)
    # Negative control 2: trace != 1
    bad_tr = np.eye(16) / 8.0
    # Negative control 3: SSA-violating entropy vector
    bad_s = {name: 1.0 for name in MASK_NAMES.values()}
    bad_s["A"] = 0.0
    bad_s["AB"] = 2.0  # violates subadditivity S(A)+S(B)-S(AB) = -1 < 0

    rejected = 0
    for payload in (
        {"mode": "density_matrix", "dims": [2, 2, 2, 2], "rho_real": bad_psd.real.tolist()},
        {"mode": "density_matrix", "dims": [2, 2, 2, 2], "rho_real": bad_tr.real.tolist()},
        {"mode": "entropy_vector", "S": bad_s},
    ):
        try:
            evaluate_candidate(payload)
        except ValueError:
            rejected += 1
    assert rejected == 3

    # Negative/boundary control 4: BCWW Family 7 entropy_vector passes Sigma_4 & flags basic-cone gap
    fam7_dict = {
        "A": 3, "B": 3, "C": 2, "D": 2, "ABCD": 2,
        "AB": 4, "AC": 3, "AD": 3, "BCD": 3, "BC": 3, "BD": 3, "ACD": 3, "CD": 4, "ABD": 4, "ABC": 4,
    }
    res4 = evaluate_candidate({"mode": "entropy_vector", "S": fam7_dict})
    assert res4["kind"] == "entropy_vector" and res4["zy_violated"] and abs(res4["min_delta_zy"] - (-2.0)) < 1e-12

    return (
        f"2 positive controls passed (entangled Ing={res1['min_ingleton']:.4f}, ZY={res1['min_delta_zy']:.4f}; "
        f"5-party pure GHZ4 ZY={res2['min_delta_zy']:.1e}); 3 invalid payloads rejected; "
        f"BCWW Fam7 entropy_vector flagged (min_ZY={res4['min_delta_zy']:.1f})"
    )


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify calibration & candidates for QIQCOP op_42d3766b44e3a89b.")
    parser.add_argument("--check-json", type=Path, default=None, help="Check candidate JSON file.")
    args = parser.parse_args()

    if args.check_json is not None:
        with args.check_json.open("r", encoding="utf-8") as fh:
            payload = json.load(fh)
        res = evaluate_candidate(payload)
        print(json.dumps(res, indent=2))
        return 0

    t0 = time.perf_counter()
    print("=" * 78)
    print("QIQCOP op_42d3766b44e3a89b Verification Suite (Quantum Zhang-Yeung Inequality)")
    print("=" * 78)
    tests = [
        ("Test 1", test_1_algebraic_identities),
        ("Test 2", test_2_valid_families),
        ("Test 3", test_3_ingleton_and_five_party_contrast),
        ("Test 4", test_4_sigma4_cone_and_bcww),
        ("Test 5", test_5_candidate_controls),
    ]
    for label, fn in tests:
        msg = fn()
        print(f"[PASS] {label}: {msg}")
    dt = time.perf_counter() - t0
    print("-" * 78)
    print("Open target: Does min_perm Delta_ZY(rho_ABCD) >= 0 for every finite-dim rho_ABCD?")
    print("Status: OPEN (holds for pure/classical/stabilizer/Gaussian; Sigma_4 allows -2.0)")
    print(f"ALL CHECKS PASSED in {dt:.4f}s")
    print("=" * 78)
    return 0


if __name__ == "__main__":
    sys.exit(main())
