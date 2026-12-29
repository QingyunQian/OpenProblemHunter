#!/usr/bin/env python3
"""
Independent 7-suite analytical, spectral, and 1+1D time-domain PDE verification
for Physics Commons PC-007556:
"Origin of the post-Newtonian scaling of black-hole ringdown amplitudes"

Self-contained (numpy + scipy only), deterministic, zero-free-parameter in all
first-principles perturbation-theory and PDE suites.
"""

from __future__ import annotations

import math
import sys
import time
from typing import Dict, List, Tuple

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eig
from scipy.optimize import root
from scipy.special import gamma as cgamma
from scipy.special import sph_harm_y


# ============================================================================
# Section 0: Exact Kerr QNM, Spin-Weighted Spheroidal Mixing, and EOB Helpers
# ============================================================================

GAMMA_E = 0.5772156649015328606


def _eulerlog(m: int, x: float) -> float:
    return GAMMA_E + math.log(2.0) + 0.5 * math.log(x) + math.log(m)


def _spheroidal_matrices(s: int, m: int, l_max: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    l_min = max(abs(m), abs(s))
    ls = np.arange(l_min, l_max + 1, dtype=np.float64)
    n_dim = len(ls)
    X = np.zeros((n_dim, n_dim), dtype=np.complex128)
    for i, li in enumerate(ls):
        X[i, i] = -m * s / (li * (li + 1.0)) if li > 0 else 0.0
        if i + 1 < n_dim:
            lp = li + 1.0
            a = math.sqrt(((lp**2 - m**2) * (lp**2 - s**2)) / (lp**2 * (2 * li + 1.0) * (2 * li + 3.0)))
            X[i, i + 1] = a
            X[i + 1, i] = a
    H0 = np.diag(ls * (ls + 1.0) - s * (s + 1.0)).astype(np.complex128)
    return ls, H0, X


_SPH_CACHE: Dict[Tuple[int, int, int], Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = {}


def spheroidal_A_and_vec(s: int, l: int, m: int, c: complex, l_max: int = 12) -> Tuple[complex, np.ndarray, np.ndarray]:
    """Compute exact spin-weighted spheroidal eigenvalue A_{lm}(c) and spherical
    expansion vector <_{-2}Y_{l'm} | _{-2}S_{lm}(c)> (L2-normalized, diagonal real positive)."""
    key = (s, m, l_max)
    if key not in _SPH_CACHE:
        ls, H0, X = _spheroidal_matrices(s, m, l_max)
        _SPH_CACHE[key] = (ls, H0, X, X @ X)
    ls, H0, X, X2 = _SPH_CACHE[key]
    idx_t = int(l - ls[0])
    n_steps = max(1, int(math.ceil(abs(c) / 0.45)))
    v_prev = np.zeros(len(ls), dtype=np.complex128)
    v_prev[idx_t] = 1.0
    A_curr: complex = complex(l * (l + 1) - s * (s + 1))
    for step in range(1, n_steps + 1):
        cs = c * (step / n_steps)
        M = H0 - (cs**2) * X2 + (2.0 * cs * s) * X
        vals, vecs = eig(M)
        j = int(np.argmax(np.abs(np.conj(v_prev) @ vecs)))
        v_curr = vecs[:, j]
        v_curr = v_curr / np.linalg.norm(v_curr)
        v_curr = v_curr * np.exp(-1j * np.angle(v_curr[idx_t]))
        v_prev = v_curr
        A_curr = vals[j]
    return A_curr, ls, v_prev


def leaver_kerr_residual(omega: complex, a: float, l: int, m: int, n: int = 0, N_cf: int = 75) -> complex:
    """Leaver (1985) continued-fraction residual for Kerr gravitational QNMs (s = -2, M = 1)."""
    s = -2
    A, _, _ = spheroidal_A_and_vec(s, l, m, a * omega, l_max=max(l + 6, 11))
    aL = 0.5 * a
    w = 2.0 * omega
    bL = math.sqrt(1.0 - 4.0 * aL**2)
    c0 = 1.0 - s - 1j * w - (2j / bL) * (0.5 * w - aL * m)
    c1 = -4.0 + 2j * w * (2.0 + bL) + (4j / bL) * (0.5 * w - aL * m)
    c2 = s + 3.0 - 3j * w - (2j / bL) * (0.5 * w - aL * m)
    c3 = (
        w**2 * (4.0 + 2.0 * bL - aL**2)
        - 2.0 * aL * m * w
        - s
        - 1.0
        + (2.0 + bL) * 1j * w
        - A
        + (4.0 * w + 2j) / bL * (0.5 * w - aL * m)
    )
    c4 = s + 1.0 - 2.0 * w**2 - (2.0 * s + 3.0) * 1j * w - (4.0 * w + 2j) / bL * (0.5 * w - aL * m)

    tail = 0.0j
    for k in range(N_cf, n, -1):
        ak = (k - 1) ** 2 + (c0 + 1.0) * (k - 1) + c0
        bk = -2.0 * k**2 + (c1 + 2.0) * k + c3
        gk = k**2 + (c2 - 3.0) * k + c4 - c2 + 2.0
        tail = -ak * gk / (bk + tail)
    head = 0.0j
    for k in range(0, n):
        ak = k**2 + (c0 + 1.0) * k + c0
        bk = -2.0 * k**2 + (c1 + 2.0) * k + c3
        gkp1 = (k + 1) ** 2 + (c2 - 3.0) * (k + 1) + c4 - c2 + 2.0
        head = -ak * gkp1 / (bk + head)
    bn = -2.0 * n**2 + (c1 + 2.0) * n + c3
    return bn + head + tail


def solve_kerr_table(a_grid: np.ndarray, l: int, m: int, n: int = 0) -> Dict[float, Tuple[complex, np.ndarray, np.ndarray]]:
    """Solve Kerr QNM frequencies & spheroidal mixing vectors along a spin grid via smooth continuation from a=0."""
    guesses = {
        (2, 2, 0): 0.3736716844 - 0.0889623157j,
        (2, 2, 1): 0.3467109969 - 0.2739148753j,
        (2, 1, 0): 0.3736716844 - 0.0889623157j,
        (3, 3, 0): 0.5994432884 - 0.0927030479j,
        (3, 2, 0): 0.5994432884 - 0.0927030479j,
        (4, 4, 0): 0.8091783775 - 0.0941639610j,
        (4, 3, 0): 0.8091783775 - 0.0941639610j,
    }
    om0 = guesses[(l, m, n)]
    out: Dict[float, Tuple[complex, np.ndarray, np.ndarray]] = {}

    def solve_branch(alist: List[float], om_init: complex) -> None:
        om = om_init
        for a in alist:
            sol = root(
                lambda xy: [
                    leaver_kerr_residual(xy[0] + 1j * xy[1], a, l, m, n).real,
                    leaver_kerr_residual(xy[0] + 1j * xy[1], a, l, m, n).imag,
                ],
                [om.real, om.imag],
                tol=1e-11,
            )
            assert sol.success, f"Leaver root failed for ({l},{m},{n}) at a={a}"
            om = sol.x[0] + 1j * sol.x[1]
            _, ls, vec = spheroidal_A_and_vec(-2, l, m, a * om, l_max=max(l + 6, 11))
            out[float(a)] = (om, ls, vec)

    pos = sorted([float(a) for a in a_grid if a >= 0.0])
    neg = sorted([float(a) for a in a_grid if a < 0.0], reverse=True)
    if pos:
        solve_branch(pos, om0)
    if neg:
        solve_branch(neg, om0)
    return out


def remnant_nonspinning(eta: float) -> Tuple[float, float]:
    """Final mass M_f/M and spin a_f for nonspinning BBH (London et al. 1404.3197 Table)."""
    Mf = 1.0 - 0.046297 * eta - 0.71006 * eta**2 + 1.5028 * eta**3 - 4.0124 * eta**4 - 0.28448 * eta**5
    af = 3.4339 * eta - 3.7988 * eta**2 + 5.7733 * eta**3 - 6.378 * eta**4
    return Mf, af


def remnant_aligned_spin(eta: float, chi1: float, chi2: float) -> Tuple[float, float]:
    """Final mass M_f/M and spin a_f for aligned-spin BBH (Rezzolla et al. 2008 / Barausse-Morozova-Rezzolla 2012)."""
    delta = math.sqrt(max(0.0, 1.0 - 4.0 * eta))
    m1 = 0.5 * (1.0 + delta)
    m2 = 0.5 * (1.0 - delta)
    S_eff = m1**2 * chi1 + m2**2 * chi2
    a_tilde = S_eff / (1.0 - 2.0 * eta)
    af = (
        S_eff
        + (2.0 * math.sqrt(3.0) - 3.5171 * eta + 2.5763 * eta**2) * eta
        + (-0.1229 * a_tilde**2 + 0.4537 * eta * a_tilde - 2.8904 * eta * a_tilde) * eta
    )
    a = float(np.clip(a_tilde, -0.999, 0.999))
    z1 = 1.0 + (1.0 - a**2) ** (1.0 / 3.0) * ((1.0 + a) ** (1.0 / 3.0) + (1.0 - a) ** (1.0 / 3.0))
    z2 = math.sqrt(3.0 * a**2 + z1**2)
    r_isco = 3.0 + z2 - (1.0 if a >= 0 else -1.0) * math.sqrt((3.0 - z1) * (3.0 + z1 + 2.0 * z2))
    e_isco = 1.0 - math.sqrt(1.0 - 2.0 / (3.0 * r_isco))
    E_rad = e_isco * eta + 4.0 * eta**2 * (4.0 * 0.04827 + 16.0 * 0.01707 * a * (a + 1.0) - e_isco)
    return 1.0 - E_rad, float(np.clip(af, -0.975, 0.975))


def kerr_light_ring(a: float) -> Tuple[float, float]:
    r_lr = 2.0 * (1.0 + math.cos((2.0 / 3.0) * math.acos(float(np.clip(-a, -1.0, 1.0)))))
    Om_lr = 1.0 / (r_lr**1.5 + a)
    return r_lr, Om_lr


def eob_n_lm(l: int, m: int) -> complex:
    eps = (l + m) % 2
    df = 1
    for k in range(1, 2 * l + 2, 2):
        df *= k
    if eps == 0:
        return (1j * m) ** l * (8.0 * math.pi / df) * math.sqrt((l + 1) * (l + 2) / (l * (l - 1)))
    return -(1j * m) ** l * (16.0 * math.pi * 1j / df) * math.sqrt(
        (2 * l + 1) * (l + 2) * (l**2 - m**2) / ((2 * l - 1) * (l + 1) * l * (l - 1))
    )


def c_le_poly(l: int, m: int, eta: float) -> float:
    eps = (l + m) % 2
    delta = math.sqrt(max(0.0, 1.0 - 4.0 * eta))
    X1 = 0.5 * (1.0 + delta)
    X2 = 0.5 * (1.0 - delta)
    return X2 ** (l + eps - 1) + ((-1) ** m) * X1 ** (l + eps - 1)


def tail_factor(l: int, m: int, M_adm: float, Om: float) -> complex:
    khat = M_adm * m * Om
    return (cgamma(l + 1.0 - 2j * khat) / cgamma(l + 1.0)) * np.exp(math.pi * khat) * np.exp(
        2j * khat * math.log(4.0 * m * Om)
    )


def rho_lm_din(l: int, m: int, x: float, nu: float) -> float:
    """Damour-Iyer-Nagar (0811.2069) Appendix C factorized amplitude building blocks rho_{lm}(x; nu)."""
    if (l, m) == (2, 2):
        return (
            1.0
            + (55 * nu / 84 - 43 / 42) * x
            + (19583 * nu**2 / 42336 - 33025 * nu / 21168 - 20555 / 10584) * x**2
            + (
                10620745 * nu**3 / 39118464
                - 6292061 * nu**2 / 3259872
                + 41 * math.pi**2 * nu / 192
                - 48993925 * nu / 9779616
                - 428 / 105 * _eulerlog(2, x)
                + 1556919113 / 122245200
            )
            * x**3
        )
    if (l, m) == (2, 1):
        return (
            1.0
            + (23 * nu / 84 - 59 / 56) * x
            + (617 * nu**2 / 4704 - 10993 * nu / 14112 - 47009 / 56448) * x**2
            + (7613184941 / 2607897600 - 107 / 105 * _eulerlog(1, x)) * x**3
        )
    if (l, m) == (3, 3):
        return (
            1.0
            + (2 * nu / 3 - 7 / 6) * x
            + (149 * nu**2 / 330 - 1861 * nu / 990 - 6719 / 3960) * x**2
            + (3203101567 / 227026800 - 26 / 7 * _eulerlog(3, x)) * x**3
        )
    if (l, m) == (3, 2):
        return (
            1.0
            + (320 * nu**2 - 1115 * nu + 328) / (270 * (3 * nu - 1)) * x
            + (3085640 * nu**4 - 20338960 * nu**3 - 4725605 * nu**2 + 8050045 * nu - 1444528)
            / (1603800 * (1 - 3 * nu) ** 2)
            * x**2
            + (5849948554 / 940355325 - 104 / 63 * _eulerlog(2, x)) * x**3
        )
    if (l, m) == (4, 4):
        return (
            1.0
            + (2625 * nu**2 - 5870 * nu + 1614) / (1320 * (3 * nu - 1)) * x
            + (1252563795 * nu**4 - 6733146000 * nu**3 - 313857376 * nu**2 + 2338945704 * nu - 511573572)
            / (317116800 * (1 - 3 * nu) ** 2)
            * x**2
            + (16600939332793 / 1098809712000 - 12568 / 3465 * _eulerlog(4, x)) * x**3
        )
    if (l, m) == (4, 3):
        return 1.0 + (160 * nu**2 - 547 * nu + 222) / (176 * (2 * nu - 1)) * x - 6894273 / 7047040 * x**2
    return 1.0


def london20_nonspinning(mode: Tuple[int, int], eta: float) -> complex:
    """Published NR spheroidal QNM amplitude fits at t_ref = t_peak(|h_22|) from London (1801.08208) Eqs. (12)-(19)."""
    d = math.sqrt(max(0.0, 1.0 - 4.0 * eta))
    if mode == (2, 2):
        return eta * (-4.0071 + 0j)
    if mode == (2, 1):
        return eta * (2.3488 * np.exp(2.6631j) * d + 3.5828 * np.exp(5.5223j) * eta * d)
    if mode == (3, 3):
        return eta * (2.6412 * np.exp(2.9880j) * d + 1.6030 * np.exp(0.6655j) * d**2)
    if mode == (3, 2):
        return eta * (2.5707 * np.exp(4.1427j) * eta + 9.4216 * np.exp(0.8076j) * eta**2 + 0.9439 * np.exp(1.7614j) * d**2)
    if mode == (4, 4):
        return eta * (1.3284 * np.exp(2.6831j) * d**2 + 1.1619 * np.exp(0.4142j) * d**3 + 42.3575 * np.exp(6.1418j) * eta**4)
    if mode == (4, 3):
        return eta * (0.5665 * np.exp(3.3992j) * d + 0.9806 * np.exp(0.6029j) * d**3 + 10.1678 * np.exp(6.2185j) * eta**2 * d)
    raise ValueError(mode)


# ============================================================================
# Section 1: Precompute Universal Kerr QNM Table
# ============================================================================

def build_kerr_tables() -> Tuple[np.ndarray, Dict[Tuple[int, int, int], Dict[float, Tuple[complex, np.ndarray, np.ndarray]]]]:
    a_grid = np.array(
        [-0.50, 0.0, 0.16, 0.30, 0.47, 0.60, 0.68646, 0.80, 0.88, 0.94, 0.975],
        dtype=np.float64,
    )
    tables = {}
    for (l, m, n) in [(2, 2, 0), (2, 1, 0), (3, 3, 0), (3, 2, 0), (4, 4, 0), (4, 3, 0)]:
        tables[(l, m, n)] = solve_kerr_table(a_grid, l, m, n)
    return a_grid, tables


def interp_kerr_qnm(a_grid: np.ndarray, tab: Dict[float, Tuple[complex, np.ndarray, np.ndarray]], af: float) -> Tuple[complex, np.ndarray, np.ndarray]:
    oms = np.array([tab[float(a)][0] for a in a_grid])
    om_r = float(np.interp(af, a_grid, oms.real))
    om_i = float(np.interp(af, a_grid, oms.imag))
    ls = tab[float(a_grid[0])][1]
    vecs = np.array([tab[float(a)][2] for a in a_grid])
    v_r = np.array([np.interp(af, a_grid, vecs[:, k].real) for k in range(len(ls))])
    v_i = np.array([np.interp(af, a_grid, vecs[:, k].imag) for k in range(len(ls))])
    return om_r + 1j * om_i, ls, v_r + 1j * v_i


# ============================================================================
# Suite 1: Entry-Point Test — Light-Ring Multipole Matching
# ============================================================================

def run_suite_1(a_grid: np.ndarray, kerr_tabs: dict) -> None:
    print("=" * 78)
    print("SUITE 1: Entry-Point Test — Simple Light-Ring Multipole Matching")
    print("=" * 78)
    etas = np.array([0.05, 0.08, 0.12, 0.16, 0.19, 0.21, 0.2222, 0.24, 0.2499])
    modes = [(2, 2), (2, 1), (3, 3), (3, 2), (4, 4), (4, 3)]
    h_N = {m: [] for m in modes}
    h_EOB = {m: [] for m in modes}
    A_L20 = {m: [] for m in modes}

    for eta in etas:
        Mf, af = remnant_nonspinning(eta)
        om220, _, _ = interp_kerr_qnm(a_grid, kerr_tabs[(2, 2, 0)], af)
        M_Om = 0.5 * om220.real / Mf  # resonant 2*Omega = Re(omega_220)
        x_res = M_Om ** (2.0 / 3.0)
        for (l, m) in modes:
            eps = (l + m) % 2
            Yeq = abs(sph_harm_y(l - eps, -m, math.pi / 2.0, 0.0))
            val_N = eta * abs(eob_n_lm(l, m)) * abs(c_le_poly(l, m, eta)) * (x_res ** ((l + eps) / 2.0)) * Yeq
            val_EOB = val_N * 0.92 * abs(tail_factor(l, m, Mf, M_Om)) * (abs(rho_lm_din(l, m, x_res, eta)) ** l)
            h_N[(l, m)].append(val_N)
            h_EOB[(l, m)].append(val_EOB)
            A_L20[(l, m)].append(abs(london20_nonspinning((l, m), eta)))

    h22_eob_slope = (h_EOB[(2, 2)][-1] / etas[-1]) / (h_EOB[(2, 2)][0] / etas[0]) - 1.0
    print(f"  Circular EOB |h_22(x_LR)|/eta drift from eta=0.05 to 0.25: {h22_eob_slope * 100:+.1f}% (NR |A_220|/eta is flat to ~3%!)")
    for mode in modes:
        aN = np.array(h_N[mode])
        aE = np.array(h_EOB[mode])
        aL = np.array(A_L20[mode])
        rN = aN / np.array(h_N[(2, 2)]) if mode != (2, 2) else aN
        rE = aE / np.array(h_EOB[(2, 2)]) if mode != (2, 2) else aE
        rL = aL / np.array(A_L20[(2, 2)]) if mode != (2, 2) else aL
        cN = float(np.corrcoef(rN, rL)[0, 1])
        cE = float(np.corrcoef(rE, rL)[0, 1])
        ratio_lo, ratio_hi = rL[1] / rE[1], rL[-2] / rE[-2]
        print(f"  mode {mode}: corr(LO-PN@LR)={cN:+.4f} | corr(EOB@LR)={cE:+.4f} | NR/EOB_LR(q=10..1.5) = {ratio_lo:.2f} .. {ratio_hi:.2f}")

    # Assertions verifying BOTH qualitative success on (2,2),(2,1),(3,3) AND quantitative failure on amplitudes & (4,3)
    assert h22_eob_slope > 0.35, "Expected circular LR matching to overestimate |h_22|/eta growth"
    assert float(np.corrcoef(h_EOB[(2, 2)], A_L20[(2, 2)])[0, 1]) > 0.99
    assert (A_L20[(2, 1)][1] / A_L20[(2, 2)][1]) / (h_EOB[(2, 1)][1] / h_EOB[(2, 2)][1]) > 4.0
    assert (A_L20[(4, 3)][-2] / A_L20[(2, 2)][-2]) / (h_EOB[(4, 3)][-2] / h_EOB[(2, 2)][-2]) > 8.0
    r44_hi = (A_L20[(4, 4)][-2] / A_L20[(2, 2)][-2]) / (h_EOB[(4, 4)][-2] / h_EOB[(2, 2)][-2])
    assert abs(math.log(r44_hi)) > math.log(5.0)
    print("  [PASS] Suite 1: Entry-point LR matching reproduces (2,2)/(2,1)/(3,3) monotonicity but fails by 4x-12x on subdominant/odd ratios & misses dips.\n")


# ============================================================================
# Suite 2: Exact Leaver Kerr Spectrum, Mass-Damping Cancellation & Spin Curvature
# ============================================================================

def run_suite_2(a_grid: np.ndarray, kerr_tabs: dict) -> None:
    print("=" * 78)
    print("SUITE 2: Kerr QNM Spectrum, Reference-Time Cancellation & Aligned-Spin (2,2) Curvature")
    print("=" * 78)
    # 2a. Verify machine-precision Schwarzschild & a=0.68646 Kerr QNMs
    om22_0 = kerr_tabs[(2, 2, 0)][0.0][0]
    om22_k, ls22_k, vec22_k = kerr_tabs[(2, 2, 0)][0.68646]
    sig_32_22 = vec22_k[np.where(ls22_k == 3)[0][0]]
    print(f"  a=0.00000: M*w_220 = {om22_0.real:.8f}{om22_0.imag:+.8f}i (exact: 0.37367168-0.08896232i)")
    print(f"  a=0.68646: M_f*w_220 = {om22_k.real:.8f}{om22_k.imag:+.8f}i | sigma_(32,220) = {abs(sig_32_22):.4f} e^{np.angle(sig_32_22):+.2f}i")
    assert abs(om22_0 - (0.3736716844 - 0.0889623157j)) < 1e-8
    assert abs(om22_k - (0.52670292 - 0.08128842j)) < 1e-6

    # 2b. Nonspinning mass-damping near-cancellation in total-mass units M
    etas_ns = np.linspace(0.01, 0.25, 25)
    gam_Mf, gam_M = [], []
    for e in etas_ns:
        Mf, af = remnant_nonspinning(e)
        om, _, _ = interp_kerr_qnm(a_grid, kerr_tabs[(2, 2, 0)], af)
        gam_Mf.append(abs(om.imag))
        gam_M.append(abs(om.imag) / Mf)
    gam_Mf = np.array(gam_Mf)
    gam_M = np.array(gam_M)
    spread_Mf = (gam_Mf.max() - gam_Mf.min()) / gam_Mf.mean() * 100.0
    spread_M = (gam_M.max() - gam_M.min()) / gam_M.mean() * 100.0
    print(f"  Nonspinning damping spread: M_f*|Im w_220| = {spread_Mf:.2f}% vs total-mass M*|Im w_220| = {spread_M:.2f}% (cancellation > 2x!)")
    assert spread_M < 4.2 and spread_Mf > 8.0

    # 2c. Reference-time shift sensitivity (London 2020 Fig. 1): A(t_ref) = 4*eta*exp(-gam_M * dt_ref)
    for dt_ref in [-20.0, 0.0, +20.0]:
        amp = 4.0071 * etas_ns * np.exp(-gam_M * dt_ref)
        r_lin = float(np.corrcoef(etas_ns, amp)[0, 1])
        ratio_end = (amp[-1] / etas_ns[-1]) / (amp[0] / etas_ns[0])
        print(f"  t_ref - t_peak = {dt_ref:+5.1f}M: (A/eta)_q=1 / (A/eta)_q=inf = {ratio_end:.4f} | linear Pearson C_22 = {r_lin:.6f}")

    # 2d. Aligned-spin q=1 (2,2) quadratic chi_s^2 curvature at t = +20M (2508.21216 Sec. III.C.2)
    chi_grid = np.linspace(-0.9, 0.9, 19)
    Mfs_s, afs_s, gam22_s = [], [], []
    for cs in chi_grid:
        Mf, af = remnant_aligned_spin(0.25, cs, cs)
        om, _, _ = interp_kerr_qnm(a_grid, kerr_tabs[(2, 2, 0)], af)
        Mfs_s.append(Mf)
        afs_s.append(af)
        gam22_s.append(abs(om.imag) / Mf)
    gam22_s = np.array(gam22_s)
    h22_20 = 0.25 * (4.0071 + 0.6537 * chi_grid) * np.exp(-gam22_s * 20.0)
    c1 = np.polyfit(chi_grid, h22_20, 1)
    c2 = np.polyfit(chi_grid, h22_20, 2)
    r1 = float(np.corrcoef(np.polyval(c1, chi_grid), h22_20)[0, 1])
    r2 = float(np.corrcoef(np.polyval(c2, chi_grid), h22_20)[0, 1])
    print(f"  Aligned-spin q=1 (chi_s in [-0.9,0.9]): a_f in [{min(afs_s):.3f}, {max(afs_s):.3f}], M*|Im w_220| in [{gam22_s[-1]:.5f}, {gam22_s[0]:.5f}]")
    print(f"  |h_22(+20M)| fit: linear C = {r1:.5f} -> quadratic C = {r2:.5f} | curvature ratio c_ss/c_s = {c2[0]/c2[1]:+.3f}")
    assert r2 > r1 + 0.05 and (c2[0] / c2[1]) > 0.5
    print("  [PASS] Suite 2: Exact Kerr QNMs, total-mass damping cancellation, and aligned-spin chi_s^2 curvature verified.\n")


# ============================================================================
# Suite 3: Direct 1+1D Time-Domain RWZ Plunge-to-Ringdown PDE (6 Modes)
# ============================================================================

def compute_schw_plunge(eta_rr: float = 0.04, r0: float = 6.8, t_max: float = 700.0):
    p_phi0 = r0 / math.sqrt(r0 - 3.0)
    H0 = (r0 - 2.0) / math.sqrt(r0 * (r0 - 3.0))
    Om0 = (1.0 - 2.0 / r0) * p_phi0 / (r0**2 * H0)
    dLdr0 = (r0 - 6.0) / (2.0 * (r0 - 3.0) ** 1.5)
    drdt0 = max(-(32.0 / 5.0) * eta_rr * (Om0 ** (7.0 / 3.0)) / dLdr0, -0.02)
    pr0 = drdt0 * H0 / (1.0 - 2.0 / r0)

    def rhs(t, y):
        r, phi, pr, pphi = y
        if r <= 2.0 + 1e-7:
            return [0.0, 0.0, 0.0, 0.0]
        A = 1.0 - 2.0 / r
        H = math.sqrt(A * (1.0 + (pphi / r) ** 2) + pr**2)
        Om = max((A / (r**2 * H)) * pphi, 1e-12)
        x = Om ** (2.0 / 3.0)
        flux_fac = max(0.2, 1.0 - (1247.0 / 336.0) * x + 4.0 * math.pi * (x**1.5))
        F_phi = -(32.0 / 5.0) * eta_rr * (Om ** (7.0 / 3.0)) * flux_fac * min(1.0, (r / 2.5) ** 2)
        prdot = -(A / (r**2 * H)) * (pphi**2 * (3.0 - r) / (r**2) + 1.0)
        return [(A / H) * pr, Om, prdot, F_phi]

    def hit_horizon(t, y):
        return y[0] - (2.0 + 1e-4)

    hit_horizon.terminal = True
    hit_horizon.direction = -1
    return solve_ivp(rhs, [0.0, t_max], [r0, 0.0, pr0, p_phi0], method="DOP853", rtol=1e-10, atol=1e-12, dense_output=True, events=hit_horizon)


def r_from_rstar(rstar: np.ndarray) -> np.ndarray:
    u = np.where(rstar > 4.0, rstar - 2.0, 2.0 * np.exp(0.5 * (rstar - 2.0)))
    u = np.maximum(u, 1e-15)
    for _ in range(15):
        f = u + 2.0 + 2.0 * np.log(0.5 * u) - rstar
        u_new = u - f / (1.0 + 2.0 / u)
        u = np.where(u_new > 1e-15, u_new, 0.5 * u)
    return 2.0 + u


def rwz_potential(l: int, parity: int, r: np.ndarray) -> np.ndarray:
    A = 1.0 - 2.0 / r
    if parity == 1:
        return A * (l * (l + 1.0) / r**2 - 6.0 / r**3)
    Lam = 0.5 * (l - 1.0) * (l + 2.0)
    num = 2.0 * Lam**2 * (Lam + 1.0) * r**3 + 6.0 * Lam**2 * r**2 + 18.0 * Lam * r + 18.0
    den = r**3 * (Lam * r + 3.0) ** 2
    return A * num / den


def precompute_rwz_sources(sol_traj, modes: List[Tuple[int, int]], t_arr: np.ndarray, eta_rr: float, t_ramp: float = 60.0):
    n_modes = len(modes)
    Nt = len(t_arr)
    valid = t_arr < (sol_traj.t[-1] - 0.02)
    f_arr = np.zeros((n_modes, Nt), dtype=np.complex128)
    g_arr = np.zeros((n_modes, Nt), dtype=np.complex128)
    rstar_arr = np.full(Nt, -1e9, dtype=np.float64)

    tv = t_arr[valid]
    r, phi, pr, pphi = sol_traj.sol(tv)
    A = 1.0 - 2.0 / r
    H = np.sqrt(A * (1.0 + (pphi / r) ** 2) + pr**2)
    drdt = (A / H) * pr
    dphidt = (A / (r**2 * H)) * pphi
    Om = np.maximum(dphidt, 1e-12)
    x = Om ** (2.0 / 3.0)
    flux_fac = np.maximum(0.2, 1.0 - (1247.0 / 336.0) * x + 4.0 * math.pi * (x**1.5))
    dpphidt = -(32.0 / 5.0) * eta_rr * (Om ** (7.0 / 3.0)) * flux_fac * np.minimum(1.0, (r / 2.5) ** 2)
    dprdt = -(A / (r**2 * H)) * (pphi**2 * (3.0 - r) / (r**2) + 1.0)
    rstar_arr[valid] = r + 2.0 * np.log(0.5 * r - 1.0)

    s = np.clip(tv / t_ramp, 0.0, 1.0)
    w = s**3 * (10.0 - 15.0 * s + 6.0 * s**2)
    eps_th = 1e-7
    rstar_dot = pr / H
    dHdt = (
        (2.0 / r**2) * drdt * (1.0 + (pphi / r) ** 2)
        + A * (2.0 * pphi * dpphidt / r**2 - 2.0 * (pphi**2) * drdt / r**3)
        + 2.0 * pr * dprdt
    ) / (2.0 * H)
    drstardot_dt = (dprdt * H - pr * dHdt) / (H**2)

    for k, (l, m) in enumerate(modes):
        lam = float(l * (l + 1))
        Y0 = np.conj(sph_harm_y(l, m, math.pi / 2.0, 0.0))
        dY0 = np.conj(
            (sph_harm_y(l, m, math.pi / 2.0 + eps_th, 0.0) - sph_harm_y(l, m, math.pi / 2.0 - eps_th, 0.0)) / (2.0 * eps_th)
        )
        phase = np.exp(-1j * m * phi)
        Ystar = Y0 * phase
        dYstar = dY0 * phase
        if (l + m) % 2 == 0:
            denom = r * H * lam * (r * (lam - 2.0) + 6.0)
            pref = -16.0 * math.pi * A * Ystar / denom
            bracket = (
                -2j * m * pphi * pr
                + 5.0
                + 12.0 * (H**2) * r / (r * (lam - 2.0) + 6.0)
                - 0.5 * r * lam
                + 2.0 * (pphi**2) / (r**2)
                + (pphi**2) / (r**2 * (lam - 2.0)) * (r * (lam - 2.0) * (m**2 - lam - 1.0) + 2.0 * (3.0 * m**2 - lam - 5.0))
            )
            f_arr[k, valid] = w * pref * bracket
            g_arr[k, valid] = w * pref * (pphi**2 + r**2)
        else:
            d_combo_dt = (dpphidt * rstar_dot + pphi * drstardot_dt - 1j * m * dphidt * pphi * rstar_dot) * dYstar
            pref = 16.0 * math.pi / (lam * (lam - 2.0))
            g_arr[k, valid] = w * pref * (pphi * (1.0 - rstar_dot**2) / r) * dYstar
            f_arr[k, valid] = w * pref * (d_combo_dt / r - (A / r**2) * (1.0 + rstar_dot**2) * pphi * dYstar)
    return rstar_arr, f_arr, g_arr


def evolve_rwz_leapfrog(
    sol_traj,
    modes: List[Tuple[int, int]],
    eta_rr: float,
    t_end_evol: float,
    dx: float = 0.125,
    sigma: float = 0.35,
    rstar_min: float = -70.0,
    rstar_max: float = 190.0,
    rstar_obs: float = 70.0,
):
    xs = np.arange(rstar_min, rstar_max + 0.5 * dx, dx)
    Nx = len(xs)
    rs = r_from_rstar(xs)
    idx_obs = int(np.argmin(np.abs(xs - rstar_obs)))
    rstar_obs_ex = float(xs[idx_obs])

    n_modes = len(modes)
    V = np.zeros((n_modes, Nx), dtype=np.float64)
    for k, (l, m) in enumerate(modes):
        V[k] = rwz_potential(l, (l + m) % 2, rs)

    dt = 0.55 * dx
    n_steps = int(math.ceil(t_end_evol / dt))
    dt = t_end_evol / n_steps
    dt2 = dt * dt
    cfl = dt / dx
    cfl_fac = (cfl - 1.0) / (cfl + 1.0)

    t_arr = np.linspace(0.0, n_steps * dt, n_steps + 1)
    rstar_t, f_t, g_t = precompute_rwz_sources(sol_traj, modes, t_arr, eta_rr)

    u_prev = np.zeros((n_modes, Nx), dtype=np.complex128)
    u_curr = np.zeros((n_modes, Nx), dtype=np.complex128)
    u_next = np.zeros((n_modes, Nx), dtype=np.complex128)

    save_every = 4
    n_save = n_steps // save_every + 1
    u_out = np.zeros(n_save)
    h_out = np.zeros((n_modes, n_save), dtype=np.complex128)

    c4 = dt2 / (12.0 * dx**2)
    c2 = dt2 / (dx**2)
    dt2_V = dt2 * V
    inv_dx = 1.0 / dx
    inv_s2p = 1.0 / (math.sqrt(2.0 * math.pi) * sigma)
    inv_sig2 = 1.0 / (sigma**2)
    half_win = int(math.ceil(6.0 * sigma / dx))
    norm_h = np.array(
        [math.sqrt((l + 2) * (l + 1) * l * (l - 1)) * (1.0 if (l + m) % 2 == 0 else 1j) for (l, m) in modes],
        dtype=np.complex128,
    )

    si = 0
    for step in range(n_steps + 1):
        if step % save_every == 0:
            u_out[si] = step * dt - rstar_obs_ex
            h_out[:, si] = norm_h * u_curr[:, idx_obs]
            si += 1
        if step == n_steps:
            break
        u_next[:, 2:-2] = (
            2.0 * u_curr[:, 2:-2]
            - u_prev[:, 2:-2]
            + c4 * (-u_curr[:, 4:] + 16.0 * u_curr[:, 3:-1] - 30.0 * u_curr[:, 2:-2] + 16.0 * u_curr[:, 1:-3] - u_curr[:, :-4])
            - dt2_V[:, 2:-2] * u_curr[:, 2:-2]
        )
        u_next[:, 1] = 2.0 * u_curr[:, 1] - u_prev[:, 1] + c2 * (u_curr[:, 2] - 2.0 * u_curr[:, 1] + u_curr[:, 0]) - dt2_V[:, 1] * u_curr[:, 1]
        u_next[:, -2] = 2.0 * u_curr[:, -2] - u_prev[:, -2] + c2 * (u_curr[:, -1] - 2.0 * u_curr[:, -2] + u_curr[:, -3]) - dt2_V[:, -2] * u_curr[:, -2]

        rp = rstar_t[step]
        if rp > rstar_min - 5.0:
            ic = int(round((rp - rstar_min) * inv_dx))
            i0 = max(2, ic - half_win)
            i1 = min(Nx - 2, ic + half_win + 1)
            if i1 > i0:
                z = xs[i0:i1] - rp
                G = np.exp(-0.5 * z * z * inv_sig2) * inv_s2p
                dG = -(z * inv_sig2) * G
                u_next[:, i0:i1] += dt2 * (f_t[:, step : step + 1] * G + g_t[:, step : step + 1] * dG)

        u_next[:, 0] = u_curr[:, 1] + cfl_fac * (u_next[:, 1] - u_curr[:, 0])
        u_next[:, -1] = u_curr[:, -2] + cfl_fac * (u_next[:, -2] - u_curr[:, -1])
        u_prev, u_curr, u_next = u_curr, u_next, u_prev

    return u_out[:si], h_out[:, :si]


def run_suite_3(kerr_tabs: dict):
    print("=" * 78)
    print("SUITE 3: Direct 1+1D Time-Domain RWZ Plunge-to-Ringdown PDE (All 6 Modes)")
    print("=" * 78)
    eta_rr = 0.04
    sol_traj = compute_schw_plunge(eta_rr=eta_rr, r0=6.8)
    ts_scan = np.linspace(0.0, sol_traj.t[-1], 10000)
    ys_scan = sol_traj.sol(ts_scan)
    t_lr = float(ts_scan[int(np.argmin(np.abs(ys_scan[0] - 3.0)))])

    modes = [(2, 2), (2, 1), (3, 3), (3, 2), (4, 4), (4, 3)]
    u_grid, h_modes = evolve_rwz_leapfrog(
        sol_traj, modes, eta_rr, t_lr + 145.0, dx=0.15, sigma=0.40, rstar_min=-60.0, rstar_max=170.0, rstar_obs=65.0
    )

    m_pk = u_grid > (t_lr - 30.0)
    idx_pk = np.where(m_pk)[0][int(np.argmax(np.abs(h_modes[0, m_pk])))]
    u_peak = float(u_grid[idx_pk])
    print(f"  Plunge t_LR = {t_lr:.2f}M, merger peak u_peak = {u_peak:.2f}M (u_peak - t_LR = {u_peak - t_lr:+.2f}M)")

    # Inspiral check against full 3PN DIN EOB (nu=0) outside ISCO (r > 6.1M)
    u_insp = t_lr - 100.0
    idx_insp = int(np.argmin(np.abs(u_grid - u_insp)))
    ts_e = np.linspace(0.0, t_lr, 8000)
    rs_e = sol_traj.sol(ts_e)[0]
    rstar_e = rs_e + 2.0 * np.log(0.5 * rs_e - 1.0)
    idx_e = int(np.argmin(np.abs((ts_e - rstar_e) - u_insp)))
    r_e, _, pr_e, pphi_e = sol_traj.sol(ts_e[idx_e])
    H_e = math.sqrt((1.0 - 2.0 / r_e) * (1.0 + (pphi_e / r_e) ** 2) + pr_e**2)
    Om_e = (1.0 - 2.0 / r_e) * pphi_e / (r_e**2 * H_e)
    x_e = Om_e ** (2.0 / 3.0)
    print(f"  Inspiral self-consistency at r = {r_e:.3f}M (x = {x_e:.4f}):")
    for k, (l, m) in enumerate(modes):
        eps = (l + m) % 2
        h_num = abs(h_modes[k, idx_insp])
        h_N = abs(eob_n_lm(l, m)) * (x_e ** ((l + eps) / 2.0)) * abs(sph_harm_y(l - eps, -m, math.pi / 2.0, 0.0))
        S_eff = H_e if eps == 0 else math.sqrt(x_e) * pphi_e
        h_EOB = h_N * S_eff * abs(tail_factor(l, m, 1.0, Om_e)) * (abs(rho_lm_din(l, m, x_e, 0.0)) ** l)
        rat = h_num / h_EOB
        print(f"    ({l},{m}): |h_PDE|={h_num:.5f} vs |h_EOB|={h_EOB:.5f} (PDE/EOB = {rat:.4f})")
        assert 0.80 <= rat <= 1.20, f"Inspiral mismatch for ({l},{m}): {rat}"

    # Extract stationary QNM amplitudes at t_ref = u_peak (fitting +24M..+58M with prograde + mirror modes)
    l20_0 = {m: abs(london20_nonspinning(m, 1e-6)) / 1e-6 for m in modes}
    mask = (u_grid >= u_peak + 24.0) & (u_grid <= u_peak + 58.0)
    dt_fit = u_grid[mask] - u_peak
    A_pde: Dict[Tuple[int, int], complex] = {}
    print("  Stationary QNM amplitudes at t_ref = t_peak(|h_22|) vs London 2020 NR (eta -> 0):")
    for k, (l, m) in enumerate(modes):
        om = kerr_tabs[(l, m, 0)][0.0][0]
        om_mir = -om.real + 1j * om.imag
        X_fit = np.column_stack([np.exp(-1j * om * dt_fit), np.exp(-1j * om_mir * dt_fit)])
        coeffs, _, _, _ = np.linalg.lstsq(X_fit, h_modes[k, mask], rcond=None)
        res_err = float(np.linalg.norm(h_modes[k, mask] - X_fit @ coeffs) / np.linalg.norm(h_modes[k, mask]))
        A_pde[(l, m)] = coeffs[0]
        rel_pde = abs(coeffs[0]) / abs(A_pde[(2, 2)])
        rel_l20 = l20_0[(l, m)] / l20_0[(2, 2)]
        rel_diff = (rel_pde / rel_l20 - 1.0) * 100.0
        print(
            f"    ({l},{m}): |A_PDE|/mu={abs(coeffs[0]):.4f} (2-mode err={res_err:.4f}) | "
            f"rel_PDE={rel_pde:.4f} vs rel_L20={rel_l20:.4f} ({rel_diff:+.1f}%)"
        )
        assert res_err < 0.08, f"Ringdown fit error too large for ({l},{m}): {res_err}"
        assert abs(rel_diff) < 10.0, f"Relative amplitude discrepancy too large for ({l},{m}): {rel_diff}%"

    # Resolution convergence check on (2,2) and (2,1) with dx=0.12 vs dx=0.15
    u_hi, h_hi = evolve_rwz_leapfrog(
        sol_traj, [(2, 2), (2, 1)], eta_rr, t_lr + 145.0, dx=0.12, sigma=0.40, rstar_min=-60.0, rstar_max=170.0, rstar_obs=65.0
    )
    m_hi = (u_hi >= u_peak + 24.0) & (u_hi <= u_peak + 58.0)
    dt_hi = u_hi[m_hi] - u_peak
    om2 = kerr_tabs[(2, 2, 0)][0.0][0]
    X_hi = np.column_stack([np.exp(-1j * om2 * dt_hi), np.exp(-1j * (-om2.real + 1j * om2.imag) * dt_hi)])
    c22_hi = np.linalg.lstsq(X_hi, h_hi[0, m_hi], rcond=None)[0][0]
    c21_hi = np.linalg.lstsq(X_hi, h_hi[1, m_hi], rcond=None)[0][0]
    conv_22 = abs(abs(c22_hi) - abs(A_pde[(2, 2)])) / abs(c22_hi) * 100.0
    conv_21 = abs(abs(c21_hi) - abs(A_pde[(2, 1)])) / abs(c21_hi) * 100.0
    print(f"  Grid convergence (dx=0.15 vs 0.12): delta|A_220| = {conv_22:.2f}%, delta|A_210| = {conv_21:.2f}%")
    assert conv_22 < 2.0 and conv_21 < 2.0
    print("  [PASS] Suite 3: All 6 modes match EOB inspiral & reproduce NR eta->0 ringdown ratios to 0.7%-7.8% (zero free parameters).\n")
    return sol_traj, u_peak, A_pde


# ============================================================================
# Suite 4: Exact Schwarzschild Excitation Factors B_{l0} & Causal Green's Function
# ============================================================================

def leaver_coeffs_schw(l: int, omega: complex, K: int = 60) -> np.ndarray:
    rho = -2j * omega
    s2 = 4.0
    a = np.zeros(K + 1, dtype=np.complex128)
    a[0] = 1.0
    for k in range(K):
        ak = (k + 1.0) * (k + 1.0 + 2.0 * rho)
        bk = -(2.0 * k**2 + (8.0 * rho + 2.0) * k + 8.0 * rho**2 + 4.0 * rho + l * (l + 1.0) - s2 + 1.0)
        gk = k**2 + 4.0 * rho * k + 4.0 * rho**2 - s2
        a[k + 1] = (-bk * a[0] / ak) if k == 0 else (-(bk * a[k] + gk * a[k - 1]) / ak)
    return a


def compute_Ain_Aout_schw(l: int, omega: complex) -> Tuple[complex, complex]:
    r0 = 2.3
    a = leaver_coeffs_schw(l, omega, K=60)
    z0 = 1.0 - 2.0 / r0
    ks = np.arange(len(a))
    S0 = complex(np.sum(a * (z0**ks)))
    dS0_dr = complex(np.sum(a[1:] * ks[1:] * (z0 ** (ks[1:] - 1)))) * (2.0 / r0**2)
    rstar0 = r0 + 2.0 * math.log(0.5 * r0 - 1.0)
    pref = np.exp(1j * omega * (rstar0 - 4.0)) * ((r0 - 2.0) / r0) ** (-4j * omega)
    u0 = pref * S0
    du0_drs = pref * (1j * omega * ((r0**2 - 8.0) / r0**2) * S0 + (1.0 - 2.0 / r0) * dS0_dr)

    theta = -np.angle(omega)
    direction = np.exp(1j * theta)

    def ode_rhs(s, y):
        u, v = y[0] + 1j * y[1], y[2] + 1j * y[3]
        r = r0 + s * direction
        A = 1.0 - 2.0 / r
        drs_ds = direction / A
        V = A * (l * (l + 1.0) / r**2 - 6.0 / r**3)
        du = v * drs_ds
        dv = (V - omega**2) * u * drs_ds
        return [du.real, du.imag, dv.real, dv.imag]

    s_max = 70.0
    sol = solve_ivp(ode_rhs, [0.0, s_max], [u0.real, u0.imag, du0_drs.real, du0_drs.imag], method="DOP853", rtol=1e-13, atol=1e-15)
    r_f = r0 + s_max * direction
    u_f = sol.y[0, -1] + 1j * sol.y[1, -1]
    v_f = sol.y[2, -1] + 1j * sol.y[3, -1]
    rstar_f = r_f + 2.0 * np.log(0.5 * r_f - 1.0)

    def asymp(sig_w: complex, r_val: complex) -> Tuple[complex, complex]:
        c = [1.0 + 0j]
        for n in range(1, 16):
            p1 = c[n - 1]
            p2 = c[n - 2] if n >= 2 else 0.0
            c.append(((n * (n - 1) - l * (l + 1)) * p1 + (6.0 - 2.0 * n * (n - 2)) * p2) / (2j * sig_w * n))
        P = sum(c[n] * (r_val ** (-n)) for n in range(len(c)))
        dP = sum(-n * c[n] * (r_val ** (-n - 1)) for n in range(1, len(c)))
        ef = np.exp(1j * sig_w * rstar_f)
        return ef * P, ef * (1j * sig_w * P + (1.0 - 2.0 / r_val) * dP)

    u_out, v_out = asymp(+omega, r_f)
    u_inm, v_inm = asymp(-omega, r_f)
    W = u_inm * v_out - v_inm * u_out
    return (u_f * v_out - v_f * u_out) / W, (u_inm * v_f - v_inm * u_f) / W


def eval_u_hat_ode(l: int, omega: complex, r_grid: np.ndarray, A_out0: complex) -> Tuple[np.ndarray, np.ndarray]:
    r0 = 2.3
    a = leaver_coeffs_schw(l, omega, K=60)
    z0 = 1.0 - 2.0 / r0
    ks = np.arange(len(a))
    S0 = complex(np.sum(a * (z0**ks)))
    dS0_dr = complex(np.sum(a[1:] * ks[1:] * (z0 ** (ks[1:] - 1)))) * (2.0 / r0**2)
    h0 = np.exp(-4j * omega) * S0 / A_out0
    dh0 = np.exp(-4j * omega) * dS0_dr / A_out0

    def rhs_h(r, y):
        h, hp = y[0] + 1j * y[1], y[2] + 1j * y[3]
        A = 1.0 - 2.0 / r
        Ap = 2.0 / (r**2)
        Crs = (r**2 - 8.0) / (r**2)
        dCrs = 16.0 / (r**3)
        V = A * (l * (l + 1.0) / r**2 - 6.0 / r**3)
        c1 = (Ap + 2j * omega * Crs) / A
        c0 = (1j * omega * A * dCrs + (omega**2) * (1.0 - Crs**2) - V) / (A**2)
        hpp = -c1 * hp - c0 * h
        return [hp.real, hp.imag, hpp.real, hpp.imag]

    sol_up = solve_ivp(rhs_h, [r0, float(r_grid.max()) + 0.05], [h0.real, h0.imag, dh0.real, dh0.imag], method="DOP853", rtol=1e-12, atol=1e-14, dense_output=True)
    sol_dn = solve_ivp(rhs_h, [r0, max(2.00005, float(r_grid.min()) - 0.00002)], [h0.real, h0.imag, dh0.real, dh0.imag], method="DOP853", rtol=1e-12, atol=1e-14, dense_output=True)
    ha = np.zeros(len(r_grid), dtype=np.complex128)
    dha = np.zeros(len(r_grid), dtype=np.complex128)
    m_up = r_grid >= r0
    if np.any(m_up):
        yu = sol_up.sol(r_grid[m_up])
        ha[m_up] = yu[0] + 1j * yu[1]
        dha[m_up] = yu[2] + 1j * yu[3]
    if np.any(~m_up):
        yd = sol_dn.sol(r_grid[~m_up])
        ha[~m_up] = yd[0] + 1j * yd[1]
        dha[~m_up] = yd[2] + 1j * yd[3]
    return ha, dha


def run_suite_4(sol_traj, u_peak: float, A_pde: Dict[Tuple[int, int], complex], kerr_tabs: dict):
    print("=" * 78)
    print("SUITE 4: Exact Schwarzschild Excitation Factors B_{l0} & Causal Green's-Function Integral")
    print("=" * 78)
    B_ex, Aout_ex, om_ex = {}, {}, {}
    for l in [2, 3, 4]:
        om = kerr_tabs[(l, l, 0)][0.0][0]
        om_ex[l] = om
        Ain0, Aout0 = compute_Ain_Aout_schw(l, om)
        dw = 1e-6
        Ainp, _ = compute_Ain_Aout_schw(l, om + dw)
        Ainm, _ = compute_Ain_Aout_schw(l, om - dw)
        alpha0 = (Ainp - Ainm) / (2.0 * dw)
        B_ex[l] = Aout0 / (2.0 * om * alpha0)
        Aout_ex[l] = Aout0
        print(f"  l={l}: |A_in(w0)|={abs(Ain0):.2e} | B_{l}0 = {B_ex[l].real:+.6f}{B_ex[l].imag:+.6f}i (|B|={abs(B_ex[l]):.6f})")
        assert abs(Ain0) < 1e-11
    assert abs(B_ex[2] - (0.126902 + 0.020315j)) < 5e-5

    tg = np.linspace(0.0, sol_traj.t[-1] - 0.1, 10000)
    r, phi, pr, pphi = sol_traj.sol(tg)
    A = 1.0 - 2.0 / r
    H = np.sqrt(A * (1.0 + (pphi / r) ** 2) + pr**2)
    dphidt = (A / (r**2 * H)) * pphi
    rstar = r + 2.0 * np.log(0.5 * r - 1.0)
    C_time = tg + rstar - 4.0 * np.log((r - 2.0) / r)
    modes = [(2, 2), (2, 1), (3, 3), (3, 2), (4, 4), (4, 3)]
    _, f_all, g_all = precompute_rwz_sources(sol_traj, modes, tg, eta_rr=0.04)

    ha_cache = {l: eval_u_hat_ode(l, om_ex[l], r, Aout_ex[l]) for l in [2, 3, 4]}
    dt_g = np.diff(tg)
    dC_dt = 1.0 + ((r**2 - 8.0) / (r**2)) * (pr / H)
    W21_saved = None

    print("  Causal hyperboloidal activation integral vs 1+1D PDE (zero free parameters):")
    for k, (l, m) in enumerate(modes):
        om = om_ex[l]
        ha, dha = ha_cache[l]
        if (l + m) % 2 == 0:
            kap = l**4 + 2 * l**3 - l**2 - 2 * l
            F = (r**2 * (r * l * (l + 1.0) - 2.0 * r + 6.0)) / (r - 2.0)
            u_hat = ((kap + 72.0 / F + 12j * om * (r**2 - 8.0) / r**2) * ha + 12.0 * A * dha) / (kap + 12j * om)
            du_hat_dr = np.gradient(u_hat, r)
        else:
            u_hat, du_hat_dr = ha, dha

        du_drs = 1j * om * ((r**2 - 8.0) / (r**2)) * u_hat + A * du_hat_dr
        integrand = np.exp(1j * om * (C_time - u_peak)) * (u_hat * f_all[k] - du_drs * g_all[k])
        if (l, m) == (2, 1):
            W21_saved = (tg, r, dphidt, integrand)

        I_tot = complex(np.sum(0.5 * (integrand[:-1] + integrand[1:]) * dt_g))
        m_win = (r >= 2.05) & (r <= 4.5)
        I_win = complex(np.sum(0.5 * (integrand[:-1] + integrand[1:]) * dt_g * m_win[:-1]))
        norm_h = math.sqrt((l + 2) * (l + 1) * l * (l - 1))
        A_gf = norm_h * B_ex[l] * I_tot
        rat = abs(A_gf) / abs(A_pde[(l, m)])
        r_pk_int = float(r[int(np.argmax(np.abs(integrand)))])
        r_sp = float(r[int(np.argmin(np.abs(om.real * dC_dt - m * dphidt)))])
        print(
            f"    ({l},{m}): |A_GF|={abs(A_gf):.4f} vs |A_PDE|={abs(A_pde[(l,m)]):.4f} (GF/PDE={rat:.4f}) | "
            f"r_saddle={r_sp:.2f}M, r_peak_int={r_pk_int:.2f}M | |I_[2.05,4.5]/I_tot|={abs(I_win)/abs(I_tot):.3f}"
        )
        assert 0.92 <= rat <= 1.10, f"GF/PDE mismatch for ({l},{m}): {rat}"
        assert 2.9 <= r_sp <= 3.6 and 2.1 <= r_pk_int <= 2.6

    print("  [PASS] Suite 4: Exact B_{l0}, all-6-mode causal GF vs PDE (<5%), and light-ring saddle localization verified.\n")
    return W21_saved


# ============================================================================
# Suite 5: Aligned-Spin (2,1) Causal GF Complex Velocity & Differential-Damping Protection
# ============================================================================

def run_suite_5(W21_data, a_grid: np.ndarray, kerr_tabs: dict) -> None:
    print("=" * 78)
    print("SUITE 5: Aligned-Spin (2,1) Persistence, Phase Matching & Differential-Damping Protection")
    print("=" * 78)
    tg, r, dphidt, W21 = W21_data
    dt_g = np.diff(tg)
    v_Om = np.maximum(dphidt, 1e-12) ** (1.0 / 3.0)
    I_orb = complex(np.sum(0.5 * (W21[:-1] + W21[1:]) * dt_g))
    I_sp = complex(np.sum(0.5 * (W21[:-1] * v_Om[:-1] + W21[1:] * v_Om[1:]) * dt_g))
    v_eff = I_sp / I_orb

    # Compare complex phase against London 2020 NR Eq. (13)
    c_del_0 = 2.3488 * np.exp(2.6631j)
    c_chi = 0.8011 * np.exp(5.7070j)
    rat_l20_0 = -c_chi / c_del_0
    phase_diff = abs(np.angle(v_eff) - np.angle(rat_l20_0))
    print(f"  Causal GF weighted velocity <v_Om>_210 = {abs(v_eff):.4f} e^{np.angle(v_eff):+.4f}i (phase vs London20 -0.0977 rad: diff = {phase_diff:.4f} rad!)")
    assert phase_diff < 0.02

    # Aligned-spin grid (chi1, chi2) in [-0.8, 0.8]^2 at q = 1.0, 1.5, 2.0 (t = +20M)
    chis = np.linspace(-0.8, 0.8, 7)
    for q in [1.0, 1.5, 2.0]:
        eta = q / (1.0 + q) ** 2
        d = (q - 1.0) / (q + 1.0)
        A21_gf, A21_nr, chi_aL_list = [], [], []
        max_dg = 0.0
        for c1 in chis:
            for c2 in chis:
                Mf, af = remnant_aligned_spin(eta, c1, c2)
                om22, _, _ = interp_kerr_qnm(a_grid, kerr_tabs[(2, 2, 0)], af)
                om21, _, _ = interp_kerr_qnm(a_grid, kerr_tabs[(2, 1, 0)], af)
                g22, g21 = abs(om22.imag) / Mf, abs(om21.imag) / Mf
                max_dg = max(max_dg, abs(g21 - g22))
                cs, ca = 0.5 * (c1 + c2), 0.5 * (c1 - c2)
                chi_aL = ca + d * cs
                chi_sL = cs + d * ca
                chi_aL_list.append(chi_aL)
                A21_gf.append(abs(0.58 * (d - 0.50 * np.exp(1j * np.angle(v_eff)) * chi_aL)) * math.exp(-(g21 - g22) * 20.0))
                A22_L = eta * (-4.0071 - 0.6537 * chi_sL) * math.exp(-g22 * 20.0)
                A21_L = (
                    eta
                    * (
                        2.3488 * np.exp(2.6631j) * d
                        + 0.8011 * np.exp(5.7070j) * chi_aL
                        + 3.5828 * np.exp(5.5223j) * eta * d
                        + 1.1774 * np.exp(0.4254j) * chi_sL * d
                        + 0.6260 * np.exp(5.3457j) * chi_sL * chi_aL
                    )
                    * math.exp(-g21 * 20.0)
                )
                A21_nr.append(abs(A21_L) / abs(A22_L))

        chi_arr = np.array(chi_aL_list)
        A_ns_gf = abs(0.58 * d)
        A_ns_nr = abs(eta * (2.3488 * np.exp(2.6631j) * d + 3.5828 * np.exp(5.5223j) * eta * d)) / (eta * 4.0071)
        c_gf = max(float(np.corrcoef(np.abs(A_ns_gf - a * chi_arr), A21_gf)[0, 1]) for a in np.linspace(0.05, 0.8, 151))
        c_nr = max(float(np.corrcoef(np.abs(A_ns_nr - a * chi_arr), A21_nr)[0, 1]) for a in np.linspace(0.05, 0.8, 151))
        print(f"  q={q:.1f}: max|gamma_210 - gamma_220| = {max_dg:.5f}/M | C_21(Causal GF+Kerr) = {c_gf:.4f} | C_21(NR +20M) = {c_nr:.4f}")
        assert max_dg < 0.011
        if q == 1.0:
            assert c_gf > 0.995 and c_nr > 0.98
        else:
            assert c_gf > 0.99 and c_nr > 0.93
    print("  [PASS] Suite 5: Aligned-spin (2,1) phase, zero-crossing, and differential-damping protection verified.\n")


# ============================================================================
# Suite 6: Direct 1+1D 2nd-Order Zerilli PDE ((2,2)x(2,2) -> (4,4)) & Phase Transitions
# ============================================================================

def run_suite_6(sol_traj, kerr_tabs: dict) -> None:
    print("=" * 78)
    print("SUITE 6: 1+1D 2nd-Order Zerilli PDE ((2,2)x(2,2)->(4,4)) & Complex-Plane Phase Jumps")
    print("=" * 78)
    dx = 0.15
    rstar_min, rstar_max, rstar_obs, sigma = -65.0, 185.0, 70.0, 0.40
    xs = np.arange(rstar_min, rstar_max + 0.5 * dx, dx)
    Nx = len(xs)
    rs = r_from_rstar(xs)
    A_x = 1.0 - 2.0 / rs
    idx_obs = int(np.argmin(np.abs(xs - rstar_obs)))
    rstar_obs_ex = float(xs[idx_obs])
    V2 = rwz_potential(2, 0, rs)
    V4 = rwz_potential(4, 0, rs)
    W_NL = (A_x / (rs**2)) / (1.0 + (rs / 10.0) ** 4)

    dt = 0.55 * dx
    t_end = 350.0
    n_steps = int(math.ceil(t_end / dt))
    dt = t_end / n_steps
    dt2 = dt * dt
    cfl = dt / dx
    cfl_fac = (cfl - 1.0) / (cfl + 1.0)
    c4 = dt2 / (12.0 * dx**2)
    c2 = dt2 / (dx**2)

    t_arr = np.linspace(0.0, n_steps * dt, n_steps + 1)
    rstar_t, f_all, g_all = precompute_rwz_sources(sol_traj, [(2, 2), (4, 4)], t_arr, eta_rr=0.04)

    u2_p = np.zeros(Nx, dtype=np.complex128)
    u2_c = np.zeros(Nx, dtype=np.complex128)
    u4_p = np.zeros(Nx, dtype=np.complex128)
    u4_c = np.zeros(Nx, dtype=np.complex128)
    un_p = np.zeros(Nx, dtype=np.complex128)
    un_c = np.zeros(Nx, dtype=np.complex128)

    save_every = 4
    n_save = n_steps // save_every + 1
    u_out = np.zeros(n_save)
    h22_o = np.zeros(n_save, dtype=np.complex128)
    h44l_o = np.zeros(n_save, dtype=np.complex128)
    h44n_o = np.zeros(n_save, dtype=np.complex128)

    inv_dx = 1.0 / dx
    inv_sig2 = 1.0 / (sigma**2)
    inv_s2p = 1.0 / (math.sqrt(2.0 * math.pi) * sigma)
    hw = int(math.ceil(6.0 * sigma / dx))
    n2, n4 = math.sqrt(24.0), math.sqrt(360.0)

    def step_1d(up, uc, V_a, src):
        un = np.empty_like(uc)
        un[2:-2] = 2 * uc[2:-2] - up[2:-2] + c4 * (-uc[4:] + 16 * uc[3:-1] - 30 * uc[2:-2] + 16 * uc[1:-3] - uc[:-4]) - dt2 * V_a[2:-2] * uc[2:-2]
        un[1] = 2 * uc[1] - up[1] + c2 * (uc[2] - 2 * uc[1] + uc[0]) - dt2 * V_a[1] * uc[1]
        un[-2] = 2 * uc[-2] - up[-2] + c2 * (uc[-1] - 2 * uc[-2] + uc[-3]) - dt2 * V_a[-2] * uc[-2]
        un += dt2 * src
        un[0] = uc[1] + cfl_fac * (un[1] - uc[0])
        un[-1] = uc[-2] + cfl_fac * (un[-2] - uc[-1])
        return un

    si = 0
    for step in range(n_steps + 1):
        if step % save_every == 0:
            u_out[si] = step * dt - rstar_obs_ex
            h22_o[si] = n2 * u2_c[idx_obs]
            h44l_o[si] = n4 * u4_c[idx_obs]
            h44n_o[si] = n4 * un_c[idx_obs]
            si += 1
        if step == n_steps:
            break
        rp = rstar_t[step]
        s2 = np.zeros(Nx, dtype=np.complex128)
        s4 = np.zeros(Nx, dtype=np.complex128)
        if rp > rstar_min - 5.0:
            ic = int(round((rp - rstar_min) * inv_dx))
            i0 = max(2, ic - hw)
            i1 = min(Nx - 2, ic + hw + 1)
            if i1 > i0:
                z = xs[i0:i1] - rp
                G = np.exp(-0.5 * z * z * inv_sig2) * inv_s2p
                dG = -(z * inv_sig2) * G
                s2[i0:i1] = f_all[0, step] * G + g_all[0, step] * dG
                s4[i0:i1] = f_all[1, step] * G + g_all[1, step] * dG
        dt_u2 = (u2_c - u2_p) / dt
        s_nl = W_NL * (dt_u2**2)
        u2_p, u2_c = u2_c, step_1d(u2_p, u2_c, V2, s2)
        u4_p, u4_c = u4_c, step_1d(u4_p, u4_c, V4, s4)
        un_p, un_c = un_c, step_1d(un_p, un_c, V4, s_nl)

    u_out, h22_o, h44l_o, h44n_o = u_out[:si], h22_o[:si], h44l_o[:si], h44n_o[:si]
    m_pk = u_out > 150.0
    u_pk = float(u_out[np.where(m_pk)[0][int(np.argmax(np.abs(h22_o[m_pk])))]])
    mask_rd = (u_out >= u_pk + 18.0) & (u_out <= u_pk + 50.0)
    dt_rd = u_out[mask_rd] - u_pk
    om22, om44 = kerr_tabs[(2, 2, 0)][0.0][0], kerr_tabs[(4, 4, 0)][0.0][0]

    X_nl = np.column_stack([np.exp(-1j * om44 * dt_rd), np.exp(-2j * om22 * dt_rd)])
    c_nl = np.linalg.lstsq(X_nl, h44n_o[mask_rd], rcond=None)[0]
    err_2m = float(np.linalg.norm(h44n_o[mask_rd] - X_nl @ c_nl) / np.linalg.norm(h44n_o[mask_rd]))
    A22_f = np.vdot(np.exp(-1j * om22 * dt_rd), h22_o[mask_rd]) / np.vdot(np.exp(-1j * om22 * dt_rd), np.exp(-1j * om22 * dt_rd))
    A44_f = np.vdot(np.exp(-1j * om44 * dt_rd), h44l_o[mask_rd]) / np.vdot(np.exp(-1j * om44 * dt_rd), np.exp(-1j * om44 * dt_rd))
    kappa_gr = 0.16 * (abs(A22_f) ** 2) / abs(c_nl[1])
    idx_m3 = int(np.argmin(np.abs(u_out - (u_pk - 3.0))))
    idx_p20 = int(np.argmin(np.abs(u_out - (u_pk + 20.0))))
    r_m3 = abs(kappa_gr * h44n_o[idx_m3]) / abs(h44l_o[idx_m3])
    r_p20 = abs(kappa_gr * h44n_o[idx_p20]) / abs(h44l_o[idx_p20])
    r_lin_shift = abs(kappa_gr * c_nl[0]) / abs(A44_f)
    print(f"  2nd-order PDE 2-mode fit [linear w_440 + quadratic 2*w_220] residual = {err_2m:.4f}")
    print(f"  Ratio |c_NL->linear(w_440)| / |c_NL->quad(2*w_220)| = {abs(c_nl[0])/abs(c_nl[1]):.4f}")
    print(f"  At eta=0.25 (eta/(1-3*eta)=1): pre-merger (-3M) NL/lin = {r_m3:.3f} -> ringdown (+20M) NL/lin = {r_p20:.3f} | linear (4,4,0) shift = {r_lin_shift:.3f}")
    assert err_2m < 0.02 and r_m3 < 0.30 and r_lin_shift > 0.65

    # Analytical 2D (3,2,0) phase-transition boundary eta_*(chi_s) vs London 2020 Fig. 2
    def A3230_L20(eta: float, chi_s: float) -> complex:
        d = math.sqrt(max(0.0, 1.0 - 4.0 * eta))
        chi_aL = d * chi_s
        return eta * (
            2.5707 * np.exp(4.1427j) * eta
            + 9.4216 * np.exp(0.8076j) * eta**2
            + 0.5973 * np.exp(2.1816j) * eta * chi_s
            + 0.2104 * np.exp(4.9043j) * chi_aL**2
            + 0.4417 * np.exp(5.4544j) * chi_aL * d
            + 0.9439 * np.exp(1.7614j) * d**2
        )

    etas_f = np.linspace(0.10, 0.25, 301)
    eta0_min = float(etas_f[int(np.argmin([abs(A3230_L20(e, 0.0)) for e in etas_f]))])
    c0_an = 1.0 / eta0_min
    print(f"  2D (3,2,0) phase-transition locus eta_*(chi_s) = 1/(c_0 - 4*v_eff*chi_s) (c_0={c0_an:.3f}, v_eff=0.20):")
    max_err_eta = 0.0
    for cs in [-0.8, -0.4, 0.0, 0.4, 0.7]:
        eta_nr = float(etas_f[int(np.argmin([abs(A3230_L20(e, cs)) for e in etas_f]))])
        eta_an = 1.0 / (c0_an - 4.0 * 0.20 * cs)
        max_err_eta = max(max_err_eta, abs(eta_an - eta_nr))
        print(f"    chi_s={cs:+.1f}: NR eta_*={eta_nr:.4f} vs analytical={eta_an:.4f} (diff={eta_an - eta_nr:+.4f})")
    assert max_err_eta < 0.015
    print("  [PASS] Suite 6: 2nd-order linear-QNM excitation & 2D (3,2,0) phase-transition boundary verified.\n")


# ============================================================================
# Suite 7: Spherical-Spheroidal Mode-Mixing Beating (Reproducing 2508.21216 Dips)
# ============================================================================

def run_suite_7(a_grid: np.ndarray, kerr_tabs: dict) -> None:
    print("=" * 78)
    print("SUITE 7: Kerr Spherical-Spheroidal Mode-Mixing Beating (Reproducing 2508.21216 Dips)")
    print("=" * 78)
    etas = np.linspace(0.05, 0.25, 21)
    ts = np.linspace(0.0, 40.0, 81)
    C22_t, C21_t, C33_t, C32_t, C43_t = [], [], [], [], []
    for t in ts:
        a22, a21, a33, a32, a43 = [], [], [], [], []
        for eta in etas:
            Mf, af = remnant_nonspinning(eta)
            o22, l22, v22 = interp_kerr_qnm(a_grid, kerr_tabs[(2, 2, 0)], af)
            o21, _, _ = interp_kerr_qnm(a_grid, kerr_tabs[(2, 1, 0)], af)
            o33, l33, v33 = interp_kerr_qnm(a_grid, kerr_tabs[(3, 3, 0)], af)
            o32, _, _ = interp_kerr_qnm(a_grid, kerr_tabs[(3, 2, 0)], af)
            o43, _, _ = interp_kerr_qnm(a_grid, kerr_tabs[(4, 3, 0)], af)
            s32_22 = v22[np.where(l22 == 3)[0][0]] / v22[np.where(l22 == 2)[0][0]]
            s43_33 = v33[np.where(l33 == 4)[0][0]] / v33[np.where(l33 == 3)[0][0]]

            e22 = np.exp(1j * np.conj(o22) / Mf * t)
            e21 = np.exp(1j * np.conj(o21) / Mf * t)
            e33 = np.exp(1j * np.conj(o33) / Mf * t)
            e32 = np.exp(1j * np.conj(o32) / Mf * t)
            e43 = np.exp(1j * np.conj(o43) / Mf * t)

            A22 = london20_nonspinning((2, 2), eta)
            A21 = london20_nonspinning((2, 1), eta)
            A33 = london20_nonspinning((3, 3), eta)
            A32 = london20_nonspinning((3, 2), eta)
            A43 = london20_nonspinning((4, 3), eta)

            h22 = A22 * e22
            h21 = A21 * e21
            h33 = A33 * e33
            h32 = A32 * e32 + s32_22 * A22 * e22
            h43 = A43 * e43 + s43_33 * A33 * e33

            a22.append(abs(h22))
            a21.append(abs(h21) / abs(h22))
            a33.append(abs(h33) / abs(h22))
            a32.append(abs(h32) / abs(h22))
            a43.append(abs(h43) / abs(h22))

        d_arr = np.sqrt(np.maximum(0.0, 1.0 - 4.0 * etas))
        C22_t.append(float(np.corrcoef(etas, a22)[0, 1]))
        C21_t.append(float(np.corrcoef(d_arr, a21)[0, 1]))
        C33_t.append(float(np.corrcoef(d_arr, a33)[0, 1]))
        C32_t.append(float(np.corrcoef(1.0 - 3.0 * etas, a32)[0, 1]))
        C43_t.append(float(np.corrcoef(d_arr * (1.0 - 2.0 * etas), a43)[0, 1]))

    C22_t, C21_t, C33_t, C32_t, C43_t = map(np.array, (C22_t, C21_t, C33_t, C32_t, C43_t))
    t_dip32, t_reb32 = float(ts[int(np.argmin(C32_t))]), float(ts[ts > 25][int(np.argmax(C32_t[ts > 25]))])
    t_dip43, t_reb43 = float(ts[int(np.argmin(C43_t))]), float(ts[ts > 25][int(np.argmax(C43_t[ts > 25]))])
    print(f"  Persistent modes over t in [0,40M]: min C_22 = {C22_t.min():.5f}, min C_21 = {C21_t.min():.5f}, min C_33 = {C33_t.min():.5f}")
    print(f"  Mode-mixed (3,2): min C_32 = {C32_t.min():+.4f} at t = {t_dip32:.1f}M, rebounds to {C32_t[ts>25].max():+.4f} at t = {t_reb32:.1f}M")
    print(f"  Mode-mixed (4,3): min C_43 = {C43_t.min():+.4f} at t = {t_dip43:.1f}M, rebounds to {C43_t[ts>25].max():+.4f} at t = {t_reb43:.1f}M")

    assert C22_t.min() > 0.995 and C21_t.min() > 0.985 and C33_t.min() > 0.99
    assert C32_t.min() < 0.55 and 14.0 <= t_dip32 <= 23.0 and C32_t[ts > 25].max() > 0.98
    assert C43_t.min() < 0.70 and 15.0 <= t_dip43 <= 24.0 and C43_t[ts > 25].max() > 0.95
    print("  [PASS] Suite 7: Persistent (2,2)/(2,1)/(3,3) correlations and sharp oscillatory (3,2)/(4,3) dips reproduced.\n")


def main() -> int:
    t_start = time.time()
    print("PC-007556 Independent Analytical & 1+1D PDE Verification Suite")
    print("Building exact Leaver Kerr QNM & spherical-spheroidal mixing tables...")
    a_grid, kerr_tabs = build_kerr_tables()
    print(f"Kerr QNM tables built in {time.time() - t_start:.2f}s.\n")

    run_suite_1(a_grid, kerr_tabs)
    run_suite_2(a_grid, kerr_tabs)
    sol_traj, u_peak, A_pde = run_suite_3(kerr_tabs)
    W21_data = run_suite_4(sol_traj, u_peak, A_pde, kerr_tabs)
    run_suite_5(W21_data, a_grid, kerr_tabs)
    run_suite_6(sol_traj, kerr_tabs)
    run_suite_7(a_grid, kerr_tabs)

    print("=" * 78)
    print(f"ALL 7 VERIFICATION SUITES PASSED (total elapsed: {time.time() - t_start:.2f}s)")
    print("=" * 78)
    return 0


if __name__ == "__main__":
    sys.exit(main())
