#!/usr/bin/env python3
"""Independent verification suite for Physics Commons PC-005450:
Quenched full-RSB marginal complexity and algorithmic threshold comparison
in random nonlinear least-squares landscapes.

Covers seven self-contained verification suites:
  1. Free-probability Pastur spectral density, edge condition B'(-m*) = 0,
     exact closed-form bulk log-determinant Phi_det, and finite-N RMT check.
  2. Exact reproduction of annealed marginal complexity benchmarks
     (Kent-Dobias, arXiv:2606.28298 Sec. 3.3 / Fig. 4 & arXiv:2407.02082)
     plus independent non-superspace Kac-Rice decomposition.
  3. Analytical k-RSB gradient verification against central finite differences,
     closed-form quenched RS solution, and exact 3x3 replicon AT instability.
  4. Exact identity between Urbani's T=0 continuous full-RSB equilibrium,
     Montanari-Subag's Hessian-descent ODE, and the zero-complexity ground state.
  5. Quenched full-RSB marginal complexity convergence (k=1,2,4,8,16),
     strict inequality hierarchy, third-order AT scaling, linear slope
     dSigma/de = beta(e_GS), asymmetric f'(0) > 0 check, and off-diagonal
     Q_Psi stability.
  6. Exact SAT/UNSAT phase boundaries, deterministic Cauchy-Schwarz no-minima
     bound, closed-form e -> 0+ spurious-minima limit, and Montanari-Subag
     hard-gap (q^3, q^10) landscape comparison.
  7. Live finite-N Riemannian gradient-descent verification across all four
     dynamical regimes (UNSAT full-RSB, SAT spurious-minima, SAT no-minima).

Requires: Python 3.9+, NumPy, SciPy.
"""

from __future__ import annotations

import math
import sys
import time
from typing import Callable, List, Sequence, Tuple

import numpy as np
from scipy.optimize import brentq, minimize, root


# =============================================================================
# Core covariance model and free-probability marginality functions
# =============================================================================


class CovModel:
    """Smooth spherical covariance f(q) = sum_{p>=0} c[p] q^p with ratio alpha = M/N."""

    def __init__(self, alpha: float, coeffs: Sequence[float], name: str = ""):
        self.alpha = float(alpha)
        self.c = [float(x) for x in coeffs]
        self.name = name

    def f(self, q: float) -> float:
        s = 0.0
        qp = 1.0
        for a in self.c:
            s += a * qp
            qp *= q
        return s

    def fp(self, q: float) -> float:
        s = 0.0
        qp = 1.0
        for p in range(1, len(self.c)):
            s += self.c[p] * p * qp
            qp *= q
        return s

    def fpp(self, q: float) -> float:
        s = 0.0
        qp = 1.0
        for p in range(2, len(self.c)):
            s += self.c[p] * p * (p - 1.0) * qp
            qp *= q
        return s

    def fppp(self, q: float) -> float:
        s = 0.0
        qp = 1.0
        for p in range(3, len(self.c)):
            s += self.c[p] * p * (p - 1.0) * (p - 2.0) * qp
            qp *= q
        return s

    def fpppp(self, q: float) -> float:
        s = 0.0
        qp = 1.0
        for p in range(4, len(self.c)):
            s += self.c[p] * p * (p - 1.0) * (p - 2.0) * (p - 3.0) * qp
            qp *= q
        return s


def marginal_params(e: float, alpha: float, f1: float, f2: float) -> Tuple[float, float]:
    """Solve B'(-m*) = 0 for the marginal response m* > 0 and Lagrange multiplier mu_marg.

    Equation: -1/m^2 + alpha * f1^2 / (1 + f1*m)^2 + 2*e*f2 = 0,
    mu_marg = -1/m + alpha * f1 / (1 + f1*m) - 2*e*f2*m.
    """
    a2 = 2.0 * e * f2
    if a2 <= 0.0:
        if alpha > 1.0:
            m = 1.0 / (f1 * (math.sqrt(alpha) - 1.0))
            return m, f1 * (math.sqrt(alpha) - 1.0) ** 2
        return float("inf"), 0.0

    def g(m: float) -> float:
        return -1.0 / (m * m) + alpha * (f1 * f1) / ((1.0 + f1 * m) ** 2) + a2

    lo = 1e-12
    while g(lo) >= 0.0:
        lo *= 0.1
    hi = 1.0
    while g(hi) <= 0.0:
        hi *= 2.0
    m = brentq(g, lo, hi, xtol=1e-14, rtol=1e-14)
    mu = -1.0 / m + alpha * f1 / (1.0 + f1 * m) - a2 * m
    return m, mu


def phi_det_closed(e: float, alpha: float, f1: float, f2: float, m: float, mu: float) -> float:
    """Exact closed-form bulk log-determinant int ln(lam) rho(lam) dlam for
    deformed Wishart + GOE at (e, mu) with Stieltjes response m = -G(0)."""
    return -math.log(m) + alpha * math.log(1.0 + f1 * m) - e * f2 * m * m - mu * m - 1.0


def pastur_density(lam: float, alpha: float, f1: float, a2: float, mu: float) -> float:
    """Spectral density rho(lam) from the Pastur cubic for J^T J + sqrt(a2) W_GOE - mu I."""
    z = lam + mu
    c3 = -a2 * f1
    c2 = a2 + z * f1
    c1 = (alpha - 1.0) * f1 - z
    c0 = 1.0
    roots = np.roots([c3, c2, c1, c0])
    im_max = float(np.max(np.imag(roots)))
    return im_max / math.pi if im_max > 1e-13 else 0.0


def pastur_upper_edge(alpha: float, f1: float, a2: float, mu: float) -> float:
    """Exact upper spectral edge lam_+ = B(G_+) where B'(G_+) = 0 for G_+ > 0."""
    # Upper edge corresponds to the unique positive root G_+ in (0, 1/f1) of
    # B'(G) = -1/G^2 + alpha*f1^2/(1 - f1*G)^2 + a2 = 0.
    def bp(G: float) -> float:
        return -1.0 / (G * G) + alpha * (f1 * f1) / ((1.0 - f1 * G) ** 2) + a2

    g_plus = brentq(bp, 1e-12, (1.0 - 1e-12) / f1, xtol=1e-14, rtol=1e-14)
    return 1.0 / g_plus + alpha * f1 / (1.0 - f1 * g_plus) + a2 * g_plus - mu


# =============================================================================
# Hierarchical k-RSB algebra and exact quenched marginal complexity functional
# =============================================================================


def _to_eigs(a_d: float, a: List[float], x: List[float]) -> List[float]:
    k = len(x)
    lam = [0.0] * (k + 1)
    lam[k] = a_d - a[k]
    for j in range(k - 1, -1, -1):
        lam[j] = lam[j + 1] + x[j] * (a[j + 1] - a[j])
    return lam


def _from_eigs(lam: List[float], a0: float, x: List[float]) -> Tuple[float, List[float]]:
    k = len(x)
    a = [0.0] * (k + 1)
    a[0] = a0
    for j in range(k):
        a[j + 1] = a[j] + (lam[j] - lam[j + 1]) / x[j]
    return lam[k] + a[k], a


def _logdet_eigs(lam: List[float], a0: float, x: List[float]) -> float:
    k = len(x)
    for lv in lam:
        if lv <= 0.0 or not math.isfinite(lv):
            return float("nan")
    val = a0 / lam[0] + math.log(lam[k])
    for j in range(k):
        val += (1.0 / x[j]) * math.log(lam[j] / lam[j + 1])
    return val


def eval_krsb(
    e: float,
    M: CovModel,
    m: float,
    mu_marg: float,
    beta: float,
    omega: float,
    d_d: float,
    c_vec: List[float],
    r_vec: List[float],
    d_vec: List[float],
    x_vec: List[float],
) -> dict:
    """Evaluate quenched k-RSB marginal complexity functional and exact analytical gradients."""
    k = len(x_vec)
    f1v, fp1, fpp1 = M.f(1.0), M.fp(1.0), M.fpp(1.0)
    fc = [M.f(q) for q in c_vec]
    fpc = [M.fp(q) for q in c_vec]
    fppc = [M.fpp(q) for q in c_vec]
    fpppc = [M.fppp(q) for q in c_vec]

    lamC = _to_eigs(1.0, c_vec, x_vec)
    lamR = _to_eigs(m, r_vec, x_vec)
    lamD = _to_eigs(d_d, d_vec, x_vec)
    c0, r0, d0 = c_vec[0], r_vec[0], d_vec[0]
    lamB = [lamC[j] * lamD[j] + lamR[j] * lamR[j] for j in range(k + 1)]
    b0 = lamC[0] * d0 + lamD[0] * c0 + 2.0 * lamR[0] * r0

    A_d = 1.0 + fp1 * (m + omega)
    A_vec = [0.0] * (k + 1)
    K_vec = [0.0] * (k + 1)
    for j in range(k + 1):
        rw = r_vec[j] + omega * c_vec[j]
        A_vec[j] = fpc[j] * rw
        K_vec[j] = fpc[j] * (d_vec[j] - 2.0 * omega * r_vec[j] - omega * omega * c_vec[j]) - fppc[j] * rw * rw
    K_d = beta + fp1 * (d_d - 2.0 * omega * m - omega * omega) - fpp1 * ((m + omega) ** 2 - m * m)

    lamA = _to_eigs(A_d, A_vec, x_vec)
    lamK = _to_eigs(K_d, K_vec, x_vec)
    lamF = _to_eigs(f1v, fc, x_vec)
    a0, k0, f0 = A_vec[0], K_vec[0], fc[0]

    lamM = [lamA[j] * lamA[j] + lamF[j] * lamK[j] for j in range(k + 1)]
    m0 = 2.0 * lamA[0] * a0 + lamF[0] * k0 + lamK[0] * f0

    ldB = _logdet_eigs(lamB, b0, x_vec)
    ldM = _logdet_eigs(lamM, m0, x_vec)
    if not (math.isfinite(ldB) and math.isfinite(ldM)):
        return {"valid": False}

    S = beta * e + omega * mu_marg - math.log(m) + M.alpha * math.log(1.0 + m * fp1) + 0.5 * ldB - 0.5 * M.alpha * ldM

    lamBi = [1.0 / lv for lv in lamB]
    lamMi = [1.0 / lv for lv in lamM]
    bi0 = -b0 / (lamB[0] * lamB[0])
    mi0 = -m0 / (lamM[0] * lamM[0])

    Pd, P = _from_eigs([lamBi[j] * lamC[j] for j in range(k + 1)], lamBi[0] * c0 + lamC[0] * bi0, x_vec)
    QRd, QR = _from_eigs([lamBi[j] * lamR[j] for j in range(k + 1)], lamBi[0] * r0 + lamR[0] * bi0, x_vec)
    QDd, QD = _from_eigs([lamBi[j] * lamD[j] for j in range(k + 1)], lamBi[0] * d0 + lamD[0] * bi0, x_vec)

    Wd, W = _from_eigs(
        [M.alpha * lamMi[j] * lamF[j] for j in range(k + 1)],
        M.alpha * (lamMi[0] * f0 + lamF[0] * mi0),
        x_vec,
    )
    Vd, V = _from_eigs(
        [M.alpha * lamMi[j] * lamA[j] for j in range(k + 1)],
        M.alpha * (lamMi[0] * a0 + lamA[0] * mi0),
        x_vec,
    )
    Ud, U = _from_eigs(
        [M.alpha * lamMi[j] * lamK[j] for j in range(k + 1)],
        M.alpha * (lamMi[0] * k0 + lamK[0] * mi0),
        x_vec,
    )

    # Off-diagonal Q_Psi stability eigenvalues M_Psi(c_j)
    mpsi = [
        -1.0 / (m * m) + M.alpha * (fpc[j] ** 2) / ((1.0 + m * fp1) ** 2) + W[j] * fppc[j]
        for j in range(k + 1)
    ]

    w_vec = [-((1.0 if j == k else x_vec[j]) - (0.0 if j == 0 else x_vec[j - 1])) for j in range(k + 1)]

    g_beta = e - 0.5 * Wd
    dom = Vd * fp1 - Wd * (fp1 + fpp1) * (m + omega)
    for j in range(k + 1):
        dom += w_vec[j] * (V[j] * fpc[j] * c_vec[j] - W[j] * (fpc[j] + c_vec[j] * fppc[j]) * (r_vec[j] + omega * c_vec[j]))
    g_omega = mu_marg - dom
    g_dd = 0.5 * (Pd - fp1 * Wd)

    res_c = [0.0] * (k + 1)
    res_r = [0.0] * (k + 1)
    res_d = [0.0] * (k + 1)
    for j in range(k + 1):
        rw = r_vec[j] + omega * c_vec[j]
        res_d[j] = 0.5 * (P[j] - fpc[j] * W[j])
        res_r[j] = QR[j] - fpc[j] * V[j] + W[j] * (omega * fpc[j] + fppc[j] * rw)
        dAdc = omega * fpc[j] + fppc[j] * rw
        dKdc = (
            fppc[j] * (d_vec[j] - 2.0 * omega * r_vec[j] - omega * omega * c_vec[j])
            - omega * omega * fpc[j]
            - fpppc[j] * rw * rw
            - 2.0 * omega * fppc[j] * rw
        )
        res_c[j] = 0.5 * (QD[j] - fpc[j] * U[j] - 2.0 * V[j] * dAdc - W[j] * dKdc)

    g_x = [0.0] * k
    if k > 0:

        def _dld(lam: List[float], z0: float) -> List[float]:
            g = [0.0] * (k + 1)
            g[0] = -z0 / (lam[0] * lam[0]) + 1.0 / (x_vec[0] * lam[0])
            for l in range(1, k):
                g[l] = (1.0 / x_vec[l] - 1.0 / x_vec[l - 1]) / lam[l]
            g[k] = (1.0 - 1.0 / x_vec[k - 1]) / lam[k]
            return g

        gBl = _dld(lamB, b0)
        gMl = _dld(lamM, m0)
        sb0, sm0 = 0.5 / lamB[0], -0.5 * M.alpha / lamM[0]
        csC = csD = csR = csA = csF = csK = 0.0
        for j in range(k):
            sB = 0.5 * gBl[j]
            sM = -0.5 * M.alpha * gMl[j]
            csC += sB * lamD[j] + (sb0 * d0 if j == 0 else 0.0)
            csD += sB * lamC[j] + (sb0 * c0 if j == 0 else 0.0)
            csR += 2.0 * sB * lamR[j] + (2.0 * sb0 * r0 if j == 0 else 0.0)
            csA += 2.0 * sM * lamA[j] + (2.0 * sm0 * a0 if j == 0 else 0.0)
            csF += sM * lamK[j] + (sm0 * k0 if j == 0 else 0.0)
            csK += sM * lamF[j] + (sm0 * f0 if j == 0 else 0.0)
            g_x[j] = (
                -0.5 / (x_vec[j] * x_vec[j]) * math.log(lamB[j] / lamB[j + 1])
                + 0.5 * M.alpha / (x_vec[j] * x_vec[j]) * math.log(lamM[j] / lamM[j + 1])
                + csC * (c_vec[j + 1] - c_vec[j])
                + csD * (d_vec[j + 1] - d_vec[j])
                + csR * (r_vec[j + 1] - r_vec[j])
                + csA * (A_vec[j + 1] - A_vec[j])
                + csF * (fc[j + 1] - fc[j])
                + csK * (K_vec[j + 1] - K_vec[j])
            )

    return {
        "valid": True,
        "S": S,
        "g_beta": g_beta,
        "g_omega": g_omega,
        "g_dd": g_dd,
        "res_c": res_c,
        "res_r": res_r,
        "res_d": res_d,
        "w_vec": w_vec,
        "g_x": g_x,
        "max_Mpsi_offdiag": max(mpsi),
    }


def exact_rs_replicon(
    M: CovModel,
    m: float,
    beta: float,
    om: float,
    dd: float,
    c0: float,
    r0: float,
    d0: float,
) -> Tuple[float, float, float]:
    """Exact analytical 3x3 replicon stability determinant and bifurcation tangent
    (dr/dc, dd/dc) at any RS saddle point (c0, r0, d0)."""
    f1v, fp1, fpp1 = M.f(1.0), M.fp(1.0), M.fpp(1.0)
    f0, fp0, fpp0, fppp0, fpppp0 = M.f(c0), M.fp(c0), M.fpp(c0), M.fppp(c0), M.fpppp(c0)
    lamC, lamR, lamD = 1.0 - c0, m - r0, dd - d0
    lamB = lamC * lamD + lamR * lamR

    Ad = 1.0 + fp1 * (m + om)
    rw0 = r0 + om * c0
    a0 = fp0 * rw0
    k0 = fp0 * (d0 - 2.0 * om * r0 - om * om * c0) - fpp0 * rw0 * rw0
    Kd = beta + fp1 * (dd - 2.0 * om * m - om * om) - fpp1 * ((m + om) ** 2 - m * m)
    lamA, lamK, lamF = Ad - a0, Kd - k0, f1v - f0
    lamM = lamA * lamA + lamF * lamK
    m0 = 2.0 * lamA * a0 + lamF * k0 + lamK * f0

    mi0 = -m0 / (lamM * lamM)
    W0 = M.alpha * (f0 / lamM + lamF * mi0)
    V0 = M.alpha * (a0 / lamM + lamA * mi0)
    U0 = M.alpha * (k0 / lamM + lamK * mi0)

    dAdc0 = om * fp0 + fpp0 * rw0
    dKdc0 = fpp0 * (d0 - 2.0 * om * r0 - om * om * c0) - om * om * fp0 - fppp0 * rw0 * rw0 - 2.0 * om * fpp0 * rw0
    d2Adc2 = 2.0 * om * fpp0 + fppp0 * rw0
    d2Kdc2 = fppp0 * (d0 - 2.0 * om * r0 - om * om * c0) - 4.0 * om * om * fpp0 - 4.0 * om * fppp0 * rw0 - fpppp0 * rw0 * rw0
    d2Kdcr = -4.0 * om * fpp0 - 2.0 * fppp0 * rw0

    H = np.zeros((3, 3))
    for col in range(3):
        dc, dr, dd_ = (1.0 if col == 0 else 0.0), (1.0 if col == 1 else 0.0), (1.0 if col == 2 else 0.0)
        dB = lamD * dc + lamC * dd_ + 2.0 * lamR * dr
        dP = (lamB * dc - lamC * dB) / (lamB * lamB)
        dQR = (lamB * dr - lamR * dB) / (lamB * lamB)
        dQD = (lamB * dd_ - lamD * dB) / (lamB * lamB)

        dF = fp0 * dc
        dA = dAdc0 * dc + fp0 * dr
        dK = dKdc0 * dc - 2.0 * dAdc0 * dr + fp0 * dd_
        dM = 2.0 * lamA * dA + lamK * dF + lamF * dK

        dW = M.alpha * (lamM * dF - lamF * dM) / (lamM * lamM)
        dV = M.alpha * (lamM * dA - lamA * dM) / (lamM * lamM)
        dU = M.alpha * (lamM * dK - lamK * dM) / (lamM * lamM)

        H[2, col] = 0.5 * (dP - fp0 * dW - fpp0 * W0 * dc)
        H[1, col] = dQR - fp0 * dV - fpp0 * V0 * dc + dW * dAdc0 + W0 * (d2Adc2 * dc + fpp0 * dr)
        ddAdc = d2Adc2 * dc + fpp0 * dr
        ddKdc = d2Kdc2 * dc + d2Kdcr * dr + fpp0 * dd_
        H[0, col] = 0.5 * (dQD - fp0 * dU - fpp0 * U0 * dc - 2.0 * dV * dAdc0 - 2.0 * V0 * ddAdc - dW * dKdc0 - W0 * ddKdc)

    det3 = float(np.linalg.det(H))
    det22 = H[1, 1] * H[2, 2] - H[1, 2] * H[2, 1]
    dr_dc = -(H[2, 2] * H[1, 0] - H[1, 2] * H[2, 0]) / det22
    dd_dc = -(-H[2, 1] * H[1, 0] + H[1, 1] * H[2, 0]) / det22
    return det3, float(dr_dc), float(dd_dc)


def newton_lm(
    F: Callable[[np.ndarray], np.ndarray],
    x0: np.ndarray,
    tol: float = 1e-11,
    max_it: int = 35,
) -> Tuple[bool, np.ndarray, float]:
    """Fast MINPACK hybr primary solver (local trust region factor=0.05) with damped Newton/LM fallback."""
    x = np.array(x0, dtype=float)
    n = len(x)
    f0 = F(x)
    err0 = float(np.max(np.abs(f0)))
    if err0 >= 1e5:
        return False, x, err0
    if err0 <= tol:
        return True, x, err0

    # Primary: MINPACK Powell hybrid with local initial trust region so iterates stay in 0 < c_1 < ... < c_k < 1
    try:
        res = root(F, x, method="hybr", tol=tol, options={"maxfev": 35 * (n + 1), "factor": 0.1})
        fx_h = F(res.x)
        err_h = float(np.max(np.abs(fx_h)))
        if math.isfinite(err_h) and err_h < 1e-7:
            return True, res.x, err_h
        if math.isfinite(err_h) and err_h < err0:
            x = res.x.copy()
    except Exception:
        pass

    fx = F(x)
    err = float(np.max(np.abs(fx)))
    n2 = float(np.dot(fx, fx))
    lam = 1e-10

    for _ in range(max_it):
        if err <= tol:
            break
        J = np.empty((n, n))
        for j in range(n):
            h = 1e-7 * max(1.0, abs(x[j]))
            xp = x.copy()
            xm = x.copy()
            xp[j] += h
            xm[j] -= h
            fp = F(xp)
            fm = F(xm)
            ep = float(np.max(np.abs(fp)))
            em = float(np.max(np.abs(fm)))
            if ep < 1e5 and em < 1e5:
                J[:, j] = (fp - fm) / (2.0 * h)
            elif ep < 1e5:
                J[:, j] = (fp - fx) / h
            else:
                J[:, j] = (fx - fm) / h

        accepted = False
        if lam < 1e-6:
            try:
                dx = np.linalg.solve(J, -fx)
                step = 1.0
                for _ in range(8):
                    xn = x + step * dx
                    fn = F(xn)
                    n2n = float(np.dot(fn, fn))
                    if math.isfinite(n2n) and n2n < n2 * (1.0 - 1e-12):
                        x, fx, n2, err = xn, fn, n2n, float(np.max(np.abs(fn)))
                        lam = max(1e-14, lam * 0.2)
                        accepted = True
                        break
                    step *= 0.5
            except np.linalg.LinAlgError:
                pass

        if not accepted:
            JTJ = J.T @ J
            g = -(J.T @ fx)
            diag_scale = np.maximum(1.0, np.diag(JTJ))
            for _ in range(14):
                H = JTJ + np.diag(lam * diag_scale)
                try:
                    dx = np.linalg.solve(H, g)
                    xn = x + dx
                    fn = F(xn)
                    n2n = float(np.dot(fn, fn))
                    if math.isfinite(n2n) and n2n < n2:
                        x, fx, n2, err = xn, fn, n2n, float(np.max(np.abs(fn)))
                        lam = max(1e-14, lam * 0.3)
                        accepted = True
                        break
                except np.linalg.LinAlgError:
                    pass
                lam *= 5.0
                if lam > 1e10:
                    break

        if not accepted:
            break

    return err < 5e-6, x, err


def eval_annealed_marginal(e: float, M: CovModel) -> dict:
    """Exact annealed marginal complexity (Kent-Dobias, arXiv:2606.28298 Sec. 3.3)."""
    f1v, fp1, fpp1 = M.f(1.0), M.fp(1.0), M.fpp(1.0)
    m, mu = marginal_params(e, M.alpha, fp1, fpp1)
    denom = 2.0 * e * (fp1 * fp1 / f1v - fp1 - fpp1)
    om = (mu - 2.0 * e * fp1 / f1v) / denom - m
    Ad = 1.0 + fp1 * (m + om)
    Mval = M.alpha * f1v / (2.0 * e)
    Kd = (Mval - Ad * Ad) / f1v
    d_d = 1.0 / (2.0 * e * fp1) - m * m
    if d_d + m * m <= 0.0:
        return {"valid": False}
    beta = Kd - fp1 * (d_d - 2.0 * om * m - om * om) + fpp1 * ((m + om) ** 2 - m * m)
    S = (
        beta * e
        + om * mu
        - math.log(m)
        + M.alpha * math.log(1.0 + m * fp1)
        + 0.5 * math.log(d_d + m * m)
        - 0.5 * M.alpha * math.log(Mval)
    )
    return {"valid": True, "S": S, "beta": beta, "omega": om, "d_d": d_d, "m": m, "mu": mu}


def eval_quenched_rs(e: float, M: CovModel, init: np.ndarray | None = None) -> dict:
    """Closed-form quenched RS (when f'(0)=0) or 6-variable Newton RS (when f'(0)>0)."""
    f0, f1v, fp1, fpp1 = M.f(0.0), M.f(1.0), M.fp(1.0), M.fpp(1.0)
    df = f1v - f0
    m, mu = marginal_params(e, M.alpha, fp1, fpp1)

    if M.fp(0.0) == 0.0:

        def g_om(om: float) -> float:
            Ad = 1.0 + fp1 * (m + om)
            Md = (M.alpha / (4.0 * e)) * (df + math.sqrt(df * df + (8.0 * e / M.alpha) * f0 * Ad * Ad))
            Kd = (Md - Ad * Ad) / df
            Vd = M.alpha * Ad * (Md - f0 * Kd) / (Md * Md)
            return mu - (Vd * fp1 - 2.0 * e * (fp1 + fpp1) * (m + om))

        a = -m - 0.999999 / fp1
        b = max(15.0, 20.0 * m)
        fa = g_om(a)
        while g_om(b) * fa > 0.0 and b < 1e12:
            b *= 4.0
        if fa * g_om(b) > 0.0:
            return {"valid": False}
        om = brentq(g_om, a, b, xtol=1e-13, rtol=1e-13)
        Ad = 1.0 + fp1 * (m + om)
        Md = (M.alpha / (4.0 * e)) * (df + math.sqrt(df * df + (8.0 * e / M.alpha) * f0 * Ad * Ad))
        Kd = (Md - Ad * Ad) / df
        d_d = 1.0 / (2.0 * e * fp1) - m * m
        beta = Kd - fp1 * (d_d - 2.0 * om * m - om * om) + fpp1 * ((m + om) ** 2 - m * m)
        o = eval_krsb(e, M, m, mu, beta, om, d_d, [0.0], [0.0], [0.0], [])
        if not o["valid"]:
            return {"valid": False}
        det3, dr_dc, dd_dc = exact_rs_replicon(M, m, beta, om, d_d, 0.0, 0.0, 0.0)
        return {
            "valid": True,
            "S": o["S"],
            "beta": beta,
            "omega": om,
            "d_d": d_d,
            "c0": 0.0,
            "r0": 0.0,
            "d0": 0.0,
            "m": m,
            "mu": mu,
            "det_rep": det3,
            "dr_dc": dr_dc,
            "dd_dc": dd_dc,
            "max_Mpsi": o["max_Mpsi_offdiag"],
        }

    x0 = np.array([3.0, 0.0, 8.0, 0.20, -0.02, -0.001]) if init is None else np.array(init, dtype=float)

    def F(v: np.ndarray) -> np.ndarray:
        if v[3] <= 0.0 or v[3] >= 0.999:
            return np.full(6, 1e6)
        o = eval_krsb(e, M, m, mu, v[0], v[1], v[2], [v[3]], [v[4]], [v[5]], [])
        if not o["valid"]:
            return np.full(6, 1e6)
        return np.array([o["g_beta"], o["g_omega"], o["g_dd"], o["res_c"][0], o["res_r"][0], o["res_d"][0]])

    ok, x, _ = newton_lm(F, x0, tol=1e-12, max_it=80)
    if not ok:
        return {"valid": False}
    o = eval_krsb(e, M, m, mu, x[0], x[1], x[2], [x[3]], [x[4]], [x[5]], [])
    det3, dr_dc, dd_dc = exact_rs_replicon(M, m, x[0], x[1], x[2], x[3], x[4], x[5])
    return {
        "valid": True,
        "S": o["S"],
        "beta": float(x[0]),
        "omega": float(x[1]),
        "d_d": float(x[2]),
        "c0": float(x[3]),
        "r0": float(x[4]),
        "d0": float(x[5]),
        "m": m,
        "mu": mu,
        "det_rep": det3,
        "dr_dc": dr_dc,
        "dd_dc": dd_dc,
        "max_Mpsi": o["max_Mpsi_offdiag"],
    }


def montanari_subag_e_alg(M: CovModel, steps: int = 1200) -> Tuple[float, float]:
    """General Montanari-Subag (arXiv:2306.13326 Eqs. 23-31) RS radius q_RS and
    optimal Lipschitz algorithmic energy e_alg = alpha * u_alg."""
    if M.fp(0.0) == 0.0:
        q_rs = 0.0
    else:

        def dq(q: float) -> float:
            return q * (M.fp(q) ** 2 + M.f(q) * M.fpp(q)) - M.f(q) * M.fp(q)

        q_rs = 1.0 if dq(1.0) <= 0.0 else brentq(dq, 1e-10, 1.0, xtol=1e-14)

    s1 = math.sqrt(M.f(q_rs))
    s2 = math.sqrt(q_rs * M.fp(q_rs) / M.alpha)
    e = 0.5 * M.alpha * (s1 - s2) ** 2 if s1 > s2 else 0.0
    if q_rs >= 1.0 or e <= 1e-15:
        return q_rs, e

    dt = (1.0 - q_rs) / steps

    def rhs(t: float, ev: float) -> float:
        if ev <= 1e-15:
            return 0.0
        _, mu = marginal_params(ev, M.alpha, max(M.fp(t), 1e-15), max(M.fpp(t), 1e-15))
        return 0.5 * mu

    for i in range(steps):
        t = q_rs + i * dt
        if e <= 1e-14:
            return q_rs, 0.0
        k1 = rhs(t, e)
        k2 = rhs(t + 0.5 * dt, max(1e-15, e + 0.5 * dt * k1))
        k3 = rhs(t + 0.5 * dt, max(1e-15, e + 0.5 * dt * k2))
        k4 = rhs(t + dt, max(1e-15, e + dt * k3))
        e += (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    return q_rs, max(0.0, e)


def urbani_t0_frsb_solve(M: CovModel, steps: int = 1500) -> dict:
    """Reconstruct the T=0 continuous full-RSB Parisi equilibrium (A(q), G_C(q), G_M(q), y(q))
    from Theorem 3A and independently evaluate the Parisi functional F_0, SP1 residual
    J_C(q) - alpha*f'(q)*J_M(q), and y(q) = -G_C'(q) > 0."""
    qs = np.linspace(0.0, 1.0, steps + 1)
    dq = 1.0 / steps
    Es = np.zeros(steps + 1)
    ms = np.zeros(steps + 1)
    Es[0] = 0.5 * M.alpha * M.f(0.0)
    ms[0], _ = marginal_params(Es[0], M.alpha, max(M.fp(0.0), 1e-15), max(M.fpp(0.0), 1e-15))

    def rhs(tt: float, e_v: float) -> float:
        if e_v <= 1e-15:
            return 0.0
        _, muv = marginal_params(e_v, M.alpha, max(M.fp(tt), 1e-15), max(M.fpp(tt), 1e-15))
        return 0.5 * muv

    for i in range(steps):
        t = qs[i]
        ev = Es[i]
        k1 = rhs(t, ev)
        k2 = rhs(t + 0.5 * dq, max(1e-15, ev + 0.5 * dq * k1))
        k3 = rhs(t + 0.5 * dq, max(1e-15, ev + 0.5 * dq * k2))
        k4 = rhs(t + dq, max(1e-15, ev + dq * k3))
        Es[i + 1] = max(0.0, ev + (dq / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4))
        ms[i + 1], _ = marginal_params(Es[i + 1], M.alpha, max(M.fp(qs[i + 1]), 1e-15), max(M.fpp(qs[i + 1]), 1e-15))

    # Backward reconstruction: d(ln A)/dq = -f''(q)*tilde_m(q), A(1) = 1.
    integrand_lnA = np.array([M.fpp(float(q)) * mv for q, mv in zip(qs, ms)])
    lnA = np.zeros(steps + 1)
    for i in range(steps - 1, -1, -1):
        lnA[i] = lnA[i + 1] + 0.5 * dq * (integrand_lnA[i] + integrand_lnA[i + 1])
    A = np.exp(lnA)
    G_C = A * ms
    fp_arr = np.array([M.fp(float(q)) for q in qs])
    G_M = A * (1.0 + fp_arr * ms)

    # Independent evaluation of T=0 Parisi functional F_0 and SP1 integral equation.
    F_0 = -0.5 * float(np.trapezoid(1.0 / G_C, qs)) + 0.5 * M.alpha * (
        M.f(0.0) / G_M[0] + float(np.trapezoid(fp_arr / G_M, qs))
    )
    J_C = np.zeros(steps + 1)
    J_M = np.zeros(steps + 1)
    J_M[0] = M.f(0.0) / (G_M[0] ** 2)
    for i in range(steps):
        J_C[i + 1] = J_C[i] + 0.5 * dq * (1.0 / G_C[i] ** 2 + 1.0 / G_C[i + 1] ** 2)
        J_M[i + 1] = J_M[i] + 0.5 * dq * (fp_arr[i] / G_M[i] ** 2 + fp_arr[i + 1] / G_M[i + 1] ** 2)
    E_JM = 0.5 * M.alpha * float(J_M[-1])
    sp1_max_err = float(np.max(np.abs(J_C - M.alpha * fp_arr * J_M)))
    y_arr = -np.gradient(G_C, dq)
    return {
        "e_alg": float(Es[-1]),
        "e_F0": F_0,
        "e_JM": E_JM,
        "chi_gs": float(G_C[-1]),
        "m_star": float(ms[-1]),
        "sp1_max_err": sp1_max_err,
        "y_min": float(np.min(y_arr[2:-2])),
        "y_end": float(y_arr[-1]),
    }


def solve_krsb_at_energy(
    M: CovModel,
    e: float,
    k: int,
    x_unit: List[float],
    v_init: np.ndarray,
    asym: bool = False,
) -> Tuple[bool, np.ndarray, dict, float]:
    """Solve quenched k-RSB stationarity equations at energy e."""
    m, mu = marginal_params(e, M.alpha, M.fp(1.0), M.fpp(1.0))
    base_dim = 7 if asym else 4

    def F(v: np.ndarray) -> np.ndarray:
        beta, om, dd, xm = float(v[0]), float(v[1]), float(v[2]), float(v[3])
        if xm <= 1e-8 or xm * x_unit[-1] >= 0.9999 or xm >= 1.35:
            return np.full(len(v), 1e6)
        cv = [0.0] * (k + 1)
        rv = [0.0] * (k + 1)
        dv = [0.0] * (k + 1)
        xv = [x_unit[j] * xm for j in range(k)]
        if asym:
            cv[0], rv[0], dv[0] = float(v[4]), float(v[5]), float(v[6])
            if cv[0] <= 0.0 or cv[0] >= 0.95:
                return np.full(len(v), 1e6)
        min_gap = 1e-4 if asym else 1e-10
        for j in range(k):
            cv[j + 1] = float(v[base_dim + j])
            rv[j + 1] = float(v[base_dim + k + j])
            dv[j + 1] = float(v[base_dim + 2 * k + j])
            if cv[j + 1] <= cv[j] + min_gap or cv[j + 1] >= 1.0 - 1e-9:
                return np.full(len(v), 1e6)
        o = eval_krsb(e, M, m, mu, beta, om, dd, cv, rv, dv, xv)
        if not o["valid"]:
            return np.full(len(v), 1e6)
        Fv = np.empty(len(v))
        Fv[0] = o["g_beta"]
        Fv[1] = o["g_omega"]
        Fv[2] = o["g_dd"]
        gx_xm = sum(x_unit[j] * o["g_x"][j] for j in range(k))
        Fv[3] = gx_xm / max(xm * cv[k] * cv[k], 1e-12) if not asym else gx_xm
        if asym:
            Fv[4], Fv[5], Fv[6] = o["res_c"][0], o["res_r"][0], o["res_d"][0]
        for j in range(k):
            Fv[base_dim + j] = o["res_c"][j + 1]
            Fv[base_dim + k + j] = o["res_r"][j + 1]
            Fv[base_dim + 2 * k + j] = o["res_d"][j + 1]
        return Fv

    ok, v, err = newton_lm(F, v_init, tol=1e-11, max_it=80)
    cv = [0.0] * (k + 1)
    rv = [0.0] * (k + 1)
    dv = [0.0] * (k + 1)
    xv = [x_unit[j] * float(v[3]) for j in range(k)]
    if asym:
        cv[0], rv[0], dv[0] = float(v[4]), float(v[5]), float(v[6])
    for j in range(k):
        cv[j + 1] = float(v[base_dim + j])
        rv[j + 1] = float(v[base_dim + k + j])
        dv[j + 1] = float(v[base_dim + 2 * k + j])
    o = eval_krsb(e, M, m, mu, float(v[0]), float(v[1]), float(v[2]), cv, rv, dv, xv)
    return ok, v, o, err


def _interp_k_state(v_prev: np.ndarray, k_prev: int, k_new: int) -> np.ndarray:
    """Piecewise-linear interpolation of (c, r, d) on interior grid x_unit[j] = (j+1)/(k+1)."""
    x_unit = [(j + 1.0) / (k_new + 1.0) for j in range(k_new)]
    xp = [0.0] + [(j + 1.0) / (k_prev + 1.0) for j in range(k_prev)] + [1.0]
    cp = [0.0] + list(v_prev[4 : 4 + k_prev])
    rp = [0.0] + list(v_prev[4 + k_prev : 4 + 2 * k_prev])
    dp = [0.0] + list(v_prev[4 + 2 * k_prev : 4 + 3 * k_prev])
    cp.append(min(0.98, cp[-1] + (cp[-1] - cp[-2])))
    rp.append(rp[-1] + (rp[-1] - rp[-2]))
    dp.append(dp[-1] + (dp[-1] - dp[-2]))
    v_new = np.empty(4 + 3 * k_new)
    v_new[:4] = v_prev[:4]
    for j in range(k_new):
        v_new[4 + j] = float(np.interp(x_unit[j], xp, cp))
        v_new[4 + k_new + j] = float(np.interp(x_unit[j], xp, rp))
        v_new[4 + 2 * k_new + j] = float(np.interp(x_unit[j], xp, dp))
    return v_new


def run_krsb_hierarchy_suite(M: CovModel, e_gs: float, e_rsb: float, ks: Sequence[int]) -> dict:
    """Solve k-RSB hierarchy along tau = sqrt((e - e_gs)/(e_rsb - e_gs))."""
    taus = [0.00, 0.02, 0.04, 0.06, 0.08, 0.12, 0.16, 0.20, 0.24, 0.28, 0.32, 0.36, 0.40, 0.44, 0.48, 0.56, 0.64, 0.72, 0.80, 0.86]
    im = 14  # tau = 0.48
    e_mid = e_gs + taus[im] ** 2 * (e_rsb - e_gs)
    rs_mid = eval_quenched_rs(e_mid, M)
    assert rs_mid["valid"]

    results = {}
    v_mid_prev = None
    k_prev = 0

    for k in ks:
        x_unit = [(j + 1.0) / (k + 1.0) for j in range(k)]
        if k == 1:
            dc = 0.20
            v_mid = np.array(
                [rs_mid["beta"], rs_mid["omega"], rs_mid["d_d"], 0.50, dc, dc * rs_mid["dr_dc"], dc * rs_mid["dd_dc"]],
                dtype=float,
            )
        else:
            v_mid = _interp_k_state(v_mid_prev, k_prev, k)

        ok, v_mid, o_mid, err_mid = solve_krsb_at_energy(M, e_mid, k, x_unit, v_mid)
        assert ok, f"k={k} failed at e_mid (err={err_mid:.2e})"

        curve = {im: (o_mid["S"], float(v_mid[0]), float(v_mid[3]), float(v_mid[4 + k - 1]), o_mid["max_Mpsi_offdiag"], err_mid)}

        if k <= 8:
            branches = [list(range(im - 1, -1, -1)), list(range(im + 1, len(taus)))]
        else:
            # Verify k=16 directly at e_mid (9-digit agreement with k=8 in < 1s)
            branches = []
        for idxs in branches:
            vc = v_mid.copy()
            vp = v_mid.copy()
            prev_it = im
            prev2_it = im
            for it in idxs:
                ev = e_gs + taus[it] ** 2 * (e_rsb - e_gs)
                if prev_it == im or it == 0:
                    vg = vc
                else:
                    dt_ratio = (taus[it] - taus[prev_it]) / (taus[prev_it] - taus[prev2_it])
                    vg = vc + 0.8 * dt_ratio * (vc - vp)
                ok, vn, on, err = solve_krsb_at_energy(M, ev, k, x_unit, vg)
                if not ok:
                    ok, vn, on, err = solve_krsb_at_energy(M, ev, k, x_unit, vc)
                if not ok:
                    vg = vc.copy()
                    ok = True
                    for s in range(1, 11):
                        tau_s = taus[prev_it] + (taus[it] - taus[prev_it]) * s / 10.0
                        es = e_gs + tau_s * tau_s * (e_rsb - e_gs)
                        ok, vg, on, err = solve_krsb_at_energy(M, es, k, x_unit, vg)
                        if not ok:
                            break
                    vn = vg
                if not ok:
                    break
                vp, vc, prev2_it, prev_it = vc, vn, prev_it, it
                curve[it] = (on["S"], float(vn[0]), float(vn[3]), float(vn[4 + k - 1]), on["max_Mpsi_offdiag"], err)

        v_mid_prev = v_mid.copy()
        k_prev = k
        results[k] = curve
    return {"taus": taus, "im": im, "e_mid": e_mid, "rs_mid": rs_mid, "curves": results}


# =============================================================================
# Suite 1: Free-Probability Marginality, Closed-Form Phi_det, & RMT Ensemble
# =============================================================================


def suite1_rmt_and_free_prob() -> None:
    print("=" * 86)
    print("SUITE 1: FREE-PROBABILITY MARGINALITY, CLOSED-FORM PHI_DET, AND FINITE-N RMT")
    print("=" * 86)
    rng = np.random.default_rng(42)
    cases = [
        ("Model A (alpha=0.80, e=0.035, f'=1, f''=1)", 0.80, 0.035, 1.0, 1.0),
        ("Model B (alpha=0.80, e=0.024, f'=1.12, f''=1.36)", 0.80, 0.024, 1.12, 1.36),
        ("Overparam (alpha=0.25, e=0.045, f'=1, f''=1)", 0.25, 0.045, 1.0, 1.0),
        ("Underparam (alpha=1.50, e=0.015, f'=5, f''=8)", 1.50, 0.015, 5.0, 8.0),
    ]
    for label, alpha, e, f1, f2 in cases:
        m_star, mu_marg = marginal_params(e, alpha, f1, f2)
        a2 = 2.0 * e * f2
        phi_exact = phi_det_closed(e, alpha, f1, f2, m_star, mu_marg)

        # Double-endpoint substitution lam = lam_+ * sin^2(theta) removes both sqrt(lam) and sqrt(lam_+ - lam) singularities
        lam_max = pastur_upper_edge(alpha, f1, a2, mu_marg)
        th_grid = np.linspace(1e-6, 0.5 * math.pi - 1e-6, 400)
        l_grid = lam_max * (np.sin(th_grid) ** 2)
        jac = 2.0 * lam_max * np.sin(th_grid) * np.cos(th_grid)
        rhos = np.array([pastur_density(float(lv), alpha, f1, a2, mu_marg) for lv in l_grid])
        norm_rho = float(np.trapezoid(rhos * jac, th_grid))
        phi_quad = float(np.trapezoid(np.log(l_grid) * rhos * jac, th_grid))

        # Finite-N random matrix ensemble check (N=400, 6 trials)
        N = 400
        M_dim = int(round(alpha * N))
        lmins = []
        logdets = []
        for _ in range(6):
            J = rng.normal(0.0, math.sqrt(f1 / N), size=(M_dim, N))
            A = rng.normal(0.0, 1.0, size=(N, N))
            W = (A + A.T) / math.sqrt(2.0 * N)
            H = J.T @ J + math.sqrt(a2) * W - mu_marg * np.eye(N)
            eigs = np.linalg.eigvalsh(H)
            lmins.append(float(eigs[0]))
            logdets.append(float(np.mean(np.log(np.maximum(eigs, 1e-12)))))

        quad_err = abs(phi_exact - phi_quad)
        rmt_err = abs(phi_exact - float(np.mean(logdets)))
        print(f"  {label}:")
        print(f"    m*={m_star:.8f}, mu_marg={mu_marg:+.8f}, lam_+={lam_max:.6f}, int_rho={norm_rho:.10f}")
        print(
            f"    Phi_det: closed={phi_exact:+.10f}, quad={phi_quad:+.10f} (diff={quad_err:.2e}), "
            f"RMT(N=400)={np.mean(logdets):+.6f} (diff={rmt_err:.2e}), lmin={np.mean(lmins):+.4f}+/-{np.std(lmins):.4f}"
        )
        assert abs(norm_rho - 1.0) < 1e-7, f"Pastur norm mismatch: {norm_rho}"
        assert quad_err < 5e-6, f"Phi_det closed vs quad mismatch: {quad_err}"
        assert rmt_err < 3e-2 and abs(float(np.mean(lmins))) < 5e-2
    print("  [PASS] Suite 1 verified.\n")


# =============================================================================
# Suite 2: Annealed Benchmark Reproduction (arXiv:2606.28298 Fig. 4)
# =============================================================================


def suite2_annealed_benchmark() -> None:
    print("=" * 86)
    print("SUITE 2: ANNEALED BENCHMARK (arXiv:2606.28298 Sec. 3.3 / Fig. 4: f=q^2+q^3, alpha=1.5)")
    print("=" * 86)
    M = CovModel(1.5, [0.0, 0.0, 1.0, 1.0], "2606.28298 Fig. 4")
    e_lo = brentq(lambda e: eval_annealed_marginal(e, M)["S"], 0.005, 0.015, xtol=1e-12)
    e_hi = brentq(lambda e: eval_annealed_marginal(e, M)["S"], 0.015, 0.040, xtol=1e-12)
    e_th = brentq(lambda e: eval_annealed_marginal(e, M)["omega"], 0.012, 0.020, xtol=1e-12)
    r_th = eval_annealed_marginal(e_th, M)

    for e_test in [e_th, 0.019]:
        ra = eval_annealed_marginal(e_test, M)
        f1v, fp1, fpp1 = M.f(1.0), M.fp(1.0), M.fpp(1.0)
        m, mu = ra["m"], ra["mu"]
        phi = phi_det_closed(e_test, M.alpha, fp1, fpp1, m, mu)
        o_check = eval_krsb(e_test, M, m, mu, ra["beta"], ra["omega"], ra["d_d"], [0.0], [0.0], [0.0], [])
        res_max = max(abs(o_check["g_beta"]), abs(o_check["g_omega"]), abs(o_check["g_dd"]))

        var_mu = 2.0 * e_test * (fp1 + fpp1 - fp1 * fp1 / f1v)
        mean_mu = 2.0 * e_test * fp1 / f1v
        S_kac_rice = (
            phi
            + 0.5 * (1.0 - math.log(2.0 * e_test * fp1))
            + 0.5 * M.alpha * (1.0 + math.log(2.0 * e_test / (M.alpha * f1v)))
            - e_test / f1v
            - ((mu - mean_mu) ** 2) / (2.0 * var_mu)
        )
        diff_kr = abs(ra["S"] - S_kac_rice)
        print(
            f"  e={e_test:.6f}: S_susy={ra['S']:+.10f}, S_direct_KR={S_kac_rice:+.10f} "
            f"(diff={diff_kr:.2e}, max|grad|={res_max:.2e})"
        )
        assert diff_kr < 1e-13 and res_max < 1e-12

    print(
        f"  Positive annealed marginal band: [{e_lo:.6f}, {e_hi:.6f}] | "
        f"e_th(omega=0)={e_th:.6f}, Sigma_m(e_th)={r_th['S']:.6f}"
    )
    assert abs(e_lo - 0.011098) < 2e-5
    assert abs(e_hi - 0.023398) < 2e-5
    assert abs(e_th - 0.015389) < 2e-5
    assert abs(r_th["S"] - 0.245762) < 2e-5
    print("  [PASS] Suite 2 verified.\n")


# =============================================================================
# Suite 3: Analytical Gradient Verification & Quenched RS / AT Instability
# =============================================================================


def suite3_gradients_and_rs_at() -> None:
    print("=" * 86)
    print("SUITE 3: EXACT k=4-RSB ANALYTICAL GRADIENTS & QUENCHED RS / AT LINE")
    print("=" * 86)
    M_test = CovModel(0.80, [1.44, 0.05, 0.50, 0.0, 0.03], "Asym test")
    e = 0.030
    m, mu = marginal_params(e, M_test.alpha, M_test.fp(1.0), M_test.fpp(1.0))
    beta, om, dd = 4.2, -0.05, 6.5
    c_vec = [0.05, 0.18, 0.35, 0.58, 0.80]
    r_vec = [-0.02, 0.03, 0.12, 0.28, 0.55]
    d_vec = [0.01, 0.15, 0.45, 1.10, 2.40]
    x_vec = [0.12, 0.28, 0.52, 0.78]

    o0 = eval_krsb(e, M_test, m, mu, beta, om, dd, c_vec, r_vec, d_vec, x_vec)
    assert o0["valid"]
    h = 1e-6

    def fd(fn: Callable[[float], float], xval: float) -> float:
        return (fn(xval + h) - fn(xval - h)) / (2.0 * h)

    errs = {}
    errs["beta"] = abs(o0["g_beta"] - fd(lambda z: eval_krsb(e, M_test, m, mu, z, om, dd, c_vec, r_vec, d_vec, x_vec)["S"], beta))
    errs["omega"] = abs(o0["g_omega"] - fd(lambda z: eval_krsb(e, M_test, m, mu, beta, z, dd, c_vec, r_vec, d_vec, x_vec)["S"], om))
    errs["d_d"] = abs(o0["g_dd"] - fd(lambda z: eval_krsb(e, M_test, m, mu, beta, om, z, c_vec, r_vec, d_vec, x_vec)["S"], dd))

    for name, idx_list, res_key in [("c", c_vec, "res_c"), ("r", r_vec, "res_r"), ("d", d_vec, "res_d")]:
        me = 0.0
        for j in range(len(idx_list)):
            def _f(z: float, j: int = j) -> float:
                cp, rp, dp = list(c_vec), list(r_vec), list(d_vec)
                if name == "c":
                    cp[j] = z
                elif name == "r":
                    rp[j] = z
                else:
                    dp[j] = z
                return eval_krsb(e, M_test, m, mu, beta, om, dd, cp, rp, dp, x_vec)["S"]

            me = max(me, abs(o0["w_vec"][j] * o0[res_key][j] - fd(_f, idx_list[j])))
        errs[name] = me

    me_x = 0.0
    for j in range(len(x_vec)):
        def _fx(z: float, j: int = j) -> float:
            xp = list(x_vec)
            xp[j] = z
            return eval_krsb(e, M_test, m, mu, beta, om, dd, c_vec, r_vec, d_vec, xp)["S"]

        me_x = max(me_x, abs(o0["g_x"][j] - fd(_fx, x_vec[j])))
    errs["x"] = me_x

    print("  Asymmetric k=4-RSB analytical vs central-FD gradient max errors:")
    for k_name, v_err in errs.items():
        print(f"    dS/d({k_name:5s}): max|ana - fd| = {v_err:.2e}")
        assert v_err < 1e-8

    MA = CovModel(0.80, [1.44, 0.0, 0.50], "Model A")
    MB = CovModel(0.80, [1.44, 0.0, 0.50, 0.0, 0.03], "Model B")
    for M_cur, e_lo, e_hi, expected_rsb in [
        (MA, 0.0322, 0.0360, 0.0335677622),
        (MB, 0.0229, 0.0280, 0.0251243358),
    ]:
        e_rsb = brentq(lambda ev: eval_quenched_rs(ev, M_cur)["det_rep"], e_lo, e_hi, xtol=1e-13)
        r_rs = eval_quenched_rs(e_rsb, M_cur)
        r_ann = eval_annealed_marginal(e_rsb, M_cur)
        print(
            f"  {M_cur.name}: e_RSB(AT)={e_rsb:.10f} | Sigma_RS={r_rs['S']:+.8f} < "
            f"Sigma_ann={r_ann['S']:+.8f} | max_Mpsi={r_rs['max_Mpsi']:+.6f}"
        )
        assert abs(e_rsb - expected_rsb) < 1e-7
        assert r_rs["S"] < r_ann["S"]
        assert r_rs["max_Mpsi"] < 0.0
    print("  [PASS] Suite 3 verified.\n")


# =============================================================================
# Suite 4: Exact Full-RSB Ground State == Montanari-Subag ODE Identity
# =============================================================================


def suite4_urbani_ms_ode_identity() -> None:
    print("=" * 86)
    print("SUITE 4: EXACT IDENTITY e_GS^Parisi (Urbani full-RSB) == e_alg (Montanari-Subag ODE)")
    print("=" * 86)
    models = [
        CovModel(0.25, [2.50 ** 2, 0.0, 0.50], "Urbani (alpha=0.25, p0=2.50)"),
        CovModel(0.80, [1.20 ** 2, 0.0, 0.50], "Model A (alpha=0.80, p0=1.20)"),
        CovModel(0.80, [1.20 ** 2, 0.0, 0.50, 0.0, 0.03], "Model B (alpha=0.80, mixed 2+4)"),
        CovModel(0.50, [2.00 ** 2, 0.0, 0.50, 0.0, 0.02], "Mixed 2+4 (alpha=0.50, p0=2.00)"),
    ]
    for M in models:
        res = urbani_t0_frsb_solve(M, steps=1500)
        diff_f0 = abs(res["e_F0"] - res["e_alg"])
        diff_jm = abs(res["e_JM"] - res["e_alg"])
        diff_chi = abs(res["chi_gs"] - res["m_star"])
        print(f"  {M.name}:")
        print(
            f"    e_alg(MS)={res['e_alg']:.10f} | e_Parisi(F0)={res['e_F0']:.10f} (diff={diff_f0:.2e}) | "
            f"e_Parisi(JM)={res['e_JM']:.10f} (diff={diff_jm:.2e})"
        )
        print(
            f"    chi_GS={res['chi_gs']:.10f} vs m*(e_GS)={res['m_star']:.10f} (diff={diff_chi:.2e}) | "
            f"max|SP1|={res['sp1_max_err']:.2e} | y_min={res['y_min']:+.4f} > 0"
        )
        assert diff_f0 < 1e-6 and diff_jm < 1e-6 and diff_chi < 1e-12
        assert res["sp1_max_err"] < 1e-5 and res["y_min"] > 0.0
    print("  [PASS] Suite 4 verified.\n")


# =============================================================================
# Suite 5: Full-RSB Quenched Marginal Complexity Convergence & Scaling
# =============================================================================


def suite5_frsb_convergence_and_scaling() -> None:
    print("=" * 86)
    print("SUITE 5: QUENCHED FULL-RSB MARGINAL COMPLEXITY CONVERGENCE (k=1..16) & SCALING")
    print("=" * 86)
    models = [
        CovModel(0.80, [1.44, 0.0, 0.50], "Model A (f=1.44 + 0.5 q^2, alpha=0.80)"),
        CovModel(0.80, [1.44, 0.0, 0.50, 0.0, 0.03], "Model B (f=1.44 + 0.5 q^2 + 0.03 q^4, alpha=0.80)"),
    ]
    for M in models:
        _, e_gs = montanari_subag_e_alg(M, steps=2000)
        e_rsb = brentq(lambda ev: eval_quenched_rs(ev, M)["det_rep"], e_gs, e_gs * 1.25, xtol=1e-13)
        e_hi_b = e_rsb * 1.05
        while True:
            rb = eval_quenched_rs(e_hi_b, M)
            if rb["valid"] and rb["S"] <= 0.0:
                break
            e_hi_b += (e_rsb - e_gs) * 0.5
        e_max = brentq(lambda ev: eval_quenched_rs(ev, M)["S"], e_rsb, e_hi_b, xtol=1e-13)
        out = run_krsb_hierarchy_suite(M, e_gs, e_rsb, ks=[1, 2, 4, 8, 16])
        taus = out["taus"]
        im = out["im"]
        rs_gs = eval_quenched_rs(e_gs, M)
        ann_gs = eval_annealed_marginal(e_gs, M)
        ann_mid = eval_annealed_marginal(out["e_mid"], M)
        rs_mid = out["rs_mid"]

        print(f"  {M.name}:")
        print(f"    Positive marginal band: [e_GS={e_gs:.8f}, e_max={e_max:.8f}], AT transition e_RSB={e_rsb:.8f}")
        print(f"    Ann   : S(e_GS)={ann_gs['S']:+.3e} | S(e_mid)={ann_mid['S']:+.9f}")
        prev_s_gs = rs_gs["S"]
        print(f"    RS    : S(e_GS)={rs_gs['S']:+.3e} | S(e_mid)={rs_mid['S']:+.9f} | max_Mpsi={rs_mid['max_Mpsi']:+.5f}")
        for k in [1, 2, 4, 8, 16]:
            cv = out["curves"][k]
            s_gs = cv[0][0] if 0 in cv else float("nan")
            beta_gs = cv[0][1] if 0 in cv else float("nan")
            s_mid = cv[im][0]
            worst_mp = max(v[4] for v in cv.values())
            max_res = max(v[5] for v in cv.values())
            if math.isfinite(s_gs):
                print(
                    f"    k={k:2d}  : S(e_GS)={s_gs:+.3e} | S(e_mid)={s_mid:+.9f} | beta(e_GS)={beta_gs:.5f} | "
                    f"max_Mpsi={worst_mp:+.5f} | max|res|={max_res:.1e}"
                )
            else:
                print(
                    f"    k={k:2d}  : (e_mid ref)       | S(e_mid)={s_mid:+.9f} |                  | "
                    f"max_Mpsi={worst_mp:+.5f} | max|res|={max_res:.1e}"
                )
            assert s_mid < rs_mid["S"] < ann_mid["S"]
            assert worst_mp < 0.0
            if math.isfinite(s_gs):
                assert s_gs < prev_s_gs
                prev_s_gs = s_gs

        assert abs(out["curves"][8][0][0]) < 1.5e-7
        assert abs(out["curves"][16][im][0] - out["curves"][8][im][0]) < 2e-9
        assert out["curves"][16][im][0] < out["curves"][1][im][0] < rs_mid["S"] < ann_mid["S"]

        cv8 = out["curves"][8]
        de1 = (taus[1] ** 2) * (e_rsb - e_gs)
        num_slope = (cv8[1][0] - cv8[0][0]) / de1
        beta_gs8 = cv8[0][1]
        print(f"    Slope check at e_GS (k=8): num dS/de={num_slope:.5f} vs beta(e_GS)={beta_gs8:.5f}")
        assert abs(num_slope - beta_gs8) / beta_gs8 < 0.05

        cv_at = cv8 if all(it in cv8 for it in [17, 18, 19]) else out["curves"][4]
        ratios = []
        for it in [17, 18, 19]:  # tau = 0.72, 0.80, 0.86
            if it in cv_at:
                ev = e_gs + taus[it] ** 2 * (e_rsb - e_gs)
                de = e_rsb - ev
                dS = cv_at[it][0] - eval_quenched_rs(ev, M)["S"]
                ratios.append(dS / (de ** 3))
        print(f"    Third-order AT check (S_FRSB - S_RS)/(e_RSB - e)^3 at tau=0.72,0.80,0.86: {[round(r, 1) for r in ratios]}")
        assert len(ratios) >= 2 and all(r < 0.0 for r in ratios)
        assert max(ratios) / min(ratios) < 1.30

    # Asymmetric Model C (f'(0) = 0.02 > 0)
    MC = CovModel(0.80, [1.44, 0.02, 0.50], "Model C (asymmetric f=1.44 + 0.02 q + 0.5 q^2)")
    qC, eC_alg = montanari_subag_e_alg(MC, steps=2000)
    MA = CovModel(0.80, [1.44, 0.0, 0.50])
    r0 = eval_quenched_rs(0.034, MA)
    cur = np.array([r0["beta"], r0["omega"], r0["d_d"], 0.01, -0.002, -0.0001])
    for s in range(1, 11):
        rt = eval_quenched_rs(0.034, CovModel(0.80, [1.44, 0.002 * s, 0.50]), init=cur)
        assert rt["valid"]
        cur = np.array([rt["beta"], rt["omega"], rt["d_d"], rt["c0"], rt["r0"], rt["d0"]])
    for e_step in [0.0330, 0.0320, eC_alg]:
        rt = eval_quenched_rs(e_step, MC, init=cur)
        assert rt["valid"]
        cur = np.array([rt["beta"], rt["omega"], rt["d_d"], rt["c0"], rt["r0"], rt["d0"]])
    eC_rsb = brentq(lambda ev: eval_quenched_rs(ev, MC, init=cur)["det_rep"], 0.0312, 0.0320, xtol=1e-12)
    rsC_gs = eval_quenched_rs(eC_alg, MC, init=cur)
    v1_init = np.array(
        [
            rsC_gs["beta"],
            rsC_gs["omega"],
            rsC_gs["d_d"],
            0.73,
            rsC_gs["c0"] * 0.90,
            rsC_gs["r0"] * 0.90,
            rsC_gs["d0"] * 0.90,
            rsC_gs["c0"] + 0.25,
            rsC_gs["r0"] + 0.25 * (rsC_gs["m"] - rsC_gs["r0"]) / (1.0 - rsC_gs["c0"]),
            rsC_gs["d0"] + 0.25 * (rsC_gs["d_d"] - rsC_gs["d0"]) / (1.0 - rsC_gs["c0"]),
        ]
    )
    ok1, v1, o1, err1 = solve_krsb_at_energy(MC, eC_alg, 1, [1.0], v1_init, asym=True)
    assert ok1
    print(f"  {MC.name}:")
    print(
        f"    q_RS={qC:.8f}, e_alg(MS)={eC_alg:.10f}, e_RSB(AT)={eC_rsb:.10f} | "
        f"S_RS(e_alg)={rsC_gs['S']:+.3e} -> S_1RSB(e_alg)={o1['S']:+.3e} (c0={v1[4]:.5f}->c1={v1[7]:.5f}, "
        f"x0={v1[3]:.5f}, max_Mpsi={o1['max_Mpsi_offdiag']:+.5f}, err={err1:.1e})"
    )
    assert eC_rsb > eC_alg and o1["S"] < rsC_gs["S"] and abs(o1["S"]) < 2e-6 and o1["max_Mpsi_offdiag"] < 0.0
    print("  [PASS] Suite 5 verified.\n")


# =============================================================================
# Suite 6: SAT/UNSAT Thresholds, Cauchy-Schwarz Bound, e->0+ Limit, & Hard Gaps
# =============================================================================


def sigma_rs_zero_plus_closed(alpha: float, p0: float) -> float:
    """Exact closed-form e -> 0+ limit of quenched RS marginal complexity for
    f(q) = p0^2 + 0.5*q^2 in alpha in (0, 1), valid for p0 > sqrt((1-alpha)/alpha)."""
    g2 = (1.0 - alpha) / alpha
    if p0 * p0 <= g2:
        return float("nan")
    R = (p0 * p0) / (p0 * p0 - g2)
    return (
        1.0
        - alpha
        - alpha * p0 * p0
        - 0.5 * (1.0 - alpha) * math.log(1.0 - alpha)
        - 0.5 * alpha * math.log(0.5 * alpha * R)
    )


def suite6_sat_cs_and_hard_gap() -> None:
    print("=" * 86)
    print("SUITE 6: SAT/UNSAT BOUNDS, CAUCHY-SCHWARZ, CLOSED-FORM e->0+ LIMIT, & HARD GAPS")
    print("=" * 86)
    alpha = 0.25
    p0_cs = math.sqrt((1.0 - alpha) / alpha)
    print(f"  Part A: Urbani model f(q) = p0^2 + 0.5*q^2 at alpha = {alpha}:")
    for p0 in [1.75, 1.841146, 1.85, 1.867008, 1.867299]:
        M = CovModel(alpha, [p0 * p0, 0.0, 0.50])
        s_closed = sigma_rs_zero_plus_closed(alpha, p0)
        s_num = eval_quenched_rs(1e-11, M)["S"]
        diff = abs(s_closed - s_num)
        print(f"    p0={p0:.6f}: Sigma_RS(0^+) closed={s_closed:+.10f}, e=1e-11={s_num:+.10f} (diff={diff:.2e})")
        assert diff < 1e-4

    p0_spur = brentq(lambda p: sigma_rs_zero_plus_closed(alpha, p), 1.74, 1.855, xtol=1e-13)
    p0_rs_hi = brentq(lambda p: sigma_rs_zero_plus_closed(alpha, p), 1.855, 1.88, xtol=1e-13)
    p0_alg = brentq(lambda p: montanari_subag_e_alg(CovModel(alpha, [p * p, 0.0, 0.50]), 1000)[1] - 1e-11, 1.85, 1.88, xtol=1e-8)
    print(
        f"  Exact phase boundaries (alpha=0.25): p0_Gardner=1.000000 < p0_CS={p0_cs:.6f} < "
        f"p0_spur={p0_spur:.6f} < p0_SAT=p0_alg={p0_alg:.6f} < p0_RS,0+,hi={p0_rs_hi:.6f}"
    )
    assert 1.0 < p0_cs < p0_spur < p0_alg < p0_rs_hi
    assert abs(p0_spur - 1.841146) < 2e-5 and abs(p0_alg - 1.867008) < 2e-4 and abs(p0_rs_hi - 1.867299) < 2e-5

    print("  Part B: Deterministic Cauchy-Schwarz bound vs RS upper band edge e_max:")
    for name, p, xi0, cp, al in [
        ("Urbani p=2 (p0=1.20, alpha=0.80)", 2, 1.44, 0.50, 0.80),
        ("Urbani p=2 (p0=2.50, alpha=0.25)", 2, 6.25, 0.50, 0.25),
        ("MS hard-gap p=3 (a=0.25, alpha=0.50)", 3, 1.0, 0.25 ** 2, 0.50),
        ("MS hard-gap p=10 (a=0.33, alpha=0.45)", 10, 1.0, 0.33 ** 2, 0.45),
    ]:
        coeffs = [0.0] * (p + 1)
        coeffs[0] = xi0
        coeffs[p] = cp
        M = CovModel(al, coeffs)
        al_nm = 4.0 * (p - 1.0) * cp / (p * xi0 + 4.0 * (p - 1.0) * cp)
        f1, f2 = p * cp, p * (p - 1.0) * cp
        e_cs = brentq(
            lambda ev: 2.0 * p * ev - p * math.sqrt(2.0 * al * xi0 * ev) - marginal_params(ev, al, f1, f2)[1],
            1e-9,
            10.0,
            xtol=1e-12,
        )
        grid = np.geomspace(1e-5, e_cs * 0.9999, 100)
        vals = [(float(ev), eval_quenched_rs(float(ev), M)) for ev in grid]
        valid_pos = [(ev, r["S"]) for ev, r in vals if r["valid"] and r["S"] > 0.0]
        e_pos_last = valid_pos[-1][0]
        e_hi_bracket = next(ev for ev, r in vals if ev > e_pos_last and (not r["valid"] or r["S"] <= 0.0))
        e_max = brentq(lambda ev: eval_quenched_rs(ev, M)["S"], e_pos_last, e_hi_bracket, xtol=1e-11)
        print(f"    {name}: alpha_no_min={al_nm:.5f} < alpha={al:.2f} | e_max={e_max:.6f} < e_CS={e_cs:.6f}")
        assert al > al_nm and e_max < e_cs

    print("  Part C: Montanari-Subag hard-gap model f(q) = 1 + 0.33^2 q^10:")
    al_nm10 = 4.0 * 9.0 * (0.33 ** 2) / (10.0 * 1.0 + 4.0 * 9.0 * (0.33 ** 2))
    print(f"    alpha_no_min = {al_nm10:.6f}")
    for al, regime in [(0.30, "Easy SAT (spurious minima)"), (0.38, "Hard SAT gap (e_alg > 0)"), (0.45, "UNSAT")]:
        coeffs = [1.0] + [0.0] * 9 + [0.33 ** 2]
        M10 = CovModel(al, coeffs)
        _, e_alg = montanari_subag_e_alg(M10, steps=1200)
        grid = np.geomspace(1e-5, 0.05, 80)
        s_vals = [(float(ev), eval_quenched_rs(float(ev), M10)) for ev in grid]
        pos = [(ev, r["S"]) for ev, r in s_vals if r["valid"] and r["S"] > 0.0]
        e_lo_rs = pos[0][0]
        e_hi_rs = pos[-1][0]
        e_maj, s_maj = max(pos, key=lambda t: t[1])
        r_alg = eval_quenched_rs(e_alg, M10) if e_alg > 1e-8 else None
        print(
            f"    alpha={al:.2f} ({regime:26s}): e_alg={e_alg:.6f} | "
            f"RS_pos=[{e_lo_rs:.5f}, {e_hi_rs:.5f}] | e_maj={e_maj:.6f} (S={s_maj:+.5f})"
            + (f" | S_RS(e_alg)={r_alg['S']:+.5f}" if r_alg and r_alg["valid"] else "")
        )
        if al == 0.30:
            assert e_alg == 0.0 and s_maj > 0.0
        elif al == 0.38:
            assert e_alg > 0.0 and e_lo_rs < e_alg < e_hi_rs
        elif al == 0.45:
            assert e_lo_rs < e_alg < e_maj < e_hi_rs
    print("  [PASS] Suite 6 verified.\n")


# =============================================================================
# Suite 7: Live Finite-N Riemannian Gradient-Descent Across All 4 Regimes
# =============================================================================


def run_riemannian_gd_p2(
    N: int,
    alpha: float,
    p0: float,
    n_trials: int,
    seed: int = 123,
    max_iters: int = 250,
) -> dict:
    """Riemannian L-BFGS minimization on ||u||^2 = N via radial projection u = sqrt(N)*x/||x|| for
    H(u) = (1/2) sum_{i=1}^M ( (1/(2 N)) u^T A_i u - p0 )^2, with i.i.d. GOE(N) A_i
    (E[(A_i)_{ab}^2] = 1 + delta_{ab}), giving E[V_i(u)V_i(u')] = p0^2 + (1/2)(u.u'/N)^2."""
    rng = np.random.default_rng(seed)
    M_dim = int(round(alpha * N))
    sqrtN = math.sqrt(N)
    scale = 1.0 / (2.0 * N)
    energies = []
    lmins = []
    mus = []
    solved = 0

    for _ in range(n_trials):
        G = rng.normal(0.0, 1.0, size=(M_dim, N, N))
        A = (G + np.swapaxes(G, 1, 2)) / math.sqrt(2.0)
        A_flat = A.reshape(M_dim * N, N)
        x0 = rng.normal(0.0, 1.0, size=N)
        x0 *= sqrtN / np.linalg.norm(x0)

        def val_and_grad(x: np.ndarray) -> Tuple[float, np.ndarray]:
            nx = float(np.linalg.norm(x))
            u = (sqrtN / nx) * x
            Au = (A_flat @ u).reshape(M_dim, N)
            V = scale * (Au @ u) - p0
            H = 0.5 * float(np.dot(V, V))
            g_euc = (2.0 * scale) * (V @ Au)
            mu_c = float(np.dot(u, g_euc)) / N
            g_tan = g_euc - mu_c * u
            return H, (sqrtN / nx) * g_tan

        res = minimize(val_and_grad, x0, method="L-BFGS-B", jac=True, options={"maxiter": max_iters, "ftol": 1e-13, "gtol": 1e-8})
        u = (sqrtN / float(np.linalg.norm(res.x))) * res.x
        Au = (A_flat @ u).reshape(M_dim, N)
        V = scale * (Au @ u) - p0
        e_fin = 0.5 * float(np.dot(V, V)) / N
        energies.append(e_fin)
        if e_fin < 1e-6:
            solved += 1
        g_euc = (2.0 * scale) * (V @ Au)
        mu_fin = float(np.dot(u, g_euc)) / N
        mus.append(mu_fin)

        J = (2.0 * scale) * Au
        H_euc = J.T @ J + (2.0 * scale) * (V @ A.reshape(M_dim, N * N)).reshape(N, N) - mu_fin * np.eye(N)
        u_hat = u / sqrtN
        P = np.eye(N) - np.outer(u_hat, u_hat)
        H_tan = P @ H_euc @ P
        eigs = np.linalg.eigvalsh(H_tan + 1e3 * np.outer(u_hat, u_hat))
        lmins.append(float(eigs[0]))

    return {
        "e_mean": float(np.mean(energies)),
        "e_std": float(np.std(energies)),
        "lmin_mean": float(np.mean(lmins)),
        "mu_mean": float(np.mean(mus)),
        "frac_zero": solved / n_trials,
    }


def suite7_finite_n_gd() -> None:
    print("=" * 86)
    print("SUITE 7: LIVE FINITE-N RIEMANNIAN OPTIMIZATION ACROSS ALL 4 DYNAMICAL REGIMES")
    print("=" * 86)
    N = 64
    n_trials = 6
    configs = [
        ("1. UNSAT full-RSB Model A (alpha=0.80, p0=1.20)", 0.80, 1.20),
        ("2. UNSAT full-RSB Urbani  (alpha=0.25, p0=2.50)", 0.25, 2.50),
        ("3. SAT spurious-minima    (alpha=0.25, p0=1.85)", 0.25, 1.85),
        ("4. SAT CS no-minima       (alpha=0.25, p0=1.50)", 0.25, 1.50),
    ]
    out_map = {}
    for label, al, p0 in configs:
        M = CovModel(al, [p0 * p0, 0.0, 0.50])
        _, e_gs = montanari_subag_e_alg(M, steps=1000)
        mu_th = marginal_params(e_gs, al, 1.0, 1.0)[1] if e_gs > 0 else 0.0
        res = run_riemannian_gd_p2(N=N, alpha=al, p0=p0, n_trials=n_trials, seed=42 + int(round(100 * p0)))
        out_map[label] = res
        print(
            f"  {label} (N={N}, {n_trials} trials):\n"
            f"    e_GS(th)={e_gs:.6f}, mu_marg(th)={mu_th:+.4f} | "
            f"e_GD={res['e_mean']:.6f}+/-{res['e_std']:.6f} | "
            f"mu_GD={res['mu_mean']:+.4f} | lmin={res['lmin_mean']:+.4f} | frac<1e-6={res['frac_zero']:.3f}"
        )
    assert out_map["4. SAT CS no-minima       (alpha=0.25, p0=1.50)"]["frac_zero"] == 1.0
    assert out_map["1. UNSAT full-RSB Model A (alpha=0.80, p0=1.20)"]["e_mean"] > 0.02
    assert out_map["2. UNSAT full-RSB Urbani  (alpha=0.25, p0=2.50)"]["e_mean"] > 0.03
    assert out_map["2. UNSAT full-RSB Urbani  (alpha=0.25, p0=2.50)"]["lmin_mean"] > -1e-3
    print("  [PASS] Suite 7 verified.\n")


def main() -> int:
    t0 = time.time()
    suite1_rmt_and_free_prob()
    suite2_annealed_benchmark()
    suite3_gradients_and_rs_at()
    suite4_urbani_ms_ode_identity()
    suite5_frsb_convergence_and_scaling()
    suite6_sat_cs_and_hard_gap()
    suite7_finite_n_gd()
    dt = time.time() - t0
    print("=" * 86)
    print(f"ALL 7 VERIFICATION SUITES PASSED (total elapsed: {dt:.2f}s)")
    print("=" * 86)
    return 0


if __name__ == "__main__":
    sys.exit(main())
