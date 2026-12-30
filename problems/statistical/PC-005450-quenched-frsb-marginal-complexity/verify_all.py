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
        if math.isfinite(err_h) and err_h < 1e-11:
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

    return err < (5e-8 if n<=16 else 5e-6), x, err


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

    ok, v, err = newton_lm(F, v_init, tol=2e-12, max_it=110)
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
        v_new[4 + j] = (1-1e-5)*float(np.interp(x_unit[j], xp, cp))+1e-5*x_unit[j]*cp[-1]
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
        if not ok and k>=8:
            # Re-interpolate from the last reliable small hierarchy.
            v_mid = _interp_k_state(state4,4,k)
            ok, v_mid, o_mid, err_mid = solve_krsb_at_energy(M,e_mid,k,x_unit,v_mid)
        if not ok:
            print("unresolved midpoint",k,err_mid)
            break
        if k==4: state4=v_mid.copy()

        curve = {im: (o_mid["S"], float(v_mid[0]), float(v_mid[3]), float(v_mid[4 + k - 1]), o_mid["max_Mpsi_offdiag"], err_mid)}

        if k <= 16:
            branches = [list(range(im - 1, -1, -1))]
        else:
            # Only a midpoint solve for k=32.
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
                if it==0 and k==4: base_end=vn.copy()
                curve[it] = (on["S"], float(vn[0]), float(vn[3]), float(vn[4 + k - 1]), on["max_Mpsi_offdiag"], err)

        if 4<k<=16 and 'base_end' in locals():
            # Independent endpoint solves. Do not pick on the basis of S.
            for r in (0.99,1.,1.02):
                guess=_interp_k_state(base_end,4,k)
                guess[3]=min(r*guess[3],.999*(k+1)/k)
                ok,v,o,err=solve_krsb_at_energy(M,e_gs,k,x_unit,guess)
                if ok and err<curve.get(0,[float('inf')])[-1]:
                    curve[0]=(o["S"],float(v[0]),float(v[3]),float(v[3+k]),o["max_Mpsi_offdiag"],err)
        if k==8 and 0 in curve:
            # Resolve the endpoint using its own stretch as a seed.
            seed=_interp_k_state(base_end,4,8)
            seed[3]=curve[0][2]
            ok,seed,_,err=solve_krsb_at_energy(M,e_gs,k,x_unit,seed)
            if ok: end8=seed.copy()
        if k==16 and 'end8' in locals():
            for r in (1.,0.98,1.01,0.95,1.03):
                guess=_interp_k_state(end8,8,k)
                guess[3]=min(r*guess[3],.999*(k+1)/k)
                ok,v,o,err=solve_krsb_at_energy(M,e_gs,k,x_unit,guess)
                if ok and err<curve.get(0,[float('inf')])[-1]:
                    curve[0]=(o["S"],float(v[0]),float(v[3]),float(v[3+k]),o["max_Mpsi_offdiag"],err)
        v_mid_prev = v_mid.copy()
        k_prev = k
        results[k] = curve
        print('level',k,'mid',curve[im], 'endpoint',curve.get(0),'worst residual',max(u[-1] for u in curve.values()),flush=True)
    return {"taus": taus, "im": im, "e_mid": e_mid, "rs_mid": rs_mid, "curves": results}


# =============================================================================
# Suite 1: Free-Probability Marginality, Closed-Form Phi_det, & RMT Ensemble
# =============================================================================



if __name__=='__main__':
    import scipy
    print("numpy",np.__version__,"scipy",scipy.__version__)
    for model in (CovModel(.80,[1.44,0.,.5],'A'),CovModel(.80,[1.44,0.,.5,0.,.03],'B')):
        _,gs=montanari_subag_e_alg(model,steps=2000)
        edge=brentq(lambda e:eval_quenched_rs(e,model)["det_rep"],gs,gs*1.25,xtol=1e-13)
        print(model.name,gs,edge,flush=True)
        res=run_krsb_hierarchy_suite(model,gs,edge,[1,2,4,8,16,32])
        print("endpoints available", [k for k,cv in res["curves"].items() if 0 in cv])
        assert all(all(np.isfinite(v)) and v[-1]<5e-6 for c in res["curves"].values() for v in c.values())
