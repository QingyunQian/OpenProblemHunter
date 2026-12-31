"""Sensitivity of the old benchmark to assumed inputs, not a QCD prediction."""
from __future__ import annotations

import functools
import math
import sys
import time
import mpmath as mp
import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import gamma as gamma_fn, spence

mp.mp.dps = 30
T0 = time.time()

# Physical & QCD constants (Cui, Shen, Wang, Wei, arXiv:2308.16436 Table 1 & PDG)
mB = 5.27934
fB = 0.190
mb_MS = 4.198
mb_pole = 4.800
mu_u = 0.00232
Qu, Qb, Ql = 2.0 / 3.0, -1.0 / 3.0, -1.0
CF, CA, TF = 4.0 / 3.0, 3.0, 0.5
GF = 1.1663788e-5
alpha_em = 1.0 / 137.035999
Vub = 3.82e-3
tau_B = 1.638e-12 / 6.582119569e-25
s0_def, M2_def = 37.5, 18.0
mu_s = 1.0
lamB_0 = 0.350
lamE2_0 = 0.0625
lamH2_0 = 0.1250
barLam = mB - mb_pole
gE = 0.5772156649015329


def li2_r(x: float) -> float:
    return float(np.real(spence(1.0 - x)))


@functools.lru_cache(maxsize=8192)
def _alpha_s_cached(mu_key: float) -> float:
    def run3(mu_v, mu_ref, as_ref, nf):
        b0 = 11.0 - 2.0 * nf / 3.0; b1 = 102.0 - 38.0 * nf / 3.0
        b2 = 2857.0 / 2.0 - 5033.0 * nf / 18.0 + 325.0 * nf**2 / 54.0
        L = math.log(mu_v**2 / mu_ref**2); a = as_ref; N = 40; h = L / N
        for _ in range(N):
            def f(x): ap = x / (4 * math.pi); return -4 * math.pi * (b0 * ap**2 + b1 * ap**3 + b2 * ap**4)
            k1 = f(a); k2 = f(a + 0.5 * h * k1); k3 = f(a + 0.5 * h * k2); k4 = f(a + h * k3)
            a += (h / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)
        return a
    a5_5 = run3(5.0, 91.1876, 0.1181, 5)
    if mu_key >= 5.0: return run3(mu_key, 91.1876, 0.1181, 5)
    a4_12 = run3(1.2, 5.0, a5_5, 4)
    if mu_key >= 1.2: return run3(mu_key, 5.0, a5_5, 4)
    return run3(mu_key, 1.2, a4_12, 3)


def alpha_s(mu: float) -> float:
    return _alpha_s_cached(round(mu, 7))


def mb_run(nu: float) -> float:
    nf = 4 if nu < 5.0 else 5
    b0 = 11.0 - 2.0 * nf / 3.0; b1 = 102.0 - 38.0 * nf / 3.0
    a_ref = alpha_s(mb_MS); a_nu = alpha_s(nu)
    c1 = (202.0 / 3.0 - 20.0 * nf / 9.0) / b0 - 4.0 * b1 / b0**2
    return mb_MS * (a_nu / a_ref)**(4.0 / b0) * (1.0 + c1 * (a_nu - a_ref) / (4 * math.pi))


def C_perp_1loop(x: float, mu_h: float, mbv: float = mb_pole) -> float:
    L = math.log(mu_h**2 / mbv**2)
    return (-0.5 * L**2 - (2.5 - 2.0 * math.log(x)) * L - 2.0 * math.log(x)**2
            - 2.0 * li2_r(1.0 - x) + ((3.0 * x - 2.0) / (1.0 - x) * math.log(x) if abs(x - 1) > 1e-6 else -1.0) - 6.0 - math.pi**2 / 12.0)


def K_fB_inv(mu_h: float, mbv: float = mb_pole, order: int = 1) -> float:
    a = alpha_s(mu_h) / (4.0 * math.pi); L = math.log(mu_h**2 / mbv**2)
    if order == 0: return 1.0
    c1 = CF * (1.5 * L + 2.0)
    if order == 1: return 1.0 + a * c1
    c2 = 58.14 + CF * 1.5 * (3.0 * CF / 2.0 + 25.0 / 3.0) * L**2 / 2.0 + (CF * 3.0 * CF + 18.0) * L
    return 1.0 + a * c1 + a**2 * c2


@functools.lru_cache(maxsize=4096)
def rg_U(Eh: float, mu_i: float, mu_f: float, gam0: float, gam1: float, use_cusp: bool = True, order: int = 2) -> float:
    nf = 4
    G0 = 4.0 * CF if use_cusp else 0.0
    G1 = 4.0 * CF * ((67.0 / 9.0 - math.pi**2 / 3.0) * CA - 20.0 / 9.0 * TF * nf) if use_cusp else 0.0
    N = 32; ti = math.log(mu_i); tf = math.log(mu_f); h = (tf - ti) / N; tot = 0.0
    for k in range(N):
        mv = math.exp(ti + (k + 0.5) * h); ap = alpha_s(mv) / (4.0 * math.pi)
        G = (G0 * ap + (G1 * ap**2 if order >= 2 else 0.0)) if use_cusp else 0.0
        g = gam0 * ap + (gam1 * ap**2 if order >= 2 else 0.0)
        tot += (G * math.log(Eh / mv) + g) * h
    return math.exp(tot)


def lamB_evolved(mu_hc: float, lamB_s: float = lamB_0) -> float:
    N = 24; ts = math.log(mu_s); tf = math.log(mu_hc); h = (tf - ts) / N
    aG_p = S_phi = ag_phi = 0.0
    for k in range(N):
        mv = math.exp(ts + (k + 0.5) * h); ap = alpha_s(mv) / (4.0 * math.pi)
        G = 4.0 * CF * ap; aG_p += G * h; S_phi += G * math.log(mu_s / mv) * h; ag_phi += 2.0 * CF * ap * h
    return 1.0 / ((mu_s**(-aG_p)) * math.exp(S_phi + ag_phi - 2.0 * gE * aG_p) * gamma_fn(1.0 - aG_p) * (lamB_s**(-1.0 + aG_p)))


def tilde_fB_at(mu_h: float, mu_hc: float, order: int = 1) -> float:
    return fB * K_fB_inv(mu_h, mb_pole, order=order) * rg_U(mu_h, mu_h, mu_hc, +3.0 * CF, 0.0, use_cusp=False, order=max(order, 1))


def lamEH2_run(mu: float) -> tuple[float, float]:
    a0 = alpha_s(mu_s); am = alpha_s(mu); b0 = 11.0 - 8.0 / 3.0; r = am / a0
    return lamE2_0 * (r**(8.5 / (2.0 * b0))), lamH2_0 * (r**(5.5 / (2.0 * b0)))


def LP_R_NLL(Eg: float, mu_h: float = mb_MS, mu_hc: float = 1.5, lamB: float = lamB_0, sig2: float = 1.5, model: str = "exp", order: int = 3) -> float:
    nf = 4; mbv = mb_pole; x = 2.0 * Eg / mbv
    gamH0 = -5.0 * CF
    gamH1 = CF * (CF * (-1.5 + 2 * math.pi**2 - 24 * 1.2020569) + CA * (-1549.0 / 27.0 + 7 * math.pi**2 / 3.0 + 22 * 1.2020569) + TF * nf * (250.0 / 27.0 - 4 * math.pi**2 / 3.0))
    gamhl0 = +3.0 * CF
    gamhl1 = CF * (CF * (5.0 / 2.0 - 8 * math.pi**2 / 3.0) + CA * (49.0 / 6.0 + 2 * math.pi**2 / 3.0) - 10.0 / 3.0 * TF * nf)
    U1 = rg_U(2.0 * Eg, mu_h, mu_hc, gamH0, gamH1, use_cusp=True, order=order)
    U2 = rg_U(mu_h, mu_h, mu_hc, gamhl0, gamhl1, use_cusp=False, order=order)
    a_h = alpha_s(mu_h) / (4.0 * math.pi)
    C_h = 1.0 + (a_h * CF * C_perp_1loop(x, mu_h, mbv) if order >= 2 else 0.0)
    if order >= 3:
        C_h += a_h**2 * (-135.0 + 35.0 * math.log(x) - 18.0 * math.log(x)**2)
    tfB_h = fB * K_fB_inv(mu_h, mbv, order=min(order - 1, 2))
    N = 32; ts = math.log(mu_s); tf = math.log(mu_hc); h = (tf - ts) / N
    aG_p = S_phi = ag_phi = 0.0
    G0 = 4.0 * CF; G1 = 4.0 * CF * ((67.0 / 9.0 - math.pi**2 / 3.0) * CA - 20.0 / 9.0 * TF * nf)
    for k in range(N):
        mv = math.exp(ts + (k + 0.5) * h); ap = alpha_s(mv) / (4.0 * math.pi)
        G = G0 * ap + (G1 * ap**2 if order >= 2 else 0.0)
        aG_p += G * h; S_phi += G * math.log(mu_s / mv) * h; ag_phi += 2.0 * CF * ap * h

    def tphi(z):
        if model == "exp":
            return (lamB**(-1.0 - z)) * gamma_fn(1.0 - z)
        if model == "ld":
            # Exact normalized Local-Duality model (Beneke-Braun-Ji-Wei Model IIA):
            #   phi_+(w) = (5*w / w0^2)*(1 - w/(2*w0))^3 * theta(2*w0 - w), norm = 1, w0 = 2.5*lamB!
            w0 = 2.5 * lamB
            return (5.0 / w0**2) * ((2.0 * w0)**(1.0 - z)) * (gamma_fn(1.0 - z) * 6.0 / gamma_fn(5.0 - z))
        if model == "bjm2p":
            c = 0.5; w0 = lamB * (1.0 - 0.5 * c)
            return (w0**(-1.0 - z)) * ((1.0 - c) * gamma_fn(1.0 - z) + 0.5 * c * gamma_fn(2.0 - z))
        if model == "2308":
            w_hat = lamB * math.exp(-gE)
            return (w_hat**(-z)) / lamB * (1.0 + 0.5 * z**2 * sig2)
        raise ValueError(model)

    def F_lap(eta):
        z = -eta
        R_G = (gamma_fn(1.0 - z) * gamma_fn(1.0 + z - aG_p)) / (gamma_fn(1.0 + z) * gamma_fn(1.0 - z + aG_p))
        return ((2.0 * Eg / mu_hc**2)**eta) * (mu_s**(-aG_p)) * math.exp(S_phi + ag_phi - 2.0 * gE * aG_p) * R_G * tphi(z - aG_p)

    he = 5e-3; F0 = F_lap(0.0); Fp = (F_lap(he) - F_lap(-he)) / (2 * he); Fpp = (F_lap(he) - 2 * F0 + F_lap(-he)) / he**2
    a_hc = alpha_s(mu_hc) / (4.0 * math.pi)
    if order == 1: Jc = F0
    elif order == 2: Jc = F0 + a_hc * CF * (Fpp - (math.pi**2 / 6.0 + 1.0) * F0)
    else:
        F3 = (F_lap(2 * he) - 2 * F_lap(he) + 2 * F_lap(-he) - F_lap(-2 * he)) / (2 * he**3)
        F4 = (F_lap(2 * he) - 4 * F_lap(he) + 6 * F0 - 4 * F_lap(-he) + F_lap(-2 * he)) / he**4
        b0 = 11.0 - 8.0 / 3.0
        c4 = 0.5 * CF**2; c3 = -CF * b0 / 3.0
        c2 = CF**2 * (-1.0 - math.pi**2 / 6.0) + CF * CA * (67.0 / 9.0 - math.pi**2 / 3.0) - CF * TF * 4 * (20.0 / 9.0)
        c1 = CF**2 * (4 * 1.2020569) + CF * CA * (-242.0 / 27.0 + 11 * math.pi**2 / 18.0 + 14 * 1.2020569) + CF * TF * 4 * (88.0 / 27.0 - 2 * math.pi**2 / 9.0)
        c0 = CF**2 * (7.0 / 4.0 - math.pi**2 / 6.0 + 37 * math.pi**4 / 360.0 - 6 * 1.2020569) + CF * CA * (-23.0 / 2.0 - 11 * math.pi**2 / 18.0 + 11 * math.pi**4 / 180.0 - 2 * 1.2020569) + CF * TF * 4 * (11.0 / 3.0 + 2 * math.pi**2 / 9.0)
        Jc = F0 + a_hc * CF * (Fpp - (math.pi**2 / 6.0 + 1.0) * F0) + a_hc**2 * (c4 * F4 + c3 * F3 + c2 * Fpp + c1 * Fp + c0 * F0)
    return U1 * C_h * U2 * tfB_h * Jc


def model(ca,mag):
    def _je_cf(Lp):
        return quad(lambda t: 3 * t**2 * (-2 * (Lp + math.log(1 - t)) * (math.log(t / (1 - t)) - math.log(1 / (1 - t)) + (1 - t) / t * math.log(1 / (1 - t)))
                    + math.log(1 / (1 - t))**2 - math.log(t / (1 - t))**2 - math.log(1 / (1 - t)) + math.log(t / (1 - t))
                    - (1 - t) / t * math.log(1 / (1 - t))**2 + 2 * (1 - t) / t * math.log(1 / (1 - t)) - 1.0), 1e-6, 1 - 1e-6, epsrel=1e-7)[0]
    B_JE_CF = _je_cf(0.0); A_JE_CF = _je_cf(1.0) - B_JE_CF
    B_JE_CA = quad(lambda t: 3 * t**2 * (-0.5 * (math.log(t / (1 - t))**2 - math.log(1 / (1 - t))**2)
                   - (1 - t) / t * math.log(1 / (1 - t)) * (1 - math.log(1 / (1 - t))) - 0.5 * math.log(t / (1 - t))), 1e-6, 1 - 1e-6, epsrel=1e-7)[0]

    def mech_A(Eg, mu_h=mb_MS, mu_hc=1.5, nlo=True):
        mbv = mb_pole; x = 2 * Eg / mbv
        tfB_lo = fB * rg_U(mb_MS, mb_MS, mu_hc, +3 * CF, 0, use_cusp=False, order=1)
        Dxi_0 = Qu * tfB_lo * mB / (2 * Eg)**2
        if not nlo: return 0.0, Dxi_0
        tfB_hc = tilde_fB_at(mu_h, mu_hc, order=1)
        a_h = alpha_s(mu_h) / (4 * math.pi); a_hc = alpha_s(mu_hc) / (4 * math.pi)
        Lh = math.log(mu_h**2 / mbv**2); b0 = 11.0 - 8.0 / 3.0
        U_Dxi = (alpha_s(mu_hc) / alpha_s(mu_h))**(-CF / (2 * b0))
        term_x = -2 * (x - 2) / (x - 1) * math.log(x) if abs(x - 1) > 1e-6 else 2.0
        C1 = 0.5 * Lh + term_x - (x + 2)
        Lp = math.log(2 * Eg * (lamB_0 * math.exp(-gE)) / mu_hc**2)
        J1 = 2 * Lp - 2
        Dxi_nlo = (Qu * tfB_hc * mB / (2 * Eg)**2) * U_Dxi * (1 + a_h * CF * C1) * (1 + a_hc * CF * J1)
        f_ind = (Lh + x / (x - 1) - x * math.log(x) / (x - 1)**2) if abs(x - 1) > 1e-5 else (Lh + 0.5)
        xi_ind = -a_h * CF * x * f_ind * (Qu * fB * mB / (2 * Eg)**2)
        return xi_ind, Dxi_nlo

    def mech_B(Eg, mu_h=mb_MS, nlo=True):
        mbv = mb_pole; x = 2 * Eg / mbv
        Dxi_b0 = Qb * fB * mB / (2 * mbv * Eg)
        if not nlo: return 0.0, Dxi_b0
        a_h = alpha_s(mu_h) / (4 * math.pi)
        t_V = (-2 * li2_r(1 - x) + math.pi**2 / 3) / x + ((3 * x - 2) / (x - 1) * math.log(x) if abs(x - 1) > 1e-6 else 1.0) - 2
        t_A = (-6 * li2_r(1 - x) + math.pi**2) / x + (3 * (x - 2) / (x - 1) * math.log(x) if abs(x - 1) > 1e-6 else -3.0)
        CV1 = a_h * CF * t_V; CA1 = a_h * CF * t_A
        return 0.5 * (CV1 - CA1) * Dxi_b0, (1 + 0.5 * (CV1 + CA1)) * Dxi_b0

    def mech_C(Eg, mu_h=mb_MS, mu_hc=1.5, lamB=lamB_0, nlo=True):
        mbv = mb_pole; x = 2 * Eg / mbv
        lamE2, lamH2 = lamEH2_run(mu_hc); lamB_hc = lamB_evolved(mu_hc, lamB)
        tfB_lo = fB * rg_U(mb_MS, mb_MS, mu_hc, +3 * CF, 0, use_cusp=False, order=1)
        denom = 6 * barLam**2 + 2 * lamE2 + lamH2
        c_lam = barLam / lamB_hc - 1; c_loc = -1.0; c_3p = 4 * (lamE2 - lamH2) / denom
        if not nlo: return (Qu * tfB_lo * mB / (4 * mbv * Eg)) * (c_lam + c_loc + c_3p), 0.0
        r_LP = LP_R_NLL(Eg, mu_h=mu_h, mu_hc=mu_hc, lamB=lamB, model="exp", order=2) / (fB / lamB)
        a_h = alpha_s(mu_h) / (4 * math.pi); a_hc = alpha_s(mu_hc) / (4 * math.pi); Lh = math.log(mu_h**2 / mbv**2)
        xdC = (2 * Lh + (-2 * x**2 + 7 * x - 4) / (1 - x)**2 * math.log(x) + (3 * x - 2) / (1 - x)) if abs(x - 1) > 1e-5 else (2 * Lh - 0.5)
        F2_1 = (2 / (1 - x) * (1 + x * math.log(x) / (1 - x))) if abs(x - 1) > 1e-5 else 1.0
        c_mag = 1 + mag * a_h * (2 * CF + CA * (2 - Lh))
        c_lam0 = barLam / lamB - 1
        xi_nlo = (Qu * fB * mB / (4 * mbv * Eg)) * ((c_lam0 + c_loc) * r_LP + a_h * CF * (xdC * c_lam0 + 0.5 * F2_1 * c_loc) + c_3p * r_LP * c_mag)
        w_hat = lamB * math.exp(-gE); Lp = math.log(2 * Eg * w_hat / mu_hc**2); Ls = math.log(mu_hc**2 / w_hat**2)
        Dxi_ind = (Qu * fB * mB / (4 * mbv * Eg)) * CF * (a_h * (3 * Lh - 5 * math.log(x) + 6) + a_hc * (5 * Lp - 10 + 2 * Ls + 4))
        return xi_nlo, Dxi_ind

    def mech_D_E(Eg, mu_h=mb_MS, mu_hc=1.5, lamB=lamB_0, nlo=True):
        lamE2, lamH2 = lamEH2_run(mu_hc); denom = 6 * barLam**2 + 2 * lamE2 + lamH2
        tfB_lo = fB * rg_U(mb_MS, mb_MS, mu_hc, +3 * CF, 0, use_cusp=False, order=1)
        pref_lo = Qu * tfB_lo * mB / (2 * Eg)**2; pref_0 = Qu * fB * mB / (2 * Eg)**2
        if not nlo:
            return -2 * pref_lo * (0.5 + 2 * lamE2 / denom), -2 * pref_lo * (4 * lamH2 / denom)
        a_hc = alpha_s(mu_hc) / (4 * math.pi); w_hat = lamB * math.exp(-gE); Lp = math.log(2 * Eg * w_hat / mu_hc**2)
        r_LP = LP_R_NLL(Eg, mu_h=mu_h, mu_hc=mu_hc, lamB=lamB, model="exp", order=2) / (fB / lamB)
        fac_D = r_LP + a_hc * CF * (3.0 - Lp)
        fac_E = r_LP + a_hc * (CF * (A_JE_CF * Lp + B_JE_CF) + ca * CA * B_JE_CA)
        return -2 * pref_0 * (0.5 + 2 * lamE2 / denom) * fac_D, -2 * pref_0 * (4 * lamH2 / denom) * fac_E

    # Mechanism (F) cached evaluator:
    def photon_params(nu):
        def ev(gam):
            a0, a12, anu = alpha_s(1.0), alpha_s(1.2), alpha_s(nu)
            return (anu / a0)**(gam / 9.0) if nu <= 1.2 else (a12 / a0)**(gam / 9.0) * (anu / a12)**(gam / (25.0 / 3.0))
        qq = (-0.266)**3 * ev(-3 * CF); chi = 3.15 * ev(4 * CF); a2 = 0.07 * ev(10 / 3 * CF)
        f3g = -0.004 * ev(-CF / 3 + 3 * CA)
        Gw = np.array([[3 * CF - 2 * CA / 3, 2 * CF / 3 - 2 * CA / 3], [5 * CF / 3 - 4 * CA / 3, CF / 2 + CA]])
        vals, vecs = np.linalg.eig(Gw); inv_v = np.linalg.inv(vecs)
        vn = np.real(vecs @ np.diag([ev(float(np.real(l))) for l in vals]) @ inv_v @ np.array([5.9, 1.7]))
        wV, wA = 0.5 * (vn[0] + vn[1]), 0.5 * (vn[1] - vn[0])
        kap = 0.2 * ev(4 * CA); z1 = 0.4 * ev(5.5 * CA); z2 = (3.5 - z1) / 11.0
        return dict(qq=qq, chi=chi, a2=a2, f3g=f3g, wV=wV, wA=wA, kap=kap, z1=z1, z2=z2)

    def phi_gam(u, p): xi = 2 * u - 1; return 6 * u * (1 - u) * (1 + p["a2"] * 1.5 * (5 * xi**2 - 1))
    def phi_gam_p(u, p): xi = 2 * u - 1; return 6 * (1 - 2 * u) * (1 + p["a2"] * 1.5 * (5 * xi**2 - 1)) + 6 * u * (1 - u) * p["a2"] * 30 * xi
    def psi_v(u, p): xi = 2 * u - 1; return 5 * (3 * xi**2 - 1) + (3 / 64) * (15 * p["wV"] - 5 * p["wA"]) * (3 - 30 * xi**2 + 35 * xi**4)
    def bar_psi_v(u, p): xi = 2 * u - 1; return 5 * (xi**3 - xi) + (3 / 64) * (15 * p["wV"] - 5 * p["wA"]) * (3 * xi - 10 * xi**3 + 7 * xi**5)
    def psi_a(u, p): xi = 2 * u - 1; return 2.5 * (1 - xi**2) * (5 * xi**2 - 1) * (1 + (9 / 16) * p["wV"] - (3 / 16) * p["wA"])
    def A_tw4(u, p):
        u = np.clip(u, 1e-13, 1 - 1e-13); ub = 1 - u
        return 40 * u**2 * ub**2 * (3 * p["kap"] + 1) - 24 * p["z2"] * (u * ub * (2 + 13 * u * ub) + 2 * u**3 * (10 - 15 * u + 6 * u**2) * np.log(u) + 2 * ub**3 * (10 - 15 * ub + 6 * ub**2) * np.log(ub))
    def A_tw4_p(u, p): h = 1e-6; return (A_tw4(u + h, p) - A_tw4(u - h, p)) / (2 * h)
    def bar_h_gam(u, p): return 20 * u**2 * (1 - u)**2
    def bar_h_gam_p(u, p): return 40 * u * (1 - u) * (1 - 2 * u)

    xg40, wg40 = np.polynomial.legendre.leggauss(40); t40 = 0.5 * (xg40 + 1); wt40 = 0.5 * wg40

    def g_tw2_vec(s, q2v, mbv, Lnu_v, phi_fn, phip_fn):
        r2v = q2v / mbv**2; sh = s / mbv**2 - 1.0
        if sh <= 1e-10: return 0.0
        rb2 = 1 - r2v; wsr = sh + rb2; u0 = rb2 / wsr
        uR = u0 + (1 - u0) * t40**2; wR = (1 - u0) * 2 * t40 * wt40
        uL = u0 * (1 - (1 - t40)**2); wL = u0 * 2 * (1 - t40) * wt40
        phR, phpR = phi_fn(uR), phip_fn(uR); phL, phpL = phi_fn(uL), phip_fn(uL)
        ph0, php0 = float(phi_fn(u0)), float(phip_fn(u0))
        usrR, usrL = wsr * (uR - u0), wsr * (uL - u0)
        iL1 = np.sum(wR * ((1 - 2 * uR) / (uR * (1 - uR)) * phR + np.log(usrR**2 / (sh * rb2)) * phpR))
        iL2 = np.sum(wL * (phL / (1 - uL) - np.log(np.abs(usrL) / sh) * phpL)) + np.sum(wR * (phR / (1 - uR) - np.log(usrR / sh) * phpR))
        part_Lnu = (-2 / wsr) * Lnu_v * (iL1 + iL2 + 3 / wsr * php0)
        t_ph = (2 * (1 - 2 * uR) / (uR * (1 - uR) * wsr) * np.log(usrR**2 / (usrR + 1)) + 6 * np.log(usrR) / (usrR + 1)**2
                + 4 / usrR * np.log(usrR + 1) + (2 * (2 * uR - 1) / (uR * (1 - uR) * wsr) + 3 * rb2 / (uR * wsr) + 1) / (usrR + 1)) * phR
        t_php = (1 / wsr) * (4 * np.log(usrR)**2 + np.log(usrR**2 / (usrR + 1)) + (1 - 6 * np.log(usrR)) / (usrR + 1) - 4 * math.pi**2 / 3) * phpR
        i1 = np.sum(wR * (t_ph + t_php))
        c_pv = -2 * (1 / (sh + 1) + math.log((sh + 1) / sh**2)) / wsr
        i_pv = np.sum(wL * ((phL - ph0) / (uL - u0) + phL / (1 - uL))) + np.sum(wR * ((phR - ph0) / (uR - u0) + phR / (1 - uR))) + ph0 * math.log((1 - u0) / u0)
        loc = (2 / wsr * (li2_r(1 - rb2) - li2_r(-sh) - math.log(sh + 1) * math.log(sh) + math.log(rb2)**2 + math.log(sh)**2
                          + (3 * rb2 - 2) / (2 * (1 - rb2)) * math.log(rb2) - math.log(sh) / (sh + 1) + 1.5 - 7 * math.pi**2 / 6) * ph0 - 8 / wsr**2 * php0)
        return (s - q2v) * (part_Lnu + i1 + c_pv * i_pv + loc) / mbv**2

    def g_tw2_Lnu_vec(s, q2v, mbv, phi_fn, phip_fn):
        r2v = q2v / mbv**2; sh = s / mbv**2 - 1.0
        if sh <= 1e-10: return 0.0
        rb2 = 1 - r2v; wsr = sh + rb2; u0 = rb2 / wsr
        uR = u0 + (1 - u0) * t40**2; wR = (1 - u0) * 2 * t40 * wt40
        uL = u0 * (1 - (1 - t40)**2); wL = u0 * 2 * (1 - t40) * wt40
        phR, phpR = phi_fn(uR), phip_fn(uR); phL, phpL = phi_fn(uL), phip_fn(uL)
        php0 = float(phip_fn(u0)); usrR, usrL = wsr * (uR - u0), wsr * (uL - u0)
        iL1 = np.sum(wR * ((1 - 2 * uR) / (uR * (1 - uR)) * phR + np.log(usrR**2 / (sh * rb2)) * phpR))
        iL2 = np.sum(wL * (phL / (1 - uL) - np.log(np.abs(usrL) / sh) * phpL)) + np.sum(wR * (phR / (1 - uR) - np.log(usrR / sh) * phpR))
        return (s - q2v) * ((-2 / wsr) * (iL1 + iL2 + 3 / wsr * php0)) / mbv**2

    def B_box4_ibp(g_fn, mbv, q2v, s0_v=s0_def, M2_v=M2_def, n=14):
        xg, wg = np.polynomial.legendre.leggauss(n); t = 0.5 * (xg + 1); wt = 0.5 * wg
        s_g = mbv**2 + (s0_v - mbv**2) * t**2; ds_g = (s0_v - mbv**2) * 2 * t * wt
        hq = 1e-3; tot = 0.0
        def wd(s): u = s - q2v; E = math.exp(-s / M2_v); return E / u, E * (-1 / (M2_v * u) - 1 / u**2), E * (1 / (M2_v**2 * u) + 2 / (M2_v * u**2) + 2 / u**3)
        for s, ds in zip(s_g, ds_g):
            w, wp, wpp = wd(s); g0 = g_fn(s, q2v); gp = g_fn(s, q2v + hq); gm = g_fn(s, q2v - hq)
            tot += ((4 * (2 * wp + s * wpp) - 8 * wp) * g0 + (8 * w - 4 * (w + (s + q2v) * wp)) * (gp - gm) / (2 * hq) + 4 * q2v * w * (gp - 2 * g0 + gm) / hq**2) * ds
        w0, wp0, _ = wd(s0_v); hs0 = 1e-4
        g_s0 = g_fn(s0_v, q2v); gs_s0 = (g_fn(s0_v + hs0, q2v) - g_fn(s0_v - hs0, q2v)) / (2 * hs0); gq_s0 = (g_fn(s0_v, q2v + hq) - g_fn(s0_v, q2v - hq)) / (2 * hq)
        return -0.25 * (tot + 4 * s0_v * w0 * gs_s0 - 4 * (w0 + s0_v * wp0) * g_s0 + 4 * (s0_v + q2v) * w0 * gq_s0 + 8 * w0 * g_s0)

    def B_deps_ibp(gp_fn, mbv, q2v, s0_v=s0_def, M2_v=M2_def, n=22):
        xg, wg = np.polynomial.legendre.leggauss(n); t = 0.5 * (xg + 1); wt = 0.5 * wg
        s_g = mbv**2 + (s0_v - mbv**2) * t**2; ds_g = (s0_v - mbv**2) * 2 * t * wt
        hq = 1e-3; tot = 0.0
        for s, ds in zip(s_g, ds_g):
            u = s - q2v; E = math.exp(-s / M2_v); w = E / u; wp = E * (-1 / (M2_v * u) - 1 / u**2)
            tot += (-wp * gp_fn(s, q2v) + w * (gp_fn(s, q2v + hq) - gp_fn(s, q2v - hq)) / (2 * hq)) * ds
        return tot + math.exp(-s0_v / M2_v) / (s0_v - q2v) * gp_fn(s0_v, q2v)

    def T_tw3_reg(r1, r2, r3, Lnu):
        rb1, rb2, rb3 = 1 - r1, 1 - r2, 1 - r3; L1, L2, L3 = np.log(rb1), np.log(rb2), np.log(rb3)
        return ((-(rb2 / (r1 - r2) * (L1 - L2) + rb3 / (r1 - r3) * (L1 - L3)) + 5) * Lnu
                + ((rb2 / (r1 - r2) + rb3 / (r1 - r3)) * (spence(1 - r1) + L1**2) - rb2 / (r1 - r2) * (spence(1 - r2) + L2**2) - rb3 / (r1 - r3) * (spence(1 - r3) + L3**2))
                - (4 * r1**2 - 5 * r1 * r2 + r1 + r2 - 1) / (r1 * (r1 - r2)) * L1 - rb2**2 / (r2 * (r1 - r2)) * L2 + rb3 / r3 * L3 + 6)

    def rho_im_tw3(s, q2v, mbv, Lnu_v, phi_fn):
        r2v = q2v / mbv**2; r3_re = s / mbv**2
        if r3_re <= 1.0 + 1e-10: return 0.0
        u0 = (1 - r2v) / (r3_re - r2v)
        u1 = u0 * (1 - (1 - t40)**2); w1 = u0 * 2 * (1 - t40) * wt40; u2 = u0 + (1 - u0) * t40**2; w2 = (1 - u0) * 2 * t40 * wt40
        ug = np.concatenate([u1, u2]); wg = np.concatenate([w1, w2]); ph = phi_fn(ug); vals = []
        for delta in [3e-4, 1.5e-4]:
            r3c = r3_re + 1j * delta; r1c = r2v + ug * (r3c - r2v)
            vals.append(float(np.imag(np.sum(wg * ph * T_tw3_reg(r1c, r2v, r3c, Lnu_v) / (r1c - 1))) / math.pi) / mbv**2)
        return 2 * vals[1] - vals[0]

    cache_F = {}
    def mech_F(Eg, nu=mb_MS, nlo_ht=True):
        key = (round(Eg, 7), round(nu, 5), bool(nlo_ht))
        if key in cache_F: return cache_F[key]
        q2v = mB**2 - 2 * mB * Eg; mbv = mb_run(nu); asv = alpha_s(nu); fac = asv * CF / (4 * math.pi)
        Lnu = math.log(nu**2 / mbv**2); p = photon_params(nu)
        pref = Qu * (mbv + mu_u) / (fB * mB) * math.exp(mB**2 / M2_def)
        xg16, wg16 = np.polynomial.legendre.leggauss(16); t16 = 0.5 * (xg16 + 1); wt16 = 0.5 * wg16
        s_g = mbv**2 + (s0_def - mbv**2) * t16**2; ds_g = (s0_def - mbv**2) * 2 * t16 * wt16
        b2_0 = sum(math.exp(-s / M2_def) * (-phi_gam((mbv**2 - q2v) / (s - q2v), p) / (s - q2v)) * ds for s, ds in zip(s_g, ds_g))
        b2_1 = sum(math.exp(-s / M2_def) * (g_tw2_vec(s, q2v, mbv, Lnu, lambda u: phi_gam(u, p), lambda u: phi_gam_p(u, p)) / (s - q2v)) * ds for s, ds in zip(s_g, ds_g))
        xi_LT = pref * p["chi"] * p["qq"] * (b2_0 + fac * b2_1)
        bA_0 = B_box4_ibp(lambda s, qv: -float(A_tw4((mbv**2 - qv) / (s - qv), p)), mbv, q2v, n=14)
        bh_0 = B_box4_ibp(lambda s, qv: -float(bar_h_gam((mbv**2 - qv) / (s - qv), p)), mbv, q2v, n=14)
        if nlo_ht:
            bA_1 = (B_box4_ibp(lambda s, qv: g_tw2_vec(s, qv, mbv, Lnu, lambda u: A_tw4(u, p), lambda u: A_tw4_p(u, p)), mbv, q2v, n=12)
                    + B_deps_ibp(lambda s, qv: g_tw2_Lnu_vec(s, qv, mbv, lambda u: A_tw4(u, p), lambda u: A_tw4_p(u, p)), mbv, q2v, n=12))
            bh_1 = (B_box4_ibp(lambda s, qv: g_tw2_vec(s, qv, mbv, Lnu, lambda u: bar_h_gam(u, p), lambda u: bar_h_gam_p(u, p)), mbv, q2v, n=12)
                    + B_deps_ibp(lambda s, qv: g_tw2_Lnu_vec(s, qv, mbv, lambda u: bar_h_gam(u, p), lambda u: bar_h_gam_p(u, p)), mbv, q2v, n=12))
        else:
            bA_1 = bh_1 = 0.0
        xi_A = 0.25 * pref * p["qq"] * (bA_0 + fac * bA_1)
        FA_h = 0.50 * pref * p["qq"] * (bh_0 + fac * bh_1)
        hm = 1e-4
        def B_pv_LO(mbx):
            sg_x = mbx**2 + (s0_def - mbx**2) * t16**2; dsg_x = (s0_def - mbx**2) * 2 * t16 * wt16
            ko = lambda s: (mbx**2 - q2v) / (s - q2v)
            return (math.exp(-s0_def / M2_def) * bar_psi_v(ko(s0_def), p) + sum(math.exp(-s / M2_def) * bar_psi_v(ko(s), p) * ds for s, ds in zip(sg_x, dsg_x)) / M2_def) / (mbx**2 - q2v)
        def B_pa_LO(mbx):
            sg_x = mbx**2 + (s0_def - mbx**2) * t16**2; dsg_x = (s0_def - mbx**2) * 2 * t16 * wt16
            ko = lambda s: (mbx**2 - q2v) / (s - q2v)
            return (math.exp(-s0_def / M2_def) * psi_a(ko(s0_def), p) + sum(math.exp(-s / M2_def) * psi_a(ko(s), p) * ds for s, ds in zip(sg_x, dsg_x)) / M2_def) / (mbx**2 - q2v)
        bpv_0 = B_pv_LO(mbv); bpa_0 = B_pa_LO(mbv)
        if nlo_ht:
            dbpv = (B_pv_LO(math.sqrt(mbv**2 + hm)) - B_pv_LO(math.sqrt(mbv**2 - hm))) / (2 * hm)
            dbpa = (B_pa_LO(math.sqrt(mbv**2 + hm)) - B_pa_LO(math.sqrt(mbv**2 - hm))) / (2 * hm)
            bpv_1 = sum(math.exp(-s / M2_def) * (2 / (s - q2v) * rho_im_tw3(s, q2v, mbv, Lnu, lambda u: psi_v(u, p))) * ds for s, ds in zip(s_g, ds_g)) + (8 + 6 * Lnu) * mbv**2 * dbpv
            hq = 5e-3; r_s0 = rho_im_tw3(s0_def, q2v, mbv, Lnu, lambda u: psi_a(u, p))
            bpa_1 = (sum(math.exp(-s / M2_def) * (-(rho_im_tw3(s, q2v + hq, mbv, Lnu, lambda u: psi_a(u, p)) - rho_im_tw3(s, q2v - hq, mbv, Lnu, lambda u: psi_a(u, p))) / (2 * hq) - rho_im_tw3(s, q2v, mbv, Lnu, lambda u: psi_a(u, p)) / M2_def) * ds for s, ds in zip(s_g, ds_g))
                     - math.exp(-s0_def / M2_def) * r_s0 + (8 + 6 * Lnu) * mbv**2 * dbpa)
        else:
            bpv_1 = bpa_1 = 0.0
        FA_pv = pref * mbv * p["f3g"] * (bpv_0 + fac * bpv_1)
        FV_pa = -0.5 * pref * mbv * p["f3g"] * (bpa_0 + fac * bpa_1)
        # 3PHT (NNLP O((Lambda/mb)^(5/2))):
        def eval_3pht(is_Dxi):
            def rho_G(aq, ag, z):
                ab = 1 - aq - ag; zb = 1 - z
                S = 30 * ag**2 * (p["kap"] * (1 - ag) + p["z1"] * (1 - ag) * (1 - 2 * ag) + p["z2"] * (3 * (ab - aq)**2 - ag * (1 - ag)))
                St = -S; T1 = -360 * p["z2"] * (ab - aq) * ab * aq * ag; T3 = T1
                T2 = 30 * ag**2 * (ab - aq) * (p["kap"] + p["z1"] * (1 - 2 * ag) + p["z2"] * (3 - 4 * ag)); T4 = T2
                Sg = 60 * ag**2 * (aq + ab) * (4 - 7 * (ab + aq)); T4g = 60 * ag**2 * (aq - ab) * (4 - 7 * (ab + aq))
                return (Qu * (z * (S + St + T2) - zb * (2 * T2 + T4)) + Qb * (z * Sg - zb * T4g)) if is_Dxi else (Qu * (z * (T1 - 2 * T2 - T3 + T4) + zb * (S - St + T1 + T2 + T3)) + Qb * (zb * Sg + z * T4g))
            xg6, wg6 = np.polynomial.legendre.leggauss(6); t6 = 0.5 * (xg6 + 1); wt6 = 0.5 * wg6
            def I_k(kv):
                tot = 0.0
                for tq, wq in zip(t6, wt6):
                    aq = kv * tq; daq = kv * wq; kq = kv - aq
                    for tg, wg in zip(t6, wt6):
                        ag = kq + (1 - aq - kq) * tg; dag = (1 - aq - kq) * wg
                        if ag > 1e-12: tot += daq * dag / ag * rho_G(aq, ag, kq / ag)
                return tot
            k0v = (mbv**2 - q2v) / (s0_def - q2v)
            val = math.exp(-s0_def / M2_def) * I_k(k0v) + sum(math.exp(-s / M2_def) * I_k((mbv**2 - q2v) / (s - q2v)) * ds for s, ds in zip(s_g[::2], ds_g[::2] * 2)) / M2_def
            return -(mbv + mu_u) / (fB * mB * (mbv**2 - q2v)) * math.exp(mB**2 / M2_def) * p["qq"] * val
        xi_3p, Dxi_3p = eval_3pht(False), eval_3pht(True)
        res = (xi_LT, xi_LT, xi_A + FV_pa, xi_A + FA_h + FA_pv, xi_3p + Dxi_3p, xi_3p - Dxi_3p)
        cache_F[key] = res
        return res

    def full_FF(Eg, mu_h=mb_MS, mu_hc=1.5, nu=mb_MS, lamB=lamB_0, model="exp", nlo_nlp=True):
        LP = Qu * mB / (2 * Eg) * LP_R_NLL(Eg, mu_h=mu_h, mu_hc=mu_hc, lamB=lamB, model=model, order=3)
        xiA, DxiA = mech_A(Eg, mu_h, mu_hc, nlo=nlo_nlp)
        xiB, DxiB = mech_B(Eg, mu_h, nlo=nlo_nlp)
        xiC, DxiC = mech_C(Eg, mu_h, mu_hc, lamB, nlo=nlo_nlp)
        xiD, xiE = mech_D_E(Eg, mu_h, mu_hc, lamB, nlo=nlo_nlp)
        FV_LT, FA_LT, FV_2P, FA_2P, FV_3P, FA_3P = mech_F(Eg, nu=nu, nlo_ht=nlo_nlp)
        Q_lep = Ql * fB / Eg
        FV = LP + (xiA + DxiA) + (xiB + DxiB) + (xiC + DxiC) + xiD + xiE + FV_LT + FV_2P + FV_3P
        FA_hat = LP + (xiA - DxiA) + (xiB - DxiB) + (xiC - DxiC) + xiD + xiE + FA_LT + FA_2P + FA_3P
        return dict(LP=LP, A=(xiA + DxiA, xiA - DxiA), B=(xiB + DxiB, xiB - DxiB), C=(xiC + DxiC, xiC - DxiC),
                    D=(xiD, xiD), E=(xiE, xiE), F_LT=(FV_LT, FA_LT), F_HT=(FV_2P + FV_3P, FA_2P + FA_3P),
                    Q_lep=Q_lep, FV=FV, FA_hat=FA_hat, FA=FA_hat + Q_lep)


    return full_FF

def table(n):
    models={(a,b):model(a,b) for a in (0,1) for b in (0,1)}
    Ecut=1.50
    pref=tau_B*alpha_em*GF**2*Vub**2*mB/(6*math.pi**2)*1.e6
    x,w=np.polynomial.legendre.leggauss(n)
    total={}
    for t,weight in zip(x,w):
        E=(mB/2-Ecut)*t/2+(mB/2+Ecut)/2
        fac=pref*weight*(mB/2-Ecut)/2*E**3*(1-2*E/mB)
        def pair(d):return np.array([d['FV'],d['FA']])
        u=models[0,0](E,nlo_nlp=False)
        switched={k:f(E) for k,f in models.items()}
        terms={'reference':pair(u)}
        for k,d in switched.items():terms['CA=%d mag=%d'%k]=pair(d)
        y=switched[1,1]
        for k in ['A','B','C','D','E','F_HT']:
            terms['restore '+k]=pair(y)-np.array(y[k])+np.array(u[k])
        for name,f in terms.items():
            total[name]=total.get(name,0.)+fac*np.dot(f,f)
    print('quadrature',n)
    for name,a in total.items():print('%18s  %.8f  delta vs all %+11.7f'%(name,a,a-total['CA=1 mag=1']))
    return total
if __name__=='__main__':
    t=table(12)
    u=table(24)
    print('quadrature maximum difference',max(abs(t[k]-u[k]) for k in t))
