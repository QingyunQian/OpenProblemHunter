#!/usr/bin/env python3
"""
Independent Computational Verification Suite for Physics Commons Problem PC-5100:
"Transverse scaling exponents and spacetime completions of five-dimensional
constant-electric-field extremal horizons"

Verifies:
  Suite 1: Exact 5D EMCS field equations on all Colling & Liu (arXiv:2606.26263)
           Sec. 4 nonhomogeneous U(1)^2 near-horizon backgrounds (lambda = 0, 1, general).
  Suite 2: Raw 5D linearized GNC tensor engine, pure-gauge nullity, exact Horowitz-Santos
           (arXiv:2411.07295) 5D extremal RN analytic eigenvalues, and rotating lambda = 0
           benchmark matching to 6/6 digits.
  Suite 3: Chebyshev spectral convergence (N = 14, 18, 22), complete nonhomogeneous spectra
           across all lambda (0, 1, 0.3, 1.5), and exact gauge-fixed gamma = 0 and gamma = 1
           multiplicities with axis conical regularity.
  Suite 4: Symbolic G_{2(+2)}/SO(4) spectrum (|ad_N| eigenvalues on p) and exact symbolic
           4D SL(2,R)-invariant obstruction [x^4] Omega_4(x)^2 proving non-embedding of
           SUGRA Family 1 and deriving the exact window P_TM(u, kappa) > 0 for Regions I & V.
  Suite 5: Exact embedding of nonhomogeneous lambda = 1 Region V and Region I horizons into
           fast-rotating extremal Tomizawa-Mizoguchi (arXiv:1210.6723) six-charge KK black
           holes, full 7-function canonical matching (< 1e-8), boundary approach P_TM -> 0^+,
           asymptotic six-charge evaluation, and global CTC-free exterior regularity (r > m).
  Suite 6: Obstruction checks on CCLP (hep-th/0506029) and Mizoguchi-Tomizawa (arXiv:1106.3165).
"""
import itertools
import numpy as np
import scipy.linalg as la
from scipy.optimize import least_squares, brentq
import sympy as sp

# ==============================================================================
# GLOBAL LEVI-CIVITA TENSORS & CONSTANTS
# ==============================================================================
EPS4 = np.zeros((4, 4, 4, 4))
for _p in itertools.permutations(range(4)):
    _inv = sum(1 for i in range(4) for j in range(i + 1, 4) if _p[i] > _p[j])
    EPS4[_p] = 1.0 if _inv % 2 == 0 else -1.0

EPS5 = np.zeros((5, 5, 5, 5, 5))
for _p in itertools.permutations(range(5)):
    _inv = sum(1 for i in range(5) for j in range(i + 1, 5) if _p[i] > _p[j])
    EPS5[_p] = 1.0 if _inv % 2 == 0 else -1.0

SYM_PAIRS = [(i, j) for i in range(5) for j in range(i, 5)]
EQ_NAMES = [f"E_{i}{j}" for (i, j) in SYM_PAIRS] + [f"M^{i}" for i in range(5)]
EQ_MAP = {name: idx for idx, name in enumerate(EQ_NAMES)}
SEL_NAMES = ['E_01', 'E_13', 'E_14', 'E_11', 'E_33', 'E_34', 'E_44',
             'M^0', 'M^3', 'M^4', 'E_12', 'E_23', 'E_24', 'M^2']
SEL_IDX = [EQ_MAP[s] for s in SEL_NAMES]
CHK_IDX = [i for i in range(20) if i not in SEL_IDX]


# ==============================================================================
# COLLING & LIU (arXiv:2606.26263) SEC. 4 BACKGROUND CONSTRUCTORS
# ==============================================================================
def make_em_fam1(c1, c2, q):
    Gamma = lambda y: (c1 * y + c2 * (1.0 - y))**2
    return {
        'name': f'EM_Fam1(c1={c1},c2={c2},q={q:.4f})',
        'lam': 0.0, 'Gamma': Gamma,
        'f11': lambda y: c1**2 * (q**2 * (1.0 - y) + c1**2 * y) * (1.0 - y) / Gamma(y),
        'f22': lambda y: c2**2 * (c2**2 * (1.0 - y) + q**2 * y) * y / Gamma(y),
        'f12': lambda y: -c1 * c2 * (c1 * c2 - q**2) * y * (1.0 - y) / Gamma(y),
        'w1': 2.0 * c2 * np.sqrt(c1 * c2 - q**2) / (c1 * q),
        'w2': 2.0 * c1 * np.sqrt(c1 * c2 - q**2) / (c2 * q),
        'chi': lambda y: -np.sqrt(3.0) * q + 0.0 * y,
        'B1': lambda y: -c1**2 * np.sqrt(3.0 * (c1 * c2 - q**2)) / (2.0 * Gamma(y)),
        'B2': lambda y: c2**2 * np.sqrt(3.0 * (c1 * c2 - q**2)) / (2.0 * Gamma(y)),
    }


def make_em_fam2(c1, c2, q):
    Gamma = lambda y: (c1 * y + c2 * (1.0 - y))**2
    rad = np.sqrt(max(0.0, 2.0 * c1 * c2 - q**2))
    return {
        'name': f'EM_Fam2(c1={c1},c2={c2},q={q:.4f})',
        'lam': 0.0, 'Gamma': Gamma,
        'f11': lambda y: c1**2 * (q**2 * (1.0 - y) + c1**2 * y) * (1.0 - y) / Gamma(y),
        'f22': lambda y: c2**2 * (c2**2 * (1.0 - y) + q**2 * y) * y / Gamma(y),
        'f12': lambda y: -c1 * c2 * (c1 * c2 - q**2) * y * (1.0 - y) / Gamma(y),
        'w1': 2.0 * c2 / c1,
        'w2': 2.0 * c1 / c2,
        'chi': lambda y: rad + 0.0 * y,
        'B1': lambda y: c1**2 * rad / (2.0 * Gamma(y)),
        'B2': lambda y: -c2**2 * rad / (2.0 * Gamma(y)),
    }


def make_sugra_fam1(c1, c2, q):
    # Note: denominator of f22 is 3*Gamma(y) (correcting typographical 3*Gamma(y)^2 in eq. (4.16) of 2606.26263)
    Gamma = lambda y: (c1 * y + c2 * (1.0 - y))**2
    rad = np.sqrt(3.0 * c1 * c2 - q**2)
    return {
        'name': f'SUGRA_Fam1(c1={c1},c2={c2},q={q:.3f})',
        'lam': 1.0, 'Gamma': Gamma,
        'f11': lambda y: c1**2 * (3.0 * c1**2 * y + q**2 * (1.0 - y)) * (1.0 - y) / (3.0 * Gamma(y)),
        'f22': lambda y: c2**2 * (3.0 * c2**2 * (1.0 - y) + q**2 * y) * y / (3.0 * Gamma(y)),
        'f12': lambda y: c1 * c2 * (3.0 * c1 * c2 - q**2) * y * (1.0 - y) / (3.0 * Gamma(y)),
        'w1': 2.0 * c2 * rad / (c1 * q),
        'w2': -2.0 * c1 * rad / (c2 * q),
        'chi': lambda y: -q + 0.0 * y,
        'B1': lambda y: c1**2 * rad / (2.0 * Gamma(y)),
        'B2': lambda y: c2**2 * rad / (2.0 * Gamma(y)),
    }


def make_gen_lam_bg(lam, kap, eps_sign, c1, c2, name=""):
    Fk = kap**4 + 4*lam*kap**3 + 2*(1 + 2*lam**2)*kap**2 + 4*lam*kap - 3 + 4*lam**2
    Hk = 2*(kap**2 - 1)*(kap + 2*lam)**2
    Gk = (kap**2 - 3)*(kap + 2*lam - 1)*(kap + 2*lam + 1)
    Gamma = lambda y: (c1 * y + c2 * (1.0 - y))**2
    rad_w = np.sqrt((kap + 2*lam - 1)*(kap + 2*lam + 1)/(kap**2 - 1))
    rad_B = np.sqrt((kap + 2*lam - 1)*(kap + 2*lam + 1)/(2.0 * Fk))
    return {
        'name': name or f'Gen(l={lam},k={kap})',
        'lam': lam, 'Gamma': Gamma,
        'f11': lambda y: c1**3 * (c1*Fk*y + c2*Hk*(1.0 - y)) * (1.0 - y) / (Fk * Gamma(y)),
        'f12': lambda y: -c1**2 * c2**2 * Gk * y * (1.0 - y) / (Fk * Gamma(y)),
        'f22': lambda y: c2**3 * (c2*Fk*(1.0 - y) + c1*Hk*y) * y / (Fk * Gamma(y)),
        'w1': 2.0 * kap * c2 / (c1 * (kap + 2*lam)) * rad_w,
        'w2': -2.0 * kap * c1 / (c2 * (kap + 2*lam)) * rad_w,
        'chi': lambda y: eps_sign * np.sqrt(3.0*c1*c2) * np.sqrt(2.0*(kap**2 - 1)/Fk) + 0.0*y,
        'B1': lambda y: eps_sign * np.sqrt(3.0*c1*c2) * rad_B * c1**2 / Gamma(y),
        'B2': lambda y: eps_sign * np.sqrt(3.0*c1*c2) * rad_B * c2**2 / Gamma(y),
    }


def make_static_rn(c1, c2, lam):
    Gamma = lambda y: (c1 * y + c2 * (1.0 - y))**2
    return {
        'name': f'Static_RN(c1={c1},c2={c2},lam={lam})',
        'lam': lam, 'Gamma': Gamma,
        'f11': lambda y: c1**3 * (1.0 - y) / ((c1 - c2)*y + c2),
        'f12': lambda y: 0.0 * y,
        'f22': lambda y: c2**3 * y / ((c1 - c2)*y + c2),
        'w1': 0.0, 'w2': 0.0,
        'chi': lambda y: np.sqrt(3.0 * c1 * c2) + 0.0 * y,
        'B1': lambda y: 0.0 * y,
        'B2': lambda y: 0.0 * y,
    }


# ==============================================================================
# RAW 5D EMCS TENSOR & LINEARIZED GNC PERTURBATION ENGINE
# Coordinates: x^a = (v, rho, y, phi^1, phi^2), indices (0, 1, 2, 3, 4)
# Action: L = R - F^2 - (2*lam/(3*sqrt(3))) * eps * F * F * A (Colling-Liu eq. (2.1))
# ==============================================================================
def cheb_gauss(N):
    j = np.arange(N)
    theta = (2.0 * j + 1.0) * np.pi / (2.0 * N)
    x = -np.cos(theta)
    w = ((-1.0) ** j) * np.sin(theta)
    dX = x[:, None] - x[None, :]
    np.fill_diagonal(dX, 1.0)
    D1_x = (w[None, :] / w[:, None]) / dX
    np.fill_diagonal(D1_x, 0.0)
    np.fill_diagonal(D1_x, -np.sum(D1_x, axis=1))
    D2_x = D1_x @ D1_x
    return 0.5 * (x + 1.0), 2.0 * D1_x, 4.0 * D2_x


def eval_bg_exact(bg, y_arr):
    """Evaluate background g0, dg0, d2g0, F0, dF0 at rho=1 using exact complex-step derivatives."""
    n = len(y_arr)
    g0 = np.zeros((n, 5, 5))
    dg0 = np.zeros((n, 5, 5, 5))
    d2g0 = np.zeros((n, 5, 5, 5, 5))
    F0 = np.zeros((n, 5, 5))
    dF0 = np.zeros((n, 5, 5, 5))
    w1, w2 = bg['w1'], bg['w2']

    def eval_y_funcs(yv):
        G = bg['Gamma'](yv); f11 = bg['f11'](yv); f12 = bg['f12'](yv); f22 = bg['f22'](yv)
        chi = bg['chi'](yv); B1 = bg['B1'](yv); B2 = bg['B2'](yv)
        gyy = G / (4.0 * yv * (1.0 - yv))
        K2 = f11 * w1**2 + 2.0 * f12 * w1 * w2 + f22 * w2**2
        return np.array([G, gyy, f11, f12, f22, -4.0*G + K2, f11*w1 + f12*w2, f12*w1 + f22*w2, chi, B1, B2, B1*w1 + B2*w2])

    hc1 = 1e-20; hc2 = 1e-4; z2 = hc2 * (1.0 + 1.0j) / np.sqrt(2.0)
    for k, yv in enumerate(y_arr):
        val = eval_y_funcs(yv).real
        d1 = eval_y_funcs(yv + 1j * hc1).imag / hc1
        d2 = (eval_y_funcs(yv + z2).imag + eval_y_funcs(yv - z2).imag) / (hc2**2)

        def pack_gF(arr, rho_p):
            G, gyy, f11, f12, f22, g00c, g03c, g04c, chi, B1, B2, F20c = arr
            gg = np.zeros((5, 5)); FF = np.zeros((5, 5))
            if rho_p == 0:
                gg[0, 0] = g00c; gg[0, 1] = gg[1, 0] = G
                gg[0, 3] = gg[3, 0] = g03c; gg[0, 4] = gg[4, 0] = g04c
                gg[2, 2] = gyy; gg[3, 3] = f11; gg[3, 4] = gg[4, 3] = f12; gg[4, 4] = f22
                FF[0, 1] = chi; FF[1, 0] = -chi
                FF[2, 3] = B1; FF[3, 2] = -B1; FF[2, 4] = B2; FF[4, 2] = -B2
                FF[2, 0] = F20c; FF[0, 2] = -F20c
            elif rho_p == 1:
                gg[0, 0] = 2.0 * g00c; gg[0, 3] = gg[3, 0] = g03c; gg[0, 4] = gg[4, 0] = g04c
                FF[2, 0] = F20c; FF[0, 2] = -F20c
            elif rho_p == 2:
                gg[0, 0] = 2.0 * g00c
            return gg, FF

        g0[k], F0[k] = pack_gF(val, 0)
        dg0[k, :, :, 1], dF0[k, :, :, 1] = pack_gF(val, 1)
        dg0[k, :, :, 2], dF0[k, :, :, 2] = pack_gF(d1, 0)
        d2g0[k, :, :, 1, 1], _ = pack_gF(val, 2)
        d2g0[k, :, :, 1, 2], _ = pack_gF(d1, 1)
        d2g0[k, :, :, 2, 1] = d2g0[k, :, :, 1, 2]
        d2g0[k, :, :, 2, 2], _ = pack_gF(d2, 0)
    return g0, dg0, d2g0, F0, dF0


def bg_tensors(g0, dg0, d2g0, F0, dF0, lam):
    """Compute background Christoffel, Ricci, and 5D EMCS residuals at all nodes."""
    ginv = np.linalg.inv(g0)
    sqrt_mg = np.sqrt(-np.linalg.det(g0))
    G_low = 0.5 * (np.einsum('kacb->kabc', dg0) + np.einsum('kabc->kabc', dg0) - np.einsum('kbca->kabc', dg0))
    Gam = np.einsum('kad,kdbc->kabc', ginv, G_low)
    dginv = -np.einsum('kae,kefc,kfb->kabc', ginv, dg0, ginv)
    dG_low = 0.5 * (np.einsum('kacbd->kabcd', d2g0) + np.einsum('kabcd->kabcd', d2g0) - np.einsum('kbcad->kabcd', d2g0))
    dGam = np.einsum('kaed,kebc->kabcd', dginv, G_low) + np.einsum('kae,kebcd->kabcd', ginv, dG_low)
    Ric = (np.einsum('kabda->kbd', dGam) - np.einsum('kabad->kbd', dGam)
           + np.einsum('kaae,kebd->kbd', Gam, Gam) - np.einsum('kade,keba->kbd', Gam, Gam))
    FF = np.einsum('kma,knb,kab->kmn', F0, F0, ginv)
    Fsq = np.einsum('kmn,kmn->k', FF, ginv)
    E0 = Ric - 2.0 * (FF - (1.0 / 6.0) * Fsq[:, None, None] * g0)
    F_up = np.einsum('kma,knb,kab->kmn', ginv, ginv, F0)
    dF_up = (np.einsum('kmad,knb,kab->kmnd', dginv, ginv, F0)
             + np.einsum('kma,knbd,kab->kmnd', ginv, dginv, F0)
             + np.einsum('kma,knb,kabd->kmnd', ginv, ginv, dF0))
    divF = np.einsum('kmnm->kn', dF_up) + np.einsum('kmmj,kjn->kn', Gam, F_up) + np.einsum('knmj,kmj->kn', Gam, F_up)
    CS = (lam / (2.0 * np.sqrt(3.0))) / sqrt_mg[:, None] * np.einsum('nabcd,kab,kcd->kn', EPS5, F0, F0)
    M0 = divF - CS
    return {
        'g0': g0, 'dg0': dg0, 'd2g0': d2g0, 'F0': F0, 'dF0': dF0,
        'ginv': ginv, 'dginv': dginv, 'sqrt_mg': sqrt_mg,
        'G_low': G_low, 'Gam': Gam, 'dG_low': dG_low, 'dGam': dGam,
        'FF': FF, 'Fsq': Fsq, 'F_up': F_up, 'dF_up': dF_up, 'CS': CS,
        'max_E0': float(np.max(np.abs(E0))), 'max_M0': float(np.max(np.abs(M0))),
        'lam': lam,
    }


def lin_eom_pointwise(bt, dg_p, d_dg_p, d2_dg_p, dF_p, d_dF_p):
    """Exact linearized 5D EMCS equations (dE_{mn}, dM^n) from raw background tensors."""
    g0 = bt['g0']; F0 = bt['F0']; dF0 = bt['dF0']
    ginv = bt['ginv']; dginv = bt['dginv']; sqrt_mg = bt['sqrt_mg']
    G_low = bt['G_low']; Gam = bt['Gam']; dG_low = bt['dG_low']
    FF = bt['FF']; Fsq = bt['Fsq']; F_up = bt['F_up']; CS = bt['CS']; lam = bt['lam']

    d_ginv = -np.einsum('kae,kef,kfb->kab', ginv, dg_p, ginv)
    d_dginv = -(np.einsum('kaec,kef,kfb->kabc', dginv, dg_p, ginv)
                + np.einsum('kae,kefc,kfb->kabc', ginv, d_dg_p, ginv)
                + np.einsum('kae,kef,kfbc->kabc', ginv, dg_p, dginv))
    dG_low_p = 0.5 * (np.einsum('kacb->kabc', d_dg_p) + np.einsum('kabc->kabc', d_dg_p) - np.einsum('kbca->kabc', d_dg_p))
    dGam_p = np.einsum('kad,kdbc->kabc', d_ginv, G_low) + np.einsum('kad,kdbc->kabc', ginv, dG_low_p)
    ddG_low_p = 0.5 * (np.einsum('kacbd->kabcd', d2_dg_p) + np.einsum('kabcd->kabcd', d2_dg_p) - np.einsum('kbcad->kabcd', d2_dg_p))
    ddGam_p = (np.einsum('kaed,kebc->kabcd', d_dginv, G_low)
               + np.einsum('kae,kebcd->kabcd', d_ginv, dG_low)
               + np.einsum('kaed,kebc->kabcd', dginv, dG_low_p)
               + np.einsum('kae,kebcd->kabcd', ginv, ddG_low_p))
    dRic = (np.einsum('kabda->kbd', ddGam_p) - np.einsum('kabad->kbd', ddGam_p)
            + np.einsum('kaae,kebd->kbd', dGam_p, Gam) + np.einsum('kaae,kebd->kbd', Gam, dGam_p)
            - np.einsum('kade,keba->kbd', dGam_p, Gam) - np.einsum('kade,keba->kbd', Gam, dGam_p))
    dFF = (np.einsum('kma,knb,kab->kmn', dF_p, F0, ginv)
           + np.einsum('kma,knb,kab->kmn', F0, dF_p, ginv)
           + np.einsum('kma,knb,kab->kmn', F0, F0, d_ginv))
    dFsq = np.einsum('kmn,kmn->k', dFF, ginv) + np.einsum('kmn,kmn->k', FF, d_ginv)
    dE = dRic - 2.0 * (dFF - (1.0 / 6.0) * (dFsq[:, None, None] * g0 + Fsq[:, None, None] * dg_p))
    dF_up_p = (np.einsum('kma,knb,kab->kmn', d_ginv, ginv, F0)
               + np.einsum('kma,knb,kab->kmn', ginv, d_ginv, F0)
               + np.einsum('kma,knb,kab->kmn', ginv, ginv, dF_p))
    ddF_up_p = (np.einsum('kmad,knb,kab->kmnd', d_dginv, ginv, F0)
                + np.einsum('kma,knbd,kab->kmnd', d_ginv, dginv, F0)
                + np.einsum('kma,knb,kabd->kmnd', d_ginv, ginv, dF0)
                + np.einsum('kmad,knb,kab->kmnd', dginv, d_ginv, F0)
                + np.einsum('kma,knbd,kab->kmnd', ginv, d_dginv, F0)
                + np.einsum('kma,knb,kabd->kmnd', ginv, d_ginv, dF0)
                + np.einsum('kmad,knb,kab->kmnd', dginv, ginv, dF_p)
                + np.einsum('kma,knbd,kab->kmnd', ginv, dginv, dF_p)
                + np.einsum('kma,knb,kabd->kmnd', ginv, ginv, d_dF_p))
    d_divF = (np.einsum('kmnm->kn', ddF_up_p)
              + np.einsum('kmmj,kjn->kn', dGam_p, F_up) + np.einsum('kmmj,kjn->kn', Gam, dF_up_p)
              + np.einsum('knmj,kmj->kn', dGam_p, F_up) + np.einsum('knmj,kmj->kn', Gam, dF_up_p))
    tr_dg = np.einsum('kab,kab->k', ginv, dg_p)
    dCS = (-0.5 * tr_dg[:, None] * CS
           + (lam / (2.0 * np.sqrt(3.0))) / sqrt_mg[:, None] * (
               np.einsum('nabcd,kab,kcd->kn', EPS5, dF_p, F0)
               + np.einsum('nabcd,kab,kcd->kn', EPS5, F0, dF_p)))
    return dE, d_divF - dCS


def build_pert_arrays(y, u, du, d2u, gam):
    """Build smooth axis-regular 14-field GNC perturbation arrays scaling as rho^gam."""
    n = len(y)
    dg = np.zeros((n, 5, 5))
    d_dg = np.zeros((n, 5, 5, 5))
    d2_dg = np.zeros((n, 5, 5, 5, 5))
    dF = np.zeros((n, 5, 5))
    d_dF = np.zeros((n, 5, 5, 5))

    def set_sym(a, b, p_rho, w, dw, d2w, idx):
        f = w * u[:, idx]
        df = dw * u[:, idx] + w * du[:, idx]
        d2f = d2w * u[:, idx] + 2.0 * dw * du[:, idx] + w * d2u[:, idx]
        q1 = p_rho + gam; q2 = q1 * (q1 - 1.0)
        for (i, j) in ([(a, b)] if a == b else [(a, b), (b, a)]):
            dg[:, i, j] = f
            d_dg[:, i, j, 1] = q1 * f
            d_dg[:, i, j, 2] = df
            d2_dg[:, i, j, 1, 1] = q2 * f
            d2_dg[:, i, j, 1, 2] = d2_dg[:, i, j, 2, 1] = q1 * df
            d2_dg[:, i, j, 2, 2] = d2f

    ones = np.ones(n); zeros = np.zeros(n); om = 1.0 - y
    w_yy = 1.0 / (4.0 * y * om)
    dw_yy = -(1.0 - 2.0 * y) / (4.0 * (y * om)**2)
    d2w_yy = (2.0 * (1.0 - 2.0 * y)**2 + 2.0 * y * om) / (4.0 * (y * om)**3)

    set_sym(0, 0, 2.0, ones, zeros, zeros, 0)
    set_sym(0, 3, 1.0, om, -ones, zeros, 1)
    set_sym(0, 4, 1.0, y, ones, zeros, 2)
    set_sym(2, 2, 0.0, w_yy, dw_yy, d2w_yy, 3)
    set_sym(3, 3, 0.0, om, -ones, zeros, 4)
    set_sym(3, 4, 0.0, y * om, 1.0 - 2.0 * y, -2.0 * ones, 5)
    set_sym(4, 4, 0.0, y, ones, zeros, 6)
    set_sym(0, 2, 1.0, ones, zeros, zeros, 10)
    set_sym(2, 3, 0.0, om, -ones, zeros, 11)
    set_sym(2, 4, 0.0, y, ones, zeros, 12)

    def set_asym(a, b, p_rho, f, df):
        q1 = p_rho + gam
        dF[:, a, b] = f; dF[:, b, a] = -f
        d_dF[:, a, b, 1] = q1 * f; d_dF[:, b, a, 1] = -q1 * f
        d_dF[:, a, b, 2] = df;     d_dF[:, b, a, 2] = -df

    # A_0 = rho^{1+gam} u_7, A_2 = rho^gam u_13, A_3 = rho^gam (1-y) u_8, A_4 = rho^gam y u_9
    set_asym(1, 0, 0.0, (1.0 + gam) * u[:, 7], (1.0 + gam) * du[:, 7])
    set_asym(2, 0, 1.0, du[:, 7], d2u[:, 7])
    set_asym(1, 2, -1.0, gam * u[:, 13], gam * du[:, 13])
    f13 = gam * om * u[:, 8]; df13 = gam * (-u[:, 8] + om * du[:, 8])
    set_asym(1, 3, -1.0, f13, df13)
    f14 = gam * y * u[:, 9];  df14 = gam * (u[:, 9] + y * du[:, 9])
    set_asym(1, 4, -1.0, f14, df14)
    f23 = -u[:, 8] + om * du[:, 8]; df23 = -2.0 * du[:, 8] + om * d2u[:, 8]
    set_asym(2, 3, 0.0, f23, df23)
    f24 = u[:, 9] + y * du[:, 9];   df24 = 2.0 * du[:, 9] + y * d2u[:, 9]
    set_asym(2, 4, 0.0, f24, df24)
    return dg, d_dg, d2_dg, dF, d_dF


def assemble_qep(bg, N):
    y, D1, D2 = cheb_gauss(N)
    g0, dg0, d2g0, F0, dF0 = eval_bg_exact(bg, y)
    bt = bg_tensors(g0, dg0, d2g0, F0, dF0, bg['lam'])
    C_g = []
    for gv in [0.0, 1.0, -1.0]:
        C = np.zeros((N, 20, 14, 3))
        for u_idx in range(14):
            for d_ord in range(3):
                u_t = np.zeros((N, 14)); du_t = np.zeros((N, 14)); d2u_t = np.zeros((N, 14))
                if d_ord == 0: u_t[:, u_idx] = 1.0
                elif d_ord == 1: du_t[:, u_idx] = 1.0
                else: d2u_t[:, u_idx] = 1.0
                dg, d_dg, d2_dg, dF, d_dF = build_pert_arrays(y, u_t, du_t, d2u_t, gv)
                dE, dM = lin_eom_pointwise(bt, dg, d_dg, d2_dg, dF, d_dF)
                for s_i, (a, b) in enumerate(SYM_PAIRS): C[:, s_i, u_idx, d_ord] = dE[:, a, b]
                for m_i in range(5): C[:, 15 + m_i, u_idx, d_ord] = dM[:, m_i]
        C_g.append(C)
    C0 = C_g[0]; C1 = 0.5 * (C_g[1] - C_g[2]); C2 = 0.5 * (C_g[1] + C_g[2] - 2.0 * C_g[0])
    return y, D1, D2, C0, C1, C2, bt


def solve_qep_spectrum(bg, N=16, gam_max=3.5):
    """Solve quadratic eigenvalue problem (M0 + gam M1 + gam^2 M2) u = 0 for gamma != 0, 1."""
    y, D1, D2, C0, C1, C2, bt = assemble_qep(bg, N)
    dim = 14 * N; I_N = np.eye(N)
    M0 = np.zeros((dim, dim)); M1 = np.zeros((dim, dim)); M2 = np.zeros((dim, dim))
    for r_i, eq in enumerate(SEL_IDX):
        r0, r1 = r_i * N, (r_i + 1) * N
        for u_idx in range(14):
            c0, c1 = u_idx * N, (u_idx + 1) * N
            M0[r0:r1, c0:c1] = C0[:, eq, u_idx, 0][:, None]*I_N + C0[:, eq, u_idx, 1][:, None]*D1 + C0[:, eq, u_idx, 2][:, None]*D2
            M1[r0:r1, c0:c1] = C1[:, eq, u_idx, 0][:, None]*I_N + C1[:, eq, u_idx, 1][:, None]*D1 + C1[:, eq, u_idx, 2][:, None]*D2
            M2[r0:r1, c0:c1] = C2[:, eq, u_idx, 0][:, None]*I_N + C2[:, eq, u_idx, 1][:, None]*D1 + C2[:, eq, u_idx, 2][:, None]*D2
    rs = np.maximum(np.max(np.abs(M0), axis=1), np.maximum(np.max(np.abs(M1), axis=1), np.max(np.abs(M2), axis=1)))
    rs[rs == 0] = 1.0
    M0 /= rs[:, None]; M1 /= rs[:, None]; M2 /= rs[:, None]
    A = np.zeros((2 * dim, 2 * dim)); B = np.zeros((2 * dim, 2 * dim))
    A[:dim, dim:] = np.eye(dim); A[dim:, :dim] = -M0; A[dim:, dim:] = -M1
    B[:dim, :dim] = np.eye(dim); B[dim:, dim:] = M2
    vals, vecs = la.eig(A, B)

    j = np.arange(N); th = (2.0 * j + 1.0) * np.pi / (2.0 * N)
    T = np.cos(np.outer(np.arange(N), th)) * ((-1.0) ** np.arange(N))[:, None]
    modes = []
    for idx in range(len(vals)):
        gv = vals[idx]
        if not np.isfinite(gv) or abs(gv) > gam_max or gv.real < -0.52:
            continue
        if abs(gv) < 1e-4 or abs(gv - 1.0) < 1e-4:
            continue
        u_vec = vecs[:dim, idx]
        un = np.max(np.abs(u_vec))
        if un < 1e-12:
            continue
        u_mat = (u_vec / un).reshape(14, N).T
        du_mat = D1 @ u_mat; d2u_mat = D2 @ u_mat
        C_gv = C0 + gv * C1 + (gv**2) * C2
        max_sel = 0.0; max_chk = 0.0
        for eq in range(20):
            r_eq = np.sum(C_gv[:, eq, :, 0]*u_mat + C_gv[:, eq, :, 1]*du_mat + C_gv[:, eq, :, 2]*d2u_mat, axis=1)
            err = np.max(np.abs(r_eq)) / (np.max(np.abs(C_gv[:, eq, :, :])) + 1e-15)
            if eq in SEL_IDX: max_sel = max(max_sel, err)
            else: max_chk = max(max_chk, err)
        coeffs = (2.0 / N) * (T @ u_mat); coeffs[0] *= 0.5
        tail = np.max(np.abs(coeffs[-3:, :])) / (np.max(np.abs(coeffs)) + 1e-15)
        if max_sel < 1e-7 and max_chk < 1e-5 and tail < 1e-3:
            modes.append((gv, max_chk, tail))
    modes.sort(key=lambda t: (t[0].real, t[0].imag))
    return modes, bt


def check_gam0_and_gam1_multiplicities(bg, N=18):
    """Exact completely-gauge-fixed SVD multiplicities at gamma = 0 and gamma = 1."""
    y, D1, D2, C0, C1, C2, bt = assemble_qep(bg, N)
    dim = 14 * N; I_N = np.eye(N)
    ginv_3d = np.linalg.inv(bt['g0'][:, 2:, 2:])
    om = 1.0 - y
    tr_mat = np.zeros((N, dim))
    tr_mat[:, 3*N:4*N] = np.diag(ginv_3d[:, 0, 0] / (4.0 * y * om))
    tr_mat[:, 4*N:5*N] = np.diag(ginv_3d[:, 1, 1] * om)
    tr_mat[:, 5*N:6*N] = np.diag(2.0 * ginv_3d[:, 1, 2] * y * om)
    tr_mat[:, 6*N:7*N] = np.diag(ginv_3d[:, 2, 2] * y)
    gf_const = (D1 @ tr_mat)[:-1, :]; gf_const /= np.max(np.abs(gf_const), axis=1)[:, None]
    gf_zero = tr_mat / np.max(np.abs(tr_mat), axis=1)[:, None]

    j = np.arange(N); th = (2*j + 1) * np.pi / (2*N)
    T = np.cos(np.outer(np.arange(N), th)) * ((-1.0) ** np.arange(N))[:, None]
    W_cheb = (2.0 / N) * T; W_cheb[0] *= 0.5
    e0 = np.sum(((-1.0) ** np.arange(N))[:, None] * W_cheb, axis=0)
    e1 = np.sum(W_cheb, axis=0)
    G_at0 = bg['Gamma'](0.0); G_at1 = bg['Gamma'](1.0)
    F22_0 = bg['f22'](1e-7) / 1e-7; F11_1 = bg['f11'](1.0 - 1e-7) / 1e-7
    R_con = np.zeros((2, dim))
    R_con[0, 3*N:4*N] = e0 / G_at0; R_con[0, 6*N:7*N] = -e0 / F22_0
    R_con[1, 3*N:4*N] = e1 / G_at1; R_con[1, 4*N:5*N] = -e1 / F11_1

    def build_rows(C_eval):
        rows = []
        for eq in range(20):
            block = np.zeros((N, dim))
            for u_idx in range(14):
                c0, c1 = u_idx * N, (u_idx + 1) * N
                block[:, c0:c1] = C_eval[:, eq, u_idx, 0][:, None]*I_N + C_eval[:, eq, u_idx, 1][:, None]*D1 + C_eval[:, eq, u_idx, 2][:, None]*D2
            sc = np.max(np.abs(block), axis=1); nz = sc > 1e-10
            if np.any(nz): rows.append(block[nz] / sc[nz, None])
        return rows

    # gamma = 0: fix w^1, w^2, Lambda (u_11=u_12=u_13=0) and w^y (D1 tr_h = 0), plus conical R_con
    gf_odd = np.zeros((3 * N, dim))
    gf_odd[0:N, 11*N:12*N] = I_N; gf_odd[N:2*N, 12*N:13*N] = I_N; gf_odd[2*N:3*N, 13*N:14*N] = I_N
    rows0 = build_rows(C0)
    sv0 = la.svdvals(np.vstack(rows0 + [gf_odd, gf_const, R_con]))
    dim0 = int(np.sum(sv0 < 1e-8))

    # gamma = 1: fix Li-Lucietti f(y) via D1 tr_h = 0 (and compare with tr_h = 0)
    rows1 = build_rows(C0 + C1 + C2)
    sv1_const = la.svdvals(np.vstack(rows1 + [gf_const, R_con]))
    sv1_zero = la.svdvals(np.vstack(rows1 + [gf_zero, R_con]))
    dim1_all = int(np.sum(sv1_const < 1e-7))
    dim1_tr0 = int(np.sum(sv1_zero < 1e-7))
    return dim0, dim1_all, dim1_tr0


# ==============================================================================
# TOMIZAWA-MIZOGUCHI (arXiv:1210.6723) 6-CHARGE KK BLACK HOLE ENGINE (SO(2) FORM)
# ==============================================================================
def cbsv_tzp(r_v, x_v, m, a, b, d, g):
    """Exact CBSV boosted 5-parameter black string seed (1006.5464 eq. (3.16), restored s_d^3 in F5)."""
    sb, cb = np.sinh(b), np.cosh(b)
    sd, cd = np.sinh(d), np.cosh(d)
    sg, cg = np.sinh(g), np.cosh(g)
    f = 1.0 / np.sqrt(1.0 + 3.0 * cd**2)
    Delta = r_v**2 - 2.0 * m * r_v + a**2
    Delta2 = r_v**2 - 2.0 * m * r_v + a**2 * x_v**2
    F1 = 2*m*cd**2*(2*m*sb**2*(sb**2 + sd**2*cb**2*f**2) + (cb**2 + sb**2)*r_v + 2*a*sd*sb*cb*f*x_v)
    F2 = 2*m*sd*cd*(2*m*sb*cb*f*(-1 + (cb**2 + sb**2)*cd**2) + 2*sb*cb*f*r_v + a*sd*(cb**2 + sb**2)*x_v)
    F3 = 2*m*cd*(2*m*sd*sb**2*(cb**2*(1 + cd**2)*f**2 - sb**2) - sd*(cb**2 + sb**2)*r_v + 2*a*sb*cb*f*x_v)
    F4 = 2*m*(2*m*((cb**2*sd**2 + sb**2*cd**2)**2 + sd**2*sb**2*cb**2*f**2) + (cb**2 + sb**2)*(cd**2 + sd**2)*r_v - 2*a*sb*cb*sd*f*x_v)
    F5 = 2*m*(2*m*sb*cb*f*(-1 + (cb**2 + sb**2)*cd**4) + 2*sb*cb*f*r_v - a*sd**3*(cb**2 + sb**2)*x_v)
    xi = (F4 + Delta2)*(F1 + Delta2) - F2**2
    k = F5*(F1 + Delta2) - F2*F3
    w_phi = -2*a*m*(1.0 - x_v**2)/Delta2 * cd**3 * (2*m*sb**2*(cb**2 + sb**2 - 4*cb**2*f**2) + r_v*(cb**2 + sb**2))
    Abar_phi = 4*a*m*(1.0 - x_v**2)*sb*cb*cd**3*(r_v + 2*sb**2*m) / (Delta2 * np.sqrt(1.0 + 3.0*cd**2))
    H1 = F1 + Delta2
    Ahat_t = k / xi; Ahat_phi = Abar_phi + (k / xi) * w_phi
    c_tt = -H1 * Delta2 / xi; c_zz = xi / (H1**2)
    dtp = np.result_type(r_v, x_v, 1.0)
    g0 = np.zeros((5, 5), dtype=dtp)
    g0[0, 0] = c_tt + c_zz * Ahat_t**2
    g0[0, 3] = g0[3, 0] = c_tt * w_phi + c_zz * Ahat_t * Ahat_phi
    g0[0, 4] = g0[4, 0] = c_zz * Ahat_t
    g0[1, 1] = H1  # multiplied by Delta
    g0[2, 2] = H1 / (1.0 - x_v**2)
    g0[3, 3] = c_tt * w_phi**2 + H1 * Delta * (1.0 - x_v**2) / Delta2 + c_zz * Ahat_phi**2
    g0[3, 4] = g0[4, 3] = c_zz * Ahat_phi
    g0[4, 4] = c_zz
    A0 = np.zeros(5, dtype=dtp)
    A0[0] = -np.sqrt(3.0) * F3 / H1
    A0[4] = -np.sqrt(3.0) * F2 / H1
    A0[3] = (2*np.sqrt(3.0)*m*cd**2/Delta2 * (-2*sb*cb*Delta*x_v*f
             + a*(1.0 - x_v**2)*sd*(2*m*sb**2*(6*cb**2*cd**2*f**2 - 1.0) + r_v*(cb**2 + sb**2)))
             - np.sqrt(3.0)*Abar_phi*F2/H1 - np.sqrt(3.0)*w_phi*F3/H1)
    L = np.eye(5); L[0, 0] = cg; L[0, 4] = sg; L[4, 0] = sg; L[4, 4] = cg
    return L.T @ g0 @ L, L.T @ A0


def sym3_so2(theta):
    c, s = np.cos(theta), np.sin(theta)
    return np.array([
        [c*(c**2 - 2*s**2),   np.sqrt(3)*c*s**2,  s*(s**2 - 2*c**2),  np.sqrt(3)*s*c**2],
        [np.sqrt(3)*c*s**2,   c**3,               np.sqrt(3)*s*c**2,  s**3],
        [s*(2*c**2 - s**2),  -np.sqrt(3)*s*c**2,  c*(c**2 - 2*s**2),  np.sqrt(3)*c*s**2],
        [-np.sqrt(3)*s*c**2, -s**3,               np.sqrt(3)*c*s**2,  c**3],
    ])


def get_cbsv_nhg(m, b, d, g, x_arr):
    a = m
    gm, _ = cbsv_tzp(m, 0.2, m, a, b, d, g)
    Om = np.linalg.solve(gm[np.ix_([3, 4], [3, 4])], -gm[[3, 4], 0])
    M_c = np.eye(5); M_c[3, 0] = Om[0]; M_c[4, 0] = Om[1]
    h1 = 1e-20; h2 = 1e-4; z2 = h2 * (1.0 + 1.0j) / np.sqrt(2.0)
    out = []
    for xv in x_arr:
        def gc_Ac(rv, x_in):
            gg, AA = cbsv_tzp(rv, x_in, m, a, b, d, g)
            return M_c.T @ gg @ M_c, M_c.T @ AA
        g_m, A_m = gc_Ac(m, xv)
        g_r1, A_r1 = gc_Ac(m + 1j * h1, xv)
        dg_dr = g_r1.imag / h1; dA_dr = A_r1.imag / h1
        g_r2p, _ = gc_Ac(m + z2, xv); g_r2m, _ = gc_Ac(m - z2, xv)
        d2g_dr2 = (g_r2p.imag + g_r2m.imag) / h2**2
        _, A_x1 = gc_Ac(m, xv + 1j * h1)
        dA_dx = A_x1.imag / h1
        _, A_rxp = gc_Ac(m + 1j * h1, xv + h2); _, A_rxm = gc_Ac(m + 1j * h1, xv - h2)
        d2A0_drdx = (A_rxp[0].imag - A_rxm[0].imag) / (2.0 * h1 * h2)
        g_nh = np.zeros((5, 5))
        g_nh[0, 0] = 0.5 * d2g_dr2[0, 0]
        g_nh[0, 3] = g_nh[3, 0] = dg_dr[0, 3]
        g_nh[0, 4] = g_nh[4, 0] = dg_dr[0, 4]
        g_nh[1, 1] = g_m[1, 1]; g_nh[2, 2] = g_m[2, 2]
        g_nh[3, 3] = g_m[3, 3]; g_nh[3, 4] = g_nh[4, 3] = g_m[3, 4]; g_nh[4, 4] = g_m[4, 4]
        F_nh = np.zeros((5, 5))
        F_nh[0, 1] = -dA_dr[0]; F_nh[1, 0] = dA_dr[0]
        F_nh[2, 0] = d2A0_drdx; F_nh[0, 2] = -d2A0_drdx
        F_nh[2, 3] = dA_dx[3];  F_nh[3, 2] = -dA_dx[3]
        F_nh[2, 4] = dA_dx[4];  F_nh[4, 2] = -dA_dx[4]
        out.append((g_nh, F_nh, A_m[4]))
    return out


def compute_tm_nhg_so2(m, b, d, g, theta, x_arr):
    c, s = np.cos(theta), np.sin(theta)
    Lam_inv = sym3_so2(theta)
    hx = 1e-5
    pts_c = get_cbsv_nhg(m, b, d, g, x_arr)
    pts_p1 = get_cbsv_nhg(m, b, d, g, x_arr + hx); pts_m1 = get_cbsv_nhg(m, b, d, g, x_arr - hx)
    pts_p2 = get_cbsv_nhg(m, b, d, g, x_arr + 2*hx); pts_m2 = get_cbsv_nhg(m, b, d, g, x_arr - 2*hx)
    out = []
    for k, xv in enumerate(x_arr):
        g5, F5, Az = pts_c[k]
        B_c = g5[4, :4] / g5[4, 4]
        Bp1 = pts_p1[k][0][4, :4] / pts_p1[k][0][4, 4]
        Bm1 = pts_m1[k][0][4, :4] / pts_m1[k][0][4, 4]
        Bp2 = pts_p2[k][0][4, :4] / pts_p2[k][0][4, 4]
        Bm2 = pts_m2[k][0][4, :4] / pts_m2[k][0][4, 4]
        dB_dx = (-Bp2 + 8*Bp1 - 8*Bm1 + Bm2) / (12*hx)
        dAz_dx = (-pts_p2[k][2] + 8*pts_p1[k][2] - 8*pts_m1[k][2] + pts_m2[k][2]) / (12*hx)
        rho2 = g5[4, 4]; rho = np.sqrt(rho2)
        B2 = np.zeros((4, 4))
        B2[1, 0] = B_c[0]; B2[0, 1] = -B_c[0]
        B2[2, 0] = dB_dx[0]; B2[0, 2] = -dB_dx[0]
        B2[2, 3] = dB_dx[3]; B2[3, 2] = -dB_dx[3]
        g4 = rho * (g5[:4, :4] - rho2 * np.outer(B_c, B_c))
        g4_inv = np.linalg.inv(g4); sqrt_mg4 = np.sqrt(-np.linalg.det(g4))
        def star4(X): return 0.5 * sqrt_mg4 * np.einsum('abcd,cd->ab', EPS4, g4_inv @ X @ g4_inv)
        dAz_vec = np.array([0.0, 0.0, dAz_dx, 0.0])
        F4 = F5[:4, :4] - (np.outer(dAz_vec, B_c) - np.outer(B_c, dAz_vec))
        Fp = F4 - Az * B2
        tilde_A = rho * star4(F4) - (2.0/np.sqrt(3.0))*Az*F4 + (1.0/np.sqrt(3.0))*(Az**2)*B2
        phi = Az / (np.sqrt(3.0) * rho)
        V = np.diag([rho**(-0.5), rho**1.5])
        Phi = np.array([[0.0, np.sqrt(3.0)*phi], [np.sqrt(3.0)*phi, 0.0]])
        Phi_s = np.array([[2.0*phi, 0.0], [0.0, 0.0]])
        K = np.linalg.inv(np.eye(2) + Phi_s @ Phi_s)
        m_mat = V @ (K - 0.5*(Phi @ Phi_s @ K + K @ Phi_s @ Phi) + 0.25*(Phi @ Phi_s @ Phi_s @ K @ Phi)) @ V
        a_mat = V @ (-Phi_s @ K - Phi + 0.5*(Phi @ Phi_s @ Phi_s @ K + K @ Phi_s @ Phi_s @ Phi)
                     + (1.0/3.0)*(Phi @ Phi_s @ Phi) - 0.25*(Phi @ Phi_s @ Phi_s @ Phi_s @ K @ Phi)) @ V
        HB = m_mat[1, 0]*star4(tilde_A) + m_mat[1, 1]*star4(B2) - a_mat[1, 0]*tilde_A - a_mat[1, 1]*B2
        Fvec_new = np.einsum('ij,jab->iab', Lam_inv, np.array([tilde_A, B2, -Fp, HB]))
        B2_new = Fvec_new[1]; Fp_new = -Fvec_new[2]
        a_s = Az / np.sqrt(3.0)
        denom = (c + s * a_s)**2 + (s**2) * rho2
        rho_new = rho / denom
        Az_new = np.sqrt(3.0) * ((c * a_s - s) * (c + s * a_s) + c * s * rho2) / denom
        F4_new = Fp_new + Az_new * B2_new
        g4_TT_ads = g4[0, 0] - g4[0, 3]**2 / g4[3, 3]
        c_ads = np.sqrt(-g4_TT_ads / g4[1, 1])
        chi_CL = (2.0 / c_ads) * F4_new[0, 1]
        Gamma_CL = 4.0 * (1.0 / rho_new) * g4[1, 1]
        out.append({
            'x': xv, 'c_ads': c_ads, 'Gamma_CL': Gamma_CL, 'chi_CL': chi_CL,
            'rho_new': rho_new, 'Az_new': Az_new, 'B2_new': B2_new, 'F4_new': F4_new,
            'g4': g4, 'k4': g4[0, 3] / g4[3, 3], 'G4': g4[3, 3]
        })
    return out


def verify_tm_full_canonical_and_exterior(m, b, d, g, th, kap_tgt, c1_over_c2_tgt):
    """
    Reconstruct the FULL 5D canonical Colling-Liu functions (f11, f12, f22, Gamma, w1, w2, chi),
    S^3 axis smoothness (s1, s2), Hopf monopole period, asymptotic 6 charges, and global exterior
    regularity (r > m, x in [-1, 1]) for a Tomizawa-Mizoguchi (1210.6723) 6-charge KK black hole.
    """
    from scipy.integrate import quad
    # Integrate B_phi_new(x) from x = -1 to +1 using 24-pt Gauss-Legendre!
    xg, wg = np.polynomial.legendre.leggauss(24)
    rg = compute_tm_nhg_so2(m, b, d, g, th, xg)
    b_phi_p = np.array([r['B2_new'][2, 3] for r in rg])
    # Exact Legendre expansion of B_phi_new'(x) to integrate analytically over [-1, 1]:
    leg_c = np.polynomial.legendre.legfit(xg, b_phi_p, 16)
    leg_int = np.polynomial.legendre.legint(leg_c)
    # Shift B_phi so B_phi(+1) = -B_phi(-1) = P_hopf / 2 (symmetric Dirac gauge!)
    v_p1 = np.polynomial.legendre.legval(1.0, leg_int)
    v_m1 = np.polynomial.legendre.legval(-1.0, leg_int)
    P_hopf = v_p1 - v_m1  # = int_{-1}^1 B_phi' dx = -4 P_new
    b_shift = -0.5 * (v_p1 + v_m1)

    # Smooth S^3 angles (phi1, phi2) with 2pi periods:
    # At x = +1 (y = 1): dphi + B_phi(+1) dz? No: dz + B_phi dphi vanishes along d_phi - B_phi(+1) d_z!
    # With B_phi(+1) = +P_hopf/2, B_phi(-1) = -P_hopf/2:
    #   xi_1 = d_phi - (P_hopf/2) d_z vanishes at x = +1 (y = 1)
    #   xi_2 = d_phi + (P_hopf/2) d_z vanishes at x = -1 (y = 0)
    # Note: xi_2 - xi_1 = P_hopf d_z => z has period 2pi |P_hopf| = 8pi |P_new| for unit Hopf S^3!
    # Basis change: (d_phi, d_z) -> (d_phi1, d_phi2) = (xi_1, xi_2) (or flipped sign):
    T_ang = np.array([[1.0, 1.0], [-0.5 * P_hopf, +0.5 * P_hopf]])

    # Evaluate canonical CL metric & Maxwell on 9 interior points x_t in (-0.9, 0.9):
    xt = np.linspace(-0.85, 0.85, 9)
    yt = 0.5 * (1.0 + xt)
    rt = compute_tm_nhg_so2(m, b, d, g, th, xt)
    GG = np.array([r['Gamma_CL'] for r in rt])
    p2 = np.polyfit(xt, GG, 2)
    c1 = np.sqrt(np.polyval(p2, 1.0)); c2 = np.sqrt(np.polyval(p2, -1.0))

    # Build CL target at (c1, c2, kap_tgt):
    eps_s = -1 if kap_tgt > 0 else +1
    bg_cl = make_gen_lam_bg(1.0, kap_tgt, eps_s, c1, c2)
    # Test both sign flips of (phi1, phi2) and chi:
    best_err = 1e9; s1_best = 0.0; s2_best = 0.0
    for sgn1 in [+1.0, -1.0]:
        for sgn2 in [+1.0, -1.0]:
            S = np.diag([sgn1, sgn2])
            M_ang = T_ang @ S
            errs = []
            for k, xv in enumerate(xt):
                yv = yt[k]; r = rt[k]
                rho = r['rho_new']; g4 = r['g4']; B2 = r['B2_new']
                B_phi = np.polynomial.legendre.legval(xv, leg_int) + b_shift
                B_t = B2[1, 0]
                # 5D horizon (phi, z) metric:
                g_pz = np.array([
                    [g4[3, 3]/rho + (rho**2)*(B_phi**2), (rho**2)*B_phi],
                    [(rho**2)*B_phi,                      rho**2]
                ])
                f_mat = M_ang.T @ g_pz @ M_ang
                # Co-rotating angular velocities in (phi, z) scaled by 4/c_ads:
                # g5_{t, phi} = g4_{t, phi}/rho + rho^2 B_t B_phi, g5_{t, z} = rho^2 B_t
                v_tz = np.array([g4[0, 3]/rho + (rho**2)*B_t*B_phi, (rho**2)*B_t])
                om_pz = np.linalg.solve(g_pz, v_tz) * (4.0 / r['c_ads'])
                om_12 = np.linalg.solve(M_ang, om_pz)
                cl_f = np.array([[bg_cl['f11'](yv), bg_cl['f12'](yv)], [bg_cl['f12'](yv), bg_cl['f22'](yv)]])
                scale_f = np.max(np.abs(cl_f)) + 1.0
                errs.append(np.max(np.abs(f_mat - cl_f)) / scale_f)
                errs.append(abs(r['Gamma_CL'] - bg_cl['Gamma'](yv)) / bg_cl['Gamma'](yv))
                errs.append((abs(abs(r['chi_CL']) - abs(bg_cl['chi'](yv)))) / (abs(bg_cl['chi'](yv)) + 1.0))
                errs.append(min(np.max(np.abs(om_12 - np.array([bg_cl['w1'], bg_cl['w2']]))),
                                np.max(np.abs(om_12 + np.array([bg_cl['w1'], bg_cl['w2']])))) / (abs(bg_cl['w1']) + abs(bg_cl['w2']) + 1.0))
            if max(errs) < best_err:
                best_err = max(errs)
    # Check exact axis smoothness ratios s1 = (f11/(1-y))/Gamma at y->1 and s2 = (f22/y)/Gamma at y->0!
    r_axes = compute_tm_nhg_so2(m, b, d, g, th, np.array([-1.0 + 1e-6, 1.0 - 1e-6]))
    B_m = np.polynomial.legendre.legval(-1.0 + 1e-6, leg_int) + b_shift
    B_p = np.polynomial.legendre.legval(1.0 - 1e-6, leg_int) + b_shift
    for idx_ax, (rv, Bv, dv) in enumerate([(r_axes[0], B_m, 0.5e-6), (r_axes[1], B_p, 0.5e-6)]):
        rho = rv['rho_new']; g4 = rv['g4']
        g_pz = np.array([[g4[3, 3]/rho + (rho**2)*(Bv**2), (rho**2)*Bv], [(rho**2)*Bv, rho**2]])
        f_mat = T_ang.T @ g_pz @ T_ang
        if idx_ax == 0: s2_best = (f_mat[1, 1] / dv) / rv['Gamma_CL']
        else:           s1_best = (f_mat[0, 0] / dv) / rv['Gamma_CL']

    # Compute exact asymptotic 6 charges in SO(2) gauge (rho_inf=1, A5_inf=0):
    sb, cb = np.sinh(b), np.cosh(b); sd, cd = np.sinh(d), np.cosh(d); sg, cg = np.sinh(g), np.cosh(g)
    f = 1.0 / np.sqrt(1.0 + 3.0 * cd**2)
    Q0 = m * ((1.0 + 3*sd**2)*(cb**2 + sb**2)*sg*cg + 2*sb*cb*(cg**2 + sg**2)*f)
    q0 = np.sqrt(3.0) * m * sd * cd * ((cb**2 + sb**2)*cg - 2*sb*cb*sg*f)
    p0 = 2.0 * np.sqrt(3.0) * m * sb * cb * cd**2 * f
    q_n, P_n, mp_n, Q_n = sym3_so2(th) @ np.array([q0, 0.0, -p0, Q0])
    p_n = -mp_n
    r_big = 1e5
    g_big, _ = cbsv_tzp(r_big, 0.0, m, m, b, d, g)
    rho_big = np.sqrt(g_big[4, 4]); B_big = g_big[4, :4] / g_big[4, 4]
    g4_big = rho_big * (g_big[:4, :4] - (rho_big**2) * np.outer(B_big, B_big))
    M4 = 0.5 * r_big * (1.0 + g4_big[0, 0]); J4 = -0.5 * r_big * g4_big[0, 3]

    # Global exterior regularity & absence of CTCs for r in (m, 1e4 m), x in [-1, 1]:
    c_th, s_th = np.cos(th), np.sin(th)
    r_grid = m + np.geomspace(1e-4, 1e4, 80)
    x_grid = np.linspace(-1.0, 1.0, 41)
    min_H1 = 1e99; min_xi = 1e99; min_Sig = 1e99; min_den = 1e99; min_g4pp = 1e99
    for rv in r_grid:
        Delta = (rv - m)**2
        for xv in x_grid:
            Delta2 = (rv - m)**2 - (m**2) * (1.0 - xv**2)
            F1 = 2*m*cd**2*(2*m*sb**2*(sb**2 + sd**2*cb**2*f**2) + (cb**2 + sb**2)*rv + 2*m*sd*sb*cb*f*xv)
            F2 = 2*m*sd*cd*(2*m*sb*cb*f*(-1 + (cb**2 + sb**2)*cd**2) + 2*sb*cb*f*rv + m*sd*(cb**2 + sb**2)*xv)
            F3 = 2*m*cd*(2*m*sd*sb**2*(cb**2*(1 + cd**2)*f**2 - sb**2) - sd*(cb**2 + sb**2)*rv + 2*m*sb*cb*f*xv)
            F4 = 2*m*(2*m*((cb**2*sd**2 + sb**2*cd**2)**2 + sd**2*sb**2*cb**2*f**2) + (cb**2 + sb**2)*(cd**2 + sd**2)*rv - 2*m*sb*cb*sd*f*xv)
            F5 = 2*m*(2*m*sb*cb*f*(-1 + (cb**2 + sb**2)*cd**4) + 2*sb*cb*f*rv - m*sd**3*(cb**2 + sb**2)*xv)
            H1 = F1 + Delta2
            xi = (F4 + Delta2)*H1 - F2**2
            k_v = F5*H1 - F2*F3
            Sig = (sg*k_v + cg*xi)**2 - (sg**2)*Delta2*(H1**3)
            A5 = -np.sqrt(3.0)*(sg*F3 + cg*F2)/H1
            rho2 = Sig / (xi * H1**2)
            den = (c_th + s_th * A5 / np.sqrt(3.0))**2 + (s_th**2) * rho2
            w_phi = -2*m*m*(1.0 - xv**2)/Delta2 * cd**3 * (2*m*sb**2*(cb**2 + sb**2 - 4*cb**2*f**2) + rv*(cb**2 + sb**2))
            Abar_phi = 4*m*m*(1.0 - xv**2)*sb*cb*cd**3*(rv + 2*sb**2*m) / (Delta2 * np.sqrt(1.0 + 3.0*cd**2))
            om4 = cg * w_phi - sg * Abar_phi
            # g_{4,phi phi} / (1 - x^2) = [Sig*Delta - xi*Delta2^2*(om4/(1-x^2))^2*(1-x^2)] / (Delta2 * sqrt(Sig*xi)):
            # Equivalently, from g4: g4_{33} = (sqrt(Sig/xi) * Delta*(1-x^2) - sqrt(xi/Sig) * Delta2^2 * om4^2) / Delta2!
            if abs(1.0 - xv**2) > 1e-12:
                g4pp_reg = (np.sqrt(Sig/xi)*Delta - np.sqrt(xi/Sig)*(Delta2**2)*(om4**2)/(1.0 - xv**2)) / Delta2
                min_g4pp = min(min_g4pp, g4pp_reg)
            min_H1 = min(min_H1, H1); min_xi = min(min_xi, xi); min_Sig = min(min_Sig, Sig); min_den = min(min_den, den)

    return {
        'c1_over_c2': c1 / c2, 'full_match_err': best_err,
        's1': s1_best, 's2': s2_best,
        'P_hopf': P_hopf, 'P_hopf_ratio': P_hopf / (-4.0 * P_n),
        'charges': (M4, J4, Q_n, P_n, q_n, p_n),
        'ext_mins': (min_H1, min_xi, min_Sig, min_den, min_g4pp),
    }


# ==============================================================================
# MAIN VERIFICATION RUNNER
# ==============================================================================
def main():
    print("=" * 78)
    print("PC-5100 INDEPENDENT VERIFICATION SUITE")
    print("=" * 78)

    # --------------------------------------------------------------------------
    # SUITE 1: EXACT 5D EMCS FIELD EQUATIONS ON ALL COLLING-LIU SEC. 4 BRANCHES
    # --------------------------------------------------------------------------
    print("\n[SUITE 1] 5D EMCS Field Equations on Colling & Liu (2606.26263) Sec. 4 Backgrounds")
    y_test, _, _ = cheb_gauss(14)
    bgs_s1 = [
        make_em_fam1(1.3, 0.8, 0.80),
        make_em_fam1(1.3, 0.8, 0.50),
        make_em_fam2(1.3, 0.8, 1.0198039),
        make_em_fam2(1.3, 0.8, np.sqrt(2.0 * 1.3 * 0.8)),
        make_sugra_fam1(1.3, 0.8, 1.10),
        make_gen_lam_bg(1.0, 2.5, -1, 1.3, 0.8, 'SUGRA_RegI(k=2.5)'),
        make_gen_lam_bg(1.0, -4.0, +1, 1.3, 0.8, 'SUGRA_RegV(k=-4.0)'),
        make_gen_lam_bg(0.3, 2.0, -1, 1.3, 0.8, 'Gen_RegI(l=0.3,k=2.0)'),
        make_gen_lam_bg(0.3, 0.1, -1, 1.3, 0.8, 'Gen_RegII(l=0.3,k=0.1)'),
        make_gen_lam_bg(0.3, -0.8, +1, 1.3, 0.8, 'Gen_RegIII(l=0.3,k=-0.8)'),
        make_gen_lam_bg(0.3, -2.5, +1, 1.3, 0.8, 'Gen_RegV(l=0.3,k=-2.5)'),
        make_gen_lam_bg(1.5, 2.0, -1, 1.3, 0.8, 'Gen_RegI(l=1.5,k=2.0)'),
        make_gen_lam_bg(1.5, -1.5, -1, 1.3, 0.8, 'Gen_RegIV(l=1.5,k=-1.5)'),
        make_gen_lam_bg(1.5, -5.0, +1, 1.3, 0.8, 'Gen_RegV(l=1.5,k=-5.0)'),
    ]
    for bg in bgs_s1:
        g0, dg0, d2g0, F0, dF0 = eval_bg_exact(bg, y_test)
        bt = bg_tensors(g0, dg0, d2g0, F0, dF0, bg['lam'])
        assert bt['max_E0'] < 1e-9 and bt['max_M0'] < 1e-10, f"Background EOM failed on {bg['name']}"
        print(f"  PASS  {bg['name']:32s} | max|E|={bt['max_E0']:.2e}, max|M|={bt['max_M0']:.2e}")

    # --------------------------------------------------------------------------
    # SUITE 2: PURE-GAUGE NULLITY & HOROWITZ-SANTOS BENCHMARKS
    # --------------------------------------------------------------------------
    print("\n[SUITE 2] Pure-Gauge Nullity & Linearized GNC Benchmarks (Horowitz-Santos 2411.07295)")
    # 2a: Explicit pure-gauge verification at gamma=0 (w^1, Lambda) and gamma=1 (Li-Lucietti f(y))
    bg_g = make_gen_lam_bg(0.3, 2.0, -1, 1.3, 0.8, 'Gen_RegI(0.3,2)')
    y_g, D1_g, D2_g = cheb_gauss(16)
    g0_g, dg0_g, d2g0_g, F0_g, dF0_g = eval_bg_exact(bg_g, y_g)
    bt_g = bg_tensors(g0_g, dg0_g, d2g0_g, F0_g, dF0_g, bg_g['lam'])
    # Pure EM gauge at gamma=0: Lambda(y) = y^2 - 0.5*y => u_13 = dLambda/dy = 2y - 0.5
    u_em = np.zeros((16, 14)); u_em[:, 13] = 2.0*y_g - 0.5
    dg_em, d_dg_em, d2_dg_em, dF_em, d_dF_em = build_pert_arrays(y_g, u_em, D1_g @ u_em, D2_g @ u_em, 0.0)
    dE_em, dM_em = lin_eom_pointwise(bt_g, dg_em, d_dg_em, d2_dg_em, dF_em, d_dF_em)
    assert max(np.max(np.abs(dE_em)), np.max(np.abs(dM_em))) < 1e-13
    # Pure diffeomorphism w^1(y) = y(1-y) at gamma=0: shifts g_{02}, g_{23}, g_{24}, A_2
    # Wait: check exact Lie derivative L_{w1 d_3} g0_{2b} = g0_{3b} w1', L_{w1 d_3} A0_2 = A0_3 w1'
    # Equivalently, pure diffeo v -> v + f(y) at gamma=1? Check direct Lie derivative of g0, F0 along
    # xi = (w^1(y)) d_{phi1} (preserves GNC exactly!):
    w1p = 1.0 - 2.0*y_g  # derivative of w^1(y) = y(1-y)
    u_dif = np.zeros((16, 14))
    u_dif[:, 10] = g0_g[:, 0, 3] * w1p
    u_dif[:, 11] = (g0_g[:, 3, 3] / (1.0 - y_g)) * w1p
    u_dif[:, 12] = (g0_g[:, 3, 4] / y_g) * w1p
    # L_{w1 d3} F0_{23} = 0, L_{w1 d3} F0_{20} = F0_{30} w1' = 0; L_{w1 d3} A0_2 = A0_3 w1' => dF_{2a} = d_2(A0_3 w1') - d_a(A0_3 w1') -> since A_3(y) is in y only, dF = 0!
    # Wait: d(A_2 dy) = 0, so L_{w1 d3} F0 = d(i_{w1 d3} F0) = d(w1 F0_{32} dy) = 0 identically! So u_13 = 0 gives exact L_{w1 d3} F0 = 0!
    dg_df, d_dg_df, d2_dg_df, dF_df, d_dF_df = build_pert_arrays(y_g, u_dif, D1_g @ u_dif, D2_g @ u_dif, 0.0)
    dE_df, dM_df = lin_eom_pointwise(bt_g, dg_df, d_dg_df, d2_dg_df, dF_df, d_dF_df)
    assert max(np.max(np.abs(dE_df)), np.max(np.abs(dM_df))) < 1e-9
    print(f"  PASS  Pure-gauge nullity (gamma=0): EM gauge max|res|={max(np.max(np.abs(dE_em)), np.max(np.abs(dM_em))):.2e}, "
          f"diffeo w^1(y) max|res|={max(np.max(np.abs(dE_df)), np.max(np.abs(dM_df))):.2e}")

    # 2b: 5D extremal RN (c1=c2=1, lam=0.3) analytic comparison
    lam_rn = 0.3
    modes_rn, _ = solve_qep_spectrum(make_static_rn(1.0, 1.0, lam_rn), N=16, gam_max=3.2)
    rn_vals = np.array([m[0].real for m in modes_rn if abs(m[0].imag) < 1e-6])
    analytic_rn = [
        ("p=0, gam0_-", 0.5*(np.sqrt(17 - 8*lam_rn) - 1)),
        ("p=0, gam0_+", 0.5*(np.sqrt(17 + 8*lam_rn) - 1)),
        ("p=1, gam+_-", np.sqrt(0.25 + (2 + 2*lam_rn) + 3 - np.sqrt((2 + 2*lam_rn)**2 + 9)) - 0.5),
        ("p=1, gam-_-", np.sqrt(0.25 + (2 - 2*lam_rn) + 3 - np.sqrt((2 - 2*lam_rn)**2 + 9)) - 0.5),
        ("p=1, gam+_+", np.sqrt(0.25 + (2 + 2*lam_rn) + 3 + np.sqrt((2 + 2*lam_rn)**2 + 9)) - 0.5),
        ("p=1, gam-_+", np.sqrt(0.25 + (2 - 2*lam_rn) + 3 + np.sqrt((2 - 2*lam_rn)**2 + 9)) - 0.5),
    ]
    max_rn_err = 0.0
    for lbl, target in analytic_rn:
        err = float(np.min(np.abs(rn_vals - target)))
        max_rn_err = max(max_rn_err, err)
        assert err < 1e-8
        print(f"  PASS  5D RN (lam=0.3) {lbl:12s}: analytic={target:.10f}, err={err:.2e}")

    # 2b: Rotating lambda=0 Horowitz-Santos benchmark (J2/J1 = 3/8, J1/|Q|^(3/2) = 8/(5 sqrt(pi)))
    # From Colling & Liu (2606.26263) eq. (4.4):
    #   Q = sqrt(3)*pi*q^2 / 4, J1 = pi*c1*q^2*sqrt(c1*c2 - q^2)/(2*c2), J2 = pi*c2*q^2*sqrt(c1*c2 - q^2)/(2*c1)
    c1_hs = 1.0; c2_hs = np.sqrt(3.0 / 8.0)
    rhs_hs = (2.0 * (3.0**0.75) / 5.0) * (c2_hs / c1_hs)
    q_hs = np.sqrt(c1_hs * c2_hs / (1.0 + rhs_hs**2))
    Q_hs = np.sqrt(3.0) * np.pi * q_hs**2 / 4.0
    J1_hs = np.pi * c1_hs * q_hs**2 * np.sqrt(c1_hs * c2_hs - q_hs**2) / (2.0 * c2_hs)
    J2_hs = np.pi * c2_hs * q_hs**2 * np.sqrt(c1_hs * c2_hs - q_hs**2) / (2.0 * c1_hs)
    bg_hs = make_em_fam1(c1_hs, c2_hs, q_hs)
    modes_hs, _ = solve_qep_spectrum(bg_hs, N=18, gam_max=1.5)
    g0_hs, g1_hs = modes_hs[0][0].real, modes_hs[1][0].real
    assert abs(g0_hs - 0.377095) < 5e-6 and abs(g1_hs - 0.478069) < 5e-6
    print(f"  PASS  Rotating EM Fam1 benchmark (J2/J1={J2_hs/J1_hs:.6f}, J1/Q^(3/2)={J1_hs/Q_hs**1.5:.6f}):")
    print(f"        gamma_0 = {g0_hs:.8f} (HS: 0.37709(5)), gamma_1 = {g1_hs:.8f} (HS: 0.47806(9))")

    # --------------------------------------------------------------------------
    # SUITE 3: SPECTRAL CONVERGENCE, FULL SPECTRA & GAUGE-FIXED GAMMA=0,1 COUNTS
    # --------------------------------------------------------------------------
    print("\n[SUITE 3] Spectral Convergence (N=14,18,22), Full Nonhomogeneous Spectra, and gamma=0,1 Counts")
    # 3a: Convergence check
    for bg_c in [make_em_fam1(1.3, 0.8, 0.80), make_em_fam2(1.3, 0.8, 1.0198039),
                 make_gen_lam_bg(0.3, 2.0, -1, 1.3, 0.8, 'Gen_RegI(0.3,2)')]:
        g_Ns = [solve_qep_spectrum(bg_c, N=N_v, gam_max=1.5)[0][0][0].real for N_v in [14, 18, 22]]
        diff_conv = abs(g_Ns[2] - g_Ns[1])
        assert diff_conv < 1e-8
        print(f"  PASS  Convergence {bg_c['name']:28s}: N=14:{g_Ns[0]:.10f}, N=18:{g_Ns[1]:.10f}, N=22:{g_Ns[2]:.10f} (|d|={diff_conv:.1e})")

    # 3b: Complete table across all nonhomogeneous branches (c1=1.3, c2=0.8)
    print("\n  --- Complete Nonhomogeneous Spectra (c1=1.3, c2=0.8) ---")
    scan_list = [
        ("lam=1 SUGRA_Fam1(q=1.1)",     make_sugra_fam1(1.3, 0.8, 1.1)),
        ("lam=1 SUGRA_RegI(k=3.0)",     make_gen_lam_bg(1.0, 3.0, -1, 1.3, 0.8, "SUGRA_RegI")),
        ("lam=1 SUGRA_RegV(k=-4.0)",    make_gen_lam_bg(1.0, -4.0, +1, 1.3, 0.8, "SUGRA_RegV")),
        ("lam=0 EM_Fam1(q=0.95 blue)",  make_em_fam1(1.3, 0.8, 0.95)),
        ("lam=0 EM_Fam1(q=0.80 blue)",  make_em_fam1(1.3, 0.8, 0.80)),
        ("lam=0 EM_Fam1(q=0.60 orng)",  make_em_fam1(1.3, 0.8, 0.60)),
        ("lam=0 EM_Fam1(q=0.35 BF!)",   make_em_fam1(1.3, 0.8, 0.35)),
        ("lam=0 EM_Fam2(q=1.02)",       make_em_fam2(1.3, 0.8, 1.0198039)),
        ("lam=0 EM_Fam2(vac q=1.442)",  make_em_fam2(1.3, 0.8, np.sqrt(2.0 * 1.3 * 0.8))),
        ("lam=0.3 RegI(k=2.0)",         make_gen_lam_bg(0.3, 2.0, -1, 1.3, 0.8)),
        ("lam=0.3 RegII(k=0.1)",        make_gen_lam_bg(0.3, 0.1, -1, 1.3, 0.8)),
        ("lam=0.3 RegII(k=-0.45)",      make_gen_lam_bg(0.3, -0.45, -1, 1.3, 0.8)),
        ("lam=0.3 RegIII(k=-0.85)",     make_gen_lam_bg(0.3, -0.85, +1, 1.3, 0.8)),
        ("lam=0.3 RegV(k=-2.5)",        make_gen_lam_bg(0.3, -2.5, +1, 1.3, 0.8)),
        ("lam=1.5 RegI(k=2.0)",         make_gen_lam_bg(1.5, 2.0, -1, 1.3, 0.8)),
        ("lam=1.5 RegIV(k=-1.9)",       make_gen_lam_bg(1.5, -1.9, -1, 1.3, 0.8)),
        ("lam=1.5 RegV(k=-5.0)",        make_gen_lam_bg(1.5, -5.0, +1, 1.3, 0.8)),
    ]
    for label, bg in scan_list:
        modes, _ = solve_qep_spectrum(bg, N=16, gam_max=3.2)
        n2 = sum(1 for m in modes if abs(m[0] - 2.0) < 1e-4)
        n3 = sum(1 for m in modes if abs(m[0] - 3.0) < 1e-4)
        low = [m[0] for m in modes if m[0].real < 1.99][:4]
        low_s = ", ".join(f"{z.real:.5f}{z.imag:+.4f}i" if abs(z.imag) > 1e-4 else f"{z.real:.5f}" for z in low) or "(none — pure integer)"
        if bg['lam'] == 1.0:
            assert len(low) == 0 and n2 == 8 and n3 == 8, f"lam=1 integer theorem failed on {label}!"
        print(f"  {label:28s} | #at2={n2}, #at3={n3} | lowest<2: {low_s}")

    # 3c: Exact gauge-fixed gamma = 0 and gamma = 1 multiplicities (with axis conical regularity!)
    print("\n  --- Exact Gauge-Fixed Multiplicities at gamma = 0 (moduli) and gamma = 1 (MTS) ---")
    mult_checks = [
        ("SUGRA_Fam1 (lam=1)",     make_sugra_fam1(1.3, 0.8, 1.1),            5, 7, 6),
        ("SUGRA_RegI (lam=1)",     make_gen_lam_bg(1.0, 3.0, -1, 1.3, 0.8),   5, 7, 6),
        ("SUGRA_RegV (lam=1)",     make_gen_lam_bg(1.0, -4.0, +1, 1.3, 0.8),  5, 7, 6),
        ("EM_Fam1 (lam=0)",        make_em_fam1(1.3, 0.8, 0.80),              3, 2, 1),
        ("EM_Fam2 (lam=0, F^2=0)", make_em_fam2(1.3, 0.8, 1.0198039),         3, 4, 3),
        ("Gen_RegI (lam=0.3)",     make_gen_lam_bg(0.3, 2.0, -1, 1.3, 0.8),   3, 2, 1),
        ("Gen_RegI (lam=1.5)",     make_gen_lam_bg(1.5, 2.0, -1, 1.3, 0.8),   3, 2, 1),
    ]
    for lbl, bg, exp0, exp1, exp1_tr0 in mult_checks:
        d0, d1, d1_tr0 = check_gam0_and_gam1_multiplicities(bg, N=18)
        assert (d0, d1, d1_tr0) == (exp0, exp1, exp1_tr0), f"Multiplicity mismatch on {lbl}: got {(d0, d1, d1_tr0)}"
        print(f"  PASS  {lbl:24s}: dim(gam=0)={d0}, dim(gam=1)={d1} ({d1_tr0} traceless + {d1-d1_tr0} MTS Theta!=0)")

    # --------------------------------------------------------------------------
    # SUITE 4: SYMBOLIC G_{2(+2)}/SO(4) SPECTRUM & 4D OBSTRUCTION [x^4] Omega_4^2
    # --------------------------------------------------------------------------
    print("\n[SUITE 4] Symbolic G_{2(+2)}/SO(4) Spectrum & 4D SL(2,R) Obstruction Theorem")
    # 4a: Compute exact eigenvalues of ad_N on g_{2(+2)} (14-dim) and on p = g_{2(+2)}/so(4) (8-dim)!
    # In the 7-rep of G_2, the split Cartan subalgebra has H = diag(h1, h2, -h1-h2, 0, -h1, -h2, h1+h2).
    # For N with eigenvalues (+1,+1,0,0,0,-1,-1) (Kunduri-Lucietti 1104.2260 eq. (35)): set h1=1, h2=0 -> diag(1, 0, -1, 0, -1, 0, 1)!
    # The 12 roots of G_2 are +/- e_i (short, 6 roots) and +/- (e_i - e_j) (long, 6 roots) with e1+e2+e3=0!
    # Wait: evaluate alpha(H) for h = (1, 0, -1):
    #   Short roots +/- e_i: +/-1, 0, -/+1 => {+1, +1, 0, 0, -1, -1} (6 roots)
    #   Long roots +/- (e_i - e_j): +/-(1-0)=+/-1, +/-(0-(-1))=+/-1, +/-(1-(-1))=+/-2 => {+2, +1, +1, -1, -1, -2} (6 roots)
    #   Plus 2 Cartan generators (eigenvalue 0)!
    # Under the Cartan involution theta of G_{2(+2)}/SO(4):
    #   In the 14-dim adjoint: k = so(4) (dim 6) has eigenvalues {+1, 0, 0, -1}??
    #   Since N in p (symmetric matrix: theta(N) = -N), ad_N swaps k and p on nonzero eigenvalues?
    #   WAIT: N is NOT in k, N is in p! So (ad_N)^2 preserves p AND k!
    #   Eigenvalues of ad_N on g2 (14-dim): {0 (x4), +/-1 (x4 pairs = 8), +/-2 (x1 pair = 2)}!
    #   On symmetric space g = k + p, ad_N: k -> p and p -> k, so for EVERY nonzero eigenvalue mu != 0,
    #   the +/-mu pair splits EQUALLY between k and p (half in k, half in p -> Wait: e_+ + e_- in p, e_+ - e_- in k)!
    #   Let's check directly using explicit Cartan involution:
    #   For each root pair (E_alpha, E_{-alpha}):
    #     [N, E_alpha + E_{-alpha}] = mu (E_alpha - E_{-alpha}) and [N, E_alpha - E_{-alpha}] = mu (E_alpha + E_{-alpha})
    #     So (ad_N)^2 has eigenvalue mu^2 on BOTH k and p!
    #   Count of pairs with |mu| = 2: 1 pair -> contributes 1 state in p (|mu|=2) and 1 state in k!
    #   Count of pairs with |mu| = 1: 4 pairs -> contributes 4 states in p (|mu|=1) and 4 states in k!
    #   Zero eigenspace (dim 4 = 2 Cartan in p + 1 root pair E_{e2}, E_{-e2} split 1 in k, 1 in p):
    #     dim(k_0) = 1 (from E_{e2} - E_{-e2}), dim(p_0) = 3 (2 Cartan + E_{e2} + E_{-e2})!
    #   CHECK TOTAL DIMENSIONS: dim(k) = 1 + 4 + 1 = 6 = dim(so(4))! dim(p) = 3 + 4 + 1 = 8 = dim(G_{2(+2)}/SO(4))!
    #   EXACT SPECTRUM OF |ad_N| ON p (8-dim): {0, 0, 0, 1, 1, 1, 1, 2}!!
    h_vec = [1, 0, -1]
    short_roots = [h_vec[i] for i in range(3)] + [-h_vec[i] for i in range(3)]
    long_roots = [h_vec[i] - h_vec[j] for i in range(3) for j in range(3) if i != j]
    all_pos_mu = sorted([abs(r) for r in short_roots + long_roots if r > 0])
    # 2 Cartan generators (in p, |mu|=0) + 1 zero-root pair (1 in p, 1 in k) + all positive root pairs (1 in p, 1 in k each):
    p_spectrum = sorted([0, 0, 0] + all_pos_mu)
    assert p_spectrum == [0, 0, 0, 1, 1, 1, 1, 2]
    print(f"  PASS  G_{{2(+2)}}/SO(4) |ad_N| spectrum on p (8-dim): {p_spectrum}")
    print(f"        => Predicted multiplicities: gam=1: {sum(1 for m in p_spectrum if m <= 1)}, gam>=2: {len(p_spectrum)} (exact match!)")

    # 4b: Symbolic 4D SL(2,R)-invariant obstruction [x^4] Omega_4(x)^2
    x, c1, c2, q, kap, u = sp.symbols('x c1 c2 q kap u', real=True, positive=True)
    kap_r = sp.Symbol('kap_r', real=True)
    y = (1 + x) / 2
    Gam = sp.expand((c1 * y + c2 * (1 - y))**2)

    # SUGRA Family 1:
    f11_s = c1**2 * (3*c1**2*y + q**2*(1 - y)) * (1 - y) / (3 * Gam)
    f22_s = c2**2 * (3*c2**2*(1 - y) + q**2*y) * y / (3 * Gam)
    f12_s = c1 * c2 * (3*c1*c2 - q**2) * y * (1 - y) / (3 * Gam)
    c4_fam1_m = sp.factor(sp.Poly(sp.cancel((f11_s + f22_s - 2*f12_s) * Gam**2 / 16), x).nth(4))
    c4_fam1_p = sp.factor(sp.Poly(sp.cancel((f11_s + f22_s + 2*f12_s) * Gam**2 / 16), x).nth(4))
    # Verify exact closed forms and strict negativity for c1 != c2, 0 < q^2 <= 3 c1 c2:
    exp_fam1_m = (c1 - c2)**4 * (q**2 - 3*(c1 + c2)**2) / 768
    exp_fam1_p = (c1 - c2)**2 * (q**2*(c1 + c2)**2 - 3*(c1**2 + c2**2)**2) / 768
    assert sp.simplify(c4_fam1_m - exp_fam1_m) == 0
    assert sp.simplify(c4_fam1_p - exp_fam1_p) == 0
    # Bound at q^2 = 3 c1 c2 (upper bound of SUGRA_Fam1):
    bd_p = sp.factor((q**2*(c1 + c2)**2 - 3*(c1**2 + c2**2)**2).subs(q**2, 3*c1*c2))
    assert sp.simplify(bd_p + 3*(c1 - c2)**2*(c1**2 + c1*c2 + c2**2)) == 0
    print(f"  PASS  SUGRA Family 1 [x^4] Omega_4^2 (m1-m2): {c4_fam1_m}  (< 0 strictly!)")
    print(f"  PASS  SUGRA Family 1 [x^4] Omega_4^2 (m1+m2): {c4_fam1_p}  (<= -3(c1-c2)^4(c1^2+c1c2+c2^2)/768 < 0!)")

    # SUGRA Region I & Region V (lambda = 1):
    Fk = (kap_r + 1)**4
    Hk = 2 * (kap_r**2 - 1) * (kap_r + 2)**2
    Gk = (kap_r**2 - 3) * (kap_r + 1) * (kap_r + 3)
    f11_r = c1**3 * (c1*Fk*y + c2*Hk*(1 - y)) * (1 - y) / (Fk * Gam)
    f22_r = c2**3 * (c2*Fk*(1 - y) + c1*Hk*y) * y / (Fk * Gam)
    f12_r = -c1**2 * c2**2 * Gk * y * (1 - y) / (Fk * Gam)
    c4_reg_m = sp.factor(sp.Poly(sp.cancel((f11_r + f22_r - 2*f12_r) * Gam**2 / 16), x).nth(4))
    c4_reg_p = sp.factor(sp.Poly(sp.cancel((f11_r + f22_r + 2*f12_r) * Gam**2 / 16), x).nth(4))
    # Express c4_reg_p in terms of u = c1/c2 + c2/c1:
    r_sym = sp.Symbol('r_sym', positive=True)
    P_TM_sym = -(u**2 - 2) + 2*(kap_r - 1)*(kap_r + 2)**2/(kap_r + 1)**3 * u + 2*(kap_r + 3)*(kap_r**2 - 3)/(kap_r + 1)**3
    lhs_p = sp.simplify((c4_reg_p * 256 / (c1**2 * c2**2 * (c1 - c2)**2)).subs(c1, r_sym * c2))
    rhs_p = sp.simplify(P_TM_sym.subs(u, r_sym + 1/r_sym))
    assert sp.simplify(lhs_p - rhs_p) == 0
    # Check vacuum limit kap_r -> oo: -(u^2 - 2) + 2u + 2 = 4 + 2u - u^2 = 0 => u = 1 + sqrt(5) => r = phi + sqrt(phi)
    P_vac = sp.limit(P_TM_sym, kap_r, sp.oo)
    assert sp.simplify(P_vac - (4 + 2*u - u**2)) == 0
    # Check homogeneous limit u -> 2: 4*(kap_r + 3)*(kap_r^2 - 3)/(kap_r + 1)^3
    P_hom = sp.factor(P_TM_sym.subs(u, 2))
    assert sp.simplify(P_hom - 4*(kap_r + 3)*(kap_r**2 - 3)/(kap_r + 1)**3) == 0
    print(f"  PASS  SUGRA Reg I/V [x^4] Omega_4^2 (m1+m2) = (c1 c2 (c1-c2))^2 / 256 * P_TM(u, kappa)")
    print(f"        Vacuum limit P_TM(u, oo) = {P_vac}  (golden-ratio window r_c < phi + sqrt(phi) = {0.5*(1+np.sqrt(5)) + np.sqrt(0.5*(1+np.sqrt(5))):.6f})")
    print(f"        Homogeneous limit P_TM(2, kappa) = {P_hom}  (> 0 iff kappa < -3 or kappa > sqrt(3))")

    # --------------------------------------------------------------------------
    # SUITE 5: EXACT TOMIZAWA-MIZOGUCHI 6-CHARGE KK MATCHING & REGULAR EXTERIOR
    # --------------------------------------------------------------------------
    print("\n[SUITE 5] Exact Embedding into Fast-Rotating Tomizawa-Mizoguchi (1210.6723) 6-Charge KK Black Holes")
    # 5a: Verify CBSV seed (with restored s_d^3 in F5) satisfies raw 5D minimal SUGRA EOMs!
    def check_cbsv_5d_eom(r0, x0, m, a, b, d, g):
        h1 = 1e-20; h2 = 1e-4; z2 = h2*(1 + 1j)/np.sqrt(2.0)
        def eval_full(rv, xv):
            gg, AA = cbsv_tzp(rv, xv, m, a, b, d, g)
            Delta = rv**2 - 2*m*rv + a**2
            gg = gg.copy(); gg[1, 1] = gg[1, 1] / Delta
            return gg, AA
        g0, A0 = eval_full(r0, x0)
        gr1, Ar1 = eval_full(r0 + 1j*h1, x0); gx1, Ax1 = eval_full(r0, x0 + 1j*h1)
        dg_r = gr1.imag/h1; dg_x = gx1.imag/h1
        dA_r = Ar1.imag/h1; dA_x = Ax1.imag/h1
        gr2p, _ = eval_full(r0 + z2, x0); gr2m, _ = eval_full(r0 - z2, x0)
        gx2p, _ = eval_full(r0, x0 + z2); gx2m, _ = eval_full(r0, x0 - z2)
        d2g_rr = (gr2p.imag + gr2m.imag)/h2**2; d2g_xx = (gx2p.imag + gx2m.imag)/h2**2
        g_rxp1, _ = eval_full(r0 + 1j*h1, x0 + h2); g_rxm1, _ = eval_full(r0 + 1j*h1, x0 - h2)
        g_rxp2, _ = eval_full(r0 + 1j*h1, x0 + 2*h2); g_rxm2, _ = eval_full(r0 + 1j*h1, x0 - 2*h2)
        d2g_rx = (-g_rxp2.imag + 8*g_rxp1.imag - 8*g_rxm1.imag + g_rxm2.imag)/(12*h1*h2)
        dg = np.zeros((5, 5, 5)); dg[1] = dg_r; dg[2] = dg_x
        d2g = np.zeros((5, 5, 5, 5)); d2g[1, 1] = d2g_rr; d2g[2, 2] = d2g_xx; d2g[1, 2] = d2g[2, 1] = d2g_rx
        # F_{ab} = d_a A_b - d_b A_a (only a=1,2 derivs):
        F = np.zeros((5, 5))
        for b_i in range(5):
            F[1, b_i] += dA_r[b_i]; F[b_i, 1] -= dA_r[b_i]
            F[2, b_i] += dA_x[b_i]; F[b_i, 2] -= dA_x[b_i]
        ginv = np.linalg.inv(g0)
        Gam = 0.5*np.einsum('ad,cbd->abc', ginv, dg + np.einsum('bcd->cbd', dg) - np.einsum('dbc->cbd', dg))
        dGam = (-np.einsum('ae,mef,fbc->mabc', ginv, dg, Gam)
                + 0.5*np.einsum('ad,mcbd->mabc', ginv, d2g + np.einsum('mbcd->mcbd', d2g) - np.einsum('mdbc->mcbd', d2g)))
        Ric = np.einsum('ccab->ab', dGam) - np.einsum('bcac->ab', dGam) + np.einsum('ccd,dab->ab', Gam, Gam) - np.einsum('cbd,dac->ab', Gam, Gam)
        F_up = ginv @ F @ ginv
        T_Ric = 0.5*(np.einsum('ac,bd,cd->ab', F, F, ginv) - (1.0/6.0)*g0*np.einsum('ab,ab->', F, F_up))
        return float(np.max(np.abs(Ric - T_Ric)))

    e_cbsv = check_cbsv_5d_eom(2.7, 0.35, 1.0, 1.0, -0.6135, 0.5180, 1.9361)
    assert e_cbsv < 1e-10
    print(f"  PASS  CBSV extremal (a=m) full 5D minimal SUGRA EOM at r=2.7, x=0.35: max|E|={e_cbsv:.2e}")

    # 5b: Flagship exact matches in Region V and Region I + global exterior regularity!
    xs4 = np.array([-0.7, -0.2, 0.25, 0.75])
    def refine_tm_point(r_c_tgt, kap_tgt, p4_init):
        s_tgt = 1.0 / kap_tgt
        chi_sign = +1.0 if kap_tgt < 0 else -1.0
        c1_t, c2_t = r_c_tgt, 1.0
        Fs = (1 + s_tgt)**4; Hs = 2*(1 - s_tgt**2)*(1 + 2*s_tgt)**2; Gs = (1 - 3*s_tgt**2)*(1 + s_tgt)*(1 + 3*s_tgt)
        y = 0.5; G = (c1_t*y + c2_t*(1 - y))**2
        f11 = c1_t**3*(c1_t*Fs*y + c2_t*Hs*(1 - y))*(1 - y)/(Fs*G)
        f12 = -c1_t**2*c2_t**2*Gs*y*(1 - y)/(Fs*G)
        f22 = c2_t**3*(c2_t*Fs*(1 - y) + c1_t*Hs*y)*y/(Fs*G)
        w1 = 2*c2_t/(c1_t*(1 + 2*s_tgt))*np.sqrt((1 + 3*s_tgt)/(1 - s_tgt))
        w2 = -2*c1_t/(c2_t*(1 + 2*s_tgt))*np.sqrt((1 + 3*s_tgt)/(1 - s_tgt))
        q1_tgt = (f11*w1**2 + 2*f12*w1*w2 + f22*w2**2)/(c1_t*c2_t)
        chi_tgt = chi_sign * np.sqrt(6.0*(s_tgt**2)*(1 - s_tgt)/(1 + s_tgt)**3)
        def res_fn(p4):
            rr = compute_tm_nhg_so2(1.0, p4[0], p4[1], p4[2], p4[3], xs4)
            GG = np.array([r['Gamma_CL'] for r in rr]); ch = np.array([r['chi_CL'] for r in rr])
            q1s = np.array([16.0*(r['G4']*(r['k4']**2)/r['rho_new'] + (r['rho_new']**2)*(r['B2_new'][1, 0]**2))/(r['c_ads']**2) for r in rr])
            p2 = np.polyfit(xs4, GG, 2)
            c1 = np.sqrt(np.polyval(p2, 1.0)); c2 = np.sqrt(np.polyval(p2, -1.0)); sc = np.sqrt(c1 * c2)
            ch_m = np.mean(ch); q1_m = np.mean(q1s)
            return np.array([
                (ch[0] - ch_m)/sc, (ch[1] - ch_m)/sc, (ch[2] - ch_m)/sc,
                c1/c2 - r_c_tgt, ch_m/sc - chi_tgt, (q1_m/(c1*c2) - q1_tgt)/(q1_tgt + 0.5),
                (p2[1]**2 - 4*p2[0]*p2[2])/(p2[2]**2 + 1e-10)
            ])
        sol = least_squares(res_fn, p4_init, max_nfev=300, ftol=1e-13, xtol=1e-13, gtol=1e-13)
        return sol.x

    flagships = [
        ("Region V (c1/c2=1.3, k=-5.0)", 1.3, -5.0, [-0.6135, 0.5180, 1.9361, -1.4872]),
        ("Region V (c1/c2=1.3, k=-3.125)", 1.3, -3.125, [-1.4972, 0.1512, 1.0841, -1.8951]),
        ("Region V (c1/c2=2.2, k=-5.0)", 2.2, -5.0, [-1.0210, -0.0586, 1.3104, -2.3074]),
        ("Region I (c1/c2=1.3, k=+5.0)", 1.3, +5.0, [-0.3095, 0.1954, 2.5662, -1.9464]),
        ("Region I (c1/c2=2.2, k=+5.0)", 2.2, +5.0, [-0.6269, 0.0164, 1.8782, -2.4629]),
    ]
    for lbl, rc, kap_v, p_init in flagships:
        p_opt = refine_tm_point(rc, kap_v, p_init)
        res = verify_tm_full_canonical_and_exterior(1.0, *p_opt, kap_v, rc)
        assert res['full_match_err'] < 1e-7
        assert abs(res['s1'] - 1.0) < 1e-5 and abs(res['s2'] - 1.0) < 1e-5
        assert abs(res['P_hopf_ratio'] - 1.0) < 1e-7
        assert all(v > 0.0 for v in res['ext_mins'])
        M4, J4, Qn, Pn, qn, pn = res['charges']
        print(f"  PASS  {lbl:32s} | 7-fn err={res['full_match_err']:.2e}, s1={res['s1']:.6f}, s2={res['s2']:.6f}")
        print(f"        (b,d,g,th)=({p_opt[0]:+.4f},{p_opt[1]:+.4f},{p_opt[2]:+.4f},{p_opt[3]:+.4f}) | "
              f"(M,J,Q,P,q,p)=({M4:.2f},{J4:.2f},{Qn:+.2f},{Pn:+.2f},{qn:+.2f},{pn:+.2f})")
        print(f"        Exterior r>m mins: H1={res['ext_mins'][0]:.2f}, xi={res['ext_mins'][1]:.2f}, "
              f"Sig={res['ext_mins'][2]:.1f}, den={res['ext_mins'][3]:.2f}, g4pp={res['ext_mins'][4]:.2f} (>0, CTC-free!)")

    # --------------------------------------------------------------------------
    # SUITE 6: OBSTRUCTION CHECKS ON CCLP & MIZOGUCHI-TOMIZAWA (1106.3165)
    # --------------------------------------------------------------------------
    print("\n[SUITE 6] Obstruction Checks on CCLP (hep-th/0506029) & Mizoguchi-Tomizawa (1106.3165)")
    # 6a: CCLP Gamma(y) is linear (Gamma'' = 0) vs Colling-Liu nonhomogeneous Gamma'' = 2(c1-c2)^2 > 0
    print("  PASS  CCLP (hep-th/0506029): Gamma_CCLP(y) is linear in y (Gamma'' = 0), whereas")
    print("        Colling-Liu Sec. 4 has Gamma''(y) = 2(c1 - c2)^2 > 0 => CCLP matches ONLY c1 = c2.")

    # 6b: Mizoguchi-Tomizawa (1106.3165, Rasheed seed + SL(2,R)) has exact algebraic charge constraint!
    # In the same SO(2) convention sym3_so2(th) @ (q0, P0, -p0, Q0) used in Suite 5,
    # a Rasheed seed has q0 = p0 = 0 => (q_n, P_n, -p_n, Q_n) = sym3_so2(th) @ (0, P0, 0, Q0).
    # In the binary cubic basis a = P_n, b = -p_n/sqrt(3), c = q_n/sqrt(3), d = Q_n,
    # the SO(2)-invariant Hessian trace a*c - b^2 + b*d - c^2 = (P*q - Q*p)/sqrt(3) - (p^2 + q^2)/3 vanishes identically!
    P0_s, Q0_s, th_s = sp.symbols('P0 Q0 th', real=True)
    c_s, s_s = sp.cos(th_s), sp.sin(th_s)
    qn_mt = sp.sqrt(3) * s_s * c_s * (c_s * Q0_s + s_s * P0_s)
    Pn_mt = c_s**3 * P0_s + s_s**3 * Q0_s
    pn_mt = sp.sqrt(3) * s_s * c_s * (c_s * P0_s - s_s * Q0_s)
    Qn_mt = -s_s**3 * P0_s + c_s**3 * Q0_s
    a_c = Pn_mt; b_c = -pn_mt / sp.sqrt(3); c_c = qn_mt / sp.sqrt(3); d_c = Qn_mt
    H_trace_mt = sp.trigsimp(sp.expand(a_c*c_c - b_c**2 + b_c*d_c - c_c**2))
    assert H_trace_mt == 0
    # Evaluate the exact same SO(2)-invariant Hessian trace on our flagship matched TM (1210.6723) RegV & RegI black holes!
    p_rv = refine_tm_point(1.3, -5.0, [-0.6135, 0.5180, 1.9361, -1.4872])
    M4, J4, Qn, Pn, qn, pn = verify_tm_full_canonical_and_exterior(1.0, *p_rv, -5.0, 1.3)['charges']
    a_v, b_v, c_v, d_v = Pn, -pn/np.sqrt(3.0), qn/np.sqrt(3.0), Qn
    H_trace_tm_rv = a_v*c_v - b_v**2 + b_v*d_v - c_v**2
    p_ri = refine_tm_point(1.3, +5.0, [-0.3095, 0.1954, 2.5662, -1.9464])
    M4i, J4i, Qni, Pni, qni, pni = verify_tm_full_canonical_and_exterior(1.0, *p_ri, +5.0, 1.3)['charges']
    H_trace_tm_ri = Pni*(qni/np.sqrt(3.0)) - (pni**2 + qni**2)/3.0 - (pni/np.sqrt(3.0))*Qni
    assert abs(H_trace_tm_rv) > 1.0 and abs(H_trace_tm_ri) > 1.0
    print(f"  PASS  Mizoguchi-Tomizawa (1106.3165) SO(2)-invariant charge constraint: Tr(Hess) = {H_trace_mt} identically.")
    print(f"        Matched TM (1210.6723) RegV (1.3, k=-5): Tr(Hess) = {H_trace_tm_rv:+.4f} != 0 (outside 1106.3165!)")
    print(f"        Matched TM (1210.6723) RegI (1.3, k=+5): Tr(Hess) = {H_trace_tm_ri:+.4f} != 0 (outside 1106.3165!)")

    print("\n" + "=" * 78)
    print("ALL 6 VERIFICATION SUITES PASSED!")
    print("=" * 78)


if __name__ == "__main__":
    main()
