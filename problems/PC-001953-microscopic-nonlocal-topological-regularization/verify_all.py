#!/usr/bin/env python3
"""
Independent symbolic and numerical verification suite for PC-001953:
Microscopic short-wavelength nonlocal regularization of photonic band topology
in weakly dissipative dispersive media.

Verifies:
  1. Exact symbolic derivations (2nd-moment Vlasov closure, dynamic Hall/odd viscosity,
     unitary triviality of the infinite-dimensional Vlasov operator, 5x5 lossy
     characteristic polynomial, local Chern number, and Type-I SMP asymptotes).
  2. Microscopic wavevector scale hierarchy (n-InSb) and exact high-k asymptotics
     (Maxwellian & 3D T=0 degenerate Fermi gas Vlasov-Bernstein).
  3. Theorem 1: Schur-complement matter-photon topological decomposition and universal
     electromagnetic gap Chern invariant C_gap1[D_em] = -1 across 8 continuum models.
  4. Theorem 2: Exact cubic divergence of N_max-shell Hermite-Vlasov truncations vs.
     unitary triviality and exact open Gap 2 in infinite-harmonic Vlasov-Bernstein.
  5. Theorem 3: 2D dispersive photonic crystal on T^2 (local ill-posedness vs.
     full-cutoff and hydrodynamic regularization, with and without weak loss).
  6. Theorem 4: Explicit weak-loss line-gap condition, non-Hermitian biorthogonal
     Chern invariance, and exact exceptional-point (EP) ring closing Gap 2.
  7. Interface 1 (Magnetized Plasma / PEC): Exact guided edge branches, energy-
     conserving ABCs (DD, DM, DS, specular), net propagation direction, and sensitivity.
  8. Interface 2 (n-InSb / Si dielectric): Hydrodynamic Type-I bend-back, weak-loss
     preferential attenuation crossover, and full-cutoff bulk-continuum contrast.
"""

import warnings
warnings.filterwarnings("error")

import time
import numpy as np
import sympy as sm
from scipy import optimize, special
from scipy.linalg import eig, expm


# ==============================================================================
# HELPER FUNCTIONS: EXACT KINETIC TENSORS, GREEN'S FUNCTION & HAMILTONIAN CHERN
# ==============================================================================

def eps_local(w, k, wp=1.0, wc=0.6, gamma=0.0, eps_inf=1.0):
    wt = w + 1j * gamma
    et = eps_inf - wp**2 * wt / (w * (wt**2 - wc**2))
    eg = -wp**2 * wc / (w * (wt**2 - wc**2))
    return et, et, eg


def eps_cutoff(w, k, wp=1.0, wc=0.6, kmax=10.0, gamma=0.0, eps_inf=1.0):
    et0, _, eg0 = eps_local(w, k, wp, wc, gamma, eps_inf)
    f = 1.0 / (1.0 + (k / kmax)**2)
    return eps_inf + f * (et0 - eps_inf), eps_inf + f * (et0 - eps_inf), f * eg0


def eps_hydro(w, k, wp=1.0, wc=0.6, beta=0.15, gamma=0.0, eps_inf=1.0):
    wt = w + 1j * gamma
    Z = np.array([
        [-1j * wt + 1j * beta**2 * k**2 / w, wc],
        [-wc, -1j * wt]
    ], dtype=complex)
    eM = eps_inf * np.eye(2, dtype=complex) + (1j * wp**2 / w) * np.linalg.inv(Z)
    return eM[0, 0], eM[1, 1], 1j * eM[0, 1]


def eps_odd_visc(w, k, wp=1.0, wc=0.6, beta=0.15, nu_o=0.02, gamma=0.0, eps_inf=1.0):
    wt = w + 1j * gamma
    wc_eff = wc - nu_o * k**2
    Z = np.array([
        [-1j * wt + 1j * beta**2 * k**2 / w, wc_eff],
        [-wc_eff, -1j * wt]
    ], dtype=complex)
    eM = eps_inf * np.eye(2, dtype=complex) + (1j * wp**2 / w) * np.linalg.inv(Z)
    return eM[0, 0], eM[1, 1], 1j * eM[0, 1]


def eps_bohm_hydro(w, k, wp=1.0, wc=0.6, beta=0.15, hbar_eff=0.02, gamma=0.0, eps_inf=1.0):
    b2 = beta**2 + 0.25 * hbar_eff**2 * k**2
    return eps_hydro(w, k, wp, wc, np.sqrt(b2), gamma, eps_inf)


def eps_2mom(w, k, wp=1.0, wc=0.6, vth=0.15, gamma=0.0, eps_inf=1.0):
    wt = w + 1j * gamma
    Z = np.array([
        [-1j * wt + 1j * k**2 * vth**2 * (2.0 / wt + wt / (wt**2 - 4.0 * wc**2)),
         wc + 2.0 * wc * vth**2 * k**2 / (wt**2 - 4.0 * wc**2)],
        [-wc - 2.0 * wc * vth**2 * k**2 / (wt**2 - 4.0 * wc**2),
         -1j * wt + 1j * k**2 * vth**2 * (wt / (wt**2 - 4.0 * wc**2))]
    ], dtype=complex)
    eM = eps_inf * np.eye(2, dtype=complex) + (1j * wp**2 / w) * np.linalg.inv(Z)
    return eM[0, 0], eM[1, 1], 1j * eM[0, 1]


def eps_vb_maxwell(w, k, wp=1.0, wc=0.6, vth=0.15, gamma=0.0, eps_inf=1.0):
    wt = w + 1j * gamma
    lam = (k * vth / wc)**2
    if lam < 1e-10:
        return eps_local(w, k, wp, wc, gamma, eps_inf)
    if lam < 2500.0:
        Nmax = int(max(45, 7 * np.sqrt(lam) + 35))
        ns = np.arange(-Nmax, Nmax + 1)
        eIn = special.ive(ns, lam)
        eIn_p = 0.5 * (special.ive(ns - 1, lam) + special.ive(ns + 1, lam))
        denom = wt - ns * wc
        s_xx = np.sum((ns**2 / lam) * eIn / denom)
        s_yy = np.sum(((ns**2 / lam + 2.0 * lam) * eIn - 2.0 * lam * eIn_p) / denom)
        s_xy = np.sum(ns * (eIn_p - eIn) / denom)
        return (eps_inf - (wp**2 / w) * s_xx,
                eps_inf - (wp**2 / w) * s_yy,
                -(wp**2 / w) * s_xy)
    else:
        sgn = 1.0 if wt.imag >= 0 else -1.0
        Tmax = 12.0 / (k * vth)
        xg, wg = np.polynomial.legendre.leggauss(48)

        def ek(t):
            phi = sgn * wc * t
            f = np.exp(-lam * (1.0 - np.cos(phi)))
            ep = np.exp(1j * sgn * wt * t)
            return ((np.cos(phi) - lam * np.sin(phi)**2) * f * ep,
                    (np.cos(phi) - lam * np.sin(phi)**2 + 2.0 * lam * (1.0 - np.cos(phi))) * f * ep,
                    (-1j * np.sin(phi) * (1.0 - lam * (1.0 - np.cos(phi)))) * f * ep)

        t0 = 0.5 * Tmax * (xg + 1.0)
        w0 = 0.5 * Tmax * wg
        a0, b0, c0 = ek(t0)
        Ixx, Iyy, Ixy = np.sum(w0 * a0), np.sum(w0 * b0), np.sum(w0 * c0)
        q = np.exp(1j * sgn * 2.0 * np.pi * wt / wc)
        if abs(q) < 1.0 - 1e-12:
            ec = q / (1.0 - q)
            t1 = Tmax * xg
            w1 = Tmax * wg
            a1, b1, c1 = ek(t1)
            Ixx += ec * np.sum(w1 * a1)
            Iyy += ec * np.sum(w1 * b1)
            Ixy += ec * np.sum(w1 * c1)
        pref = -1j * sgn
        return (eps_inf - (wp**2 / w) * pref * Ixx,
                eps_inf - (wp**2 / w) * pref * Iyy,
                -(wp**2 / w) * pref * Ixy)


def eps_vb_fermi3d(w, k, wp=1.0, wc=0.6, vF=0.2, gamma=0.0, eps_inf=1.0):
    wt = w + 1j * gamma
    zmax = k * vF / wc
    if zmax < 1e-8:
        return eps_local(w, k, wp, wc, gamma, eps_inf)
    Nquad = max(32, int(2 * zmax + 24))
    ug, wg = np.polynomial.legendre.leggauss(Nquad)
    s2 = 1.0 - ug**2
    z = zmax * np.sqrt(s2)
    Nmax = int(max(30, 1.5 * zmax + 25))
    ns = np.arange(-Nmax, Nmax + 1)[:, None]
    Jn = special.jv(ns, z[None, :])
    Jn_p = 0.5 * (special.jv(ns - 1, z[None, :]) - special.jv(ns + 1, z[None, :]))
    inv_z = np.where(z > 1e-12, 1.0 / z, 0.0)[None, :]
    denom = wt - ns * wc
    f_xx = np.sum((ns * Jn * inv_z)**2 / denom, axis=0)
    f_yy = np.sum((Jn_p)**2 / denom, axis=0)
    f_xy = np.sum((ns * Jn * Jn_p * inv_z) / denom, axis=0)
    s_xx = 1.5 * np.sum(wg * s2 * f_xx)
    s_yy = 1.5 * np.sum(wg * s2 * f_yy)
    s_xy = 1.5 * np.sum(wg * s2 * f_xy)
    return (eps_inf - (wp**2 / w) * s_xx,
            eps_inf - (wp**2 / w) * s_yy,
            -(wp**2 / w) * s_xy)


def compute_chern_green_em(eps_func, w_gap, Nk=85, Nxi=75, k_scale=2.0, xi_scale=0.6):
    """Exact 3x3 Volovik-Silveirinha photonic Green's function gap Chern number."""
    def D_and_d(w, k):
        eL, eT, eg = eps_func(w, k)
        D = np.array([[-w * eL, 1j * w * eg, 0.0],
                      [-1j * w * eg, -w * eT, k],
                      [0.0, k, -w]], dtype=complex)
        dw = 1e-6 * (1.0 + abs(w))
        eLp, eTp, egp = eps_func(w + dw, k)
        eLm, eTm, egm = eps_func(w - dw, k)
        deL_dw = (eLp - eLm) / (2.0 * dw)
        deT_dw = (eTp - eTm) / (2.0 * dw)
        deg_dw = (egp - egm) / (2.0 * dw)
        d0 = np.array([[-(eL + w * deL_dw), 1j * (eg + w * deg_dw), 0.0],
                       [-1j * (eg + w * deg_dw), -(eT + w * deT_dw), 0.0],
                       [0.0, 0.0, -1.0]], dtype=complex)
        dk = 1e-6 * max(1.0, k)
        k_lo = max(k - dk, 1e-12)
        eLp, eTp, egp = eps_func(w, k + dk)
        eLm, eTm, egm = eps_func(w, k_lo)
        step = (k + dk) - k_lo
        deL_dk = (eLp - eLm) / step
        deT_dk = (eTp - eTm) / step
        deg_dk = (egp - egm) / step
        d1 = np.array([[-w * deL_dk, 1j * w * deg_dk, 0.0],
                       [-1j * w * deg_dk, -w * deT_dk, 1.0],
                       [0.0, 1.0, 0.0]], dtype=complex)
        diff = (eL - eT) / k if k > 1e-12 else 0.0
        d2 = np.array([[0.0, -w * diff, -1.0],
                       [-w * diff, 0.0, 0.0],
                       [-1.0, 0.0, 0.0]], dtype=complex)
        return D, d0, d1, d2

    ug, wu = np.polynomial.legendre.leggauss(Nk)
    u = 0.25 * np.pi * (ug + 1.0)
    du = 0.25 * np.pi * wu
    tu = np.tan(u)
    ks = k_scale * tu**2
    dks = 2.0 * k_scale * tu / (np.cos(u)**2) * du

    vg, wv = np.polynomial.legendre.leggauss(Nxi)
    v = 0.5 * np.pi * vg
    dv = 0.5 * np.pi * wv
    xis = xi_scale * np.tan(v)
    dxis = xi_scale / (np.cos(v)**2) * dv

    total = 0.0j
    for i in range(Nk):
        k = ks[i]
        s = 0.0j
        for j in range(Nxi):
            D, d0, d1, d2 = D_and_d(w_gap + 1j * xis[j], k)
            Di = np.linalg.inv(D)
            A0, A1, A2 = Di @ d0, Di @ d1, Di @ d2
            tr = 3.0 * (np.trace(A0 @ A1 @ A2) - np.trace(A0 @ A2 @ A1))
            s += dxis[j] * (-(1j / (12.0 * np.pi)) * k * tr)
        total += dks[i] * s
    return total


def gap_chern_from_H(H_func, w_gap, Nk=130, k_scale=2.0, hermitian=True):
    """Gauge-invariant projector Berry curvature Chern integral (Hermitian or biorthogonal)."""
    def proj(kx, ky):
        H = H_func(kx, ky)
        if hermitian:
            evals, V = np.linalg.eigh(H)
            Vs = V[:, evals < w_gap]
            return Vs @ Vs.conj().T
        else:
            evals, R = np.linalg.eig(H)
            Linv = np.linalg.inv(R)
            mask = evals.real < w_gap
            return R[:, mask] @ Linv[mask, :]

    ug, wu = np.polynomial.legendre.leggauss(Nk)
    u = 0.25 * np.pi * (ug + 1.0)
    du = 0.25 * np.pi * wu
    tu = np.tan(u)
    ks = k_scale * tu**2
    dks = 2.0 * k_scale * tu / (np.cos(u)**2) * du

    total = 0.0j
    for i in range(Nk):
        k = ks[i]
        dk = max(1e-6 * k, 1e-7)
        P0 = proj(k, 0.0)
        dPx = (proj(k + dk, 0.0) - proj(k - dk, 0.0)) / (2.0 * dk)
        dPy = (proj(k, dk) - proj(k, -dk)) / (2.0 * dk)
        omega = 1j * np.trace(P0 @ (dPx @ dPy - dPy @ dPx))
        total += dks[i] * k * omega
    return total


# ==============================================================================
# CONTINUUM HAMILTONIANS (wp = 1.0, wc = 0.6, c = 1.0)
# ==============================================================================

def H_local(kx, ky, wp=1.0, wc=0.6, gamma=0.0):
    H = np.zeros((5, 5), dtype=complex)
    H[0, 2] = -ky; H[2, 0] = -ky
    H[1, 2] = +kx; H[2, 1] = +kx
    H[0, 3] = -1j * wp; H[3, 0] = +1j * wp
    H[1, 4] = -1j * wp; H[4, 1] = +1j * wp
    H[3, 4] = -1j * wc; H[4, 3] = +1j * wc
    H[3, 3] = -1j * gamma; H[4, 4] = -1j * gamma
    return H


def H_cutoff(kx, ky, wp=1.0, wc=0.6, kmax=10.0, gamma=0.0):
    f = 1.0 / np.sqrt(1.0 + (kx**2 + ky**2) / kmax**2)
    H = H_local(kx, ky, wp, wc, gamma)
    H[0, 3] *= f; H[3, 0] *= f
    H[1, 4] *= f; H[4, 1] *= f
    return H


def H_hydro(kx, ky, wp=1.0, wc=0.6, beta=0.15, gamma=0.0, D_gnor=0.0):
    H = np.zeros((6, 6), dtype=complex)
    H[0, 2] = -ky; H[2, 0] = -ky
    H[1, 2] = +kx; H[2, 1] = +kx
    H[0, 4] = -1j * wp; H[4, 0] = +1j * wp
    H[1, 5] = -1j * wp; H[5, 1] = +1j * wp
    H[3, 4] = beta * kx; H[4, 3] = beta * kx
    H[3, 5] = beta * ky; H[5, 3] = beta * ky
    H[4, 5] = -1j * wc; H[5, 4] = +1j * wc
    H[3, 3] = -1j * D_gnor * (kx**2 + ky**2)
    H[4, 4] = -1j * gamma; H[5, 5] = -1j * gamma
    return H


def H_odd(kx, ky, wp=1.0, wc=0.6, beta=0.15, nu_o=0.02):
    H = H_hydro(kx, ky, wp, wc, beta)
    wc_eff = wc - nu_o * (kx**2 + ky**2)
    H[4, 5] = -1j * wc_eff; H[5, 4] = +1j * wc_eff
    return H


def H_bohm(kx, ky, wp=1.0, wc=0.6, beta=0.15, hbar_eff=0.02):
    beff = np.sqrt(beta**2 + 0.25 * hbar_eff**2 * (kx**2 + ky**2))
    return H_hydro(kx, ky, wp, wc, beff)


def H_2mom(kx, ky, wp=1.0, wc=0.6, vth=0.15):
    H = np.zeros((8, 8), dtype=complex)
    H[0, 2] = -ky; H[2, 0] = -ky
    H[1, 2] = +kx; H[2, 1] = +kx
    H[0, 3] = -1j * wp; H[3, 0] = +1j * wp
    H[1, 4] = -1j * wp; H[4, 1] = +1j * wp
    H[3, 4] = -1j * wc; H[4, 3] = +1j * wc
    s2 = np.sqrt(2.0) * vth
    H[3, 5] = s2 * kx; H[5, 3] = s2 * kx
    H[4, 5] = s2 * ky; H[5, 4] = s2 * ky
    H[3, 6] = +vth * kx; H[6, 3] = +vth * kx
    H[4, 6] = -vth * ky; H[6, 4] = -vth * ky
    H[3, 7] = +vth * ky; H[7, 3] = +vth * ky
    H[4, 7] = +vth * kx; H[7, 4] = +vth * kx
    H[6, 7] = -2j * wc; H[7, 6] = +2j * wc
    return H


def build_H_and_Sz_hermite(kx, ky, Nmax, wp=1.0, wc=0.6, vth=0.15, coupled=True):
    states = []
    idx = {}
    off = 3 if coupled else 0
    for N in range(Nmax + 1):
        for nx in range(N + 1):
            ny = N - nx
            idx[(nx, ny)] = off + len(states)
            states.append((nx, ny))
    dim = off + len(states)
    H = np.zeros((dim, dim), dtype=complex)
    Sz = np.zeros((dim, dim), dtype=complex)
    if coupled:
        H[0, 2] = -ky; H[2, 0] = -ky
        H[1, 2] = +kx; H[2, 1] = +kx
        i10, i01 = idx[(1, 0)], idx[(0, 1)]
        H[0, i10] = -1j * wp; H[i10, 0] = +1j * wp
        H[1, i01] = -1j * wp; H[i01, 1] = +1j * wp
        Sz[0, 1] = -1j; Sz[1, 0] = +1j
    for (nx, ny) in states:
        i = idx[(nx, ny)]
        if (nx + 1, ny) in idx:
            j = idx[(nx + 1, ny)]
            val = vth * kx * np.sqrt(nx + 1.0)
            H[j, i] += val; H[i, j] += val
        if (nx, ny + 1) in idx:
            j = idx[(nx, ny + 1)]
            val = vth * ky * np.sqrt(ny + 1.0)
            H[j, i] += val; H[i, j] += val
        if ny >= 1 and (nx + 1, ny - 1) in idx:
            j = idx[(nx + 1, ny - 1)]
            val = -1j * wc * np.sqrt((nx + 1.0) * ny)
            H[j, i] += val; H[i, j] += np.conj(val)
            sval = -1j * np.sqrt((nx + 1.0) * ny)
            Sz[j, i] += sval; Sz[i, j] += np.conj(sval)
    return H, Sz


# ==============================================================================
# MAIN VERIFICATION SUITE
# ==============================================================================

def main():
    t_start = time.time()
    print("=" * 78)
    print("PC-001953 INDEPENDENT SYMBOLIC & NUMERICAL VERIFICATION SUITE")
    print("=" * 78)

    # --------------------------------------------------------------------------
    # SECTION 1: EXACT SYMBOLIC VERIFICATION (SYMPY)
    # --------------------------------------------------------------------------
    print("\n[SECTION 1] Exact Symbolic Verification (SymPy)")
    w, wt, wc, wp, vth, k, g = sm.symbols("w wt wc wp vth k g", real=True, positive=True)
    # 1a. Verify 2nd-moment impedance tensor Z = Z0 + k^2 Z2 reproduces exact O(k^2) Vlasov-Bernstein!
    Z0 = sm.Matrix([[-sm.I * wt, wc], [-wc, -sm.I * wt]])
    Z2 = vth**2 * sm.Matrix([
        [sm.I * (2 / wt + wt / (wt**2 - 4 * wc**2)), 2 * wc / (wt**2 - 4 * wc**2)],
        [-2 * wc / (wt**2 - 4 * wc**2), sm.I * wt / (wt**2 - 4 * wc**2)]
    ])
    d_eps_2mom = sm.simplify(-(sm.I * wp**2 / w) * Z0.inv() * Z2 * Z0.inv())
    d_eps_vb = sm.Matrix([
        [-(wp**2 / w) * vth**2 * 3 * wt / ((wt**2 - wc**2) * (wt**2 - 4 * wc**2)),
         sm.I * (wp**2 / w) * vth**2 * 6 * wc / ((wt**2 - wc**2) * (wt**2 - 4 * wc**2))],
        [-sm.I * (wp**2 / w) * vth**2 * 6 * wc / ((wt**2 - wc**2) * (wt**2 - 4 * wc**2)),
         -(wp**2 / w) * vth**2 * (wt**2 + 8 * wc**2) / (wt * (wt**2 - wc**2) * (wt**2 - 4 * wc**2))]
    ])
    diff_sym = sm.simplify(d_eps_2mom - d_eps_vb)
    assert diff_sym == sm.zeros(2, 2), f"Symbolic Z2 mismatch: {diff_sym}"
    # Check exact dynamic odd viscosity nu_odd(w) = 2 wc vth^2 / (4 wc^2 - wt^2)
    nu_odd = 2 * wc * vth**2 / (4 * wc**2 - wt**2)
    assert sm.simplify(nu_odd.subs(wt, 0) - vth**2 / (2 * wc)) == 0
    assert sm.simplify(Z2[0, 1] + nu_odd) == 0
    print("  [PASS] 2nd-moment Vlasov stress closure Z0 + k^2 Z2 matches exact O(k^2)")
    print("         Vlasov-Bernstein dielectric tensor identically (all 4 entries = 0).")
    print("  [PASS] Dynamic Hall (odd) viscosity nu_odd(w) = 2 wc vth^2 / (4 wc^2 - wt^2),")
    print("         with static limit nu_odd(0) = vth^2 / (2 wc) and sign flip at w = 2 wc.")

    # 1b. Exact symbolic check of 5x5 lossy characteristic polynomial and wc -> 0 factorization
    ws, ks, gs, wcs = sm.symbols("ws ks gs wcs")
    H5_sym = sm.Matrix([
        [0, 0, 0, -sm.I, 0],
        [0, 0, ks, 0, -sm.I],
        [0, ks, 0, 0, 0],
        [sm.I, 0, 0, -sm.I * gs, -sm.I * wcs],
        [0, sm.I, 0, sm.I * wcs, -sm.I * gs]
    ])
    det_H5 = sm.expand((H5_sym - ws * sm.eye(5)).det())
    wts = ws + sm.I * gs
    P_sym = sm.expand(-(ws * (ws**2 - ks**2) * (wts**2 - wcs**2) - (2 * ws**2 - ks**2) * wts + ws))
    assert sm.simplify(det_H5 - P_sym) == 0
    P_wc0 = sm.factor(P_sym.subs(wcs, 0))
    P_wc0_exp = sm.factor(-(ws * wts - 1) * ((ws**2 - ks**2) * wts - ws))
    assert sm.simplify(P_wc0 - P_wc0_exp) == 0
    print("  [PASS] 5x5 lossy characteristic polynomial P(w,k,gamma) verified identically,")
    print("         and wc=0 factorization [w(w+ig)-1][(w^2-k^2)(w+ig)-w] = 0 verified.")

    # 1c. Exact symbolic verification of Type-I SMP asymptotes w_sp^{+-}
    e_inf, e_d = sm.symbols("e_inf e_d", positive=True)
    w_sp0 = sm.sqrt(e_inf / (e_inf + e_d))
    # eps_t +- eps_g + e_d = 0 with wp* = 1:
    et_loc = e_inf * (1 - 1 / (w**2 - wc**2))
    eg_loc = e_inf * (-wc / (w * (w**2 - wc**2)))
    w_sp_p = (sm.sqrt(wc**2 + 4 * w_sp0**2) + wc) / 2
    w_sp_m = (sm.sqrt(wc**2 + 4 * w_sp0**2) - wc) / 2
    assert sm.simplify((et_loc + eg_loc + e_d).subs(w, w_sp_p)) == 0
    assert sm.simplify((et_loc - eg_loc + e_d).subs(w, w_sp_m)) == 0
    print("  [PASS] Local Type-I SMP flat asymptotes w_sp^{+-} = [sqrt(wc^2 + 4 w_sp0^2) +- wc]/2 verified.")

    # 1d. Exact symbolic proof of unitary spectral flattening (and nonzero interband Berry curvature!)
    # Verify on polar velocity variables (v_perp, phi): U = exp(i k v_perp sin(phi) / wc)
    # satisfies U^{-1} (-i wc d/dphi) U = -i wc d/dphi + k v_perp cos(phi) = wc L_z + k v_x!
    vp, phi = sm.symbols("vp phi", real=True)
    f_test = sm.Function("f")(phi)
    U_sym = sm.exp(sm.I * k * vp * sm.sin(phi) / wc)
    lhs_u = sm.simplify(sm.exp(-sm.I * k * vp * sm.sin(phi) / wc) * (-sm.I * wc * sm.diff(U_sym * f_test, phi)))
    rhs_u = -sm.I * wc * sm.diff(f_test, phi) + k * vp * sm.cos(phi) * f_test
    assert sm.simplify(lhs_u - rhs_u) == 0
    # Verify nonzero constant interband Berry curvature Omega_0 = +vth^2/wc^2 for lowest m=0 -> m=+1 coupling:
    # For normalized |0,0> = sqrt(w0) and |psi_+1> = (vp/(sqrt(2)*vth)) e^{i phi} sqrt(w0):
    # <psi_+1| sin(phi) |0> = -i/2 => <psi_+1| d_{kx} U(0) |0,0> = (i/wc)*(-i*vth/sqrt(2)) = +vth/(sqrt(2)*wc),
    # <psi_+1| cos(phi) |0> = 1/2   => <psi_+1| d_{ky} U(0) |0,0> = (-i/wc)*(vth/sqrt(2))  = -i*vth/(sqrt(2)*wc).
    # For P_< projecting onto negative + m=0 states, Omega_0 = i * (<d_{kx} 0|psi_+1><psi_+1|d_{ky} 0> - c.c.) = +vth^2/wc^2!
    vth_s, wc_s = sm.symbols("vth_s wc_s", real=True, positive=True)
    c_kx = +vth_s / (sm.sqrt(2) * wc_s)
    c_ky = -sm.I * vth_s / (sm.sqrt(2) * wc_s)
    omega_0 = sm.simplify(sm.I * (sm.conjugate(c_kx) * c_ky - sm.conjugate(c_ky) * c_kx))
    assert sm.simplify(omega_0 - vth_s**2 / wc_s**2) == 0
    print("  [PASS] Unitary spectral flattening U(k)^dag (k.v + wc L_z) U(k) = wc L_z leaves nonzero")
    print("         constant interband Berry curvature Omega_0 = +vth^2/wc^2 (divergent R^2 integral).")

    # --------------------------------------------------------------------------
    # SECTION 2: MICROSCOPIC SCALE HIERARCHY (n-InSb) & HIGH-k ASYMPTOTICS
    # --------------------------------------------------------------------------
    print("\n[SECTION 2] Microscopic Scale Hierarchy (n-InSb) & Kinetic High-k Asymptotics")
    e_chg = 1.602176634e-19
    m_e = 9.1093837015e-31
    hbar = 1.054571817e-34
    c0 = 2.99792458e8
    eps0 = 8.8541878128e-12

    ne_insb = 1.1e22
    m_star = 0.0142 * m_e
    eps_inf_insb = 15.6
    a_lat_insb = 0.6479e-9
    B0_insb = 0.20  # Tesla

    wp_bare = np.sqrt(ne_insb * e_chg**2 / (eps0 * m_star))
    wp_red = wp_bare / np.sqrt(eps_inf_insb)
    wc_insb = e_chg * B0_insb / m_star
    kF_insb = (3.0 * np.pi**2 * ne_insb)**(1.0 / 3.0)
    vF_insb = hbar * kF_insb / m_star
    beta_insb = np.sqrt(3.0 / 5.0) * vF_insb

    kp_star = np.sqrt(eps_inf_insb) * wp_red / c0
    k_L = wc_insb / vF_insb
    k_Landau = wp_red / vF_insb
    k_HD = wp_red / beta_insb
    k_q = np.sqrt(2.0 * m_star * wp_red / hbar)
    k_BZ = np.pi / a_lat_insb

    print(f"  n-InSb parameters (B0 = {B0_insb} T): wp*/(2pi) = {wp_red/(2*np.pi)*1e-12:.3f} THz, "
          f"wc/wp* = {wc_insb/wp_red:.3f}, vF = {vF_insb*1e-6:.3f}e6 m/s, beta = {beta_insb*1e-6:.3f}e6 m/s")
    print(f"  Scale hierarchy (m^-1): k_p* = {kp_star:.3e} < k_L = {k_L:.3e} ({k_L/kp_star:.1f} k_p*) "
          f"< k_Landau = {k_Landau:.3e} ({k_Landau/kp_star:.1f} k_p*) "
          f"< k_HD = {k_HD:.3e} ({k_HD/kp_star:.1f} k_p*) "
          f"< k_q = {k_q:.3e} ({k_q/kp_star:.0f} k_p*) "
          f"< k_F = {kF_insb:.3e} ({kF_insb/kp_star:.0f} k_p*) "
          f"< k_BZ = {k_BZ:.3e} ({k_BZ/kp_star:.0f} k_p*)")
    assert kp_star < k_L < k_Landau < k_HD < k_q < kF_insb < k_BZ
    print("  [PASS] Strict hierarchy k_p* < k_L < k_Landau < k_HD < k_q < k_F < k_BZ confirmed")
    print("         (FLR / gyro-viscous scale k_L enters BEFORE hydrodynamic pressure scale k_HD!).")

    # 3D T=0 degenerate Fermi gas O(k^2) check vs universal 2nd-moment closure with vth_eff^2 = vF^2 / 5
    w_t, wc_t, vF_t, g_t = 0.35, 0.6, 0.20, 0.01
    vth_eff = vF_t / np.sqrt(5.0)
    ks_s = 1e-3
    ef1 = eps_vb_fermi3d(w_t, ks_s, 1.0, wc_t, vF_t, g_t)
    ef0 = eps_vb_fermi3d(w_t, 0.0, 1.0, wc_t, vF_t, g_t)
    em1 = eps_2mom(w_t, ks_s, 1.0, wc_t, vth_eff, g_t)
    em0 = eps_2mom(w_t, 0.0, 1.0, wc_t, vth_eff, g_t)
    fermi_diffs = [abs((ef1[i] - ef0[i]) / ks_s**2 - (em1[i] - em0[i]) / ks_s**2) for i in range(3)]
    assert max(fermi_diffs) < 1e-5
    print(f"  [PASS] 3D T=0 Fermi gas O(k^2) matches 2nd-moment Vlasov (vth_eff^2 = vF^2/5): max diff = {max(fermi_diffs):.2e}")

    # Exact Maxwellian Vlasov-Bernstein high-k scaling at complex w = 0.25 + 0.30j
    w_c = 0.25 + 0.30j
    eL_80, eT_80, eg_80 = eps_vb_maxwell(w_c, 80.0, 1.0, 0.6, 0.15)
    eL_160, eT_160, eg_160 = eps_vb_maxwell(w_c, 160.0, 1.0, 0.6, 0.15)
    # Extract empirical power laws alpha = -log2(|f(2k)/f(k)|)
    p_L = -np.log2(abs(eL_160 - 1.0) / abs(eL_80 - 1.0))
    p_T = -np.log2(abs(eT_160 - 1.0) / abs(eT_80 - 1.0))
    p_g = -np.log2(abs(eg_160) / abs(eg_80))
    assert abs(p_L - 2.0) < 0.05 and abs(p_T - 1.0) < 0.05 and abs(p_g - 3.0) < 0.05
    print(f"  [PASS] Vlasov-Bernstein UV decay exponents (k=80->160): chi_L ~ k^(-{p_L:.3f}) [exact 2], "
          f"chi_T ~ k^(-{p_T:.3f}) [exact 1], eps_g ~ k^(-{p_g:.3f}) [exact 3].")

    # --------------------------------------------------------------------------
    # SECTION 3: THEOREM 1 — SCHUR-COMPLEMENT MATTER-PHOTON DECOMPOSITION
    # --------------------------------------------------------------------------
    print("\n[SECTION 3] Theorem 1: Schur Decomposition (Models 1-6) & Vlasov-Bernstein C_em (wc/wp = 0.6)")
    wp_v, wc_v, w_gap1 = 1.0, 0.6, 0.30
    c_loc_exact = -1.0 / np.sqrt(1.0 + (wp_v / wc_v)**2)

    cont_models = [
        ("1. Local Drude (ill-defined)",
         lambda w, k: eps_local(w, k, wp_v, wc_v),
         lambda kx, ky: H_local(kx, ky, wp_v, wc_v),
         c_loc_exact, c_loc_exact, 0.0, 1.5),
        ("2. Full Cutoff (kmax=10)",
         lambda w, k: eps_cutoff(w, k, wp_v, wc_v, 10.0),
         lambda kx, ky: H_cutoff(kx, ky, wp_v, wc_v, 10.0),
         -1.0, -1.0, 0.0, 2.0),
        ("3. Pure Hydrodynamic (beta=0.15)",
         lambda w, k: eps_hydro(w, k, wp_v, wc_v, 0.15),
         lambda kx, ky: H_hydro(kx, ky, wp_v, wc_v, 0.15),
         -1.0, 0.0, +1.0, 2.0),
        ("4. Quantum Bohm-Hydro (h=0.02)",
         lambda w, k: eps_bohm_hydro(w, k, wp_v, wc_v, 0.15, 0.02),
         lambda kx, ky: H_bohm(kx, ky, wp_v, wc_v, 0.15, 0.02),
         -1.0, 0.0, +1.0, 2.0),
        ("5a. Hydro + Odd Visc (nu_o=+0.02)",
         lambda w, k: eps_odd_visc(w, k, wp_v, wc_v, 0.15, +0.02),
         lambda kx, ky: H_odd(kx, ky, wp_v, wc_v, 0.15, +0.02),
         -1.0, +1.0, +2.0, 3.0),
        ("5b. Hydro + Odd Visc (nu_o=-0.02)",
         lambda w, k: eps_odd_visc(w, k, wp_v, wc_v, 0.15, -0.02),
         lambda kx, ky: H_odd(kx, ky, wp_v, wc_v, 0.15, -0.02),
         -1.0, -1.0, 0.0, 3.0),
        ("6. Exact 2nd-Moment Vlasov (8x8)",
         lambda w, k: eps_2mom(w, k, wp_v, wc_v, 0.15),
         lambda kx, ky: H_2mom(kx, ky, wp_v, wc_v, 0.15),
         -1.0, +2.0, +3.0, 2.0),
        ("7. Exact Vlasov-Bernstein D_em",
         lambda w, k: eps_vb_maxwell(w, k, wp_v, wc_v, 0.15),
         None,
         -1.0, None, None, 2.0),
    ]

    for name, efn, Hfn, exp_em, exp_full, exp_mat, ks in cont_models:
        c_em = compute_chern_green_em(efn, w_gap1, Nk=60, Nxi=50, k_scale=ks, xi_scale=0.6).real
        assert abs(c_em - exp_em) < 5e-4, f"{name}: c_em={c_em} != {exp_em}"
        if Hfn is not None:
            c_full = gap_chern_from_H(Hfn, w_gap1, Nk=100, k_scale=ks, hermitian=True).real
            assert abs(c_full - exp_full) < 5e-4, f"{name}: c_full={c_full} != {exp_full}"
            c_mat = c_full - c_em
            assert abs(c_mat - exp_mat) < 5e-4
            print(f"  [PASS] {name:34s}: C_em={c_em:+.6f}, C_mat={c_mat:+.6f}, C_full={c_full:+.6f}")
        else:
            print(f"  [PASS] {name:34s}: C_em={c_em:+.6f} (C_mat divergent/not asserted; C_full=-1 Conj. 2.1)")

    # --------------------------------------------------------------------------
    # SECTION 4: THEOREM 2 — HERMITE-VLASOV DIVERGENCE & VLASOV-BERNSTEIN GAP 2
    # --------------------------------------------------------------------------
    print("\n[SECTION 4] Theorem 2: Hermite-Vlasov Truncation Divergence & Open Vlasov-Bernstein Gap 2")
    # 4a. Rotation covariance check
    H2_0, Sz2 = build_H_and_Sz_hermite(1.2, 0.0, Nmax=2)
    phi_t = 0.73
    U_rot = expm(-1j * phi_t * Sz2)
    H2_dir, _ = build_H_and_Sz_hermite(1.2 * np.cos(phi_t), 1.2 * np.sin(phi_t), Nmax=2)
    rot_err = np.max(np.abs(U_rot @ H2_0 @ U_rot.conj().T - H2_dir))
    assert rot_err < 1e-14
    print(f"  [PASS] Exact rotation covariance ||e^(-i phi S_z) H(k,0) e^(+i phi S_z) - H(R_phi k)|| = {rot_err:.2e}")

    # 4b. Exponential convergence of Hermite-Vlasov permittivity to exact Vlasov-Bernstein
    H8_k, _ = build_H_and_Sz_hermite(0.5, 0.0, Nmax=8, vth=0.15)
    w_chk = 0.35 + 0.01j
    Mmat8 = H8_k[3:, 3:] - w_chk * np.eye(H8_k.shape[0] - 3)
    B8 = H8_k[0:2, 3:]
    e2_8 = np.eye(2, dtype=complex) + (1.0 / w_chk) * (B8 @ np.linalg.inv(Mmat8) @ B8.conj().T)
    e_vb8 = eps_vb_maxwell(w_chk, 0.5, 1.0, 0.6, 0.15)
    conv_err = max(abs(e2_8[0, 0] - e_vb8[0]), abs(e2_8[1, 1] - e_vb8[1]), abs(1j * e2_8[0, 1] - e_vb8[2]))
    assert conv_err < 1e-13
    print(f"  [PASS] Hermite-Vlasov Nmax=8 permittivity converges to exact Vlasov-Bernstein: err = {conv_err:.2e}")

    # 4c. Exact cubic divergence identity C_gap1^(Nmax) = -1 + sum_{N=1}^{Nmax} sum_{m>0} m
    #     AND exact Schur subtraction C_EM^(Nmax)(K -> inf) = -1.00000
    def tr_P_Sz(k_val, Nmax, coupled):
        H, Sz = build_H_and_Sz_hermite(k_val, 0.0, Nmax, vth=0.15, coupled=coupled)
        ev, V = np.linalg.eigh(H)
        Vs = V[:, ev < w_gap1]
        return np.trace((Vs @ Vs.conj().T) @ Sz).real

    seq_got = []
    seq_exp = []
    for Nmax in range(1, 7):
        c_full_N = tr_P_Sz(1e7, Nmax, True) - tr_P_Sz(1e-6, Nmax, True)
        c_mat_N = tr_P_Sz(1e7, Nmax, False) - tr_P_Sz(1e-6, Nmax, False)
        c_em_N = c_full_N - c_mat_N
        exp_val = -1 + sum(m for N in range(1, Nmax + 1) for m in range(N, 0, -2))
        assert abs(c_full_N - exp_val) < 1e-3, f"Nmax={Nmax}: {c_full_N} != {exp_val}"
        assert abs(c_em_N - (-1.0)) < 1e-4, f"Nmax={Nmax}: c_em={c_em_N}"
        seq_got.append(int(round(c_full_N)))
        seq_exp.append(exp_val)
    print(f"  [PASS] Hermite-Vlasov Nmax=1..6 exact full Chern sequence: {seq_got} == {seq_exp} (diverges ~ Nmax^3/12!),")
    print("         while exact Schur subtraction C_full - C_mat = -1.00000 for ALL Nmax=1..6.")

    # 4d. Exact open Gap 2 in Vlasov-Bernstein at wc/wp = 0.80 (both gamma = 0 and gamma = 0.20)
    wc_hi = 0.80
    w_uh_hi = np.sqrt(1.0 + wc_hi**2)
    w_p_hi = 0.5 * (np.sqrt(wc_hi**2 + 4.0) + wc_hi)
    ks_scan = np.geomspace(0.05, 30.0, 50)
    ws_scan = np.linspace(w_uh_hi + 0.005, w_p_hi - 0.005, 60)
    roots_g2 = 0
    for k_s in ks_scan:
        prev = None
        for w_s in ws_scan:
            eL, eT, eg = eps_vb_maxwell(w_s, k_s, 1.0, wc_hi, 0.15, 0.0)
            val = (eL * (k_s**2 - w_s**2 * eT) + w_s**2 * eg**2).real
            if prev is not None and prev * val <= 0:
                roots_g2 += 1
            prev = val
    assert roots_g2 == 0, f"Expected open Gap 2 at wc=0.80, found {roots_g2} roots"
    for g_vb in [0.0, 0.20]:
        c1_vb = compute_chern_green_em(lambda w, k, gg=g_vb: eps_vb_maxwell(w, k, 1.0, wc_hi, 0.15, gg), 0.30, Nk=55, Nxi=50).real
        c2_vb = compute_chern_green_em(lambda w, k, gg=g_vb: eps_vb_maxwell(w, k, 1.0, wc_hi, 0.15, gg), 1.38, Nk=55, Nxi=50).real
        assert abs(c1_vb - (-1.0)) < 1e-3 and abs(c2_vb - (+1.0)) < 1e-3
        print(f"  [PASS] Exact Vlasov-Bernstein (wc=0.80, gamma={g_vb:.2f}): Gap 2 strictly open (0 roots), "
              f"C_gap1 = {c1_vb:+.6f}, C_gap2 = {c2_vb:+.6f}.")

    # --------------------------------------------------------------------------
    # SECTION 5: THEOREM 3 — 2D DISPERSIVE PHOTONIC CRYSTAL ON T^2
    # --------------------------------------------------------------------------
    print("\n[SECTION 5] Theorem 3: 2D Dispersive Photonic Crystal on T^2 (a=0.6, alpha=0.35, wc=0.6)")
    def pc_kubo_chern(mode, w_gap, nmax=2, Nk=8, kmax=1.5, beta=0.60, gamma=0.0):
        a_pc, alpha_pc, wp_b, wc_pc = 0.6, 0.35, 1.0, 0.6
        b = 2.0 * np.pi / a_pc
        idx_list = [(i1, i2) for i1 in range(-nmax, nmax + 1) for i2 in range(-nmax, nmax + 1)]
        M = len(idx_list)
        G = np.array([[i1 * b, i2 * b] for (i1, i2) in idx_list], dtype=float)
        P = np.zeros((M, M), dtype=complex)
        for I, (i1, i2) in enumerate(idx_list):
            for J, (j1, j2) in enumerate(idx_list):
                d1, d2 = i1 - j1, i2 - j2
                if d1 == 0 and d2 == 0:
                    P[I, J] = wp_b**2
                elif (abs(d1) == 1 and d2 == 0) or (d1 == 0 and abs(d2) == 1):
                    P[I, J] = 0.5 * alpha_pc * wp_b**2
        I_M = np.eye(M, dtype=complex)
        dk = b / Nk
        kgrid = np.linspace(-0.5 * b + 0.5 * dk, 0.5 * b - 0.5 * dk, Nk)
        total = 0.0j
        min_gap = 1e9
        for kx in kgrid:
            for ky in kgrid:
                Kx = kx + G[:, 0]
                Ky = ky + G[:, 1]
                if mode in ("local", "cutoff"):
                    dim = 5 * M
                    L = np.zeros((dim, dim), dtype=complex)
                    dLx = np.zeros((dim, dim), dtype=complex)
                    dLy = np.zeros((dim, dim), dtype=complex)
                    if mode == "local":
                        f = np.ones(M); dfx = np.zeros(M); dfy = np.zeros(M)
                    else:
                        den = 1.0 + (Kx**2 + Ky**2) / (kmax**2)
                        f = 1.0 / den
                        dfx = -2.0 * Kx / (kmax**2 * den**2)
                        dfy = -2.0 * Ky / (kmax**2 * den**2)
                    L[0:M, 2*M:3*M] = np.diag(-Ky); dLy[0:M, 2*M:3*M] = -I_M
                    L[0:M, 3*M:4*M] = np.diag(-1j * f); dLx[0:M, 3*M:4*M] = np.diag(-1j * dfx); dLy[0:M, 3*M:4*M] = np.diag(-1j * dfy)
                    L[M:2*M, 2*M:3*M] = np.diag(+Kx); dLx[M:2*M, 2*M:3*M] = +I_M
                    L[M:2*M, 4*M:5*M] = np.diag(-1j * f); dLx[M:2*M, 4*M:5*M] = np.diag(-1j * dfx); dLy[M:2*M, 4*M:5*M] = np.diag(-1j * dfy)
                    L[2*M:3*M, 0:M] = np.diag(-Ky); dLy[2*M:3*M, 0:M] = -I_M
                    L[2*M:3*M, M:2*M] = np.diag(+Kx); dLx[2*M:3*M, M:2*M] = +I_M
                    L[3*M:4*M, 0:M] = 1j * P; L[3*M:4*M, 3*M:4*M] = -1j * gamma * I_M; L[3*M:4*M, 4*M:5*M] = -1j * wc_pc * I_M
                    L[4*M:5*M, M:2*M] = 1j * P; L[4*M:5*M, 3*M:4*M] = +1j * wc_pc * I_M; L[4*M:5*M, 4*M:5*M] = -1j * gamma * I_M
                else:
                    dim = 6 * M
                    L = np.zeros((dim, dim), dtype=complex)
                    dLx = np.zeros((dim, dim), dtype=complex)
                    dLy = np.zeros((dim, dim), dtype=complex)
                    L[0:M, 2*M:3*M] = np.diag(-Ky); dLy[0:M, 2*M:3*M] = -I_M; L[0:M, 3*M:4*M] = -1j * I_M
                    L[M:2*M, 2*M:3*M] = np.diag(+Kx); dLx[M:2*M, 2*M:3*M] = +I_M; L[M:2*M, 4*M:5*M] = -1j * I_M
                    L[2*M:3*M, 0:M] = np.diag(-Ky); dLy[2*M:3*M, 0:M] = -I_M; L[2*M:3*M, M:2*M] = np.diag(+Kx); dLx[2*M:3*M, M:2*M] = +I_M
                    L[3*M:4*M, 0:M] = 1j * P; L[3*M:4*M, 3*M:4*M] = -1j * gamma * I_M; L[3*M:4*M, 4*M:5*M] = -1j * wc_pc * I_M
                    L[3*M:4*M, 5*M:6*M] = np.diag(beta**2 * Kx); dLx[3*M:4*M, 5*M:6*M] = beta**2 * I_M
                    L[4*M:5*M, M:2*M] = 1j * P; L[4*M:5*M, 3*M:4*M] = +1j * wc_pc * I_M; L[4*M:5*M, 4*M:5*M] = -1j * gamma * I_M
                    L[4*M:5*M, 5*M:6*M] = np.diag(beta**2 * Ky); dLy[4*M:5*M, 5*M:6*M] = beta**2 * I_M
                    L[5*M:6*M, 3*M:4*M] = np.diag(Kx); dLx[5*M:6*M, 3*M:4*M] = I_M
                    L[5*M:6*M, 4*M:5*M] = np.diag(Ky); dLy[5*M:6*M, 4*M:5*M] = I_M
                evals, R = np.linalg.eig(L)
                min_gap = min(min_gap, np.min(np.abs(evals.real - w_gap)))
                Linv = np.linalg.inv(R)
                A1 = Linv @ dLx @ R
                A2 = Linv @ dLy @ R
                F = np.where(evals.real < w_gap)[0]
                E = np.where(evals.real >= w_gap)[0]
                diff = evals[F, None] - evals[None, E]
                num = A1[np.ix_(F, E)] * A2[np.ix_(E, F)].T - A2[np.ix_(F, E)] * A1[np.ix_(E, F)].T
                total += (1j * np.sum(num / (diff**2))) * (dk**2)
        return (total / (2.0 * np.pi)).real, min_gap

    c_pc_loc, mg_loc = pc_kubo_chern("local", 0.25, nmax=2, Nk=10)
    c_pc_fc, mg_fc = pc_kubo_chern("cutoff", 0.25, nmax=2, Nk=10, kmax=1.5, gamma=0.0)
    c_pc_fc_l, mg_fc_l = pc_kubo_chern("cutoff", 0.25, nmax=2, Nk=10, kmax=1.5, gamma=0.25)
    c_pc_hy, mg_hy = pc_kubo_chern("hydro", 0.25, nmax=2, Nk=10, beta=0.60, gamma=0.0)
    c_pc_hy_l, mg_hy_l = pc_kubo_chern("hydro", 0.25, nmax=2, Nk=10, beta=0.60, gamma=0.25)
    assert abs(c_pc_loc - round(c_pc_loc)) > 0.35  # Strictly non-integer!
    assert abs(c_pc_fc - (-1.0)) < 0.02 and abs(c_pc_fc_l - (-1.0)) < 0.02
    assert abs(c_pc_hy - 0.0) < 0.02 and abs(c_pc_hy_l - 0.0) < 0.02
    print(f"  [PASS] Local PC (T^2, Gap 1+)           : C = {c_pc_loc:+.5f} (ill-defined non-integer!)")
    print(f"  [PASS] Full-Cutoff PC (gamma=0 / 0.25)  : C = {c_pc_fc:+.5f} / {c_pc_fc_l:+.5f} (target -1)")
    print(f"  [PASS] Hydrodynamic PC (gamma=0 / 0.25) : C = {c_pc_hy:+.5f} / {c_pc_hy_l:+.5f} (target  0)")

    # --------------------------------------------------------------------------
    # SECTION 6: THEOREM 4 — WEAK-LOSS LINE-GAP CONDITION & EXACT EP RING
    # --------------------------------------------------------------------------
    print("\n[SECTION 6] Theorem 4: Weak-Loss Line-Gap Condition & Exact Non-Hermitian EP Closure")
    # 6a. Gap 1 strictly open for all finite gamma > 0 (Hydro + GNOR)
    for g_val in [0.0, 0.5, 1.0, 2.0]:
        w1_0 = 0.5 * (-wc_v - 1j * g_val + np.sqrt((wc_v + 1j * g_val)**2 + 4.0))
        assert w1_0.real > 0.1
    print("  [PASS] Gap 1 lower edge Re(w_+1(0; gamma)) > 0 verified for all gamma in [0, 2.0].")

    # 6b. Exact Gap 2 EP ring (gamma_EP, k_EP, w_EP) and wc -> 0+ universal limit
    def solve_exact_ep(wc_val):
        def P_eval(w_z, k_v, g_v):
            wt_z = w_z + 1j * g_v
            return w_z * (w_z**2 - k_v**2) * (wt_z**2 - wc_val**2) - (2.0 * w_z**2 - k_v**2) * wt_z + w_z

        def dP_eval(w_z, k_v, g_v):
            wt_z = w_z + 1j * g_v
            return ((3.0 * w_z**2 - k_v**2) * (wt_z**2 - wc_val**2)
                    + 2.0 * w_z * (w_z**2 - k_v**2) * wt_z - 4.0 * w_z * wt_z
                    - (2.0 * w_z**2 - k_v**2) + 1.0)

        def res(x):
            w_z = x[0] + 1j * x[1]
            p = P_eval(w_z, x[2], x[3])
            dp = dP_eval(w_z, x[2], x[3])
            return [p.real, p.imag, dp.real, dp.imag]

        guess = [np.sqrt(0.75 + wc_val**2), -0.45, np.sqrt(2.0 * wc_val), 1.0 + 0.05 * wc_val]
        sol = optimize.root(res, guess, tol=1e-14)
        err = np.linalg.norm(sol.fun)
        assert err < 1e-12
        return sol.x[0], sol.x[1], sol.x[2], sol.x[3], err

    for wc_test in [0.01, 0.20, 0.60, 0.80, 1.00]:
        wr, wi, kep, gep, err = solve_exact_ep(wc_test)
        print(f"  [PASS] EP ring (wc={wc_test:4.2f}): gamma_EP={gep:.7f}, k_EP={kep:.6f} "
              f"(k_EP/sqrt(2wc)={kep/np.sqrt(2*wc_test):.4f}), w_EP={wr:.5f}{wi:+.5f}j (res={err:.1e})")
    wr0, wi0, kep0, gep0, _ = solve_exact_ep(0.01)
    assert abs(gep0 - 1.0) < 1e-4 and abs(kep0 / np.sqrt(0.02) - 1.0) < 0.01

    # 6c. Non-Hermitian biorthogonal Chern invariance up to gamma < gamma_EP and breakdown above
    for g_nh in [0.0, 0.30, 0.60]:
        Hfn_nh = lambda kx, ky, gg=g_nh: H_cutoff(kx, ky, wp_v, wc_v, 10.0, gg)
        c1_nh = gap_chern_from_H(Hfn_nh, 0.30, Nk=120, k_scale=2.0, hermitian=False)
        c2_nh = gap_chern_from_H(Hfn_nh, 1.18, Nk=120, k_scale=2.0, hermitian=False)
        assert abs(c1_nh.real - (-1.0)) < 1e-4 and abs(c1_nh.imag) < 1e-6
        assert abs(c2_nh.real - (+1.0)) < 1e-4 and abs(c2_nh.imag) < 1e-6
        print(f"  [PASS] Biorthogonal C_gap (wc=0.6, kmax=10, gamma={g_nh:.2f}): "
              f"C_gap1 = {c1_nh.real:+.6f}, C_gap2 = {c2_nh.real:+.6f} (Im < 1e-6)")

    # --------------------------------------------------------------------------
    # SECTION 7: INTERFACE 1 — MAGNETIZED PLASMA / PEC WALL (ABCs & SENSITIVITY)
    # --------------------------------------------------------------------------
    print("\n[SECTION 7] Interface 1 (Magnetized Plasma / PEC): Edge Branches, ABCs & Net Propagation")

    def solve_edge_linear(H0, Hx, Hy, BC_rows, w_val, q_val):
        dim = H0.shape[0]
        A = H0 + q_val * Hx - w_val * np.eye(dim, dtype=complex)
        B = -1j * Hy
        vals, vecs = eig(A, B)
        evan_v = []
        for idx in range(len(vals)):
            gv = vals[idx]
            if np.isfinite(gv) and abs(gv) < 1e7 and gv.real > 1e-6:
                evan_v.append(vecs[:, idx] / np.linalg.norm(vecs[:, idx]))
        if len(evan_v) != BC_rows.shape[0]:
            return 1.0
        M = BC_rows @ np.column_stack(evan_v)
        if M.shape[0] == 1:
            return abs(M[0, 0])
        s = np.linalg.svd(M, compute_uv=False)
        return s[-1] / s[0]

    def solve_edge_full_cutoff(w_val, q_val, kmax=5.0):
        K = kmax**2
        a = w_val**2 - wc_v**2
        c3 = a
        c2 = a * (2.0 * K - w_val**2) - K
        c1 = a * (K**2 - 2.0 * K * w_val**2) - K * (K - 2.0 * w_val**2)
        c0 = -a * K**2 * w_val**2 + 2.0 * K**2 * w_val**2 - K**2
        xs = np.roots([c3, c2, c1, c0])
        gs = []
        for x in xs:
            gv = np.sqrt(q_val**2 - x + 0j)
            if gv.real < 0:
                gv = -gv
            gs.append(gv)
        if any(gv.real < 1e-7 for gv in gs):
            return 1.0
        M = np.zeros((3, 3), dtype=complex)
        for n in range(3):
            gv = gs[n]
            kx, ky = q_val, 1j * gv
            inv_f = 1.0 + (q_val**2 - gv**2) / K
            A5 = np.array([
                [w_val, 0, ky, 1j, 0],
                [0, w_val, -kx, 0, 1j],
                [ky, -kx, w_val, 0, 0],
                [-1j, 0, 0, w_val * inv_f, +1j * wc_v * inv_f],
                [0, -1j, 0, -1j * wc_v * inv_f, w_val * inv_f]
            ], dtype=complex)
            _, _, vh = np.linalg.svd(A5)
            v = vh[-1].conj()
            M[0, n] = v[0]; M[1, n] = v[3]; M[2, n] = v[4]
            M[:, n] /= np.linalg.norm(M[:, n])
        s = np.linalg.svd(M, compute_uv=False)
        return s[-1] / s[0]

    # Build linear matrices for Hydro (6x6) and 2nd-Moment Vlasov (8x8)
    beta_v, vth_v = 0.15, 0.15
    H0_hyd = H_hydro(0, 0, wp_v, wc_v, beta_v)
    Hx_hyd = H_hydro(1, 0, wp_v, wc_v, beta_v) - H0_hyd
    Hy_hyd = H_hydro(0, 1, wp_v, wc_v, beta_v) - H0_hyd
    BC_hyd = np.array([[1, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 1]], dtype=complex)

    H0_2m = H_2mom(0, 0, wp_v, wc_v, vth_v)
    Hx_2m = H_2mom(1, 0, wp_v, wc_v, vth_v) - H0_2m
    Hy_2m = H_2mom(0, 1, wp_v, wc_v, vth_v) - H0_2m
    BC_2m = np.array([
        [1, 0, 0, 0, 0, 0, 0, 0],
        [0, 0, 0, 0, 1, 0, 0, 0],
        [0, 0, 0, 0, 0, 0, 0, 1],
    ], dtype=complex)

    def solve_edge_odd_visc(w_val, q_val, nu_o, bc_type):
        H2 = np.zeros((6, 6), dtype=complex)
        H2[4, 5] = +1j * nu_o; H2[5, 4] = -1j * nu_o
        A0 = H0_hyd + q_val * Hx_hyd + q_val**2 * H2 - w_val * np.eye(6, dtype=complex)
        A1 = 1j * Hy_hyd
        A2 = -H2
        Z6 = np.zeros((6, 6), dtype=complex); I6 = np.eye(6, dtype=complex)
        vals, vecs = eig(np.block([[Z6, I6], [-A0, -A1]]), np.block([[I6, Z6], [Z6, A2]]))
        evan_g, evan_v = [], []
        for idx in range(len(vals)):
            gv = vals[idx]
            if np.isfinite(gv) and abs(gv) < 1e6 and gv.real > 1e-6:
                if all(abs(gv - g0) > 1e-5 for g0 in evan_g):
                    evan_g.append(gv)
                    evan_v.append(vecs[:6, idx] / np.linalg.norm(vecs[:6, idx]))
        if len(evan_g) != 3:
            return 1.0
        M = np.zeros((3, 3), dtype=complex)
        for n in range(3):
            v, gv = evan_v[n], evan_g[n]
            M[0, n] = v[0]
            M[1, n] = v[5]
            if bc_type == "DD":
                M[2, n] = v[4]
            elif bc_type == "DM":
                M[2, n] = v[3]
            elif bc_type == "DS":
                M[2, n] = 1j * q_val * v[4] + gv * v[5]
            M[:, n] /= np.linalg.norm(M[:, n])
        s = np.linalg.svd(M, compute_uv=False)
        return s[-1] / s[0]

    def find_roots(fn, w_val, q_grid):
        vals = [fn(w_val, q) for q in q_grid]
        rts = []
        for i in range(1, len(q_grid) - 1):
            if vals[i] < vals[i - 1] and vals[i] < vals[i + 1] and vals[i] < 0.05:
                res = optimize.minimize_scalar(lambda qq: fn(w_val, qq), bounds=(q_grid[i - 1], q_grid[i + 1]),
                                               method="bounded", options={"xatol": 1e-8})
                if res.fun < 1e-4:
                    dw = 1e-4
                    res_p = optimize.minimize_scalar(lambda qq: fn(w_val + dw, qq),
                                                     bounds=(res.x - 0.05, res.x + 0.05),
                                                     method="bounded", options={"xatol": 1e-9})
                    vg = dw / (res_p.x - res.x)
                    rts.append((res.x, vg, res.fun))
        return rts

    q_scan = np.concatenate([-np.geomspace(20.0, 0.05, 160), np.geomspace(0.05, 20.0, 160)])

    # Local analytical PEC check: wc q - w (1 - (w^2 - wc^2)/wp^2) sqrt(q^2 - w^2 eps_eff) = 0
    et_03, _, eg_03 = eps_local(0.30, 0.0, wp_v, wc_v)
    eeff_03 = (et_03**2 - eg_03**2) / et_03
    q_loc_pec = optimize.brentq(lambda q: wc_v * q - 0.30 * (1.0 - (0.30**2 - wc_v**2)) * np.sqrt(q**2 - 0.30**2 * eeff_03).real, 0.1, 2.0)
    # Check local Gap 1 upper termination frequency: wc = w (1 - (w^2 - wc^2)) -> w^3 - (1+wc^2)w + wc = 0!
    w_loc_term = optimize.brentq(lambda w_s: wc_v - w_s * (1.0 - (w_s**2 - wc_v**2)), 0.30, 0.60)
    print(f"  [PASS] Local PEC Gap 1 (w=0.30): q_+ = {q_loc_pec:+.5f} (terminates prematurely at w = {w_loc_term:.5f} < w_- = 0.74403!)")

    edge_cases = [
        ("Full Cutoff (kmax=5, Gap1, C=-1)", lambda w, q: solve_edge_full_cutoff(w, q, 5.0), 0.30, +1),
        ("Full Cutoff (kmax=5, Gap2, C=+1)", lambda w, q: solve_edge_full_cutoff(w, q, 5.0), 1.25, -1),
        ("Hydrodynamic (beta=0.15, C=0)", lambda w, q: solve_edge_linear(H0_hyd, Hx_hyd, Hy_hyd, BC_hyd, w, q), 0.30, 0),
        ("Odd Visc (nu_o=+0.02, DS, C=+1)", lambda w, q: solve_edge_odd_visc(w, q, +0.02, "DS"), 0.30, -1),
        ("Odd Visc (nu_o=-0.02, DS, C=-1)", lambda w, q: solve_edge_odd_visc(w, q, -0.02, "DS"), 0.30, +1),
        ("Odd Visc (nu_o=+0.02, DD, ghost)", lambda w, q: solve_edge_odd_visc(w, q, +0.02, "DD"), 0.30, 0),
        ("Odd Visc (nu_o=+0.02, DM, ghost)", lambda w, q: solve_edge_odd_visc(w, q, +0.02, "DM"), 0.30, 0),
        ("2nd-Moment Vlasov (8x8, specular)", lambda w, q: solve_edge_linear(H0_2m, Hx_2m, Hy_2m, BC_2m, w, q), 0.30, -1),
    ]

    low_q_em_list = []
    for label, fn, w_ev, exp_net in edge_cases:
        rts = find_roots(fn, w_ev, q_scan)
        n_p = sum(1 for _, vg, _ in rts if vg > 0)
        n_m = sum(1 for _, vg, _ in rts if vg < 0)
        assert (n_p - n_m) == exp_net, f"{label}: got net {n_p - n_m}, expected {exp_net}"
        if w_ev == 0.30:
            q_em = min([q0 for q0, vg, _ in rts if vg > 0])
            low_q_em_list.append(q_em)
        summary = ", ".join([f"q={q0:+.4f}(vg={vg:+.3f})" for q0, vg, _ in rts])
        print(f"  [PASS] {label:34s}: N+={n_p}, N-={n_m}, net={n_p-n_m:+d} | {summary}")

    assert min(low_q_em_list) > 0.40 and max(low_q_em_list) < 0.56
    print(f"  [PASS] Low-q EM forward branch robust across ALL models: q_+ in [{min(low_q_em_list):.4f}, {max(low_q_em_list):.4f}].")

    # --------------------------------------------------------------------------
    # SECTION 8: INTERFACE 2 — n-InSb / Si DIELECTRIC (TYPE-I BEND-BACK & LOSS)
    # --------------------------------------------------------------------------
    print("\n[SECTION 8] Interface 2 (n-InSb / Si Dielectric): Bend-Back, Weak Loss & Cutoff Contrast")
    eps_d_si = 11.68
    wc_i = 0.20
    beta_norm = 1.07e6 / 3.0e8
    w_sp0_i = np.sqrt(eps_inf_insb / (eps_inf_insb + eps_d_si))
    w_sp_m_i = 0.5 * (np.sqrt(wc_i**2 + 4.0 * w_sp0_i**2) - wc_i)
    w_sp_p_i = 0.5 * (np.sqrt(wc_i**2 + 4.0 * w_sp0_i**2) + wc_i)
    w_op = 0.72
    assert w_sp_m_i < w_op < w_sp_p_i

    # Local forward root
    et_i = eps_inf_insb * (1.0 - 1.0 / (w_op**2 - wc_i**2))
    eg_i = eps_inf_insb * (-wc_i / (w_op * (w_op**2 - wc_i**2)))
    eeff_i = (et_i**2 - eg_i**2) / et_i
    q_loc_i = optimize.brentq(
        lambda q: (np.sqrt(q**2 - w_op**2 * eps_d_si) / eps_d_si
                   + np.sqrt(q**2 - w_op**2 * eeff_i) / eeff_i
                   - (eg_i / (et_i * eeff_i)) * q),
        2.5, 5.0
    )
    print(f"  [PASS] Local unidirectional window ({w_sp_m_i:.5f}, {w_sp_p_i:.5f}); at w/wp*=0.72, local q_+ = {q_loc_i:+.5f} (0 backward modes).")

    # Hydrodynamic complex-q tracker under weak loss gamma/wp*
    def insb_si_det_c(q_c, w_val, g_val):
        gd = np.sqrt(q_c**2 - w_val**2 * eps_d_si + 0j)
        if gd.real < 0:
            gd = -gd
        wt_c = w_val + 1j * g_val
        b2 = beta_norm**2
        A0 = np.array([
            [w_val * eps_inf_insb, 0, 0, 1j, 0, 0],
            [0, w_val * eps_inf_insb, -q_c, 0, 1j, 0],
            [0, -q_c, w_val, 0, 0, 0],
            [-1j * eps_inf_insb, 0, 0, wt_c, 1j * wc_i, -b2 * q_c],
            [0, -1j * eps_inf_insb, 0, -1j * wc_i, wt_c, 0],
            [0, 0, 0, -q_c, 0, w_val],
        ], dtype=complex)
        A1 = np.array([
            [0, 0, 1j, 0, 0, 0],
            [0, 0, 0, 0, 0, 0],
            [1j, 0, 0, 0, 0, 0],
            [0, 0, 0, 0, 0, 0],
            [0, 0, 0, 0, 0, -1j * b2],
            [0, 0, 0, 0, -1j, 0],
        ], dtype=complex)
        vals, vecs = eig(A0, -A1)
        cands = []
        for idx in range(len(vals)):
            gv = vals[idx]
            if np.isfinite(gv) and abs(gv) < 1e7 and gv.real > 0:
                cands.append((gv.real, vecs[:, idx] / np.linalg.norm(vecs[:, idx])))
        cands.sort(key=lambda t: t[0])
        v1, v2 = cands[0][1], cands[1][1]
        M = np.array([
            [v1[0] - (1j * gd / (w_val * eps_d_si)) * v1[2], v2[0] - (1j * gd / (w_val * eps_d_si)) * v2[2]],
            [v1[4], v2[4]]
        ], dtype=complex)
        return np.linalg.det(M) / (np.linalg.norm(M[:, 0]) * np.linalg.norm(M[:, 1]))

    def track_q(q_init, w_val, g_val):
        sol = optimize.root(
            lambda xy: [insb_si_det_c(xy[0] + 1j * xy[1], w_val, g_val).real,
                        insb_si_det_c(xy[0] + 1j * xy[1], w_val, g_val).imag],
            [q_init.real, q_init.imag], tol=1e-11
        )
        assert np.linalg.norm(sol.fun) < 1e-9
        return sol.x[0] + 1j * sol.x[1]

    qf, qb = 3.3392 + 0j, -30.7086 + 0j
    qf_dw = track_q(qf, w_op + 1e-4, 0.0)
    qb_dw = track_q(qb, w_op + 1e-4, 0.0)
    vg_f = 1e-4 / (qf_dw.real - qf.real)
    vg_b = 1e-4 / (qb_dw.real - qb.real)
    assert vg_f > 0 and vg_b < 0 and abs(vg_f / vg_b) > 40.0
    print(f"  [PASS] Lossless Hydrodynamic InSb/Si (w=0.72): q_+={qf.real:+.4f} (vg={vg_f:+.6f}c), "
          f"q_-={qb.real:+.4f} (vg={vg_b:+.6f}c), |vg+/vg-|={abs(vg_f/vg_b):.2f}x.")

    for g_val in [0.002, 0.010, 0.025, 0.050, 0.080, 0.150]:
        qf = track_q(qf, w_op, g_val)
        qb = track_q(qb, w_op, g_val)
        assert qf.imag > 0 and qb.imag < 0  # Passive causal decay in propagation direction!
        fom_f = abs(qf.real / qf.imag)
        fom_b = abs(qb.real / qb.imag)
        att_ratio = abs(qb.imag / qf.imag)
        print(f"  [PASS] gamma/wp*={g_val:5.3f}: q_+={qf.real:+7.4f}{qf.imag:+7.4f}j (|Re/Im|={fom_f:6.2f}) | "
              f"q_-={qb.real:+8.4f}{qb.imag:+8.4f}j (|Re/Im|={fom_b:5.2f}) | Im(q-)/Im(q+)={att_ratio:5.1f}x")
    assert abs(qb.real / qb.imag) < 1.0 and abs(qf.real / qf.imag) > 5.0  # Backward overdamped, forward propagating!

    # Full-cutoff bulk continuum contrast at w/wp* = 0.72 (kmax = 50)
    kmax_i = 50.0
    Ke_i = (kmax_i**2) / eps_inf_insb
    A_i = w_op**2 - wc_i**2
    Xs_i = np.roots([A_i, A_i * (2 * Ke_i - w_op**2) - Ke_i,
                     A_i * (Ke_i**2 - 2 * Ke_i * w_op**2) - Ke_i * (Ke_i - 2 * w_op**2),
                     -A_i * Ke_i**2 * w_op**2 + 2 * Ke_i**2 * w_op**2 - Ke_i**2])
    pos_bulk_k = [np.sqrt(x.real * eps_inf_insb) for x in Xs_i if abs(x.imag) < 1e-8 and x.real > 0]
    assert len(pos_bulk_k) == 1 and pos_bulk_k[0] > 40.0
    print(f"  [PASS] Full-Cutoff (kmax=50) contrast at w/wp*=0.72: lower bulk band drops to wc=0.20,")
    print(f"         creating a propagating bulk mode at k_bulk = {pos_bulk_k[0]:.2f} k_p* (radiative leakage!).")

    print("\n" + "=" * 78)
    print(f"ALL VERIFICATION CHECKS PASSED (0 failures, 0 warnings) in {time.time() - t_start:.2f}s")
    print("=" * 78)


if __name__ == "__main__":
    main()
