"""Independent vacuum Kerr (l,m,n) QNM engine:
1) Leaver 3-term continued fraction + spin-weighted spheroidal harmonic spectral matrix
2) 1D compactified hyperboloidal Chebyshev pseudospectral QEP (completely independent of Leaver)
"""
import time
import numpy as np
from scipy.linalg import eig
from scipy.optimize import root
import sympy as sp


def spheroidal_eigen(s, l, m, c, n_basis=28):
    """Compute spin-weighted spheroidal eigenvalue A_{slm}(c) and spherical harmonic mixing vector.
    Teukolsky angular eq (Leaver 1985 / Cook-Zalutskiy 2014):
      d/du[(1-u^2) dS/du] + [c^2 u^2 - 2 c s u + s + A - (m + s u)^2/(1 - u^2)] S = 0,
    where c = a * omega, and A = A_{slm}(c) -> l(l+1) - s(s+1) as c -> 0.
    """
    lmin = max(abs(m), abs(s))
    ells = np.arange(lmin, lmin + n_basis, dtype=float)
    N = len(ells)

    U = np.zeros((N, N), dtype=np.complex128)
    for i, ll in enumerate(ells):
        if ll > 0:
            U[i, i] = -m * s / (ll * (ll + 1.0))
        if i + 1 < N:
            lp = ll + 1.0
            val = np.sqrt((lp * lp - m * m) * (lp * lp - s * s) / (lp * lp * (2 * ll + 1.0) * (2 * ll + 3.0)))
            U[i, i + 1] = val
            U[i + 1, i] = val

    Mmat = np.diag(ells * (ells + 1.0) - s * (s + 1.0)) - (c ** 2) * (U @ U) + 2.0 * c * s * U
    w, V = eig(Mmat)
    idx_target = l - lmin
    best = int(np.argmax(np.abs(V[idx_target, :])))
    A_val = w[best]
    vec = V[:, best]
    vec = vec / np.sqrt(np.sum(vec * vec))
    if vec[idx_target].real < 0:
        vec = -vec
    return A_val, vec, ells


def derive_leaver_coeffs():
    r, z, a, w, A_sep, s_sym, m_sym, b = sp.symbols("r z a w A s m b")
    rp = 1 + b
    rm = 1 - b
    r_z = (rp - rm * z) / (1 - z)
    Delta = (r - rp) * (r - rm)
    K = (r ** 2 + a ** 2) * w - a * m_sym
    xi = -s_sym - sp.I * (2 * rp * w - a * m_sym) / (2 * b)
    eta = -1 - 2 * s_sym + 2 * sp.I * w - xi
    lam = A_sep + a ** 2 * w ** 2 - 2 * a * m_sym * w

    dzdr = (rp - rm) / (r - rm) ** 2
    d2zdr2 = -2 * (rp - rm) / (r - rm) ** 3
    p0 = sp.I * w + xi / (r - rp) + eta / (r - rm)
    p0_r = -xi / (r - rp) ** 2 - eta / (r - rm) ** 2
    c2_r = Delta * dzdr ** 2
    c1_r = Delta * (2 * p0 * dzdr + d2zdr2) + (s_sym + 1) * (2 * r - 2) * dzdr
    c0_r = (
        Delta * (p0_r + p0 ** 2)
        + (s_sym + 1) * (2 * r - 2) * p0
        + (K ** 2 - 2 * sp.I * s_sym * (r - 1) * K) / Delta
        + 4 * sp.I * s_sym * w * r
        - lam
    )

    def clean(expr):
        e = sp.together(expr.subs(r, r_z))
        num, den = sp.fraction(e)
        num = sp.expand(num).subs({a ** 4: (1 - b ** 2) ** 2, a ** 3: a * (1 - b ** 2), a ** 2: 1 - b ** 2})
        den = sp.expand(den).subs({a ** 4: (1 - b ** 2) ** 2, a ** 3: a * (1 - b ** 2), a ** 2: 1 - b ** 2})
        return sp.cancel(num / den)

    P2 = sp.Poly(clean(c2_r), z)
    P1 = sp.Poly(clean(c1_r), z)
    P0 = sp.Poly(clean(c0_r), z)
    n = sp.Symbol("n")
    p2 = [P2.nth(k) for k in range(4)]
    p1 = [P1.nth(k) for k in range(4)]
    p0 = [P0.nth(k) for k in range(4)]
    assert p2[0] == 0 and p1[3] == 0 and p0[2] == 0 and p0[3] == 0, (p2, p1, p0)
    alpha_n = sp.simplify(p2[1] * (n + 1) * n + p1[0] * (n + 1))
    beta_n = sp.simplify(p2[2] * n * (n - 1) + p1[1] * n + p0[0])
    gamma_n = sp.simplify(p2[3] * (n - 1) * (n - 2) + p1[2] * (n - 1) + p0[1])
    return sp.lambdify((n, w, a, b, A_sep, s_sym, m_sym), (alpha_n, beta_n, gamma_n), "numpy")


def derive_cheb_radial_op():
    yy, ww, aa, bb, AA, ss, mm = sp.symbols("y w a b A s m")
    rp_s = 1 + bb
    rm_s = 1 - bb
    r_s = rp_s / (1 - yy)
    Delta_s = (r_s - rp_s) * (r_s - rm_s)
    OmH_s = aa / (rp_s ** 2 + aa ** 2)
    kap_s = (rp_s - rm_s) / (2 * (rp_s ** 2 + aa ** 2))
    xi_s = -ss - sp.I * (ww - mm * OmH_s) / (2 * kap_s)
    L1 = xi_s / yy - (1 + 2 * ss - 2 * sp.I * ww) / (1 - yy) + sp.I * ww * rp_s / (1 - yy) ** 2
    L1_y = sp.diff(L1, yy)
    K_s = (r_s ** 2 + aa ** 2) * ww - aa * mm
    lam_s = AA + aa ** 2 * ww ** 2 - 2 * aa * mm * ww
    q2 = Delta_s * (1 - yy) ** 4 / rp_s ** 2
    q1 = Delta_s * (2 * L1 * (1 - yy) ** 4 / rp_s ** 2 - 2 * (1 - yy) ** 3 / rp_s ** 2) + (ss + 1) * (2 * r_s - 2) * (1 - yy) ** 2 / rp_s
    q0 = (
        Delta_s * ((L1_y + L1 ** 2) * (1 - yy) ** 4 / rp_s ** 2 - 2 * L1 * (1 - yy) ** 3 / rp_s ** 2)
        + (ss + 1) * (2 * r_s - 2) * L1 * (1 - yy) ** 2 / rp_s
        + (K_s ** 2 - 2 * sp.I * ss * (r_s - 1) * K_s) / Delta_s
        + 4 * sp.I * ss * ww * r_s
        - lam_s
    )

    def sub_a2(expr):
        num, den = sp.fraction(sp.together(expr))
        for _ in range(3):
            num = sp.expand(num).subs({aa ** 4: (1 - bb ** 2) ** 2, aa ** 3: aa * (1 - bb ** 2), aa ** 2: 1 - bb ** 2})
            den = sp.expand(den).subs({aa ** 4: (1 - bb ** 2) ** 2, aa ** 3: aa * (1 - bb ** 2), aa ** 2: 1 - bb ** 2})
        return sp.cancel(num / den)

    q2, q1, q0 = sub_a2(q2), sub_a2(q1), sub_a2(q0)
    return sp.lambdify((yy, ww, aa, bb, AA, ss, mm), (q2, q1, q0), "numpy")


LEAVER_ABG = None
CHEB_RAD_OP = None


def solve_kerr_qnm_leaver(a, s=-2, l=4, m=4, n_overtone=0, omega_init=None, n_cf=400, n_ang=28):
    global LEAVER_ABG
    if LEAVER_ABG is None:
        LEAVER_ABG = derive_leaver_coeffs()
    b = np.sqrt(1.0 - a * a)
    n_arr = np.arange(n_cf + 1, dtype=float)

    def cf_eval(w_complex):
        A_val, _, _ = spheroidal_eigen(s, l, m, a * w_complex, n_basis=n_ang)
        al, be, ga = LEAVER_ABG(n_arr, w_complex, a, b, A_val, s, m)
        lhs = be[n_overtone]
        if n_overtone > 0:
            lhs_cf = 0j
            for k in range(1, n_overtone + 1):
                lhs_cf = -al[k - 1] * ga[k] / (be[k - 1] + lhs_cf)
            lhs += lhs_cf
        rhs_cf = 0j
        for k in range(n_cf, n_overtone, -1):
            rhs_cf = -al[k - 1] * ga[k] / (be[k] + rhs_cf)
        return lhs + rhs_cf

    if omega_init is None:
        omega_init = (0.809178 + 0.35 * a + 0.35 * a ** 2) - 1j * (0.094164 - 0.01 * a)

    def fun(xy):
        res = cf_eval(xy[0] + 1j * xy[1])
        return np.array([res.real, res.imag])

    sol = root(fun, np.array([omega_init.real, omega_init.imag]), method="hybr", tol=1e-14)
    w = sol.x[0] + 1j * sol.x[1]
    A_val, vec, ells = spheroidal_eigen(s, l, m, a * w, n_basis=n_ang)
    return w, A_val, vec, ells, abs(cf_eval(w))


def cheb_diff_01(N):
    j = np.arange(N + 1)
    z = np.cos(np.pi * j / N)
    y = 0.5 * (1.0 - z)
    c = np.ones(N + 1)
    c[0] = 2.0
    c[-1] = 2.0
    c = c * ((-1.0) ** j)
    dX = z[:, None] - z[None, :]
    Dz = np.outer(c, 1.0 / c) / (dX + np.eye(N + 1))
    Dz = Dz - np.diag(np.sum(Dz, axis=1))
    D1 = -2.0 * Dz
    D2 = D1 @ D1
    return y, D1, D2


def solve_kerr_qnm_cheb(a, s=-2, l=4, m=4, Ny=42, omega_init=None):
    global CHEB_RAD_OP
    if CHEB_RAD_OP is None:
        CHEB_RAD_OP = derive_cheb_radial_op()
    b = np.sqrt(1.0 - a * a)
    y, D1, D2 = cheb_diff_01(Ny)

    def build_op(w_val):
        A_val, _, _ = spheroidal_eigen(s, l, m, a * w_val, n_basis=28)
        v2, v1, v0 = CHEB_RAD_OP(y, w_val, a, b, A_val, s, m)
        return np.diag(v2) @ D2 + np.diag(v1) @ D1 + np.diag(v0)

    w = omega_init
    for _ in range(15):
        L = build_op(w)
        dw = 1e-7
        dL = (build_op(w + dw) - build_op(w - dw)) / (2 * dw)
        U_svd, _, Vh_svd = np.linalg.svd(L)
        vR = Vh_svd[-1, :].conj()
        vL = U_svd[:, -1].conj()
        delta_w = -(vL @ (L @ vR)) / (vL @ (dL @ vR))
        w += delta_w
        if abs(delta_w) < 1e-14:
            break
    L = build_op(w)
    svals = np.linalg.svd(L, compute_uv=False)
    return w, svals[-1] / svals[0]


if __name__ == "__main__":
    t0 = time.time()
    print("=== Cross-check Method 1A (Leaver CF) vs Method 1B (Hyperboloidal Chebyshev) for (4,4,0) ===")
    spins = [0.3, 0.638, 0.657, 0.676, 0.696, 0.716]
    w_guess = 0.90 - 0.09j
    for chi in spins:
        w_lev, A_lev, vec, ells, cf_err = solve_kerr_qnm_leaver(chi, s=-2, l=4, m=4, n_overtone=0, omega_init=w_guess)
        w_chb, sval_ratio = solve_kerr_qnm_cheb(chi, s=-2, l=4, m=4, Ny=44, omega_init=w_lev + 2e-4)
        w_lev_p2, _, _, _, cf_p2 = solve_kerr_qnm_leaver(chi, s=+2, l=4, m=4, n_overtone=0, omega_init=w_lev)
        w_guess = w_lev
        print(
            f"chi={chi:.3f}: Leaver(s=-2)={w_lev.real:.12f}{w_lev.imag:+.12f}i (cf={cf_err:.1e}) | "
            f"Cheb={w_chb.real:.12f}{w_chb.imag:+.12f}i (smin={sval_ratio:.1e}) | "
            f"|Lev-Chb|={abs(w_lev-w_chb):.2e} | |s=-2 vs s=+2|={abs(w_lev-w_lev_p2):.2e}"
        )
    print(f"Total time: {time.time()-t0:.2f}s")
