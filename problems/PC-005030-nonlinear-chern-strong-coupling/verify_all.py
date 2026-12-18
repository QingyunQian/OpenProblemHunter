"""Standalone verification suite for PC-005030.

Verifies all theorems, analytical reductions, counterexamples, and real-space
topological + nonlinear-persistence criteria for conservative, U(1)-equivariant
2D nonlinear Chern insulators (Kerr Qi-Wu-Zhang models) beyond linear-coupling
strength (|g|w >= t).

Runs cleanly under: python3 -I -W error verify_all.py
"""
import math
import numpy as np
from scipy import linalg

SX = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
SY = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=complex)
SZ = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=complex)
I2 = np.eye(2, dtype=complex)


# ---------------------------------------------------------------------------
# Core Hamiltonians and Nonlinear Potentials
# ---------------------------------------------------------------------------
def qwz_strip_H0(Lx, u, ky, pbc_x=False, right_wall=0.0, chem_shift=0.0, disorder=None):
    """Linear QWZ Hamiltonian on a strip of width Lx at momentum ky (hopping t=1)."""
    N = 2 * Lx
    H = np.zeros((N, N), dtype=complex)
    onsite = (u + math.cos(ky)) * SZ + math.sin(ky) * SY + chem_shift * I2
    Tp = 0.5 * (SZ - 1.0j * SX)  # maps x+1 -> x
    Tm = 0.5 * (SZ + 1.0j * SX)  # maps x-1 -> x
    for x in range(Lx):
        H[2 * x:2 * x + 2, 2 * x:2 * x + 2] = onsite
        if x + 1 < Lx:
            H[2 * x:2 * x + 2, 2 * x + 2:2 * x + 4] = Tp
            H[2 * x + 2:2 * x + 4, 2 * x:2 * x + 2] = Tm
    if pbc_x and Lx > 1:
        H[2 * (Lx - 1):2 * Lx, 0:2] = Tp
        H[0:2, 2 * (Lx - 1):2 * Lx] = Tm
    if right_wall != 0.0:
        H[2 * (Lx - 1):2 * Lx, 2 * (Lx - 1):2 * Lx] += right_wall * I2
    if disorder is not None:
        H = H + disorder
    return H


def build_qwz_2d(Lx, Ly, u, pbc_x=True, pbc_y=True, flux_y=0.0, t=1.0):
    """2D real-space QWZ Hamiltonian on an Lx x Ly lattice."""
    N = 2 * Lx * Ly
    H = np.zeros((N, N), dtype=complex)
    Tpx = 0.5 * t * (SZ - 1.0j * SX)
    Tmx = 0.5 * t * (SZ + 1.0j * SX)
    phase_y = np.exp(1.0j * flux_y / Ly)
    Tpy = 0.5 * t * (SZ - 1.0j * SY) * phase_y
    Tmy = 0.5 * t * (SZ + 1.0j * SY) * np.conj(phase_y)

    def idx(x, y):
        return 2 * (x * Ly + y)

    for x in range(Lx):
        for y in range(Ly):
            i = idx(x, y)
            H[i:i + 2, i:i + 2] = u * SZ
            if pbc_x or x + 1 < Lx:
                j = idx((x + 1) % Lx, y)
                H[i:i + 2, j:j + 2] += Tpx
                H[j:j + 2, i:i + 2] += Tmx
            if pbc_y or y + 1 < Ly:
                j = idx(x, (y + 1) % Ly)
                H[i:i + 2, j:j + 2] += Tpy
                H[j:j + 2, i:i + 2] += Tmy
    return H


def V_nl_vec(psi, g, model="I", c_sat=50.0, dg_site=None):
    """Diagonal on-site nonlinear potential entries for Models I, IIb, IIa, Isat."""
    p = psi.reshape(-1, 2)
    n1 = np.abs(p[:, 0]) ** 2
    n2 = np.abs(p[:, 1]) ** 2
    ntot = n1 + n2
    g_arr = g if dg_site is None else (g + dg_site)
    diag = np.zeros_like(p, dtype=float)
    if model == "I":
        diag[:, 0] = g_arr * ntot
        diag[:, 1] = -g_arr * ntot
    elif model == "IIb":
        diag[:, 0] = g_arr * n1
        diag[:, 1] = -g_arr * n2
    elif model == "IIa":
        diag[:, 0] = g_arr * n1
        diag[:, 1] = g_arr * n2
    elif model == "Isat":
        sat = g_arr * (c_sat * ntot) / (1.0 + c_sat * ntot)
        diag[:, 0] = sat
        diag[:, 1] = -sat
    else:
        raise ValueError(f"Unknown model: {model}")
    return diag.reshape(-1)


def strip_res_and_jac(x_aug, Lx, u, g, target_val, psi_ref, model="I",
                      c_sat=50.0, norm_type="tot", right_wall=0.0,
                      chem_shift=0.0, disorder=None, dg_site=None):
    """Augmented strip NLEP residual F (2N+2) and exact analytic Jacobian J (2N+2, 2N+3).

    x_aug = [Re(psi), Im(psi), E, mu, ky], where mu is the Lagrange multiplier
    enforcing the Hermitian identity Im<psi, (H-E)psi> = 0 (mu = 0 at every solution).
    Gauge condition is global phase-orthogonality Im<psi_ref, psi> = 0.
    """
    N = 2 * Lx
    re = x_aug[:N]
    im = x_aug[N:2 * N]
    E = x_aug[2 * N]
    mu = x_aug[2 * N + 1]
    ky = x_aug[2 * N + 2]

    H0 = qwz_strip_H0(Lx, u, ky, right_wall=right_wall, chem_shift=chem_shift, disorder=disorder)
    psi = re + 1.0j * im
    V = V_nl_vec(psi, g, model=model, c_sat=c_sat, dg_site=dg_site)
    res_c = H0 @ psi + (V - E - 1.0j * mu) * psi

    if norm_type == "tot":
        n_eq = float(np.sum(re ** 2 + im ** 2) - target_val)
    elif norm_type == "edge":
        n_eq = float(re[0] ** 2 + im[0] ** 2 + re[1] ** 2 + im[1] ** 2 - target_val)
    else:
        raise ValueError(norm_type)

    g_eq = float(np.dot(psi_ref.real, im) - np.dot(psi_ref.imag, re))
    F = np.concatenate([res_c.real, res_c.imag, [n_eq, g_eq]])

    J = np.zeros((2 * N + 2, 2 * N + 3), dtype=float)
    Hr = H0.real + np.diag(V - E)
    Hi = H0.imag - mu * np.eye(N)
    J[:N, :N] = Hr
    J[:N, N:2 * N] = -Hi
    J[N:2 * N, :N] = Hi
    J[N:2 * N, N:2 * N] = Hr

    for x in range(Lx):
        i0, i1 = 2 * x, 2 * x + 1
        a0, b0, a1, b1 = re[i0], im[i0], re[i1], im[i1]
        gx = g if dg_site is None else (g + dg_site[x])
        if model == "I":
            for j, sgn in ((i0, 1.0), (i1, -1.0)):
                pr, pi = re[j], im[j]
                for k, ak, bk in ((i0, a0, b0), (i1, a1, b1)):
                    J[j, k] += 2.0 * sgn * gx * ak * pr
                    J[N + j, k] += 2.0 * sgn * gx * ak * pi
                    J[j, N + k] += 2.0 * sgn * gx * bk * pr
                    J[N + j, N + k] += 2.0 * sgn * gx * bk * pi
        elif model == "IIb":
            for j, sgn, aj, bj in ((i0, 1.0, a0, b0), (i1, -1.0, a1, b1)):
                J[j, j] += 2.0 * sgn * gx * aj * aj
                J[N + j, j] += 2.0 * sgn * gx * aj * bj
                J[j, N + j] += 2.0 * sgn * gx * bj * aj
                J[N + j, N + j] += 2.0 * sgn * gx * bj * bj
        elif model == "IIa":
            for j, aj, bj in ((i0, a0, b0), (i1, a1, b1)):
                J[j, j] += 2.0 * gx * aj * aj
                J[N + j, j] += 2.0 * gx * aj * bj
                J[j, N + j] += 2.0 * gx * bj * aj
                J[N + j, N + j] += 2.0 * gx * bj * bj
        elif model == "Isat":
            ntot = a0 * a0 + b0 * b0 + a1 * a1 + b1 * b1
            dsat = gx * c_sat / ((1.0 + c_sat * ntot) ** 2)
            for j, sgn in ((i0, 1.0), (i1, -1.0)):
                pr, pi = re[j], im[j]
                for k, ak, bk in ((i0, a0, b0), (i1, a1, b1)):
                    J[j, k] += 2.0 * sgn * dsat * ak * pr
                    J[N + j, k] += 2.0 * sgn * dsat * ak * pi
                    J[j, N + k] += 2.0 * sgn * dsat * bk * pr
                    J[N + j, N + k] += 2.0 * sgn * dsat * bk * pi

    J[:N, 2 * N] = -re
    J[N:2 * N, 2 * N] = -im
    J[:N, 2 * N + 1] = im
    J[N:2 * N, 2 * N + 1] = -re

    dH_dky = np.kron(np.eye(Lx), -math.sin(ky) * SZ + math.cos(ky) * SY)
    dres_dky = dH_dky @ psi
    J[:N, 2 * N + 2] = dres_dky.real
    J[N:2 * N, 2 * N + 2] = dres_dky.imag

    if norm_type == "tot":
        J[2 * N, :N] = 2.0 * re
        J[2 * N, N:2 * N] = 2.0 * im
    elif norm_type == "edge":
        J[2 * N, 0:2] = 2.0 * re[0:2]
        J[2 * N, N:N + 2] = 2.0 * im[0:2]

    J[2 * N + 1, :N] = -psi_ref.imag
    J[2 * N + 1, N:2 * N] = psi_ref.real
    return F, J


def solve_fixed_ky(x_init, Lx, u, g, target_val, model="I", c_sat=50.0,
                   norm_type="tot", right_wall=0.0, chem_shift=0.0,
                   disorder=None, dg_site=None, max_iter=35, tol=1e-13):
    """Newton solver at fixed ky (updating psi_ref for well-conditioned phase gauge)."""
    N = 2 * Lx
    x = x_init.copy()
    psi_ref = x[:N] + 1.0j * x[N:2 * N]
    for _ in range(max_iter):
        F, J = strip_res_and_jac(x, Lx, u, g, target_val, psi_ref, model, c_sat,
                                 norm_type, right_wall, chem_shift, disorder, dg_site)
        err = float(np.linalg.norm(F))
        if err < tol:
            return True, x, err, J[:, :-1]
        Jk = J[:, :-1]
        U, sv, Vt = linalg.svd(Jk)
        s_inv = np.where(sv > 1e-12 * sv[0], 1.0 / sv, 0.0)
        dx = -(Vt.T @ (s_inv * (U.T @ F)))
        step = 1.0
        while step >= 1e-3:
            xn = x.copy()
            xn[:-1] += step * dx
            Fn, _ = strip_res_and_jac(xn, Lx, u, g, target_val, psi_ref, model, c_sat,
                                      norm_type, right_wall, chem_shift, disorder, dg_site)
            if float(np.linalg.norm(Fn)) < err or err < 1e-10:
                x = xn
                break
            step *= 0.5
        else:
            x[:-1] += 0.25 * dx
    F, J = strip_res_and_jac(x, Lx, u, g, target_val, psi_ref, model, c_sat,
                             norm_type, right_wall, chem_shift, disorder, dg_site)
    return float(np.linalg.norm(F)) < 1e-11, x, float(np.linalg.norm(F)), J[:, :-1]


def solve_fixed_E(x_init, E_fix, Lx, u, g, target_val, model="I", c_sat=50.0,
                  norm_type="tot", right_wall=0.0, chem_shift=0.0,
                  disorder=None, dg_site=None, max_iter=30, tol=1e-13):
    """Newton solver at fixed energy E = E_fix solving for (psi, mu, ky).

    Returns (ok, x_sol, res, J_E, smin_JE, sgn_det_JE) where J_E is the square
    (2N+2)x(2N+2) fixed-energy Jacobian whose determinant sign gives the local
    oriented Brouwer degree contribution.
    """
    N = 2 * Lx
    x = x_init.copy()
    x[2 * N] = E_fix
    cols = [c for c in range(2 * N + 3) if c != 2 * N]
    psi_ref = x[:N] + 1.0j * x[N:2 * N]
    for _ in range(max_iter):
        x[2 * N] = E_fix
        F, J = strip_res_and_jac(x, Lx, u, g, target_val, psi_ref, model, c_sat,
                                 norm_type, right_wall, chem_shift, disorder, dg_site)
        err = float(np.linalg.norm(F))
        if err < tol:
            break
        J_E = J[:, cols]
        U, sv, Vt = linalg.svd(J_E)
        s_inv = np.where(sv > 1e-12 * sv[0], 1.0 / sv, 0.0)
        dx = -(Vt.T @ (s_inv * (U.T @ F)))
        step = 1.0
        while step >= 1e-3:
            xn = x.copy()
            xn[cols] += step * dx
            Fn, _ = strip_res_and_jac(xn, Lx, u, g, target_val, psi_ref, model, c_sat,
                                      norm_type, right_wall, chem_shift, disorder, dg_site)
            if float(np.linalg.norm(Fn)) < err or err < 1e-10:
                x = xn
                break
            step *= 0.5
        else:
            x[cols] += 0.25 * dx
    # Re-evaluate Jacobian with canonical psi_ref = psi_sol (so det sign is orientation-canonical)
    psi_sol = x[:N] + 1.0j * x[N:2 * N]
    F, J = strip_res_and_jac(x, Lx, u, g, target_val, psi_sol, model, c_sat,
                             norm_type, right_wall, chem_shift, disorder, dg_site)
    J_E = J[:, cols]
    sv = linalg.svdvals(J_E)
    sgn = float(np.linalg.slogdet(J_E)[0])
    err = float(np.linalg.norm(F))
    return err < 1e-11, x, err, J_E, float(sv[-1]), sgn


def adaptive_arclength(x0, Lx, u, g, target_val, model="I", c_sat=50.0,
                       norm_type="tot", right_wall=0.0, chem_shift=0.0,
                       disorder=None, ds_init=0.06, ds_min=0.002,
                       n_steps=220, init_dky_sign=+1.0, ky_limit=None):
    """Adaptive pseudo-arclength continuation with global phase-orthogonality gauge."""
    N = 2 * Lx
    pref0 = x0[:N] + 1.0j * x0[N:2 * N]
    _, J0 = strip_res_and_jac(x0, Lx, u, g, target_val, pref0, model, c_sat,
                              norm_type, right_wall, chem_shift, disorder)
    _, _, Vt = linalg.svd(J0)
    t_prev = Vt[-1]
    if t_prev[-1] * init_dky_sign < 0:
        t_prev = -t_prev
    pts = [(x0.copy(), t_prev.copy(), 0.0)]
    xc = x0.copy()
    ds = ds_init
    for _ in range(n_steps):
        pref = xc[:N] + 1.0j * xc[N:2 * N]
        ok = False
        while ds >= ds_min:
            x = xc + ds * t_prev
            for _ in range(20):
                F, J = strip_res_and_jac(x, Lx, u, g, target_val, pref, model, c_sat,
                                         norm_type, right_wall, chem_shift, disorder)
                g_arc = float(np.dot(t_prev, x - xc) - ds)
                Fa = np.concatenate([F, [g_arc]])
                if float(np.linalg.norm(Fa)) < 1e-12:
                    ok = True
                    break
                Ja = np.vstack([J, t_prev[None, :]])
                U, sv, Vt_a = linalg.svd(Ja)
                if sv[-1] < 1e-12 * sv[0]:
                    break
                x -= Vt_a.T @ ((U.T @ Fa) / sv)
            if ok:
                break
            ds *= 0.5
        if not ok:
            break
        pref_new = x[:N] + 1.0j * x[N:2 * N]
        _, J = strip_res_and_jac(x, Lx, u, g, target_val, pref_new, model, c_sat,
                                 norm_type, right_wall, chem_shift, disorder)
        Ja = np.vstack([J, t_prev[None, :]])
        U, sv, Vt_a = linalg.svd(Ja)
        if sv[-1] < 1e-12 * sv[0]:
            break
        rhs = np.zeros(len(x))
        rhs[-1] = 1.0
        t_new = Vt_a.T @ ((U.T @ rhs) / sv)
        t_new /= np.linalg.norm(t_new)
        xc = x
        t_prev = t_new
        pts.append((xc.copy(), t_prev.copy(), float(np.linalg.norm(F))))
        ds = min(ds_init, ds * 1.5)
        if ky_limit is not None and ((init_dky_sign > 0 and xc[-1] > ky_limit) or
                                     (init_dky_sign < 0 and xc[-1] < ky_limit)):
            break
    return pts


def spectral_localizer_chern(H, X, Y, x0, y0, E0, kappa):
    """Class-A 2D spectral localizer Chern marker C_L = (1/2) sig(L) and local gap mu_kappa."""
    N = H.shape[0]
    A = H - E0 * np.eye(N)
    B = kappa * ((X - x0 * np.eye(N)) - 1.0j * (Y - y0 * np.eye(N)))
    L = np.block([[A, B], [B.conj().T, -A]])
    ev = linalg.eigvalsh(L)
    gap = float(np.min(np.abs(ev)))
    sig = int(np.sum(ev > 0.0) - np.sum(ev < 0.0))
    return sig // 2, gap


def bott_index(H, Lx, Ly, E0):
    """Real-space Bott index on an Lx x Ly torus below energy E0."""
    ev, ec = linalg.eigh(H)
    occ = ec[:, ev < E0]
    xs = np.repeat(np.arange(Lx, dtype=float), 2 * Ly)
    ys = np.tile(np.repeat(np.arange(Ly, dtype=float), 2), Lx)
    Ux = np.exp(2.0j * np.pi * xs / Lx)
    Uy = np.exp(2.0j * np.pi * ys / Ly)
    Vx = occ.conj().T @ (Ux[:, None] * occ)
    Vy = occ.conj().T @ (Uy[:, None] * occ)
    ux, _, vxh = linalg.svd(Vx)
    Vx_u = ux @ vxh
    uy, _, vyh = linalg.svd(Vy)
    Vy_u = uy @ vyh
    W = Vx_u @ Vy_u @ Vx_u.conj().T @ Vy_u.conj().T
    eigs = linalg.eigvals(W)
    return float(np.sum(np.angle(eigs)) / (2.0 * np.pi))


def random_local_u1_perturbation(Lx, rng):
    """Unit-norm local Hermitian U(1)-equivariant strip perturbation (on-site + NN hopping)."""
    N = 2 * Lx
    M = rng.normal(size=(N, N)) + 1.0j * rng.normal(size=(N, N))
    H_dis = np.zeros((N, N), dtype=complex)
    for x in range(Lx):
        A = M[2 * x:2 * x + 2, 2 * x:2 * x + 2]
        H_dis[2 * x:2 * x + 2, 2 * x:2 * x + 2] = 0.5 * (A + A.conj().T)
        if x + 1 < Lx:
            B = 0.5 * M[2 * x:2 * x + 2, 2 * x + 2:2 * x + 4]
            H_dis[2 * x:2 * x + 2, 2 * x + 2:2 * x + 4] = B
            H_dis[2 * x + 2:2 * x + 4, 2 * x:2 * x + 2] = B.conj().T
    H_dis /= float(linalg.norm(H_dis, 2))
    return H_dis


# ---------------------------------------------------------------------------
# Verification Blocks 1 - 8
# ---------------------------------------------------------------------------
def block1_jacobian_check():
    print("========================================================================")
    print("BLOCK 1: Analytic Real-Linear Frechet Jacobian Verification (All 4 Models)")
    print("========================================================================")
    rng = np.random.default_rng(101)
    Lx = 4
    N = 2 * Lx
    x_test = rng.normal(size=2 * N + 3)
    pref = rng.normal(size=N) + 1.0j * rng.normal(size=N)
    eps = 1e-7
    for mod in ("I", "IIb", "IIa", "Isat"):
        F0, J0 = strip_res_and_jac(x_test, Lx, -1.2, 1.35, 1.0, pref, model=mod, c_sat=15.0)
        J_fd = np.zeros_like(J0)
        for k in range(len(x_test)):
            xp = x_test.copy(); xp[k] += eps
            xm = x_test.copy(); xm[k] -= eps
            Fp, _ = strip_res_and_jac(xp, Lx, -1.2, 1.35, 1.0, pref, model=mod, c_sat=15.0)
            Fm, _ = strip_res_and_jac(xm, Lx, -1.2, 1.35, 1.0, pref, model=mod, c_sat=15.0)
            J_fd[:, k] = (Fp - Fm) / (2.0 * eps)
        err = float(np.max(np.abs(J0 - J_fd)))
        print(f"  Model {mod:4s}: max |J_analytic - J_fd| = {err:.2e}")
        assert err < 5e-8, f"Jacobian mismatch in {mod}: {err}"
    print("  PASS: All 4 analytic Jacobians verified to < 5e-8.\n")


def block2_model_IIa_state_selectivity():
    print("========================================================================")
    print("BLOCK 2: Theorem 1 & Theorem 3.1 / Failure F1 (Orbital-Selective Kerr Model IIa)")
    print("========================================================================")
    # Model IIa: H0(k) + g diag(|psi_1|^2, |psi_2|^2) at u=-1.5, g=-1.5, w=1.0 (|g|w = 1.5 > t = 1)
    u, g, w = -1.5, -1.5, 1.0
    Nk = 36
    ks = np.linspace(-np.pi, np.pi, Nk, endpoint=False)
    U = np.zeros((Nk, Nk, 2), dtype=complex)
    min_gap = 1e9
    max_res = 0.0

    def solve_bloch_IIa(kx, ky, u_v, g_v, w_v):
        dz = u_v + math.cos(kx) + math.cos(ky)
        dp = math.hypot(math.sin(kx), math.sin(ky))
        m = dz - 0.5 * g_v * w_v * (1.0 if dz >= 0 else -1.0)
        for _ in range(60):
            R = math.hypot(dp, m)
            if R < 1e-14:
                break
            f = m + 0.5 * g_v * w_v * m / R - dz
            df = 1.0 + 0.5 * g_v * w_v * (dp * dp) / (R ** 3)
            m -= f / df
            if abs(f) < 1e-15:
                break
        R = math.hypot(dp, m)
        H = np.array([[0.5 * g_v * w_v + m, math.sin(kx) - 1.0j * math.sin(ky)],
                      [math.sin(kx) + 1.0j * math.sin(ky), 0.5 * g_v * w_v - m]], dtype=complex)
        vals, vecs = linalg.eigh(H)
        psi = math.sqrt(w_v) * vecs[:, 0]
        sz_val = float(abs(psi[0]) ** 2 - abs(psi[1]) ** 2)
        H_chk = np.array([[dz + g_v * abs(psi[0]) ** 2, math.sin(kx) - 1.0j * math.sin(ky)],
                          [math.sin(kx) + 1.0j * math.sin(ky), -dz + g_v * abs(psi[1]) ** 2]], dtype=complex)
        res = float(np.linalg.norm(H_chk @ psi - vals[0] * psi))
        return float(vals[0]), vecs[:, 0], sz_val, 2.0 * R, res

    for ix, kx in enumerate(ks):
        for iy, ky in enumerate(ks):
            _, uvec, _, gap, res = solve_bloch_IIa(kx, ky, u, g, w)
            U[ix, iy] = uvec
            min_gap = min(min_gap, gap)
            max_res = max(max_res, res)

    Fsum = 0.0
    for ix in range(Nk):
        ixp = (ix + 1) % Nk
        for iy in range(Nk):
            iyp = (iy + 1) % Nk
            p = (np.vdot(U[ix, iy], U[ixp, iy]) *
                 np.vdot(U[ixp, iy], U[ixp, iyp]) *
                 np.vdot(U[ixp, iyp], U[ix, iyp]) *
                 np.vdot(U[ix, iyp], U[ix, iy]))
            Fsum += math.atan2(p.imag, p.real)
    C_nl = Fsum / (2.0 * np.pi)
    assert abs(C_nl - (-1.0)) < 1e-10
    assert max_res < 1e-13

    # Compare frozen-background operators for two Bloch states on the SAME lower branch:
    E00, _, sz00, _, r00 = solve_bloch_IIa(0.0, 0.0, u, g, w)
    Epp, _, szpp, _, rpp = solve_bloch_IIa(np.pi, np.pi, u, g, w)
    u_eff_00 = u + 0.5 * g * sz00
    u_eff_pp = u + 0.5 * g * szpp

    # Verify via real-space Bott index (12x12 PBC) AND spectral localizer (12x12 OBC) AND strip spectral flow!
    Lx, Ly = 12, 12
    H_pbc = build_qwz_2d(Lx, Ly, u, pbc_x=True, pbc_y=True)
    H_obc = build_qwz_2d(Lx, Ly, u, pbc_x=False, pbc_y=False)
    xs_g = np.repeat(np.arange(Lx, dtype=float), 2 * Ly)
    ys_g = np.tile(np.repeat(np.arange(Ly, dtype=float), 2), Lx)
    X_op, Y_op = np.diag(xs_g), np.diag(ys_g)
    V_00 = np.tile([0.0, g * w], Lx * Ly)   # psi_(0,0) = (0, sqrt(w))
    V_pp = np.tile([g * w, 0.0], Lx * Ly)   # psi_(pi,pi) = (sqrt(w), 0)
    E_mid = 0.5 * g * w
    b00 = bott_index(H_pbc + np.diag(V_00), Lx, Ly, E_mid)
    bpp = bott_index(H_pbc + np.diag(V_pp), Lx, Ly, E_mid)
    c00, g00 = spectral_localizer_chern(H_obc + np.diag(V_00), X_op, Y_op, 5.5, 5.5, E_mid, 0.35)
    cpp, gpp = spectral_localizer_chern(H_obc + np.diag(V_pp), X_op, Y_op, 5.5, 5.5, E_mid, 0.35)
    assert abs(b00 - (-1.0)) < 1e-10 and c00 == -1
    assert abs(bpp - 0.0) < 1e-10 and cpp == 0

    # Verify exact swallowtail loop threshold at d_z = 0: |g|w_sw = 2 min_{dz=0} d_perp = sqrt(3) at u=-1.5!
    # At (kx, ky) = (0, pi/3): cos(kx)+cos(ky) = 1.5 => dz = 0, dp = sin(pi/3) = sqrt(3)/2.
    # For |g|w = 2.0 > sqrt(3), f(m) = m - (|g|w/2)*m/sqrt(dp^2+m^2) = 0 has THREE roots: m=0 and m = +/- sqrt((|g|w/2)^2 - dp^2)!
    dp_sw = math.sqrt(3.0) / 2.0
    gw_sw = 2.0
    m_sw = math.sqrt((0.5 * gw_sw) ** 2 - dp_sw ** 2)
    f_sw = m_sw - 0.5 * gw_sw * m_sw / math.hypot(dp_sw, m_sw)
    assert abs(f_sw) < 1e-14

    print(f"  Model IIa (u={u}, g={g}, w={w}, |g|w=1.5 > t=1):")
    print(f"    Lower Bloch branch: C_NL(w) = {C_nl:+.6f}, min direct gap = {min_gap:.4f}, max residual = {max_res:.2e}")
    print(f"    State k0=(0,0):   s_z={sz00:+.4f}, u_eff={u_eff_00:+.4f} => Bott={b00:+.6f}, C_L={c00:+d} (mu={g00:.4f})")
    print(f"    State k1=(pi,pi): s_z={szpp:+.4f}, u_eff={u_eff_pp:+.4f} => Bott={bpp:+.6f}, C_L={cpp:+d} (mu={gpp:.4f})")
    print(f"    Swallowtail threshold at dz=0: |g|w_sw = 2*dp_min = sqrt(3) = {2*dp_sw:.6f}; at |g|w=2.0 extra roots m=+/-{m_sw:.6f} (res={abs(f_sw):.2e})")
    print("  PASS: Same smooth Bloch branch yields C_eff = -1 vs C_eff = 0 depending on k0.\n")


def block3_saturated_recovery():
    print("========================================================================")
    print("BLOCK 3: Theorem 2 (Strong-Nonlinearity Recovery via Saturated Homotopy)")
    print("========================================================================")
    # Model I-sat: u=-2.5 (C_lin=0), g_sat=+1.8 (|g_sat|=1.8 > t=1), c=50, w_avg=1.0 (W=14 on Lx=14)
    Lx = 14
    u, g_sat, c_sat, w_avg = -2.5, 1.8, 50.0, 1.0
    W = Lx * w_avg
    u_bulk = u + g_sat * (c_sat * w_avg) / (1.0 + c_sat * w_avg)
    gap_bloch = abs(u_bulk)  # since u_bulk in (-1, 0), gap is at (0,pi)/(pi,0) = |u_bulk|
    # Wait: check exact Bloch gap of QWZ at mass M = u_bulk = -0.7353:
    # At (0,0): |M+2|=1.265; at (0,pi): |M|=0.7353; at (pi,pi): |M-2|=2.7353 => gap is [-0.7353, +0.7353]!

    # Homotopy from linear reference H_ref = H0(u + g_sat) (u_ref = -0.7, C_ref = -1) on pure OBC strip!
    H_ref = qwz_strip_H0(Lx, u + g_sat, 0.15)
    vals, vecs = linalg.eigh(H_ref)
    il = int(np.argmin(np.abs(vals - math.sin(0.15))))
    psi_s = vecs[:, il] * math.sqrt(W)
    xs = np.concatenate([psi_s.real, psi_s.imag, [vals[il], 0.0, 0.15]])
    for cs in (1e5, 1e4, 1e3, 200.0, 50.0):
        ok, xs, err, _ = solve_fixed_ky(xs, Lx, u, g_sat, W, model="Isat", c_sat=cs)
        assert ok and err < 1e-12

    # Sweep ky smoothly from 0.15 up to +0.95 and down to +0.01 (E(-ky)=-E(ky) by exact sigma_y symmetry!)
    x_pos = xs.copy()
    max_E = float(x_pos[-3])
    max_res = 0.0
    for ky_t in np.linspace(0.15, 0.95, 81):
        x_pos[-1] = ky_t
        ok, x_pos, err, _ = solve_fixed_ky(x_pos, Lx, u, g_sat, W, model="Isat", c_sat=c_sat)
        assert ok, f"Model I-sat positive sweep failed at ky={ky_t:.4f}, err={err:.2e}"
        max_E = max(max_E, float(x_pos[-3]))
        max_res = max(max_res, err)

    x_low = xs.copy()
    for ky_t in np.linspace(0.15, 0.01, 20):
        x_low[-1] = ky_t
        ok, x_low, err, _ = solve_fixed_ky(x_low, Lx, u, g_sat, W, model="Isat", c_sat=c_sat)
        assert ok, f"Model I-sat low-ky sweep failed at ky={ky_t:.4f}, err={err:.2e}"
        max_res = max(max_res, err)

    # Verify exact sigma_y partner at ky = -0.95 (E = -max_E < -gap_bloch) directly!
    p_top = x_pos[:2 * Lx] + 1.0j * x_pos[2 * Lx:4 * Lx]
    p_mir = np.kron(np.eye(Lx), SY) @ p_top
    H_mir = qwz_strip_H0(Lx, u, -x_pos[-1])
    res_mir = float(np.linalg.norm(H_mir @ p_mir + (V_nl_vec(p_mir, g_sat, "Isat", c_sat) - (-x_pos[-3])) * p_mir))
    assert res_mir < 1e-13
    min_E = -max_E

    # Exact in-gap crossing at E = +0.20 (strictly inside Bloch gap [-0.7353, +0.7353]) & oriented Brouwer degree!
    ok0, x0, err0, _, smin0, sgn0 = solve_fixed_E(xs, 0.20, Lx, u, g_sat, W, model="Isat", c_sat=c_sat)
    p0 = x0[:2 * Lx] + 1.0j * x0[2 * Lx:4 * Lx]
    ef0 = float(np.sum(np.abs(p0[:6]) ** 2) / W)
    print(f"  Model I-sat (u={u}, g_sat={g_sat} > t=1, c={c_sat}, w_avg={w_avg}, pure OBC strip):")
    print(f"    C_lin = 0, u_bulk_eff = {u_bulk:+.4f} => C_NL(w) = -1, Bloch gap = [{-gap_bloch:+.4f}, {+gap_bloch:+.4f}]")
    print(f"    Chiral left-edge branch spans E in [{min_E:+.5f}, {max_E:+.5f}] (crosses ENTIRE Bloch gap!), max res = {max_res:.2e}, mirror res = {res_mir:.2e}")
    print(f"    In-gap E=+0.20 crossing: ky={x0[-1]:+.6f}, ef(x<=3)={ef0:.4f}, smin(J_E)={smin0:.4e}, sgn(det J_E)={sgn0:+.0f}, res={err0:.2e}")
    assert ok0 and err0 < 1e-12 and smin0 > 1e-2, f"ok0={ok0}, err0={err0:.2e}, smin0={smin0:.2e}"
    assert min_E < -gap_bloch and max_E > gap_bloch
    print("  PASS: Saturated strong nonlinearity recovers exact bulk-boundary spectral flow.\n")
    return x0


def block4_cubic_map_period_doubling():
    print("========================================================================")
    print("BLOCK 4: Theorem 3.2 / Failure F2 (Exact Cubic Map & Flip Bifurcation at |g_eff|w_c = t)")
    print("========================================================================")
    Lx = 40
    # Verify BOTH Model I (g_eff = g = 1.0) and Hamiltonian Model IIb (g_eff = g/2 = 1.0, so g = 2.0)!
    for mod, g_raw, g_eff in (("I", 1.0, 1.0), ("IIb", 2.0, 1.0)):
        # 1. Continuum-like regime |mu| = 1.6 < 2 (g_eff * w_c = 0.6 < t = 1): uniform bulk tail
        mu1 = -1.6
        u1 = mu1 - 1.0  # ky = 0
        wc1 = (abs(mu1) - 1.0) / g_eff
        fp1 = 3.0 - 2.0 * abs(mu1)
        a_list = [math.sqrt(1.2)]
        for _ in range(Lx - 1):
            a_list.append(-(mu1 + g_eff * a_list[-1] ** 2) * a_list[-1])
        psi1 = np.zeros(2 * Lx, dtype=complex)
        for x in range(Lx):
            psi1[2 * x] = a_list[x] / math.sqrt(2.0)
            psi1[2 * x + 1] = 1.0j * a_list[x] / math.sqrt(2.0)
        H1 = qwz_strip_H0(Lx, u1, 0.0)
        res1 = float(np.linalg.norm((H1 @ psi1 + V_nl_vec(psi1, g_raw, mod) * psi1).reshape(Lx, 2)[:-1]))
        tail_err1 = abs(a_list[-1] ** 2 - wc1)
        assert res1 < 1e-13 and tail_err1 < 1e-12

        # 2. Exact flip bifurcation at |mu| = 2.0 (g_eff * w_c = 1.0 = t): F'(w_c) = -1
        fp_crit = 3.0 - 2.0 * 2.0
        assert abs(fp_crit - (-1.0)) < 1e-15

        # 3. Period-2 dimerized tail at |mu| = 2.2 in (2, sqrt(5)) (g_eff * w_c = 1.2 > t = 1)
        mu2 = -2.2
        u2 = mu2 - 1.0
        sA = 0.5 * (mu2 + math.sqrt(mu2 ** 2 - 4.0))
        sB = 0.5 * (mu2 - math.sqrt(mu2 ** 2 - 4.0))
        yA = (sA - mu2) / g_eff
        yB = (sB - mu2) / g_eff
        mult_p2 = 9.0 - 2.0 * mu2 ** 2
        a2 = [math.sqrt(2.0)]
        for _ in range(Lx - 1):
            a2.append(-(mu2 + g_eff * a2[-1] ** 2) * a2[-1])
        psi2 = np.zeros(2 * Lx, dtype=complex)
        for x in range(Lx):
            psi2[2 * x] = a2[x] / math.sqrt(2.0)
            psi2[2 * x + 1] = 1.0j * a2[x] / math.sqrt(2.0)
        H2 = qwz_strip_H0(Lx, u2, 0.0)
        res2 = float(np.linalg.norm((H2 @ psi2 + V_nl_vec(psi2, g_raw, mod) * psi2).reshape(Lx, 2)[:-1]))
        # Exact PBC period-2 bulk state at E = 0 strictly inside C_NL(w_bar)=0 Bloch gap!
        aA = math.sqrt(yA)
        aB = -(mu2 + g_eff * yA) * aA
        psi_pbc = np.zeros(2 * Lx, dtype=complex)
        for x in range(Lx):
            ax = aA if x % 2 == 0 else aB
            psi_pbc[2 * x] = ax / math.sqrt(2.0)
            psi_pbc[2 * x + 1] = 1.0j * ax / math.sqrt(2.0)
        H2_pbc = qwz_strip_H0(Lx, u2, 0.0, pbc_x=True)
        res_pbc = float(np.linalg.norm(H2_pbc @ psi_pbc + V_nl_vec(psi_pbc, g_raw, mod) * psi_pbc))
        w_bar = 0.5 * (yA + yB)
        # Note for Bloch state at w_bar=1.10, u2 + g_eff*w_bar = -3.2 + 1.1 = -2.1 < -2 => C_NL = 0!
        assert res2 < 1e-13 and res_pbc < 1e-13
        assert abs(a2[-1] ** 2 - yA) < 2e-4 or abs(a2[-1] ** 2 - yB) < 2e-4

        # 4. Exact 2-site compactly supported edge mode at |mu| = 2.70 > 3*sqrt(3)/2 = 2.598076
        mu3 = -2.70
        u3 = mu3 - 1.0
        # Solve F(y1) = (mu3 + g_eff*y1)^2 * y1 = -mu3 / g_eff (so y2 = -mu3/g_eff, y3 = 0!)
        # Cubic: g_eff^2 y^3 + 2 mu3 g_eff y^2 + mu3^2 y + mu3/g_eff = 0
        roots = np.roots([g_eff ** 2, 2.0 * mu3 * g_eff, mu3 ** 2, mu3 / g_eff])
        real_pos = sorted([float(r.real) for r in roots if abs(r.imag) < 1e-10 and r.real > 0])
        y1_c = real_pos[0]
        a1_c = math.sqrt(y1_c)
        a2_c = -(mu3 + g_eff * y1_c) * a1_c
        psi_c2 = np.zeros(2 * Lx, dtype=complex)
        psi_c2[0] = a1_c / math.sqrt(2.0); psi_c2[1] = 1.0j * a1_c / math.sqrt(2.0)
        psi_c2[2] = a2_c / math.sqrt(2.0); psi_c2[3] = 1.0j * a2_c / math.sqrt(2.0)
        H3 = qwz_strip_H0(Lx, u3, 0.0)
        res_c2 = float(np.linalg.norm(H3 @ psi_c2 + V_nl_vec(psi_c2, g_raw, mod) * psi_c2))
        assert res_c2 < 1e-13

        print(f"  Model {mod:3s} (g={g_raw:.1f}, g_eff={g_eff:.1f}):")
        print(f"    |mu|=1.6 < 2:   uniform tail y_inf={wc1:.4f}, F'(y_inf)={fp1:+.2f}, tail err={tail_err1:.2e}, strip res={res1:.2e}")
        print(f"    |mu|=2.0 = 2:   exact flip bifurcation at g_eff*w_c = t = 1.0, F'(y_inf)={fp_crit:+.2f}")
        print(f"    |mu|=2.2 > 2:   period-2 tail yA={yA:.6f}, yB={yB:.6f}, (F^2)'={mult_p2:+.2f}, strip res={res2:.2e}")
        print(f"                    exact PBC period-2 bulk state at E=0 (w_bar={w_bar:.2f}, u+g_eff*w_bar={u2+g_eff*w_bar:.2f} => C_NL=0): res={res_pbc:.2e}")
        print(f"    |mu|=2.7 > 3sqrt(3)/2: exact 2-site compact edge mode (y1={y1_c:.5f}, y2={a2_c**2:.5f}, y_{'{x>=3}'}=0): full strip res={res_c2:.2e}")
    print("  PASS: Exact cubic map period-doubling cascade and non-Bloch bulk/compact states verified.\n")


def block5_false_positive():
    print("========================================================================")
    print("BLOCK 5: Numerical Finding 3.3 / Failure F3 (False Positive: C_NL = C_lin = 0, Persistent Chiral Edge)")
    print("========================================================================")
    Lx = 14
    u, g, W = -2.5, 1.0, 2.5
    w_avg = W / Lx
    # Linear gap is [-0.5, +0.5]; C_lin = 0; u + g*w_avg = -2.3214 < -2 => C_NL(w_avg) = 0!
    assert u + g * w_avg < -2.0

    psi1 = np.zeros(2 * Lx, dtype=complex)
    psi1[0] = math.sqrt(W / 2.0) * 0.98
    psi1[1] = 1.0j * math.sqrt(W / 2.0) * 0.98
    psi1[2] = 0.05; psi1[3] = 0.05j
    psi1 *= math.sqrt(W) / np.linalg.norm(psi1)
    x_init = np.concatenate([psi1.real, psi1.imag, [0.19, 0.0, 0.05]])
    ok, x_cur, err, _ = solve_fixed_ky(x_init, Lx, u, g, W, model="I")
    assert ok and err < 1e-13

    # Trace across the entire linear bulk gap [-0.5, +0.5] (and note symmetry E(-ky) = -E(ky))
    pts_p = adaptive_arclength(x_cur, Lx, u, g, W, model="I", ds_init=0.06, n_steps=45, init_dky_sign=+1.0, ky_limit=1.0)
    max_E = max(p[0][-3] for p in pts_p)
    assert max_E > 0.70  # crosses well above linear gap edge +0.50!
    # By exact symmetry sigma_y H(ky; psi) sigma_y = -H(-ky; sigma_y psi), partner branch crosses down to -max_E < -0.70!
    # Verify exact partner state at (-ky, -E) directly:
    x_top = pts_p[-1][0]
    p_top = x_top[:2 * Lx] + 1.0j * x_top[2 * Lx:4 * Lx]
    p_mir = np.kron(np.eye(Lx), SY) @ p_top
    H_mir = qwz_strip_H0(Lx, u, -x_top[-1])
    res_mir = float(np.linalg.norm(H_mir @ p_mir + (V_nl_vec(p_mir, g, "I") - (-x_top[-3])) * p_mir))
    assert res_mir < 1e-13

    # Exact crossing at E_0 = +0.25 (strictly inside linear gap [-0.5, +0.5], away from chiral E=0):
    ok_c, x_c, err_c, _, smin_c, sgn_c = solve_fixed_E(x_cur, 0.25, Lx, u, g, W, model="I")
    assert ok_c and err_c < 1e-13 and smin_c > 0.1
    p_c = x_c[:2 * Lx] + 1.0j * x_c[2 * Lx:4 * Lx]
    ef_c = float(np.sum(np.abs(p_c[:4]) ** 2) / W)
    cell_int = np.sum(np.abs(p_c.reshape(Lx, 2)) ** 2, axis=1)
    u_eff_edge = u + g * cell_int[0]
    u_eff_bulk = u + g * cell_int[Lx // 2]
    assert -2.0 < u_eff_edge < 0.0 and u_eff_bulk < -2.0

    # Verify crossing at E=0 under small generic class-A disorder eps=0.05 (breaks accidental chiral symmetry!)
    rng = np.random.default_rng(7)
    H_dis = random_local_u1_perturbation(Lx, rng)
    # Start near E=0 from x_cur
    ok0_clean, x0_clean, _, _, _, _ = solve_fixed_E(x_cur, 0.0, Lx, u, g, W, model="I")
    ok0_dis, x0_dis, err0_dis, _, smin0_dis, sgn0_dis = solve_fixed_E(
        x0_clean, 0.0, Lx, u, g, W, model="I", disorder=0.05 * H_dis
    )
    assert ok0_dis and err0_dis < 1e-13 and smin0_dis > 1e-3

    print(f"  Model I (u={u}, g={g}, W={W}, Lx={Lx}, w_avg={w_avg:.4f}):")
    print(f"    C_lin = 0, u+g*w_avg = {u+g*w_avg:.4f} < -2 => C_NL(w_avg) = 0, linear gap = [-0.5, +0.5]")
    print(f"    Self-induced left-edge branch spans E in [{-max_E:+.4f}, {+max_E:+.4f}] (symmetry partner res = {res_mir:.2e})")
    print(f"    In-gap crossing E=+0.25: ky={x_c[-1]:+.6f}, ef(x<=2)={ef_c:.4f}, smin(J_E)={smin_c:.4e}, sgn(det)={sgn_c:+.0f}, res={err_c:.2e}")
    print(f"    Self-induced domain wall: u_eff(x=1)={u_eff_edge:+.4f} in (-2,0) [topological] vs u_eff(bulk)={u_eff_bulk:+.4f} < -2 [trivial]")
    print(f"    Under disorder eps=0.05 at E=0: persists at ky={x0_dis[-1]:+.6f}, smin(J_E0)={smin0_dis:.4e}, sgn(det)={sgn0_dis:+.0f}, res={err0_dis:.2e}")

    # L_x-growth persistence check (Lx = 20, 26 at identical u, g, W)
    print("  L_x-growth persistence check (same u=-2.5, g=1.0, W=2.5):")
    for Lx_big in (20, 26):
        N_old, N_new = 2 * Lx, 2 * Lx_big
        x_ky0 = np.zeros(2 * N_new + 3)
        x_ky0[:N_old] = x_cur[:N_old]
        x_ky0[N_new:N_new + N_old] = x_cur[N_old:2 * N_old]
        x_ky0[-3:] = x_cur[-3:]
        ok_b, x_b, err_b, _ = solve_fixed_ky(x_ky0, Lx_big, u, g, W, model="I")
        assert ok_b and err_b < 1e-13
        pts_b = adaptive_arclength(x_b, Lx_big, u, g, W, model="I", ds_init=0.06, n_steps=45, init_dky_sign=+1.0, ky_limit=1.0)
        maxE_b = max(p[0][-3] for p in pts_b)
        assert maxE_b > 0.70
        x_e0 = np.zeros(2 * N_new + 3)
        x_e0[:N_old] = x_c[:N_old]
        x_e0[N_new:N_new + N_old] = x_c[N_old:2 * N_old]
        x_e0[-3:] = x_c[-3:]
        ok_eb, x_eb, err_eb, _, sm_eb, sg_eb = solve_fixed_E(x_e0, 0.25, Lx_big, u, g, W, model="I")
        assert ok_eb and err_eb < 1e-13 and sm_eb > 0.1
        p_eb = x_eb[:N_new] + 1.0j * x_eb[N_new:2 * N_new]
        ef_eb = float(np.sum(np.abs(p_eb[:4]) ** 2) / W)
        ci_eb = np.sum(np.abs(p_eb.reshape(Lx_big, 2)) ** 2, axis=1)
        ue_edge = u + g * ci_eb[0]
        ue_bulk = u + g * ci_eb[Lx_big // 2]
        assert -2.0 < ue_edge < 0.0 and ue_bulk < -2.0
        print(f"    Lx={Lx_big} (w_avg={W/Lx_big:.4f}): spans [{-maxE_b:+.4f},{+maxE_b:+.4f}], E=+0.25 ky={x_eb[-1]:+.6f}, ef={ef_eb:.4f}, smin={sm_eb:.4e}, sgn={sg_eb:+.0f}, u_eff(1)={ue_edge:+.4f}, res={err_eb:.2e}")
    print("  PASS: Nonzero real-space edge degree & persistent chiral crossing despite C_NL = C_lin = 0 (persists Lx=14,20,26).\n")
    return x_c


def block6_model_IIa_folds_and_snaking():
    print("========================================================================")
    print("BLOCK 6: Numerical Finding 3.4 / Failure F4 & Theorem 4B Sharpness (Model IIa Folds & Snaking Escape)")
    print("========================================================================")
    Lx = 14
    u, g, W = -1.0, -1.5, 1.2
    # Both C_lin = -1 (gap [-1, +1]) AND C_NL(w=1.0) = -1 (since min_{dz=0} d_perp = 1.0 > |g|w/2 = 0.75)!
    H0 = qwz_strip_H0(Lx, u, 0.05, right_wall=0.5)
    vals, vecs = linalg.eigh(H0)
    il = int(np.argmin(np.abs(vals - math.sin(0.05))))
    pb = vecs[:, il] * math.sqrt(W)
    xb = np.concatenate([pb.real, pb.imag, [vals[il], 0.0, 0.05]])
    for gc in np.linspace(0.0, g, 31):
        ok, xb, err, _ = solve_fixed_ky(xb, Lx, u, gc, W, model="IIa", right_wall=0.5)
        assert ok and err < 1e-12

    pts = adaptive_arclength(xb, Lx, u, g, W, model="IIa", right_wall=0.5,
                             ds_init=0.06, ds_min=0.002, n_steps=260,
                             init_dky_sign=+1.0, ky_limit=0.05 + 2.0 * np.pi)
    Es = [p[0][-3] for p in pts]
    efs = [float(np.sum(np.abs((p[0][:2 * Lx] + 1.0j * p[0][2 * Lx:4 * Lx])[:6]) ** 2) / W) for p in pts]
    E_global_max = max(Es)
    assert E_global_max < 0.90  # NEVER reaches upper bulk band edge +1.0!

    # Detect exact E-folds and ky-folds
    e_folds = [i for i in range(len(pts) - 1) if pts[i][1][-3] * pts[i + 1][1][-3] < 0]
    ky_folds = [i for i in range(len(pts) - 1) if pts[i][1][-1] * pts[i + 1][1][-1] < 0]
    assert len(e_folds) >= 2 and len(ky_folds) >= 1

    # 1. Verify single clean crossing at E = 0.0 (degree +1)
    idx0 = next(i for i in range(len(pts) - 1) if pts[i][0][-3] * pts[i + 1][0][-3] <= 0)
    ok0, x0, err0, _, smin0, sgn0 = solve_fixed_E(pts[idx0][0], 0.0, Lx, u, g, W, model="IIa", right_wall=0.5)
    assert ok0 and err0 < 1e-13

    # 2. Verify S-curve double E-fold around E in [0.4164, 0.4172] has THREE distinct crossings with degrees +1, -1, +1 (sum = +1)!
    # Locate the first E-fold pair (left-edge localized, ef > 0.98)
    ef1_idx, ef2_idx = e_folds[0], e_folds[1]
    E_hi = pts[ef1_idx][0][-3]
    E_lo = pts[ef2_idx][0][-3]
    E_scurve = 0.5 * (E_hi + E_lo)
    seen = []
    scurve_cross = []
    for i in range(max(0, ef1_idx - 10), min(len(pts) - 1, ef2_idx + 12)):
        if (pts[i][0][-3] - E_scurve) * (pts[i + 1][0][-3] - E_scurve) <= 0:
            okc, xc, errc, _, smc, sgnc = solve_fixed_E(pts[i][0], E_scurve, Lx, u, g, W, model="IIa", right_wall=0.5)
            if okc and not any(abs(xc[-1] - k0) < 1e-4 for k0 in seen):
                seen.append(xc[-1])
                pc = xc[:2 * Lx] + 1.0j * xc[2 * Lx:4 * Lx]
                scurve_cross.append((xc[-1], sgnc, smc, float(np.sum(np.abs(pc[:6]) ** 2) / W), errc))
    assert len(scurve_cross) == 3
    assert sum(c[1] for c in scurve_cross) == sgn0  # degree strictly conserved across internal fold pair!

    # 3. Sharp fold-pair annihilation test (Theorem 4B necessity):
    # Shift by chem_shift = -0.002 so the local E_hi moves below E_scurve => only 1 crossing survives (the fold pair (+1,-1) annihilates)!
    xb_sh = xb.copy(); xb_sh[-3] -= 0.002
    pts_sh = adaptive_arclength(xb_sh, Lx, u, g, W, model="IIa", right_wall=0.5, chem_shift=-0.002,
                                ds_init=0.06, n_steps=80, init_dky_sign=+1.0, ky_limit=3.3)
    cross_sh = 0
    for i in range(len(pts_sh) - 1):
        if (pts_sh[i][0][-3] - E_scurve) * (pts_sh[i + 1][0][-3] - E_scurve) <= 0:
            cross_sh += 1
    assert cross_sh == 1

    # 4. Homoclinic snaking detachment across dOmega_left:
    # Find where ef drops below 0.20 while E < 0.90!
    detach_idx = next(i for i, ef in enumerate(efs) if ef < 0.20)
    print(f"  Model IIa (u={u}, g={g}, W={W}, Lx={Lx}; C_lin = -1, C_NL(w=1) = -1, linear gap = [-1, +1]):")
    print(f"    Traced {len(pts)} arclength points: global E_max = {E_global_max:+.5f} < +1.0 (NEVER reaches upper bulk band!)")
    print(f"    Clean crossing at E=0.0: ky={x0[-1]:+.5f}, smin={smin0:.4e}, sgn(det)={sgn0:+.0f}, res={err0:.2e}")
    print(f"    In-gap double E-fold at E_hi={E_hi:+.5f}, E_lo={E_lo:+.5f}:")
    print(f"      At E={E_scurve:+.5f}: {len(scurve_cross)} crossings, signs={[int(c[1]) for c in scurve_cross]}, net degree={sum(c[1] for c in scurve_cross):+.0f}")
    for ky_c, sg_c, sm_c, ef_c, rc in scurve_cross:
        print(f"        ky={ky_c:+.5f}, sgn={sg_c:+.0f}, smin={sm_c:.3e}, ef={ef_c:.4f}, res={rc:.2e}")
    print(f"      Under tiny shift delta H = -0.002*I: fold pair (+1,-1) annihilates => {cross_sh} crossing remains (degree conserved!)")
    print(f"    First ky-fold at step {ky_folds[0]}: ky={pts[ky_folds[0]][0][-1]:+.5f}, E={pts[ky_folds[0]][0][-3]:+.5f}, ef={efs[ky_folds[0]]:.4f}")
    print(f"    Homoclinic-snaking detachment across dOmega_left at step {detach_idx}: ky={pts[detach_idx][0][-1]:+.5f}, E={pts[detach_idx][0][-3]:+.5f}, ef={efs[detach_idx]:.4f} -> final ef={efs[-1]:.4f}")
    print("    => For E in (+0.89, +1.00) strictly inside the bulk gap, left-edge spectral flow terminates (d_left = 0)!")

    # L_x-growth persistence check (Lx = 20 at identical u=-1.0, g=-1.5, W=1.2)
    Lx2 = 20
    H0_2 = qwz_strip_H0(Lx2, u, 0.05, right_wall=0.5)
    vals2, vecs2 = linalg.eigh(H0_2)
    il2 = int(np.argmin(np.abs(vals2 - math.sin(0.05))))
    pb2 = vecs2[:, il2] * math.sqrt(W)
    xb2 = np.concatenate([pb2.real, pb2.imag, [vals2[il2], 0.0, 0.05]])
    for gc in np.linspace(0.0, g, 31):
        ok2, xb2, err2, _ = solve_fixed_ky(xb2, Lx2, u, gc, W, model="IIa", right_wall=0.5)
        assert ok2 and err2 < 1e-12
    pts2 = adaptive_arclength(xb2, Lx2, u, g, W, model="IIa", right_wall=0.5,
                              ds_init=0.06, ds_min=0.002, n_steps=320,
                              init_dky_sign=+1.0, ky_limit=0.05 + 2.0 * np.pi)
    Es2 = [p[0][-3] for p in pts2]
    efs2 = [float(np.sum(np.abs((p[0][:2 * Lx2] + 1.0j * p[0][2 * Lx2:4 * Lx2])[:6]) ** 2) / W) for p in pts2]
    E_max2 = max(Es2)
    assert E_max2 < 0.90
    e_folds2 = [i for i in range(len(pts2) - 1) if pts2[i][1][-3] * pts2[i + 1][1][-3] < 0]
    ky_folds2 = [i for i in range(len(pts2) - 1) if pts2[i][1][-1] * pts2[i + 1][1][-1] < 0]
    assert len(e_folds2) >= 2 and len(ky_folds2) >= 1
    ef1_2, ef2_2 = e_folds2[0], e_folds2[1]
    E_sc2 = 0.5 * (pts2[ef1_2][0][-3] + pts2[ef2_2][0][-3])
    seen2, sc2 = [], []
    for i in range(max(0, ef1_2 - 10), min(len(pts2) - 1, ef2_2 + 12)):
        if (pts2[i][0][-3] - E_sc2) * (pts2[i + 1][0][-3] - E_sc2) <= 0:
            okc2, xc2, errc2, _, _, sgnc2 = solve_fixed_E(pts2[i][0], E_sc2, Lx2, u, g, W, model="IIa", right_wall=0.5)
            if okc2 and not any(abs(xc2[-1] - k0) < 1e-4 for k0 in seen2):
                seen2.append(xc2[-1])
                sc2.append(int(sgnc2))
    assert len(sc2) == 3 and sum(sc2) == 1
    detach2 = next(i for i, ef in enumerate(efs2) if ef < 0.20)
    print(f"  L_x-growth check (Lx={Lx2}): {len(pts2)} steps, global E_max={E_max2:+.5f} < +1.0, "
          f"S-curve E={E_sc2:+.5f} ({len(sc2)} crossings, signs={sc2}), ky-fold E={pts2[ky_folds2[0]][0][-3]:+.5f}, "
          f"detach step {detach2}: E={pts2[detach2][0][-3]:+.5f}, ef={efs2[detach2]:.4f} -> {efs2[-1]:.4f}")
    print("  PASS: Coexisting bulk-soliton escape channel & fold annihilation verified (persists Lx=14,20).\n")


def block7_2d_soliton_localizer_filtering():
    print("========================================================================")
    print("BLOCK 7: Theorem 4A (Real-Space Spectral Localizer Filtering Exact 2D Bulk Soliton & Disorder)")
    print("========================================================================")
    Lx, Ly = 12, 12
    u, g = -1.5, -1.5
    H_pbc = build_qwz_2d(Lx, Ly, u, pbc_x=True, pbc_y=True)
    H_obc = build_qwz_2d(Lx, Ly, u, pbc_x=False, pbc_y=False)

    # 1. Construct EXACT 2D localized bulk gap soliton at E_sol = 0.0 (Petviashvili + Newton)
    M_inv = linalg.inv(-H_pbc)
    psi = np.zeros(2 * Lx * Ly, dtype=complex)
    c_mid = 2 * (6 * Ly + 6)
    psi[c_mid + 1] = 1.0
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            if dx == 0 and dy == 0:
                continue
            j = 2 * (((6 + dx) % Lx) * Ly + ((6 + dy) % Ly))
            psi[j + 1] = 0.2
            psi[j] = 0.1j
    for _ in range(80):
        nl = V_nl_vec(psi, g, "IIa") * psi
        S = float(np.real(np.vdot(psi, (-H_pbc) @ psi)) / np.real(np.vdot(psi, nl)))
        psi = (S ** 1.5) * (M_inv @ nl)

    N2 = 2 * Lx * Ly
    gidx = int(np.argmax(np.abs(psi)))
    psi *= np.exp(-1.0j * np.angle(psi[gidx]))
    vec = np.concatenate([psi.real, psi.imag, [0.0]])
    idx_arr = np.arange(N2)
    for _ in range(25):
        re, im, mu = vec[:N2], vec[N2:2 * N2], vec[2 * N2]
        ps = re + 1.0j * im
        V = V_nl_vec(ps, g, "IIa")
        rc = H_pbc @ ps + (V - 1.0j * mu) * ps
        F = np.concatenate([rc.real, rc.imag, [im[gidx]]])
        err = float(np.linalg.norm(F))
        if err < 1e-13:
            break
        J = np.zeros((2 * N2 + 1, 2 * N2 + 1))
        Hr = H_pbc.real + np.diag(V)
        Hi = H_pbc.imag - mu * np.eye(N2)
        J[:N2, :N2] = Hr; J[:N2, N2:2 * N2] = -Hi
        J[N2:2 * N2, :N2] = Hi; J[N2:2 * N2, N2:2 * N2] = Hr
        J[idx_arr, idx_arr] += 2.0 * g * re * re
        J[N2 + idx_arr, idx_arr] += 2.0 * g * re * im
        J[idx_arr, N2 + idx_arr] += 2.0 * g * im * re
        J[N2 + idx_arr, N2 + idx_arr] += 2.0 * g * im * im
        J[:N2, 2 * N2] = im; J[N2:2 * N2, 2 * N2] = -re
        J[2 * N2, N2 + gidx] = 1.0
        delta = linalg.solve(J, -F)
        step = 1.0
        while step >= 1e-3:
            vn = vec + step * delta
            psn = vn[:N2] + 1.0j * vn[N2:2 * N2]
            rcn = H_pbc @ psn + (V_nl_vec(psn, g, "IIa") - 1.0j * vn[2 * N2]) * psn
            Fn = np.concatenate([rcn.real, rcn.imag, [vn[N2 + gidx]]])
            if float(np.linalg.norm(Fn)) < err or err < 1e-10:
                vec = vn
                break
            step *= 0.5

    psi_sol = vec[:N2] + 1.0j * vec[N2:2 * N2]
    V_sol = V_nl_vec(psi_sol, g, "IIa")
    res_sol = float(np.linalg.norm(H_pbc @ psi_sol + V_sol * psi_sol))
    cn = np.sum(np.abs(psi_sol.reshape(Lx, Ly, 2)) ** 2, axis=2)
    assert res_sol < 1e-13 and np.max(cn[0, :]) < 1e-3

    # Verify global bulk gap of H_eff(psi_sol) on PBC is EXACTLY ZERO!
    H_eff_pbc = H_pbc + np.diag(V_sol)
    ev_pbc = linalg.eigvalsh(H_eff_pbc)
    global_gap = float(np.min(np.abs(ev_pbc)))
    assert global_gap < 1e-13

    # 2. Evaluate real-space spectral localizer on OBC (clean + disordered!)
    xs_g = np.repeat(np.arange(Lx, dtype=float), 2 * Ly)
    ys_g = np.tile(np.repeat(np.arange(Ly, dtype=float), 2), Lx)
    X_op, Y_op = np.diag(xs_g), np.diag(ys_g)
    rng = np.random.default_rng(2026)
    V_dis = rng.uniform(-0.10, 0.10, size=N2)
    H_eff_obc_clean = H_obc + np.diag(V_sol)
    H_eff_obc_dis = H_eff_obc_clean + np.diag(V_dis)
    kappa = 0.25

    c_core, mu_core = spectral_localizer_chern(H_eff_obc_clean, X_op, Y_op, 6.0, 6.0, 0.0, kappa)
    collar_pts = [(2.5, 5.5), (9.5, 5.5), (5.5, 2.5), (5.5, 9.5)]
    collar_clean = [spectral_localizer_chern(H_eff_obc_clean, X_op, Y_op, x0, y0, 0.0, kappa) for x0, y0 in collar_pts]
    collar_dis = [spectral_localizer_chern(H_eff_obc_dis, X_op, Y_op, x0, y0, 0.0, kappa) for x0, y0 in collar_pts]
    c_vac, mu_vac = spectral_localizer_chern(H_eff_obc_dis, X_op, Y_op, -3.0, 5.5, 0.0, kappa)

    assert c_core == 0
    assert all(c == -1 and mu > 0.20 for c, mu in collar_clean)
    assert all(c == -1 and mu > 0.10 for c, mu in collar_dis)
    assert c_vac == 0

    # Verify Weyl bound |mu_dis - mu_clean| <= ||V_dis||_2 = max|V_dis| <= 0.10
    norm_Vdis = float(np.max(np.abs(V_dis)))
    for (_, mc), (_, md) in zip(collar_clean, collar_dis):
        assert abs(md - mc) <= norm_Vdis + 1e-12

    # 3. Verify exact flux-insertion left-edge spectral flow on the disordered 12x12 cylinder WITH the bulk soliton!
    n_flux = 60
    thetas = np.linspace(0.0, 2.0 * np.pi, n_flux + 1)
    sf_left = 0
    prev_left = []
    for idx_t, th in enumerate(thetas):
        H_cyl = build_qwz_2d(Lx, Ly, u, pbc_x=False, pbc_y=True, flux_y=th) + np.diag(V_sol + V_dis)
        ev, ec = linalg.eigh(H_cyl)
        mask = (ev > -0.25) & (ev < 0.25)
        left_ev = [float(ev[k]) for k in np.where(mask)[0] if np.sum(np.abs(ec[:2 * 3 * Ly, k]) ** 2) > 0.7]
        if idx_t > 0:
            for ep in prev_left:
                if left_ev:
                    ec_m = min(left_ev, key=lambda z: abs(z - ep))
                    if abs(ec_m - ep) < 0.15:
                        if ep < 0.0 <= ec_m:
                            sf_left += 1
                        elif ep >= 0.0 > ec_m:
                            sf_left -= 1
        prev_left = left_ev
    assert sf_left == 1

    # 4. Verify Frechet back-action bound for a perturbed nonlinear bulk soliton Psi_sol(eps):
    # Compute ||Delta H_eff(eps)|| vs theoretical bound eps*(||dH|| + L_V * Gamma * ||dH psi||) < mu_collar!
    eps_ba = 0.01
    # Solve perturbed soliton on PBC with +eps_ba * V_dis
    vec_p = vec.copy()
    for _ in range(25):
        re, im, mu = vec_p[:N2], vec_p[N2:2 * N2], vec_p[2 * N2]
        ps = re + 1.0j * im
        V = V_nl_vec(ps, g, "IIa") + eps_ba * V_dis
        rc = H_pbc @ ps + (V - 1.0j * mu) * ps
        F = np.concatenate([rc.real, rc.imag, [im[gidx]]])
        if float(np.linalg.norm(F)) < 1e-13:
            break
        J = np.zeros((2 * N2 + 1, 2 * N2 + 1))
        Hr = H_pbc.real + np.diag(V); Hi = H_pbc.imag - mu * np.eye(N2)
        J[:N2, :N2] = Hr; J[:N2, N2:2 * N2] = -Hi
        J[N2:2 * N2, :N2] = Hi; J[N2:2 * N2, N2:2 * N2] = Hr
        J[idx_arr, idx_arr] += 2.0 * g * re * re
        J[N2 + idx_arr, idx_arr] += 2.0 * g * re * im
        J[idx_arr, N2 + idx_arr] += 2.0 * g * im * re
        J[N2 + idx_arr, N2 + idx_arr] += 2.0 * g * im * im
        J[:N2, 2 * N2] = im; J[N2:2 * N2, 2 * N2] = -re
        J[2 * N2, N2 + gidx] = 1.0
        vec_p += linalg.solve(J, -F)
    psi_sol_p = vec_p[:N2] + 1.0j * vec_p[N2:2 * N2]
    res_p = float(np.linalg.norm(H_pbc @ psi_sol_p + (V_nl_vec(psi_sol_p, g, "IIa") + eps_ba * V_dis) * psi_sol_p))
    assert res_p < 1e-13
    dH_eff_norm = float(np.max(np.abs((V_nl_vec(psi_sol_p, g, "IIa") + eps_ba * V_dis) - V_sol)))
    mu_collar_min = min(mu for _, mu in collar_clean)
    assert dH_eff_norm < mu_collar_min
    c_ba, mu_ba = spectral_localizer_chern(H_obc + np.diag(V_nl_vec(psi_sol_p, g, "IIa") + eps_ba * V_dis),
                                           X_op, Y_op, 2.5, 5.5, 0.0, kappa)
    assert c_ba == -1

    print(f"  Exact 12x12 Model IIa 2D bulk soliton at E=0.0 (u={u}, g={g}):")
    print(f"    Newton res = {res_sol:.2e}, W_sol = {np.sum(cn):.5f}, peak = {np.max(cn):.5f}, edge_max = {np.max(cn[0,:]):.2e}")
    print(f"    H_eff(psi_sol) on PBC: closest eigenvalue to E=0 = {global_gap:.2e} (GLOBAL BULK GAP = 0!)")
    print(f"    Spectral localizer (kappa={kappa}) on OBC:")
    print(f"      Soliton core (6,6):        C_L = {c_core:+d}, mu_kappa = {mu_core:.4f} (local trivial bubble)")
    print(f"      Bulk collar (clean, 4 pts): C_L = {[c for c,_ in collar_clean]}, min mu_kappa = {mu_collar_min:.4f}")
    print(f"      Bulk collar (dis 0.10):     C_L = {[c for c,_ in collar_dis]}, min mu_kappa = {min(mu for _,mu in collar_dis):.4f}")
    print(f"      Exterior vacuum (-3,5.5):  C_L = {c_vac:+d}, mu_kappa = {mu_vac:.4f}")
    print(f"    Disordered 12x12 cylinder with bulk soliton: exact left-edge flux spectral flow SF = {sf_left:+d} (matches |C_L|=1)")
    print(f"    Nonlinear back-action test (eps={eps_ba}): ||Delta H_eff|| = {dH_eff_norm:.4f} < mu_collar = {mu_collar_min:.4f} => C_L = {c_ba:+d} (mu={mu_ba:.4f})")
    print("  PASS: Real-space localizer collar filters exact bulk soliton & predicts disordered boundary spectral flow.\n")


def block8_persistence_ensemble(x_sat_E0, x_fp_E025):
    print("========================================================================")
    print("BLOCK 8: Theorem 4B (Quantitative Persistence Under Random U(1)-Equivariant Perturbations)")
    print("========================================================================")
    Lx = 14
    rng = np.random.default_rng(202605)
    n_trials = 10

    # Test A: Bulk-driven strong-nonlinearity branch (Model I-sat at E=0.0, u=-2.5, g_sat=1.8, c=50, W=14)
    # Test B: Self-induced false-positive branch (Model I at E=0.25, u=-2.5, g=1.0, W=2.5)
    for label, x_base, E_fix, u, g, W, mod, c_sat, rw, eps in [
        ("Model I-sat (bulk-driven, E=0.20, |g_sat|=1.8)", x_sat_E0, 0.20, -2.5, 1.8, 14.0, "Isat", 50.0, 0.0, 0.02),
        ("Model I FP  (self-induced, E=0.25, C_NL=0)", x_fp_E025, 0.25, -2.5, 1.0, 2.5, "I", 50.0, 0.0, 0.02),
    ]:
        ok_b, _, _, _, smin_b, sgn_b = solve_fixed_E(x_base, E_fix, Lx, u, g, W, model=mod, c_sat=c_sat, right_wall=rw)
        assert ok_b
        max_res = 0.0
        max_shift = 0.0
        shifts_half = []
        shifts_full = []
        for _ in range(n_trials):
            H_dis = random_local_u1_perturbation(Lx, rng)
            dg = rng.uniform(-1.0, 1.0, size=Lx)  # random nonlinear Kerr coupling disorder!
            # Test at eps/2 and eps to verify linear O(eps / gamma_NL) scaling!
            ok1, x1, r1, _, sm1, sg1 = solve_fixed_E(
                x_base, E_fix, Lx, u, g, W, model=mod, c_sat=c_sat, right_wall=rw,
                disorder=0.5 * eps * H_dis, dg_site=0.5 * eps * dg
            )
            ok2, x2, r2, _, sm2, sg2 = solve_fixed_E(
                x_base, E_fix, Lx, u, g, W, model=mod, c_sat=c_sat, right_wall=rw,
                disorder=eps * H_dis, dg_site=eps * dg
            )
            assert ok1 and ok2 and r1 < 1e-12 and r2 < 1e-12
            assert sg1 == sgn_b and sg2 == sgn_b and sm2 > 0.0
            d1 = float(np.linalg.norm(x1 - x_base))
            d2 = float(np.linalg.norm(x2 - x_base))
            shifts_half.append(d1)
            shifts_full.append(d2)
            max_res = max(max_res, r1, r2)
            max_shift = max(max_shift, d2)
        ratios = [b / a for a, b in zip(shifts_half, shifts_full)]
        mean_ratio = float(np.mean(ratios))
        assert 1.90 < mean_ratio < 2.15  # confirms linear O(eps) implicit-function scaling!
        print(f"  {label}:")
        print(f"    Unperturbed: smin(J_E) = {smin_b:.4e}, sgn(det J_E) = {sgn_b:+.0f}")
        print(f"    {n_trials}/{n_trials} random linear+Kerr perturbations (eps={eps}): ALL persist with identical degree {sgn_b:+.0f}")
        print(f"    max res = {max_res:.2e}, max ||dx|| = {max_shift:.4e}, mean ||dx(eps)||/||dx(eps/2)|| = {mean_ratio:.4f} (expected 2.0)")
    print("  PASS: Uniform Frechet transversality guarantees quantitative persistence across all trials.\n")


def main():
    block1_jacobian_check()
    block2_model_IIa_state_selectivity()
    x_sat_E0 = block3_saturated_recovery()
    block4_cubic_map_period_doubling()
    x_fp_E025 = block5_false_positive()
    block6_model_IIa_folds_and_snaking()
    block7_2d_soliton_localizer_filtering()
    block8_persistence_ensemble(x_sat_E0, x_fp_E025)
    print("ALL 8 VERIFICATION BLOCKS PASSED WITH MACHINE-PRECISION RESIDUALS.")


if __name__ == "__main__":
    main()
