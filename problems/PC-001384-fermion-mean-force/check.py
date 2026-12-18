"""Certified hybridization checks: narrow-band rational enclosure and broad flat-band continuum."""
import math
from fractions import Fraction as F
from math import factorial as fac
import numpy as np


# ---------------------------------------------------------------------------
# Part 1: Narrow-band rational enclosure check (exact rational arithmetic)
# ---------------------------------------------------------------------------
def series(x, step):
    n = 48
    s = sum(F(x ** k, fac(k * step)) for k in range(n))
    rem = F(x ** n, fac(n * step))
    r = F(x * fac(n * step), fac(n * step + step))
    if r >= 1:
        raise ValueError
    return s, s + rem / (1 - r)


def calc_narrow_rational():
    e, E = series(1, 1)
    r, R = 1 / E ** 2, 1 / e ** 2
    a, A = series(9, 2)
    b, B = series(10, 2)
    z, Z = 1 + r + 2 * b / E, 1 + R + 2 * B / e
    p, P = z / (z + 2 + 2 * A), Z / (Z + 2 + 2 * a)
    y, Y = 2 * (1 + r), 2 * (1 + R)
    q = y / (4 + y) + 9 * (2 * (1 - R) - Y) / (4 + y) ** 2
    Q = Y / (4 + Y) + 9 * (2 * (1 - r) - y) / (4 + Y) ** 2

    def out(lo, hi):
        return (lo * 10 ** 6).__floor__(), (hi * 10 ** 6).__ceil__()

    print("[Part 1: Narrow-band rational enclosure ([-1e-4, 1e-4], lam=3, beta=1)]")
    print("spectator probability in millionths", out(p, P))
    print("second order in millionths", out(q, Q))
    print("continuum gap in millionths", out(p - Q - F(18, 10000), P - q + F(18, 10000)))
    tail = F(3 ** 18, fac(18)) / (1 - F(9, 19 * 20))
    print("order 16 trace-distance error below one millionth", tail < F(1, 10 ** 6))
    if not (p > Q + F(18, 10000) + F(67, 1000) and tail < F(1, 10 ** 6)):
        raise ArithmeticError


# ---------------------------------------------------------------------------
# Part 2: Genuine broad flat-band continuum evaluation & independent checks
# ---------------------------------------------------------------------------
def gauss_jacobi_01(q, p_exp):
    """Exact q-point Gauss-Jacobi quadrature on [0, 1] for weight u^{p_exp} du via Golub-Welsch."""
    if q == 1:
        u = np.array([1.0 / (p_exp + 2.0)])
        w = np.array([1.0 / (p_exp + 1.0)])
        return u, w
    k = np.arange(q, dtype=np.float64)
    diag = np.empty(q, dtype=np.float64)
    diag[0] = p_exp / (p_exp + 2.0)
    if q > 1:
        kk = k[1:]
        diag[1:] = (p_exp ** 2) / ((2.0 * kk + p_exp) * (2.0 * kk + p_exp + 2.0))
    km = k[:-1]
    off = (2.0 * (km + 1.0) * (km + p_exp + 1.0)) / (
        (2.0 * km + p_exp + 2.0) * np.sqrt((2.0 * km + p_exp + 1.0) * (2.0 * km + p_exp + 3.0))
    )
    J = np.diag(diag) + np.diag(off, 1) + np.diag(off, -1)
    evals, evecs = np.linalg.eigh(J)
    u = 0.5 * (1.0 + evals)
    w = (evecs[0, :] ** 2) / (p_exp + 1.0)
    return u, w


def build_flatband_kernel_cheb(beta, W, M_J, n_gl=48, deg=18):
    """Exact continuum kernel K(s) and fast Chebyshev surrogate on [0, beta] accurate to < 1e-14."""
    ug, wg = gauss_jacobi_01(n_gl, 0)  # [0, 1]
    xg = W * (2.0 * ug - 1.0)
    w_measure = M_J * wg
    denom = 1.0 + np.exp(-beta * xg)

    def K_gl(s):
        s_arr = np.asarray(s, dtype=np.float64)
        vals = np.exp(-np.outer(s_arr.ravel(), xg)) @ (w_measure / denom)
        return vals.reshape(s_arr.shape)

    j_nodes = np.arange(deg + 1, dtype=np.float64)
    theta = np.pi * (j_nodes + 0.5) / (deg + 1)
    s_cheb = 0.5 * beta * (1.0 + np.cos(theta))
    f_cheb = K_gl(s_cheb)
    # Fit T_n(z) coefficients on z = 2*s/beta - 1
    z_cheb = np.cos(theta)
    coeffs = np.zeros(deg + 1, dtype=np.float64)
    for n in range(deg + 1):
        coeffs[n] = (2.0 / (deg + 1)) * np.sum(f_cheb * np.cos(n * theta))
    coeffs[0] *= 0.5

    s_test = np.linspace(0.0, beta, 501)
    cheb_vals = np.polynomial.chebyshev.chebval(2.0 * s_test / beta - 1.0, coeffs)
    max_err = float(np.max(np.abs(cheb_vals - K_gl(s_test))))
    assert max_err < 1e-14, f"Chebyshev kernel fit error too large: {max_err}"

    def K_fast(s):
        z = (2.0 / beta) * s - 1.0
        return np.polynomial.chebyshev.chebval(z, coeffs)

    return K_gl, K_fast, max_err


def exact_matsubara_ref(beta, W, M_J, lam, eps_s, n_mats=60000):
    k = np.arange(n_mats, dtype=np.float64)
    wk = (2.0 * k + 1.0) * np.pi / beta
    wt = wk + (lam ** 2 * M_J / W) * np.arctan(W / wk)
    log_prod = float(np.sum(np.log((wt ** 2 + eps_s ** 2) / (wk ** 2 + eps_s ** 2))))
    tail_sum = (2.0 * lam ** 2 * M_J * beta ** 2 / (np.pi ** 2)) * (1.0 / (4.0 * n_mats))
    Zs = (1.0 + math.exp(-beta * eps_s)) * math.exp(log_prod + tail_sum)
    n1s = 1.0 / (1.0 + math.exp(beta * eps_s)) - (2.0 / beta) * float(
        np.sum(eps_s / (wt ** 2 + eps_s ** 2) - eps_s / (wk ** 2 + eps_s ** 2))
    )
    return Zs, n1s


def exact_bath_ed_ref(beta, W, M_J, lam, eps_s, Nb=200):
    ub, wb = gauss_jacobi_01(Nb, 0)
    xb = W * (2.0 * ub - 1.0)
    w_m = M_J * wb
    Hsp = np.zeros((Nb + 1, Nb + 1), dtype=np.float64)
    Hsp[0, 0] = eps_s
    Hsp[np.arange(1, Nb + 1), np.arange(1, Nb + 1)] = xb
    coup = lam * np.sqrt(w_m)
    Hsp[0, 1:] = coup
    Hsp[1:, 0] = coup
    ev, ec = np.linalg.eigh(Hsp)
    logZs = float(np.sum(np.logaddexp(0.0, -beta * ev)) - np.sum(np.logaddexp(0.0, -beta * xb)))
    f_ev = 1.0 / (1.0 + np.exp(beta * ev))
    n1s = float(np.sum((ec[0, :] ** 2) * f_ev))
    return math.exp(logZs), n1s


def R_2k_continuum(k, beta, lam, eps_s, q_pts, K_fn):
    """Exact 2k-dim ordered-simplex quadrature with Duffy Gauss-Jacobi nodes and Wick determinant."""
    if k == 0:
        Z0 = 1.0 + math.exp(-beta * eps_s)
        return Z0, math.exp(-beta * eps_s)
    d = 2 * k
    nodes_1d, weights_1d = [], []
    for j in range(1, d + 1):
        u, wu = gauss_jacobi_01(q_pts, d - j)
        nodes_1d.append(u)
        weights_1d.append(wu)
    grids = np.meshgrid(*nodes_1d, indexing="ij")
    u_all = np.stack([g.ravel() for g in grids], axis=1)
    w_all = np.full(len(u_all), beta ** d, dtype=np.float64)
    for j in range(d):
        w_j = np.broadcast_to(weights_1d[j].reshape([1] * j + [q_pts] + [1] * (d - 1 - j)), [q_pts] * d).ravel()
        w_all *= w_j
    t = np.empty_like(u_all)
    t[:, 0] = beta * u_all[:, 0]
    for j in range(1, d):
        t[:, j] = t[:, j - 1] * u_all[:, j]
    tau_A = np.sum(t[:, 0::2] - t[:, 1::2], axis=1)
    tau_B = beta - tau_A
    Npts = len(t)
    MA = np.empty((Npts, k, k), dtype=np.float64)
    MB = np.empty((Npts, k, k), dtype=np.float64)
    for a in range(k):
        ta = t[:, 2 * a]
        for b in range(k):
            tb = t[:, 2 * b + 1]
            if a <= b:
                dt = ta - tb
                MA[:, a, b] = K_fn(beta - dt)
                MB[:, a, b] = K_fn(dt)
            else:
                dt = tb - ta
                MA[:, a, b] = -K_fn(dt)
                MB[:, a, b] = -K_fn(beta - dt)
    detA = np.linalg.det(MA)
    detB = np.linalg.det(MB)
    lam2k = lam ** (2 * k)
    valA = lam2k * float(np.sum(w_all * np.exp(-eps_s * tau_A) * detA))
    valB = lam2k * float(np.sum(w_all * np.exp(-eps_s * tau_B) * detB))
    return valA + valB, valB


def test_broad_flatband():
    # Self-check Golub-Welsch Gauss-Jacobi moments
    for p_exp in range(9):
        u, w = gauss_jacobi_01(5, p_exp)
        for deg in range(10):
            err = abs(float(np.sum(w * (u ** deg))) - 1.0 / (deg + p_exp + 1))
            assert err < 1e-14, f"Gauss-Jacobi moment failed: p={p_exp}, deg={deg}, err={err}"

    beta, W, M_J, U = 1.0, 1.0, 1.0, 2.0
    K_gl, K_fast, cheb_err = build_flatband_kernel_cheb(beta, W, M_J)
    print(f"\n[Part 2: Broad flat-band continuum J=[-1,1], beta=1.0, U=2.0, M_J=1.0 (cheb_err={cheb_err:.2e})]")

    # Precompute unit-coupling terms R_{2k}(lam=1)
    q_map = {0: 1, 1: 8, 2: 6, 3: 5, 4: 4}
    terms = {}
    for k in range(5):
        r0_1, r0_n = R_2k_continuum(k, beta, 1.0, 0.0, q_map[k], K_fast)
        r1_1, r1_n = R_2k_continuum(k, beta, 1.0, U, q_map[k], K_fast)
        terms[k] = (r0_1, r0_n, r1_1, r1_n)

    # Order-8 quadrature refinement check (q=4 vs q=5 at eps_s=0 and U)
    r0_1_q5, r0_n_q5 = R_2k_continuum(4, beta, 1.0, 0.0, 5, K_fast)
    r1_1_q5, r1_n_q5 = R_2k_continuum(4, beta, 1.0, U, 5, K_fast)
    quad_diff_unit = max(
        abs(r0_1_q5 - terms[4][0]),
        abs(r0_n_q5 - terms[4][1]),
        abs(r1_1_q5 - terms[4][2]),
        abs(r1_n_q5 - terms[4][3]),
    )
    print(f"  Order-8 quadrature check (q=4 vs q=5, 390625 nodes): max |dR_8(lam=1)|={quad_diff_unit:.2e}")
    assert quad_diff_unit < 1e-10

    Z_free = 2.0 + (1.0 + math.exp(-beta * U))
    for lam in (1.2, 1.5):
        Z0_ex, n1_0_ex = exact_matsubara_ref(beta, W, M_J, lam, 0.0)
        Z1_ex, n1_1_ex = exact_matsubara_ref(beta, W, M_J, lam, U)
        Z0_ed, n1_0_ed = exact_bath_ed_ref(beta, W, M_J, lam, 0.0, Nb=200)
        Z1_ed, n1_1_ed = exact_bath_ed_ref(beta, W, M_J, lam, U, Nb=200)
        p2_ex = Z1_ex / (Z0_ex + Z1_ex)
        p2_ed = Z1_ed / (Z0_ed + Z1_ed)
        n1_ex = (Z0_ex * n1_0_ex + Z1_ex * n1_1_ex) / (Z0_ex + Z1_ex)
        n1_ed = (Z0_ed * n1_0_ed + Z1_ed * n1_1_ed) / (Z0_ed + Z1_ed)
        assert abs(p2_ex - p2_ed) < 1e-13 and abs(n1_ex - n1_ed) < 1e-13

        rho_unnorm_ex = np.array(
            [Z0_ex * (1.0 - n1_0_ex), Z0_ex * n1_0_ex, Z1_ex * (1.0 - n1_1_ex), Z1_ex * n1_1_ex]
        )
        rho_ex = rho_unnorm_ex / (Z0_ex + Z1_ex)

        print(f"\n  Case lam={lam:.1f} (lam^2*M_J={lam**2 * M_J:.2f}, a={beta*lam*math.sqrt(M_J):.2f}):")
        print(f"    Matsubara exact: <n2>={p2_ex:.10f}, <n1>={n1_ex:.10f}")
        print(f"    200-mode GL ED : <n2>={p2_ed:.10f}, <n1>={n1_ed:.10f} (ref diff={max(abs(p2_ex-p2_ed), abs(n1_ex-n1_ed)):.2e})")

        # Weak-coupling normalized 2nd-order Taylor expansion in lam^2: rho(0) + lam^2 d/d(lam^2) rho|_0
        r0_0, n0_0, r1_0, n1_0 = terms[0]
        r0_2, n0_2, r1_2, n1_2 = terms[1]
        v0 = np.array([r0_0 - n0_0, n0_0, r1_0 - n1_0, n1_0]) / Z_free
        v2 = np.array([r0_2 - n0_2, n0_2, r1_2 - n1_2, n1_2]) / Z_free
        rho_taylor2 = v0 + (lam ** 2) * (v2 - float(np.sum(v2)) * v0)
        p2_t2 = float(rho_taylor2[2] + rho_taylor2[3])
        dtr_t2 = 0.5 * float(np.sum(np.abs(rho_taylor2 - rho_ex)))
        print(f"    Weak 2nd-order Taylor: <n2>={p2_t2:.10f} (|<n2> err|={abs(p2_t2-p2_ex):.2e}, D_tr={dtr_t2:.2e})")

        cumZ0, cumN0, cumZ1, cumN1 = 0.0, 0.0, 0.0, 0.0
        a_prm = beta * lam * math.sqrt(M_J)
        for k in range(5):
            r0_1, r0_n, r1_1, r1_n = terms[k]
            w = lam ** (2 * k)
            cumZ0 += w * r0_1
            cumN0 += w * r0_n
            cumZ1 += w * r1_1
            cumN1 += w * r1_n
            rho_unnorm_k = np.array([cumZ0 - cumN0, cumN0, cumZ1 - cumN1, cumN1])
            rho_k = rho_unnorm_k / (cumZ0 + cumZ1)
            p2_k = cumZ1 / (cumZ0 + cumZ1)
            n1_k = (cumN0 + cumN1) / (cumZ0 + cumZ1)
            d_tr = 0.5 * float(np.sum(np.abs(rho_k - rho_ex)))
            unnorm_err = float(np.sum(np.abs(rho_unnorm_k - rho_unnorm_ex))) / Z_free
            tail = (a_prm ** (2 * k + 2) / fac(2 * k + 2)) / (
                1.0 - (a_prm ** 2) / ((2 * k + 3) * (2 * k + 4))
            )
            q_err8 = (lam ** 8) * 4.0 * quad_diff_unit / Z_free if k == 4 else 0.0
            assert unnorm_err <= tail + 1e-12
            if tail < 1.0:
                assert d_tr <= tail + 1e-12
            print(
                f"    Order {2*k:2d} (q={q_map[k]}): <n2>={p2_k:.10f}, <n1>={n1_k:.10f}, "
                f"D_tr={d_tr:.2e}, unnorm_err={unnorm_err:.2e} <= cert {tail:.2e}"
                + (f" (+quad {q_err8:.2e})" if k == 4 else "")
            )

    # Check Theorem 2 discrete-vs-continuum trace-distance bound at Nb=8, lam=1.5
    Nb_c = 8
    lam_c = 1.5
    uc, wc = gauss_jacobi_01(Nb_c, 0)
    xc = W * (2.0 * uc - 1.0)
    wc_m = M_J * wc
    denom_c = 1.0 + np.exp(-beta * xc)
    s_grid, ws_grid = gauss_jacobi_01(64, 0)
    s_pts = beta * s_grid
    K_cont_pts = K_gl(s_pts)
    K_disc_pts = np.exp(-np.outer(s_pts, xc)) @ (wc_m / denom_c)
    thm2_rhs = (lam_c ** 2) * beta * beta * float(np.sum(ws_grid * np.abs(K_cont_pts - K_disc_pts)))
    Z0_d, n1_0_d = exact_bath_ed_ref(beta, W, M_J, lam_c, 0.0, Nb=Nb_c)
    Z1_d, n1_1_d = exact_bath_ed_ref(beta, W, M_J, lam_c, U, Nb=Nb_c)
    Z0_ex, n1_0_ex = exact_matsubara_ref(beta, W, M_J, lam_c, 0.0)
    Z1_ex, n1_1_ex = exact_matsubara_ref(beta, W, M_J, lam_c, U)
    rho_d = np.array([Z0_d * (1 - n1_0_d), Z0_d * n1_0_d, Z1_d * (1 - n1_1_d), Z1_d * n1_1_d]) / (Z0_d + Z1_d)
    rho_ex = np.array([Z0_ex * (1 - n1_0_ex), Z0_ex * n1_0_ex, Z1_ex * (1 - n1_1_ex), Z1_ex * n1_1_ex]) / (Z0_ex + Z1_ex)
    dtr_disc = 0.5 * float(np.sum(np.abs(rho_d - rho_ex)))
    assert dtr_disc <= thm2_rhs + 1e-15
    print(f"\n  Theorem 2 discretization check (Nb=8 vs continuum, lam=1.5): D_tr={dtr_disc:.2e} <= bound {thm2_rhs:.2e}")


calc_narrow_rational()
test_broad_flatband()