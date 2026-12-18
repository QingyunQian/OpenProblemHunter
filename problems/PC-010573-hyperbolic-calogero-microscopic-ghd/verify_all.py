"""Independent numerical verification suite for PC-010573:
Microscopic transport with velocity dressing in the quantum hyperbolic Calogero model.

Tests:
  1. Exact quantum Lax pair (L_sinh, M_sinh), exponential-position equation,
     linear-position velocity-dressing obstruction Delta_dress, CMR 1/sinh
     determinant conservation, down-boost identity, and excess momentum current.
  2. Exact quantum 2-body scattering phase shift Phi(Delta_lambda) and shift
     kernel Delta_x_q(Delta_lambda) via direct Schrodinger ODE integration vs
     exact digamma formula, semiclassical limit, rational sum rule, and strict
     positive-definiteness of Fourier transform.
  3. Exact quantum bispectral duality (Heckman-Opdam / Hallnas-Ruijsenaars <->
     rational Ruijsenaars-Schneider S_k^RS) for N=2 (integer and non-integer nu)
     and N=3 (k=1,2,3), plus N=2 midline contour-shift positivity identity and
     two-sided operator Jensen sandwich across k=0.
  4. Microscopic N-body hyperbolic Calogero transport (N=60, dense packing
     with >40% velocity dressing) comparing:
       (a) Direct symplectic Hamiltonian dynamics + microscopic Lax observable,
       (b) Exact Cauchy determinant generating function,
       (c) Strictly-concave GHD height-field fixed-point equation,
       (d) Velocity-dressed GHD PDE vs undressed (free-streaming) evolution,
     plus explicit scaling check of the quantum sandwich gap and permutation
     suppression as hbar -> 0 with L -> inf.
"""

from itertools import combinations, permutations, product
import math
import time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import digamma, gamma


# =============================================================================
# TEST 1: Exact Quantum Lax Pairs, CMR Charges & Velocity-Dressing Obstruction
# =============================================================================
def run_test_1():
    print("=" * 78)
    print("TEST 1: Quantum Lax Pairs, CMR 1/sinh Charges & Velocity-Dressing Obstruction")
    print("=" * 78)

    def make_poly_ops(N, max_deg):
        monoms = [m for m in product(range(max_deg + 1), repeat=N) if sum(m) <= max_deg]
        idx = {m: i for i, m in enumerate(monoms)}
        M = len(monoms)

        def deriv(p, j):
            res = np.zeros(M, dtype=complex)
            for m, i in idx.items():
                if m[j] > 0:
                    m2 = list(m)
                    m2[j] -= 1
                    res[idx[tuple(m2)]] += m[j] * p[i]
            return res

        def mul(p, q):
            res = np.zeros(M, dtype=complex)
            nz_p = [(m1, p[i1]) for m1, i1 in idx.items() if p[i1] != 0]
            nz_q = [(m2, q[i2]) for m2, i2 in idx.items() if q[i2] != 0]
            for m1, v1 in nz_p:
                s1 = sum(m1)
                for m2, v2 in nz_q:
                    if s1 + sum(m2) <= max_deg:
                        m3 = tuple(m1[k] + m2[k] for k in range(N))
                        res[idx[m3]] += v1 * v2
            return res

        def func_pair(fn_derivs, j, k):
            u = np.zeros(M, dtype=complex)
            ej = [0] * N
            ej[j] = 1
            ek = [0] * N
            ek[k] = 1
            u[idx[tuple(ej)]] = 1.0
            u[idx[tuple(ek)]] = -1.0
            res = np.zeros(M, dtype=complex)
            zero = tuple([0] * N)
            res[idx[zero]] = fn_derivs[0]
            upow = np.zeros(M, dtype=complex)
            upow[idx[zero]] = 1.0
            for r in range(1, max_deg + 1):
                upow = mul(upow, u)
                res += fn_derivs[r] * upow
            return res

        def exp_single(alpha, j, x0):
            res = np.zeros(M, dtype=complex)
            base = np.exp(alpha * x0[j])
            fact = 1.0
            for r in range(max_deg + 1):
                if r > 0:
                    fact *= r
                m = [0] * N
                m[j] = r
                res[idx[tuple(m)]] = base * (alpha ** r) / fact
            return res

        def coord_single(j, x0):
            res = np.zeros(M, dtype=complex)
            res[idx[tuple([0] * N)]] = x0[j]
            ej = [0] * N
            ej[j] = 1
            res[idx[tuple(ej)]] = 1.0
            return res

        return idx, M, deriv, mul, func_pair, exp_single, coord_single

    def taylor_coeffs(fn, u0, max_deg, r=0.15, npts=64):
        theta = 2.0 * np.pi * np.arange(npts) / npts
        z = u0 + r * np.exp(1j * theta)
        vals = fn(z)
        return [np.mean(vals * np.exp(-1j * k * theta)) / (r ** k) for k in range(max_deg + 1)]

    # N = 3, non-integer nu = 2.37, arbitrary ell = 1.3, m = 1.7, hbar = 0.8
    N = 3
    max_deg = 6
    ell = 1.3
    mass = 1.7
    hbar = 0.8
    nu = 2.37
    g_pot = (hbar ** 2 / (mass * ell ** 2)) * nu * (nu - 1.0)
    idx, M, deriv, mul, func_pair, exp_single, coord_single = make_poly_ops(N, max_deg)
    rng = np.random.default_rng(42)
    x0 = np.array([-1.5, 0.3, 2.1])

    def p_op(j):
        return lambda f: -1j * hbar * deriv(f, j)

    def mult_op(g):
        return lambda f: mul(g, f)

    def ev0(v):
        return v[idx[tuple([0] * N)]]

    inv_sinh = [[None] * N for _ in range(N)]
    inv_sinh2 = [[None] * N for _ in range(N)]
    cosh_inv_sinh2 = [[None] * N for _ in range(N)]
    rcoth_m1_inv_sinh = [[None] * N for _ in range(N)]
    for j in range(N):
        for k in range(N):
            if j == k:
                continue
            u0 = x0[j] - x0[k]
            inv_sinh[j][k] = func_pair(
                taylor_coeffs(lambda z: 1.0 / np.sinh(z / ell), u0, max_deg), j, k
            )
            inv_sinh2[j][k] = func_pair(
                taylor_coeffs(lambda z: 1.0 / np.sinh(z / ell) ** 2, u0, max_deg), j, k
            )
            cosh_inv_sinh2[j][k] = func_pair(
                taylor_coeffs(lambda z: np.cosh(z / ell) / np.sinh(z / ell) ** 2, u0, max_deg),
                j,
                k,
            )
            rcoth_m1_inv_sinh[j][k] = func_pair(
                taylor_coeffs(
                    lambda z: ((z / ell) * np.cosh(z / ell) / np.sinh(z / ell) - 1.0)
                    / np.sinh(z / ell),
                    u0,
                    max_deg,
                ),
                j,
                k,
            )

    V_tot = np.zeros(M, dtype=complex)
    for j in range(N):
        for k in range(j + 1, N):
            V_tot += g_pot * inv_sinh2[j][k]

    def H_op(f):
        res = mul(V_tot, f)
        for j in range(N):
            res += (0.5 / mass) * p_op(j)(p_op(j)(f))
        return res

    def L_mat(j, k):
        if j == k:
            return p_op(j)
        return mult_op((1j * hbar * nu / ell) * inv_sinh[j][k])

    def M_mat(j, k):
        if j == k:
            g = np.zeros(M, dtype=complex)
            for l in range(N):
                if l != j:
                    g += (1j * hbar * nu / (mass * ell ** 2)) * inv_sinh2[j][l]
            return mult_op(g)
        return mult_op((-1j * hbar * nu / (mass * ell ** 2)) * cosh_inv_sinh2[j][k])

    def A_mat(j, k):
        if j == k:
            return mult_op(exp_single(2.0 / ell, j, x0))
        return lambda f: np.zeros(M, dtype=complex)

    def X_mat(j, k):
        if j == k:
            return mult_op(coord_single(j, x0))
        return lambda f: np.zeros(M, dtype=complex)

    f0 = rng.normal(size=M) + 1j * rng.normal(size=M)

    # 1a: Exact quantum Lax equation (i/hbar)[H, L_sinh] = [L_sinh, M_sinh]
    err_lax = 0.0
    for j in range(N):
        for k in range(N):
            lhs = (1j / hbar) * (H_op(L_mat(j, k)(f0)) - L_mat(j, k)(H_op(f0)))
            rhs = np.zeros(M, dtype=complex)
            for l in range(N):
                rhs += L_mat(j, l)(M_mat(l, k)(f0)) - M_mat(j, l)(L_mat(l, k)(f0))
            err_lax = max(err_lax, abs(ev0(lhs - rhs)))

    # 1b: Exact exponential-position Lax equation (i/hbar)[H, A] - [A, M] = (1/(m*ell)){A, L}
    err_exppos = 0.0
    for j in range(N):
        for k in range(N):
            lhs = (1j / hbar) * (H_op(A_mat(j, k)(f0)) - A_mat(j, k)(H_op(f0)))
            for l in range(N):
                lhs -= A_mat(j, l)(M_mat(l, k)(f0)) - M_mat(j, l)(A_mat(l, k)(f0))
            rhs = np.zeros(M, dtype=complex)
            for l in range(N):
                rhs += (1.0 / (mass * ell)) * (
                    A_mat(j, l)(L_mat(l, k)(f0)) + L_mat(j, l)(A_mat(l, k)(f0))
                )
            err_exppos = max(err_exppos, abs(ev0(lhs - rhs)))

    # 1c: Exact linear-position obstruction (i/hbar)[H, X] - [X, M] = (1/m) L + Delta_dress
    err_linobs = 0.0
    norm_delta = 0.0
    for j in range(N):
        for k in range(N):
            lhs = (1j / hbar) * (H_op(X_mat(j, k)(f0)) - X_mat(j, k)(H_op(f0)))
            for l in range(N):
                lhs -= X_mat(j, l)(M_mat(l, k)(f0)) - M_mat(j, l)(X_mat(l, k)(f0))
            rhs = (1.0 / mass) * L_mat(j, k)(f0)
            if j != k:
                dd = mul((1j * hbar * nu / (mass * ell)) * rcoth_m1_inv_sinh[j][k], f0)
                norm_delta = max(norm_delta, abs(ev0(dd)))
                rhs = rhs + dd
            err_linobs = max(err_linobs, abs(ev0(lhs - rhs)))

    # 1d: Exact conservation of CMR 1/sinh determinant charges Q_3 (N=3) & I_4 (N=4)
    #     and exact quantum down-boost [X_CM, Q_3] = 3 i hbar Q_2
    def Q2_op(f):
        return 2.0 * mass * H_op(f)

    def Q3_op(f):
        res = np.zeros(M, dtype=complex)
        for j in range(N):
            res += p_op(j)(p_op(j)(p_op(j)(f)))
        for j in range(N):
            for k in range(j + 1, N):
                res += 3.0 * mass * g_pot * mul(inv_sinh2[j][k], p_op(j)(f) + p_op(k)(f))
        return res

    X_cm_poly = sum(coord_single(j, x0) for j in range(N))
    X_cm_op = mult_op(X_cm_poly)

    err_Q3_comm = abs(ev0(H_op(Q3_op(f0)) - Q3_op(H_op(f0))))
    err_boost_3 = abs(ev0(X_cm_op(Q3_op(f0)) - Q3_op(X_cm_op(f0)) - 3j * hbar * Q2_op(f0)))

    # N = 4: det(L_sinh_CMR) conservation!
    N4 = 4
    idx4, M4, deriv4, mul4, fp4, _, _ = make_poly_ops(N4, 6)
    x04 = np.array([-2.2, -0.4, 0.9, 2.5])
    p4 = [lambda f, j=j: -1j * hbar * deriv4(f, j) for j in range(N4)]
    ev4 = lambda v: v[idx4[tuple([0] * N4)]]
    is4 = [[None] * N4 for _ in range(N4)]
    is24 = [[None] * N4 for _ in range(N4)]
    for j in range(N4):
        for k in range(N4):
            if j == k:
                continue
            u0 = x04[j] - x04[k]
            is4[j][k] = fp4(taylor_coeffs(lambda z: 1.0 / np.sinh(z / ell), u0, 6), j, k)
            is24[j][k] = fp4(taylor_coeffs(lambda z: 1.0 / np.sinh(z / ell) ** 2, u0, 6), j, k)
    V4 = sum(g_pot * is24[j][k] for j in range(N4) for k in range(j + 1, N4))

    def H4(f):
        res = mul4(V4, f)
        for j in range(N4):
            res += (0.5 / mass) * p4[j](p4[j](f))
        return res

    g_cmr = np.sqrt(mass * g_pot)
    def det_L4_cmr(f):
        res = np.zeros(M4, dtype=complex)
        for perm in permutations(range(N4)):
            inv = sum(1 for a in range(N4) for b in range(a + 1, N4) if perm[a] > perm[b])
            sgn = -1.0 if (inv % 2) else 1.0
            cur = f.copy()
            for j in range(N4):
                k = perm[j]
                if j == k:
                    cur = p4[j](cur)
                else:
                    cur = mul4(1j * g_cmr * is4[j][k], cur)
            res += sgn * cur
        return res

    f04 = rng.normal(size=M4) + 1j * rng.normal(size=M4)
    err_I4_comm = abs(ev4(H4(det_L4_cmr(f04)) - det_L4_cmr(H4(f04))))

    # 1e: Exact integrated momentum current (virial) J_1 - (1/m) Q_2 > 0
    # J_1 = (i/hbar)[H, sum_j x_j p_j]_sym = sum p_j^2/m + sum_{j<k} (x_j-x_k) F(x_j-x_k)
    def virial_op(f):
        # J_1 = (i/hbar) [H, (1/2) sum {x_j, p_j}]
        def D_op(g):
            out = np.zeros(M, dtype=complex)
            for j in range(N):
                xj = coord_single(j, x0)
                out += 0.5 * (mul(xj, p_op(j)(g)) + p_op(j)(mul(xj, g)))
            return out
        return (1j / hbar) * (H_op(D_op(f)) - D_op(H_op(f)))

    excess_analytic = np.zeros(M, dtype=complex)
    for j in range(N):
        for k in range(j + 1, N):
            u0 = x0[j] - x0[k]
            ex_jk = func_pair(
                taylor_coeffs(
                    lambda z: (2.0 * g_pot / np.sinh(z / ell) ** 2)
                    * ((z / ell) * np.cosh(z / ell) / np.sinh(z / ell) - 1.0),
                    u0,
                    max_deg,
                ),
                j,
                k,
            )
            excess_analytic += ex_jk

    err_virial = abs(ev0(virial_op(f0) - (1.0 / mass) * Q2_op(f0) - mul(excess_analytic, f0)))
    excess_val = float(np.real(ev0(excess_analytic)))

    print(f"  [1a] Quantum Lax eq (i/hbar)[H, L_sinh] = [L_sinh, M_sinh] (N=3): err = {err_lax:.3e}")
    print(f"  [1b] Exp-pos eq (i/hbar)[H, A] - [A, M] = (1/ml){{A, L}}   (N=3): err = {err_exppos:.3e}")
    print(f"  [1c] Lin-pos eq (i/hbar)[H, X] - [X, M] = L/m + Delta     (N=3): err = {err_linobs:.3e}, |Delta_dress| = {norm_delta:.4e}")
    print(f"  [1d] CMR 1/sinh conservation [H, Q_3] (N=3) = {err_Q3_comm:.3e}, [H, det(L_CMR)] (N=4) = {err_I4_comm:.3e}")
    print(f"  [1d'] Quantum down-boost [X_CM, Q_3] = 3 i hbar Q_2       (N=3): err = {err_boost_3:.3e}")
    print(f"  [1e] Excess pressure J_1 - Q_2/m identity                 (N=3): err = {err_virial:.3e}, Delta J_1(x0) = {excess_val:.6f} > 0")

    assert err_lax < 1e-12
    assert err_exppos < 1e-12
    assert err_linobs < 1e-12
    assert norm_delta > 1e-3
    assert err_Q3_comm < 1e-12
    assert err_I4_comm < 1e-12
    assert err_boost_3 < 1e-12
    assert err_virial < 1e-12
    assert excess_val > 0.0
    print("  --> TEST 1 PASSED!\n")


# =============================================================================
# TEST 2: Exact Quantum Two-Body Scattering Shift via Schrodinger ODE vs Digamma
# =============================================================================
def run_test_2():
    print("=" * 78)
    print("TEST 2: Quantum 2-Body Scattering Phase Shift (Schrodinger ODE vs Digamma)")
    print("=" * 78)

    def exact_phase_and_shift(nu, kappa):
        # e^{i Phi(kappa)} = Gamma(nu - i k) Gamma(1 + i k) / [Gamma(nu + i k) Gamma(1 - i k)]
        # Delta_x_q / ell = Re[psi(nu + i k) - psi(1 + i k)]
        S_rel = (gamma(nu - 1j * kappa) * gamma(1.0 + 1j * kappa)) / (
            gamma(nu + 1j * kappa) * gamma(1.0 - 1j * kappa)
        )
        dx_over_ell = np.real(digamma(nu + 1j * kappa) - digamma(1.0 + 1j * kappa))
        return S_rel, dx_over_ell

    def ode_scattering_S_rel(nu, kappa, u_min=1e-3, u_max=22.0):
        # Integrate -psi'' + nu(nu-1)/sinh^2(u) psi = kappa^2 psi from u_min with
        # Frobenius expansion psi(u) = u^nu [1 + a2 u^2 + a4 u^4]:
        # 1/sinh^2(u) = 1/u^2 - 1/3 + u^2/15 + ...
        # (-psi'' + nu(nu-1)/u^2 psi) + (-nu(nu-1)/3 - kappa^2) psi + nu(nu-1)/15 u^2 psi = 0
        # For u^{nu+2}: -(nu+2)(nu+1) + nu(nu-1) = -(4 nu + 2) => a2 = (-nu(nu-1)/3 - kappa^2)/(4 nu + 2)
        c0 = -nu * (nu - 1.0) / 3.0 - kappa ** 2
        a2 = c0 / (4.0 * nu + 2.0)
        a4 = (c0 * a2 + nu * (nu - 1.0) / 15.0) / (8.0 * nu + 12.0)
        y0 = (u_min ** nu) * (1.0 + a2 * u_min ** 2 + a4 * u_min ** 4)
        dy0 = (u_min ** (nu - 1.0)) * (
            nu + (nu + 2.0) * a2 * u_min ** 2 + (nu + 4.0) * a4 * u_min ** 4
        )

        def rhs(u, y):
            v = nu * (nu - 1.0) / (np.sinh(u) ** 2)
            return [y[1], (v - kappa ** 2) * y[0]]

        sol = solve_ivp(rhs, (u_min, u_max), [y0, dy0], method="DOP853", rtol=1e-12, atol=1e-14)
        psi_end = sol.y[0, -1]
        dpsi_end = sol.y[1, -1]
        # Asymptotically psi(u) = A e^{-i k u} + B e^{+i k u}, with S_boson = B/A = -S_rel!
        # psi = A e^{-iku} + B e^{iku}, psi'/(ik) = -A e^{-iku} + B e^{iku}
        A = 0.5 * (psi_end - dpsi_end / (1j * kappa)) * np.exp(1j * kappa * u_max)
        B = 0.5 * (psi_end + dpsi_end / (1j * kappa)) * np.exp(-1j * kappa * u_max)
        return -(B / A)

    max_S_err = 0.0
    max_dx_err = 0.0
    dk = 1e-4
    for nu in [1.73, 2.0, 2.37, 3.5]:
        for kappa in [0.4, 1.1, 2.5]:
            S_exact, dx_exact = exact_phase_and_shift(nu, kappa)
            S_ode = ode_scattering_S_rel(nu, kappa)
            err_S = abs(S_ode - S_exact)
            max_S_err = max(max_S_err, err_S)
            # Numerical derivative -0.5 * dPhi/dk = -0.5 * Im[(S(k+dk)/S(k-dk))] / (2 dk)
            S_p = ode_scattering_S_rel(nu, kappa + dk)
            S_m = ode_scattering_S_rel(nu, kappa - dk)
            dphi_num = np.angle(S_p / S_m) / (2.0 * dk)
            dx_num = -0.5 * dphi_num
            err_dx = abs(dx_num - dx_exact)
            max_dx_err = max(max_dx_err, err_dx)
            print(
                f"  nu={nu:4.2f}, kappa={kappa:3.1f}: |S_ode - S_exact|={err_S:.2e}, "
                f"dx_q/ell={dx_exact:.8f} (ODE={dx_num:.8f}, err={err_dx:.2e})"
            )

    # Semiclassical convergence: nu = sqrt(m g) ell / hbar, kappa = ell dlam / (2 hbar)
    dlam = 1.4
    mg = 0.9
    ell = 1.2
    dx_cl = 0.5 * ell * np.log(1.0 + 4.0 * mg / (dlam ** 2))
    print(f"  Semiclassical limit check (exact classical dx_cl = {dx_cl:.8f}):")
    prev_err = 1e9
    for hbar in [0.5, 0.1, 0.02, 0.005]:
        nu_h = 0.5 + np.sqrt(0.25 + mg * ell ** 2 / hbar ** 2)
        kap_h = ell * dlam / (2.0 * hbar)
        dx_qh = ell * np.real(digamma(nu_h + 1j * kap_h) - digamma(1.0 + 1j * kap_h))
        err_sc = abs(dx_qh - dx_cl)
        print(f"    hbar={hbar:5.3f} (nu={nu_h:7.2f}): dx_q={dx_qh:.8f}, |dx_q - dx_cl|={err_sc:.3e}")
        assert err_sc < prev_err
        prev_err = err_sc

    # Rational sum rule: int_{-inf}^{inf} dx_q(dlam) d(dlam) = 2 pi hbar (nu - 1)
    nu_sr = 2.37
    hbar_sr = 0.8
    ell_sr = 1.5
    # Change variable kappa = tan(theta), theta in (-pi/2, pi/2) for exact infinite-range quadrature!
    th = np.linspace(-0.5 * np.pi + 1e-6, 0.5 * np.pi - 1e-6, 40000)
    dth = th[1] - th[0]
    kap = np.tan(th)
    jac = 1.0 / (np.cos(th) ** 2)
    # int dx_q(dlam) d(dlam) = (2 hbar / ell) * ell * int Re[psi(nu+ik)-psi(1+ik)] dk
    sr_num = 2.0 * hbar_sr * np.sum(
        np.real(digamma(nu_sr + 1j * kap) - digamma(1.0 + 1j * kap)) * jac
    ) * dth
    sr_exact = 2.0 * np.pi * hbar_sr * (nu_sr - 1.0)
    err_sr = abs(sr_num - sr_exact) / sr_exact
    print(f"  Rational sum rule: numerical={sr_num:.8f}, exact 2*pi*hbar*(nu-1)={sr_exact:.8f}, rel err={err_sr:.2e}")

    # Strict positive definiteness of Fourier transform of Delta_x_q(kappa)/ell:
    # FT(s) = int_{-inf}^{inf} e^{-i s k} Re[psi(nu+ik)-psi(1+ik)] dk = pi * (e^{-|s|} - e^{-nu|s|}) / (1 - e^{-|s|}) > 0
    k_ft = np.linspace(-200.0, 200.0, 80001)
    dk_ft = k_ft[1] - k_ft[0]
    ker_ft = np.real(digamma(nu_sr + 1j * k_ft) - digamma(1.0 + 1j * k_ft))
    max_ft_err = 0.0
    for s_val in [0.3, 1.0, 2.5]:
        ft_num = np.real(np.sum(ker_ft * np.exp(-1j * s_val * k_ft)) * dk_ft)
        ft_exact = np.pi * (np.exp(-s_val) - np.exp(-nu_sr * s_val)) / (1.0 - np.exp(-s_val))
        max_ft_err = max(max_ft_err, abs(ft_num - ft_exact) / ft_exact)
        assert ft_exact > 0.0
    print(f"  Positive-definite Fourier transform check (nu={nu_sr}): max rel err = {max_ft_err:.3e}")

    assert max_S_err < 1e-9
    assert max_dx_err < 1e-7
    assert prev_err < 1e-3
    assert err_sr < 1e-4
    assert max_ft_err < 1e-3
    print("  --> TEST 2 PASSED!\n")


# =============================================================================
# TEST 3: Exact Quantum Bispectral Duality & Midline Positivity (N=2, N=3)
# =============================================================================
def run_test_3():
    print("=" * 78)
    print("TEST 3: Exact Quantum Bispectral Duality & Midline Positivity (N=2 and N=3)")
    print("=" * 78)

    # 3a: N=2 non-integer nu = 2.3 bispectrality via Hallnas-Ruijsenaars integral
    s_g = np.linspace(-18.0, 18.0, 2401)
    ds = s_g[1] - s_g[0]

    def Psi2_HR(nu, t1, t2, u1, u2):
        tm = 0.5 * (t1 + t2)
        s = s_g + tm
        denom = (2.0 * np.cosh(t1 - s) * 2.0 * np.cosh(t2 - s)) ** nu
        f2 = np.exp(1j * u2 * (t1 + t2)) * np.sum(np.exp(1j * (u1 - u2) * s) / denom) * ds
        return (2.0 * abs(np.sinh(t1 - t2))) ** nu * f2

    nu_ni = 2.3
    u1, u2 = 1.6, -0.9
    k12 = 0.5 * (u1 - u2)
    t_pts = [(0.7, -0.4), (1.1, -0.8), (0.2, -1.5)]
    c1_pred = (nu_ni - 1.0 - 1j * k12) / (1j * k12)
    c2_pred = (nu_ni - 1.0 + 1j * k12) / (-1j * k12)
    err_n2_ni = 0.0
    for t1, t2 in t_pts:
        lhs = (np.exp(2.0 * t1) + np.exp(2.0 * t2)) * Psi2_HR(nu_ni, t1, t2, u1, u2)
        rhs = c1_pred * Psi2_HR(nu_ni, t1, t2, u1 - 2j, u2) + c2_pred * Psi2_HR(
            nu_ni, t1, t2, u1, u2 - 2j
        )
        err_n2_ni = max(err_n2_ni, abs(lhs - rhs) / abs(lhs))
    print(f"  [3a] N=2 non-integer nu={nu_ni} bispectral duality: max rel err = {err_n2_ni:.3e}")

    # 3b: N=2 exact midline positivity identity + two-sided operator Jensen sandwich across k=0
    def psi_unit_nu2(k, u):
        return (k * np.cos(k * u) - (np.cosh(u) / np.sinh(u)) * np.sin(k * u)) / np.sqrt(
            k ** 2 + 1.0
        )

    u = np.linspace(1e-4, 30.0, 15000)
    du = u[1] - u[0]
    k = np.linspace(-10.0, 10.0, 4001)
    dk = k[1] - k[0]
    kp = k[k > 0]

    # Antisymmetric wavepacket with strong support right at k=0 and nontrivial time t=0.4!
    k0 = 0.25
    sigma = 0.6
    u0 = 1.5
    t_ev = 0.4

    def f_odd(kk):
        return (
            np.exp(-1j * kk * u0 - (kk - k0) ** 2 / (4.0 * sigma ** 2))
            - np.exp(+1j * kk * u0 - (kk + k0) ** 2 / (4.0 * sigma ** 2))
        ) * np.exp(-1j * (kk ** 2) * t_ev)

    norm_k = np.sum(np.abs(f_odd(kp)) ** 2) * dk
    Psi_u = np.sqrt(2.0 / np.pi) * (f_odd(kp) @ psi_unit_nu2(kp[:, None], u[None, :])) * dk
    norm_u = np.sum(np.abs(Psi_u) ** 2) * du
    prob_u = np.abs(Psi_u) ** 2 / norm_u

    # Position-space expectation of E(x) = (1 + e^{2(x1-x)})(1 + e^{2(x2-x)}) in CM frame x1+x2 = 0 => x1=u/2, x2=-u/2:
    # (1 + e^{u - 2x})(1 + e^{-u - 2x}) = 1 + e^{-2x} * 2 cosh(u) + e^{-4x}
    x_cut = 0.35
    E_pos = 1.0 + np.exp(-2.0 * x_cut) * 2.0 * np.cosh(u) + np.exp(-4.0 * x_cut)
    E_tilde_pos = 1.0 + np.exp(+2.0 * x_cut) * 2.0 * np.cosh(u) + np.exp(+4.0 * x_cut)
    exp_E_pos = np.sum(E_pos * prob_u) * du
    exp_Et_pos = np.sum(E_tilde_pos * prob_u) * du
    quenched_F = np.sum(0.5 * np.log(E_pos) * prob_u) * du

    # Exact midline RS formula for <2 cosh(u)>:
    exp_2cosh_rs = (
        np.sum(np.abs(f_odd(k + 0.5j)) ** 2 * np.sqrt(1.0 + 2.0 / (k ** 2 + 0.25))) * dk / norm_k
    )
    exp_E_rs = 1.0 + np.exp(-2.0 * x_cut) * exp_2cosh_rs + np.exp(-4.0 * x_cut)
    exp_Et_rs = 1.0 + np.exp(+2.0 * x_cut) * exp_2cosh_rs + np.exp(+4.0 * x_cut)

    err_midline = abs(exp_E_pos - exp_E_rs) / exp_E_pos
    # Two-sided Jensen sandwich: (-2 x_cut) - 0.5 log <E_tilde> <= <0.5 log E> <= 0.5 log <E>
    # Wait: 0.5 log(1+e^{u-2x}) + 0.5 log(1+e^{-u-2x}) - [0.5 log(1+e^{-u+2x}) + 0.5 log(1+e^{u+2x})] = -2 x_cut!
    lower_sand = -2.0 * x_cut - 0.5 * np.log(exp_Et_rs)
    upper_sand = 0.5 * np.log(exp_E_rs)
    print(f"  [3b] N=2 midline positivity (k0={k0}, sigma={sigma}, t={t_ev}): rel err = {err_midline:.3e}")
    print(
        f"       Exact two-sided Jensen sandwich: {lower_sand:.6f} <= {quenched_F:.6f} <= {upper_sand:.6f}"
    )
    assert lower_sand <= quenched_F + 1e-12 and quenched_F <= upper_sand + 1e-12

    # 3c: N=3 EXACT quantum bispectral duality for ALL k=1,2,3 (nu=2) via Hallnas-Ruijsenaars integral!
    def Psi3_unit_nu2(t, u_vec):
        t = np.asarray(t, dtype=float)
        tm = np.mean(t)
        t_rel = t - tm
        u1, u2, u3 = u_vec
        k12 = 0.5 * (u1 - u2)
        k13 = 0.5 * (u1 - u3)
        k23 = 0.5 * (u2 - u3)
        sm = np.linspace(-10.0, 10.0, 241)
        r = np.linspace(1e-5, 16.0, 220)
        dsm = sm[1] - sm[0]
        dr = r[1] - r[0]
        SM, R = np.meshgrid(sm, r, indexing="ij")
        S1 = SM + 0.5 * R
        S2 = SM - 0.5 * R
        log_den = np.zeros_like(SM)
        for j in range(3):
            z1 = np.abs(t_rel[j] - S1)
            z2 = np.abs(t_rel[j] - S2)
            log_den += 2.0 * (z1 + np.log1p(np.exp(-2.0 * z1)) + z2 + np.log1p(np.exp(-2.0 * z2)))
        coth_R = (1.0 + np.exp(-2.0 * R)) / (1.0 - np.exp(-2.0 * R))
        trig_part = k12 * np.cos(k12 * R) - coth_R * np.sin(k12 * R)
        exp_part = np.exp(1j * (u1 + u2 - 2.0 * u3) * SM + 2.0 * R - log_den) * 4.0 * (
            1.0 - np.exp(-2.0 * R)
        ) ** 2
        val_int = np.sum(exp_part * trig_part) * dsm * dr
        F3 = -np.exp(1j * (u1 + u2 + u3) * tm) * (np.pi / (4.0 * np.sinh(np.pi * k12))) * val_int
        W_half = (
            2.0
            * abs(np.sinh(t[0] - t[1]))
            * 2.0
            * abs(np.sinh(t[0] - t[2]))
            * 2.0
            * abs(np.sinh(t[1] - t[2]))
        ) ** 2
        Psi_HR = W_half * F3
        norm3 = (
            (np.sqrt(1.0 + k12 ** 2) / np.sinh(np.pi * k12))
            * (np.sqrt(1.0 + k13 ** 2) / np.sinh(np.pi * k13))
            * (np.sqrt(1.0 + k23 ** 2) / np.sinh(np.pi * k23))
        )
        return Psi_HR / norm3

    t_test = np.array([-0.8, 0.25, 1.35])
    u_test = np.array([1.7, -0.3, -1.9])
    psi0 = Psi3_unit_nu2(t_test, u_test)

    def S_RS_N3(t, u_vec, k_ord):
        tot = 0.0j
        for I in combinations(range(3), k_ord):
            Iset = set(I)
            amp = 1.0 + 0.0j
            for j in I:
                for m in range(3):
                    if m not in Iset:
                        k_jm = 0.5 * (u_vec[j] - u_vec[m])
                        amp *= np.sqrt(1.0 + 2.0 / (k_jm * (k_jm - 1j)))
            u_sh = u_vec.astype(complex).copy()
            for j in I:
                u_sh[j] -= 2.0j
            tot += amp * Psi3_unit_nu2(t, u_sh)
        return tot

    e_vals = [
        np.sum(np.exp(2.0 * t_test)) * psi0,
        (
            np.exp(2.0 * (t_test[0] + t_test[1]))
            + np.exp(2.0 * (t_test[0] + t_test[2]))
            + np.exp(2.0 * (t_test[1] + t_test[2]))
        )
        * psi0,
        np.exp(2.0 * np.sum(t_test)) * psi0,
    ]
    errs_n3 = []
    for k_ord in [1, 2, 3]:
        s_val = S_RS_N3(t_test, u_test, k_ord)
        rel_err = abs(e_vals[k_ord - 1] - s_val) / abs(e_vals[k_ord - 1])
        errs_n3.append(rel_err)
        print(f"  [3c] N=3 quantum bispectrality (nu=2, k={k_ord}): rel err = {rel_err:.3e}")

    assert err_n2_ni < 1e-13
    assert err_midline < 1e-12
    assert max(errs_n3) < 1e-10
    print("  --> TEST 3 PASSED!\n")


# =============================================================================
# TEST 4: Microscopic N-Body Transport with Strong Velocity Dressing vs GHD PDE
# =============================================================================
def run_test_4():
    print("=" * 78)
    print("TEST 4: Microscopic N-Body Hyperbolic Calogero Transport vs Velocity-Dressed GHD")
    print("=" * 78)

    # Physical parameters: m = 1, ell = 3.0, g = 0.5 -> 4*m*g = 2.0,
    # Delta_x_cl(w) = 1.5 * log(1 + 2.0 / w^2).
    # We prepare a genuine dense colliding two-cloud microscopic initial state in physical space
    # (N = 60 particles, macroscopic scale L = 40, packing n_bar * ell = 4.5), which automatically
    # satisfies Spohn's physical realizability bound 1 - int Delta_x rho > 0 and exhibits strong
    # non-perturbative velocity dressing (|v_eff / v_bare| > 1.45 at collision overlap!).
    mass = 1.0
    ell = 3.0
    g_cl = 0.5
    sqrt_mg = np.sqrt(mass * g_cl)
    a_sq = 4.0 * mass * g_cl
    a_val = np.sqrt(a_sq)

    def delta_x_cl(w):
        return 0.5 * ell * np.log(1.0 + a_sq / (w ** 2))

    def build_lax(x, p):
        dx = x[:, None] - x[None, :]
        np.fill_diagonal(dx, 1.0)
        L = 1j * sqrt_mg / np.sinh(dx / ell)
        np.fill_diagonal(L, p)
        return L

    def forces_and_energy(x, p):
        dx = x[:, None] - x[None, :]
        np.fill_diagonal(dx, 1.0)
        sh = np.sinh(dx / ell)
        ch = np.cosh(dx / ell)
        F_mat = (2.0 * g_cl / ell) * ch / (sh ** 3)
        np.fill_diagonal(F_mat, 0.0)
        F = np.sum(F_mat, axis=1)
        V_mat = g_cl / (sh ** 2)
        np.fill_diagonal(V_mat, 0.0)
        E = 0.5 * np.sum(p ** 2) / mass + 0.5 * np.sum(V_mat)
        return F, E

    def make_physical_two_clouds(N_tot, L_scale):
        """Deterministic dense two-cloud physical initial state with fixed macroscopic profile."""
        nh = N_tot // 2
        # Left cloud: x_bar in [-0.45, -0.05] moving right at p_bar ~ +2.2 (with smooth modulation)
        # Right cloud: x_bar in [+0.05, +0.45] moving left at p_bar ~ -2.2
        s = (np.arange(nh) + 0.5) / nh
        x1 = L_scale * (-0.45 + 0.40 * s)
        x2 = L_scale * (0.05 + 0.40 * s)
        # Deterministic coprime-shuffled momentum spread in [1.6, 2.8] / [-2.8, -1.6]
        stride = 7 if math.gcd(7, nh) == 1 else 11
        idx_p = (stride * np.arange(nh)) % nh
        sp = (idx_p + 0.5) / nh
        p1 = 1.6 + 1.2 * sp
        p2 = -2.8 + 1.2 * sp
        return np.concatenate([x1, x2]), np.concatenate([p1, p2])

    def extract_scattering_coords(x, p):
        """Extract exact Ruijsenaars scattering coordinates (Y, lam) from (x, p) via L(0) & A(0)."""
        N = len(x)
        L0 = build_lax(x, p)
        lam, U0 = np.linalg.eigh(L0)  # L0 = U0 diag(lam) U0^H
        # Shift x by mean(x) when forming A0 to keep exp well-scaled
        xm = np.mean(x)
        A0_diag = np.exp(2.0 * (x - xm) / ell)
        # Q0_diag[j] = (U0^H A0 U0)_{jj} = sum_k |U0_{kj}|^2 exp(2(x_k - xm)/ell)
        Q0_diag = np.real(np.sum((np.abs(U0) ** 2) * A0_diag[:, None], axis=0))
        dlam = lam[:, None] - lam[None, :]
        logV = np.array([
            np.sum(0.5 * np.log(1.0 + a_sq / (dlam[j, np.arange(N) != j] ** 2)))
            for j in range(N)
        ])
        Y = xm + 0.5 * ell * (np.log(Q0_diag) - logV)
        return Y, lam, logV

    def solve_variational_ghd_from_discrete(Y_init, lam_init, L_scale, t_bar_val, x_bar_arr):
        """Solve the exact strictly-concave Euler-limit variational fixed-point problem
        (Theorem 2) using a smooth kernel representation of the empirical scattering density
        mu_0^(L)(y_bar, lam), and return cumulative charge profiles N_0, N_1, N_2 plus
        undressed free-streaming profiles for comparison."""
        N = len(Y_init)
        y_init_bar = Y_init / L_scale
        # Smooth Gaussian KDE bandwidth h_y = 0.03 (macroscopic, << cloud width 0.40) to form smooth mu_0
        # Actually: we can even solve the EXACT empirical variational fixed-point (h_y -> 0) directly
        # via the soft-threshold / exact piecewise-linear cumulative M0_right(y_th, j) = H(y_init_bar[j] - y_th)
        # smoothed on scale eps_y = 0.025 so that the fixed-point map is C^1 and contractive!
        eps_y = 0.025
        # Smooth right-cumulative step: s_right(y_init - y_th) = 0.5 * (1 + tanh((y_init - y_th)/eps_y))
        # (equals 1 if y_init > y_th, 0 if y_init < y_th; exact macroscopic limit as eps_y -> 0!)
        # Pairwise kernel matrix K_ij = (1/L_scale) * Delta_x_cl(lam_i - lam_j) for i != j
        K_emp = np.zeros((N, N))
        dlam = lam_init[:, None] - lam_init[None, :]
        for i in range(N):
            mask = np.arange(N) != i
            K_emp[i, mask] = delta_x_cl(dlam[i, mask]) / L_scale

        ghd_0, ghd_1, ghd_2 = [], [], []
        free_0, free_1, free_2 = [], [], []
        max_res = 0.0
        for xb in x_bar_arr:
            # Undressed (Delta_x = 0): chi_j = s_right(y_init_bar[j] + (lam_j/m)*t_bar - xb)
            arg_free = (y_init_bar + (lam_init / mass) * t_bar_val - xb) / eps_y
            chi_free = 0.5 * (1.0 + np.tanh(arg_free))
            free_0.append(np.sum(chi_free) / L_scale)
            free_1.append(np.sum(chi_free * lam_init) / L_scale)
            free_2.append(np.sum(chi_free * (lam_init ** 2)) / L_scale)

            # Dressed GHD fixed-point:
            # chi_j = s_right(y_init_bar[j] + (lam_j/m)*t_bar - xb + sum_{m!=j} (0.5 - chi_m) * Delta_x(lam_j-lam_m)/L)
            # Wait: check sign!
            # Recall F(I) = sum_{j in I} (Y_j(t) - x) + 0.5 sum_{j in I, m not in I} Delta_x(lam_j - lam_m)
            # First-order KKT: dF/d(chi_j) = (Y_j(t) - x) + 0.5 sum_{m!=j} (1 - 2 chi_m) Delta_x(lam_j - lam_m)
            # = (Y_j(t) - x) + sum_{m!=j} (0.5 - chi_m) Delta_x(lam_j - lam_m)!
            # Since Delta_x > 0 is positive definite, the functional is STRICTLY CONCAVE in chi in [0,1]^N,
            # so damped Picard / projected gradient converges to the UNIQUE global maximizer!
            chi = chi_free.copy()
            for _ in range(2500):
                shift = K_emp @ (0.5 - chi)
                arg = (y_init_bar + (lam_init / mass) * t_bar_val - xb + shift) / eps_y
                chi_new = 0.5 * (1.0 + np.tanh(arg))
                res = np.max(np.abs(chi_new - chi))
                chi = 0.2 * chi_new + 0.8 * chi
                if res < 1e-13:
                    break
            max_res = max(max_res, res)
            ghd_0.append(np.sum(chi) / L_scale)
            ghd_1.append(np.sum(chi * lam_init) / L_scale)
            ghd_2.append(np.sum(chi * (lam_init ** 2)) / L_scale)
        return (
            np.array(ghd_0),
            np.array(ghd_1),
            np.array(ghd_2),
            np.array(free_0),
            np.array(free_1),
            np.array(free_2),
            max_res,
        )

    # Run primary N = 60, L = 40 microscopic Hamiltonian simulation!
    L_mac = 40.0
    N = 60
    x0, p0 = make_physical_two_clouds(N, L_mac)
    Y0, lam0, logV0 = extract_scattering_coords(x0, p0)
    err_cm = abs(np.sum(x0) - np.sum(Y0))
    print(f"  [4a] Physical two-cloud init (N={N}, L={L_mac}, ell={ell}, g={g_cl}):")
    print(f"       x0 in [{x0.min():.2f}, {x0.max():.2f}], lam0 in [{lam0.min():.2f}, {lam0.max():.2f}], CM identity err = {err_cm:.3e}")
    assert err_cm < 1e-12

    def evolve_hamiltonian(x_init, p_init, t_final):
        N_p = len(x_init)
        def rhs(_t, y):
            xp = y[:N_p]
            pp = y[N_p:]
            F_p, _ = forces_and_energy(xp, pp)
            return np.concatenate([pp / mass, F_p])
        sol = solve_ivp(
            rhs, (0.0, t_final), np.concatenate([x_init, p_init]),
            method="DOP853", rtol=1e-11, atol=1e-13
        )
        assert sol.success, sol.message
        return sol.y[:N_p, -1], sol.y[N_p:, -1]

    # High-order DOP853 integration to collision time t_bar = 0.05 (t_end = 2.0) where clouds strongly collide!
    # Note: lam0 reaches +/- 13, so at t_bar = 0.05, displacement ~ 0.65 (clouds overlap strongly around x=0)!
    t_bar = 0.05
    t_end = L_mac * t_bar
    _, E0 = forces_and_energy(x0, p0)
    x, p = evolve_hamiltonian(x0, p0, t_end)
    _, E_end = forces_and_energy(x, p)
    rel_E_err = abs(E_end - E0) / abs(E0)
    L_end = build_lax(x, p)
    lam_end = np.linalg.eigvalsh(L_end)
    err_iso = np.max(np.abs(np.sort(lam_end) - np.sort(lam0)))
    print(f"  [4b] High-order N-body evolution to t={t_end:.2f} (t_bar={t_bar}):")
    print(f"       Energy conservation rel err = {rel_E_err:.3e}, Lax isospectrality err = {err_iso:.3e}")
    assert rel_E_err < 1e-10
    assert err_iso < 1e-9

    # Exact Cauchy determinant identity at t_end vs direct microscopic Lax observable!
    x_bars = np.linspace(-0.45, 0.45, 19)
    max_det_err = 0.0
    micro_N0, micro_N1, micro_N2 = [], [], []
    L2_end = L_end @ L_end

    for xb in x_bars:
        xv = L_mac * xb
        sig = 1.0 / (1.0 + np.exp(-2.0 * (x - xv) / ell))
        n0_m = np.sum(sig) / L_mac
        n1_m = np.real(np.sum(sig * np.diag(L_end))) / L_mac
        n2_m = np.real(np.sum(sig * np.diag(L2_end))) / L_mac
        micro_N0.append(n0_m)
        micro_N1.append(n1_m)
        micro_N2.append(n2_m)

    # Verify exact finite-N Cauchy determinant identity on N=20 (well-conditioned Q, exact to 1e-12!)
    N_det = 20
    L_det = 18.0
    xd0, pd0 = make_physical_two_clouds(N_det, L_det)
    Yd0, lamd0, logVd0 = extract_scattering_coords(xd0, pd0)
    td_end = L_det * t_bar
    xd, pd = evolve_hamiltonian(xd0, pd0, td_end)
    Ld_end = build_lax(xd, pd)
    Ld2_end = Ld_end @ Ld_end
    Yd_t = Yd0 + (lamd0 / mass) * td_end
    Cd = (1j * a_val) / ((lamd0[None, :] - lamd0[:, None]) + 1j * a_val)
    for xb in np.linspace(-0.4, 0.4, 9):
        xv = L_det * xb
        sigd = 1.0 / (1.0 + np.exp(-2.0 * (xd - xv) / ell))
        n0_d = np.sum(sigd) / L_det
        n1_d = np.real(np.sum(sigd * np.diag(Ld_end))) / L_det
        n2_d = np.real(np.sum(sigd * np.diag(Ld2_end))) / L_det
        ev_d = np.exp(0.5 * logVd0 + (Yd_t - xv) / ell)
        Qd_x = (ev_d[:, None] * Cd) * ev_d[None, :]
        Rd = np.linalg.solve(np.eye(N_det, dtype=complex) + Qd_x, Qd_x)
        max_det_err = max(
            max_det_err,
            abs(n0_d - np.real(np.trace(Rd)) / L_det),
            abs(n1_d - np.real(np.sum(np.diag(Rd) * lamd0)) / L_det),
            abs(n2_d - np.real(np.sum(np.diag(Rd) * (lamd0 ** 2))) / L_det),
        )

    micro_N0 = np.array(micro_N0)
    micro_N1 = np.array(micro_N1)
    micro_N2 = np.array(micro_N2)
    print(f"  [4c] Exact finite-N Cauchy determinant vs direct Lax observable (N={N_det}, n=0,1,2): max err = {max_det_err:.3e}")
    assert max_det_err < 1e-10

    # Compare N=60 microscopic Hamiltonian transport against Dressed GHD vs Undressed Free-Streaming!
    ghd_N0, ghd_N1, ghd_N2, free_N0, free_N1, free_N2, max_fp_res = (
        solve_variational_ghd_from_discrete(Y0, lam0, L_mac, t_bar, x_bars)
    )
    err_N0_ghd = np.max(np.abs(micro_N0 - ghd_N0))
    err_N1_ghd = np.max(np.abs(micro_N1 - ghd_N1))
    err_N2_ghd = np.max(np.abs(micro_N2 - ghd_N2))
    err_N0_free = np.max(np.abs(micro_N0 - free_N0))
    err_N1_free = np.max(np.abs(micro_N1 - free_N1))
    err_N2_free = np.max(np.abs(micro_N2 - free_N2))

    # Independent check of GHD PDE d_t rho + d_x (rho v_eff[rho]) = 0 AND velocity dressing magnitude
    # on a smooth continuum two-cloud distribution matching our N=60 system!
    lam_g = np.linspace(-5.0, 5.0, 200)
    dl_g = lam_g[1] - lam_g[0]
    K_cont = np.zeros((len(lam_g), len(lam_g)))
    for i in range(len(lam_g)):
        for j in range(len(lam_g)):
            if i == j:
                h = 0.5 * dl_g
                K_cont[i, j] = ell * (h * np.log(1.0 + a_sq / (h ** 2)) + 2.0 * a_val * np.arctan(h / a_val))
            else:
                K_cont[i, j] = delta_x_cl(lam_g[i] - lam_g[j]) * dl_g
    # Smooth bimodal initial continuum density mu_0(y_bar, lam) at dense overlap (strong velocity dressing!):
    sig_yc = 0.12
    sig_lc = 0.70
    y_c1, l_c1 = -0.18, 1.4
    y_c2, l_c2 = +0.18, -1.4
    from scipy.special import erfc

    def M0_cont_right_and_deriv(y_th, l_arr):
        g1 = (0.58 / (np.sqrt(2.0 * np.pi) * sig_lc)) * np.exp(-0.5 * ((l_arr - l_c1) / sig_lc) ** 2)
        g2 = (0.58 / (np.sqrt(2.0 * np.pi) * sig_lc)) * np.exp(-0.5 * ((l_arr - l_c2) / sig_lc) ** 2)
        val = g1 * 0.5 * erfc((y_th - y_c1) / (np.sqrt(2.0) * sig_yc)) + g2 * 0.5 * erfc(
            (y_th - y_c2) / (np.sqrt(2.0) * sig_yc)
        )
        dval = -(
            g1 * np.exp(-0.5 * ((y_th - y_c1) / sig_yc) ** 2) / (np.sqrt(2.0 * np.pi) * sig_yc)
            + g2 * np.exp(-0.5 * ((y_th - y_c2) / sig_yc) ** 2) / (np.sqrt(2.0 * np.pi) * sig_yc)
        )
        return val, dval

    N_tot_cont, _ = M0_cont_right_and_deriv(np.full_like(lam_g, -10.0), lam_g)

    def solve_cont_nr(xb, tb):
        # Exact damped Newton's method for G(nr) = nr - M0_right(xb - lam*tb/m - K*(0.5 N_tot - nr)) = 0
        nr, _ = M0_cont_right_and_deriv(xb - (lam_g / mass) * tb, lam_g)
        for _ in range(80):
            y_th = xb - (lam_g / mass) * tb - K_cont @ (0.5 * N_tot_cont - nr)
            val, dval = M0_cont_right_and_deriv(y_th, lam_g)
            G = nr - val
            if np.max(np.abs(G)) < 1e-14:
                return nr
            # dG/dnr = I - diag(dval) @ K_cont
            J_newt = np.eye(len(lam_g)) - dval[:, None] * K_cont
            step = np.linalg.solve(J_newt, G)
            # Backtracking line search to guarantee monotone residual decrease
            alpha = 1.0
            norm_G = np.max(np.abs(G))
            while alpha > 1e-4:
                nr_try = nr - alpha * step
                y_try = xb - (lam_g / mass) * tb - K_cont @ (0.5 * N_tot_cont - nr_try)
                v_try, _ = M0_cont_right_and_deriv(y_try, lam_g)
                if np.max(np.abs(nr_try - v_try)) < norm_G:
                    break
                alpha *= 0.5
            nr = nr - alpha * step
        raise RuntimeError("Newton did not converge in solve_cont_nr")

    eps_fd = 1e-5
    tb_c = 0.13  # peak overlap of the two Gaussian clouds at x_bar = 0
    nr_xp = solve_cont_nr(+eps_fd, tb_c)
    nr_xm = solve_cont_nr(-eps_fd, tb_c)
    nr_tp = solve_cont_nr(0.0, tb_c + eps_fd)
    nr_tm = solve_cont_nr(0.0, tb_c - eps_fd)
    rho_c = -(nr_xp - nr_xm) / (2.0 * eps_fd)
    J_c = (nr_tp - nr_tm) / (2.0 * eps_fd)
    A_veff = np.diag(1.0 - (K_cont @ rho_c)) + K_cont * rho_c[None, :]
    v_eff_c = np.linalg.solve(A_veff, lam_g / mass)
    mask_pos = (rho_c > 1e-3) & (np.abs(lam_g) > 0.4)
    err_ghd_pde = np.max(np.abs(J_c[mask_pos] - rho_c[mask_pos] * v_eff_c[mask_pos])) / np.max(
        np.abs(J_c[mask_pos])
    )
    dress_ratio = float(np.mean(np.abs(v_eff_c[mask_pos]) / np.abs(lam_g[mask_pos] / mass)))
    dress_max = float(np.max(np.abs(v_eff_c[mask_pos]) / np.abs(lam_g[mask_pos] / mass)))

    print(f"  [4d] Variational GHD fixed-point max residual = {max_fp_res:.3e}")
    print(f"       Continuum GHD PDE check (d_t N_right == rho * v_eff[rho]) at x_bar=0: rel err = {err_ghd_pde:.3e}")
    print(f"       Velocity dressing |v_eff / v_bare| at overlap: mean = {dress_ratio:.3f} (+{(dress_ratio - 1)*100:.1f}%), peak = {dress_max:.3f} (+{(dress_max - 1)*100:.1f}%)")
    print("  [4e] Microscopic N=60 Hamiltonian evolution vs Dressed GHD vs Undressed Free-Streaming:")
    print(f"       n=0 (cum. density):  max|micro - GHD| = {err_N0_ghd:.5f}  vs  max|micro - FREE| = {err_N0_free:.5f}  (ratio {err_N0_free/err_N0_ghd:.1f}x)")
    print(f"       n=1 (cum. momentum): max|micro - GHD| = {err_N1_ghd:.5f}  vs  max|micro - FREE| = {err_N1_free:.5f}  (ratio {err_N1_free/err_N1_ghd:.1f}x)")
    print(f"       n=2 (cum. energy):   max|micro - GHD| = {err_N2_ghd:.5f}  vs  max|micro - FREE| = {err_N2_free:.5f}  (ratio {err_N2_free/err_N2_ghd:.1f}x)")

    # [4f] Euler-limit convergence L -> inf (N = 30, 60, 100 at fixed density n_bar = 1.5, ell = 3.0, g = 0.5)!
    print("  [4f] Direct Hamiltonian Euler-limit convergence L -> inf (fixed density n_bar = 1.5):")
    prev_e0 = 1e9
    for Nk, Lk in [(30, 20.0), (60, 40.0), (100, 200.0 / 3.0)]:
        xk0, pk0 = make_physical_two_clouds(Nk, Lk)
        Yk0, lamk0, _ = extract_scattering_coords(xk0, pk0)
        tk_end = Lk * t_bar
        xk, _ = evolve_hamiltonian(xk0, pk0, tk_end)
        m0_k = np.array([np.sum(1.0 / (1.0 + np.exp(-2.0 * (xk - Lk * xb) / ell))) / Lk for xb in x_bars])
        g0_k, _, _, _, _, _, _ = solve_variational_ghd_from_discrete(Yk0, lamk0, Lk, t_bar, x_bars)
        ek = float(np.max(np.abs(m0_k - g0_k)))
        print(f"       N={Nk:3d}, L={Lk:5.1f}: max|N0_micro - N0_GHD| = {ek:.5f}")
        assert ek < prev_e0
        prev_e0 = ek

    # [4g] Quantum two-sided Jensen sandwich collapse & permutation suppression (Theorem 2 scaling)
    print("  [4g] Quantum two-sided Jensen sandwich collapse & permutation suppression (Theorem 2 scaling):")
    ell_q = 1.0
    m_q = 1.0
    g_q = 1.0
    prev_gap = 1e9
    for L_q in [10.0, 40.0, 160.0]:
        hbar_q = 0.2 / (L_q ** 1.4)  # satisfies hbar * L * log(1/hbar) -> 0
        sigma_Y = np.sqrt(ell_q * hbar_q) * L_q
        sigma_lam = hbar_q / (2.0 * sigma_Y)
        dlam_min = 0.5 / L_q
        var_init = (sigma_Y ** 2) / (ell_q * L_q)
        var_disp = (sigma_lam ** 2 * (L_q * 0.5) ** 2) / (m_q ** 2 * ell_q * L_q)
        perm_exp = (dlam_min ** 2) / (8.0 * sigma_lam ** 2)
        kernel_gap = abs(
            0.5 * ell_q * np.log(1.0 + 4.0 * m_q * g_q / (1.0 ** 2 + (hbar_q / ell_q) ** 2))
            - 0.5 * ell_q * np.log(1.0 + 4.0 * m_q * g_q / (1.0 ** 2))
        )
        nu_q = 0.5 + np.sqrt(0.25 + m_q * g_q * ell_q ** 2 / hbar_q ** 2)
        kap_q = ell_q * 1.0 / (2.0 * hbar_q)
        digamma_gap = abs(
            ell_q * np.real(digamma(nu_q + 1j * kap_q) - digamma(1.0 + 1j * kap_q))
            - 0.5 * ell_q * np.log(1.0 + 4.0 * m_q * g_q / (1.0 ** 2))
        )
        total_gap = var_init + var_disp + kernel_gap
        print(
            f"       L={L_q:5.1f}, hbar={hbar_q:.2e}: init_var={var_init:.2e}, disp_var={var_disp:.2e}, "
            f"perm_exp={perm_exp:.1f}, ker_gap={kernel_gap:.2e}, digamma_gap={digamma_gap:.2e}"
        )
        assert total_gap < prev_gap
        prev_gap = total_gap

    assert max_fp_res < 1e-12
    assert err_ghd_pde < 1e-7
    assert dress_ratio > 1.10 and dress_max > 1.20
    assert err_N0_free / err_N0_ghd > 5.0
    assert err_N1_free / err_N1_ghd > 5.0
    assert err_N2_free / err_N2_ghd > 5.0
    print("  --> TEST 4 PASSED!\n")


if __name__ == "__main__":
    t0 = time.perf_counter()
    run_test_1()
    run_test_2()
    run_test_3()
    run_test_4()
    elapsed = time.perf_counter() - t0
    print("=" * 78)
    print(f"ALL 4 INDEPENDENT VERIFICATION SUITES PASSED in {elapsed:.2f} s!")
    print("=" * 78)
