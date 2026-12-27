#!/usr/bin/env python3
"""
Independent numerical and tensor verification suite for PC-003931:
"Action and generalized volume for timelike observer anchoring in de Sitter".

Verifies from first principles (without trusting hand algebra):
  1. Part I: Exact causal-diamond Complexity = Action (CA) in pure dS_{d+1}
     for d = 2, 3, 4, 5 (bulk + null-null joint + reparametrization counterterm,
     independence of null normal rescalings, constant-t tip regulator limit,
     exact finite-tau derivative identity, finite plateau I_inf, exponential tail,
     and the d = 2 excised-tube GHY artifact vs solid-cylinder additivity).
  2. Part II.0: Raw coordinate/Christoffel/extrinsic/intrinsic tensor check of
     kappa_t, kappa_theta, K, K_{ab}K^{ab}, Gauss-Codazzi R[h], and both
     exact first-order total-derivative reductions for d = 2, 3, 4, 5.
  3. Part II.A (Theorem 2): Observer-anchored CAny with F_2 = 1 + alpha L K
     and F_1 = 1 + alpha_1 L K for ALL d = 2, 3, 4, 5 (uniqueness of x_a(alpha),
     strict monotonicity of tau(r_max), pointwise K > 0, raw 2nd-order covariant
     ODE vs first-order quadrature, exact dW/dtau = Omega_{d-1} P, small-tau
     scaling, exact exponential decay rate gamma_alpha, and late-time linear
     slope convergence for both F_1 = F_2 and F_1 != F_2).
  4. Part II.B (Theorem 3): Volume-extremized F_2 = 1 with embedding-dependent
     F_1(K_{ab}K^{ab}) for ALL d = 2, 3, 4, 5 (raw ODE verification of
     K_{ab}K^{ab} = d(d-1)P^2/r^{2d}, tip divergence ~ 1/eps of quadratic
     invariants, and finite-tau + late-time slope verification of both bounded
     rational F_1^{(rat)} and sub-critical norm F_1^{(sqrt)}).
  5. Part II.C (Theorem 4): Intrinsic Einstein-Hilbert / Lovelock prescription
     F_2 = F_1 = 1 + lam L^2 R[h] for d = 3, 4, 5 (exact d = 3 bifurcation
     threshold tau_min(lam) = pi L sqrt(3 lam / (1 - lam)), d >= 4 all-tau
     existence, raw covariant ODE K - 2 lam L^2 G^{ab} K_{ab} = 0 vs depressed
     cubic quadrature, and exact late-time linear slope convergence).
"""

import cmath
import math
import sys
import numpy as np
from scipy import integrate, optimize, special


def assert_close(val, ref, tol, label):
    err = abs(val - ref)
    if not (math.isfinite(err) and err <= tol):
        raise AssertionError(
            f"FAILED [{label}]: val={val:.15g}, ref={ref:.15g}, err={err:.3e} > tol={tol:.3e}"
        )


def diff_pow(a, b, delta, n):
    """Exact cancellation-free a^n - b^n where delta = a - b."""
    if n <= 0:
        return 0.0
    s = 0.0
    for k in range(n):
        s += (a ** k) * (b ** (n - 1 - k))
    return delta * s


# ==============================================================================
# PART I: CAUSAL-DIAMOND COMPLEXITY = ACTION (CA) FOR ALL d >= 2
# ==============================================================================
def verify_part_I():
    print("=" * 72)
    print("PART I: CAUSAL-DIAMOND COMPLEXITY = ACTION (d = 2, 3, 4, 5)")
    print("=" * 72)
    L = 1.3
    l_ct = 2.1

    def I_WDW_exact(tau, d):
        """Exact closed-form I_WDW / (S_dS / pi) (supports complex tau for complex-step)."""
        u = tau / (2.0 * L)
        xJ = cmath.tanh(u) if isinstance(tau, complex) else math.tanh(u)
        log_fn = cmath.log if isinstance(tau, complex) else math.log
        exp_fn = cmath.exp if isinstance(tau, complex) else math.exp
        if d % 2 == 0:
            m = d // 2
            bulk = u - sum((xJ ** (2 * k + 1)) / (2 * k + 1) for k in range(m))
        else:
            m = (d - 1) // 2
            log_cosh = u + log_fn(0.5 * (1.0 + exp_fn(-2.0 * u)))
            bulk = log_cosh - sum((xJ ** (2 * k + 2)) / (2 * k + 2) for k in range(m))
        log_sinh = u + log_fn(0.5 * (1.0 - exp_fn(-2.0 * u)))
        bdy = (xJ ** (d - 1)) * (
            1.0 / (d - 1) + log_fn((d - 1) * l_ct / L) - log_sinh
        )
        return bulk + bdy

    def I_WDW_direct_quad(tau, d, alpha_p, alpha_m, delta_tip=0.0):
        """
        Direct numerical integration in tortoise coordinate rho = r_*(r)/L in [rho_0, u]
        where r = L tanh(rho), dr = L sech^2(rho) drho, f(r) = sech^2(rho).
        Includes constant-t tip cutoff at t = +/-(tau/2 - delta_tip).
        Returns I_WDW / (S_dS / pi).
        """
        u = tau / (2.0 * L)
        rho0 = delta_tip / L
        rJ = L * math.tanh(u)
        r0 = L * math.tanh(rho0)
        f_rJ = 1.0 / (math.cosh(u) ** 2)
        f_r0 = 1.0 / (math.cosh(rho0) ** 2)

        # 1. Bulk: (d / L^{d+1}) * [int_0^{r0} r^{d-1} (u - rho0)*L dr + int_{r0}^{rJ} r^{d-1} (u - rho)*L dr]
        bulk_cap = ((r0 / L) ** d) * (u - rho0)
        bulk_cone, _ = integrate.quad(
            lambda rho: d * (math.tanh(rho) ** (d - 1)) / (math.cosh(rho) ** 2) * (u - rho),
            rho0, u, epsabs=1e-13, epsrel=1e-12, limit=150,
        )
        bulk = bulk_cap + bulk_cone

        # 2. Equatorial null-null joint J at r = rJ (sign = -1):
        #    -(1/2) (rJ/L)^{d-1} ln(alpha_p alpha_m / f(rJ))
        joint_J = -0.5 * ((rJ / L) ** (d - 1)) * math.log(alpha_p * alpha_m / f_rJ)

        # 3. Tip spacelike-null joints at t = +/-(tau/2 - delta_tip), r = r0 (sign = +1 each):
        #    +(1/2) (r0/L)^{d-1} [ln(alpha_p / sqrt(f_r0)) + ln(alpha_m / sqrt(f_r0))]
        joint_tips = (
            0.5 * ((r0 / L) ** (d - 1)) * math.log(alpha_p * alpha_m / f_r0)
            if rho0 > 0.0
            else 0.0
        )

        # 4. Null counterterm on N_+ and N_- for rho in [rho0, u]:
        #    +(1/2) int_{rho0}^u (d-1) tanh^{d-2}(rho) sech^2(rho)
        #        * [ln((d-1) alpha_p l_ct / (L tanh rho)) + ln((d-1) alpha_m l_ct / (L tanh rho))] drho
        const_ct = math.log(((d - 1) ** 2) * alpha_p * alpha_m * (l_ct / L) ** 2)
        ct, _ = integrate.quad(
            lambda rho: 0.5
            * (d - 1)
            * (math.tanh(rho) ** (d - 2))
            / (math.cosh(rho) ** 2)
            * (const_ct - 2.0 * math.log(math.tanh(rho))),
            rho0, u, epsabs=1e-13, epsrel=1e-12, limit=150,
        )
        return bulk + joint_J + joint_tips + ct

    def dI_dtau_exact(tau, d):
        u = tau / (2.0 * L)
        return (
            ((d - 1) / (2.0 * L))
            * (math.tanh(u) ** (d - 2))
            / (math.cosh(u) ** 2)
            * math.log((d - 1) * l_ct / (L * math.sinh(u)))
        )

    def I_inf_exact(d):
        return (
            1.0 / (d - 1)
            - 0.5 * (special.digamma(0.5 * (d + 1)) + np.euler_gamma)
            + math.log((d - 1) * l_ct / L)
        )

    for d in [2, 3, 4, 5]:
        max_quad_err = 0.0
        max_reparam_err = 0.0
        max_deriv_err = 0.0
        for tau in [0.15, 0.7, 2.5, 6.0, 15.0, 30.0]:
            ex = I_WDW_exact(tau, d)
            q1 = I_WDW_direct_quad(tau, d, 2.3, 0.71, delta_tip=0.0)
            q2 = I_WDW_direct_quad(tau, d, 0.19, 5.4, delta_tip=0.0)
            max_quad_err = max(max_quad_err, abs(ex - q1))
            max_reparam_err = max(max_reparam_err, abs(q1 - q2))
            # Exact complex-step derivative (zero subtractive cancellation)
            h_cs = 1e-30
            fd = I_WDW_exact(complex(tau, h_cs), d).imag / h_cs
            max_deriv_err = max(max_deriv_err, abs(fd - dI_dtau_exact(tau, d)))

        assert_close(max_quad_err, 0.0, 1e-12, f"Part I quad d={d}")
        assert_close(max_reparam_err, 0.0, 1e-13, f"Part I reparam d={d}")
        assert_close(max_deriv_err, 0.0, 1e-13, f"Part I dI/dtau d={d}")

        # Verify finite-delta reparametrization invariance and delta -> 0 convergence
        q_del1 = I_WDW_direct_quad(3.0, d, 1.3, 0.8, delta_tip=0.05)
        q_del2 = I_WDW_direct_quad(3.0, d, 4.7, 0.2, delta_tip=0.05)
        assert_close(q_del1, q_del2, 1e-13, f"Part I finite-delta reparam d={d}")
        q_tiny = I_WDW_direct_quad(3.0, d, 1.3, 0.8, delta_tip=1e-9)
        assert_close(q_tiny, I_WDW_exact(3.0, d), 1e-7, f"Part I delta->0 d={d}")

        # Verify turning point tau_* where dI/dtau = 0
        tau_star = 2.0 * L * math.asinh((d - 1) * l_ct / L)
        assert_close(dI_dtau_exact(tau_star, d), 0.0, 1e-14, f"Part I tau_* d={d}")

        # Verify exact late-time plateau I_inf and exponential tail
        tau_big = 16.0 * L
        I_big = I_WDW_exact(tau_big, d)
        I_inf = I_inf_exact(d)
        C_tail = 2.0 * math.log(2.0 * (d - 1) * l_ct / L)
        tail_pred = (d - 1) * (tau_big / L + 1.0 - C_tail) * math.exp(-tau_big / L)
        tail_actual = I_big - I_inf
        assert_close(tail_actual / tail_pred, 1.0, 1e-5, f"Part I exp tail d={d}")
        tau_big2 = 20.0 * L
        dI_pred = -(d - 1) / L * (tau_big2 / L - C_tail) * math.exp(-tau_big2 / L)
        dI_actual = dI_dtau_exact(tau_big2, d)
        assert_close(dI_actual / dI_pred, 1.0, 1e-7, f"Part I dI/dtau exp tail d={d}")

        # Verify excised-tube GHY term: vanishes for d >= 3, equals -tau/(4 G_N) for d = 2
        tau_test = 4.0
        eps = 1e-9
        f_eps = 1.0 - (eps / L) ** 2
        fp_eps = -2.0 * eps / (L ** 2)
        # I_GHY(r=eps) / (Omega_{d-1} / (8 pi G_N))
        ghy_norm = -(tau_test - 2.0 * L * math.atanh(eps / L)) * (
            (d - 1) * (eps ** (d - 2)) * f_eps + 0.5 * (eps ** (d - 1)) * fp_eps
        )
        if d == 2:
            # Omega_1 / (8 pi G_N) = 1 / (4 G_N), so ghy_norm -> -tau_test
            assert_close(ghy_norm, -tau_test, 1e-8, "Part I d=2 excised-tube GHY")
        else:
            assert_close(ghy_norm, 0.0, 1e-7, f"Part I d={d} excised-tube GHY")

        print(
            f"  d={d}: max|exact-quad|={max_quad_err:.2e}, max|reparam|={max_reparam_err:.2e}, "
            f"max|dI/dtau|={max_deriv_err:.2e}, I_inf={I_inf:.10f}, tail_ratio={tail_actual/tail_pred:.12f}"
        )
    print("  [PASS] Part I verified across d = 2, 3, 4, 5.\n")


# ==============================================================================
# PART II.0: RAW COORDINATE / CHRISTOFFEL / TENSOR VERIFICATION
# ==============================================================================
def verify_geometry_tensors():
    print("=" * 72)
    print("PART II.0: RAW TENSOR & IDENTITY VERIFICATION (d = 2, 3, 4, 5)")
    print("=" * 72)
    L = 1.2

    def profile(t):
        r = 0.45 + 0.12 * math.sin(1.3 * t) + 0.04 * math.cos(2.1 * t)
        rd = 0.12 * 1.3 * math.cos(1.3 * t) - 0.04 * 2.1 * math.sin(2.1 * t)
        rdd = -0.12 * (1.3 ** 2) * math.sin(1.3 * t) - 0.04 * (2.1 ** 2) * math.cos(2.1 * t)
        return r, rd, rdd

    t0 = 0.41
    r0, rd0, rdd0 = profile(t0)

    # Numerically compute Christoffel symbols of ds^2 = -f dt^2 + dr^2/f + r^2 dOmega^2
    # in a 3D slice (t, r, theta) with equator sin(theta)=1 so angular metric = r^2 I_{d-1}.
    def metric_3d(r):
        f = 1.0 - (r / L) ** 2
        return np.diag([-f, 1.0 / f, r * r])

    def gamma_3d(r):
        # Only r-derivatives of g_{mu nu} are nonzero on the equator.
        h = 1e-6
        g = metric_3d(r)
        ginv = np.linalg.inv(g)
        dg_dr = (metric_3d(r + h) - metric_3d(r - h)) / (2.0 * h)
        dg = np.zeros((3, 3, 3))
        dg[1] = dg_dr  # dg[alpha, mu, nu] = d_alpha g_{mu nu}
        G = np.zeros((3, 3, 3))
        for lam in range(3):
            for mu in range(3):
                for nu in range(3):
                    s = 0.0
                    for sig in range(3):
                        s += 0.5 * ginv[lam, sig] * (dg[mu, nu, sig] + dg[nu, mu, sig] - dg[sig, mu, nu])
                    G[lam, mu, nu] = s
        return G

    G0 = gamma_3d(r0)
    f0 = 1.0 - (r0 / L) ** 2
    N0 = math.sqrt(f0 - (rd0 ** 2) / f0)
    # Outward unit normal 1-form n_mu = (-rd/N, 1/N, 0)
    n_cov = np.array([-rd0 / N0, 1.0 / N0, 0.0])
    # Tangent vector u^mu = (1, rd, 0) and acceleration a^mu = d_t u^mu + G^mu_{ab} u^a u^b
    u = np.array([1.0, rd0, 0.0])
    du = np.array([0.0, rdd0, 0.0])
    a_vec = du + np.einsum("ijk,j,k->i", G0, u, u)
    # K_{tt} = - n_mu a^mu, h^{tt} = -1/N^2 => kappa_t = (-1/N^2) * (-n_mu a^mu)
    kt_raw = float(np.dot(n_cov, a_vec)) / (N0 ** 2)
    # K_{th th} = -Gamma^mu_{th th} n_mu, h^{th th} = 1/r^2
    kth_raw = float(-np.dot(G0[:, 2, 2], n_cov)) / (r0 ** 2)

    fp0 = -2.0 * r0 / (L ** 2)
    kt_form = (rdd0 + 0.5 * f0 * fp0 - 1.5 * (fp0 / f0) * (rd0 ** 2)) / (N0 ** 3)
    kth_form = f0 / (r0 * N0)
    assert_close(kt_raw, kt_form, 1e-10, "raw kappa_t")
    assert_close(kth_raw, kth_form, 1e-10, "raw kappa_theta")

    # Compute intrinsic Ricci scalar directly from induced metric ds_Sigma^2 = -N(t)^2 dt^2 + r(t)^2 dOmega^2
    h = 1e-5
    def N_of_t(t):
        rr, rrd, _ = profile(t)
        ff = 1.0 - (rr / L) ** 2
        return math.sqrt(ff - (rrd ** 2) / ff)

    def rdot_over_N(t):
        _, rrd, _ = profile(t)
        return rrd / N_of_t(t)

    d_rdN_dt = (
        -rdot_over_N(t0 + 2 * h)
        + 8 * rdot_over_N(t0 + h)
        - 8 * rdot_over_N(t0 - h)
        + rdot_over_N(t0 - 2 * h)
    ) / (12 * h)

    for d in [2, 3, 4, 5]:
        K = kt_form + (d - 1) * kth_form
        K2 = (kt_form ** 2) + (d - 1) * (kth_form ** 2)
        R_gauss_codazzi = d * (d - 1) / (L ** 2) + (K ** 2) - K2
        R_intrinsic = (
            (d - 1) * (d - 2) * (1.0 + (rd0 / N0) ** 2) / (r0 ** 2)
            + 2.0 * (d - 1) * d_rdN_dt / (r0 * N0)
        )
        assert_close(R_gauss_codazzi, R_intrinsic, 1e-10, f"Gauss-Codazzi d={d}")

        # Verify both exact total-derivative reductions
        def bdy_K(t):
            rr, rrd, _ = profile(t)
            ff = 1.0 - (rr / L) ** 2
            return (rr ** (d - 1)) * math.atanh(rrd / ff)

        d_bdy_K = (-bdy_K(t0 + 2 * h) + 8 * bdy_K(t0 + h) - 8 * bdy_K(t0 - h) + bdy_K(t0 - 2 * h)) / (12 * h)
        lhs_K = (r0 ** (d - 1)) * N0 * K
        rhs_K = (
            d_bdy_K
            - (d - 1) * (r0 ** (d - 2)) * rd0 * math.atanh(rd0 / f0)
            + (d - 1) * (r0 ** (d - 2))
            - d * (r0 ** d) / (L ** 2)
        )
        assert_close(lhs_K, rhs_K, 1e-10, f"sqrt(-h) K identity d={d}")

        def bdy_R(t):
            rr, rrd, _ = profile(t)
            return 2.0 * (d - 1) * (rr ** (d - 2)) * rrd / N_of_t(t)

        d_bdy_R = (-bdy_R(t0 + 2 * h) + 8 * bdy_R(t0 + h) - 8 * bdy_R(t0 - h) + bdy_R(t0 - 2 * h)) / (12 * h)
        lhs_R = (r0 ** (d - 1)) * N0 * R_intrinsic
        rhs_R = (d - 1) * (d - 2) * (r0 ** (d - 3)) * (N0 - (rd0 ** 2) / N0) + d_bdy_R
        assert_close(lhs_R, rhs_R, 1e-10, f"sqrt(-h) R identity d={d}")

        print(
            f"  d={d}: |GC-R_int|={abs(R_gauss_codazzi-R_intrinsic):.2e}, "
            f"|K_id|={abs(lhs_K-rhs_K):.2e}, |R_id|={abs(lhs_R-rhs_R):.2e}"
        )
    print("  [PASS] Raw tensor and total-derivative identities verified.\n")


# ==============================================================================
# PART II.A (THEOREM 2): LINEAR-K CAny (F_2 = 1 + alpha L K, F_1 = 1 + alpha_1 L K)
# ==============================================================================
def verify_linear_K():
    print("=" * 72)
    print("PART II.A (THEOREM 2): F_2 = 1 + alpha L K, F_1 = 1 + alpha_1 L K (d = 2..5)")
    print("=" * 72)

    def u_alpha(x, d, alpha):
        return (x ** (d - 1)) * math.sqrt(1.0 - x * x) + alpha * (
            (d - 1) * (x ** (d - 2)) - d * (x ** d)
        )

    def du_alpha(x, d, alpha):
        return (x ** (d - 2)) * ((d - 1) - d * x * x) / math.sqrt(1.0 - x * x) + alpha * (
            x ** (d - 3)
        ) * ((d - 1) * (d - 2) - (d * d) * (x * x))

    def d2u_alpha(x, d, alpha):
        # Exact second derivative u_alpha''(x)
        s = math.sqrt(1.0 - x * x)
        # d/dx [ x^{d-2} ((d-1) - d x^2) / sqrt(1-x^2) ]
        term1_num = (
            ((d - 2) * (d - 1) - d * (3 * d - 3) * x * x + d * (d - 1) * (x ** 4) + d * d * (x ** 4))
        )
        # Compute via clean exact differentiation:
        # g(x) = x^{d-2} (d-1 - d x^2) (1-x^2)^{-1/2}
        # g'(x) = x^{d-3} (1-x^2)^{-3/2} [ ((d-2)(d-1) - d^2 x^2)(1-x^2) + x^2 (d-1 - d x^2) ]
        # Wait: d/dx(x^{d-2}(d-1 - d x^2)) = x^{d-3}((d-2)(d-1) - d^2 x^2)!
        g1 = (
            (x ** (d - 3))
            * (((d - 2) * (d - 1) - d * d * x * x) * (1.0 - x * x) + x * x * (d - 1 - d * x * x))
            / (s ** 3)
        )
        g2 = (
            alpha
            * (
                (d - 3) * (d - 2) * (d - 1) * (x ** (d - 4)) if d >= 4 else 0.0
            )
            - alpha * d * d * (d - 1) * (x ** (d - 2))
        )
        return g1 + g2

    def u_alpha_diff(rmax, r, delta, d, alpha):
        """Exact cancellation-free u_alpha(rmax) - u_alpha(r) with delta = rmax - r >= 0."""
        s1 = math.sqrt(1.0 - rmax * rmax)
        s2 = math.sqrt(1.0 - r * r)
        t1 = diff_pow(rmax, r, delta, d - 1) * s1 - (r ** (d - 1)) * delta * (rmax + r) / (s1 + s2)
        t2 = alpha * (
            (d - 1) * diff_pow(rmax, r, delta, d - 2) - d * diff_pow(rmax, r, delta, d)
        )
        return t1 + t2

    for d in [2, 3, 4, 5]:
        for alpha in [0.25, 0.75]:
            alpha1 = 1.6 * alpha  # distinct F_1 != F_2 test
            # Bracket xa strictly inside (sqrt((d-1)(d-2))/d, sqrt((d-1)/d))
            x_lo = math.sqrt((d - 1) * (d - 2)) / d + 1e-12
            x_hi = math.sqrt((d - 1) / d) - 1e-12
            xa = optimize.brentq(lambda x: du_alpha(x, d, alpha), x_lo, x_hi, xtol=1e-15, rtol=1e-15)
            Pcrit = u_alpha(xa, d, alpha)
            Pcrit1 = u_alpha(xa, d, alpha1)

            # Check exact d=2 closed form
            if d == 2:
                xa_ex = math.sqrt(0.5 * (1.0 - 2.0 * alpha / math.sqrt(1.0 + 4.0 * alpha * alpha)))
                Pc_ex = 0.5 * math.sqrt(1.0 + 4.0 * alpha * alpha)
                Pc1_ex = (1.0 + 4.0 * alpha1 * alpha) / (2.0 * math.sqrt(1.0 + 4.0 * alpha * alpha))
                assert_close(xa, xa_ex, 1e-14, "d=2 exact xa")
                assert_close(Pcrit, Pc_ex, 1e-14, "d=2 exact Pcrit")
                assert_close(Pcrit1, Pc1_ex, 1e-14, "d=2 exact Pcrit1")

            # Verify exact d2u_alpha against finite difference
            h_fd = 1e-6
            d2_fd = (du_alpha(xa + h_fd, d, alpha) - du_alpha(xa - h_fd, d, alpha)) / (2.0 * h_fd)
            d2_ex = d2u_alpha(xa, d, alpha)
            assert_close(d2_ex, d2_fd, 1e-8, f"d2u_alpha d={d} alpha={alpha}")

            def y_of_z(z, rmax):
                delta = rmax * z * z
                r = rmax * (1.0 - z * z)
                f = 1.0 - r * r
                A = alpha * (d - 1) * (r ** (d - 2)) * f
                B1 = 2.0 * A + (r ** (d - 1)) * math.sqrt(f)
                D = u_alpha_diff(rmax, r, delta, d, alpha)
                if D <= 0.0:
                    return 0.0
                return 2.0 * D / (B1 + math.sqrt(B1 * B1 + 4.0 * A * D))

            def tau_and_W(rmax, a1=alpha):
                P = u_alpha(rmax, d, alpha)

                def tau_z(z):
                    if z == 0.0:
                        f = 1.0 - rmax * rmax
                        A = alpha * (d - 1) * (rmax ** (d - 2)) * f
                        B1 = 2.0 * A + (rmax ** (d - 1)) * math.sqrt(f)
                        up = du_alpha(rmax, d, alpha)
                        return 2.0 * math.sqrt(2.0 * rmax * B1 / up) / f
                    r = rmax * (1.0 - z * z)
                    if r <= 0.0:
                        if d == 2:
                            y = math.sqrt(P / alpha) - 1.0
                            vr = math.sqrt(y * (y + 2.0)) / (1.0 + y)
                            return 4.0 * rmax / vr
                        return 4.0 * rmax
                    y = y_of_z(z, rmax)
                    vr = math.sqrt(y * (y + 2.0)) / (1.0 + y)
                    return 4.0 * rmax * z / ((1.0 - r * r) * vr)

                def W_z(z):
                    if z == 0.0:
                        return u_alpha(rmax, d, a1) * tau_z(0.0)
                    r = rmax * (1.0 - z * z)
                    if r <= 0.0:
                        if d == 2:
                            y = math.sqrt(P / alpha) - 1.0
                            vr = math.sqrt(y * (y + 2.0)) / (1.0 + y)
                            Leff = a1 * (1.0 - vr * math.atanh(vr))
                            return 4.0 * rmax * Leff / vr
                        return 0.0
                    y = y_of_z(z, rmax)
                    s = 1.0 + y
                    vr = math.sqrt(y * (y + 2.0)) / s
                    f = 1.0 - r * r
                    artanh_vr = math.log(s * (1.0 + vr))
                    Leff = (r ** (d - 1)) * math.sqrt(f) / s + a1 * (
                        -(d - 1) * (r ** (d - 2)) * f * vr * artanh_vr
                        + (d - 1) * (r ** (d - 2)) * f
                        - (r ** d)
                    )
                    return 4.0 * rmax * z * Leff / (f * vr)

                tval, _ = integrate.quad(tau_z, 0.0, 1.0, epsabs=1e-12, epsrel=1e-12, limit=250)
                Wval, _ = integrate.quad(W_z, 0.0, 1.0, epsabs=1e-12, epsrel=1e-12, limit=250)
                return tval, Wval, P

            # 1. Strict monotonicity of tau(rmax) and positivity of W(tau)
            grid_rm = [xa * frac for frac in [0.02, 0.1, 0.3, 0.5, 0.7, 0.9, 0.99, 0.9999]]
            vals = [tau_and_W(rm, alpha) for rm in grid_rm]
            for i in range(len(vals) - 1):
                assert vals[i + 1][0] > vals[i][0], f"tau not monotone d={d} alpha={alpha}"
                assert vals[i][1] > 0.0, f"W not positive d={d} alpha={alpha}"

            # 2. Exact Hamilton-Jacobi identity dW/dtau = P at finite tau
            rm_mid = 0.55 * xa
            t_p, W_p, _ = tau_and_W(rm_mid + 1e-6, alpha)
            t_m, W_m, _ = tau_and_W(rm_mid - 1e-6, alpha)
            P_mid = u_alpha(rm_mid, d, alpha)
            hj_err = abs((W_p - W_m) / (t_p - t_m) - P_mid)
            assert_close(hj_err, 0.0, 1e-10, f"Linear-K HJ d={d} alpha={alpha}")

            # 3. Late-time linear slope convergence (F_1 = F_2 and F_1 != F_2)
            # For F_1 = F_2, slope approaches Pcrit at O(eps^2).
            eps1, eps2 = 2e-7, 2e-6
            t1, W1_eq, _ = tau_and_W(xa * (1.0 - eps1), alpha)
            t2, W2_eq, _ = tau_and_W(xa * (1.0 - eps2), alpha)
            slope_eq = (W1_eq - W2_eq) / (t1 - t2)
            assert_close(slope_eq, Pcrit, 1e-11, f"Linear-K slope(F1=F2) d={d} alpha={alpha}")

            # For F_1 != F_2, slope approaches Pcrit1 at O(eps) = O(exp(-gamma_alpha tau / (2L))).
            # Verify both direct finite-tau slope at eps = 5e-7 (within O(eps) ~ 1e-5)
            # and Richardson extrapolation eliminating O(eps) (within 1e-10).
            eps_r = 5e-7
            tr1, W1_neq, _ = tau_and_W(xa * (1.0 - eps_r), alpha1)
            tr2, W2_neq, _ = tau_and_W(xa * (1.0 - 2.0 * eps_r), alpha1)
            tr4, W4_neq, _ = tau_and_W(xa * (1.0 - 4.0 * eps_r), alpha1)
            s_12 = (W1_neq - W2_neq) / (tr1 - tr2)
            s_24 = (W2_neq - W4_neq) / (tr2 - tr4)
            slope_neq_rich = 2.0 * s_12 - s_24
            assert_close(s_12, Pcrit1, 1e-5, f"Linear-K direct slope(F1!=F2) d={d} alpha={alpha}")
            assert_close(slope_neq_rich, Pcrit1, 1e-10, f"Linear-K Richardson slope(F1!=F2) d={d} alpha={alpha}")
            slope_neq = slope_neq_rich

            # 4. Exact exponential decay exponent gamma_alpha
            # tau(xa - eps) ~ (2/gamma_alpha) ln(1/eps) + const
            eps_g1, eps_g2 = 1e-5, eps1
            tg1, _, _ = tau_and_W(xa * (1.0 - eps_g1), alpha)
            B1_a = 2.0 * alpha * (d - 1) * (xa ** (d - 2)) * (1.0 - xa * xa) + (xa ** (d - 1)) * math.sqrt(1.0 - xa * xa)
            gamma_pred = (1.0 - xa * xa) * math.sqrt(abs(d2_ex) / B1_a)
            if d == 2:
                assert_close(gamma_pred, math.sqrt(2.0), 1e-14, "d=2 exact gamma_alpha = sqrt(2)")
            gamma_num = 2.0 * math.log(eps_g1 / eps_g2) / (t1 - tg1)
            assert_close(gamma_num, gamma_pred, 5e-5, f"Linear-K gamma_alpha d={d} alpha={alpha}")

            # 5. Small-tau scaling verification
            rm_sm = 1e-4 * xa
            t_sm, W_sm, _ = tau_and_W(rm_sm, alpha)
            if d == 2:
                W_sm_pred = alpha * t_sm
            else:
                I_d = math.sqrt(math.pi) * special.gamma(1.0 / (d - 2)) / ((d - 2) * special.gamma(1.0 / (d - 2) + 0.5))
                c_d = 1.0 / (2.0 * I_d)
                W_sm_pred = alpha * (c_d ** (d - 2)) * (t_sm ** (d - 1))
            assert_close(W_sm / W_sm_pred, 1.0, 2e-3, f"Linear-K small-tau d={d} alpha={alpha}")

            # 6. Independent RAW 2nd-order covariant ODE verification (no integration by parts!)
            if alpha == 0.25:
                rm0 = 0.65 * xa
                P0 = u_alpha(rm0, d, alpha)

                def rhs_ode(t, Y):
                    r, rd = Y
                    if r <= 1e-14:
                        return [rd, 0.0]
                    f = 1.0 - r * r
                    fp = -2.0 * r
                    N = math.sqrt(max(f - rd * rd / f, 1e-30))
                    kth = f / (r * N)
                    kt = (-(d - 1) * kth - alpha * (d - 1) * (d - 2) * (kth ** 2) + alpha * d) / (
                        1.0 + 2.0 * alpha * (d - 1) * kth
                    )
                    rdd = -0.5 * f * fp + 1.5 * (fp / f) * (rd * rd) + (N ** 3) * kt
                    return [rd, rdd]

                def hit_zero(t, Y):
                    return Y[0] - 1e-11
                hit_zero.terminal = True
                hit_zero.direction = -1

                sol = integrate.solve_ivp(
                    rhs_ode, [0.0, 12.0], [rm0, 0.0],
                    method="DOP853", events=hit_zero, rtol=1e-13, atol=1e-14, dense_output=True
                )
                t_end = sol.t_events[0][0]
                rd_end = sol.y_events[0][0][1]
                tau_ode = 2.0 * (t_end + 1e-11 / abs(rd_end))

                # Check Noether P conservation where 1 - vr^2 is well-conditioned, and K > 0 everywhere
                ts_chk = np.linspace(0.0, t_end * 0.999, 500)
                max_P_drift = 0.0
                min_K = float("inf")
                for tc in ts_chk:
                    rc, rdc = sol.sol(tc)
                    fc = 1.0 - rc * rc
                    vrc = rdc / fc
                    if 1.0 - vrc * vrc > 1e-4:
                        s2 = 1.0 / (1.0 - vrc * vrc)
                        s = math.sqrt(s2)
                        Pc = (rc ** (d - 1)) * math.sqrt(fc) * s + alpha * ((d - 1) * (rc ** (d - 2)) * fc * s2 - (rc ** d))
                        max_P_drift = max(max_P_drift, abs(Pc - P0))
                    Nc = math.sqrt(max(fc - rdc * rdc / fc, 1e-30))
                    kthc = fc / (rc * Nc)
                    Kc = alpha * (d + d * (d - 1) * (kthc ** 2)) / (1.0 + 2.0 * alpha * (d - 1) * kthc)
                    min_K = min(min_K, Kc)
                assert min_K > 0.0, f"K not strictly positive d={d}"
                assert_close(max_P_drift, 0.0, 1e-10, f"ODE Noether P drift d={d}")

                def raw_int(t, a1):
                    rc, rdc = sol.sol(t)
                    fc = 1.0 - rc * rc
                    Nc = math.sqrt(max(fc - rdc * rdc / fc, 1e-30))
                    kthc = fc / (rc * Nc)
                    Kc = alpha * (d + d * (d - 1) * (kthc ** 2)) / (1.0 + 2.0 * alpha * (d - 1) * kthc)
                    return 2.0 * (rc ** (d - 1)) * Nc * (1.0 + a1 * Kc)

                W_raw_eq, _ = integrate.quad(lambda t: raw_int(t, alpha), 0.0, t_end, epsabs=1e-11, epsrel=1e-11, limit=250)
                W_raw_neq, _ = integrate.quad(lambda t: raw_int(t, alpha1), 0.0, t_end, epsabs=1e-11, epsrel=1e-11, limit=250)
                t_q, W_q_eq, _ = tau_and_W(rm0, alpha)
                _, W_q_neq, _ = tau_and_W(rm0, alpha1)
                assert_close(tau_ode, t_q, 1e-10, f"ODE vs quad tau d={d}")
                assert_close(W_raw_eq, W_q_eq, 1e-9, f"ODE vs quad W_eq d={d}")
                assert_close(W_raw_neq, W_q_neq, 1e-9, f"ODE vs quad W_neq d={d}")

                print(
                    f"  d={d}, a={alpha}: xa={xa:.6f}, Pc={Pcrit:.8f}, |slope_eq-Pc|={abs(slope_eq-Pcrit):.2e}, "
                    f"|slope_neq-Pc1|={abs(slope_neq-Pcrit1):.2e}, ODE|dtau|={abs(tau_ode-t_q):.2e}, "
                    f"ODE|dW|={abs(W_raw_eq-W_q_eq):.2e}, min_K={min_K:.4f}, gam={gamma_pred:.5f}"
                )
            else:
                print(
                    f"  d={d}, a={alpha}: xa={xa:.6f}, Pc={Pcrit:.8f}, |slope_eq-Pc|={abs(slope_eq-Pcrit):.2e}, "
                    f"|slope_neq-Pc1|={abs(slope_neq-Pcrit1):.2e}, |HJ|={hj_err:.2e}, gam={gamma_pred:.5f}"
                )
    print("  [PASS] Part II.A (Theorem 2) verified across d = 2, 3, 4, 5.\n")


# ==============================================================================
# PART II.B (THEOREM 3): VOLUME-EXTREMIZED F_2 = 1 WITH F_1(K_{ab}K^{ab})
# ==============================================================================
def verify_volume_extremized_cany():
    print("=" * 72)
    print("PART II.B (THEOREM 3): F_2 = 1 WITH F_1(K_{ab}K^{ab}) (d = 2, 3, 4, 5)")
    print("=" * 72)
    gamma, mu = 0.7, 0.5

    for d in [2, 3, 4, 5]:
        xa = math.sqrt((d - 1) / d)
        Pcrit = (xa ** (d - 1)) * math.sqrt(1.0 - xa * xa)
        # At r = xa: K_{ab}K^{ab} = d / L^2
        slope_rat_ex = Pcrit * (1.0 + gamma * d / (1.0 + mu * d))
        slope_sqrt_ex = Pcrit * (1.0 + gamma * math.sqrt(d))

        # 1. Verify K_{ab}K^{ab} = d(d-1) P^2 / r^{2d} directly from raw K = 0 ODE
        rm0 = 0.65 * xa
        P0 = (rm0 ** (d - 1)) * math.sqrt(1.0 - rm0 * rm0)

        def rhs_vol_ode(t, Y):
            r, rd = Y
            if r <= 1e-14:
                return [rd, 0.0]
            f = 1.0 - r * r
            fp = -2.0 * r
            N = math.sqrt(max(f - rd * rd / f, 1e-30))
            kth = f / (r * N)
            kt = -(d - 1) * kth
            rdd = -0.5 * f * fp + 1.5 * (fp / f) * (rd * rd) + (N ** 3) * kt
            return [rd, rdd]

        def hit_zero(t, Y):
            return Y[0] - 1e-5
        hit_zero.terminal = True
        hit_zero.direction = -1
        sol = integrate.solve_ivp(rhs_vol_ode, [0.0, 10.0], [rm0, 0.0], method="DOP853", events=hit_zero, rtol=1e-13, atol=1e-14, dense_output=True)
        ts_chk = np.linspace(0.0, sol.t_events[0][0] * 0.95, 200)
        max_K2_rel = 0.0
        for tc in ts_chk:
            rc, rdc = sol.sol(tc)
            fc = 1.0 - rc * rc
            if 1.0 - (rdc / fc) ** 2 < 1e-2:
                continue
            Nc = math.sqrt(fc - rdc * rdc / fc)
            kth = fc / (rc * Nc)
            K2_ode = d * (d - 1) * (kth ** 2)
            K2_ex = d * (d - 1) * (P0 ** 2) / (rc ** (2 * d))
            max_K2_rel = max(max_K2_rel, abs(K2_ode - K2_ex) / K2_ex)
        assert_close(max_K2_rel, 0.0, 1e-11, f"Vol ODE K2 identity d={d}")

        # 2. Verify tip divergence of quadratic K_{ab}K^{ab} scales as 2 d(d-1) P0 / eps
        def P2_minus_V(rmax, r, delta):
            # Exact cancellation-free P^2 - r^{2d-2}(1 - r^2) = [rmax^{2d-2} - r^{2d-2}] - [rmax^{2d} - r^{2d}]
            return diff_pow(rmax, r, delta, 2 * d - 2) - diff_pow(rmax, r, delta, 2 * d)

        eps_cut = 1e-5
        div_int, _ = integrate.quad(
            lambda r: 2.0 * (r ** (2 * d - 2)) * (d * (d - 1) * (P0 ** 2) / (r ** (2 * d)))
            / math.sqrt(P2_minus_V(rm0, r, rm0 - r)),
            eps_cut, rm0, epsabs=1e-8, epsrel=1e-10, limit=300,
        )
        # Asymptotic leading divergence as eps -> 0: 2 d(d-1) P0 / eps
        div_ratio = (div_int * eps_cut) / (2.0 * d * (d - 1) * P0)
        assert_close(div_ratio, 1.0, 2e-4, f"Vol tip divergence 1/eps d={d}")

        # 3. Verify finite-tau and late-time slopes of F_1^{(rat)} and F_1^{(sqrt)}
        def eval_vol_cany(rmax):
            P = (rmax ** (d - 1)) * math.sqrt(1.0 - rmax * rmax)

            def tau_z(z):
                if z == 0.0:
                    f = 1.0 - rmax * rmax
                    vp = 2.0 * (rmax ** (2 * d - 3)) * ((d - 1) - d * rmax * rmax)
                    return 4.0 * P * math.sqrt(rmax / vp) / f
                delta = rmax * z * z
                r = rmax * (1.0 - z * z)
                denom = math.sqrt(P2_minus_V(rmax, r, delta))
                return 4.0 * P * rmax * z / ((1.0 - r * r) * denom)

            def C_rat_z(z):
                if z == 0.0:
                    K2 = d * (d - 1) * (P * P) / (rmax ** (2 * d))
                    F1 = 1.0 + gamma * K2 / (1.0 + mu * K2)
                    return (rmax ** (2 * d - 2)) * (1.0 - rmax * rmax) * F1 * tau_z(0.0) / P
                delta = rmax * z * z
                r = rmax * (1.0 - z * z)
                denom = math.sqrt(P2_minus_V(rmax, r, delta))
                if r <= 0.0:
                    return 0.0
                K2 = d * (d - 1) * (P * P) / (r ** (2 * d))
                F1 = 1.0 + gamma * K2 / (1.0 + mu * K2)
                return 4.0 * (r ** (2 * d - 2)) * F1 * rmax * z / denom

            def C_sqrt_z(z):
                if z == 0.0:
                    K2 = d * (d - 1) * (P * P) / (rmax ** (2 * d))
                    F1 = 1.0 + gamma * math.sqrt(K2)
                    return (rmax ** (2 * d - 2)) * (1.0 - rmax * rmax) * F1 * tau_z(0.0) / P
                delta = rmax * z * z
                r = rmax * (1.0 - z * z)
                denom = math.sqrt(P2_minus_V(rmax, r, delta))
                num = (r ** (2 * d - 2)) + gamma * math.sqrt(d * (d - 1)) * P * (r ** (d - 2))
                return 4.0 * num * rmax * z / denom

            tval, _ = integrate.quad(tau_z, 0.0, 1.0, epsabs=1e-12, epsrel=1e-12, limit=250)
            crat, _ = integrate.quad(C_rat_z, 0.0, 1.0, epsabs=1e-12, epsrel=1e-12, limit=250)
            csqrt, _ = integrate.quad(C_sqrt_z, 0.0, 1.0, epsabs=1e-12, epsrel=1e-12, limit=250)
            return tval, crat, csqrt

        t1, cr1, cs1 = eval_vol_cany(xa * (1.0 - 2e-7))
        t2, cr2, cs2 = eval_vol_cany(xa * (1.0 - 4e-7))
        t4, cr4, cs4 = eval_vol_cany(xa * (1.0 - 8e-7))
        s_rat_12 = (cr1 - cr2) / (t1 - t2)
        s_rat_24 = (cr2 - cr4) / (t2 - t4)
        slope_rat = 2.0 * s_rat_12 - s_rat_24
        s_sqrt_12 = (cs1 - cs2) / (t1 - t2)
        s_sqrt_24 = (cs2 - cs4) / (t2 - t4)
        slope_sqrt = 2.0 * s_sqrt_12 - s_sqrt_24
        assert_close(s_rat_12, slope_rat_ex, 1e-5, f"Vol CAny direct rat slope d={d}")
        assert_close(s_sqrt_12, slope_sqrt_ex, 1e-5, f"Vol CAny direct sqrt slope d={d}")
        assert_close(slope_rat, slope_rat_ex, 1e-10, f"Vol CAny rat slope d={d}")
        assert_close(slope_sqrt, slope_sqrt_ex, 1e-10, f"Vol CAny sqrt slope d={d}")

        t_sm, cr_sm, cs_sm = eval_vol_cany(1e-3 * xa)
        assert cr_sm > 0.0 and cs_sm > 0.0 and math.isfinite(cr_sm) and math.isfinite(cs_sm)

        print(
            f"  d={d}: ODE|K2_rel|={max_K2_rel:.2e}, div_ratio={div_ratio:.6f}, "
            f"|rat_slope-ex|={abs(slope_rat-slope_rat_ex):.2e}, |sqrt_slope-ex|={abs(slope_sqrt-slope_sqrt_ex):.2e}"
        )
    print("  [PASS] Part II.B (Theorem 3) verified across d = 2, 3, 4, 5.\n")


# ==============================================================================
# PART II.C (THEOREM 4): LOVELOCK INTRINSIC RICCI F_2 = F_1 = 1 + lam L^2 R[h]
# ==============================================================================
def verify_lovelock_ricci():
    print("=" * 72)
    print("PART II.C (THEOREM 4): F_2 = F_1 = 1 + lam L^2 R[h] (d = 3, 4, 5)")
    print("=" * 72)

    for d in [3, 4, 5]:
        lam = 0.25
        a_coef = lam * (d - 1) * (d - 2)
        B = (d - 1) - (d - 2) * a_coef
        xa = math.sqrt((B + math.sqrt(B * B + 4.0 * d * (d - 3) * a_coef)) / (2.0 * d))

        def Ueff(x):
            return (x ** (d - 3)) * math.sqrt(1.0 - x * x) * (x * x + a_coef)

        def dUeff(x):
            return (
                (x ** (d - 4))
                * (-d * (x ** 4) + ((d - 1) - (d - 2) * a_coef) * (x * x) + (d - 3) * a_coef)
                / math.sqrt(1.0 - x * x)
            )

        def Ueff_diff(rmax, r, delta):
            s1 = math.sqrt(1.0 - rmax * rmax)
            s2 = math.sqrt(1.0 - r * r)
            t1 = diff_pow(rmax, r, delta, d - 1) * s1 - (r ** (d - 1)) * delta * (rmax + r) / (s1 + s2)
            t2 = a_coef * (
                diff_pow(rmax, r, delta, d - 3) * s1 - (r ** (d - 3)) * delta * (rmax + r) / (s1 + s2)
            )
            return t1 + t2

        Pcrit = Ueff(xa)
        if d == 3:
            Pcrit_ex = 2.0 * (((1.0 + 2.0 * lam) / 3.0) ** 1.5)
            assert_close(Pcrit, Pcrit_ex, 1e-14, "Lovelock d=3 exact Pcrit")

        def y_of_z(z, rmax):
            delta = rmax * z * z
            r = rmax * (1.0 - z * z)
            f = 1.0 - r * r
            rhs = Ueff_diff(rmax, r, delta) / ((r ** (d - 3)) * math.sqrt(f))
            if rhs <= 0.0:
                return 0.0
            c3 = a_coef * f
            c2 = 3.0 * a_coef * f
            c1 = 3.0 * a_coef * f + (r * r) * (1.0 + a_coef)
            y = min(rhs / c1, (rhs / c3) ** (1.0 / 3.0))
            for _ in range(16):
                F = ((c3 * y + c2) * y + c1) * y - rhs
                Fp = (3.0 * c3 * y + 2.0 * c2) * y + c1
                dy = F / Fp
                y -= dy
                if abs(dy) <= 1e-15 * max(1.0, y):
                    break
            return y

        def tau_W_R(rmax):
            P = Ueff(rmax)

            def tau_z(z):
                if z == 0.0:
                    f = 1.0 - rmax * rmax
                    c1 = 3.0 * a_coef * f + (rmax * rmax) * (1.0 + a_coef)
                    up = dUeff(rmax)
                    rhs_coeff = up * rmax / ((rmax ** (d - 3)) * math.sqrt(f))
                    return 2.0 * rmax * math.sqrt(2.0 * c1 / rhs_coeff) / f
                r = rmax * (1.0 - z * z)
                if r <= 0.0:
                    if d == 3:
                        s = (P / a_coef) ** (1.0 / 3.0)
                        vr = math.sqrt(1.0 - 1.0 / (s * s))
                        return 4.0 * rmax / vr
                    return 4.0 * rmax
                y = y_of_z(z, rmax)
                vr = math.sqrt(y * (y + 2.0)) / (1.0 + y)
                return 4.0 * rmax * z / ((1.0 - r * r) * vr)

            def W_z(z):
                if z == 0.0:
                    return Ueff(rmax) * tau_z(0.0)
                r = rmax * (1.0 - z * z)
                if r <= 0.0:
                    if d == 3:
                        s = (P / a_coef) ** (1.0 / 3.0)
                        vr2 = 1.0 - 1.0 / (s * s)
                        Leff = a_coef * (1.0 - 2.0 * vr2) * s
                        return 4.0 * rmax * Leff / math.sqrt(vr2)
                    return 0.0
                y = y_of_z(z, rmax)
                s = 1.0 + y
                vr2 = y * (y + 2.0) / (s * s)
                vr = math.sqrt(vr2)
                f = 1.0 - r * r
                Leff = (r ** (d - 1)) * math.sqrt(f) / s + a_coef * (r ** (d - 3)) * math.sqrt(f) * (
                    1.0 - (1.0 + f) * vr2
                ) * s
                return 4.0 * rmax * z * Leff / (f * vr)

            tval, _ = integrate.quad(tau_z, 0.0, 1.0, epsabs=1e-12, epsrel=1e-12, limit=250)
            Wval, _ = integrate.quad(W_z, 0.0, 1.0, epsabs=1e-12, epsrel=1e-12, limit=250)
            return tval, Wval, P

        # 1. Small-r_max behavior: d=3 bifurcation threshold vs d>=4 zero limit
        t_sm, W_sm, _ = tau_W_R(1e-4 * xa)
        if d == 3:
            tmin_ex = math.pi * math.sqrt(3.0 * lam / (1.0 - lam))
            Wmin_ex = a_coef * tmin_ex
            assert_close(t_sm, tmin_ex, 1e-6, "Lovelock d=3 tau_min")
            assert_close(W_sm, Wmin_ex, 1e-6, "Lovelock d=3 W(tau_min+)")
        else:
            assert t_sm < 1e-3 and W_sm > 0.0 and W_sm < 1e-6, f"Lovelock d={d} small limit"

        # 2. Exact Hamilton-Jacobi dW/dtau = P at finite tau (4th-order central difference)
        rm_m = 0.55 * xa
        h_hj = 1e-4
        tp1, Wp1, _ = tau_W_R(rm_m + h_hj)
        tm1, Wm1, _ = tau_W_R(rm_m - h_hj)
        tp2, Wp2, _ = tau_W_R(rm_m + 2.0 * h_hj)
        tm2, Wm2, _ = tau_W_R(rm_m - 2.0 * h_hj)
        dW_dr = (-Wp2 + 8.0 * Wp1 - 8.0 * Wm1 + Wm2) / (12.0 * h_hj)
        dt_dr = (-tp2 + 8.0 * tp1 - 8.0 * tm1 + tm2) / (12.0 * h_hj)
        assert_close(dW_dr / dt_dr, Ueff(rm_m), 1e-10, f"Lovelock HJ d={d}")

        # 3. Late-time linear slope convergence to < 1e-11
        t1, W1, _ = tau_W_R(xa * (1.0 - 2e-7))
        t2, W2, _ = tau_W_R(xa * (1.0 - 2e-6))
        slope = (W1 - W2) / (t1 - t2)
        assert_close(slope, Pcrit, 1e-11, f"Lovelock late-time slope d={d}")

        # 4. Independent RAW 2nd-order covariant ODE K - 2 lam L^2 G^{ab} K_{ab} = 0!
        # Using Gauss-Codazzi: on S^{d-1}-symmetric Sigma in pure dS_{d+1}:
        # G^t_t = -(1/2)(d-1)(d-2) (1 + (rd/N)^2) / r^2 = -(1/2)(d-1)(d-2)(f/r^2)(1 + vr^2)/(1-vr^2)?
        # Better: directly use the Euler-Lagrange ODE of L_eff(r, rd), or G^t_t & G^th_th!
        # Let's check: R_{S^{d-1}} = (d-1)(d-2)/r^2, and for ds^2 = -N^2 dt^2 + r^2 dOmega^2:
        # G^t_t = -(d-1)(d-2) (1 + (rd/N)^2) / (2 r^2)
        # G^th_th = -(d-2)(d-3) (1 + (rd/N)^2) / (2 r^2) - (d-2) (d/dt(rd/N)) / (r N).
        # Wait: d/dt(rd/N) = (1/N^3)[f rdd - (f'/2) rd^2 (1 + rd^2/f^2)] = f kt + (f'/2)(1/N)(...)!
        # Explicitly, substitute kt = (rdd + f f'/2 - 3 f' rd^2 / (2f)) / N^3 =>
        # d/dt(rd/N) = f kt - (f'/2) N! (Let's check: f(rdd + f f'/2 - 3f' rd^2/(2f))/N^3 - (f'/2)(f - rd^2/f)/N^3
        #   = [f rdd + f^2 f'/2 - 3f' rd^2/2 - f^2 f'/2 + f' rd^2/2 - ... wait:
        #   (f'/2)(f - rd^2/f)^2 / N^3 = (f'/2)(f^2 - 2 rd^2 + rd^4/f^2)/N^3 =>
        #   f kt - (f'/2) N = [f rdd - (f'/2) rd^2 (1 + rd^2/f^2)]/N^3 = d/dt(rd/N) EXACTLY!)
        # Thus G^{ab} K_{ab} = G^t_t kt + (d-1) G^th_th kth is LINEAR in kt!
        rm0 = 0.65 * xa
        P0 = Ueff(rm0)

        def rhs_R_ode(t, Y):
            r, rd = Y
            if r <= 1e-14:
                return [rd, 0.0]
            f = 1.0 - r * r
            fp = -2.0 * r
            N = math.sqrt(max(f - rd * rd / f, 1e-30))
            kth = f / (r * N)
            u2 = 1.0 + (rd / N) ** 2
            G_tt = -0.5 * (d - 1) * (d - 2) * u2 / (r * r)
            # G^th_th = G_th_const + G_th_kt * kt
            G_th_const = -0.5 * (d - 2) * (d - 3) * u2 / (r * r) + (d - 2) * 0.5 * fp / r
            G_th_kt = -(d - 2) * f / (r * N)
            # Equation: (kt + (d-1)kth) - 2 lam [ G_tt kt + (d-1)(G_th_const + G_th_kt kt) kth ] = 0
            coef_kt = 1.0 - 2.0 * lam * (G_tt + (d - 1) * G_th_kt * kth)
            rhs_val = -(d - 1) * kth + 2.0 * lam * (d - 1) * G_th_const * kth
            kt = rhs_val / coef_kt
            rdd = -0.5 * f * fp + 1.5 * (fp / f) * (rd * rd) + (N ** 3) * kt
            return [rd, rdd]

        def hit_zero(t, Y):
            return Y[0] - 1e-10
        hit_zero.terminal = True
        hit_zero.direction = -1
        sol = integrate.solve_ivp(rhs_R_ode, [0.0, 15.0], [rm0, 0.0], method="DOP853", events=hit_zero, rtol=1e-13, atol=1e-14, dense_output=True)
        t_end = sol.t_events[0][0]
        rd_end = sol.y_events[0][0][1]
        tau_ode = 2.0 * (t_end + 1e-10 / abs(rd_end))

        # Direct raw integral int sqrt(-h)(1 + lam R[h]) dt from ODE solution (no integration by parts!)
        def raw_R_int(t):
            rc, rdc = sol.sol(t)
            fc = 1.0 - rc * rc
            fpc = -2.0 * rc
            Nc = math.sqrt(max(fc - rdc * rdc / fc, 1e-30))
            kth = fc / (rc * Nc)
            u2 = 1.0 + (rdc / Nc) ** 2
            G_tt = -0.5 * (d - 1) * (d - 2) * u2 / (rc * rc)
            G_th_const = -0.5 * (d - 2) * (d - 3) * u2 / (rc * rc) + (d - 2) * 0.5 * fpc / rc
            G_th_kt = -(d - 2) * fc / (rc * Nc)
            kt = (-(d - 1) * kth + 2.0 * lam * (d - 1) * G_th_const * kth) / (
                1.0 - 2.0 * lam * (G_tt + (d - 1) * G_th_kt * kth)
            )
            K = kt + (d - 1) * kth
            K2 = kt * kt + (d - 1) * (kth * kth)
            R_gc = d * (d - 1) + K * K - K2
            return 2.0 * (rc ** (d - 1)) * Nc * (1.0 + lam * R_gc)

        W_raw, _ = integrate.quad(raw_R_int, 0.0, t_end, epsabs=1e-10, epsrel=1e-10, limit=250)
        t_q, W_q, _ = tau_W_R(rm0)
        assert_close(tau_ode, t_q, 1e-9, f"Lovelock ODE vs quad tau d={d}")
        assert_close(W_raw, W_q, 1e-8, f"Lovelock ODE vs quad W d={d}")

        print(
            f"  d={d}, lam={lam}: xa={xa:.6f}, Pc={Pcrit:.8f}, |slope-Pc|={abs(slope-Pcrit):.2e}, "
            f"t(1e-4xa)={t_sm:.6f}, ODE|dtau|={abs(tau_ode-t_q):.2e}, ODE|dW|={abs(W_raw-W_q):.2e}"
        )
    print("  [PASS] Part II.C (Theorem 4) verified across d = 3, 4, 5.\n")


if __name__ == "__main__":
    verify_part_I()
    verify_geometry_tensors()
    verify_linear_K()
    verify_volume_extremized_cany()
    verify_lovelock_ricci()
    print("=" * 72)
    print("ALL VERIFICATION CHECKS PASSED")
    print("=" * 72)
