#!/usr/bin/env python3
"""
Independent multi-method numerical verification for PC-006669:
"Quantum transport when the classical hydrodynamic wedge collapses"

Verifies:
  1. Exact arch-contour vs LHP branch-cut+Matsubara vs closed-form Bessel formulas
     and exact time-domain quantum FDT convolutions (g_Omega * C = F, D_Omega * C = T*Psi).
  2. Exact microscopic unitary lattice model (1D interacting Luttinger chain coupled to
     local Drude-Lorentz Ohmic quantum bath oscillators, exact normal-mode diagonalization)
     vs continuum quantum Cattaneo-Drude EFT across all spacetime regimes.
  3. Diffusion near the time axis (x = 0 and parabolic slices x = xi * sqrt(4 D t)),
     sub-Planckian zero-point regime (tau_J << t << Omega^{-1}), and Qi-Milekhin-Delacretaz
     bound |F'(t)/F(t)| <= Omega.
  4. All four ray regimes (0 < a < a_c, a_c < a < a_M, a_M < a < 1, a >= 1) across
     gamma = lambda / Omega in {0.1, 1, 5, 20, 100}, including exact sign-reversal ray a_c,
     exact Matsubara-bifurcation ray a_M, exact 1/2-residue at a = a_M, exact FDT ratios
     X and X_FC, and collapse a_c ~ gamma^{-1/2}, a_M ~ sqrt(2) gamma^{-1/2}.
  5. Exact T = 0 quantum limit (algebraic -2 chi hbar D / (pi x^3) along rays vs
     exponential retarded decay Gamma_ret(a), and x^{-2} -> x^{-3} equal-time crossover).
  6. Finite bath cutoff omega_c = tau_eq^{-1} (non-Markovian memory kernel) pole hierarchy,
     exact causality with speed v, and stability of Matsubara ray rate.
  7. Higher-dimensional (d = 3) exact check of dimension-independent critical rays and rates.

Units: hbar = 1, k_B = 1, chi = 1, v = 1 unless explicitly varied.
"""

import math
import numpy as np
from scipy import integrate, special, linalg

# ---------------------------------------------------------------------------
# Fundamental definitions (hbar = 1, k_B = 1, chi = 1, v = 1)
# ---------------------------------------------------------------------------

def q_branch(omega, lam, v=1.0):
    r"""
    Complex wavenumber q(omega) = sqrt(omega * (omega + 4 i lam)) / v,
    analytic in C \ [-4 i lam, 0] with Im q(omega) > 0 on R \ {0}
    and q(omega) ~ (omega + 2 i lam)/v as |omega| -> inf.
    """
    # Compute via branch-safe principal sqrt of (omega + 2 i lam)^2 + 4 lam^2:
    # Since w = omega + 2 i lam, w^2 + 4 lam^2 has branch points at w = +- 2 i lam.
    # Use log-polar on omega and (omega + 4 i lam) with cuts along negative imaginary axis
    # starting from 0 and -4 i lam? Wait: branch cut is FINITE segment [-4 i lam, 0]!
    # Exact formula with cut strictly on [-4 i lam, 0]:
    # sqrt(omega) * sqrt(omega + 4 i lam) with BOTH cuts on negative imaginary axis
    # cancels on (-i inf, -4 i lam)! Check:
    # Let arg_cut(z) in (-pi/2, 3*pi/2) so cut is along negative imaginary axis (-i inf, 0].
    def sqrt_neg_imag_cut(z):
        ang = np.angle(z)
        # shift (-pi, -pi/2) to (pi, 3*pi/2) so cut is at -pi/2
        ang = np.where(ang < -0.5 * np.pi, ang + 2.0 * np.pi, ang)
        return np.sqrt(np.abs(z)) * np.exp(0.5j * ang)

    return (sqrt_neg_imag_cut(omega) * sqrt_neg_imag_cut(omega + 4.0j * lam)) / v


def gamma_ret(a, lam):
    """Classical telegrapher retarded decay rate 2 lam (1 - sqrt(1 - a^2))."""
    return 2.0 * lam * (1.0 - np.sqrt(1.0 - a * a))


def y_saddle(a, lam):
    """Upper-half-plane saddle height y_*(a) = 2 lam (1/sqrt(1-a^2) - 1)."""
    return 2.0 * lam * (1.0 / np.sqrt(1.0 - a * a) - 1.0)


def a_crit_sign(gamma):
    """Critical sign-reversal ray a_c(gamma) where y_*(a_c) = Omega."""
    return math.sqrt(4.0 * gamma + 1.0) / (2.0 * gamma + 1.0)


def a_crit_matsubara(gamma):
    """Critical Matsubara-bifurcation ray a_M(gamma) where y_*(a_M) = 2 Omega."""
    return math.sqrt(2.0 * gamma + 1.0) / (gamma + 1.0)


def gamma_matsubara(a, lam, Omega):
    """Leading Matsubara ray decay rate 2 Omega (a sqrt(1 + 2 lam/Omega) - 1)."""
    return a * math.sqrt(2.0 * Omega * (2.0 * Omega + 4.0 * lam)) - 2.0 * Omega


# ---------------------------------------------------------------------------
# Exact closed-form 1D Psi(x, t) and R(x, t) (strictly inside |x| < v t)
# ---------------------------------------------------------------------------

def psi_exact_1d(x, t, lam, v=1.0, chi=1.0):
    """Exact bulk integrated response Psi(x, t) for 0 <= |x| < v |t|."""
    ax = abs(x)
    at = abs(t)
    if ax >= v * at:
        return 0.0
    s = math.sqrt(at * at - (ax / v) ** 2)
    u = 2.0 * lam * s
    # Use exponentially scaled Bessel functions ive(nu, u) = exp(-u) I_nu(u) for overflow safety
    decay = math.exp(-2.0 * lam * (at - s))
    return (chi * lam / v) * decay * (special.ive(0, u) + (at / s) * special.ive(1, u))


def R_exact_1d(x, t, lam, v=1.0, chi=1.0):
    """Exact bulk retarded response R(x, t) = -d_t Psi(x, t) for 0 <= |x| < v t, t > 0."""
    ax = abs(x)
    if t <= 0.0 or ax >= v * t:
        return 0.0
    s = math.sqrt(t * t - (ax / v) ** 2)
    u = 2.0 * lam * s
    decay = math.exp(-2.0 * lam * (t - s))
    term0 = 2.0 * lam * (1.0 - (t / s) ** 2) * special.ive(0, u)
    term1 = ((t * t + (ax / v) ** 2) / (s ** 3)) * special.ive(1, u)
    return (chi * lam / v) * decay * (term0 + term1)


# ---------------------------------------------------------------------------
# Exact arch-contour evaluator for C(x, t), F(x, t), Psi(x, t) in 1D (x > 0, t > 0)
# ---------------------------------------------------------------------------

def eval_correlator_arch_1d(x, t, lam, Omega, kind="C", v=1.0, chi=1.0, n_quad=1200):
    """
    Exact evaluation of C(x,t), F(x,t), or T*Psi(x,t) for x > 0, t > 0
    using the exact UHP Matsubara sum for C_+ (and C_- if x > v t),
    and the exact arch-contour deformation for C_- if 0 < x < v t.
    """
    T = Omega / math.pi  # beta = pi / Omega
    beta = math.pi / Omega

    def matsubara_sum_plus(sign_t):
        # Sum_{n=1}^inf c_n * sqrt(w_n (w_n + 4 lam)) * exp(sign_t * w_n * t - (x/v) sqrt(w_n(w_n+4lam)))
        # where c_n = -chi*T/(2v) for C, -(-1)^n * chi*T/(2v) for F.
        total = 0.0
        n = 1
        while True:
            wn = 2.0 * n * Omega
            kn = math.sqrt(wn * (wn + 4.0 * lam)) / v
            arg = sign_t * wn * t - x * kn
            if arg < -700.0 and n > 5:
                break
            pref = -0.5 * chi * T * kn
            if kind == "F":
                pref *= (-1.0) ** n
            term = pref * math.exp(arg)
            total += term
            if abs(term) < 1e-16 * max(abs(total), 1e-300) and n > 10:
                break
            n += 1
            if n > 200000:
                break
        return total

    # Outside light cone x > v t: both C_+ and C_- close in UHP!
    if x > v * t:
        if kind == "TPsi":
            return 0.0
        return matsubara_sum_plus(-1.0) + matsubara_sum_plus(+1.0)

    # Inside light cone 0 < x < v t:
    # C_+ closes in UHP
    val_plus = 0.0 if kind == "TPsi" else matsubara_sum_plus(-1.0)

    # Choose arch height y0 near y_*(a), avoiding Matsubara poles 2 n Omega
    a = x / (v * t)
    ys = y_saddle(a, lam)
    if kind == "TPsi":
        y0 = max(ys, 1e-3 * lam)
        n_crossed = 0
    else:
        # Place arch apex y0 directly at the saddle y_*(a) for zero cancellation!
        # Only shift away if within 0.25*Omega of a Matsubara pole 2*k*Omega (k >= 1),
        # and cap at 3*Omega when y_*(a) > 3*Omega (where the n=1 pole already dominates exponentially).
        if ys > 3.0 * Omega:
            y0 = 3.0 * Omega
        else:
            k_near = round(ys / (2.0 * Omega))
            if k_near >= 1 and abs(ys - 2.0 * k_near * Omega) < 0.25 * Omega:
                y0 = (2.0 * k_near + 1.0) * Omega
            else:
                y0 = max(ys, min(1.0 / t, 0.5 * Omega))
        n_crossed = int(math.floor(y0 / (2.0 * Omega)))

    # Residue sum from Matsubara poles 1 <= n <= n_crossed crossed by upward arch
    val_poles = 0.0
    if kind != "TPsi":
        for n in range(1, n_crossed + 1):
            wn = 2.0 * n * Omega
            kn = math.sqrt(wn * (wn + 4.0 * lam)) / v
            arg = wn * t - x * kn
            pref = -0.5 * chi * T * kn
            if kind == "F":
                pref *= (-1.0) ** n
            val_poles += pref * math.exp(arg)

    # Arch contour: omega(s) = s + i * (y0 - c * (sqrt(s^2 + s0^2) - s0))
    # Choose s0 ~ max(y0, lam) and slope c = 0.5 so Re(S) decreases rapidly along wings
    s0 = max(0.5 * y0, 0.5 * lam, 0.5 * Omega)
    c_slope = 0.5
    # Determine integration range [-S_max, S_max] where exponential drops < 1e-18 of peak
    # Decay along wings ~ (1 - a) * c_slope * |s| * t
    decay_rate_s = max((1.0 - a) * c_slope * t, 1e-6)
    S_max = max(45.0 / decay_rate_s, 10.0 * s0, 20.0 * lam)
    # Use tanh-sinh / algebraic change of variables s = scale * sinh(u) for high accuracy
    scale = min(S_max / 10.0, max(1.0 / math.sqrt(max(t * lam, 1.0)), 0.1 * s0), 0.5 * y0)
    u_max = math.asinh(S_max / scale)
    u = np.linspace(-u_max, u_max, n_quad)
    du = u[1] - u[0]
    s = scale * np.sinh(u)
    ds_du = scale * np.cosh(u)

    r_s = np.sqrt(s * s + s0 * s0)
    om = s + 1.0j * (y0 - c_slope * (r_s - s0))
    dom_ds = 1.0 - 1.0j * c_slope * (s / r_s)
    dom_du = dom_ds * ds_du

    qv = q_branch(om, lam, v=v)
    phase = -1.0j * om * t + 1.0j * qv * x

    # Compute thermal factor stably
    z_th = 0.5 * beta * om
    if kind == "C":
        # coth(z) = (1 + exp(-2z))/(1 - exp(-2z)) for Re z >= 0
        re_pos = np.real(z_th) >= 0
        ez = np.where(re_pos, np.exp(-2.0 * np.where(re_pos, z_th, 0.0)),
                      np.exp(2.0 * np.where(re_pos, 0.0, z_th)))
        therm = np.where(re_pos, (1.0 + ez) / (1.0 - ez), -(1.0 + ez) / (1.0 - ez))
    elif kind == "F":
        # 1/sinh(z) = 2 exp(-z) / (1 - exp(-2z)) for Re z >= 0
        re_pos = np.real(z_th) >= 0
        zp = np.where(re_pos, z_th, -z_th)
        ez1 = np.exp(-zp)
        ez2 = ez1 * ez1
        therm = np.where(re_pos, 2.0 * ez1 / (1.0 - ez2), -2.0 * ez1 / (1.0 - ez2))
    elif kind == "TPsi":
        therm = 2.0 / (beta * om)
    else:
        raise ValueError(kind)

    # Shift real part of exponent for overflow-free summation
    max_re = np.max(np.real(phase))
    integrand = (chi / 4.0) * (1.0 / (2.0 * math.pi)) * therm * qv * np.exp(phase - max_re) * dom_du
    val_arch = math.exp(max_re) * np.real(np.sum(integrand) * du)
    return val_plus + val_poles + val_arch


# ---------------------------------------------------------------------------
# Independent Method B: Direct LHP branch-cut + Matsubara representation
# ---------------------------------------------------------------------------

def eval_C_lhp_1d(x, t, lam, Omega, v=1.0, chi=1.0):
    """
    Completely independent evaluation of C(x, t) for 0 < x < v t using the
    exact LHP branch-cut PV integral + on-cut poles + below-cut poles + UHP poles.
    """
    T = Omega / math.pi
    # 1. UHP Matsubara sum C_+
    c_plus = 0.0
    n = 1
    while True:
        wn = 2.0 * n * Omega
        kn = math.sqrt(wn * (wn + 4.0 * lam)) / v
        arg = -wn * t - x * kn
        if arg < -700 and n > 5:
            break
        term = -0.5 * chi * T * kn * math.exp(arg)
        c_plus += term
        if abs(term) < 1e-16 * max(abs(c_plus), 1e-300) and n > 10:
            break
        n += 1

    # 2. On-cut Matsubara poles 0 < wn < 4 lam
    c_on = 0.0
    n_cut = int(math.floor((4.0 * lam) / (2.0 * Omega)))
    for n in range(1, n_cut + 1):
        wn = 2.0 * n * Omega
        if abs(wn - 4.0 * lam) < 1e-12:
            continue
        py = math.sqrt(wn * (4.0 * lam - wn)) / v
        c_on += 0.5 * chi * T * math.exp(-wn * t) * py * math.sin(py * x)

    # 3. Below-cut Matsubara poles wn > 4 lam
    c_below = 0.0
    n = n_cut + 1
    while True:
        wn = 2.0 * n * Omega
        if wn <= 4.0 * lam:
            n += 1
            continue
        kn = math.sqrt(wn * (wn - 4.0 * lam)) / v
        arg = -wn * t + x * kn
        if arg < -700 and n > n_cut + 5:
            break
        term = -0.5 * chi * T * kn * math.exp(arg)
        c_below += term
        if abs(term) < 1e-16 * max(abs(c_below), 1e-300) and n > n_cut + 10:
            break
        n += 1

    # 4. Principal value integral along [0, 4 lam]:
    # (chi / (4 pi)) * PV int_0^{4 lam} dy exp(-y t) cot(pi y / (2 Omega)) p(y) cos(p(y) x)
    # Use change of variable y = 2 lam (1 - cos theta) to remove endpoint square roots!
    # Handle poles at y = wn = 2 n Omega by subtracting the local 1/(y - wn) singularity.
    poles = [2.0 * n * Omega for n in range(1, n_cut + 1) if 2.0 * n * Omega < 4.0 * lam]

    def g_func(y):
        py = math.sqrt(max(y * (4.0 * lam - y), 0.0)) / v
        return math.exp(-y * t) * py * math.cos(py * x)

    # Subtract sum_n (2 Omega / pi) * g(wn) / (y - wn) and add analytic PV integral of 1/(y - wn)
    def integrand_reg(theta):
        y = 2.0 * lam * (1.0 - math.cos(theta))
        dy_dth = 2.0 * lam * math.sin(theta)
        if y < 1e-13:
            # y -> 0: cot(pi y / (2 Omega)) * p(y) -> (2 Omega / (pi y)) * sqrt(4 lam y)/v
            # with dy_dth = 2 lam sin(theta) ~ 2 lam theta, y ~ lam theta^2:
            # integrand * dy_dth -> (2 Omega / pi) * (2 lam / v) * 2
            return (4.0 * Omega * lam / (math.pi * v)) * 2.0
        val = 0.0
        gy = g_func(y)
        # Check if very close to a pole
        near = False
        for wn in poles:
            if abs(y - wn) < 1e-8 * Omega:
                near = True
                break
        if near:
            # Smooth limit at pole wn: cot(pi(wn+d)/(2O)) g(wn+d) - (2O/pi) g(wn)/d -> (2O/pi) g'(wn)
            eps = 1e-6 * min(Omega, lam)
            gp = (g_func(y + eps) - g_func(y - eps)) / (2.0 * eps)
            val = (2.0 * Omega / math.pi) * gp
            for wn in poles:
                if abs(y - wn) >= 1e-8 * Omega:
                    val -= (2.0 * Omega / math.pi) * g_func(wn) / (y - wn)
        else:
            val = (1.0 / math.tan(math.pi * y / (2.0 * Omega))) * gy
            for wn in poles:
                val -= (2.0 * Omega / math.pi) * g_func(wn) / (y - wn)
        return val * dy_dth

    pv_reg, _ = integrate.quad(integrand_reg, 0.0, math.pi, limit=400, epsabs=1e-13, epsrel=1e-11)
    pv_analytic = 0.0
    for wn in poles:
        pv_analytic += (2.0 * Omega / math.pi) * g_func(wn) * math.log((4.0 * lam - wn) / wn)
    c_pv = (chi / (4.0 * math.pi)) * (pv_reg + pv_analytic)
    return c_plus + c_on + c_below + c_pv


# ---------------------------------------------------------------------------
# Exact T = 0 evaluator in 1D (both x = 0 and x > 0)
# ---------------------------------------------------------------------------

def eval_C_T0_1d(x, t, lam, v=1.0, chi=1.0):
    """Exact T = 0 symmetrized correlator C_{T=0}(x, t) for x > 0, t >= 0."""
    if x > v * t:
        # C_{T=0}(x, t) = -(chi / (2 pi v)) int_0^inf dy sqrt(y(y+4lam)) cosh(y t) exp(-(x/v)sqrt(y(y+4lam)))
        # Substitute u = sqrt(y(y+4lam)) => y = sqrt(u^2 + 4 lam^2) - 2 lam, dy = u / sqrt(u^2 + 4 lam^2) du
        def f_out(u):
            y = math.sqrt(u * u + 4.0 * lam * lam) - 2.0 * lam
            dy_du = u / math.sqrt(u * u + 4.0 * lam * lam)
            arg1 = y * t - (x / v) * u
            arg2 = -y * t - (x / v) * u
            return u * dy_du * 0.5 * (math.exp(arg1) + math.exp(arg2))
        val, _ = integrate.quad(f_out, 0.0, np.inf, limit=300, epsabs=1e-14, epsrel=1e-11)
        return -(chi / (2.0 * math.pi * v)) * val
    else:
        # Use arch contour at T = 0: omega = s + i (y0 - c (sqrt(s^2+s0^2)-s0))?
        # Wait: at T = 0, coth -> sgn(Re omega), so use exact real-axis rotated integral on Q1 & Q4!
        # Formula derived in text (exact for 0 < x < v t):
        # I_1 = +(chi/(4 pi)) int_0^{4 lam} dy e^{-y t} p(y) sin(p(y) x)
        # I_2 = -(chi/(4 pi v)) int_{4 lam}^inf dy sqrt(y(y-4lam)) e^{-y t + (x/v) sqrt(y(y-4lam))}
        # I_3 = -(chi/(4 pi v)) int_0^inf dy sqrt(y(y+4lam)) e^{-y t - (x/v) sqrt(y(y+4lam))}
        def f1(theta):
            y = 2.0 * lam * (1.0 - math.cos(theta))
            dy_dth = 2.0 * lam * math.sin(theta)
            py = (2.0 * lam / v) * math.sin(theta)
            return math.exp(-y * t) * py * math.sin(py * x) * dy_dth
        # Split [0, pi] at oscillations if p_max * x is large
        # Better: for small-y peak, integrate on [0, theta_c] + [theta_c, pi] using adaptive quadrature
        n_osc = max(int(math.ceil((2.0 * lam * x / v) / math.pi)), 1)
        I1 = 0.0
        # Split near 0 where e^{-y t} is O(1) (y ~ 30/t => theta ~ sqrt(30/(lam*t)))
        th_cut = min(math.pi, math.sqrt(max(60.0 / max(lam * t, 1e-6), 1e-8)))
        n_sub = max(min(int(math.ceil((2.0 * lam * x / v) * th_cut / math.pi)) * 4, 400), 8)
        edges = np.linspace(0.0, th_cut, n_sub + 1)
        for j in range(n_sub):
            seg, _ = integrate.quad(f1, edges[j], edges[j + 1], limit=100, epsabs=1e-14, epsrel=1e-11)
            I1 += seg
        if th_cut < math.pi:
            seg, _ = integrate.quad(f1, th_cut, math.pi, limit=200, epsabs=1e-14, epsrel=1e-11)
            I1 += seg
        I1 *= chi / (4.0 * math.pi)

        def f2(u):
            # u = sqrt(y(y-4lam)) => y = 2 lam + sqrt(u^2 + 4 lam^2)
            y = 2.0 * lam + math.sqrt(u * u + 4.0 * lam * lam)
            dy_du = u / math.sqrt(u * u + 4.0 * lam * lam)
            arg = -y * t + (x / v) * u
            if arg < -700.0:
                return 0.0
            return u * dy_du * math.exp(arg)
        I2, _ = integrate.quad(f2, 0.0, np.inf, limit=200, epsabs=1e-14, epsrel=1e-11)
        I2 *= -chi / (4.0 * math.pi * v)

        def f3(u):
            y = math.sqrt(u * u + 4.0 * lam * lam) - 2.0 * lam
            dy_du = u / math.sqrt(u * u + 4.0 * lam * lam)
            arg = -y * t - (x / v) * u
            if arg < -700.0:
                return 0.0
            return u * dy_du * math.exp(arg)
        I3, _ = integrate.quad(f3, 0.0, np.inf, limit=200, epsabs=1e-14, epsrel=1e-11)
        I3 *= -chi / (4.0 * math.pi * v)

        return I1 + I2 + I3


# ---------------------------------------------------------------------------
# MODULE 1: Exact Cross-Checks & Time-Domain Quantum FDT Verification
# ---------------------------------------------------------------------------

def run_module_1():
    print("=" * 78)
    print("MODULE 1: Independent Cross-Checks & Time-Domain Quantum FDT")
    print("=" * 78)
    lam = 2.0  # tau_J = 1/(4 lam) = 0.125, D = v^2/(4 lam) = 0.125
    Omega = 0.25  # gamma = lam / Omega = 8.0 (collapsed-wedge regime!)
    T = Omega / math.pi

    # 1a. Verify arch-contour T*Psi matches closed-form Bessel T*Psi to machine precision
    max_psi_err = 0.0
    for a in [0.1, 0.3, 0.5, 0.8]:
        t = 12.0
        x = a * t
        psi_bessel = T * psi_exact_1d(x, t, lam)
        psi_arch = eval_correlator_arch_1d(x, t, lam, Omega, kind="TPsi", n_quad=1400)
        rel_err = abs(psi_arch - psi_bessel) / abs(psi_bessel)
        max_psi_err = max(max_psi_err, rel_err)
    print(f"[1a] Arch-contour vs exact Bessel T*Psi max rel error: {max_psi_err:.3e}")
    assert max_psi_err < 1e-11, f"Psi mismatch: {max_psi_err}"

    # 1b. Verify arch-contour C(x, t) vs independent LHP branch-cut+Matsubara C(x, t)
    # Test across all three interior ray regimes (a < a_c, a_c < a < a_M, a_M < a < 1)
    gamma = lam / Omega
    ac = a_crit_sign(gamma)
    aM = a_crit_matsubara(gamma)
    print(f"     gamma = {gamma:.2f}, a_c = {ac:.6f}, a_M = {aM:.6f}")
    max_C_err = 0.0
    for a in [0.15, 0.38, 0.60, 0.85]:
        t = 6.0
        x = a * t
        c_arch = eval_correlator_arch_1d(x, t, lam, Omega, kind="C", n_quad=1400)
        c_lhp = eval_C_lhp_1d(x, t, lam, Omega)
        rel_err = abs(c_arch - c_lhp) / max(abs(c_arch), 1e-30)
        max_C_err = max(max_C_err, rel_err)
        print(f"     a={a:.2f}, t={t:.1f}: C_arch={c_arch:+.10e}, C_lhp={c_lhp:+.10e}, rel_err={rel_err:.2e}")
    assert max_C_err < 1e-8, f"C arch vs LHP mismatch: {max_C_err}"

    # 1c. Verify exact time-domain quantum FDT blurring on a coarse-grained density operator
    #     n_b(x) (Gaussian spatial smearing e^{-(b k)^2/2}, b = 0.3, removing the distributional
    #     delta-front at |x|=vt so C_b, F_b, Psi_b are C^inf smooth functions of t!):
    #       F_b(x, t) = int dt' g_Omega(t - t') C_b(x, t')
    #       T Psi_b(x, t) = int dt' D_Omega(t - t') C_b(x, t')
    #     Compute C_b, F_b, T*Psi_b directly via non-periodic 2D (k, omega) spectral integrals
    #     (zero FFT wrap-around!) using exact closed-form omega-integral for T*Psi_b and exact
    #     Gauss-Legendre + adaptive quadrature for C_b, F_b!
    lam_fdt = 1.0
    Omega_fdt = 0.5  # gamma = 2.0
    T_fdt = Omega_fdt / math.pi
    beta_fdt = math.pi / Omega_fdt
    b_reg = 0.3
    x0 = 4.0

    # At fixed k, exact closed-form Psi(k, t) = e^{-2 lam |t|} [cos(Om_k |t|) + (2 lam/Om_k) sin(Om_k |t|)]
    # Integrate over k with e^{-(b k)^2} cos(k x0) / pi (smooth and rapidly decaying in k!):
    def psi_b_exact(x, t):
        at = abs(t)
        def fk(k):
            disc = k * k - 4.0 * lam_fdt * lam_fdt
            if disc >= 0.0:
                omk = math.sqrt(disc)
                val = math.cos(omk * at) + (2.0 * lam_fdt * at if omk == 0.0 else (2.0 * lam_fdt / omk) * math.sin(omk * at))
            else:
                kap = math.sqrt(-disc)
                val = math.cosh(kap * at) + (2.0 * lam_fdt / kap) * math.sinh(kap * at)
            return math.exp(-2.0 * lam_fdt * at - (b_reg * k) ** 2) * math.cos(k * x) * val
        val, _ = integrate.quad(fk, 0.0, 12.0 / b_reg, limit=300, epsabs=1e-13, epsrel=1e-11)
        return val / math.pi

    # For C_b(x, t) and F_b(x, t), compute directly from exact spectral density Im R_b(omega, x):
    #   Im R_b(omega, x) = (1/pi) int_0^inf dk cos(k x) e^{-(b k)^2} * (4 lam k^2 omega) / ((k^2 - omega^2)^2 + (4 lam omega)^2)
    # Use clustered grid k = k_max * t_k^5 (resolves diffusive peak k ~ sqrt(omega/D) down to omega ~ 1e-28!)
    k_max = 8.0 / b_reg
    N_k = 1600
    tk = np.linspace(0.0, 1.0, N_k)
    dtk = tk[1] - tk[0]
    w_tk = np.ones(N_k) * dtk
    w_tk[0] *= 0.5
    w_tk[-1] *= 0.5
    k_g = k_max * (tk ** 5)
    w_k = w_tk * (5.0 * k_max * (tk ** 4))
    kern_k = (1.0 / math.pi) * w_k * np.cos(k_g * x0) * np.exp(-(b_reg * k_g) ** 2) * (4.0 * lam_fdt * k_g * k_g)

    def imR_b(om):
        om_a = np.atleast_1d(om)[:, None]
        denom = (k_g[None, :] ** 2 - om_a ** 2) ** 2 + (4.0 * lam_fdt * om_a) ** 2
        # Avoid 0/0 at k=0 (kern_k[0]=0)
        denom = np.where(denom == 0.0, 1.0, denom)
        res = np.sum((kern_k[None, :] * om_a) / denom, axis=1)
        return res[0] if np.ndim(om) == 0 else res

    # Compute C_b(x0, t) and F_b(x0, t) using omega = om_max * r^4 (resolves om -> 0 down to 1e-22!)
    om_max = 12.0 / b_reg
    N_r = 3500
    r_g = np.linspace(1e-6, 1.0, N_r)
    dr = r_g[1] - r_g[0]
    w_r = np.ones(N_r) * dr
    w_r[0] *= 0.5
    w_r[-1] *= 0.5
    om_u = om_max * (r_g ** 4)
    w_om = w_r * (4.0 * om_max * (r_g ** 3))
    imR_u = imR_b(om_u)
    z_u = 0.5 * beta_fdt * om_u
    z_u_safe = np.minimum(z_u, 50.0)
    coth_u = np.where(z_u > 50.0, 1.0, 1.0 / np.tanh(z_u_safe))
    csch_u = np.where(z_u > 50.0, 0.0, 1.0 / np.sinh(z_u_safe))
    weight_C = (1.0 / math.pi) * w_om * coth_u * imR_u
    weight_F = (1.0 / math.pi) * w_om * csch_u * imR_u

    def eval_Cb(t_arr):
        t_a = np.atleast_1d(t_arr)[:, None]
        return np.sum(np.cos(t_a * om_u[None, :]) * weight_C[None, :], axis=1)

    def eval_Fb(t_arr):
        t_a = np.atleast_1d(t_arr)[:, None]
        return np.sum(np.cos(t_a * om_u[None, :]) * weight_F[None, :], axis=1)

    # Verify time-domain quantum FDT convolutions at t_test in [1.0, 2.0, 6.0, 8.0, 12.0]
    # using adaptive quadrature on s = t - t' in [-S_win, S_win] (S_win = 45/Omega_fdt => kernel < 1e-19)!
    S_win = 45.0 / Omega_fdt
    # Pre-evaluate C_b on a fine grid for cubic spline interpolation inside [-105, 105]
    t_sp = np.linspace(-S_win - 15.0, S_win + 15.0, 4001)
    C_sp = eval_Cb(t_sp)
    from scipy.interpolate import CubicSpline
    cs_C = CubicSpline(t_sp, C_sp)

    max_g_err = 0.0
    max_D_err = 0.0
    for t_test in [1.0, 2.0, 6.0, 8.0, 12.0]:
        F_direct = float(eval_Fb([t_test])[0])
        TPsi_direct = T_fdt * psi_b_exact(x0, t_test)

        # Convolve with g_Omega(s) = (Omega/pi)/cosh(Omega s)
        F_conv, _ = integrate.quad(
            lambda s: (Omega_fdt / math.pi) / math.cosh(Omega_fdt * s) * float(cs_C(t_test - s)),
            -S_win, S_win, limit=300, epsabs=1e-12, epsrel=1e-10
        )
        # Convolve with D_Omega(s) = -(2 Omega / pi^2) ln tanh(Omega |s|/2)
        def D_integrand(s):
            return -(2.0 * Omega_fdt / (math.pi ** 2)) * math.log(math.tanh(0.5 * Omega_fdt * s)) * (
                float(cs_C(t_test - s)) + float(cs_C(t_test + s))
            )
        TPsi_conv, _ = integrate.quad(D_integrand, 0.0, S_win, points=[1e-4, 0.01, 0.5, 4.0], limit=300, epsabs=1e-12, epsrel=1e-10)

        err_g = abs(F_conv - F_direct) / max(abs(F_direct), 1e-12)
        abs_D = abs(TPsi_conv - TPsi_direct)
        err_D = abs_D / abs(TPsi_direct) if abs(TPsi_direct) > 1e-5 else abs_D
        max_g_err = max(max_g_err, err_g)
        max_D_err = max(max_D_err, err_D)
        print(f"     t={t_test:4.1f} (x0={x0:.1f}): F_conv={F_conv:+.8e} vs F={F_direct:+.8e} (rel={err_g:.2e}); "
              f"TPsi_conv={TPsi_conv:+.8e} vs TPsi={TPsi_direct:+.8e} (err={err_D:.2e})")
    assert max_g_err < 1e-6, f"Time-domain FDT g_Omega error too large: {max_g_err}"
    assert max_D_err < 1e-5, f"Time-domain FDT D_Omega error too large: {max_D_err}"
    print(f"[1c] Time-domain quantum FDT max errors: g_Omega={max_g_err:.2e}, D_Omega={max_D_err:.2e}")


# ---------------------------------------------------------------------------
# MODULE 2: Exact Microscopic Unitary Lattice Model (Luttinger Chain + Ohmic Bath)
# ---------------------------------------------------------------------------

def run_module_2():
    print("\n" + "=" * 78)
    print("MODULE 2: Strictly Local Current-Coupled Gaussian Lattice (Exact Normal Modes)")
    print("=" * 78)
    # Strictly local, compactification-invariant minimal current-coupled lattice Hamiltonian:
    # H_local = sum_j [ (v^2 / 2) ((phi_{j+1} - phi_j)/dx)^2
    #                 + (1/2) (pi_j - sum_m g_m X_{j,m})^2
    #                 + sum_m (1/2) (P_{j,m}^2 + w_m^2 X_{j,m}^2) ]
    # Bare phi_j never appears without the lattice difference n_j = -(phi_{j+1} - phi_j)/dx!
    # Physical current J_phys,j = pi_j - sum_m g_m X_{j,m} = d_t phi_j obeys exact continuity
    # d_t n_j + (J_{j+1} - J_j)/dx = 0.
    # For any finite discrete bath, H_local is canonically equivalent via dual oscillator basis
    # (c_m = w_m * g_m, where g_m = sqrt(eta * wc / M_B)) to the normal-mode dynamical matrix M(k):
    #   M_{00}(k) = Omega_0(k)^2 + sum_m c_m^2 / w_m^2,  Omega_0(k) = (2 v / dx) |sin(k dx / 2)|
    #   M_{0,m} = M_{m,0} = c_m,  M_{m,m} = w_m^2.
    # We verify this exact canonical equivalence directly via symplectic matrix J @ H_local(k) below (Module 2b).
    # Exact canonical unitary correlators of n_j(t):
    #   |n_k|^2 = (4 / dx^2) sin^2(k dx / 2) * |phi_k|^2 = (Omega_0(k)^2 / v^2) |phi_k|^2.
    # With chi = 1, v = 1:
    #   R_micro(x, t) = (1 / (L dx)) sum_k cos(k x) * Omega_0(k)^2 * sum_a (|U_{0,a}|^2 / w_a) sin(w_a t)
    #   Psi_micro(x, t) = (1 / (L dx)) sum_k cos(k x) * Omega_0(k)^2 * sum_a (|U_{0,a}|^2 / w_a^2) cos(w_a t)
    #   C_micro(x, t) = (1 / (L dx)) sum_k cos(k x) * Omega_0(k)^2 * sum_a (|U_{0,a}|^2 / (2 w_a)) coth(beta w_a / 2) cos(w_a t)
    #   F_micro(x, t) = (1 / (L dx)) sum_k cos(k x) * Omega_0(k)^2 * sum_a (|U_{0,a}|^2 / (2 w_a)) csch(beta w_a / 2) cos(w_a t)
    dx = 0.20
    L = 400  # physical length 80.0 (zero wrap-around for t = 15.0 < 40.0)
    v = 1.0
    lam = 0.5  # tau_J = 0.5, D = 0.5, ell = v*tau_J = 0.5 = 2.5*dx (clean continuum + MIR satisfied!)
    eta = 4.0 * lam
    wc = 30.0  # bath cutoff omega_c = 30 = 15 * (4 lam), tau_eq/tau_J = 1/15 = 6.7%
    Omega = 0.10  # gamma = lam / Omega = 5.0 (collapsed-wedge quantum regime!), Omega^{-1} = 10.0
    beta = math.pi / Omega
    T = Omega / math.pi

    M_B = 400
    m_idx = np.arange(M_B)
    theta_m = (m_idx + 0.5) * (0.5 * math.pi / M_B)
    w_m = wc * np.tan(theta_m)
    c_m = w_m * math.sqrt(eta * wc / M_B)
    counterterm = np.sum((c_m / w_m) ** 2)  # = eta * wc exactly!

    # Check discrete bath self-energy at w = 1.0 + 0.5j (well above bath level spacing dw ~ 0.118):
    w_chk = 1.0 + 0.5j
    sig_num = np.sum(-(c_m ** 2) * (w_chk ** 2) / (w_m ** 2 * (w_m ** 2 - w_chk ** 2)))
    sig_ex = -1.0j * eta * w_chk / (1.0 - 1.0j * w_chk / wc)
    print(f"[2a] Discrete unitary bath self-energy check: num={sig_num:.6f}, exact={sig_ex:.6f}, "
          f"rel_err={abs(sig_num - sig_ex)/abs(sig_ex):.2e}")
    assert abs(sig_num - sig_ex) / abs(sig_ex) < 1e-3

    # [2b] Direct symplectic check of strictly local current-coupled H_local(k) vs dual M(k)
    M_chk = 40
    idx_chk = np.arange(M_chk)
    w_chk_arr = wc * np.tan((idx_chk + 0.5) * (0.5 * math.pi / M_chk))
    g_chk = np.full(M_chk, math.sqrt(eta * wc / M_chk))
    c_chk = w_chk_arr * g_chk
    N_chk = 1 + M_chk
    J_sym = np.zeros((2 * N_chk, 2 * N_chk))
    J_sym[:N_chk, N_chk:] = np.eye(N_chk)
    J_sym[N_chk:, :N_chk] = -np.eye(N_chk)
    max_w_diff = 0.0
    max_r_diff = 0.0
    t_sym = 2.5
    for k_rep in (0.5, 1.7, 3.0):
        om0_sq_c = ((2.0 * v / dx) * math.sin(0.5 * k_rep * dx)) ** 2
        M_dual = np.zeros((N_chk, N_chk))
        M_dual[0, 0] = om0_sq_c + np.sum(g_chk ** 2)
        M_dual[0, 1:] = c_chk
        M_dual[1:, 0] = c_chk
        M_dual[np.arange(1, N_chk), np.arange(1, N_chk)] = w_chk_arr ** 2
        ev_d, vec_d = linalg.eigh(M_dual)
        wa_d = np.sqrt(ev_d)

        H_loc = np.zeros((2 * N_chk, 2 * N_chk))
        H_loc[0, 0] = om0_sq_c
        H_loc[N_chk, N_chk] = 1.0
        H_loc[N_chk, 1:N_chk] = -g_chk
        H_loc[1:N_chk, N_chk] = -g_chk
        H_loc[1:N_chk, 1:N_chk] = np.outer(g_chk, g_chk) + np.diag(w_chk_arr ** 2)
        H_loc[N_chk + 1:, N_chk + 1:] = np.eye(M_chk)

        JH = J_sym @ H_loc
        # Exact operator continuity: d_t phi = Pi - sum_m g_m X_m = J_phys
        expected_row0 = np.concatenate([[0.0], -g_chk, [1.0], np.zeros(M_chk)])
        assert np.allclose(JH[0, :], expected_row0, atol=1e-14), "Continuity check failed!"
        ev_l = linalg.eigvals(JH)
        wa_l = np.sort(np.imag(ev_l[np.imag(ev_l) > 0]))
        max_w_diff = max(max_w_diff, float(np.max(np.abs(wa_l - wa_d))))

        Phi_t = linalg.expm(t_sym * JH)
        r_loc = float(om0_sq_c * Phi_t[0, N_chk])
        r_dual = float(om0_sq_c * np.sum((vec_d[0, :] ** 2) * np.sin(wa_d * t_sym) / wa_d))
        max_r_diff = max(max_r_diff, abs(r_loc - r_dual))
    print(f"[2b] Direct symplectic H_local vs dual M(k) (M_B={M_chk}, k in {{0.5,1.7,3.0}}): "
          f"max|dw|={max_w_diff:.2e}, max|dR_k(t={t_sym})|={max_r_diff:.2e}")
    assert max_w_diff < 1e-8 and max_r_diff < 1e-9

    t0 = 15.0  # Omega * t0 = 1.5, lam * t0 = 7.5; clean continuum hydro & spacelike signal!
    a_list = [0.10, 0.20, 0.35, 0.48, 0.65, 0.85, 1.15]
    x_list = [round(a * v * t0 / dx) * dx for a in a_list]
    a_actual = [xv / (v * t0) for xv in x_list]

    # Include exact grand-canonical k = 0 conserved-charge mode: chi / (L * dx) for Psi, chi*T / (L * dx) for C, F!
    Psi_mic = np.full(len(x_list), 1.0 / (L * dx))
    C_mic = np.full(len(x_list), T / (L * dx))
    F_mic = np.full(len(x_list), T / (L * dx))

    M_base = np.zeros((1 + M_B, 1 + M_B))
    M_base[0, 1:] = c_m
    M_base[1:, 0] = c_m
    M_base[np.arange(1, 1 + M_B), np.arange(1, 1 + M_B)] = w_m ** 2

    x_arr = np.array(x_list)
    for j in range(1, L // 2 + 1):
        k = 2.0 * math.pi * j / (L * dx)
        weight_k = 1.0 if (j == L // 2) else 2.0
        Om0_sq = ((2.0 * v / dx) * math.sin(0.5 * k * dx)) ** 2
        M_base[0, 0] = Om0_sq + counterterm
        evals, evecs = linalg.eigh(M_base)
        evals = np.maximum(evals, 1e-18)
        wa = np.sqrt(evals)
        u0_sq = evecs[0, :] ** 2
        cos_wt = np.cos(wa * t0)
        z_a = 0.5 * beta * wa
        z_a_safe = np.minimum(z_a, 50.0)
        coth_a = np.where(z_a > 50.0, 1.0, 1.0 / np.tanh(z_a_safe))
        csch_a = np.where(z_a > 50.0, 0.0, 1.0 / np.sinh(z_a_safe))

        psi_k = Om0_sq * np.sum((u0_sq / (wa * wa)) * cos_wt)
        c_k = Om0_sq * np.sum((u0_sq / (2.0 * wa)) * coth_a * cos_wt)
        f_k = Om0_sq * np.sum((u0_sq / (2.0 * wa)) * csch_a * cos_wt)

        cos_kx = np.cos(k * x_arr)
        Psi_mic += (weight_k / (L * dx)) * cos_kx * psi_k
        C_mic += (weight_k / (L * dx)) * cos_kx * c_k
        F_mic += (weight_k / (L * dx)) * cos_kx * f_k

    # Compare microscopic unitary lattice chain vs continuum quantum Cattaneo EFT!
    gamma = lam / Omega
    print(f"[2b] Microscopic unitary lattice (L={L}, M_B={M_B}, dx={dx}, wc={wc}, gamma={gamma:.1f}, t={t0:.1f}):")
    print(f"     a_c = {a_crit_sign(gamma):.4f}, a_M = {a_crit_matsubara(gamma):.4f}")
    print(f"     {'a':>6s} | {'T*Psi_mic':>12s} {'T*Psi_EFT':>12s} | {'C_mic':>12s} {'C_EFT':>12s} | {'F_mic':>12s} {'F_EFT':>12s}")
    eft_rows = []
    for idx, (a, xv) in enumerate(zip(a_actual, x_list)):
        if xv == 0.0:
            psi_eft = T * psi_exact_1d(0.0, t0, lam)
            c_eft = eval_correlator_arch_1d(1e-4, t0, lam, Omega, kind="C", n_quad=1400)
            f_eft = eval_correlator_arch_1d(1e-4, t0, lam, Omega, kind="F", n_quad=1400)
        else:
            psi_eft = T * psi_exact_1d(xv, t0, lam)
            c_eft = eval_correlator_arch_1d(xv, t0, lam, Omega, kind="C", n_quad=1400)
            f_eft = eval_correlator_arch_1d(xv, t0, lam, Omega, kind="F", n_quad=1400)
        eft_rows.append((a, psi_eft, c_eft, f_eft))
        print(f"     {a:6.3f} | {T*Psi_mic[idx]:+12.4e} {psi_eft:+12.4e} | "
              f"{C_mic[idx]:+12.4e} {c_eft:+12.4e} | {F_mic[idx]:+12.4e} {f_eft:+12.4e}")
    for idx, (a, psi_eft, c_eft, f_eft) in enumerate(eft_rows):
        if a <= 0.50:
            assert C_mic[idx] > 0 and F_mic[idx] > 0 and Psi_mic[idx] > 0
            assert abs(T * Psi_mic[idx] - psi_eft) / abs(psi_eft) < 0.01
            assert abs(C_mic[idx] - c_eft) / abs(c_eft) < 0.01
            assert abs(F_mic[idx] - f_eft) / abs(f_eft) < 0.01
        elif 0.80 <= a <= 0.95:
            # Matsubara quantum regime: C < 0, F > 0, |C| >> T*Psi!
            assert C_mic[idx] < 0 and F_mic[idx] > 0
            assert abs(C_mic[idx] - c_eft) / abs(c_eft) < 0.05
            assert abs(F_mic[idx] - f_eft) / abs(f_eft) < 0.05
            assert abs(C_mic[idx]) > 10.0 * abs(T * Psi_mic[idx])
        elif a > 1.1:
            # Outside light cone: approximate (numerical) causality of finite-lattice Psi_mic
            # (|T*Psi_mic| << |C_mic| and < 1e-7, robust across BLAS/NumPy/SciPy versions)
            rel_psi = abs(T * Psi_mic[idx]) / abs(C_mic[idx])
            print(f"     [outside cone a={a:.3f}] |T*Psi_mic|={abs(T*Psi_mic[idx]):.2e}, |T*Psi_mic|/|C_mic|={rel_psi:.2e}")
            assert rel_psi < 1e-2 and abs(T * Psi_mic[idx]) < 1e-7
            assert C_mic[idx] < 0 and F_mic[idx] > 0
            assert abs(C_mic[idx] - c_eft) / abs(c_eft) < 0.08
            assert abs(F_mic[idx] - f_eft) / abs(f_eft) < 0.05


# ---------------------------------------------------------------------------
# MODULE 3: Diffusion Near Time Axis & Sub-Planckian / Planckian Hierarchy
# ---------------------------------------------------------------------------

def run_module_3():
    print("\n" + "=" * 78)
    print("MODULE 3: Diffusion Near Time Axis & Sub-Planckian vs Planckian Onset")
    print("=" * 78)
    lam = 5.0  # tau_J = 0.05, D = 0.05
    D = 1.0 / (4.0 * lam)
    Omega = 0.05  # gamma = lam / Omega = 100.0 (deep collapsed-wedge regime!), Omega^{-1} = 20.0
    T = Omega / math.pi

    # 3a. Along x = 0 (very small x = 1e-5 for exact arch integral):
    # Sub-Planckian window tau_J = 0.05 << t << Omega^{-1} = 20:
    #   Psi(0, t) ~ 1/sqrt(4 pi D t)  ALREADY diffusive!
    #   C(0, t) ~ -1 / (8 sqrt(pi D) t^{3/2})  NEGATIVE zero-point quantum diffusion!
    #   F(0, t) obeys Qi-Milekhin-Delacretaz bound |F'(t)/F(t)| <= Omega!
    print("[3a] Time axis (x -> 0) at gamma = 100 (tau_J = 0.05, Omega^{-1} = 20.0):")
    for t in [0.5, 1.0, 2.0, 20.0, 100.0, 400.0]:
        x_eps = 1e-4 * math.sqrt(4.0 * D * t)
        psi_val = psi_exact_1d(0.0, t, lam)
        psi_diff = 1.0 / math.sqrt(4.0 * math.pi * D * t)
        c_val = eval_correlator_arch_1d(x_eps, t, lam, Omega, kind="C", n_quad=1400)
        f_val = eval_correlator_arch_1d(x_eps, t, lam, Omega, kind="F", n_quad=1400)
        c_t0_pred = -1.0 / (8.0 * math.sqrt(math.pi * D) * (t ** 1.5))
        c_cl_pred = T / math.sqrt(4.0 * math.pi * D * t)
        print(f"     t={t:6.1f} (Om*t={Omega*t:5.2f}): Psi/Psi_diff={psi_val/psi_diff:.5f} | "
              f"C={c_val:+.4e} (T=0:{c_t0_pred:+.4e}, cl:{c_cl_pred:+.4e}) | F={f_val:+.4e}")
        if t in [0.5, 1.0]:
            assert abs(psi_val / psi_diff - 1.0) < 0.06  # Retarded ALREADY diffusive!
            assert c_val < 0  # C is negative zero-point quantum!
            assert abs(c_val / c_t0_pred - 1.0) < 0.08
        if t == 400.0:
            # Verify leading classical diffusion AND exact O((Omega*t)^{-2}) KMS quantum corrections:
            # C(0, t) = (T/sqrt(4 pi D t)) * [1 - pi^2 / (16 (Omega t)^2) + ...]
            # F(0, t) = (T/sqrt(4 pi D t)) * [1 + pi^2 / (32 (Omega t)^2) + ...]
            c_kms_pred = c_cl_pred * (1.0 - (math.pi ** 2) / (16.0 * (Omega * t) ** 2))
            f_kms_pred = c_cl_pred * (1.0 + (math.pi ** 2) / (32.0 * (Omega * t) ** 2))
            print(f"     KMS O((Om*t)^-2) check at t=400: C/C_kms={c_val/c_kms_pred:.6f}, F/F_kms={f_val/f_kms_pred:.6f}")
            assert abs(c_val / c_kms_pred - 1.0) < 2e-4
            assert abs(f_val / f_kms_pred - 1.0) < 2e-4

    # 3b. Check Qi-Milekhin-Delacretaz bound |F'(0, t) / F(0, t)| <= Omega at ALL t > 0!
    max_qmd_ratio = 0.0
    for t in [0.1, 0.5, 1.0, 3.0, 10.0, 20.0, 50.0, 200.0]:
        dt_fd = 1e-3 * t
        x_eps = 1e-4 * math.sqrt(4.0 * D * t)
        fp = eval_correlator_arch_1d(x_eps, t + dt_fd, lam, Omega, kind="F", n_quad=1400)
        fm = eval_correlator_arch_1d(x_eps, t - dt_fd, lam, Omega, kind="F", n_quad=1400)
        f0 = eval_correlator_arch_1d(x_eps, t, lam, Omega, kind="F", n_quad=1400)
        log_deriv = abs((fp - fm) / (2.0 * dt_fd * f0))
        ratio = log_deriv / Omega
        max_qmd_ratio = max(max_qmd_ratio, ratio)
    print(f"[3b] Qi-Milekhin-Delacretaz bound max |F'(0,t)/F(0,t)| / Omega = {max_qmd_ratio:.6f} (must be <= 1)")
    assert max_qmd_ratio <= 1.0 + 1e-4

    # 3c. Parabolic diffusive slices x = xi * sqrt(4 D t) at t = 400 >> Omega^{-1} = 20 (even at gamma = 100!)
    t_diff = 400.0
    print(f"[3c] Parabolic diffusive scaling at gamma = 100, t = {t_diff:.0f} (a_c = {a_crit_sign(100.0):.4f}):")
    for xi in [0.0, 0.5, 1.0, 1.5, 2.0]:
        xv = max(xi * math.sqrt(4.0 * D * t_diff), 1e-4)
        gauss = (T / math.sqrt(4.0 * math.pi * D * t_diff)) * math.exp(-xi * xi)
        tpsi = T * psi_exact_1d(xv, t_diff, lam)
        cv = eval_correlator_arch_1d(xv, t_diff, lam, Omega, kind="C", n_quad=1400)
        fv = eval_correlator_arch_1d(xv, t_diff, lam, Omega, kind="F", n_quad=1400)
        print(f"     xi={xi:.1f} (a={xv/t_diff:.4f}): TPsi/G={tpsi/gauss:.5f}, C/G={cv/gauss:.5f}, F/G={fv/gauss:.5f}")
        if xi <= 1.5:
            assert abs(tpsi / gauss - 1.0) < 0.02
            assert abs(cv / gauss - 1.0) < 0.06
            assert abs(fv / gauss - 1.0) < 0.04


# ---------------------------------------------------------------------------
# MODULE 4: All Four Ray Regimes, Critical Rays a_c & a_M, Wedge Collapse
# ---------------------------------------------------------------------------

def run_module_4():
    print("\n" + "=" * 78)
    print("MODULE 4: All Four Ray Regimes, Bifurcation Rays a_c & a_M, Wedge Collapse")
    print("=" * 78)

    # 4a. Detailed ray scan at gamma = 5.0 (lam = 1.0, Omega = 0.2) across all 4 regimes
    lam = 1.0
    Omega = 0.2
    gamma = lam / Omega
    T = Omega / math.pi
    ac = a_crit_sign(gamma)
    aM = a_crit_matsubara(gamma)
    print(f"[4a] Ray scan at gamma = {gamma:.1f} (a_c = {ac:.6f}, a_M = {aM:.6f}):")
    print(f"     {'a':>6s} | {'G_Psi':>8s} {'G_R':>8s} {'G_ret':>8s} | {'G_C':>8s} {'G_F':>8s} {'G_th':>8s} | {'X_FC':>9s} {'X_FC_th':>9s} {'sgnC':>4s}")
    for a in [0.15, 0.30, 0.48, 0.52, 0.65, 0.80, 0.95, 1.15]:
        g_th = gamma_ret(a, lam) if a < aM else gamma_matsubara(a, lam, Omega)
        if a < aM:
            # Use larger t inside sign-reversal wedge so pole-saddle parameter Delta_y / sigma_omega >> 1
            t1 = max(100.0, (220.0 if a > ac else 60.0) / g_th)
            t2 = max(140.0, (300.0 if a > ac else 90.0) / g_th)
        else:
            gap = (gamma_ret(a, lam) - g_th) if a < 1.0 else g_th
            t1 = max(60.0, 45.0 / g_th, 6.0 / max(gap, 0.02))
            t2 = max(85.0, 65.0 / g_th, 9.0 / max(gap, 0.02))
        x1, x2 = a * t1, a * t2
        c1 = eval_correlator_arch_1d(x1, t1, lam, Omega, kind="C", n_quad=1800)
        c2 = eval_correlator_arch_1d(x2, t2, lam, Omega, kind="C", n_quad=1800)
        f1 = eval_correlator_arch_1d(x1, t1, lam, Omega, kind="F", n_quad=1800)
        f2 = eval_correlator_arch_1d(x2, t2, lam, Omega, kind="F", n_quad=1800)

        # Account for algebraic prefactor t^{-1/2} in saddle regime (a < a_M) vs t^0 in Matsubara (a > a_M)
        if a < aM:
            gC = -math.log(abs(c2 / c1) * math.sqrt(t2 / t1)) / (t2 - t1)
            gF = -math.log(abs(f2 / f1) * math.sqrt(t2 / t1)) / (t2 - t1)
            z = 0.5 * math.pi * y_saddle(a, lam) / Omega
            xfc_th = 1.0 / math.cos(z)
        else:
            gC = -math.log(abs(c2 / c1)) / (t2 - t1)
            gF = -math.log(abs(f2 / f1)) / (t2 - t1)
            xfc_th = -1.0

        xfc_num = f2 / c2
        if a < 1.0:
            p1, p2 = psi_exact_1d(x1, t1, lam), psi_exact_1d(x2, t2, lam)
            r1, r2 = R_exact_1d(x1, t1, lam), R_exact_1d(x2, t2, lam)
            gP = -math.log(abs(p2 / p1) * math.sqrt(t2 / t1)) / (t2 - t1)
            gR = -math.log(abs(r2 / r1) * math.sqrt(t2 / t1)) / (t2 - t1)
            g_ret_v = gamma_ret(a, lam)
        else:
            gP = float("nan")
            gR = float("nan")
            g_ret_v = float("nan")

        print(f"     {a:6.2f} | {gP:8.5f} {gR:8.5f} {g_ret_v:8.5f} | "
              f"{gC:8.5f} {gF:8.5f} {g_th:8.5f} | {xfc_num:+9.4f} {xfc_th:+9.4f} {int(math.copysign(1, c2)):+4d}")
        if a < 1.0:
            assert abs(gP - g_ret_v) / g_ret_v < 1e-3
            assert abs(gR - g_ret_v) / g_ret_v < 1e-3
        assert abs(gC - g_th) < 3e-3, f"gC mismatch at a={a}: {gC} vs {g_th}"
        assert abs(gF - g_th) < 3e-3, f"gF mismatch at a={a}: {gF} vs {g_th}"
        if abs(a - ac) > 0.04 and abs(a - aM) > 0.05:
            tol_xfc = 0.08 if a < aM else 0.005
            assert abs(xfc_num - xfc_th) / abs(xfc_th) < tol_xfc, f"X_FC mismatch at a={a}: {xfc_num} vs {xfc_th}"
        if a < ac:
            assert c2 > 0 and f2 > 0
        else:
            assert c2 < 0 and f2 > 0

    # 4b. Verify exact half-residue theorem RIGHT AT a = a_M (pole-saddle collision!)
    # C(a_M v t, t) / C_Matsubara_pole(a_M v t, t) -> 1/2 as t -> inf!
    w1 = 2.0 * Omega
    k1 = math.sqrt(w1 * (w1 + 4.0 * lam))
    pole_amp = -0.5 * T * k1
    print(f"[4b] Exact 1/2-residue check at pole-saddle collision a = a_M = {aM:.6f}:")
    ratios_C, ratios_F = [], []
    for t_col in [100.0, 400.0, 1600.0]:
        c_col = eval_correlator_arch_1d(aM * t_col, t_col, lam, Omega, kind="C", n_quad=1800)
        f_col = eval_correlator_arch_1d(aM * t_col, t_col, lam, Omega, kind="F", n_quad=1800)
        c_pole = pole_amp * math.exp(-gamma_matsubara(aM, lam, Omega) * t_col)
        f_pole = -c_pole
        rC, rF = c_col / c_pole, f_col / f_pole
        ratios_C.append(rC)
        ratios_F.append(rF)
        print(f"     t={t_col:6.1f}: C/C_pole = {rC:.6f}, F/F_pole = {rF:.6f} (exact limit: 0.500000)")
    rich_C = 2.0 * ratios_C[2] - ratios_C[1]
    rich_F = 2.0 * ratios_F[2] - ratios_F[1]
    print(f"     Richardson (t^-1/2 extrap): C/C_pole -> {rich_C:.6f}, F/F_pole -> {rich_F:.6f}")
    assert abs(ratios_C[2] - 0.5) < 0.025 and abs(rich_C - 0.5) < 0.005
    assert abs(ratios_F[2] - 0.5) < 0.025 and abs(rich_F - 0.5) < 0.005

    # 4c. Verify exact wedge collapse a_c(gamma) and a_M(gamma) across gamma in {0.1, 1, 5, 20, 100}
    print("[4c] Exact zero-crossing ray a_zero -> a_c(gamma) & Matsubara regime across gamma in {0.1, 1, 5, 20, 100}:")
    for gamma_val in [0.1, 1.0, 5.0, 20.0, 100.0]:
        Om_v = 1.0 / gamma_val  # fix lam = 1.0
        lam_v = 1.0
        ac_th = a_crit_sign(gamma_val)
        aM_th = a_crit_matsubara(gamma_val)
        # Choose t_scan so Gamma_ret(a_c) * t_scan = 250 (deep asymptotic regime, e^-250 ~ 1e-109, zero underflow!)
        t_scan = 250.0 / gamma_ret(ac_th, lam_v)
        lo = 0.85 * ac_th
        hi = min(0.5 * (ac_th + aM_th), 0.999)
        c_lo = eval_correlator_arch_1d(lo * t_scan, t_scan, lam_v, Om_v, kind="C", n_quad=1400)
        c_hi = eval_correlator_arch_1d(hi * t_scan, t_scan, lam_v, Om_v, kind="C", n_quad=1400)
        assert c_lo > 0 and c_hi < 0, f"Bracket failed at gamma={gamma_val}: c_lo={c_lo}, c_hi={c_hi}"
        for _ in range(30):
            mid = 0.5 * (lo + hi)
            cm = eval_correlator_arch_1d(mid * t_scan, t_scan, lam_v, Om_v, kind="C", n_quad=1200)
            if cm > 0:
                lo = mid
            else:
                hi = mid
        a_zero = 0.5 * (lo + hi)
        err_ac = abs(a_zero - ac_th) / ac_th

        # Also check Matsubara rate strictly inside the light cone (a_M < a_test < 1)
        a_test = 0.9995 if aM_th > 0.98 else 0.5 * (aM_th + 1.0)
        gM_th = gamma_matsubara(a_test, lam_v, Om_v)
        gap_v = gamma_ret(a_test, lam_v) - gM_th
        tA = min(400.0 / gM_th, max(25.0 / gM_th, 10.0 / gap_v))
        tB = min(500.0 / gM_th, tA + max(10.0 / gM_th, 3.0 / gap_v))
        cA = eval_correlator_arch_1d(a_test * tA, tA, lam_v, Om_v, kind="C", n_quad=1800)
        cB = eval_correlator_arch_1d(a_test * tB, tB, lam_v, Om_v, kind="C", n_quad=1800)
        gM_num = -math.log(abs(cB / cA)) / (tB - tA)
        err_gM = abs(gM_num - gM_th) / gM_th
        print(f"     gamma={gamma_val:5.1f}: a_zero={a_zero:.6f} vs a_c={ac_th:.6f} (rel={err_ac:.2e}) | "
              f"a_M={aM_th:.6f} | a_test={a_test:.4f}: G_M={gM_num:.6f} vs {gM_th:.6f} (rel={err_gM:.2e})")
        assert err_ac < 2e-2
        assert err_gM < 5e-4


# ---------------------------------------------------------------------------
# MODULE 5: Exact T = 0 Zero-Point Limit (Algebraic vs Exponential!)
# ---------------------------------------------------------------------------

def run_module_5():
    print("\n" + "=" * 78)
    print("MODULE 5: Exact T = 0 Limit (Algebraic C vs Exponential Retarded Response)")
    print("=" * 78)
    lam = 1.0
    D = 1.0 / (4.0 * lam)

    # 5a. Along fixed rays a in {0.3, 0.7, 1.3} at large t:
    #     C_{T=0}(a v t, t) -> -2 D / (pi (a v t)^3)  ALGEBRAIC!
    #     Psi(a v t, t) -> exp(-Gamma_ret(a) t)       EXPONENTIAL (and 0 for a > 1)!
    print("[5a] T = 0 fixed rays C_{T=0}(a t, t) vs exact algebraic asymptotic -2 D / (pi x^3):")
    for a in [0.3, 0.7, 1.3]:
        # Choose t so 4 lam a^2 t >= 100 (keeps exact O(180 (D t / x^2)^2) correction < 2%!)
        t = max(80.0, 120.0 / (4.0 * lam * a * a))
        x = a * t
        c0 = eval_C_T0_1d(x, t, lam)
        c_asym = -2.0 * D / (math.pi * (x ** 3))
        psi0 = psi_exact_1d(x, t, lam)
        rel = abs(c0 - c_asym) / abs(c_asym)
        print(f"     a={a:.1f}, t={t:.0f}: C_T0={c0:+.6e}, asym={c_asym:+.6e} (rel={rel:.3e}) | Psi={psi0:+.3e}")
        assert rel < 0.03, f"T=0 algebraic ray mismatch at a={a}: rel={rel}"
        if a > 1.0:
            assert psi0 == 0.0

    # 5b. Equal-time T = 0 spatial crossover:
    #     x << ell = v tau_J = 0.25 => Luttinger liquid -v/(2 pi x^2)
    #     x >> ell => quantum diffusive -2 D / (pi x^3)
    print("[5b] T = 0 equal-time crossover (ell = v*tau_J = 0.25):")
    for x in [0.005, 0.02, 0.25, 2.0, 10.0]:
        c_eq = eval_C_T0_1d(x, 0.0, lam)
        c_ll = -1.0 / (2.0 * math.pi * x * x)
        c_diff = -2.0 * D / (math.pi * x ** 3)
        print(f"     x={x:6.3f} (x/ell={x/0.25:6.2f}): C(x,0)={c_eq:+.6e} | LL={c_ll:+.6e} | diff={c_diff:+.6e}")
    assert abs(eval_C_T0_1d(0.005, 0.0, lam) / (-1.0 / (2.0 * math.pi * 0.005 ** 2)) - 1.0) < 0.04
    assert abs(eval_C_T0_1d(10.0, 0.0, lam) / (-2.0 * D / (math.pi * 10.0 ** 3)) - 1.0) < 0.02


# ---------------------------------------------------------------------------
# MODULE 6: Finite Local-Equilibration Cutoff omega_c = tau_eq^{-1}
# ---------------------------------------------------------------------------

def run_module_6():
    print("\n" + "=" * 78)
    print("MODULE 6: Finite Local-Equilibration Cutoff omega_c = tau_eq^{-1}")
    print("=" * 78)
    lam = 1.0  # 4 lam = tau_J^{-1} = 4.0
    wc = 80.0  # omega_c = 20 * (4 lam) => tau_J / tau_eq = 20.0
    Omega = 0.1  # gamma = lam / Omega = 10.0

    # 6a. Exact poles of denominator: -om^2(1 - i om/wc) - 4 i lam om + v^2 k^2 (1 - i om/wc) = 0
    # Multiply by i wc: om^3 + i wc om^2 - (v^2 k^2 + 4 lam wc) om - i wc v^2 k^2 = 0
    print(f"[6a] Exact pole hierarchy for omega_c/(4 lam) = {wc/(4*lam):.1f}:")
    for k in [0.0, 0.2, 2.0, 10.0, 50.0, 500.0]:
        coeffs = [1.0, 1.0j * wc, -(k * k + 4.0 * lam * wc), -1.0j * wc * k * k]
        roots = np.roots(coeffs)
        roots = sorted(roots, key=lambda r: -r.imag)
        assert all(r.imag <= 1e-12 for r in roots), f"Unstable UHP pole at k={k}: {roots}"
        print(f"     k={k:5.1f}: poles = {[f'{r.real:+.4f}{r.imag:+.4f}i' for r in roots]}")
        if k == 0.0:
            # Verify exact quadratic poles -i (wc/2) (1 -+ sqrt(1 - 16 lam / wc))
            wJ_ex = -0.5 * wc * (1.0 - math.sqrt(1.0 - 16.0 * lam / wc))
            weq_ex = -0.5 * wc * (1.0 + math.sqrt(1.0 - 16.0 * lam / wc))
            assert abs(roots[0]) < 1e-12
            assert abs(roots[1].imag - wJ_ex) < 1e-11
            assert abs(roots[2].imag - weq_ex) < 1e-11
        if k == 500.0:
            # Verify exact asymptotic ballistic light-cone velocity -> +- v = +- 1!
            re_parts = sorted([abs(r.real) for r in roots])
            assert abs(re_parts[-1] / k - 1.0) < 1e-3

    # 6b. Verify Matsubara ray rate stability under finite omega_c:
    # Exact first Matsubara rate: a * sqrt(2 Om * (2 Om + 4 lam / (1 + 2 Om/wc))) - 2 Om
    for a in [0.5, 0.8, 1.0]:
        gM_inf = gamma_matsubara(a, lam, Omega)
        gM_wc = a * math.sqrt(2.0 * Omega * (2.0 * Omega + 4.0 * lam / (1.0 + 2.0 * Omega / wc))) - 2.0 * Omega
        rel_shift = abs(gM_wc - gM_inf) / gM_inf
        print(f"[6b] a={a:.1f}: G_M(wc=inf)={gM_inf:.6f}, G_M(wc={wc:.0f})={gM_wc:.6f}, rel_shift={rel_shift:.3e}")
        assert rel_shift < 2.0 * (Omega / wc)


# ---------------------------------------------------------------------------
# MODULE 7: Higher Spatial Dimension d = 3 Check
# ---------------------------------------------------------------------------

def run_module_7():
    print("\n" + "=" * 78)
    print("MODULE 7: Higher-Dimensional (d = 3) Exact Check")
    print("=" * 78)
    # In d = 3, R^(3)(omega, r) = (chi / (4 pi r)) q(omega)^2 exp(i q(omega) r) for r > 0.
    # => C^(3)(r, t) = (chi / (2 pi r)) Im int (dw / 2pi) cos(w t) coth(beta w / 2) q(w)^2 exp(i q(w) r)
    # Wait: check exact sign/factor!
    # R^(3)(w, k) = chi v^2 k^2 / (v^2 k^2 - v^2 q^2) = chi + chi q^2 / (k^2 - q^2).
    # int (d^3k / (2pi)^3) e^{i k.r} / (k^2 - q^2) = e^{i q r} / (4 pi r).
    # So R^(3)(w, r) = chi delta^(3)(r) + (chi / (4 pi r)) q(w)^2 e^{i q(w) r}.
    # Im R^(3)(w, r) = (1/(2i)) [R^(3)(w, r) - R^(3)(-w, r)] =>
    # C^(3)(r, t) = (1/(2i)) int (dw/(2pi)) (e^{-iwt} + e^{iwt}) coth(beta w / 2) (chi/(4 pi r)) q(w)^2 e^{i q(w) r}.
    # At UHP Matsubara pole w = i w_n: Res coth = 2/beta = 2 T, q(i w_n)^2 = -w_n(w_n+4lam)/v^2,
    # +2 pi i * (1/(2i)) * (1/(2pi)) * 2 T * (chi/(4 pi r)) * (-w_n(w_n+4lam)/v^2) = -(chi T / (4 pi v^2 r)) w_n(w_n+4lam)!
    # Check d=3 C_- residue (for r = a v t, a > a_M):
    #   C^(3)_M(a v t, t) = -(chi T / (4 pi v^2 a v t)) * w_1 (w_1 + 4 lam) * exp(-Gamma_M(a) t)
    #   F^(3)_M(a v t, t) = +(chi T / (4 pi v^2 a v t)) * w_1 (w_1 + 4 lam) * exp(-Gamma_M(a) t)
    lam = 1.0
    Omega = 0.2  # gamma = 5.0, a_M = 0.552786
    T = Omega / math.pi
    beta = math.pi / Omega

    def eval_C3_arch(r, t, kind="C", n_quad=1400):
        # Exact d=3 arch contour for r > 0, t > 0
        def sum_plus(sign_t):
            tot = 0.0
            n = 1
            while True:
                wn = 2.0 * n * Omega
                kn = math.sqrt(wn * (wn + 4.0 * lam))
                arg = sign_t * wn * t - r * kn
                if arg < -700 and n > 5:
                    break
                pref = -(T / (4.0 * math.pi * r)) * (kn * kn)
                if kind == "F":
                    pref *= (-1.0) ** n
                term = pref * math.exp(arg)
                tot += term
                if abs(term) < 1e-16 * max(abs(tot), 1e-300) and n > 10:
                    break
                n += 1
            return tot

        if r > t:
            return sum_plus(-1.0) + sum_plus(+1.0)

        val_plus = sum_plus(-1.0)
        a = r / t
        ys = y_saddle(a, lam)
        if ys > 3.0 * Omega:
            y0 = 3.0 * Omega
        else:
            k_near = round(ys / (2.0 * Omega))
            y0 = (2.0 * k_near + 1.0) * Omega if (k_near >= 1 and abs(ys - 2.0 * k_near * Omega) < 0.25 * Omega) else max(ys, min(1.0 / t, 0.5 * Omega))
        n_crossed = int(math.floor(y0 / (2.0 * Omega)))

        val_poles = 0.0
        for n in range(1, n_crossed + 1):
            wn = 2.0 * n * Omega
            kn = math.sqrt(wn * (wn + 4.0 * lam))
            pref = -(T / (4.0 * math.pi * r)) * (kn * kn)
            if kind == "F":
                pref *= (-1.0) ** n
            val_poles += pref * math.exp(wn * t - r * kn)

        s0 = max(0.5 * y0, 0.5 * lam, 0.5 * Omega)
        c_slope = 0.5
        decay_rate_s = max((1.0 - a) * c_slope * t, 1e-6)
        S_max = max(45.0 / decay_rate_s, 10.0 * s0, 20.0 * lam)
        scale = min(S_max / 10.0, max(1.0 / math.sqrt(max(t * lam, 1.0)), 0.1 * s0), 0.5 * y0)
        u_max = math.asinh(S_max / scale)
        u = np.linspace(-u_max, u_max, n_quad)
        du = u[1] - u[0]
        s = scale * np.sinh(u)
        ds_du = scale * np.cosh(u)
        r_s = np.sqrt(s * s + s0 * s0)
        om = s + 1.0j * (y0 - c_slope * (r_s - s0))
        dom_du = (1.0 - 1.0j * c_slope * (s / r_s)) * ds_du
        qv = q_branch(om, lam)
        phase = -1.0j * om * t + 1.0j * qv * r
        z_th = 0.5 * beta * om
        re_pos = np.real(z_th) >= 0
        if kind == "C":
            ez = np.where(re_pos, np.exp(-2.0 * np.where(re_pos, z_th, 0.0)),
                          np.exp(2.0 * np.where(re_pos, 0.0, z_th)))
            therm = np.where(re_pos, (1.0 + ez) / (1.0 - ez), -(1.0 + ez) / (1.0 - ez))
        else:
            zp = np.where(re_pos, z_th, -z_th)
            ez1 = np.exp(-zp)
            therm = np.where(re_pos, 2.0 * ez1 / (1.0 - ez1 * ez1), -2.0 * ez1 / (1.0 - ez1 * ez1))
        max_re = np.max(np.real(phase))
        # Factor: (1/(2i)) * (1/(4 pi r)) = -i / (8 pi r)
        integrand = (-1.0j / (8.0 * math.pi * r)) * (1.0 / (2.0 * math.pi)) * therm * (qv * qv) * np.exp(phase - max_re) * dom_du
        val_arch = math.exp(max_re) * np.real(np.sum(integrand) * du)
        return val_plus + val_poles + val_arch

    # Test d=3 across all 4 regimes: a = 0.20 (< a_c = 0.417), a = 0.48 (a_c < a < a_M), a = 0.80 (> a_M = 0.553), a = 1.15 (> 1)
    w1 = 2.0 * Omega
    k1_sq = w1 * (w1 + 4.0 * lam)
    ac3 = a_crit_sign(lam / Omega)
    aM3 = a_crit_matsubara(lam / Omega)
    for a in [0.20, 0.48, 0.80, 1.15]:
        g_th = gamma_ret(a, lam) if a < aM3 else gamma_matsubara(a, lam, Omega)
        if a < aM3:
            t1 = max(80.0, (220.0 if a > ac3 else 80.0) / g_th)
            t2 = max(120.0, (300.0 if a > ac3 else 120.0) / g_th)
        else:
            t1 = max(45.0, 40.0 / g_th)
            t2 = max(65.0, 60.0 / g_th)
        c1 = eval_C3_arch(a * t1, t1, kind="C", n_quad=1800)
        c2 = eval_C3_arch(a * t2, t2, kind="C", n_quad=1800)
        f2 = eval_C3_arch(a * t2, t2, kind="F", n_quad=1800)
        if a < aM3:
            # Prefactor t^{-3/2} in d = 3 saddle regime!
            g_num = -math.log(abs(c2 / c1) * (t2 / t1) ** 1.5) / (t2 - t1)
            xfc_th = 1.0 / math.cos(0.5 * math.pi * y_saddle(a, lam) / Omega)
            print(f"     d=3, a={a:.2f} (saddle): G_C={g_num:.5f} vs G_ret={g_th:.5f}, X_FC={f2/c2:+.4f} vs {xfc_th:+.4f}")
            assert abs(g_num - g_th) < 2e-3
            tol_xfc = 0.08 if a > ac3 else 0.02
            assert abs(f2 / c2 - xfc_th) / abs(xfc_th) < tol_xfc
        else:
            # Prefactor 1/r = 1/(a t) in d = 3 Matsubara regime!
            c2_asym = -(T / (4.0 * math.pi * a * t2)) * k1_sq * math.exp(-g_th * t2)
            g_num = -math.log(abs(c2 / c1) * (t2 / t1)) / (t2 - t1)
            print(f"     d=3, a={a:.2f} (Matsubara): G_C={g_num:.5f} vs G_M={g_th:.5f}, C/C_asym={c2/c2_asym:.6f}, X_FC={f2/c2:+.6f}")
            assert abs(g_num - g_th) < 5e-4
            assert abs(c2 / c2_asym - 1.0) < 2e-3
            assert abs(f2 / c2 + 1.0) < 2e-3


if __name__ == "__main__":
    run_module_1()
    run_module_2()
    run_module_3()
    run_module_4()
    run_module_5()
    run_module_6()
    run_module_7()
    print("\n" + "=" * 78)
    print("ALL 7 INDEPENDENT VERIFICATION MODULES PASSED WITH ZERO ERRORS!")
    print("=" * 78)
