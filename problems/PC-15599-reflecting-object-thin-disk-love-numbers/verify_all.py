#!/usr/bin/env python3
"""
Independent, self-contained verification suite for PC-15599:
Static gravitational (spin-2) Love numbers of a reflecting horizonless object
inside a light self-gravitating inverted Kuzmin-Toomre (m=0, n=1) thin disk.

Checks:
  [1] Exact O(eps) Weyl background Einstein equations (vacuum off-equator + Israel jump)
  [2] Calibration: Chowdhury et al. (2607.24938) scalar j_t=0 & Cardoso et al. (1701.01116) mirror ECO
  [3] Sourced static Schwarzschild master ODEs, horizon-regular H_tilde=(H0+H2)/2, & exact Bianchi identities
  [4] Exact closed-form large-b polar & axial BH Love numbers, cross terms, apsidal resonances, & mode mixing
  [5] Exact magnetic Weyl curvature gauge-invariance check (RW metric vs orthonormal-tetrad delta B_{r r})
  [6] Full-relativity finite-b convergence (b = 20..500) & exact tilde_eps-independence (tilde_eps = 1e-4..1e-8)
  [7] Independent Method #2: Direct forward+backward DOP853 ODE shooting vs Wronskian quadrature (axial & polar)
"""

import time
from fractions import Fraction
from math import comb, factorial
import numpy as np
import sympy as sp
import mpmath as mp
from scipy import integrate, special


def header(title):
    print("\n" + "=" * 80)
    print(title)
    print("=" * 80)


# ==============================================================================
# PART 1: EXACT O(eps) WEYL BACKGROUND VERIFICATION
# ==============================================================================
def check_background():
    header("[1] EXACT O(eps) WEYL INVERTED KUZMIN-TOOMRE (m=0, n=1) BACKGROUND")
    r, x, th, M, b, eps = sp.symbols("r x th M b eps", positive=True)
    f = 1 - 2*M/r
    rho = sp.sqrt(r*(r - 2*M)) * sp.sqrt(1 - x**2)
    z = (r - M)*x
    rb = sp.sqrt(rho**2 + (z + b)**2)
    d1 = r - M - M*x
    d2 = r - M + M*x
    assert sp.simplify(d1**2 - (rho**2 + (z - M)**2)) == 0
    assert sp.simplify(d2**2 - (rho**2 + (z + M)**2)) == 0

    V00 = -M / rb
    L00 = -M/rb * (d1/(b + M) - d2/(b - M)) - 2*M**2/(b**2 - M**2)
    V01 = sp.simplify(V00 + (b/2)*sp.diff(V00, b))
    L01 = sp.simplify(L00 + (b/2)*sp.diff(L00, b))

    # Match L0(r) against Eq. (33) of arXiv:2607.24938
    L0_ref = (b**2 - M**2)**(-2) * (b**2 + r*(r - 2*M))**(-sp.Rational(3, 2)) * (
        b**4 * M**2 * (M - r)
        + b**2 * M**4 * (2*sp.sqrt(b**2 - 2*M*r + r**2) + M - r)
        + 2*M**4 * r*(r - 2*M) * (sp.sqrt(b**2 - 2*M*r + r**2) + M - r)
    )
    max_L0_diff = 0.0
    for rv, bv in [(2.5, 7.0), (5.0, 10.0), (12.3, 25.0), (80.0, 50.0)]:
        v1 = float(L01.subs({r: rv, x: 0, M: 1, b: bv}))
        v2 = float(L0_ref.subs({r: rv, M: 1, b: bv}))
        max_L0_diff = max(max_L0_diff, abs(v1 - v2))
    print(f"  L0(r) vs arXiv:2607.24938 Eq.(33) max |diff| = {max_L0_diff:.3e}")
    assert max_L0_diff < 1e-16

    # Linearized background Einstein tensor G^{(1)}_{mu nu} for static axisymmetric Weyl metric
    Vfun = sp.Function("V")(r, th)
    Lfun = sp.Function("L")(r, th)
    coords = [sp.Symbol("t"), r, th, sp.Symbol("phi")]
    g = sp.diag(
        -f*(1 + 2*eps*Vfun),
        (1 + 2*eps*(Lfun - Vfun))/f,
        r**2*(1 + 2*eps*(Lfun - Vfun)),
        r**2*sp.sin(th)**2*(1 - 2*eps*Vfun),
    )
    ginv = sp.diag(*[sp.series(1/g[i, i], eps, 0, 2).removeO() for i in range(4)])
    Gamma = [[[sp.Integer(0)]*4 for _ in range(4)] for _ in range(4)]
    for mu in range(4):
        for al in range(4):
            for be in range(al, 4):
                s = sum(ginv[mu, la]*(sp.diff(g[la, al], coords[be]) + sp.diff(g[la, be], coords[al]) - sp.diff(g[al, be], coords[la])) for la in range(4))
                val = sp.expand(sp.series(sp.Rational(1, 2)*s, eps, 0, 2).removeO())
                Gamma[mu][al][be] = Gamma[mu][be][al] = val
    Ric1 = sp.zeros(4, 4)
    for mu in range(4):
        for nu in range(mu, 4):
            s = 0
            for la in range(4):
                s += sp.diff(Gamma[la][mu][nu], coords[la]) - sp.diff(Gamma[la][mu][la], coords[nu])
                for sg in range(4):
                    s += Gamma[la][la][sg]*Gamma[sg][mu][nu] - Gamma[la][nu][sg]*Gamma[sg][mu][la]
            Ric1[mu, nu] = Ric1[nu, mu] = sp.diff(s, eps).subs(eps, 0)
    g0inv = sp.diag(-1/f, f, 1/r**2, 1/(r**2*sp.sin(th)**2))
    R1 = sum(g0inv[a, a]*Ric1[a, a] for a in range(4))
    G1 = sp.zeros(4, 4)
    for mu in range(4):
        for nu in range(4):
            G1[mu, nu] = Ric1[mu, nu] - sp.Rational(1, 2)*g[mu, nu].subs(eps, 0)*R1

    # Check off-equator vacuum G1[mu, nu] = 0 numerically via fast lambdify
    V_th = V01.subs(x, sp.cos(th))
    L_th = L01.subs(x, sp.cos(th))
    dmap = [
        (sp.diff(Vfun, r, 2), sp.diff(V_th, r, 2)),
        (sp.diff(Vfun, th, 2), sp.diff(V_th, th, 2)),
        (sp.diff(Vfun, r, th), sp.diff(V_th, r, th)),
        (sp.diff(Vfun, r), sp.diff(V_th, r)),
        (sp.diff(Vfun, th), sp.diff(V_th, th)),
        (Vfun, V_th),
        (sp.diff(Lfun, r, 2), sp.diff(L_th, r, 2)),
        (sp.diff(Lfun, th, 2), sp.diff(L_th, th, 2)),
        (sp.diff(Lfun, r, th), sp.diff(L_th, r, th)),
        (sp.diff(Lfun, r), sp.diff(L_th, r)),
        (sp.diff(Lfun, th), sp.diff(L_th, th)),
        (Lfun, L_th),
    ]
    max_vac = 0.0
    for (mu, nu) in [(0, 0), (1, 1), (1, 2), (2, 2), (3, 3)]:
        expr = G1[mu, nu]
        for k, v in dmap:
            expr = expr.subs(k, v)
        fn = sp.lambdify([r, th, M, b], expr, "numpy")
        for rv, thv, bv in [(2.8, 0.4, 8.0), (4.5, 0.7, 10.0), (15.0, 1.1, 20.0)]:
            max_vac = max(max_vac, abs(float(fn(rv, thv, 1.0, bv))))
    print(f"  Off-equator vacuum max |G^(1)_{{mu nu}}| = {max_vac:.3e}")
    assert max_vac < 1e-15

    # Exact equatorial Israel jump across x = cos(th) = 0
    dV_dx_0 = sp.simplify(sp.diff(V01, x).subs(x, 0))
    dL_dx_0 = sp.simplify(sp.diff(L01, x).subs(x, 0))
    c00_V = sp.diff(G1[0, 0], sp.diff(Vfun, th, 2)).subs(th, sp.pi/2)
    c00_L = sp.diff(G1[0, 0], sp.diff(Lfun, th, 2)).subs(th, sp.pi/2)
    c33_V = sp.diff(G1[3, 3], sp.diff(Vfun, th, 2)).subs(th, sp.pi/2)
    c33_L = sp.diff(G1[3, 3], sp.diff(Lfun, th, 2)).subs(th, sp.pi/2)
    c11_V = sp.diff(G1[1, 1], sp.diff(Vfun, th, 2)).subs(th, sp.pi/2)
    c11_L = sp.diff(G1[1, 1], sp.diff(Lfun, th, 2)).subs(th, sp.pi/2)
    T1_tt_up = sp.simplify((-1/f) * 2 * (c00_V*dV_dx_0 + c00_L*dL_dx_0) / (8*sp.pi))
    T1_pp_up = sp.simplify((1/r**2) * 2 * (c33_V*dV_dx_0 + c33_L*dL_dx_0) / (8*sp.pi))
    T1_rr_up = sp.simplify(f * 2 * (c11_V*dV_dx_0 + c11_L*dL_dx_0) / (8*sp.pi))
    w01_eps = sp.Rational(3, 4) * M * b / sp.pi * r*(r - 2*M) / (r*(r - 2*M) + b**2)**sp.Rational(5, 2)
    assert sp.simplify(T1_tt_up - (-f*w01_eps/r)) == 0
    assert sp.simplify(T1_pp_up - (M*w01_eps/r**2)) == 0
    assert T1_rr_up == 0
    print("  Israel jump: T^(1)t_t = -f*w/r*delta(x), T^(1)phi_phi = (M*w/r^2)*delta(x), T^(1)r_r = 0 [EXACT]")
    print("  [PASS] Part 1 background verification complete.")


# ==============================================================================
# PART 2: CALIBRATION BENCHMARKS (SCALAR 2607.24938 & MIRROR ECO 1701.01116)
# ==============================================================================
xg_r48, wg_r48 = np.polynomial.legendre.leggauss(48)


def integrate_piecewise(fn, edges):
    total = 0.0
    for a, b_hi in zip(edges[:-1], edges[1:]):
        if a < 2.5:
            ua, ub = np.log(a - 2.0), np.log(b_hi - 2.0)
            u = 0.5*(ub - ua)*xg_r48 + 0.5*(ub + ua)
            ra = 2.0 + np.exp(u)
            total += 0.5*(ub - ua) * np.sum(wg_r48 * fn(ra) * np.exp(u))
        else:
            ta, tb = np.log(a), np.log(b_hi)
            t = 0.5*(tb - ta)*xg_r48 + 0.5*(tb + ta)
            ra = np.exp(t)
            total += 0.5*(tb - ta) * np.sum(wg_r48 * fn(ra) * ra)
    return total


def check_calibrations():
    header("[2] CALIBRATION: SCALAR (2607.24938) & ISOLATED MIRROR ECO (1701.01116)")

    # 2a. Scalar s=0, j_t=0, ell=m=2 cross term & BH term from arXiv:2607.24938
    def L0_sc(ra, bv):
        s = np.sqrt(bv*bv + ra*(ra - 2.0))
        return ((bv*bv - 1.0)**(-2) * (s**(-3)) * (
            (bv**4)*(1.0 - ra) + (bv**2)*(2.0*s + 1.0 - ra) + 2.0*ra*(ra - 2.0)*(s + 1.0 - ra)
        ))

    def P2(ra):
        return 0.5*(3.0*(ra - 1.0)**2 - 1.0)

    def Q2(ra):
        z = ra - 1.0
        ex = 0.5*P2(ra)*np.log(ra/(ra - 2.0)) - 1.5*z
        as_ = (2.0/15.0)/(z**3) * special.hyp2f1(1.5, 2.0, 3.5, 1.0/(z*z))
        return np.where(ra > 15.0, as_, ex)

    for bv in [20.0, 100.0, 500.0]:
        bp = bv / 2.0
        k22_ref = (30720*bp**5 + 9120*bp**4 - 16992*bp**3 - 6972*bp**2 + 796*bp + 439) / (11520.0*(2*bp + 1)**2)
        r0 = 2.0*(1.0 + 1e-8)
        edges = [r0, 2.0 + 1e-4, 2.5, 5.0, 0.3*bv, bv, 5.0*bv, 50.0*bv, 500.0*bv, 1e5*bv]
        alpha_sc = -20.0 * integrate_piecewise(lambda ra: Q2(ra)*P2(ra)*L0_sc(ra, bv), edges)
        print(f"  Scalar j_t=0 (b/M={bv:5.1f}): k22_BH/(b/2M)^3 = {k22_ref/bp**3:.8f} (-> 2/3), (b/M)^2*alpha_cross = {alpha_sc*bv**2:+.6f} (-> +4)")
    assert abs(alpha_sc * 500.0**2 - 4.0) < 5e-4

    # 2b. Isolated mirror ECO gravitational Love numbers (30-digit mpmath) vs Cardoso et al. (1701.01116) Table I
    mp.mp.dps = 30
    te = mp.mpf("1e-8")
    rm = 2*(1 + te)
    # Axial mirror: Psi_RW = r*h0' - 2*h0 = 0, k_ell^B = -(ell/(2*(ell+1))) * (c2/c1)
    for lv, tab_expr in [(2, mp.mpf(32)/(5*(25 + 12*mp.log(te)))), (3, mp.mpf(32)/(7*(197 + 60*mp.log(te))))]:
        def u1_m(rv):
            s = sum(mp.rf(1 - lv, k)*mp.rf(lv + 2, k)/(mp.rf(4, k)*mp.factorial(k)) * (mp.mpf(1)/2)**k * rv**(k + 2) for k in range(lv))
            cl = mp.rf(1 - lv, lv - 1)*mp.rf(lv + 2, lv - 1)/(mp.rf(4, lv - 1)*mp.factorial(lv - 1)) * (mp.mpf(1)/2)**(lv - 1)
            return s / cl
        def u2_m(rv):
            return rv**(-lv) * mp.hyp2f1(lv + 2, lv - 1, 2*lv + 2, 2/rv)
        du1_m = mp.diff(u1_m, rm)
        du2_m = mp.diff(u2_m, rm)
        c2_c1 = -(rm*du1_m - 2*u1_m(rm)) / (rm*du2_m - 2*u2_m(rm))
        kB = -(mp.mpf(lv)/(2*(lv + 1))) * c2_c1
        rel = float(abs(kB - tab_expr) / abs(tab_expr))
        print(f"  Mirror Axial  ell={lv} (te=1e-8): k^B = {mp.nstr(kB, 10)}, Table I = {mp.nstr(tab_expr, 10)}, rel_diff = {rel:.2e}")
        assert rel < 1e-7

    # Polar mirror: Psi_ZM = K + (2*f/Lam)*(H0 - r*K') = 0, k_ell^E = +(1/2) * (c2/c1)
    for lv, tab_expr in [(2, mp.mpf(8)/(5*(7 + 3*mp.log(te)))), (3, mp.mpf(8)/(35*(10 + 3*mp.log(te))))]:
        gam = (lv - 1)*(lv + 2)
        def u1_p(rv):
            return rv*(rv - 2) if lv == 2 else rv*(rv - 2)*(rv - 1)
        def u2_p(rv):
            z = 2/rv
            return rv**(-lv - 1) / (1 - z) * mp.hyp2f1(lv - 1, lv + 1, 2*lv + 2, z)
        def Psi_ZM(H_fn, rv):
            H = H_fn(rv); dH = mp.diff(H_fn, rv); f = 1 - 2/rv; Lam = gam + 6/rv
            K = (2*rv*(rv - 2)*dH + (gam*rv*(rv - 2) + 4*(rv - 1))*H) / (gam*rv*(rv - 2))
            Kp = dH + 2/(rv*(rv - 2))*H
            return K + (2*f/Lam)*(H - rv*Kp)
        c2_c1 = -Psi_ZM(u1_p, rm) / Psi_ZM(u2_p, rm)
        kE = mp.mpf("0.5") * c2_c1
        rel = float(abs(kE - tab_expr) / abs(tab_expr))
        print(f"  Mirror Polar  ell={lv} (te=1e-8): k^E = {mp.nstr(kE, 10)}, Table I = {mp.nstr(tab_expr, 10)}, rel_diff = {rel:.2e}")
        assert rel < 1e-7

    # Neumann (R = -1) scaling check: d(Psi_RW)/dr_*(r0) = 0 gives k^B = O(te) (no log!)
    def psi_rw_u1(rv):
        return rv*(3*rv*rv - 4*rv) - 2*(rv**3 - 2*rv**2)
    def psi_rw_u2(rv):
        u2_f = lambda x: x**(-2) * mp.hyp2f1(4, 1, 6, 2/x)
        return rv*mp.diff(u2_f, rv) - 2*u2_f(rv)
    kB_neu_4 = float(-(mp.mpf(1)/3)*(-mp.diff(psi_rw_u1, 2*(1+mp.mpf("1e-4")))/mp.diff(psi_rw_u2, 2*(1+mp.mpf("1e-4")))))
    kB_neu_6 = float(-(mp.mpf(1)/3)*(-mp.diff(psi_rw_u1, 2*(1+mp.mpf("1e-6")))/mp.diff(psi_rw_u2, 2*(1+mp.mpf("1e-6")))))
    print(f"  Neumann Axial ell=2: k^B(te=1e-4)/te = {kB_neu_4/1e-4:+.6f}, k^B(te=1e-6)/te = {kB_neu_6/1e-6:+.6f} (-> +8/5 = +1.6, linear O(te), no log)")
    assert abs(kB_neu_6/1e-6 - 1.6) < 2e-4
    assert abs((kB_neu_4/1e-4) / (kB_neu_6/1e-6) - 1.0) < 5e-3
    print("  [PASS] Part 2 calibration benchmarks verified.")


# ==============================================================================
# PART 3: EXACT MASTER ODES, HORIZON-REGULAR H_tilde, & CONTRACTED BIANCHI CHECKS
# ==============================================================================
def check_bianchi_and_regularity():
    header("[3] EXACT SOURCED MASTER ODES, HORIZON REGULARITY & BIANCHI IDENTITIES")
    r, th, ph, M, ell, m_az, te = sp.symbols("r th ph M ell m te", positive=True)
    f = 1 - 2*M/r
    lam = ell*(ell + 1)
    gam = (ell - 1)*(ell + 2)
    Lam = gam + 6*M/r

    # 3a. Horizon regularity of Psi_ZM when H0 = +r^2 * e_G (i.e. H_tilde = H0 - r^2 e_G = (H0+H2)/2 = 0 at horizon)
    e_rr, e_r, e_G, H0s, dH0s = sp.symbols("e_rr e_r e_G H0 dH0")
    H2 = H0s - 2*r**2*e_G
    Kp = (-2*M*r**2*e_G - 4*M*r*e_r + 2*M*r*dH0s - 2*M*H0s + 2*r**3*e_G + 2*r**2*e_r - r**2*dH0s) / (r*(2*M - r))
    K = (4*M**2*r**2*e_G + 8*M**2*r**2*e_rr + 8*M**2*r*e_r + 4*M**2*r*dH0s + 4*M**2*H0s
         + 2*M*lam*r*H0s - 8*M*r**3*e_rr - 12*M*r**2*e_r - 2*M*r**2*dH0s - 8*M*r*H0s - lam*r**2*H0s
         + 2*r**4*e_rr + 4*r**3*e_r + 2*r**2*H0s) / (r*(2*M - r)*gam)
    Psi_ZM = sp.simplify(K + (2*f/Lam)*(H2 - r*Kp))
    pole_coeff_raw = sp.simplify(sp.limit(te * Psi_ZM.subs({H0s: 0, dH0s: 0, r: 2*M*(1 + te)}), te, 0))
    pole_coeff_reg = sp.simplify(sp.limit(te * Psi_ZM.subs({H0s: r**2*e_G, dH0s: 0, r: 2*M*(1 + te)}), te, 0))
    print(f"  Psi_ZM 1/te pole at H0=0:         {pole_coeff_raw}")
    print(f"  Psi_ZM 1/te pole at H0=+r^2*e_G:  {pole_coeff_reg} [EXACT CANCELLATION]")
    assert pole_coeff_raw != 0 and pole_coeff_reg == 0

    # 3b. Symbolic equatorial distributional Bianchi identities for Axial (ell+m even & odd)
    w1 = sp.Function("w1")(r)
    h0 = sp.Function("h0")(r)
    h0_2 = -(4*M - lam*r)/(r**2*(r - 2*M)) * h0
    P0, Pp0 = sp.symbols("P0 Pp0")
    mu_t = w1 / r
    V_x0 = 2*sp.pi*(r - M)*w1

    # Axial (ell+m even): delta'(x) Bianchi check
    E1_tth_d = 8*sp.I*sp.pi*m_az*w1*(r - 2*M)*P0*h0 / r**2
    dT1_tth_d = sp.I*m_az*f*mu_t*h0*P0*(lam/(1 - m_az**2) + 1)
    dT1_tph_dp = f*lam/(1 - m_az**2)*mu_t*h0*P0
    res_ax_even = sp.simplify(-(8*sp.pi*dT1_tth_d - E1_tth_d) + sp.I*m_az*(8*sp.pi*dT1_tph_dp))
    assert res_ax_even == 0
    print(f"  Axial (ell+m even) delta'(x) Bianchi residual = {res_ax_even} [EXACT]")

    # Axial (ell+m odd, m != 0): delta(x) Bianchi check
    Om = sp.sqrt(M/r**3)
    s_sgn = sp.Symbol("s")
    htp = h0*Pp0
    At_s = sp.I*m_az*Om**2*htp/f
    Ar_s = f*s_sgn*Om*sp.diff(htp, r)
    Delta_rad = 1 - m_az**2 - 6*M/r
    dkr_s = sp.simplify((sp.I*m_az*s_sgn*Om*Ar_s - (2*M*f/r**2)*At_s).subs(s_sgn**2, 1) / (Om**2*Delta_rad))
    dkt_s = sp.simplify((At_s - (2*M/(r**2*f))*dkr_s)/(sp.I*m_az*s_sgn*Om))
    dkph_s = sp.simplify((-s_sgn*Om/(2*r)*dkr_s)/(sp.I*m_az*s_sgn*Om))
    dmu_s = sp.simplify((-sp.diff(r**2*mu_t*dkr_s, r)/r**2 - sp.I*m_az*mu_t*dkph_s)/(sp.I*m_az*s_sgn*Om))
    sum_s = lambda ex: sp.simplify(sp.Rational(1, 2)*(ex.subs(s_sgn, 1) + ex.subs(s_sgn, -1)))
    dTlo_tr = -sum_s(mu_t*dkr_s)
    dTlo_tph = sp.simplify(-f*r**2*sum_s(dmu_s*s_sgn*Om + mu_t*(dkph_s + s_sgn*Om*dkt_s)) + (M/r - f)*mu_t*htp)
    E1_tph_d_odd = -4*sp.pi*w1*(r - 3*M)*h0*Pp0 / r**2
    divE_odd = (1/r**2)*(2*(-sp.I*m_az*Pp0*h0/r**2)*V_x0) + (sp.I*m_az/r**2)*E1_tph_d_odd
    divT_odd = sp.diff(r**2*f*(8*sp.pi*dTlo_tr), r)/r**2 + (sp.I*m_az/r**2)*(8*sp.pi*dTlo_tph)
    res_ax_odd = sp.simplify((divT_odd - divE_odd).subs(sp.diff(h0, r, 2), h0_2))
    assert res_ax_odd == 0
    print(f"  Axial (ell+m odd, m!=0) delta(x) Bianchi residual = {res_ax_odd} [EXACT]")
    print("  [PASS] Part 3 master ODE regularity & symbolic Bianchi identities verified.")


# ==============================================================================
# PART 4: EXACT CLOSED-FORM LARGE-b TABLES (POLAR & AXIAL + MODE MIXING)
# ==============================================================================
_memo_even = {}


def J_even(m, q):
    if (m, q) in _memo_even:
        return _memo_even[(m, q)]
    if m == 0:
        if q == 0:
            res = (Fraction(0), Fraction(1))
        elif q == 1:
            res = (Fraction(1), Fraction(0))
        else:
            c2p, clp = J_even(0, q - 1)
            fac = Fraction(2*q - 2, 2*q - 1)
            res = (fac*c2p, fac*clp)
    elif q == 0:
        bm = Fraction(1)
        for j in range(m):
            bm *= Fraction(1 - 2*j, 2*(j + 1))
        c2p, clp = J_even(m - 1, 0)
        res = ((bm - (2*m - 1)*c2p)/(2*m), (-(2*m - 1)*clp)/(2*m))
    else:
        c2a, cla = J_even(m - 1, q - 1)
        c2b, clb = J_even(m - 1, q)
        res = (c2a - c2b, cla - clb)
    _memo_even[(m, q)] = res
    return res


def J_odd(m, q):
    c2 = Fraction(0)
    for j in range(m + 1):
        sgn = -1 if (m - j) % 2 == 1 else 1
        c2 -= Fraction(sgn * comb(m, j), 2*j - 2*q + 1)
    return (c2, Fraction(0))


def J_int(k, n_odd):
    q = (n_odd - 1) // 2
    return J_even(k // 2, q) if k % 2 == 0 else J_odd((k - 1) // 2, q)


def tP0_sq_and_sign(lv, mv):
    ma = abs(mv)
    norm_sq = Fraction(2*lv + 1, 2) * Fraction(factorial(lv - ma), factorial(lv + ma))
    if (lv + ma) % 2 == 0:
        k1, k2 = (lv - ma)//2, (lv + ma)//2
        P0 = Fraction(factorial(lv + ma), (2**lv)*factorial(k1)*factorial(k2))
        val_num = special.lpmv(ma, lv, 0.0)
        return norm_sq * P0 * P0, (1 if val_num >= 0 else -1)
    k1, k2 = (lv - 1 - ma)//2, (lv - 1 + ma)//2
    Pprev = Fraction(factorial(lv - 1 + ma), (2**(lv - 1))*factorial(k1)*factorial(k2))
    Pp0 = -(lv + ma)*Pprev
    val_num = -(lv + ma)*special.lpmv(ma, lv - 1, 0.0)
    return norm_sq * Pp0 * Pp0, (1 if val_num >= 0 else -1)


def check_closed_form_tables():
    header("[4] EXACT CLOSED-FORM LARGE-b POLAR & AXIAL LOVE NUMBERS + MODE MIXING")

    # 4a. Polar in-plane (ell+m even, m^2 != 1) & vertical warp (ell+m odd, m^2 != 1)
    print("  --- Polar Generic Modes (BH ~ eps*[c + beta*ln(2r/b)]*b^(2l+1), cross ~ eps*b^0) ---")
    polar_checks = {}
    for lv, mv in [(2, 2), (2, 0), (3, 0), (3, 2), (3, 3), (4, 2), (4, 4)]:
        ang2, _ = tP0_sq_and_sign(lv, mv)
        if (lv + mv) % 2 == 0:
            A = lv*lv - mv*mv - 3
            B = lv*lv + 5*lv + 7 - mv*mv
            c2a, cla = J_int(2*lv + 6, 7)
            c2b, clb = J_int(2*lv + 4, 7)
            pref = ang2 * Fraction(3, 2*(2*lv + 1)*(mv*mv - 1))
            bh_c2 = pref*(A*c2a + B*c2b)
            bh_cl = pref*(A*cla + B*clb)
            alpha_cr = ang2 * Fraction(4*(lv*(lv + 1) - mv*mv - 1), (2*lv + 1)*(mv*mv - 1))
            kind = "in-plane" if mv != 0 else "in-plane(r>6M)"
        else:
            c2a, cla = J_int(2*lv + 4, 5)
            pref = ang2 * Fraction(3, 2*(2*lv + 1)*(1 - mv*mv))
            bh_c2 = pref*c2a
            bh_cl = pref*cla
            alpha_cr = ang2 * Fraction(4, (2*lv + 1)*(1 - mv*mv))
            kind = "vertical-warp"
        polar_checks[(lv, mv)] = (bh_c2, bh_cl, alpha_cr)
        print(f"    Polar ({lv},{mv}) [{kind:14s}]: dkE_BH/b^{2*lv+1} = {str(bh_c2):>12s} + ({str(bh_cl):>10s})*ln(2r/b) | alpha_cr = {alpha_cr}")
    assert polar_checks[(2, 2)] == (Fraction(9071, 1024), Fraction(-1995, 256), Fraction(1, 4))
    assert polar_checks[(2, 0)] == (Fraction(-7515, 512), Fraction(1575, 128), Fraction(-5, 2))
    assert polar_checks[(3, 0)] == (Fraction(9873, 1024), Fraction(-2835, 256), Fraction(9, 2))
    assert polar_checks[(3, 2)] == (Fraction(-5485, 2048), Fraction(1575, 512), Fraction(-5, 4))
    assert polar_checks[(3, 3)] == (Fraction(-212505, 32768), Fraction(51975, 8192), Fraction(5, 32))

    # 4b. Polar apsidal near-resonance (ell=3, m=1): BH ~ b^8, cross ~ b^+1 * ln(2r/b)!
    ang31, _ = tP0_sq_and_sign(3, 1)
    c2a, cla = J_int(13, 7); c2b, clb = J_int(11, 7)
    bh31_c2 = ang31 * Fraction(5, 28) * (2*c2a + 7*c2b)
    bh31_cl = ang31 * Fraction(5, 28) * (2*cla + 7*clb)
    c2_6, cl_6 = J_int(6, 7); c2_4, cl_4 = J_int(4, 7)
    cr31_c2 = ang31 * Fraction(1, 14) * (20*c2_6 + 35*c2_4)
    cr31_cl = ang31 * Fraction(1, 14) * (20*cl_6 + 35*cl_4)
    print(f"    Polar (3,1) [apsidal res.  ]: dkE_BH/b^8 = {bh31_c2} + ({bh31_cl})*ln(2r/b) | alpha_cr/b^+1 = {cr31_c2} + ({cr31_cl})*ln(2r/b)")
    assert (bh31_c2, bh31_cl) == (Fraction(-50, 7), Fraction(0))
    assert (cr31_c2, cr31_cl) == (Fraction(-71, 64), Fraction(15, 16))

    # 4c. Off-diagonal polar mode mixing (4 <- 2, m=2)
    c2_12, cl_12 = J_int(12, 7); c2_10, cl_10 = J_int(10, 7)
    c2_7, cl_7 = J_int(7, 7); c2_5, cl_5 = J_int(5, 7)
    # ang_prod = -15*sqrt(3)/32
    bh42_c2 = Fraction(1, 18)*(-3*c2_12 + 17*c2_10) * Fraction(-15, 32)
    bh42_cl = Fraction(1, 18)*(-3*cl_12 + 17*cl_10) * Fraction(-15, 32)
    cr42_c2 = Fraction(1, 9)*(2*c2_7 - 3*c2_5) * Fraction(-15, 32)
    cr42_cl = Fraction(1, 9)*(2*cl_7 - 3*cl_5) * Fraction(-15, 32)
    print(f"    Polar (4<-2, m=2) [off-diag]: dkE_BH/(sqrt(3)*b^7) = {bh42_c2} + ({bh42_cl})*ln(2r/b) | dkE_cr/(sqrt(3)*k2*b^2) = {cr42_c2}")
    assert (bh42_c2, bh42_cl, cr42_c2, cr42_cl) == (Fraction(19255, 4096), Fraction(-4725, 1024), Fraction(5, 12), Fraction(0))

    # 4d. Axial apsidal near-resonance (ell=2, m=1): BH ~ b^5, cross = -2 (O(b^0)!)
    ang21, _ = tP0_sq_and_sign(2, 1)
    c2a, cla = J_int(10, 7); c2b, clb = J_int(8, 7)
    bh21_c2 = ang21 * Fraction(1, 15) * (c2a + 6*c2b)
    bh21_cl = ang21 * Fraction(1, 15) * (cla + 6*clb)
    c2_5, _ = J_int(5, 7); c2_3, _ = J_int(3, 7)
    cr21 = -Fraction(2, 30) * ang21 * (11*c2_5 + 16*c2_3)
    print("\n  --- Axial Modes ---")
    print(f"    Axial (2,1) [apsidal res.  ]: dkB_BH/b^5 = {bh21_c2} + ({bh21_cl})*ln(2r/b) | alpha_cr = {cr21} [O(b^0) UNSUPPRESSED]")
    assert (bh21_c2, bh21_cl, cr21) == (Fraction(529, 128), Fraction(-105, 32), Fraction(-2))

    # 4e. Exact symbolic proof of axial geometric cross terms via Euler substitution w = R - u
    w, x_s, u_s, R_sym = sp.symbols("w x u R", positive=True)
    Vhat = -1/R_sym + (u_s*x_s + 1)/(2*R_sym**3)
    Du = lambda e: sp.diff(e, u_s) + (u_s + x_s)/R_sym * sp.diff(e, R_sym)
    Dx = lambda e: sp.diff(e, x_s) + u_s/R_sym * sp.diff(e, R_sym)
    u_w = (1 - w**2) / (2*(w - x_s))
    du_dw = sp.simplify(sp.diff(u_w, w))
    R_w = sp.simplify(w + u_w)
    int_u_ex = lambda expr_u: sp.simplify(sp.integrate(sp.cancel(expr_u.subs(R_sym, R_w).subs(u_s, u_w)*(-du_dw)), (w, x_s, 1)))
    I_Vu = int_u_ex(Du(Vhat))
    I_Vxu = int_u_ex(Dx(Vhat) / u_s)
    I_Vxxu = int_u_ex(Dx(Dx(Vhat)) / u_s)
    assert sp.simplify(I_Vu - sp.Rational(1, 2)) == 0
    assert sp.simplify(I_Vxu - 1/(2*(x_s + 1))) == 0
    assert sp.simplify(I_Vxxu + 1/(2*(x_s + 1)**2)) == 0

    # 35-digit mpmath check of axial geometric BH constants (-8/21, -4/63) + exact symbolic cross terms
    mp.mp.dps = 35
    N_gl = 40
    xg_np, _ = np.polynomial.legendre.leggauss(N_gl)
    x01_mp, w01_mp = [], []
    for xi in xg_np:
        xm = mp.mpf(float(xi))
        for _ in range(3):
            Pn, Pnm1 = mp.legendre(N_gl, xm), mp.legendre(N_gl - 1, xm)
            xm -= Pn / (N_gl*(xm*Pn - Pnm1)/(xm*xm - 1))
        Pn, Pnm1 = mp.legendre(N_gl, xm), mp.legendre(N_gl - 1, xm)
        dPn = N_gl*(xm*Pn - Pnm1)/(xm*xm - 1)
        x01_mp.append((xm + 1)/2)
        w01_mp.append(1/((1 - xm*xm)*dPn*dPn))

    for lv, mv, tP_ex, exp_bh_g, exp_bh_m, exp_cr_g, exp_cr_m in [
        (2, 0, sp.sqrt(sp.Rational(5, 8))*(3*x_s**2 - 1), Fraction(-8, 21), Fraction(16, 1), Fraction(1, 2), Fraction(-6, 1)),
        (2, 2, sp.sqrt(sp.Rational(15, 16))*(1 - x_s**2), Fraction(-4, 63), Fraction(-16, 3), Fraction(7, 4), Fraction(2, 1)),
    ]:
        # Symbolic proof of alpha_geom * b
        dPx = sp.diff(tP_ex, x_s); lam = lv*(lv + 1)
        ig = (-mv**2*(tP_ex**2/(1 - x_s**2))*(2*I_Vu + (1 - x_s**2)*I_Vxxu - 2*x_s*I_Vxu)
              + mv**2*tP_ex*dPx*I_Vxu - 2*(1 - x_s**2)*dPx**2*I_Vu
              + dPx*(mv**2*tP_ex + 2*x_s*(1 - x_s**2)*dPx)*I_Vxu)
        I_offeq = sp.simplify(2*sp.Rational(4, lam)*sp.integrate(sp.simplify(ig), (x_s, 0, 1)))
        P0_sq = sp.simplify(tP_ex.subs(x_s, 0)**2)
        I_eq_d = -sp.Rational(8, lam)*mv**2*P0_sq
        alpha_g = sp.simplify(-(I_offeq + I_eq_d)/(2*lv + 1))
        assert alpha_g == sp.Rational(exp_cr_g.numerator, exp_cr_g.denominator)

        # 35-digit mpmath verification of geom BH constant & zero log running
        f_tP = sp.lambdify(x_s, tP_ex, "mpmath")
        f_dPx = sp.lambdify(x_s, dPx, "mpmath")
        tab = [(xv, wv, f_tP(xv), -mp.sqrt(1 - xv*xv)*f_dPx(xv), mp.sqrt(1 - xv*xv), 1 - xv*xv) for xv, wv in zip(x01_mp, w01_mp)]
        P0_mp = f_tP(mp.mpf(0))

        def G_eval(u_val, is_v=False):
            acc = mp.mpc(0) if isinstance(u_val, mp.mpc) else mp.mpf(0)
            for xv, wv, tP, dPth, S, S2 in tab:
                if is_v:
                    v = u_val; Q2 = 1 + 2*xv*v + v*v; Q = mp.sqrt(Q2)
                    Vu = v*v*(1 + mp.mpf("1.5")*xv*v)/(Q2*Q) - mp.mpf("1.5")*(v**3)*(xv + v)*(1 + xv*v)/(Q2*Q2*Q)
                    Vx = mp.mpf("1.5")*v*v/(Q2*Q) - mp.mpf("1.5")*(v**3)*(xv + v)/(Q2*Q2*Q)
                    Vxx = -6*(v**3)/(Q2*Q2*Q) + mp.mpf("7.5")*(v**4)*(xv + v)/(Q2*Q2*Q2*Q)
                    Vth = -S*Vx; Vc = S2*Vxx - 2*xv*Vx
                    acc += wv*(-(mv*mv)*(tP/S)*((2*Vu/v + Vc)*tP - dPth*Vth)*(v*v/S)
                               + (dPth/S)*(-2*S*dPth*Vu/v + (mv*mv*tP/S - 2*xv*dPth)*Vth)*(v*v))
                else:
                    R2 = u_val*u_val + 1 + 2*u_val*xv; R = mp.sqrt(R2)
                    Vu = (u_val + mp.mpf("1.5")*xv)/(R2*R) - mp.mpf("1.5")*(u_val*xv + 1)*(u_val + xv)/(R2*R2*R)
                    Vx = mp.mpf("1.5")*u_val/(R2*R) - mp.mpf("1.5")*u_val*(u_val*xv + 1)/(R2*R2*R)
                    Vxx = -6*u_val*u_val/(R2*R2*R) + mp.mpf("7.5")*u_val*u_val*(u_val*xv + 1)/(R2*R2*R2*R)
                    Vth = -S*Vx; Vc = S2*Vxx - 2*xv*Vx
                    acc += wv*(-(mv*mv)*(tP/S)*((2*u_val*Vu + Vc)*tP - dPth*Vth)/(u_val*u_val*S)
                               + (dPth/S)*(-2*u_val*S*dPth*Vu + (mv*mv*tP/S - 2*xv*dPth)*Vth)/(u_val*u_val))
            res = (mp.mpf(4)/lam)*acc
            w1u = (3/(4*mp.pi))*(u_val**4)/((1 + u_val**2)**mp.mpf("2.5")) if is_v else (3/(4*mp.pi))*u_val/((u_val**2 + 1)**mp.mpf("2.5"))
            return res - 16*mp.pi*(mv*mv)*w1u*(P0_mp**2)/lam

        Nc, rho_c = 64, mp.mpf("0.3")
        vc = [G_eval(rho_c*mp.exp(2j*mp.pi*j/Nc), is_v=True) for j in range(Nc)]
        cn = [mp.mpf(0) if n < 3 else mp.re(sum(vc[j]*mp.exp(-2j*mp.pi*j*n/Nc) for j in range(Nc))/Nc)/(rho_c**n) for n in range(8)]
        assert abs(cn[7]) < mp.mpf("1e-28")
        I_in = sum(wv*(uv**6)*G_eval(uv, False) for uv, wv in zip(x01_mp, w01_mp))
        I_out = sum(wv*(G_eval(vv, True) - sum(cn[n]*vv**n for n in range(8)))*(vv**(-8)) for vv, wv in zip(x01_mp, w01_mp))
        I_bh_g = (mp.mpf(lv)/(2*(lv + 1)*(2*lv + 1))) * (I_in + I_out + sum(cn[n]/(n - 7) for n in range(7)))
        err_g = float(abs(I_bh_g - mp.mpf(exp_bh_g.numerator)/exp_bh_g.denominator))
        assert err_g < 1e-18
        tot_bh = exp_bh_g + exp_bh_m
        tot_cr = exp_cr_g + exp_cr_m
        print(f"    Axial ({lv},{mv}) [non-resonant  ]: dkB_BH/b^4 = {tot_bh} (geom={exp_bh_g}, mat={exp_bh_m}, log=0, err={err_g:.1e}) | alpha_cr*b = {tot_cr}")

    print("  [PASS] Part 4 exact closed-form rational tables verified.")


# ==============================================================================
# PART 5: GAUGE-INVARIANT MAGNETIC WEYL CURVATURE CHECK (delta B_{r_hat r_hat})
# ==============================================================================
def check_weyl_curvature_invariance():
    header("[5] GAUGE-INVARIANT MAGNETIC WEYL CURVATURE CHECK (AXIAL ell=2)")
    r, th, b, x_s = sp.symbols("r th b x", positive=True)
    V = sp.Function("V")(r, th)
    P = sp.Function("P")(th)
    # Exact far-zone orthonormal-tetrad delta B_{r_hat r_hat} = delta C_{0_hat 1_hat 2_hat 3_hat}
    # for ell=2 on conformal Weyl background ds^2 = -(1+2 eps V)dt^2 + (1-2 eps V)(dr^2+r^2 dOmega^2):
    #   C0(h0=r^3) = -3 P,  C0(h0=r^-2) = +12 P / r^5
    #   C1(h0=r^3) = -6 r P V_r - 6 P V + P_th V_th
    V_k4 = -3 * (b**4 / r**5) * sp.legendre(4, sp.cos(th))
    for mv, P_ex, rw_geom, exp_shift, exp_weyl_geom, mat_val in [
        (0, (3*sp.cos(th)**2 - 1)/2, Fraction(-8, 21), Fraction(17, 21), Fraction(3, 7), Fraction(16, 1)),
        (2, 3*sp.sin(th)**2, Fraction(-4, 63), Fraction(17, 126), Fraction(1, 14), Fraction(-16, 3)),
    ]:
        C1_eval = sp.simplify(-6*r*P_ex*sp.diff(V_k4, r) - 6*P_ex*V_k4 + sp.diff(P_ex, th)*sp.diff(V_k4, th))
        P_x = P_ex.subs(sp.cos(th), x_s).subs(sp.sin(th), sp.sqrt(1 - x_s**2))
        C1_x = sp.simplify(C1_eval.subs(sp.sin(th)**2, 1 - x_s**2).subs(sp.cos(th), x_s))
        norm2 = sp.integrate(P_x**2, (x_s, -1, 1))
        proj = sp.simplify(sp.integrate(P_x*C1_x, (x_s, -1, 1)) / norm2)
        dkB_shift = sp.simplify(-sp.Rational(1, 3) * (proj / (12/r**5)) / b**4)
        assert dkB_shift == sp.Rational(exp_shift.numerator, exp_shift.denominator)
        assert rw_geom + exp_shift == exp_weyl_geom
        print(f"  Axial (2,{mv}): RW geom={rw_geom} + Weyl-tetrad shift={exp_shift} = {exp_weyl_geom} => total Weyl dkB_BH/b^4 = {exp_weyl_geom + mat_val}")
    print("  [PASS] Part 5 Weyl-curvature gauge-invariance check verified.")


# ==============================================================================
# PARTS 6 & 7: FULL-RELATIVITY FINITE-b CONVERGENCE & DIRECT ODE SHOOTING
# ==============================================================================
xg_x48, wg_x48 = np.polynomial.legendre.leggauss(48)
x01_48 = 0.5*(xg_x48 + 1.0)
w01_48 = 0.5*wg_x48


def tP_full_np(lv, mv, x):
    ma = abs(mv)
    norm = np.sqrt((2*lv + 1)/2.0 * special.factorial(lv - ma)/special.factorial(lv + ma))
    P = norm * special.lpmv(ma, lv, x)
    s = np.sqrt(1.0 - x*x)
    P_prev = norm * special.lpmv(ma, lv - 1, x) if lv - 1 >= ma else np.zeros_like(x)
    dP_th = (lv*x*P - (lv + ma)*P_prev)/s
    lam_v = lv*(lv + 1)
    d2P_th = -(x/s)*dP_th - (lam_v - ma*ma/(s*s))*P
    return P, dP_th, d2P_th


def u1_ax(lv, r):
    r = np.asarray(r, dtype=float)
    if lv == 2: return r**3 - 2.0*r**2
    if lv == 3: return r**4 - (10.0/3.0)*r**3 + (8.0/3.0)*r**2
    raise ValueError(lv)


def du1_ax(lv, r):
    r = np.asarray(r, dtype=float)
    if lv == 2: return 3.0*r**2 - 4.0*r
    if lv == 3: return 4.0*r**3 - 10.0*r**2 + (16.0/3.0)*r
    raise ValueError(lv)


def u2_ax(lv, r):
    r = np.asarray(r, dtype=float)
    return (r**(-lv)) * special.hyp2f1(lv + 2, lv - 1, 2*lv + 2, 2.0/r)


def du2_ax(lv, r):
    r = np.asarray(r, dtype=float)
    z = 2.0/r
    F = special.hyp2f1(lv + 2, lv - 1, 2*lv + 2, z)
    dF = ((lv + 2)*(lv - 1)/(2*lv + 2)) * special.hyp2f1(lv + 3, lv, 2*lv + 3, z)
    return -lv*(r**(-lv - 1))*F - 2.0*(r**(-lv - 2))*dF


def u1_pol(lv, r):
    r = np.asarray(r, dtype=float)
    return r*(r - 2.0) if lv == 2 else r*(r - 2.0)*(r - 1.0)


def du1_pol(lv, r):
    r = np.asarray(r, dtype=float)
    return 2.0*r - 2.0 if lv == 2 else 3.0*r*r - 6.0*r + 2.0


def u2_pol(lv, r):
    r = np.asarray(r, dtype=float)
    z = 2.0/r
    return (r**(-lv - 1)) / (1.0 - z) * special.hyp2f1(lv - 1, lv + 1, 2*lv + 2, z)


def du2_pol(lv, r):
    r = np.asarray(r, dtype=float)
    z = 2.0/r
    F = special.hyp2f1(lv - 1, lv + 1, 2*lv + 2, z)
    dF = ((lv - 1)*(lv + 1)/(2*lv + 2)) * special.hyp2f1(lv, lv + 2, 2*lv + 3, z)
    return (-lv*(r**(-lv - 1))/(r - 2.0) - (r**(-lv))/((r - 2.0)**2))*F + (r**(-lv)/(r - 2.0))*dF*(-2.0/(r*r))


def build_full_rel_engines():
    # Singularity-free exact background 12-tuple (V, Vr, Vth, Vrr, Vrth, Vthth, L, Lr, Lth, Lrr, Lrth, Lthth)
    r, x, b = sp.symbols("r x b", positive=True)
    rb2 = r**2 - 2*r + b**2 + 2*b*(r - 1)*x + x**2
    rb = sp.sqrt(rb2); zb = (r - 1)*x + b
    V01 = -1/rb + b*zb/(2*rb**3)
    d1 = r - 1 - x; d2 = r - 1 + x
    L00 = -(d1/(b + 1) - d2/(b - 1))/rb - 2/(b**2 - 1)
    L01 = L00 + (b/2)*sp.diff(L00, b)
    Vr = sp.diff(V01, r); Vrr = sp.diff(V01, r, 2)
    Vx = sp.diff(V01, x); Vxx = sp.diff(V01, x, 2); Vrx = sp.diff(Vr, x)
    Lr = sp.diff(L01, r); Lrr = sp.diff(L01, r, 2)
    Lx = sp.diff(L01, x); Lxx = sp.diff(L01, x, 2); Lrx = sp.diff(Lr, x)
    s = sp.sqrt(1 - x**2)
    bg_func = sp.lambdify([r, x, b], [
        V01, Vr, -s*Vx, Vrr, -s*Vrx, (1 - x**2)*Vxx - x*Vx,
        L01, Lr, -s*Lx, Lrr, -s*Lrx, (1 - x**2)*Lxx - x*Lx,
    ], "numpy", cse=True)

    # Full-relativity off-equator polar E1_{mu nu}[g^(1), h^(0)] compiled with CSE
    t, rs, th, ph = sp.symbols("t r th ph", positive=True)
    ms = sp.Symbol("m", integer=True)
    f = 1 - 2/rs
    V = sp.Function("V")(rs, th); L = sp.Function("L")(rs, th)
    H0 = sp.Function("H0")(rs); K = sp.Function("K")(rs); P = sp.Function("P")(th)
    coords = [t, rs, th, ph]
    e_im = sp.exp(sp.I*ms*ph)
    g0 = sp.diag(-f, 1/f, rs**2, rs**2*sp.sin(th)**2)
    g1 = sp.diag(-2*f*V, 2*(L - V)/f, 2*rs**2*(L - V), -2*rs**2*sp.sin(th)**2*V)
    g0inv = sp.diag(-1/f, f, 1/rs**2, 1/(rs**2*sp.sin(th)**2))
    g1inv = sp.diag(2*V/f, -2*f*(L - V), -2*(L - V)/rs**2, 2*V/(rs**2*sp.sin(th)**2))
    h_mat = sp.diag(f*H0*P*e_im, (1/f)*H0*P*e_im, rs**2*K*P*e_im, rs**2*sp.sin(th)**2*K*P*e_im)
    h0inv = -g0inv*h_mat*g0inv
    h1inv = -(g1inv*h_mat*g0inv + g0inv*h_mat*g1inv)
    d_m = lambda mat, al, be, la: sp.diff(mat[la, al], coords[be]) + sp.diff(mat[la, be], coords[al]) - sp.diff(mat[al, be], coords[la])
    G0 = [[[sp.Integer(0)]*4 for _ in range(4)] for _ in range(4)]
    G1 = [[[sp.Integer(0)]*4 for _ in range(4)] for _ in range(4)]
    H0c = [[[sp.Integer(0)]*4 for _ in range(4)] for _ in range(4)]
    H1c = [[[sp.Integer(0)]*4 for _ in range(4)] for _ in range(4)]
    for mu in range(4):
        for al in range(4):
            for be in range(al, 4):
                G0[mu][al][be] = G0[mu][be][al] = sp.cancel(sum(g0inv[mu, la]*d_m(g0, al, be, la) for la in range(4))/2)
                G1[mu][al][be] = G1[mu][be][al] = sum(g0inv[mu, la]*d_m(g1, al, be, la) + g1inv[mu, la]*d_m(g0, al, be, la) for la in range(4))/2
                H0c[mu][al][be] = H0c[mu][be][al] = sum(g0inv[mu, la]*d_m(h_mat, al, be, la) + h0inv[mu, la]*d_m(g0, al, be, la) for la in range(4))/2
                H1c[mu][al][be] = H1c[mu][be][al] = sum(g1inv[mu, la]*d_m(h_mat, al, be, la) + h0inv[mu, la]*d_m(g1, al, be, la) + h1inv[mu, la]*d_m(g0, al, be, la) for la in range(4))/2
    R11 = sp.zeros(4, 4)
    for (mu, nu) in [(0, 0), (1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]:
        sv = 0
        for la in range(4):
            sv += sp.diff(H1c[la][mu][nu], coords[la]) - sp.diff(H1c[la][mu][la], coords[nu])
            for sg in range(4):
                sv += (G0[la][la][sg]*H1c[sg][mu][nu] + G1[la][la][sg]*H0c[sg][mu][nu]
                       + H0c[la][la][sg]*G1[sg][mu][nu] + H1c[la][la][sg]*G0[sg][mu][nu]
                       - G0[la][nu][sg]*H1c[sg][mu][la] - G1[la][nu][sg]*H0c[sg][mu][la]
                       - H0c[la][nu][sg]*G1[sg][mu][la] - H1c[la][nu][sg]*G0[sg][mu][la])
        R11[mu, nu] = R11[nu, mu] = sv
    R11_sc = sum(g0inv[a, a]*R11[a, a] for a in range(4))
    sym_map = {
        sp.diff(V, rs, 2): sp.Symbol("Vrr"), sp.diff(V, th, 2): sp.Symbol("Vthth"), sp.diff(V, rs, th): sp.Symbol("Vrth"),
        sp.diff(V, rs): sp.Symbol("Vr"), sp.diff(V, th): sp.Symbol("Vth"), V: sp.Symbol("Vs"),
        sp.diff(L, rs, 2): sp.Symbol("Lrr"), sp.diff(L, th, 2): sp.Symbol("Lthth"), sp.diff(L, rs, th): sp.Symbol("Lrth"),
        sp.diff(L, rs): sp.Symbol("Lr"), sp.diff(L, th): sp.Symbol("Lth"), L: sp.Symbol("Ls"),
        sp.diff(H0, rs, 2): sp.Symbol("H0rr"), sp.diff(H0, rs): sp.Symbol("H0r"), H0: sp.Symbol("H0s"),
        sp.diff(K, rs, 2): sp.Symbol("Krr"), sp.diff(K, rs): sp.Symbol("Kr"), K: sp.Symbol("Ks"),
        sp.diff(P, th, 2): sp.Symbol("Pthth"), sp.diff(P, th): sp.Symbol("Pth"), P: sp.Symbol("Ps"),
    }
    args_order = [rs, th, ms,
                  sym_map[V], sym_map[sp.diff(V, rs)], sym_map[sp.diff(V, th)], sym_map[sp.diff(V, rs, 2)], sym_map[sp.diff(V, rs, th)], sym_map[sp.diff(V, th, 2)],
                  sym_map[L], sym_map[sp.diff(L, rs)], sym_map[sp.diff(L, th)], sym_map[sp.diff(L, rs, 2)], sym_map[sp.diff(L, rs, th)], sym_map[sp.diff(L, th, 2)],
                  sym_map[H0], sym_map[sp.diff(H0, rs)], sym_map[sp.diff(H0, rs, 2)],
                  sym_map[K], sym_map[sp.diff(K, rs)], sym_map[sp.diff(K, rs, 2)],
                  sym_map[P], sym_map[sp.diff(P, th)], sym_map[sp.diff(P, th, 2)]]
    E1_exprs = []
    for (mu, nu) in [(0, 0), (1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]:
        val = ((R11[mu, nu] - sp.Rational(1, 2)*g0[mu, nu]*R11_sc)/e_im).subs(ph, 0)
        if nu == 3 and mu != 3:
            val = val / sp.I
        for k, v in sym_map.items():
            val = val.subs(k, v)
        E1_exprs.append(val)
    E1_pol_func = sp.lambdify(args_order, E1_exprs, "numpy", cse=True)
    return bg_func, E1_pol_func


def check_full_rel_and_ode():
    bg_func, E1_pol_func = build_full_rel_engines()

    def F_ax_full(r_arr, lv, mv, bv, h0_v, dh0_v):
        lam = lv*(lv + 1)
        f = 1.0 - 2.0/r_arr
        R = r_arr[:, None]; X = x01_48[None, :]
        S2 = 1.0 - X*X; S = np.sqrt(S2)
        tP, dPth, _ = tP_full_np(lv, mv, x01_48)
        V, Vr, Vth, _, _, Vthth, L, Lr, _, _, _, _ = bg_func(R, X, bv)
        H0, dH0 = h0_v[:, None], dh0_v[:, None]
        E1_tth_im = ((2.0*R - R*R)*tP[None, :]*Lr*dH0
                     + (2.0*Lr - 6.0*Vr + 2.0*R*Vr - lam*L + Vthth + (X/S)*Vth)*tP[None, :]*H0
                     - dPth[None, :]*Vth*H0) / (R*R*S)
        E1_tph = ((6.0 - 2.0*R)*S*dPth[None, :]*Vr + (mv*mv*tP[None, :]/S - 2.0*X*dPth[None, :])*Vth)*H0/(R*R)
        res = (2.0/f) * (2.0/lam) * np.sum(w01_48[None, :] * (-(mv*mv)*(tP[None, :]/S)*E1_tth_im + (dPth[None, :]/S)*E1_tph), axis=1)
        D = r_arr*(r_arr - 2.0) + bv*bv
        w1 = (3.0*bv/(4.0*np.pi))*r_arr*(r_arr - 2.0)/(D**2.5)
        dw1 = (3.0*bv/(4.0*np.pi))*2.0*(r_arr - 1.0)*(D - 2.5*r_arr*(r_arr - 2.0))/(D**3.5)
        if (lv + mv) % 2 == 0:
            P0 = tP_full_np(lv, mv, np.array([0.0]))[0][0]
            res += 16.0*np.pi*(lam/(1.0 - mv*mv))*(w1/r_arr)*h0_v*(P0*P0)
        else:
            Pp0 = tP_full_np(lv, mv, np.array([0.0]))[1][0]
            res += (2.0/f) * (-4.0*np.pi*w1*(r_arr - 3.0)*h0_v*(Pp0*Pp0)/(lam*r_arr**2))
            if mv == 0:
                dTlo = 0.5*f*w1*dh0_v*Pp0 - (1.0 - 3.0/r_arr)*(w1/r_arr)*h0_v*Pp0
            else:
                ddh0 = -(4.0 - lam*r_arr)/(r_arr*r_arr*(r_arr - 2.0))*h0_v
                Dm = 6.0 + r_arr*(mv*mv - 1.0)
                Gh = 2.0*h0_v + r_arr*(2.0 - r_arr)*dh0_v
                dGh = 2.0*dh0_v + r_arr*(2.0 - r_arr)*ddh0 + (2.0 - 2.0*r_arr)*dh0_v
                num = (-(2.0 - r_arr)*(2.0*r_arr*(Dm*(Gh*dw1 + dGh*w1) - (mv*mv - 1.0)*Gh*w1) - Dm*Gh*w1)
                       + 2.0*(3.0 - r_arr)*(Dm*Dm)*h0_v*w1
                       + Dm*(2.0*(4.0*h0_v + 2.0*r_arr*(2.0 - r_arr)*dh0_v - Dm*h0_v) - (2.0 - r_arr)*Gh)*w1)
                dTlo = Pp0*num/(2.0*r_arr*r_arr*Dm*Dm)
            res += -(2.0/f)*(8.0*np.pi*dTlo*Pp0/lam)
        return res

    def pol_components(r_arr, lv, mv, bv, H0, dH0):
        lam = lv*(lv + 1); gam = (lv - 1)*(lv + 2); normG = 0.5*lam*(lam - 2)
        ddH0 = -2.0*(r_arr - 1.0)/(r_arr*(r_arr - 2.0))*dH0 + (lam*r_arr*(r_arr - 2.0) + 4.0)/(r_arr*r_arr*(r_arr - 2.0)**2)*H0
        K = (2.0*r_arr*(r_arr - 2.0)*dH0 + (gam*r_arr*(r_arr - 2.0) + 4.0*(r_arr - 1.0))*H0)/(gam*r_arr*(r_arr - 2.0))
        dK = dH0 + 2.0/(r_arr*(r_arr - 2.0))*H0
        ddK = ddH0 + 2.0/(r_arr*(r_arr - 2.0))*dH0 - 2.0*(2.0*r_arr - 2.0)/(r_arr*r_arr*(r_arr - 2.0)**2)*H0

        R = r_arr[:, None]; X = x01_48[None, :]; S2 = 1.0 - X*X; TH = np.arccos(X)
        V, Vr, Vth, Vrr, Vrth, Vthth, L, Lr, Lth, Lrr, Lrth, Lthth = bg_func(R, X, bv)
        P, dP, d2P = tP_full_np(lv, mv, x01_48)
        Wtt = d2P + 0.5*lam*P; Wtp = mv*(dP - (x01_48/np.sqrt(1.0 - x01_48**2))*P)
        E00, E11, E12, E13, E22, E23, E33 = E1_pol_func(
            R, TH, mv, V, Vr, Vth, Vrr, Vrth, Vthth, L, Lr, Lth, Lrr, Lrth, Lthth,
            H0[:, None], dH0[:, None], ddH0[:, None], K[:, None], dK[:, None], ddK[:, None],
            P[None, :], dP[None, :], d2P[None, :]
        )
        E13, E23 = np.real(E13), np.real(E23)
        e_tt = -2.0*np.sum(w01_48[None, :]*P[None, :]*E00, axis=1)
        e_rr = -2.0*np.sum(w01_48[None, :]*P[None, :]*E11, axis=1)
        e_r  = -(2.0/lam)*np.sum(w01_48[None, :]*(dP[None, :]*E12 + (mv*P[None, :]/S2)*E13), axis=1)
        e_K  = -(1.0/(r_arr*r_arr))*np.sum(w01_48[None, :]*P[None, :]*(E22 + E33/S2), axis=1)
        e_G  = -(2.0/(normG*r_arr*r_arr))*np.sum(w01_48[None, :]*(Wtt[None, :]*(E22 - E33/S2) + 2.0*(Wtp[None, :]/S2)*E23), axis=1)

        # Equatorial dust + E1|_delta
        f = 1.0 - 2.0/r_arr; df = 2.0/(r_arr*r_arr)
        D = r_arr*(r_arr - 2.0) + bv*bv
        w1 = (3.0*bv/(4.0*np.pi))*r_arr*(r_arr - 2.0)/(D**2.5)
        dw1 = (3.0*bv/(4.0*np.pi))*2.0*(r_arr - 1.0)*(D - 2.5*r_arr*(r_arr - 2.0))/(D**3.5)
        mu_t = w1/r_arr; dmu_t = (dw1*r_arr - w1)/(r_arr*r_arr)
        Om = r_arr**(-1.5); dOm = -1.5*(r_arr**(-2.5))
        At = Om*H0; Aph = mv*(f*H0 - K/r_arr)/(2.0*r_arr*r_arr)
        Ar = 0.5*f*(f*dH0 + 2.0*H0/(r_arr*r_arr) + dK/r_arr + 2.0*K/(r_arr*r_arr))
        dAt = dOm*H0 + Om*dH0
        dAph = mv*(df*H0 + f*dH0 + K/(r_arr*r_arr) - dK/r_arr)/(2.0*r_arr*r_arr) - (2.0/r_arr)*Aph
        dAr = (0.5*df*(f*dH0 + 2.0*H0/(r_arr*r_arr) + dK/r_arr + 2.0*K/(r_arr*r_arr))
               + 0.5*f*(df*dH0 + f*ddH0 + 2.0*dH0/(r_arr*r_arr) - 4.0*H0/(r_arr**3)
                        + ddK/r_arr + dK/(r_arr*r_arr) - 4.0*K/(r_arr**3)))
        Delta = 1.0 - mv*mv - 6.0/r_arr; dDelta = 6.0/(r_arr*r_arr)
        rhsK = mv*Om*Ar - (2.0*f/(r_arr*r_arr))*At + 2.0*r_arr*f*Om*Aph
        drhsK = (mv*(dOm*Ar + Om*dAr) - (2.0*df/(r_arr*r_arr) - 4.0*f/(r_arr**3))*At - (2.0*f/(r_arr*r_arr))*dAt
                 + 2.0*(f*Om + r_arr*df*Om + r_arr*f*dOm)*Aph + 2.0*r_arr*f*Om*dAph)
        denK = Om*Om*Delta; ddenK = 2.0*Om*dOm*Delta + Om*Om*dDelta
        Kr = rhsK/denK; dKr = (drhsK*denK - rhsK*ddenK)/(denK*denK)
        dkt = (At - (2.0/(r_arr*r_arr*f))*Kr)/(mv*Om)
        dkph_s = (Aph - (Om/(2.0*r_arr))*Kr)/(mv*Om)
        dmu = (-(2.0*r_arr*mu_t*Kr + r_arr*r_arr*(dmu_t*Kr + mu_t*dKr))/(r_arr*r_arr) - mv*mu_t*(dkph_s + Om*K))/(mv*Om)
        dTlo_tt = f*f*(dmu + 2.0*mu_t*dkt) - 2.0*f*f*mu_t*H0
        dTlo_rph = (r_arr*r_arr/f)*(mu_t*Kr*Om)
        dTlo_phph = (r_arr**4)*(dmu*Om*Om + 2.0*mu_t*Om*dkph_s) + 2.0*r_arr*K*mu_t
        E1d_tt = -4.0*np.pi*(r_arr - 2.0)*(-7.0*H0 - 5.0*K + 3.0*r_arr*(H0 + K))*w1/(r_arr**3)
        E1d_rr = 4.0*np.pi*(r_arr - 1.0)*(H0 + K)*w1/(r_arr*(r_arr - 2.0))
        E1d_ph = 8.0*np.pi*(r_arr - 2.0)*H0*w1
        P0, _, d2P0 = tP_full_np(lv, mv, np.array([0.0]))
        P0 = P0[0]; Wtt0 = d2P0[0] + 0.5*lam*P0
        e_tt += (P0*P0)*(8.0*np.pi*dTlo_tt - E1d_tt)
        e_rr += (P0*P0)*(-E1d_rr)
        e_r  += (P0*mv*P0/lam)*(8.0*np.pi*dTlo_rph)
        e_K  += (P0*P0/(2.0*r_arr*r_arr))*(8.0*np.pi*dTlo_phph - E1d_ph)
        e_G  += (P0*(-Wtt0)/(normG*r_arr*r_arr))*(8.0*np.pi*dTlo_phph - E1d_ph)
        return e_tt, e_rr, e_r, e_K, e_G

    def pol_wronsk_int(ra, u_t, du_t, lv, mv, bv, H_s, dH_s):
        ett, err, er, eK, eG = pol_components(ra, lv, mv, bv, H_s, dH_s)
        f = 1.0 - 2.0/ra
        S_no_eGp = -ett/(f*f) - err - 2.0*eK/f - 4.0*er/(ra*ra*f) - 4.0*eG/(ra*ra*f*f)
        return ra*(ra - 2.0)*u_t*S_no_eGp - (4.0*ra*u_t + 2.0*ra*ra*du_t)*eG

    header("[6] FULL-RELATIVITY FINITE-b CONVERGENCE & REGULAR H_tilde te-INDEPENDENCE")

    # 6a. Full-relativity projected polar Bianchi check
    r_c, dr_c, b_c = 7.3, 1e-5, 25.0
    for lv, mv in [(2, 2), (3, 1), (3, 3)]:
        ra = np.array([r_c - dr_c, r_c, r_c + dr_c])
        ett, err, er, eK, eG = pol_components(ra, lv, mv, b_c, u1_pol(lv, ra), du1_pol(lv, ra))
        derr, der = (err[2] - err[0])/(2*dr_c), (er[2] - er[0])/(2*dr_c)
        f0 = 1.0 - 2.0/r_c; lam = lv*(lv + 1)
        b_th = f0*der + 2.0*(r_c - 1.0)/(r_c*r_c)*er[1] + eK[1] - 0.5*(lam - 2.0)*eG[1]
        b_r = (((-8*r_c + 12*r_c**2 - 6*r_c**3 + r_c**4)*derr
                + (-4 + 12*r_c - 9*r_c**2 + 2*r_c**3)*err[1]
                + (-4*lam + 4*lam*r_c - lam*r_c**2)*er[1]
                + (-8*r_c + 8*r_c**2 - 2*r_c**3)*eK[1] + r_c**2*ett[1]) / (r_c**2*(2 - r_c)**2))
        s_th = abs(eK[1]) + abs(eG[1]) + 1e-30
        s_r = abs(ett[1])/(r_c - 2)**2 + abs(err[1]) + 1e-30
        print(f"  Projected Full-Rel Polar Bianchi ({lv},{mv}): |B_th|={abs(b_th)/s_th:.2e}, |B_r|={abs(b_r)/s_r:.2e}")
        assert abs(b_th)/s_th < 1e-9 and abs(b_r)/s_r < 1e-9

    # 6b. Axial finite-b cross convergence (ell=2, m=0,1,2)
    print("\n  --- Full-Relativity Axial Cross-Term Convergence (b/M = 20, 50, 100, 200, 500) ---")
    for mv, p_b, target in [(0, 1, -5.5), (1, 0, -2.0), (2, 1, 3.75)]:
        vals = []
        for bv in [20.0, 50.0, 100.0, 200.0, 500.0]:
            r0 = 2.0*(1.0 + 1e-6); R_end = 1e4*bv
            edges = [r0, 2.0 + 1e-3, 2.5, 5.0, 0.3*bv, bv, 3.0*bv, 15.0*bv, 100.0*bv, R_end]
            I_c = integrate_piecewise(lambda ra: u1_ax(2, ra)*F_ax_full(ra, 2, mv, bv, u2_ax(2, ra), du2_ax(2, ra))
                                      + u2_ax(2, ra)*F_ax_full(ra, 2, mv, bv, u1_ax(2, ra), du1_ax(2, ra)), edges)
            vals.append((-I_c/5.0) * (bv**p_b))
        print(f"    Axial (2,{mv}) [b^{p_b}*alpha -> {target:+.4f}]: " + ", ".join(f"{v:+.6f}" for v in vals))
        assert abs(vals[-1] - target) < 1e-2

    # 6c. Polar finite-b cross convergence & te-independence using regular H_tilde = H0 - r^2 e_G
    print("\n  --- Full-Relativity Polar (2,2) Regular H_tilde Cross-Term vs (b, te) [asymp -> +0.25] ---")
    for bv in [20.0, 50.0, 100.0, 200.0, 500.0]:
        vals_te = []
        for te in [1e-4, 1e-6, 1e-8]:
            r0 = 2.0*(1.0 + te); R_end = 5000.0*bv
            edges = sorted(list(set([r0, min(2.0 + 100*te, 2.2), 2.5, 5.0, 0.3*bv, bv, 3.0*bv, 15.0*bv, 100.0*bv, R_end])))
            I_b = integrate_piecewise(lambda ra: (
                pol_wronsk_int(ra, u1_pol(2, ra), du1_pol(2, ra), 2, 2, bv, u2_pol(2, ra), du2_pol(2, ra))
                + pol_wronsk_int(ra, u2_pol(2, ra), du2_pol(2, ra), 2, 2, bv, u1_pol(2, ra), du1_pol(2, ra))
            ), edges)
            h_fd = 0.05*(r0 - 2.0)
            ra0 = np.array([r0 - h_fd, r0, r0 + h_fd])
            eG1 = pol_components(ra0, 2, 2, bv, u1_pol(2, ra0), du1_pol(2, ra0))[4]
            eG2 = pol_components(ra0, 2, 2, bv, u2_pol(2, ra0), du2_pol(2, ra0))[4]
            g1, dg1 = r0*r0*eG1[1], ((r0 + h_fd)**2*eG1[2] - (r0 - h_fd)**2*eG1[0])/(2*h_fd)
            g2, dg2 = r0*r0*eG2[1], ((r0 + h_fd)**2*eG2[2] - (r0 - h_fd)**2*eG2[0])/(2*h_fd)
            c1_sh = -r0*(r0 - 2.0)*(g1*du2_pol(2, r0) - dg1*u2_pol(2, r0))/5.0
            c2_sh = +r0*(r0 - 2.0)*(g2*du1_pol(2, r0) - dg2*u1_pol(2, r0))/5.0
            bdy0 = 2.0*r0*r0*(u1_pol(2, r0)*eG2[1] + u2_pol(2, r0)*eG1[1])
            bdyR = 2.0*R_end*R_end*(u1_pol(2, R_end)*pol_components(np.array([R_end]), 2, 2, bv, u2_pol(2, np.array([R_end])), du2_pol(2, np.array([R_end])))[4][0]
                                    + u2_pol(2, R_end)*pol_components(np.array([R_end]), 2, 2, bv, u1_pol(2, np.array([R_end])), du1_pol(2, np.array([R_end])))[4][0])
            alpha_reg = -(I_b + bdyR - bdy0)/5.0 + (c2_sh - c1_sh)
            vals_te.append(alpha_reg)
        spread = max(vals_te) - min(vals_te)
        print(f"    Polar (2,2) b={bv:5.1f}: te=1e-4: {vals_te[0]:+.8f}, te=1e-6: {vals_te[1]:+.8f}, te=1e-8: {vals_te[2]:+.8f} (te-spread={spread:.2e})")
        assert spread < 5e-5
    assert abs(vals_te[1] - 0.25) < 5e-3
    print("  [PASS] Part 6 finite-b convergence & te-independence verified.")

    # ==========================================================================
    # PART 7: INDEPENDENT METHOD #2 — DIRECT FORWARD + BACKWARD DOP853 ODE SHOOTING
    # ==========================================================================
    header("[7] INDEPENDENT METHOD #2: DIRECT DOP853 ODE SHOOTING vs WRONSKIAN QUADRATURE")
    bv = 50.0

    # 7a. Axial (ell=2, m=0, 1, 2) at b=50, te=1e-6
    te_ax = 1e-6; r0_ax = 2.0*(1.0 + te_ax); R_ax = 200.0*bv
    edges_ax = [r0_ax, 2.0 + 1e-3, 2.5, 5.0, 0.3*bv, bv, 3.0*bv, 15.0*bv, R_ax]
    for mv in [0, 1, 2]:
        def rhs_ax(hf, dhf):
            return lambda rv, y: [y[1], -((4.0 - 6.0*rv)/(rv*rv*(rv - 2.0)))*y[0] + F_ax_full(np.array([rv]), 2, mv, bv, hf(np.array([rv])), dhf(np.array([rv])))[0]]
        sf = integrate.solve_ivp(rhs_ax(lambda a: u1_ax(2, a), lambda a: du1_ax(2, a)), [r0_ax, R_ax], [0.0, 0.0], method="DOP853", rtol=1e-12, atol=1e-14)
        sb1 = integrate.solve_ivp(rhs_ax(lambda a: u1_ax(2, a), lambda a: du1_ax(2, a)), [R_ax, r0_ax], [0.0, 0.0], method="DOP853", rtol=1e-12, atol=1e-14)
        sb2 = integrate.solve_ivp(rhs_ax(lambda a: u2_ax(2, a), lambda a: du2_ax(2, a)), [R_ax, r0_ax], [0.0, 0.0], method="DOP853", rtol=1e-12, atol=1e-14)
        C1b_o = -(sf.y[0, -1]*du2_ax(2, R_ax) - sf.y[1, -1]*u2_ax(2, R_ax))/5.0
        C2b_o = -(sb1.y[0, -1]*du1_ax(2, r0_ax) - sb1.y[1, -1]*u1_ax(2, r0_ax))/5.0
        C2d_o = -(sb2.y[0, -1]*du1_ax(2, r0_ax) - sb2.y[1, -1]*u1_ax(2, r0_ax))/5.0
        C1b_q = +integrate_piecewise(lambda ra: u2_ax(2, ra)*F_ax_full(ra, 2, mv, bv, u1_ax(2, ra), du1_ax(2, ra)), edges_ax)/5.0
        C2b_q = -integrate_piecewise(lambda ra: u1_ax(2, ra)*F_ax_full(ra, 2, mv, bv, u1_ax(2, ra), du1_ax(2, ra)), edges_ax)/5.0
        C2d_q = -integrate_piecewise(lambda ra: u1_ax(2, ra)*F_ax_full(ra, 2, mv, bv, u2_ax(2, ra), du2_ax(2, ra)), edges_ax)/5.0
        e1 = abs(C1b_o - C1b_q)/abs(C1b_q)
        e2 = abs(C2b_o - C2b_q)/abs(C2b_q)
        ea = abs((C2d_o - C1b_o) - (C2d_q - C1b_q))/abs(C2d_q - C1b_q)
        print(f"  Axial (2,{mv}) ODE vs Quad [b=50, te=1e-6]: rel_err(C1_bh)={e1:.2e}, rel_err(C2_bh)={e2:.2e}, rel_err(alpha)={ea:.2e}")
        assert e1 < 1e-11 and e2 < 1e-10 and ea < 1e-5

    # 7b. Polar (ell=2, m=2) at b=50, te=1e-4
    te_p = 1e-4; r0_p = 2.0*(1.0 + te_p); R_p = 150.0*bv
    edges_p = sorted(list(set([r0_p, 2.01, 2.5, 5.0, 0.3*bv, bv, 3.0*bv, 15.0*bv, R_p])))
    def S_E_dir(rv, hf, dhf):
        h_fd = max(1e-5*rv, 1e-7)
        if rv - 2*h_fd <= 2.0: h_fd = 0.2*(rv - 2.0)
        ra = np.array([rv - 2*h_fd, rv - h_fd, rv, rv + h_fd, rv + 2*h_fd])
        ett, err, er, eK, eG = pol_components(ra, 2, 2, bv, hf(ra), dhf(ra))
        deG = (eG[0] - 8.0*eG[1] + 8.0*eG[3] - eG[4])/(12.0*h_fd)
        f = 1.0 - 2.0/rv
        return -ett[2]/(f*f) - err[2] - 2.0*eK[2]/f - 4.0*er[2]/(rv*rv*f) + 2.0*deG/f - 4.0*eG[2]/(rv*rv*f*f)
    def rhs_pol(hf, dhf):
        return lambda rv, y: [y[1], -2.0*(rv - 1.0)/(rv*(rv - 2.0))*y[1] + (6.0*rv*(rv - 2.0) + 4.0)/(rv*rv*(rv - 2.0)**2)*y[0] + S_E_dir(rv, hf, dhf)]
    sf = integrate.solve_ivp(rhs_pol(lambda a: u1_pol(2, a), lambda a: du1_pol(2, a)), [r0_p, R_p], [0.0, 0.0], method="DOP853", rtol=1e-11, atol=1e-13)
    sb1 = integrate.solve_ivp(rhs_pol(lambda a: u1_pol(2, a), lambda a: du1_pol(2, a)), [R_p, r0_p], [0.0, 0.0], method="DOP853", rtol=1e-11, atol=1e-13)
    sb2 = integrate.solve_ivp(rhs_pol(lambda a: u2_pol(2, a), lambda a: du2_pol(2, a)), [R_p, r0_p], [0.0, 0.0], method="DOP853", rtol=1e-11, atol=1e-13)
    C1b_o = -R_p*(R_p - 2.0)*(sf.y[0, -1]*du2_pol(2, R_p) - sf.y[1, -1]*u2_pol(2, R_p))/5.0
    C2b_o = -r0_p*(r0_p - 2.0)*(sb1.y[0, -1]*du1_pol(2, r0_p) - sb1.y[1, -1]*u1_pol(2, r0_p))/5.0
    C2d_o = -r0_p*(r0_p - 2.0)*(sb2.y[0, -1]*du1_pol(2, r0_p) - sb2.y[1, -1]*u1_pol(2, r0_p))/5.0
    bdy_s = lambda rv, ut, hf, dhf: 2.0*rv*rv*ut(rv)*pol_components(np.array([rv]), 2, 2, bv, hf(np.array([rv])), dhf(np.array([rv])))[4][0]
    C1b_q = +(integrate_piecewise(lambda ra: pol_wronsk_int(ra, u2_pol(2, ra), du2_pol(2, ra), 2, 2, bv, u1_pol(2, ra), du1_pol(2, ra)), edges_p)
              + bdy_s(R_p, lambda x: u2_pol(2, x), lambda a: u1_pol(2, a), lambda a: du1_pol(2, a))
              - bdy_s(r0_p, lambda x: u2_pol(2, x), lambda a: u1_pol(2, a), lambda a: du1_pol(2, a)))/5.0
    C2b_q = -(integrate_piecewise(lambda ra: pol_wronsk_int(ra, u1_pol(2, ra), du1_pol(2, ra), 2, 2, bv, u1_pol(2, ra), du1_pol(2, ra)), edges_p)
              + bdy_s(R_p, lambda x: u1_pol(2, x), lambda a: u1_pol(2, a), lambda a: du1_pol(2, a))
              - bdy_s(r0_p, lambda x: u1_pol(2, x), lambda a: u1_pol(2, a), lambda a: du1_pol(2, a)))/5.0
    C2d_q = -(integrate_piecewise(lambda ra: pol_wronsk_int(ra, u1_pol(2, ra), du1_pol(2, ra), 2, 2, bv, u2_pol(2, ra), du2_pol(2, ra)), edges_p)
              + bdy_s(R_p, lambda x: u1_pol(2, x), lambda a: u2_pol(2, a), lambda a: du2_pol(2, a))
              - bdy_s(r0_p, lambda x: u1_pol(2, x), lambda a: u2_pol(2, a), lambda a: du2_pol(2, a)))/5.0
    e1 = abs(C1b_o - C1b_q)/abs(C1b_q)
    e2 = abs(C2b_o - C2b_q)/abs(C2b_q)
    ea = abs((C2d_o - C1b_o) - (C2d_q - C1b_q))/abs(C2d_q - C1b_q)
    print(f"  Polar (2,2) ODE vs Quad [b=50, te=1e-4]: rel_err(C1_bh)={e1:.2e}, rel_err(C2_bh)={e2:.2e}, rel_err(alpha)={ea:.2e}")
    assert e1 < 1e-10 and e2 < 1e-9 and ea < 1e-5
    print("  [PASS] Part 7 independent direct ODE shooting verified.")


if __name__ == "__main__":
    t_start = time.time()
    check_background()
    check_calibrations()
    check_bianchi_and_regularity()
    check_closed_form_tables()
    check_weyl_curvature_invariance()
    check_full_rel_and_ode()
    print("\n" + "=" * 80)
    print(f"ALL 7 VERIFICATION SUITES PASSED (elapsed {time.time() - t_start:.2f}s)")
    print("=" * 80)
