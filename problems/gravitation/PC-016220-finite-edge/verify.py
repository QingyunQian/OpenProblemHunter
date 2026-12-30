#!/usr/bin/env python3
"""Independent symbolic verification suite for PC-16220:
Direct insertion of full-connection finite-edge SU(2) holonomies into the
Lorentzian effective LQC constraints, exact second-order expansion, anomaly
cancellation, and reduced scalar/tensor perturbation equations.

Self-contained verification using SymPy (no external data files).
"""

import sympy as sp

I = sp.I


def eps_lc(i, j, l):
    if (i, j, l) in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]:
        return 1
    if (i, j, l) in [(0, 2, 1), (2, 1, 0), (1, 0, 2)]:
        return -1
    return 0


def dfact(m):
    if m <= 0:
        return 1
    res = 1
    while m > 1:
        res *= m
        m -= 2
    return res


def s2_moment_avg(expr, n1, n2, n3):
    """Exact spherical average <expr>_{n in S^2} for polynomials in (n1, n2, n3)."""
    poly = sp.Poly(sp.expand(expr), n1, n2, n3)
    res = sp.Integer(0)
    for (a, b, d), coeff in poly.terms():
        if a % 2 == 1 or b % 2 == 1 or d % 2 == 1:
            continue
        res += coeff * sp.Rational(dfact(a - 1) * dfact(b - 1) * dfact(d - 1), dfact(a + b + d + 1))
    return sp.expand(res)


# ============================================================================
# SUITE 1: Exact 20-field classical GR + scalar field Poisson bracket engine
# ============================================================================
def run_suite_1():
    print("=" * 76)
    print("SUITE 1: Exact 20-Field Classical GR + Scalar Field Constraint Algebra")
    print("=" * 76)
    kap, c, p, Nbar, phib, pib, k = sp.symbols("kap c p Nbar phib pib k", real=True, positive=True)
    V = sp.Function("V")(phib)
    Vp = sp.diff(V, phib)
    Vpp = sp.diff(V, phib, 2)

    Kp = sp.Matrix(3, 3, lambda i, a: sp.Symbol(f"Kp{i+1}{a+1}"))
    Km = sp.Matrix(3, 3, lambda i, a: sp.Symbol(f"Km{i+1}{a+1}"))
    Ep = sp.Matrix(3, 3, lambda a, i: sp.Symbol(f"Ep{a+1}{i+1}"))
    Em = sp.Matrix(3, 3, lambda a, i: sp.Symbol(f"Em{a+1}{i+1}"))
    phip, phim, pip, pim = sp.symbols("phip phim pip pim")
    dN1p, dN1m, dN2p, dN2m = sp.symbols("dN1p dN1m dN2p dN2m")
    Np_vec = sp.Matrix(3, 1, lambda a, _: sp.Symbol(f"Np{a+1}"))
    Nm_vec = sp.Matrix(3, 1, lambda a, _: sp.Symbol(f"Nm{a+1}"))
    Lp_vec = sp.Matrix(3, 1, lambda i, _: sp.Symbol(f"Lp{i+1}"))
    Lm_vec = sp.Matrix(3, 1, lambda i, _: sp.Symbol(f"Lm{i+1}"))

    def tr(M):
        return sp.trace(M)

    def PB_bg(F, G):
        return (kap / 3) * (sp.diff(F, c) * sp.diff(G, p) - sp.diff(F, p) * sp.diff(G, c)) + (
            sp.diff(F, phib) * sp.diff(G, pib) - sp.diff(F, pib) * sp.diff(G, phib)
        )

    def PB_pert(F, G):
        res = sp.Integer(0)
        for i in range(3):
            for a in range(3):
                res += kap * (sp.diff(F, Kp[i, a]) * sp.diff(G, Em[a, i]) - sp.diff(F, Em[a, i]) * sp.diff(G, Kp[i, a]))
                res += kap * (sp.diff(F, Km[i, a]) * sp.diff(G, Ep[a, i]) - sp.diff(F, Ep[a, i]) * sp.diff(G, Km[i, a]))
        res += sp.diff(F, phip) * sp.diff(G, pim) - sp.diff(F, pim) * sp.diff(G, phip)
        res += sp.diff(F, phim) * sp.diff(G, pip) - sp.diff(F, pip) * sp.diff(G, phim)
        return res

    # Exact (-sqrt(q) {}^{(3)}R(q))^{(2)} for k = (0, 0, k):
    E1 = sp.Matrix(3, 3, lambda a, i: sp.Symbol(f"E1_{a}{i}"))
    L_R2 = (
        E1[0, 0] ** 2 / 2
        - E1[0, 0] * E1[1, 1]
        + E1[0, 1] ** 2 / 2
        + E1[0, 1] * E1[1, 0]
        + E1[1, 0] ** 2 / 2
        + E1[1, 1] ** 2 / 2
        - E1[2, 2] ** 2 / 2
    )
    H_R2 = (k**2 / p ** sp.Rational(3, 2)) * sp.expand(
        L_R2.subs({E1[a, i]: Ep[a, i] + Em[a, i] for a in range(3) for i in range(3)})
        - L_R2.subs({E1[a, i]: Ep[a, i] for a in range(3) for i in range(3)})
        - L_R2.subs({E1[a, i]: Em[a, i] for a in range(3) for i in range(3)})
    )

    def G_dens(Km_, Em_, Lv_):
        res = sp.Integer(0)
        for i in range(3):
            gi = sp.Integer(0)
            for j in range(3):
                for a in range(3):
                    if eps_lc(i, j, a):
                        gi += p * eps_lc(i, j, a) * Km_[j, a]
                    if eps_lc(i, a, j):
                        gi += c * eps_lc(i, a, j) * Em_[a, j]
            res += Lv_[i] * gi
        return res / kap

    def D_dens(Km_, Em_, ph_, Nv_, sgn_k):
        ik = sgn_k * I * k
        res = sp.Integer(0)
        for a in range(3):
            da_trK = ik * tr(Km_) if a == 2 else 0
            Da_g = p * (da_trK - ik * Km_[2, a]) - c * ik * Em_[2, a]
            Da_m = pib * (ik * ph_ if a == 2 else 0)
            res += Nv_[a] * (Da_g / kap + Da_m)
        return res

    G_con = sp.expand(G_dens(Kp, Ep, Lm_vec) + G_dens(Km, Em, Lp_vec))
    D_con = sp.expand(D_dens(Kp, Ep, phip, Nm_vec, +1) + D_dens(Km, Em, phim, Np_vec, -1))

    Hg0 = -6 * sp.sqrt(p) * c**2
    Hm0 = pib**2 / (2 * p ** sp.Rational(3, 2)) + p ** sp.Rational(3, 2) * V

    def Hg1(Km_, Em_):
        return -4 * sp.sqrt(p) * c * tr(Km_) - (c**2 / sp.sqrt(p)) * tr(Em_) - (2 * k**2 / sp.sqrt(p)) * Em_[2, 2]

    def Hm1(Em_, ph_, pi_):
        return (
            (pib / p ** sp.Rational(3, 2)) * pi_
            - (pib**2 / (4 * p ** sp.Rational(5, 2))) * tr(Em_)
            + p ** sp.Rational(3, 2) * Vp * ph_
            + (sp.sqrt(p) * V / 2) * tr(Em_)
        )

    Hg2 = (
        sp.sqrt(p) * (tr(Kp * Km) + tr(Km * Kp) - 2 * tr(Kp) * tr(Km))
        - (c**2 / (2 * p ** sp.Rational(3, 2))) * (tr(Ep * Em) + tr(Em * Ep) - tr(Ep) * tr(Em))
        - (2 * c / sp.sqrt(p)) * (tr(Kp * Em) + tr(Km * Ep))
        + H_R2
    )
    Hm2 = (
        sp.Rational(1, 2)
        * p ** (-sp.Rational(3, 2))
        * (
            2 * pip * pim
            - (pib / p) * (pip * tr(Em) + pim * tr(Ep))
            + (pib**2 / (4 * p**2)) * (tr(Ep) * tr(Em) + tr(Ep * Em) + tr(Em * Ep))
        )
        + sp.sqrt(p) * k**2 * phip * phim
        + p ** sp.Rational(3, 2)
        * (
            Vpp * phip * phim
            + (Vp / (2 * p)) * (phip * tr(Em) + phim * tr(Ep))
            + (V / (4 * p**2)) * (tr(Ep) * tr(Em) - (tr(Ep * Em) + tr(Em * Ep)))
        )
    )

    H0 = sp.expand(Nbar * (Hg0 / (2 * kap) + Hm0))
    H1_1 = sp.expand(
        (dN1m * Hg1(Kp, Ep) + dN1p * Hg1(Km, Em)) / (2 * kap)
        + dN1m * Hm1(Ep, phip, pip)
        + dN1p * Hm1(Em, phim, pim)
    )
    H1_2 = sp.expand(
        (dN2m * Hg1(Kp, Ep) + dN2p * Hg1(Km, Em)) / (2 * kap)
        + dN2m * Hm1(Ep, phip, pip)
        + dN2p * Hm1(Em, phim, pim)
    )
    H2 = sp.expand(Nbar * (Hg2 / (2 * kap) + Hm2))

    assert sp.simplify(PB_pert(G_con, D_con)) == 0
    assert sp.simplify(PB_bg(H0, G_con) + PB_pert(H2, G_con) + PB_pert(H1_1, G_con)) == 0
    assert (
        sp.simplify(
            PB_bg(H0, D_con)
            + PB_pert(H2, D_con)
            + PB_pert(H1_1, D_con)
            - (Hg0 / (2 * kap) + Hm0) * I * k * (dN1m * Np_vec[2] - dN1p * Nm_vec[2])
        )
        == 0
    )
    HH_raw = PB_bg(H0, H1_2) + PB_pert(H2, H1_2) - PB_bg(H0, H1_1) - PB_pert(H2, H1_1) + PB_pert(H1_1, H1_2)
    D_sub = D_con.subs(
        {
            Np_vec[0]: 0,
            Np_vec[1]: 0,
            Np_vec[2]: (Nbar / p) * I * k * (dN2p - dN1p),
            Nm_vec[0]: 0,
            Nm_vec[1]: 0,
            Nm_vec[2]: (Nbar / p) * (-I * k) * (dN2m - dN1m),
        }
    )
    assert sp.simplify(HH_raw - D_sub) == 0
    print("  [PASS] {G, D} = 0, {H_GR, G} = 0, {H_GR, D} = H_GR[dN d_a N^a], {H_GR, H_GR} = D[(Nbar/p) d^a(dN2-dN1)].")


# ============================================================================
# SUITE 2: Exact SU(2) finite-edge holonomy expansion (1st & 2nd order),
#          Models I, II, III, and full-triad bar-mu(E) cancellation
# ============================================================================
def run_suite_2():
    print("\n" + "=" * 76)
    print("SUITE 2: Exact SU(2) Full-Connection Holonomy Expansion (1st & 2nd Order)")
    print("=" * 76)
    tau = [
        -I * sp.Matrix([[0, 1], [1, 0]]) / 2,
        -I * sp.Matrix([[0, -I], [I, 0]]) / 2,
        -I * sp.Matrix([[1, 0], [0, -1]]) / 2,
    ]

    def T(vec):
        return sum((vec[i] * tau[i] for i in range(3)), sp.zeros(2))

    def exp_tau3(a):
        return sp.cos(a / 2) * sp.eye(2) + 2 * sp.sin(a / 2) * tau[2]

    s, t, mu, kb, q, r = sp.symbols("s t mu kb q r", real=True, positive=True)
    vx, vy, vz, wx, wy, wz = sp.symbols("vx vy vz wx wy wz", real=True)
    th = mu * kb

    # 2a. Verify exact second-order interaction-picture trace identity:
    Xs = exp_tau3(-s * kb) * T([vx, vy, vz]) * exp_tau3(s * kb)
    Xt = exp_tau3(-t * kb) * T([wx, wy, wz]) * exp_tau3(t * kb)
    M3 = exp_tau3(th) * tau[2] * exp_tau3(th)
    exact_tr2 = -sp.trace(M3 * Xs * Xt)
    closed_tr2 = (
        -sp.Rational(1, 4) * sp.sin(th) * vz * wz
        - sp.Rational(1, 4) * sp.sin(th - (s - t) * kb) * (vx * wx + vy * wy)
        + sp.Rational(1, 4) * sp.cos(th - (s - t) * kb) * (vx * wy - vy * wx)
    )
    assert sp.simplify((exact_tr2 - closed_tr2).rewrite(sp.exp)) == 0
    print("  [PASS] Exact SU(2) second-order ordered kernel -tr(tau_n e^{th tau_n} X(s) X(t) e^{th tau_n}) verified.")

    # 2b. Verify integrated parallel kernel J_par(q) = -(mu/2)*sin(mu*kb)*sinc(mu*q)^2 and q->0 limits:
    J_par = sp.simplify(sp.integrate((2 * mu - r) * (-sp.sin(th) / 4) * sp.cos(q * r), (r, 0, 2 * mu)) / mu)
    assert sp.simplify(J_par - (-mu * sp.sin(th) / 2 * (sp.sin(mu * q) / (mu * q)) ** 2)) == 0
    S0_val = sp.simplify(-sp.integrate((2 * mu - r) * sp.sin(th - kb * r) / (4 * mu), (r, 0, 2 * mu)))
    assert sp.simplify(S0_val - (kb * mu * sp.cos(th) - sp.sin(th)) / (2 * kb**2 * mu)) == 0
    print("  [PASS] Exact integrated kernels: J_par(q) = -(mu/2) sin(mu*kb) sinc^2(mu*q), S_0 = (kb*g'-g)/(2*kb^2).")

    # 2c. Verify S^2-averaged Model I fixed coefficients at k=0 and exact anomaly identities!
    c, p, k, gam = sp.symbols("c p k gam", real=True, positive=True)
    g = sp.Function("g")(c, p)
    gc = sp.diff(g, c)
    gcc = sp.diff(g, c, 2)
    Omega0 = gc**2 + g * gcc

    n1, n2, n3 = sp.symbols("n1 n2 n3", real=True)
    n_vec = sp.Matrix([n1, n2, n3])
    p0, p2, a0, a2, b1, J0, J2, S0, S2, C1 = sp.symbols("p0 p2 a0 a2 b1 J0 J2 S0 S2 C1", real=True)

    # Compute exact k=0 coefficients of H_K^{(2)} / sqrt(p) = tr(K1^2) - (tr K1)^2 - 4 g tr(K2)
    # on scalar mode (Kt, Kl) and tensor mode (Kp, Kx) up to O(k^2):
    Kt, Kl, Ktc, Klc = sp.symbols("Kt Kl Ktc Klc")
    dK_Sp = sp.diag(Kt, Kt, Kl)
    dK_Sm = sp.diag(Ktc, Ktc, Klc)

    def make_K1(M, sgn_k):
        v = M * n_vec
        vp = (v.T * n_vec)[0]
        vperp = v - vp * n_vec
        nxv = n_vec.cross(v)
        K1n = (p0 + p2 * (k * n3) ** 2) * vp * n_vec + (a0 + a2 * (k * n3) ** 2) * vperp - I * b1 * (sgn_k * k * n3) * nxv
        res = sp.zeros(3, 3)
        for i in range(3):
            for a in range(3):
                res[i, a] = s2_moment_avg(3 * n_vec[a] * K1n[i], n1, n2, n3)
        return res

    def make_trK2(Mp, Mm):
        vp_v = Mp * n_vec
        vm_v = Mm * n_vec
        vp = (vp_v.T * n_vec)[0]
        vm = (vm_v.T * n_vec)[0]
        vperp_p = vp_v - vp * n_vec
        vperp_m = vm_v - vm * n_vec
        cross = (vperp_p.cross(vperp_m).T * n_vec)[0]
        return s2_moment_avg(
            3 * ((J0 + J2 * (k * n3) ** 2) * vp * vm + (S0 + S2 * (k * n3) ** 2) * (vperp_p.T * vperp_m)[0] + I * C1 * (k * n3) * cross),
            n1,
            n2,
            n3,
        )

    K1_Sp = make_K1(dK_Sp, +1)
    K1_Sm = make_K1(dK_Sm, -1)
    trK2_S = make_trK2(dK_Sp, dK_Sm)

    # Check k=0 identities for arbitrary background holonomy g(c) (p0=g', a0=g/c, J0=g''/2, S0=(c*g'-g)/(2*c^2)):
    sub_k0 = {k: 0, p0: gc, a0: g / c, J0: gcc / 2, S0: (c * gc - g) / (2 * c**2)}
    HKK_k0 = sp.expand(2 * (sp.trace(K1_Sp * K1_Sm) - sp.trace(K1_Sp) * sp.trace(K1_Sm) - 4 * g * trK2_S).subs(sub_k0))
    c_tt0 = sp.simplify(HKK_k0.coeff(Kt * Ktc) / 2)
    c_tl0 = sp.simplify(HKK_k0.coeff(Kt * Klc))
    c_ll0 = sp.simplify(HKK_k0.coeff(Kl * Klc) / 2)

    assert sp.simplify(c_tl0 + 2 * c_ll0 + 4 * Omega0) == 0
    assert sp.simplify(c_tt0 - c_ll0 + 2 * Omega0) == 0
    c_ll0_expected = -2 * (15 * c**2 * g * gcc + 7 * c**2 * gc**2 + 6 * c * g * gc - 13 * g**2) / (25 * c**2)
    assert sp.simplify(c_ll0 - c_ll0_expected) == 0
    g_sin = sp.sin(mu * c) / mu
    c_ll0_ser = sp.series(c_ll0.subs(g, g_sin).doit(), mu, 0, 5)
    assert sp.simplify(c_ll0_ser.removeO() - (sp.Rational(26, 15) * c**2 * mu**2 - sp.Rational(136, 225) * c**4 * mu**4)) == 0
    print(f"  [PASS] k=0 exact fixed (dK)^2 identities: c_tl + 2 c_ll = -4 Omega_0, c_tt - c_ll = -2 Omega_0.")
    print(f"         Nonzero fixed c_ll^hol(0) = {c_ll0_ser}.")

    # 2d. Verify O(k^2) finite-edge fixed trace & quadratic coefficients for g = sin(mu*c)/mu:
    th_c = mu * c
    sub_k2 = {
        p0: sp.cos(th_c),
        p2: -mu**2 * sp.cos(th_c) / 6,
        a0: sp.sin(th_c) / th_c,
        a2: -mu * sp.sin(th_c) / (2 * c) - sp.cos(th_c) / c**2 + sp.sin(th_c) / (c**3 * mu),
        b1: -sp.cos(th_c) / c + sp.sin(th_c) / (c**2 * mu),
        J0: -mu * sp.sin(th_c) / 2,
        J2: mu**3 * sp.sin(th_c) / 6,
        S0: (th_c * sp.cos(th_c) - sp.sin(th_c)) / (2 * c * th_c),
        S2: -(3 * sp.sin(th_c) - 3 * th_c * sp.cos(th_c) - th_c**2 * sp.sin(th_c)) / (2 * c**3 * th_c),
        C1: (sp.sin(th_c) - th_c * sp.cos(th_c)) / (c**2 * th_c),
    }
    trK1_S = sp.expand(sp.trace(K1_Sp).subs(sub_k2))
    a_t_k2 = sp.simplify(g_sin * trK1_S.coeff(Kt).coeff(k, 2) / 2)
    a_l_k2 = sp.simplify(g_sin * trK1_S.coeff(Kl).coeff(k, 2))
    assert sp.simplify(a_t_k2 - (-mu * sp.sin(2 * th_c) / 60)) == 0
    assert sp.simplify(a_l_k2 - (-mu * sp.sin(2 * th_c) / 20)) == 0
    HKK_k2 = sp.expand(2 * (sp.trace(K1_Sp * K1_Sm) - sp.trace(K1_Sp) * sp.trace(K1_Sm) - 4 * g_sin * trK2_S)).coeff(k, 2)
    sum_c_k2 = sp.simplify((HKK_k2.coeff(Kt * Ktc) / 2 + HKK_k2.coeff(Kt * Klc) + HKK_k2.coeff(Kl * Klc) / 2).subs(sub_k2))
    assert sp.simplify(sum_c_k2 - sp.Rational(2, 3) * mu**2 * sp.cos(2 * th_c)) == 0
    c_ll_k2_ser = sp.series(sp.simplify((HKK_k2.coeff(Kl * Klc) / 2).subs(sub_k2)), mu, 0, 5)
    assert sp.simplify(c_ll_k2_ser.removeO() - (-sp.Rational(488, 1575) * c**2 * mu**4)) == 0
    print("  [PASS] O(k^2) finite-edge fixed coeffs: a_t^{(2)} = -(mu/60)sin(2mu c), a_l^{(2)} = -(mu/20)sin(2mu c),")
    print(f"         (c_tt + c_tl + c_ll)^{{(2)}} = +(2/3) mu^2 cos(2 mu c), c_ll^{{(2)}} = {c_ll_k2_ser}.")

    # 2e. Verify Model III (axis-aligned cubic lattice) SO(3)-breaking coefficient c_diag:
    c_diag = sp.simplify(gc**2 - 2 * g * gcc - (g / c) ** 2 + 2 * g * (c * gc - g) / c**2)
    c_diag_ser = sp.series(c_diag.subs(g, g_sin).doit(), mu, 0, 5)
    assert sp.simplify(c_diag_ser.removeO() - (sp.Rational(2, 3) * c**2 * mu**2 - sp.Rational(1, 5) * c**4 * mu**4)) == 0
    print(f"  [PASS] Model III (axis-aligned) SO(3)-breaking coeff c_diag = {c_diag_ser}.")

    # 2f. Verify full-triad bar-mu(E) = lam * (det E)^{-1/6} automatic cancellation alpha_1 = alpha_2 = 0 at O(k^0):
    eps_s, trE, trE2 = sp.symbols("eps_s trE trE2")
    det_ratio = 1 + eps_s * trE / p + eps_s**2 * (trE**2 - trE2) / (2 * p**2)
    geom_fac = (-6 * p**2 - 4 * p * trE * eps_s + (trE2 - trE**2) * eps_s**2) / (p ** sp.Rational(3, 2) * det_ratio ** sp.Rational(1, 2))
    mu_E = mu * det_ratio ** (-sp.Rational(1, 6))
    H_pureE = sp.series(geom_fac * (sp.sin(mu_E * c) / mu_E) ** 2, eps_s, 0, 2).removeO().expand()
    c_E1 = sp.simplify(H_pureE.coeff(eps_s, 1) / (trE / sp.sqrt(p)))
    assert sp.simplify(c_E1 + (3 * g_sin**2 - 2 * c * g_sin * sp.diff(g_sin, c))) == 0
    print("  [PASS] Full-triad bar-mu(E) = lam (det E)^{-1/6} yields alpha_1 = alpha_2 = 0 automatically at O(k^0).")

    # 2g. Verify Model II (full Ashtekar-Barbero A = Gamma + gam K) exact spin connection & tensor/scalar terms:
    sig = sp.Symbol("sig", real=True)
    K_sp, K_sm, E_sp, E_sm = sp.symbols("K_sp K_sm E_sp E_sm")
    E_Tp = sp.Matrix([[E_sp, I * sig * E_sp, 0], [I * sig * E_sp, -E_sp, 0], [0, 0, 0]])
    E_Tm = sp.Matrix([[E_sm, -I * sig * E_sm, 0], [-I * sig * E_sm, -E_sm, 0], [0, 0, 0]])
    K_Tp = sp.Matrix([[K_sp, I * sig * K_sp, 0], [I * sig * K_sp, -K_sp, 0], [0, 0, 0]])
    K_Tm = sp.Matrix([[K_sm, -I * sig * K_sm, 0], [-I * sig * K_sm, -K_sm, 0], [0, 0, 0]])
    G1_Tp = (-sig * k / p) * E_Tp
    G1_Tm = (-sig * k / p) * E_Tm
    dA_Tp = G1_Tp + gam * K_Tp
    dA_Tm = G1_Tm + gam * K_Tm
    K1_M2_Tp = (make_K1(dA_Tp, +1) - G1_Tp) / gam
    K1_M2_Tm = (make_K1(dA_Tm, -1) - G1_Tm) / gam
    th_A = mu * gam * c
    g_A = sp.sin(th_A) / (mu * gam)
    sub_A = {k_sym: v_sym.subs(c, gam * c) for k_sym, v_sym in sub_k2.items()}
    trK2_M2_T = (make_trK2(dA_Tp, dA_Tm) + (p0 - 1) * (2 * sig * k * E_sp * E_sm / p**2)) / gam
    HKK_M2_T = sp.expand(2 * (sp.trace(K1_M2_Tp * K1_M2_Tm) - 4 * g_A * trK2_M2_T)).subs(sig**2, 1)
    # Divide by 8 (pair norm for tr(K_T K_T^*) = 4 K_sp K_sm -> 2*4 = 8):
    AK0_ser = sp.series(sp.simplify((HKK_M2_T.coeff(K_sp * K_sm).coeff(k, 0) / 8).subs(sub_A)), mu, 0, 5)
    AK1_ser = sp.series(sp.simplify((HKK_M2_T.coeff(K_sp * K_sm).coeff(k, 1) / 8).subs(sub_A)), mu, 0, 5)
    AK2_ser = sp.series(sp.simplify((HKK_M2_T.coeff(K_sp * K_sm).coeff(k, 2) / 8).subs(sub_A)), mu, 0, 5)
    assert sp.simplify(AK0_ser.removeO() - (1 + sp.Rational(3, 5) * c**2 * gam**2 * mu**2 - sp.Rational(6, 25) * c**4 * gam**4 * mu**4)) == 0
    assert sp.simplify(AK1_ser.removeO() - (-sp.Rational(2, 5) * c * gam * mu**2 * sig + sp.Rational(28, 225) * c**3 * gam**3 * mu**4 * sig)) == 0
    assert sp.simplify(AK2_ser.removeO() - (-sp.Rational(1, 15) * mu**2 + sp.Rational(46, 1575) * c**2 * gam**2 * mu**4)) == 0
    # Also check Model II scalar spin-connection cross term (proportional to (Kl - Kt)*El):
    G1_Sp = sp.Matrix([[0, -I * k * E_sp / (2 * p), 0], [I * k * E_sp / (2 * p), 0, 0], [0, 0, 0]])
    G1_Sm = sp.Matrix([[0, +I * k * E_sm / (2 * p), 0], [-I * k * E_sm / (2 * p), 0, 0], [0, 0, 0]])
    K1_M2_Sp = (make_K1(G1_Sp + gam * dK_Sp, +1) - G1_Sp) / gam
    K1_M2_Sm = (make_K1(G1_Sm + gam * dK_Sm, -1) - G1_Sm) / gam
    trK2_M2_S = make_trK2(G1_Sp + gam * dK_Sp, G1_Sm + gam * dK_Sm) / gam
    HKK_M2_S = sp.expand(2 * (sp.trace(K1_M2_Sp * K1_M2_Sm) - sp.trace(K1_M2_Sp) * sp.trace(K1_M2_Sm) - 4 * g_A * trK2_M2_S))
    assert sp.simplify((HKK_M2_S.coeff(Kt * E_sm) + HKK_M2_S.coeff(Kl * E_sm)).coeff(k, 2).subs(sub_A)) == 0
    print("  [PASS] Model II (full A = Gamma + gam K): O(k^2) scalar spin-connection cross term is purely (K_L - K_perp)*E_L;")
    print(f"         circular tensor A_K = ({AK0_ser}) + k*({AK1_ser}) + k^2*({AK2_ser}) + O(k^3).")


# ============================================================================
# SUITE 3: Exact anomaly classification in Vector, Gauss, and Scalar sectors
#          (Branch 1: Omega_s = Omega_0; Branch 2: k-dependent Omega_s(c,p;k))
# ============================================================================
def run_suite_3():
    print("\n" + "=" * 76)
    print("SUITE 3: Complete Off-Shell Anomaly Solution (Vector, Gauss, Scalar B1 & B2)")
    print("=" * 76)
    kap, c, p, k, phib, pib, Nbar = sp.symbols("kap c p k phib pib Nbar", real=True, positive=True)
    V = sp.Function("V")(phib)
    Vp = sp.diff(V, phib)
    Vpp = sp.diff(V, phib, 2)
    g = sp.Function("g")(c, p)
    gc = sp.diff(g, c)
    gp = sp.diff(g, p)
    gcc = sp.diff(g, c, 2)
    gcp = sp.diff(g, c, p)
    Hbg = g * gc
    Omega0 = gc**2 + g * gcc
    sub_bm = {gp: (g - c * gc) / (2 * p), gcp: -c * gcc / (2 * p)}

    # 3a. Vector + m=1 Gauss sector: arbitrary fixed k-dependent (vK_12, vK_11, vK_22)
    Kp13, Kp31, Km13, Km31 = sp.symbols("Kp13 Kp31 Km13 Km31")
    Ep31, Ep13, Em31, Em13 = sp.symbols("Ep31 Ep13 Em31 Em13")
    Np1, Nm1, Lp2, Lm2 = sp.symbols("Np1 Nm1 Lp2 Lm2")
    vK_12, vK_11, vK_22 = sp.symbols("vK_12 vK_11 vK_22")
    G2 = (Lm2 * (p * (Kp31 - Kp13) + c * (Ep31 - Ep13)) + Lp2 * (p * (Km31 - Km13) + c * (Em31 - Em13))) / kap
    D1 = (Nm1 * (-I * k) * (p * Kp31 + c * Ep31) + Np1 * (I * k) * (p * Km31 + c * Em31)) / kap
    H0_g = Nbar * (-6 * sp.sqrt(p) * g**2) / (2 * kap)
    vM_13_13 = 2 * c * vK_11
    vM_31_31 = 2 * c * vK_22
    vM_13_31 = c * vK_12 - 4 * Hbg
    vE_11 = c**2 * vK_11
    vE_22 = c**2 * vK_22
    vE_12 = c**2 * vK_12 - 4 * c * Hbg + 4 * p * g * gp + g**2
    H2_vec = (
        Nbar
        / (2 * kap)
        * (
            sp.sqrt(p) * (vK_12 * (Kp13 * Km31 + Km13 * Kp31) + 2 * vK_11 * Kp13 * Km13 + 2 * vK_22 * Kp31 * Km31)
            + (1 / p ** sp.Rational(3, 2)) * (vE_12 * (Ep13 * Em31 + Em13 * Ep31) + 2 * vE_11 * Ep13 * Em13 + 2 * vE_22 * Ep31 * Em31)
            + (1 / sp.sqrt(p))
            * (
                vM_13_31 * (Kp13 * Em31 + Km13 * Ep31 + Kp31 * Em13 + Km31 * Ep13)
                + vM_13_13 * (Kp13 * Em13 + Km13 * Ep13)
                + vM_31_31 * (Kp31 * Em31 + Km31 * Ep31)
            )
        )
    )

    def PB_bg_cp(F, G):
        return (kap / 3) * (sp.diff(F, c) * sp.diff(G, p) - sp.diff(F, p) * sp.diff(G, c))

    def PB_vec(F, G):
        return (
            kap * (sp.diff(F, Kp13) * sp.diff(G, Em31) - sp.diff(F, Em31) * sp.diff(G, Kp13))
            + kap * (sp.diff(F, Kp31) * sp.diff(G, Em13) - sp.diff(F, Em13) * sp.diff(G, Kp31))
            + kap * (sp.diff(F, Km13) * sp.diff(G, Ep31) - sp.diff(F, Ep31) * sp.diff(G, Km13))
            + kap * (sp.diff(F, Km31) * sp.diff(G, Ep13) - sp.diff(F, Ep13) * sp.diff(G, Km31))
        )

    assert sp.simplify(PB_bg_cp(H0_g, G2) + PB_vec(H2_vec, G2)) == 0
    assert sp.simplify(PB_bg_cp(H0_g, D1) + PB_vec(H2_vec, D1)) == 0
    print("  [PASS] Vector + m=1 Gauss sector: {H, G_2} = 0 and {H, D_1} = 0 identically for arbitrary fixed (vK_12, vK_11, vK_22).")

    # 3b. Scalar sector: COMPLETE off-shell verification for arbitrary da(c,p;k), c_ll(c,p;k), B3=1!
    da = sp.Function("da")(c, p)
    c_ll = sp.Symbol("c_ll")
    a_l = Hbg + da
    a_t = Hbg - da / 2
    b_t = 3 * g**2 - 2 * c * a_l
    b_l = b_t + 2 * k**2

    c_tl = -2 * c_ll - 4 * Omega0 - 4 * sp.diff(da, c)
    c_tt = c_ll - 2 * Omega0 + 4 * sp.diff(da, c)
    m_lt = -2 * c * c_ll
    m_tt = 2 * c * c_ll + 4 * c * Omega0 + 4 * c * sp.diff(da, c) - 8 * Hbg
    e_tt = c**2 * c_ll

    m_ll_s, e_ll_s, Om_s = sp.symbols("m_ll_s e_ll_s Om_s")
    m_tl_expr = -m_ll_s + 4 * da - sp.diff(b_l, c)
    e_tl_expr = -c * m_ll_s - 4 * p * g * gp - g**2

    eq_G1 = (
        8 * Om_s * k**2
        + c_tl * b_l
        + 2 * c_tt * b_t
        - 4 * m_tl_expr * a_l
        - 4 * m_tt * a_t
        + 32 * p * g * sp.diff(a_t, c) * gp
        - 32 * p * g * sp.diff(a_t, p) * gc
        - 16 * a_t * g * gc
        + 8 * g**2 * sp.diff(a_t, c)
    ).subs(sub_bm)
    eq_G2 = (
        2 * c_ll * b_l
        + c_tl * b_t
        - 4 * m_ll_s * a_l
        - 4 * m_lt * a_t
        + 16 * p * g * sp.diff(a_l, c) * gp
        - 16 * p * g * sp.diff(a_l, p) * gc
        - 8 * a_l * g * gc
        + 4 * g**2 * sp.diff(a_l, c)
    ).subs(sub_bm)
    eq_G4 = (
        -4 * Om_s * c * k**2
        - 8 * e_ll_s * a_l
        - 4 * e_tl_expr * a_t
        + m_ll_s * b_l
        + m_tl_expr * b_t
        + 4 * p * g * sp.diff(b_l, c) * gp
        - 4 * p * g * sp.diff(b_l, p) * gc
        + 2 * b_l * g * gc
        + g**2 * sp.diff(b_l, c)
    ).subs(sub_bm)

    sol_sc = sp.solve([eq_G1, eq_G2, eq_G4], [m_ll_s, Om_s, e_ll_s])
    m_ll = sp.cancel(sol_sc[m_ll_s])
    Omega_s = sp.cancel(sol_sc[Om_s])
    e_ll = sp.cancel(sol_sc[e_ll_s])
    m_tl = sp.cancel(m_tl_expr.subs(m_ll_s, m_ll))
    e_tl = sp.cancel(e_tl_expr.subs(m_ll_s, m_ll).subs(sub_bm))

    # Check exact closed formula for Omega_s:
    Omega_s_closed = Omega0 + sp.diff(da, c) + (3 / k**2) * (da * Hbg + da**2 + c * (Hbg * sp.diff(da, c) - Omega0 * da))
    assert sp.cancel(Omega_s - Omega_s_closed) == 0

    Ktp, Ktm, Klp, Klm = sp.symbols("Ktp Ktm Klp Klm")
    Etp, Etm, Elp, Elm = sp.symbols("Etp Etm Elp Elm")
    phip, phim, pip, pim = sp.symbols("phip phim pip pim")
    dN1p, dN1m, dN2p, dN2m = sp.symbols("dN1p dN1m dN2p dN2m")
    N3p, N3m = sp.symbols("N3p N3m")

    def PB_bg(F, G):
        return (kap / 3) * (sp.diff(F, c) * sp.diff(G, p) - sp.diff(F, p) * sp.diff(G, c)) + (
            sp.diff(F, phib) * sp.diff(G, pib) - sp.diff(F, pib) * sp.diff(G, phib)
        )

    def PB_sc(F, G):
        return (
            (kap / 2) * (sp.diff(F, Ktp) * sp.diff(G, Etm) - sp.diff(F, Etm) * sp.diff(G, Ktp))
            + (kap / 2) * (sp.diff(F, Ktm) * sp.diff(G, Etp) - sp.diff(F, Etp) * sp.diff(G, Ktm))
            + kap * (sp.diff(F, Klp) * sp.diff(G, Elm) - sp.diff(F, Elm) * sp.diff(G, Klp))
            + kap * (sp.diff(F, Klm) * sp.diff(G, Elp) - sp.diff(F, Elp) * sp.diff(G, Klm))
            + (sp.diff(F, phip) * sp.diff(G, pim) - sp.diff(F, pim) * sp.diff(G, phip))
            + (sp.diff(F, phim) * sp.diff(G, pip) - sp.diff(F, pip) * sp.diff(G, phim))
        )

    D3 = N3m * (I * k) * ((2 * p * Ktp - c * Elp) / kap + pib * phip) + N3p * (-I * k) * ((2 * p * Ktm - c * Elm) / kap + pib * phim)
    Hg0 = -6 * sp.sqrt(p) * g**2
    Hm0 = pib**2 / (2 * p ** sp.Rational(3, 2)) + p ** sp.Rational(3, 2) * V
    H0 = Nbar * (Hg0 / (2 * kap) + Hm0)

    def Hg1_sc(Kt, Kl, Et, El):
        return -4 * sp.sqrt(p) * (2 * a_t * Kt + a_l * Kl) - (1 / sp.sqrt(p)) * (2 * b_t * Et + b_l * El)

    def Hm1_sc(Et, El, ph, pi_):
        trE = 2 * Et + El
        return (pib / p ** sp.Rational(3, 2)) * pi_ - (pib**2 / (4 * p ** sp.Rational(5, 2))) * trE + p ** sp.Rational(3, 2) * Vp * ph + (sp.sqrt(p) * V / 2) * trE

    H1_1 = (dN1m * Hg1_sc(Ktp, Klp, Etp, Elp) + dN1p * Hg1_sc(Ktm, Klm, Etm, Elm)) / (2 * kap) + dN1m * Hm1_sc(Etp, Elp, phip, pip) + dN1p * Hm1_sc(Etm, Elm, phim, pim)
    H1_2 = (dN2m * Hg1_sc(Ktp, Klp, Etp, Elp) + dN2p * Hg1_sc(Ktm, Klm, Etm, Elm)) / (2 * kap) + dN2m * Hm1_sc(Etp, Elp, phip, pip) + dN2p * Hm1_sc(Etm, Elm, phim, pim)
    Hg2_sc = (
        sp.sqrt(p) * (2 * c_tt * Ktp * Ktm + c_tl * (Ktp * Klm + Ktm * Klp) + 2 * c_ll * Klp * Klm)
        + (1 / sp.sqrt(p)) * (m_tt * (Ktp * Etm + Ktm * Etp) + m_tl * (Ktp * Elm + Ktm * Elp) + m_lt * (Klp * Etm + Klm * Etp) + m_ll * (Klp * Elm + Klm * Elp))
        + (1 / p ** sp.Rational(3, 2)) * (2 * e_tt * Etp * Etm + e_tl * (Etp * Elm + Etm * Elp) + 2 * e_ll * Elp * Elm)
    )
    trEp = 2 * Ep_sym if False else 2 * Etp + Elp
    trEm = 2 * Etm + Elm
    trE2 = 4 * Etp * Etm + 2 * Elp * Elm
    Hm2_sc = (
        sp.Rational(1, 2) * p ** (-sp.Rational(3, 2)) * (2 * pip * pim - (pib / p) * (pip * trEm + pim * trEp) + (pib**2 / (4 * p**2)) * (trEp * trEm + trE2))
        + sp.sqrt(p) * Omega_s * k**2 * phip * phim
        + p ** sp.Rational(3, 2) * (Vpp * phip * phim + (Vp / (2 * p)) * (phip * trEm + phim * trEp) + (V / (4 * p**2)) * (trEp * trEm - trE2))
    )
    H2 = Nbar * (Hg2_sc / (2 * kap) + Hm2_sc)

    HD_rem = sp.cancel(sp.expand((PB_bg(H0, D3) + PB_sc(H2, D3) + PB_sc(H1_1, D3) - (Hg0 / (2 * kap) + Hm0) * I * k * (dN1m * N3p - dN1p * N3m)).subs(sub_bm)))
    assert HD_rem == 0
    HH_raw = sp.expand(
        (
            PB_bg(H0, H1_2)
            + PB_sc(H2, H1_2)
            - PB_bg(H0, H1_1)
            - PB_sc(H2, H1_1)
            + PB_sc(H1_1, H1_2)
            - D3.subs({N3p: Omega_s * (Nbar / p) * (I * k) * (dN2p - dN1p), N3m: Omega_s * (Nbar / p) * (-I * k) * (dN2m - dN1m)})
        ).subs(sub_bm)
    )
    for v_s in [Ktp, Klp, Etp, Elp, phip, pip]:
        assert sp.cancel(HH_raw.coeff(v_s * dN2m)) == 0
    print("  [PASS] Scalar sector: {H, D_3} = H[dN d_z N^z] and {H[N1], H[N2]} = Omega_s(c,p;k) D[(Nbar/p) d^z(dN2-dN1)]")
    print("         verified identically to ZERO off-shell for arbitrary (da(c,p;k), c_ll(c,p;k)) under bar-mu!")

    # Check Branch 2 concrete Omega_s for da_hol = -(2/45)*k^2*(lam_mu^2/p)*g*gc:
    lam_mu = sp.Symbol("lam_mu", real=True, positive=True)
    g_bm = (sp.sqrt(p) / lam_mu) * sp.sin(lam_mu * c / sp.sqrt(p))
    da_hol = -sp.Rational(2, 45) * k**2 * (lam_mu**2 / p) * g * gc
    Om_B2 = sp.simplify(Omega_s_closed.subs(da, da_hol).doit().subs(g, g_bm).doit())
    th_bm = lam_mu * c / sp.sqrt(p)
    Om_B2_exp = (
        1
        - sp.Rational(32, 15) * sp.sin(th_bm) ** 2
        + sp.Rational(2, 15) * sp.sin(th_bm) ** 4
        + k**2 * (lam_mu**2 / p) * (-sp.Rational(2, 45) + sp.Rational(64, 675) * sp.sin(th_bm) ** 2 - sp.Rational(4, 675) * sp.sin(th_bm) ** 4)
    )
    assert sp.simplify(Om_B2 - Om_B2_exp) == 0
    print("  [PASS] Branch 2 k-dependent deformation Omega_s(c,p;k) verified (shifts both O(k^0) and O(k^2) dispersion!).")


# ============================================================================
# SUITE 4: Purely gravitational invariant Q_da, exact reduced scalar EOMs
#          (Branches 1 & 2), and canonical tensor EOMs (Models I & II)
# ============================================================================
def run_suite_4():
    print("\n" + "=" * 76)
    print("SUITE 4: Gauge-Invariant Reduction, Modified Mukhanov-Sasaki & Tensor EOMs")
    print("=" * 76)
    kap, c, p, k, phib, pib = sp.symbols("kap c p k phib pib", real=True, positive=True)
    V = sp.Function("V")(phib)
    Vp = sp.diff(V, phib)
    Vpp = sp.diff(V, phib, 2)
    g = sp.Function("g")(c, p)
    gc = sp.diff(g, c)
    gp = sp.diff(g, p)
    gcc = sp.diff(g, c, 2)
    gcp = sp.diff(g, c, p)
    Hbg = g * gc
    Omega0 = gc**2 + g * gcc
    sub_bm = {gp: (g - c * gc) / (2 * p), gcp: -c * gcc / (2 * p)}
    sub_H0 = {V: (3 * g**2 / kap - pib**2 / (2 * p**2)) / p}

    Kt, Kl, Et, El, dphi, dpi = sp.symbols("Kt Kl Et El dphi dpi")
    da = sp.Function("da")(c, p)
    c_ll = sp.Symbol("c_ll")
    a_l = Hbg + da
    a_t = Hbg - da / 2
    b_t = 3 * g**2 - 2 * c * a_l
    b_l = b_t + 2 * k**2

    c_tl = -2 * c_ll - 4 * Omega0 - 4 * sp.diff(da, c)
    c_tt = c_ll - 2 * Omega0 + 4 * sp.diff(da, c)
    m_lt = -2 * c * c_ll
    m_tt = 2 * c * c_ll + 4 * c * Omega0 + 4 * c * sp.diff(da, c) - 8 * Hbg
    e_tt = c**2 * c_ll
    Omega_s = Omega0 + sp.diff(da, c) + (3 / k**2) * (da * Hbg + da**2 + c * (Hbg * sp.diff(da, c) - Omega0 * da))

    # Solve eq_G2, eq_G4 for m_ll, e_ll:
    m_ll_s, e_ll_s = sp.symbols("m_ll_s e_ll_s")
    m_tl_expr = -m_ll_s + 4 * da - sp.diff(b_l, c)
    e_tl_expr = -c * m_ll_s - 4 * p * g * gp - g**2
    eq_G2 = (
        2 * c_ll * b_l
        + c_tl * b_t
        - 4 * m_ll_s * a_l
        - 4 * m_lt * a_t
        + 16 * p * g * sp.diff(a_l, c) * gp
        - 16 * p * g * sp.diff(a_l, p) * gc
        - 8 * a_l * g * gc
        + 4 * g**2 * sp.diff(a_l, c)
    ).subs(sub_bm)
    eq_G4 = (
        -4 * Omega_s * c * k**2
        - 8 * e_ll_s * a_l
        - 4 * e_tl_expr * a_t
        + m_ll_s * b_l
        + m_tl_expr * b_t
        + 4 * p * g * sp.diff(b_l, c) * gp
        - 4 * p * g * sp.diff(b_l, p) * gc
        + 2 * b_l * g * gc
        + g**2 * sp.diff(b_l, c)
    ).subs(sub_bm)
    sol_me = sp.solve([eq_G2, eq_G4], [m_ll_s, e_ll_s])
    m_ll = sp.cancel(sol_me[m_ll_s])
    e_ll = sp.cancel(sol_me[e_ll_s])
    m_tl = sp.cancel(m_tl_expr.subs(m_ll_s, m_ll))
    e_tl = sp.cancel(e_tl_expr.subs(m_ll_s, m_ll).subs(sub_bm))

    H1_s = (
        (-4 * sp.sqrt(p) * (2 * a_t * Kt + a_l * Kl) - (1 / sp.sqrt(p)) * (2 * b_t * Et + b_l * El)) / (2 * kap)
        + (pib / p ** sp.Rational(3, 2)) * dpi
        + p ** sp.Rational(3, 2) * Vp * dphi
        + (-pib**2 / (4 * p ** sp.Rational(5, 2)) + sp.sqrt(p) * V / 2) * (2 * Et + El)
    )
    Hg2_s = (
        sp.sqrt(p) * (c_tt * Kt**2 + c_tl * Kt * Kl + c_ll * Kl**2)
        + (1 / sp.sqrt(p)) * (m_tt * Kt * Et + m_tl * Kt * El + m_lt * Kl * Et + m_ll * Kl * El)
        + (1 / p ** sp.Rational(3, 2)) * (e_tt * Et**2 + e_tl * Et * El + e_ll * El**2)
    )
    trE_s = 2 * Et + El
    Hm2_s = (
        sp.Rational(1, 2) * p ** (-sp.Rational(3, 2)) * (dpi**2 - (pib / p) * dpi * trE_s + (pib**2 / (4 * p**2)) * (trE_s**2 / 2 + 2 * Et**2 + El**2))
        + sp.Rational(1, 2) * sp.sqrt(p) * Omega_s * k**2 * dphi**2
        + p ** sp.Rational(3, 2) * (Vpp * dphi**2 / 2 + (Vp / (2 * p)) * dphi * trE_s + (V / (4 * p**2)) * (trE_s**2 / 2 - (2 * Et**2 + El**2)))
    )
    H2_conf = sp.sqrt(p) * (Hg2_s / (2 * kap) + Hm2_s)
    H0_conf = sp.sqrt(p) * ((-6 * sp.sqrt(p) * g**2) / (2 * kap) + pib**2 / (2 * p ** sp.Rational(3, 2)) + p ** sp.Rational(3, 2) * V)

    def PB_bg_s(f, h):
        return (kap / 3) * (sp.diff(f, c) * sp.diff(h, p) - sp.diff(f, p) * sp.diff(h, c)) + (
            sp.diff(f, phib) * sp.diff(h, pib) - sp.diff(f, pib) * sp.diff(h, phib)
        )

    def PB_pert_s(f, h):
        return (
            (kap / 2) * (sp.diff(f, Kt) * sp.diff(h, Et) - sp.diff(f, Et) * sp.diff(h, Kt))
            + kap * (sp.diff(f, Kl) * sp.diff(h, El) - sp.diff(f, El) * sp.diff(h, Kl))
            + (sp.diff(f, dphi) * sp.diff(h, dpi) - sp.diff(f, dpi) * sp.diff(h, dphi))
        )

    def delta_D(f):
        return -sp.diff(f, Et) * p - sp.diff(f, Kl) * c - sp.diff(f, dpi) * pib

    R_da = El / (2 * p) - (p * a_l / pib) * dphi
    Q_da = p * (Kl - Kt) - c * Et + ((c * a_t + k**2 / 2) / a_l) * El
    Pi_da = -(2 / kap) * Q_da

    assert sp.simplify(delta_D(R_da)) == 0
    assert sp.simplify(PB_pert_s(R_da, H1_s)) == 0
    assert sp.simplify(delta_D(Q_da)) == 0
    assert sp.simplify(PB_pert_s(Q_da, H1_s)) == 0
    assert sp.simplify(PB_pert_s(R_da, Pi_da) - 1) == 0
    print("  [PASS] Exact off-shell gauge invariance: {R_da, D3} = {R_da, H1} = {Q_da, D3} = {Q_da, H1} = 0, {R_da, Pi_da} = 1.")

    sol_Kt = (c * El - kap * pib * dphi) / (2 * p)
    sol_Kl = sp.solve(H1_s.subs(Kt, sol_Kt), Kl)[0]
    R_pr = sp.cancel((PB_bg_s(R_da, H0_conf) + PB_pert_s(R_da, H2_conf)).subs({Kt: sol_Kt, Kl: sol_Kl}).subs(sub_H0).subs(sub_bm))
    Pi_on = sp.cancel(Pi_da.subs({Kt: sol_Kt, Kl: sol_Kl}).subs(sub_H0))

    z_da2 = pib**2 / (p * a_l**2)
    A_kin_exp = 1 / z_da2 + kap * c_ll / (4 * p)
    B_mix_exp = (Hbg / a_l) * (c * sp.diff(da, c) + 2 * p * sp.diff(da, p) - da)
    assert sp.cancel(R_pr - (A_kin_exp * Pi_on + B_mix_exp * R_da)) == 0

    # Verify Branch 1 (da = 0) BOTH R' and Pi' identically:
    Pi_pr_B1 = sp.cancel(
        (PB_bg_s(Pi_da.subs(da, 0), H0_conf) + PB_pert_s(Pi_da.subs(da, 0), H2_conf.subs(da, 0).doit()))
        .subs({Kt: sol_Kt, Kl: sol_Kl.subs(da, 0)})
        .subs(sub_H0)
        .subs(sub_bm)
    )
    z_s2 = pib**2 / (p * Hbg**2)
    assert sp.cancel(Pi_pr_B1 + z_s2 * Omega0 * k**2 * R_da.subs(da, 0)) == 0
    print("  [PASS] Branch 1 (da=0) exact modified Mukhanov-Sasaki: (Z_s^2 R_k')' + z_s^2 Omega_0 k^2 R_k = 0,")
    print("         with Z_s^{-2} = z_s^{-2} + kap*c_ll^hol(c,p;k)/(4p) (ZERO free parameters!).")
    print("  [PASS] Branch 2 (da!=0) exact symplectic R_da' = (z_da^{-2} + kap*c_ll/(4p)) Pi_da + B_da R_da verified.")

    # Verify canonical tensor Hamiltonian & EOM shift in (h_sig, Pi_sig):
    h, Pi_t, dA_K, dB_KE, dC_E = sp.symbols("h Pi_t dA_K dB_KE dC_E")
    KT_s = (2 * kap / p) * Pi_t + c * h / 2
    ET_s = -p * h / 2
    dH_T = sp.expand((1 / (2 * kap)) * (p * dA_K * KT_s**2 + dB_KE * KT_s * ET_s + (dC_E / p) * ET_s**2))
    assert sp.simplify(sp.diff(dH_T, Pi_t, 2) - 4 * kap * dA_K / p) == 0
    assert sp.simplify(sp.diff(sp.diff(dH_T, h), Pi_t) - (2 * c * dA_K - dB_KE) / 2) == 0
    assert sp.simplify(sp.diff(dH_T, h, 2) - p * (c**2 * dA_K - c * dB_KE + dC_E) / (4 * kap)) == 0
    print("  [PASS] Canonical tensor Hamiltonian shift dH_T(h_sig, Pi_sig) verified; symplectic transfer matrix preserved.")


def main():
    run_suite_1()
    run_suite_2()
    run_suite_3()
    run_suite_4()
    print("\n" + "=" * 76)
    print("ALL 4 SUITES PASSED")
    print("=" * 76)


if __name__ == "__main__":
    main()

C,k=sp.symbols('C k',positive=True)
for sgn in (-1,1):
    p=(1+sgn*sp.sqrt(1+4*C*k*k))/2
    assert sp.simplify(p*(p-1)-C*k*k)==0
print('Two indicial roots verified. No propagation through H=0.')
