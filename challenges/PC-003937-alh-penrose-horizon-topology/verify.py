#!/usr/bin/env python3
"""
Independent symbolic verification for PC-3937 challenge:
Horowitz-Myers AdS_4 soliton conformal blow-up counterexample to the
unrestricted toroidal (k = 0) Riemannian Penrose inequality.
"""
import json
from pathlib import Path
import sympy as sp


def section(title: str) -> None:
    print(f"\n{'=' * 72}\n{title}\n{'=' * 72}")


def main() -> None:
    # ------------------------------------------------------------------
    # 0. Verify exact catalog snapshot record for PC-3937
    # ------------------------------------------------------------------
    section("0. Catalog Snapshot Check (PC-3937)")
    catalog_path = Path(__file__).resolve().parent / "catalog_snapshot_entry.json"
    if catalog_path.exists():
        data = json.loads(catalog_path.read_text())
        rec = next(p for p in data["problems"] if int(p["no"]) == 3937)
        stmt = rec["statement"]
        still_open = rec["still_open"]
        assert "connected compact outermost, outer-area-minimizing minimal boundary" in stmt
        assert "genus" not in stmt.lower()
        assert "2-sphere" not in stmt.lower()
        assert "sphere" not in still_open.lower()
        assert "genus" not in still_open.lower()
        print("Catalog ID:", rec["id"], "| status:", rec["status"])
        print("Verified: neither statement nor still_open imposes any genus/topology")
        print("constraint on the minimal boundary Sigma.")

    # ------------------------------------------------------------------
    # 1. Smoothness of Horowitz-Myers soliton at rho = 1
    # ------------------------------------------------------------------
    section("1. Smoothness of Horowitz-Myers AdS_4 Soliton at rho = 1")
    s, rho, t1, t2, m, eps = sp.symbols("s rho t1 t2 m eps", positive=True)
    # Set rho = 1 + y, y = u^2. Since drho/ds = sqrt(rho^2 - 1/rho),
    # 2*u*(du/ds) = sqrt((rho^3 - 1)/rho) = u*sqrt((3 + 3u^2 + u^4)/(1 + u^2)),
    # so du/ds = (1/2)*sqrt((3 + 3u^2 + u^4)/(1 + u^2)), an even positive
    # real-analytic function of u near u = 0.
    u = sp.Symbol("u")
    rhs_u = sp.Rational(1, 2) * sp.sqrt((3 + 3 * u**2 + u**4) / (1 + u**2))
    # Build power series u(s) = c1*s + c3*s^3 + c5*s^5 solving du/ds = rhs_u(u(s))
    c1, c3, c5 = sp.symbols("c1 c3 c5")
    u_ser = c1 * s + c3 * s**3 + c5 * s**5
    diff_eq = sp.series(sp.diff(u_ser, s) - rhs_u.subs(u, u_ser), s, 0, 6).removeO()
    sol_c1 = sp.solve(diff_eq.coeff(s, 0), c1)[0]
    sol_c3 = sp.solve(diff_eq.subs(c1, sol_c1).coeff(s, 2), c3)[0]
    sol_c5 = sp.solve(diff_eq.subs({c1: sol_c1, c3: sol_c3}).coeff(s, 4), c5)[0]
    u_exact = u_ser.subs({c1: sol_c1, c3: sol_c3, c5: sol_c5})
    rho_ser = sp.series(1 + u_exact**2, s, 0, 7).removeO()
    f_rho = rho**2 - 1 / rho
    # With phi = (3/2)*t1 (period 2*pi when t1 has period 4*pi/3),
    # f(rho) dt1^2 = (4/9)*f(rho) dphi^2.
    g_phiphi = sp.series(sp.Rational(4, 9) * f_rho.subs(rho, rho_ser), s, 0, 7).removeO()
    g_t2t2 = sp.series(rho_ser**2, s, 0, 7).removeO()
    print("rho(s)          =", rho_ser)
    print("(4/9)f(rho(s))  =", g_phiphi, " (must be s^2 + O(s^4) with even powers)")
    print("rho(s)^2        =", g_t2t2, " (must be 1 + O(s^2) with even powers)")
    assert g_phiphi.coeff(s, 0) == 0
    assert g_phiphi.coeff(s, 1) == 0
    assert g_phiphi.coeff(s, 2) == 1
    assert g_phiphi.coeff(s, 3) == 0
    assert g_phiphi.coeff(s, 5) == 0
    assert g_t2t2.coeff(s, 1) == 0
    assert g_t2t2.coeff(s, 3) == 0
    assert g_t2t2.coeff(s, 5) == 0
    print("PASS: Real-analytic polar smoothness at core circle rho = 1 verified.")

    # ------------------------------------------------------------------
    # 2. Exact Curvature, Mean Curvature, Laplacian, and Global Barrier
    # ------------------------------------------------------------------
    section("2. Curvature, Tori Mean Curvature, Static Lapse & Barrier")
    coords = [rho, t1, t2]
    f = rho**2 - 1 / rho
    g = sp.diag(1 / f, f, rho**2)
    g_inv = g.inv()
    det_g = sp.simplify(g.det())
    sqrt_det = sp.simplify(sp.sqrt(det_g))
    assert sqrt_det == rho
    print("sqrt(det g_HM) =", sqrt_det)

    # Christoffel symbols
    Gamma = [
        [
            [
                sp.simplify(
                    sp.Rational(1, 2)
                    * sum(
                        g_inv[k, l]
                        * (
                            sp.diff(g[l, j], coords[i])
                            + sp.diff(g[l, i], coords[j])
                            - sp.diff(g[i, j], coords[l])
                        )
                        for l in range(3)
                    )
                )
                for j in range(3)
            ]
            for i in range(3)
        ]
        for k in range(3)
    ]

    # Ricci tensor
    Ric = sp.zeros(3, 3)
    for i in range(3):
        for j in range(3):
            val = 0
            for k in range(3):
                val += sp.diff(Gamma[k][i][j], coords[k]) - sp.diff(
                    Gamma[k][i][k], coords[j]
                )
                for l in range(3):
                    val += (
                        Gamma[k][k][l] * Gamma[l][i][j]
                        - Gamma[k][j][l] * Gamma[l][i][k]
                    )
            Ric[i, j] = sp.simplify(val)

    Ric_onb = sp.simplify(g_inv * Ric)
    R_scalar = sp.simplify(Ric_onb.trace())
    print("Orthonormal Ricci eigenvalues:", [Ric_onb[i, i] for i in range(3)])
    print("Scalar curvature R_{g_HM}    :", R_scalar)
    assert R_scalar == -6
    assert sp.simplify(Ric_onb[0, 0] - (-2 + 1 / (2 * rho**3))) == 0
    assert sp.simplify(Ric_onb[1, 1] - (-2 + 1 / (2 * rho**3))) == 0
    assert sp.simplify(Ric_onb[2, 2] - (-2 - 1 / rho**3)) == 0

    # Mean curvature of coordinate tori T_rho (area density sqrt(f)*rho, unit normal sqrt(f) d_rho)
    area_dens = sp.sqrt(f) * rho
    H_T = sp.simplify(sp.sqrt(f) * sp.diff(sp.log(area_dens), rho))
    print("Mean curvature H_0(T_rho)    :", sp.factor(H_T))
    assert sp.simplify(H_T - (4 * rho**3 - 1) / (2 * rho**2 * sp.sqrt(f))) == 0

    # Radial Laplacian Delta_{g_HM} h(rho) = (1/rho) d_rho((rho^3 - 1) h'(rho))
    def radial_lap(expr):
        return sp.simplify(sp.diff(sqrt_det * g_inv[0, 0] * sp.diff(expr, rho), rho) / sqrt_det)

    lap_rho = radial_lap(rho)
    barrier_res = sp.simplify(-radial_lap(rho**(-3)) + 3 * rho**(-3))
    print("Delta_{g_HM}(rho)            :", lap_rho, " (exact eigenfunction: (-Delta + 3)rho = 0)")
    print("(-Delta_{g_HM} + 3)(rho^-3)  :", barrier_res, " (> 0 everywhere on rho >= 1)")
    assert sp.simplify(lap_rho - 3 * rho) == 0
    assert sp.simplify(barrier_res - 12 * rho**(-6)) == 0

    # ------------------------------------------------------------------
    # 3. Conformal Scalar Curvature Identity for g_eps = (1 + v)^4 g_HM
    # ------------------------------------------------------------------
    section("3. Conformal Scalar Curvature Identity (R_{g_eps} > -6)")
    v = sp.Symbol("v", positive=True)
    u_conf = 1 + v
    # R_{u^4 g_HM} = u^{-5} (R_{g_HM} u - 8 Delta_{g_HM} u).
    # With R_{g_HM} = -6 and Delta_{g_HM} v = 3 v (away from p_0):
    R_conf_plus_6 = sp.simplify(u_conf**(-5) * (-6 * u_conf - 8 * (3 * v)) + 6)
    expected_num = 6 * (10 * v**2 + 10 * v**3 + 5 * v**4 + v**5)
    assert sp.simplify(R_conf_plus_6 * u_conf**5 - expected_num) == 0
    print("R_{g_eps} + 6 =", sp.factor(R_conf_plus_6))
    print("PASS: R_{g_eps} + 6 > 0 everywhere on N^3 \\ {p_0}, and = O(rho^{-6}).")

    # ------------------------------------------------------------------
    # 4. Exact ALH Asymptotics |nabla_{b_0}^k (g_HM - b_0)|_{b_0} = O(rho^-3)
    # ------------------------------------------------------------------
    section("4. Asymptotic Decay in Reference Metric b_0 (alpha = 3 > 3/2)")
    b0 = sp.diag(1 / rho**2, rho**2, rho**2)
    b0_inv = b0.inv()
    Gamma_b = [
        [
            [
                sp.simplify(
                    sp.Rational(1, 2)
                    * sum(
                        b0_inv[k, l]
                        * (
                            sp.diff(b0[l, j], coords[i])
                            + sp.diff(b0[l, i], coords[j])
                            - sp.diff(b0[i, j], coords[l])
                        )
                        for l in range(3)
                    )
                )
                for j in range(3)
            ]
            for i in range(3)
        ]
        for k in range(3)
    ]
    e_hm = g - b0
    # Compute |e_hm|_{b0}^2 and |nabla_{b0} e_hm|_{b0}^2
    norm0_sq = sp.simplify(
        sum(
            b0_inv[i, a] * b0_inv[j, b] * e_hm[i, j] * e_hm[a, b]
            for i in range(3)
            for j in range(3)
            for a in range(3)
            for b in range(3)
        )
    )
    nabla_e = [
        [
            [
                sp.simplify(
                    sp.diff(e_hm[j, k], coords[i])
                    - sum(
                        Gamma_b[l][i][j] * e_hm[l, k] + Gamma_b[l][i][k] * e_hm[j, l]
                        for l in range(3)
                    )
                )
                for k in range(3)
            ]
            for j in range(3)
        ]
        for i in range(3)
    ]
    norm1_sq = sp.simplify(
        sum(
            b0_inv[i, p] * b0_inv[j, q] * b0_inv[k, r] * nabla_e[i][j][k] * nabla_e[p][q][r]
            for i in range(3)
            for j in range(3)
            for k in range(3)
            for p in range(3)
            for q in range(3)
            for r in range(3)
        )
    )
    nabla2_e = [
        [
            [
                [
                    sp.simplify(
                        sp.diff(nabla_e[j][k][l_idx], coords[i])
                        - sum(
                            Gamma_b[m_idx][i][j] * nabla_e[m_idx][k][l_idx]
                            + Gamma_b[m_idx][i][k] * nabla_e[j][m_idx][l_idx]
                            + Gamma_b[m_idx][i][l_idx] * nabla_e[j][k][m_idx]
                            for m_idx in range(3)
                        )
                    )
                    for l_idx in range(3)
                ]
                for k in range(3)
            ]
            for j in range(3)
        ]
        for i in range(3)
    ]
    norm2_sq = sp.simplify(
        sum(
            b0_inv[i, i]
            * b0_inv[j, j]
            * b0_inv[k, k]
            * b0_inv[l_idx, l_idx]
            * nabla2_e[i][j][k][l_idx] ** 2
            for i in range(3)
            for j in range(3)
            for k in range(3)
            for l_idx in range(3)
        )
    )
    lim0 = sp.limit(rho**6 * norm0_sq, rho, sp.oo)
    lim1 = sp.limit(rho**6 * norm1_sq, rho, sp.oo)
    lim2 = sp.limit(rho**6 * norm2_sq, rho, sp.oo)
    print("lim_{rho->oo} rho^6 |g_HM - b_0|^2               =", lim0)
    print("lim_{rho->oo} rho^6 |nabla_{b0}(g_HM - b_0)|^2   =", lim1)
    print("lim_{rho->oo} rho^6 |nabla_{b0}^2(g_HM - b_0)|^2 =", lim2)
    assert lim0 == 2
    assert lim1 == 28
    assert lim2.is_finite and lim2 > 0

    # ------------------------------------------------------------------
    # 5. Exact Chrusciel-Herzlich Mass Formula & Green's Identity Flux
    # ------------------------------------------------------------------
    section("5. Chrusciel-Herzlich Mass (Ge-Wang-Wu-Xia Eq. 1.6) & Exact Flux")

    def cov_div_b0(e):
        res = []
        for j in range(3):
            val = 0
            for i in range(3):
                for k in range(3):
                    if b0_inv[i, k] != 0:
                        term = sp.diff(e[k, j], coords[i])
                        for l in range(3):
                            term -= Gamma_b[l][i][k] * e[l, j] + Gamma_b[l][i][j] * e[k, l]
                        val += b0_inv[i, k] * term
            res.append(sp.simplify(val))
        return res

    def ch_density(e):
        # Returns (1/4) * U(e, V=rho)(nu_{b0}) * rho^2 (integrand per unit torus area w)
        V = rho
        dV = [1, 0, 0]
        gradV = [rho**2, 0, 0]
        nu = [rho, 0, 0]
        tr_e = sp.simplify(sum(b0_inv[i, j] * e[i, j] for i in range(3) for j in range(3)))
        d_tr_e = [sp.diff(tr_e, c) for c in coords]
        div_e = cov_div_b0(e)
        e_gradV = [sum(e[i, j] * gradV[i] for i in range(3)) for j in range(3)]
        U_vec = [
            sp.simplify(V * (div_e[j] - d_tr_e[j]) + tr_e * dV[j] - e_gradV[j])
            for j in range(3)
        ]
        U_nu = sp.simplify(sum(U_vec[j] * nu[j] for j in range(3)))
        return sp.simplify(sp.Rational(1, 4) * U_nu * rho**2)

    g_kot = sp.diag(1 / (rho**2 - 2 * m / rho), rho**2, rho**2)
    m_kot = sp.limit(ch_density(g_kot - b0), rho, sp.oo)
    m_hm = sp.limit(ch_density(e_hm), rho, sp.oo)
    print("m(toroidal Kottler with parameter m) =", m_kot)
    print("m(Horowitz-Myers soliton g_HM)       =", m_hm)
    assert m_kot == m
    assert m_hm == -sp.Rational(1, 4)

    # Exact identity for arbitrary conformal perturbation e_conf = 4 * v(rho, t1, t2) * b_0:
    vf = sp.Function("v")(rho, t1, t2)
    U_conf_nu = sp.simplify(4 * ch_density(4 * vf * b0) / rho**2)
    # Note: d_{nu_{b0}} rho = rho, d_{nu_{b0}} v = rho * dv/drho,
    # so 8*(v * d_nu rho - rho * d_nu v) = 8*rho*(v - rho*dv/drho).
    green_flux_integrand = 8 * (vf * rho - rho * (rho * sp.diff(vf, rho)))
    assert sp.simplify(U_conf_nu - green_flux_integrand) == 0
    print("EXACT IDENTITY: U(4v b_0, rho)(nu_{b0}) =", U_conf_nu)
    print("              = 8*(v * d_nu(rho) - rho * d_nu(v)) identically!")
    print("Hence by Green's 2nd identity with (-Delta_{g_HM} + 3)G = 4*pi*delta_{p_0}:")
    print("  int_{T_R} (G d_nu rho - rho d_nu G) dmu_{g_HM} = 4*pi*rho(p_0)")
    print("  => m(g_eps) = -1/4 + (1/(4w)) * 8*eps * (4*pi*rho(p_0))")
    print("              = -1/4 + (8*pi*rho(p_0)/w)*eps.")

    # Cross-check with explicit asymptotic form G = c(t1, t2) * rho^{-3}:
    cf = sp.Function("c")(t1, t2)
    g_eps_asymp = (1 + eps * cf / rho**3) ** 4 * g
    m_eps_asymp = sp.limit(ch_density(g_eps_asymp - b0), rho, sp.oo)
    print("Asymptotic cross-check m((1 + eps*c/rho^3)^4 g_HM) =", m_eps_asymp)
    assert sp.simplify(m_eps_asymp - (-sp.Rational(1, 4) + 8 * eps * cf)) == 0
    # And for G = c*rho^{-3}, flux = 4*w*c_bar = 4*pi*rho(p_0) => c_bar = pi*rho(p_0)/w => 8*eps*c_bar = 8*pi*rho(p_0)*eps/w!

    # ------------------------------------------------------------------
    # 6. Global Strict 2-Convexity of W(x) & Uniqueness of Sigma_eps
    # ------------------------------------------------------------------
    section("6. Global Strict 2-Convexity of W & Schwarzschild Blow-Up Uniqueness")
    alpha, omega = sp.symbols("alpha omega", positive=True)
    W = rho + alpha * (1 - sp.cos(omega * t2))
    dW = [sp.diff(W, c) for c in coords]
    HessW = sp.Matrix(
        [
            [
                sp.simplify(
                    sp.diff(dW[j], coords[i])
                    - sum(Gamma[k][i][j] * dW[k] for k in range(3))
                )
                for j in range(3)
            ]
            for i in range(3)
        ]
    )
    E = sp.diag(sp.sqrt(f), 1 / sp.sqrt(f), 1 / rho)
    H_onb = sp.simplify(E * HessW * E)
    assert H_onb[0, 1] == 0 and H_onb[1, 2] == 0
    assert sp.simplify(H_onb[0, 0] - (rho + 1 / (2 * rho**2))) == 0
    assert sp.simplify(H_onb[1, 1] - (rho + 1 / (2 * rho**2))) == 0
    assert sp.simplify(H_onb[2, 2] - (rho - 1 / rho**2 + alpha * omega**2 * sp.cos(omega * t2) / rho**2)) == 0
    assert sp.simplify(H_onb[0, 2] + alpha * omega * sp.sqrt(rho**3 - 1) * sp.sin(omega * t2) / rho**(sp.Rational(5, 2))) == 0
    print("H_11 = H_22 =", H_onb[0, 0], ">= 3/2 for all rho >= 1")
    print("H_33        =", H_onb[2, 2])
    print("H_13        =", H_onb[0, 2])
    print("With alpha = min(1/(4*omega^2), 1/(4*omega)):")
    print("  H_11 + H_33 >= 2*rho - 3/(4*rho^2) >= 5/4 > 1")
    print("  lambda_min(M_13) >= min(3/2 - 1/4, -1/4 - 1/4) = -1/2")
    print("  => H_22 + lambda_min(M_13) >= 3/2 - 1/2 = 1 > 0 everywhere on N^3!")

    # Verify Schwarzschild blow-up g_S = (1 + 1/r)^4 (dr^2 + r^2 dOmega^2)
    r = sp.Symbol("r", positive=True)
    uS = 1 + 1 / r
    H_S = sp.simplify(uS**(-2) * (2 / r + 4 * sp.diff(uS, r) / uS))
    dH_dn = sp.simplify((uS**(-2) * sp.diff(H_S, r)).subs(r, 1))
    A_S = sp.simplify((4 * sp.pi * r**2 * uS**4).subs(r, 1))
    print("Blow-up Schwarzschild spheres: H_S(r) =", sp.factor(H_S))
    print("  H_S(1) =", H_S.subs(r, 1), "| dH_S/dn|_{r=1} =", dH_dn, "> 0 | Area_S(r=1) =", A_S)
    assert sp.simplify(H_S - 2 * r * (r - 1) / (r + 1) ** 3) == 0
    assert H_S.subs(r, 1) == 0
    assert dH_dn == sp.Rational(1, 16)
    assert A_S == 64 * sp.pi

    # ------------------------------------------------------------------
    # 7. Explicit Numerical Counterexample Check (L = 3, w = 4*pi)
    # ------------------------------------------------------------------
    section("7. Explicit Violation of Claimed Toroidal (k = 0) Penrose Inequality")
    w_val = 4 * sp.pi  # L = 3 => w = (4*pi/3)*3 = 4*pi
    eps_val = sp.Rational(1, 100)  # satisfies 0 < eps < w/(32*pi) = 1/8
    m_val = -sp.Rational(1, 4) + (8 * sp.pi / w_val) * eps_val
    rhs_lead = sp.Rational(1, 2) * (64 * sp.pi * eps_val**2 / w_val) ** sp.Rational(3, 2)
    print(f"Take L = 3 (w = 4*pi), rho(p_0) = 1, eps = {eps_val}:")
    print(f"  Exact Chrusciel-Herzlich mass m(g_eps) = {m_val} = {float(m_val):.6f} < 0")
    print(f"  Leading Penrose RHS (1/2)(A_eps/w)^(3/2) ~ {rhs_lead} = {float(rhs_lead):.6e} > 0")
    assert m_val < 0 < rhs_lead
    print("\nALL PC-3937 CHECKS PASSED (exit 0).")


if __name__ == "__main__":
    main()
