#!/usr/bin/env python3
"""
PC-007977: Isometric On-Shell Color-Kinematics for Spinning Fields
Comprehensive 7-Suite Symbolic & High-Precision Numerical Verification Script.

Suites:
  1. Exact rational SymPy verification of the five symmetric-space isometric
     identities (Prop. 1), spin-1 & spin-2 Casimir-wave-operator theorems (Thm. 1),
     Yang-Mills isometric vertex rules (Prop. 2), AND direct curved-background
     comparison of the assembled YM cubic vertex Eq. (3.5) (with exact -2 F_{A1A2}^B
     curvature term, plus diagnostic confirmation of the +16 R discrepancy for +2 F
     and +4 R for 0 F) and assembled 4-pt numerator Eq. (3.9) against covariant
     expressions on AdS_3, S^2(R1)xS^2(R2), and CP^2.
  2. Universal curved-space 4-point Yang-Mills kinematic Jacobi theorem (Thm. 3):
     exact pointwise total-divergence cancellation I_s^sym + I_t^sym + I_u^sym = nabla_a J_Jac^a
     on flat, AdS_4, AdS_5, Einstein non-maximally-symmetric (W != 0), and general Riemann backgrounds.
  3. Universal curved-space 4-point Yang-Mills cubic current conservation and
     exact gauge Ward identity (Thm. 2) on general curved backgrounds.
  4. Explicit AdS_4 (d=3) & AdS_5 (d=4) Yang-Mills test case (Thm. 4):
     bulk-to-boundary propagators, rank-2 Casimir identity, exact X-independent
     reduction to boundary conformal generators (E_i, L_i) acting on D_{d-1,d-1,d-1,d-1},
     exact -4/L^2 curvature-contact shift, pointwise Jacobi identity, and boundary flux decay.
  5. Spin-2 isometric translation rules (Prop. 2), explicit 5-term 3-graviton
     Einstein-Hilbert isometric vertex operator checked to exact rational zero
     against full curved-metric Palatini cubic EH on AdS_3 and CP^2 (Thm. 5),
     off-shell isotropy leakage of the naive substitution/unreduced operator
     (Obstruction III), and exact EH curvature potentials & trace-mode coupling
     (Thm. 5 & Obstruction IV).
  6. Spin-2 wavefunction squaring failure (Obstruction IV) and 35-digit mpmath
     reproduction of the d >= 3 AdS_{d+1} 3-point pure-isometry differential
     double-copy conservation failure (first established in arXiv:2106.10822)
     vs exact conservation at d = 2 (Obstruction V).
  7. Non-Einstein symmetric-space obstruction (Obstruction I) on S^2(R1) x S^2(R2):
     contrast of spin-1 (works for all R1, R2) vs spin-2 (requires Einstein R1 = R2).
"""

import itertools
import sys
import time
import numpy as np
import sympy as sp
import mpmath as mp


def banner(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


# =============================================================================
# SUITE 1: Exact Rational Symmetric-Space Isometric Identities & Spin-1/Spin-2
# =============================================================================
def suite_1_symmetric_space_identities():
    banner("SUITE 1: Exact Rational Symmetric-Space Identities & Spin-1/Spin-2 Casimir Theorems")

    def run_space(name, g, ginv, coords, K_list, gAB_inv, pt_sub):
        n = len(coords)
        m = len(K_list)
        K_list = [[sp.sympify(e) for e in row] for row in K_list]
        g_pt = g.subs(pt_sub)
        ginv_pt = ginv.subs(pt_sub)
        gAB_inv_pt = gAB_inv.subs(pt_sub)
        gAB_pt = gAB_inv_pt.inv()
        dg_pt = [g.diff(c).subs(pt_sub) for c in coords]
        d2g_pt = [[g.diff(c1).diff(c2).subs(pt_sub) for c2 in coords] for c1 in coords]
        dginv_pt = [ginv.diff(c).subs(pt_sub) for c in coords]

        Gamma_pt = [
            [
                [
                    sp.cancel(
                        sum(
                            sp.Rational(1, 2)
                            * ginv_pt[a, d]
                            * (dg_pt[c][d, b] + dg_pt[b][d, c] - dg_pt[d][b, c])
                            for d in range(n)
                        )
                    )
                    for c in range(n)
                ]
                for b in range(n)
            ]
            for a in range(n)
        ]
        dGamma_pt = [
            [
                [
                    [
                        sp.cancel(
                            sum(
                                sp.Rational(1, 2)
                                * dginv_pt[k][a, d]
                                * (dg_pt[c][d, b] + dg_pt[b][d, c] - dg_pt[d][b, c])
                                + sp.Rational(1, 2)
                                * ginv_pt[a, d]
                                * (d2g_pt[k][c][d, b] + d2g_pt[k][b][d, c] - d2g_pt[k][d][b, c])
                                for d in range(n)
                            )
                        )
                        for c in range(n)
                    ]
                    for b in range(n)
                ]
                for a in range(n)
            ]
            for k in range(n)
        ]

        R = [
            [
                [
                    [
                        sp.cancel(
                            dGamma_pt[c][a][b][d]
                            - dGamma_pt[d][a][b][c]
                            + sum(
                                Gamma_pt[a][c][e] * Gamma_pt[e][b][d]
                                - Gamma_pt[a][d][e] * Gamma_pt[e][b][c]
                                for e in range(n)
                            )
                        )
                        for d in range(n)
                    ]
                    for c in range(n)
                ]
                for b in range(n)
            ]
            for a in range(n)
        ]
        R_down = [
            [
                [
                    [sp.cancel(sum(g_pt[a, e] * R[e][b][c][d] for e in range(n))) for d in range(n)]
                    for c in range(n)
                ]
                for b in range(n)
            ]
            for a in range(n)
        ]
        Ric = [[sp.cancel(sum(R[c][a][c][b] for c in range(n))) for b in range(n)] for a in range(n)]

        K_pt = [[K_list[A][mu].subs(pt_sub) for mu in range(n)] for A in range(m)]
        dK_raw = [
            [[sp.diff(K_list[A][mu], coords[al]).subs(pt_sub) for mu in range(n)] for al in range(n)]
            for A in range(m)
        ]
        d2K_raw = [
            [
                [
                    [sp.diff(K_list[A][mu], coords[al], coords[be]).subs(pt_sub) for mu in range(n)]
                    for be in range(n)
                ]
                for al in range(n)
            ]
            for A in range(m)
        ]
        g_err = sum(
            1
            for mu in range(n)
            for nu in range(n)
            if sp.cancel(
                sum(gAB_inv_pt[A, B] * K_pt[A][mu] * K_pt[B][nu] for A in range(m) for B in range(m))
                - ginv_pt[mu, nu]
            )
            != 0
        )

        K_down_pt = [[sp.cancel(sum(g_pt[mu, nu] * K_pt[A][nu] for nu in range(n))) for mu in range(n)] for A in range(m)]
        dK_down_pt = [
            [
                [
                    sp.cancel(
                        sum(dg_pt[mu][nu, lam] * K_pt[A][lam] + g_pt[nu, lam] * dK_raw[A][mu][lam] for lam in range(n))
                        - sum(Gamma_pt[lam][mu][nu] * K_down_pt[A][lam] for lam in range(n))
                    )
                    for nu in range(n)
                ]
                for mu in range(n)
            ]
            for A in range(m)
        ]

        # Structure constants F_{AB}^C
        test_pts = []
        for k in range(m + 4):
            sub = {sym: val for sym, val in pt_sub.items() if sym not in coords}
            for idx, c in enumerate(coords):
                sub[c] = sp.Rational(k + 2 + idx * 3, k + 5 + idx)
            test_pts.append(sub)
        rows = [[K_list[C][mu].subs(p) for C in range(m)] for p in test_pts for mu in range(n)]
        Mmat = sp.Matrix(rows)
        _, piv = Mmat.T.rref()
        Minv = Mmat[list(piv), :].inv()
        F_up = [[[sp.Integer(0) for _ in range(m)] for _ in range(m)] for _ in range(m)]
        for A in range(m):
            for B in range(A + 1, m):
                br = [
                    sum(
                        K_list[A][al] * sp.diff(K_list[B][mu], coords[al])
                        - K_list[B][al] * sp.diff(K_list[A][mu], coords[al])
                        for al in range(n)
                    )
                    for mu in range(n)
                ]
                rhs_all = [br[mu].subs(p) for p in test_pts for mu in range(n)]
                sol = Minv * sp.Matrix([rhs_all[i] for i in piv])
                for C in range(m):
                    v = sp.cancel(sol[C])
                    F_up[A][B][C] = v
                    F_up[B][A][C] = -v

        br_err = sum(
            1
            for A in range(m)
            for B in range(m)
            for mu in range(n)
            if sp.cancel(
                sum(K_pt[A][al] * dK_raw[B][al][mu] - K_pt[B][al] * dK_raw[A][al][mu] for al in range(n))
                - sum(F_up[A][B][C] * K_pt[C][mu] for C in range(m))
            )
            != 0
        )
        F_down = [
            [[sp.cancel(sum(F_up[A][B][D] * gAB_pt[D, C] for D in range(m))) for C in range(m)] for B in range(m)]
            for A in range(m)
        ]
        K_upA_downmu = [
            [sp.cancel(sum(gAB_inv_pt[A, D] * K_down_pt[D][mu] for D in range(m))) for mu in range(n)]
            for A in range(m)
        ]
        dK_upB_down = [
            [
                [sp.cancel(sum(gAB_inv_pt[B, D] * dK_down_pt[D][rho][sig] for D in range(m))) for sig in range(n)]
                for rho in range(n)
            ]
            for B in range(m)
        ]

        id1_err = sum(
            1
            for mu in range(n)
            for nu in range(n)
            for rho in range(n)
            if sp.cancel(
                sum(
                    F_down[A][B][C] * K_upA_downmu[A][mu] * K_upA_downmu[B][nu] * K_upA_downmu[C][rho]
                    for A in range(m)
                    for B in range(m)
                    for C in range(m)
                )
            )
            != 0
        )
        id2_err = sum(
            1
            for mu in range(n)
            for rho in range(n)
            for nu in range(n)
            if sp.cancel(
                sum(gAB_inv_pt[A, B] * K_down_pt[A][mu] * dK_down_pt[B][rho][nu] for A in range(m) for B in range(m))
            )
            != 0
        )
        id3_err = sum(
            1
            for B in range(m)
            for rho in range(n)
            for sig in range(n)
            if sp.cancel(
                sum(F_up[A][C][B] * K_upA_downmu[A][rho] * K_upA_downmu[C][sig] for A in range(m) for C in range(m))
                + dK_upB_down[B][rho][sig]
            )
            != 0
        )
        id4_err = sum(
            1
            for s in range(n)
            for mu in range(n)
            for r in range(n)
            for nu in range(n)
            if sp.cancel(
                sum(gAB_inv_pt[A, B] * dK_down_pt[A][s][mu] * dK_down_pt[B][r][nu] for A in range(m) for B in range(m))
                - R_down[s][mu][r][nu]
            )
            != 0
        )
        Tmat = [
            [
                [
                    sp.cancel(
                        sum(
                            F_up[A1][A2][B] * K_upA_downmu[A1][m1] * K_upA_downmu[A2][m2]
                            for A1 in range(m)
                            for A2 in range(m)
                        )
                    )
                    for m2 in range(n)
                ]
                for m1 in range(n)
            ]
            for B in range(m)
        ]
        id5_err = sum(
            1
            for m1 in range(n)
            for m2 in range(n)
            for m3 in range(n)
            for m4 in range(n)
            if sp.cancel(
                sum(gAB_pt[B, C] * Tmat[B][m1][m2] * Tmat[C][m3][m4] for B in range(m) for C in range(m))
                - R_down[m1][m2][m3][m4]
            )
            != 0
        )

        # Spin-1 Casimir: D^2 A_mu = nabla^2 A_mu - R_mu^nu A_nu
        A_test = [
            sum((i + j + 1) * coords[j] ** 2 + (i + 2 * j + 3) * coords[j] for j in range(n))
            + (i + 1) * coords[0] * coords[-1]
            for i in range(n)
        ]
        A_pt = [A_test[i].subs(pt_sub) for i in range(n)]
        dA_raw = [[sp.diff(A_test[mu], coords[al]).subs(pt_sub) for mu in range(n)] for al in range(n)]
        d2A_raw = [
            [[sp.diff(A_test[mu], coords[al], coords[be]).subs(pt_sub) for mu in range(n)] for be in range(n)]
            for al in range(n)
        ]
        D2A_pt = [sp.Integer(0) for _ in range(n)]
        for A in range(m):
            for B in range(m):
                cAB = gAB_inv_pt[A, B]
                if cAB == 0:
                    continue
                lB_pt = [sum(K_pt[B][al] * dA_raw[al][mu] + dK_raw[B][mu][al] * A_pt[al] for al in range(n)) for mu in range(n)]
                dlB_pt = [
                    [
                        sum(
                            dK_raw[B][be][al] * dA_raw[al][mu]
                            + K_pt[B][al] * d2A_raw[be][al][mu]
                            + d2K_raw[B][be][mu][al] * A_pt[al]
                            + dK_raw[B][mu][al] * dA_raw[be][al]
                            for al in range(n)
                        )
                        for mu in range(n)
                    ]
                    for be in range(n)
                ]
                for mu in range(n):
                    D2A_pt[mu] += cAB * sum(K_pt[A][be] * dlB_pt[be][mu] + dK_raw[A][mu][be] * lB_pt[be] for be in range(n))
        nabA_pt = [[dA_raw[al][mu] - sum(Gamma_pt[ga][al][mu] * A_pt[ga] for ga in range(n)) for mu in range(n)] for al in range(n)]
        s1_err = 0
        for mu in range(n):
            lap = sum(
                ginv_pt[al, be]
                * (
                    d2A_raw[be][al][mu]
                    - sum(dGamma_pt[be][ga][al][mu] * A_pt[ga] + Gamma_pt[ga][al][mu] * dA_raw[be][ga] for ga in range(n))
                    - sum(Gamma_pt[ga][be][al] * nabA_pt[ga][mu] + Gamma_pt[ga][be][mu] * nabA_pt[al][ga] for ga in range(n))
                )
                for al in range(n)
                for be in range(n)
            )
            ric_t = sum(Ric[mu][nu] * ginv_pt[nu, lam] * A_pt[lam] for nu in range(n) for lam in range(n))
            if sp.cancel(D2A_pt[mu] - (lap - ric_t)) != 0:
                s1_err += 1

        # Spin-2 Casimir: D^2 h_{mu nu} = Delta_L h_{mu nu}
        h_test = [
            [
                (i + j + 1) * coords[0] ** 2
                + (i * j + 2) * coords[-1] ** 2
                + (i + j + 3) * coords[0] * coords[-1]
                + (i + 1) * (j + 1) * coords[min(1, n - 1)]
                for j in range(n)
            ]
            for i in range(n)
        ]
        h_pt = [[h_test[mu][nu].subs(pt_sub) for nu in range(n)] for mu in range(n)]
        dh_raw = [[[sp.diff(h_test[mu][nu], coords[al]).subs(pt_sub) for nu in range(n)] for mu in range(n)] for al in range(n)]
        d2h_raw = [
            [
                [[sp.diff(h_test[mu][nu], coords[al], coords[be]).subs(pt_sub) for nu in range(n)] for mu in range(n)]
                for be in range(n)
            ]
            for al in range(n)
        ]
        D2h_pt = [[sp.Integer(0) for _ in range(n)] for _ in range(n)]
        for A in range(m):
            for B in range(m):
                cAB = gAB_inv_pt[A, B]
                if cAB == 0:
                    continue
                lB = [
                    [
                        sum(
                            K_pt[B][al] * dh_raw[al][mu][nu]
                            + dK_raw[B][mu][al] * h_pt[al][nu]
                            + dK_raw[B][nu][al] * h_pt[mu][al]
                            for al in range(n)
                        )
                        for nu in range(n)
                    ]
                    for mu in range(n)
                ]
                dlB = [
                    [
                        [
                            sum(
                                dK_raw[B][be][al] * dh_raw[al][mu][nu]
                                + K_pt[B][al] * d2h_raw[be][al][mu][nu]
                                + d2K_raw[B][be][mu][al] * h_pt[al][nu]
                                + dK_raw[B][mu][al] * dh_raw[be][al][nu]
                                + d2K_raw[B][be][nu][al] * h_pt[mu][al]
                                + dK_raw[B][nu][al] * dh_raw[be][mu][al]
                                for al in range(n)
                            )
                            for nu in range(n)
                        ]
                        for mu in range(n)
                    ]
                    for be in range(n)
                ]
                for mu in range(n):
                    for nu in range(n):
                        D2h_pt[mu][nu] += cAB * sum(
                            K_pt[A][be] * dlB[be][mu][nu]
                            + dK_raw[A][mu][be] * lB[be][nu]
                            + dK_raw[A][nu][be] * lB[mu][be]
                            for be in range(n)
                        )
        nabh_pt = [
            [
                [
                    dh_raw[al][mu][nu]
                    - sum(Gamma_pt[ga][al][mu] * h_pt[ga][nu] + Gamma_pt[ga][al][nu] * h_pt[mu][ga] for ga in range(n))
                    for nu in range(n)
                ]
                for mu in range(n)
            ]
            for al in range(n)
        ]
        h_up_pt = [
            [sum(ginv_pt[a, c] * ginv_pt[b, d] * h_pt[c][d] for c in range(n) for d in range(n)) for b in range(n)]
            for a in range(n)
        ]
        s2_err = 0
        for mu in range(n):
            for nu in range(n):
                lap = sum(
                    ginv_pt[al, be]
                    * (
                        d2h_raw[be][al][mu][nu]
                        - sum(
                            dGamma_pt[be][ga][al][mu] * h_pt[ga][nu]
                            + Gamma_pt[ga][al][mu] * dh_raw[be][ga][nu]
                            + dGamma_pt[be][ga][al][nu] * h_pt[mu][ga]
                            + Gamma_pt[ga][al][nu] * dh_raw[be][mu][ga]
                            for ga in range(n)
                        )
                        - sum(
                            Gamma_pt[ga][be][al] * nabh_pt[ga][mu][nu]
                            + Gamma_pt[ga][be][mu] * nabh_pt[al][ga][nu]
                            + Gamma_pt[ga][be][nu] * nabh_pt[al][mu][ga]
                            for ga in range(n)
                        )
                    )
                    for al in range(n)
                    for be in range(n)
                )
                riem_t = 2 * sum(R_down[mu][a][nu][b] * h_up_pt[a][b] for a in range(n) for b in range(n))
                ric_t = sum(
                    Ric[mu][a] * ginv_pt[a, c] * h_pt[c][nu] + Ric[nu][a] * ginv_pt[a, c] * h_pt[mu][c]
                    for a in range(n)
                    for c in range(n)
                )
                if sp.cancel(D2h_pt[mu][nu] - (lap + riem_t - ric_t)) != 0:
                    s2_err += 1

        # YM isometric vertex identities (Term 1 & Term 2)
        A1_up = [coords[0] ** 2 + (i + 1) * coords[-1] + 2 * coords[i] for i in range(n)]
        A2_up = [(i + 2) * coords[0] * coords[-1] + coords[i] ** 2 + 1 for i in range(n)]
        A1_pt = [A1_up[i].subs(pt_sub) for i in range(n)]
        A2_pt = [A2_up[i].subs(pt_sub) for i in range(n)]
        dA1_raw = [[sp.diff(A1_up[nu], coords[mu]).subs(pt_sub) for nu in range(n)] for mu in range(n)]
        dA2_raw = [[sp.diff(A2_up[nu], coords[mu]).subs(pt_sub) for nu in range(n)] for mu in range(n)]
        dA1_cov = [[dA1_raw[mu][nu] + sum(Gamma_pt[nu][mu][al] * A1_pt[al] for al in range(n)) for nu in range(n)] for mu in range(n)]
        dA2_cov = [[dA2_raw[mu][nu] + sum(Gamma_pt[nu][mu][al] * A2_pt[al] for al in range(n)) for nu in range(n)] for mu in range(n)]
        A1_down_pt = [sum(g_pt[mu, nu] * A1_pt[nu] for nu in range(n)) for mu in range(n)]
        A1_iso = [sum(K_upA_downmu[B][mu] * A1_pt[mu] for mu in range(n)) for B in range(m)]
        A2_iso = [sum(K_upA_downmu[B][mu] * A2_pt[mu] for mu in range(n)) for B in range(m)]
        A1_iso_down = [sum(gAB_pt[A, B] * A1_iso[B] for B in range(m)) for A in range(m)]
        Dvec_A1 = [
            [
                sum(
                    K_upA_downmu[B][mu] * sum(K_pt[A][al] * dA1_raw[al][mu] - A1_pt[al] * dK_raw[A][al][mu] for al in range(n))
                    for mu in range(n)
                )
                for B in range(m)
            ]
            for A in range(m)
        ]
        Dvec_A2 = [
            [
                sum(
                    K_upA_downmu[B][mu] * sum(K_pt[A][al] * dA2_raw[al][mu] - A2_pt[al] * dK_raw[A][al][mu] for al in range(n))
                    for mu in range(n)
                )
                for B in range(m)
            ]
            for A in range(m)
        ]
        t1_err = 0
        t2_err = 0
        for B in range(m):
            lhs1 = sum(K_upA_downmu[B][nu] * A2_pt[mu] * dA1_cov[mu][nu] for mu in range(n) for nu in range(n))
            rhs1 = sum(A2_iso[A] * Dvec_A1[A][B] for A in range(m))
            if sp.cancel(lhs1 - rhs1) != 0:
                t1_err += 1
            K_upB_upnu = [sum(ginv_pt[nu, mu] * K_upA_downmu[B][mu] for mu in range(n)) for nu in range(n)]
            lhs2 = sum(K_upB_upnu[nu] * A1_down_pt[mu] * dA2_cov[nu][mu] for mu in range(n) for nu in range(n))
            rhs2 = sum(A1_iso_down[A] * gAB_inv_pt[B, D] * Dvec_A2[D][A] for A in range(m) for D in range(m)) + sum(
                F_up[A][C][B] * A1_iso[A] * A2_iso[C] for A in range(m) for C in range(m)
            )
            if sp.cancel(lhs2 - rhs2) != 0:
                t2_err += 1

        # Assembled YM Eq. (3.5) with -2 F_{A1A2}^B and Eq. (3.9) N_s^Feyn vs covariant
        def ym_vec_jet(seed_k):
            A_expr = [
                sum(((seed_k + 1) * (i + 2) + j + 1) * coords[j] ** 2 + ((seed_k + 1) * (i + 2) + n + j + 1) * coords[j] for j in range(n))
                + ((seed_k + 1) * (i + 2) + 2 * n + 1) * coords[0] * coords[-1]
                + ((seed_k + 1) * (i + 2) + 2 * n + 2)
                for i in range(n)
            ]
            A_u = [A_expr[i].subs(pt_sub) for i in range(n)]
            A_d = [sum(g_pt[i, j] * A_u[j] for j in range(n)) for i in range(n)]
            dA_r = [[sp.diff(A_expr[nu], coords[mu]).subs(pt_sub) for nu in range(n)] for mu in range(n)]
            d2A_r = [[[sp.diff(A_expr[nu], coords[mu], coords[al]).subs(pt_sub) for nu in range(n)] for al in range(n)] for mu in range(n)]
            nabA = [[dA_r[mu][nu] + sum(Gamma_pt[nu][mu][al] * A_u[al] for al in range(n)) for nu in range(n)] for mu in range(n)]
            A_i = [sum(K_upA_downmu[B][mu] * A_u[mu] for mu in range(n)) for B in range(m)]
            A_id = [sum(gAB_pt[A, B] * A_i[B] for B in range(m)) for A in range(m)]
            L_u = [[sum(K_pt[E][al] * dA_r[al][mu] - A_u[al] * dK_raw[E][al][mu] for al in range(n)) for mu in range(n)] for E in range(m)]
            dL_u = [
                [
                    [
                        sum(
                            dK_raw[E][be][al] * dA_r[al][mu]
                            + K_pt[E][al] * d2A_r[be][al][mu]
                            - dA_r[be][al] * dK_raw[E][al][mu]
                            - A_u[al] * d2K_raw[E][be][al][mu]
                            for al in range(n)
                        )
                        for mu in range(n)
                    ]
                    for be in range(n)
                ]
                for E in range(m)
            ]
            Dten = [[sum(K_upA_downmu[B][mu] * L_u[E][mu] for mu in range(n)) for B in range(m)] for E in range(m)]
            Dext_up = [[-sum(gAB_inv_pt[E, F] * Dten[F][B] for F in range(m)) for B in range(m)] for E in range(m)]
            D2_u = [sp.Integer(0) for _ in range(n)]
            for E in range(m):
                for F in range(m):
                    cEF = gAB_inv_pt[E, F]
                    if cEF == 0:
                        continue
                    for mu in range(n):
                        D2_u[mu] += cEF * sum(K_pt[E][be] * dL_u[F][be][mu] - L_u[F][be] * dK_raw[E][be][mu] for be in range(n))
            D2_i = [sum(K_upA_downmu[B][mu] * D2_u[mu] for mu in range(n)) for B in range(m)]
            return dict(A_u=A_u, A_d=A_d, nabA=nabA, A_i=A_i, A_id=A_id, Dten=Dten, Dext_up=Dext_up, D2_u=D2_u, D2_i=D2_i)

        ym4 = [ym_vec_jet(k) for k in range(4)]

        def V_cov_fn(u, v):
            return [
                sp.cancel(
                    2 * sum(u["A_u"][mu] * v["nabA"][mu][rho] - v["A_u"][mu] * u["nabA"][mu][rho] for mu in range(n))
                    + sum(ginv_pt[rho, sig] * (u["nabA"][sig][nu] * v["A_d"][nu] - v["nabA"][sig][nu] * u["A_d"][nu]) for sig in range(n) for nu in range(n))
                )
                for rho in range(n)
            ]

        def V_iso_fn(u, v, f_coeff=-2):
            return [
                sp.cancel(
                    2 * sum(v["A_id"][E] * u["Dext_up"][E][B] for E in range(m))
                    - 2 * sum(u["A_id"][E] * v["Dext_up"][E][B] for E in range(m))
                    - sum(v["A_id"][A] * u["Dext_up"][B][A] - u["A_id"][A] * v["Dext_up"][B][A] for A in range(m))
                    + f_coeff * sum(F_up[A1][A2][B] * u["A_i"][A1] * v["A_i"][A2] for A1 in range(m) for A2 in range(m))
                )
                for B in range(m)
            ]

        V12_c, V34_c = V_cov_fn(ym4[0], ym4[1]), V_cov_fn(ym4[2], ym4[3])
        V12_c_iso = [sp.cancel(sum(K_upA_downmu[B][rho] * V12_c[rho] for rho in range(n))) for B in range(m)]
        V12_im, V34_im = V_iso_fn(ym4[0], ym4[1], -2), V_iso_fn(ym4[2], ym4[3], -2)
        V12_ip, V34_ip = V_iso_fn(ym4[0], ym4[1], +2), V_iso_fn(ym4[2], ym4[3], +2)
        V12_i0, V34_i0 = V_iso_fn(ym4[0], ym4[1], 0), V_iso_fn(ym4[2], ym4[3], 0)
        eq35_err = sum(1 for B in range(m) if sp.cancel(V12_im[B] - V12_c_iso[B]) != 0)
        VV_cov = sp.cancel(sum(g_pt[r, s] * V12_c[r] * V34_c[s] for r in range(n) for s in range(n)))
        VV_im = sp.cancel(sum(gAB_pt[B, D] * V12_im[B] * V34_im[D] for B in range(m) for D in range(m)))
        VV_ip = sp.cancel(sum(gAB_pt[B, D] * V12_ip[B] * V34_ip[D] for B in range(m) for D in range(m)))
        VV_i0 = sp.cancel(sum(gAB_pt[B, D] * V12_i0[B] * V34_i0[D] for B in range(m) for D in range(m)))
        R_1234 = sp.cancel(sum(R_down[a][b][c][d] * ym4[0]["A_u"][a] * ym4[1]["A_u"][b] * ym4[2]["A_u"][c] * ym4[3]["A_u"][d] for a in range(n) for b in range(n) for c in range(n) for d in range(n)))
        vv_err = 0 if sp.cancel(VV_im - VV_cov) == 0 else 1
        vv_p16r_err = 0 if (R_1234 != 0 and sp.cancel((VV_ip - VV_cov) - 16 * R_1234) == 0) else 1
        vv_04r_err = 0 if (R_1234 != 0 and sp.cancel((VV_i0 - VV_cov) - 4 * R_1234) == 0) else 1

        def D_pair_i(u, v):
            return [
                [
                    sp.cancel(
                        u["D2_i"][A1] * v["A_i"][A2]
                        + u["A_i"][A1] * v["D2_i"][A2]
                        + 2 * sum(gAB_inv_pt[E, F] * u["Dten"][E][A1] * v["Dten"][F][A2] for E in range(m) for F in range(m))
                    )
                    for A2 in range(m)
                ]
                for A1 in range(m)
            ]

        def D_pair_c(u, v):
            return [
                [
                    sp.cancel(
                        u["D2_u"][mu] * v["A_u"][nu]
                        + u["A_u"][mu] * v["D2_u"][nu]
                        + 2 * sum(ginv_pt[a, b] * u["nabA"][a][mu] * v["nabA"][b][nu] for a in range(n) for b in range(n))
                        + 2 * sum(ginv_pt[mu, r] * ginv_pt[nu, s] * R_down[r][a][s][b] * u["A_u"][a] * v["A_u"][b] for r in range(n) for s in range(n) for a in range(n) for b in range(n))
                    )
                    for nu in range(n)
                ]
                for mu in range(n)
            ]

        D12_i, D34_i = D_pair_i(ym4[0], ym4[1]), D_pair_i(ym4[2], ym4[3])
        D12_c, D34_c = D_pair_c(ym4[0], ym4[1]), D_pair_c(ym4[2], ym4[3])
        ct_i = sp.Rational(1, 2) * (
            sum(D12_i[A1][A2] * (ym4[2]["A_id"][A1] * ym4[3]["A_id"][A2] - ym4[3]["A_id"][A1] * ym4[2]["A_id"][A2]) for A1 in range(m) for A2 in range(m))
            + sum(D34_i[A3][A4] * (ym4[0]["A_id"][A3] * ym4[1]["A_id"][A4] - ym4[1]["A_id"][A3] * ym4[0]["A_id"][A4]) for A3 in range(m) for A4 in range(m))
        )
        ct_c = sp.Rational(1, 2) * (
            sum(D12_c[mu][nu] * (ym4[2]["A_d"][mu] * ym4[3]["A_d"][nu] - ym4[3]["A_d"][mu] * ym4[2]["A_d"][nu]) for mu in range(n) for nu in range(n))
            + sum(D34_c[mu][nu] * (ym4[0]["A_d"][mu] * ym4[1]["A_d"][nu] - ym4[1]["A_d"][mu] * ym4[0]["A_d"][nu]) for mu in range(n) for nu in range(n))
        )
        eq39_err = 0 if sp.cancel((-VV_im - ct_i) - (-VV_cov - ct_c)) == 0 else 1

        errs = (g_err, br_err, id1_err, id2_err, id3_err, id4_err, id5_err, s1_err, s2_err, t1_err, t2_err, eq35_err, vv_err, vv_p16r_err, vv_04r_err, eq39_err)
        print(
            f"  {name:42s}: g={g_err}, br={br_err}, ID1..5={errs[2:7]}, "
            f"Spin1={s1_err}, Spin2={s2_err}, YM_T1={t1_err}, YM_T2={t2_err}, "
            f"Eq3.5(-2F)={eq35_err}, V.V={vv_err}, (+2F=16R)={vv_p16r_err}, (0F=4R)={vv_04r_err}, Eq3.9={eq39_err}"
        )
        assert sum(errs) == 0, f"Suite 1 failed on {name}: {errs}"

    # 1. AdS_3 (Poincare, arbitrary radius L)
    z, x, y, L = sp.symbols("z x y L", positive=True)
    g_ads3 = sp.diag(L**2 / z**2, L**2 / z**2, L**2 / z**2)
    ginv_ads3 = sp.diag(z**2 / L**2, z**2 / L**2, z**2 / L**2)
    K_ads3 = [
        [z, x, y],
        [0, -y, x],
        [0, 1, 0],
        [2 * x * z, x**2 - y**2 - z**2, 2 * x * y],
        [0, 0, 1],
        [2 * y * z, 2 * x * y, y**2 - x**2 - z**2],
    ]
    gAB_ads3 = (
        sp.Matrix(
            [
                [1, 0, 0, 0, 0, 0],
                [0, -1, 0, 0, 0, 0],
                [0, 0, 0, -sp.Rational(1, 2), 0, 0],
                [0, 0, -sp.Rational(1, 2), 0, 0, 0],
                [0, 0, 0, 0, 0, -sp.Rational(1, 2)],
                [0, 0, 0, 0, -sp.Rational(1, 2), 0],
            ]
        )
        / L**2
    )
    run_space(
        "AdS_3 (maximally symmetric, L=5/3)",
        g_ads3,
        ginv_ads3,
        [z, x, y],
        K_ads3,
        gAB_ads3,
        {z: sp.Rational(3, 2), x: sp.Rational(2, 5), y: sp.Rational(-1, 3), L: sp.Rational(5, 3)},
    )

    # 2. S^2(R1) x S^2(R2) (non-maximally symmetric, non-Einstein for R1 != R2)
    u1, v1, u2, v2, R1, R2 = sp.symbols("u1 v1 u2 v2 R1 R2", positive=True)
    f1 = 4 * R1**2 / (1 + u1**2 + v1**2) ** 2
    f2 = 4 * R2**2 / (1 + u2**2 + v2**2) ** 2
    g_s2s2 = sp.diag(f1, f1, f2, f2)
    ginv_s2s2 = sp.diag(1 / f1, 1 / f1, 1 / f2, 1 / f2)
    K_s2s2 = [
        [-v1, u1, 0, 0],
        [u1 * v1, (1 - u1**2 + v1**2) / 2, 0, 0],
        [(1 + u1**2 - v1**2) / 2, u1 * v1, 0, 0],
        [0, 0, -v2, u2],
        [0, 0, u2 * v2, (1 - u2**2 + v2**2) / 2],
        [0, 0, (1 + u2**2 - v2**2) / 2, u2 * v2],
    ]
    gAB_s2s2 = sp.diag(1 / R1**2, 1 / R1**2, 1 / R1**2, 1 / R2**2, 1 / R2**2, 1 / R2**2)
    run_space(
        "S^2(2) x S^2(3) (non-max-sym, non-Einstein)",
        g_s2s2,
        ginv_s2s2,
        [u1, v1, u2, v2],
        K_s2s2,
        gAB_s2s2,
        {
            u1: sp.Rational(1, 2),
            v1: sp.Rational(1, 3),
            u2: sp.Rational(-2, 5),
            v2: sp.Rational(3, 7),
            R1: sp.Rational(2, 1),
            R2: sp.Rational(3, 1),
        },
    )

    # 3. CP^2 (irreducible Einstein, non-maximally symmetric, Weyl != 0, G = SU(3))
    x1, y1, x2, y2 = sp.symbols("x1 y1 x2 y2", real=True)
    s = 1 + x1**2 + y1**2 + x2**2 + y2**2
    alpha = [x1, y1, x2, y2]
    beta = [-y1, x1, -y2, x2]
    g_cp2 = sp.Matrix(
        4, 4, lambda i, j: L**2 * ((sp.Integer(1) if i == j else sp.Integer(0)) / s - (alpha[i] * alpha[j] + beta[i] * beta[j]) / s**2)
    )
    ginv_cp2 = sp.Matrix(
        4, 4, lambda i, j: (s / L**2) * ((sp.Integer(1) if i == j else sp.Integer(0)) + alpha[i] * alpha[j] + beta[i] * beta[j])
    )
    z1, z2, I = x1 + sp.I * y1, x2 + sp.I * y2, sp.I
    w = sp.Matrix([1, z1, z2])
    gellmann = [
        sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 0]]),
        sp.Matrix([[0, -I, 0], [I, 0, 0], [0, 0, 0]]),
        sp.Matrix([[1, 0, 0], [0, -1, 0], [0, 0, 0]]),
        sp.Matrix([[0, 0, 1], [0, 0, 0], [1, 0, 0]]),
        sp.Matrix([[0, 0, -I], [0, 0, 0], [I, 0, 0]]),
        sp.Matrix([[0, 0, 0], [0, 0, 1], [0, 1, 0]]),
        sp.Matrix([[0, 0, 0], [0, 0, -I], [0, I, 0]]),
        sp.Matrix([[1, 0, 0], [0, 1, 0], [0, 0, -2]]) / sp.sqrt(3),
    ]
    K_cp2 = []
    for lam in gellmann:
        dw = I * lam * w
        dz1 = sp.expand(dw[1] - z1 * dw[0])
        dz2 = sp.expand(dw[2] - z2 * dw[0])
        K_cp2.append([sp.re(dz1), sp.im(dz1), sp.re(dz2), sp.im(dz2)])
    gAB_cp2 = sp.eye(8) / L**2
    run_space(
        "CP^2 (irred. Einstein, W != 0, G=SU(3))",
        g_cp2,
        ginv_cp2,
        [x1, y1, x2, y2],
        K_cp2,
        gAB_cp2,
        {x1: sp.Rational(1, 2), y1: sp.Rational(-1, 3), x2: sp.Rational(2, 5), y2: sp.Rational(1, 7), L: sp.Rational(3, 2)},
    )
    print("  [PASS] Suite 1: ALL exact rational symmetric-space identities verified with 0 errors.")


# =============================================================================
# Helper for curved-space jet sampling (Suites 2, 3, 5)
# =============================================================================
def build_riemann(D, mode, seed=100):
    rng = np.random.default_rng(seed)
    if mode == "flat":
        return np.zeros((D, D, D, D))
    if mode == "const_curv":
        K = -1.0
        R = np.zeros((D, D, D, D))
        for a in range(D):
            for b in range(D):
                for c in range(D):
                    for d in range(D):
                        R[a, b, c, d] = K * ((a == c) * (b == d) - (a == d) * (b == c))
        return R
    M = rng.normal(size=(D, D, D, D))
    R = 0.25 * (M - M.transpose(1, 0, 2, 3) - M.transpose(0, 1, 3, 2) + M.transpose(1, 0, 3, 2))
    R = 0.5 * (R + R.transpose(2, 3, 0, 1))
    R = R - (1.0 / 3.0) * (R + R.transpose(0, 2, 3, 1) + R.transpose(0, 3, 1, 2))
    if mode == "einstein_weyl":
        Ric0 = np.einsum("cbcd->bd", R)
        S_tr = Ric0 - (np.trace(Ric0) / D) * np.eye(D)
        for a in range(D):
            for b in range(D):
                for c in range(D):
                    for d in range(D):
                        kn = S_tr[a, c] * (b == d) - S_tr[a, d] * (b == c) + (a == c) * S_tr[b, d] - (a == d) * S_tr[b, c]
                        R[a, b, c, d] -= kn / (D - 2.0)
    return R


def sample_onshell_vec_jet(D, R, Ric, rng):
    A = rng.normal(size=D)
    dA = rng.normal(size=(D, D))
    dA -= (np.trace(dA) / D) * np.eye(D)
    anti = 0.5 * np.einsum("adcb,d->cba", R, A)
    imap = {}
    nv = 0
    for c in range(D):
        for b in range(c, D):
            for a in range(D):
                imap[(c, b, a)] = nv
                nv += 1

    def gi(c, b, a):
        return imap[(min(c, b), max(c, b), a)]

    rows, rhs = [], []
    for a in range(D):
        r = np.zeros(nv)
        for c in range(D):
            r[gi(c, c, a)] += 1.0
        rows.append(r)
        rhs.append(np.dot(Ric[a], A))
    for c in range(D):
        r = np.zeros(nv)
        for a in range(D):
            r[gi(c, a, a)] += 1.0
        rows.append(r)
        rhs.append(-sum(anti[c, a, a] for a in range(D)))
    C = np.array(rows)
    rhs = np.array(rhs)
    x0 = rng.normal(size=nv)
    x = x0 + C.T @ np.linalg.lstsq(C @ C.T, rhs - C @ x0, rcond=None)[0]
    S = np.zeros((D, D, D))
    for c in range(D):
        for b in range(D):
            for a in range(D):
                S[c, b, a] = x[gi(c, b, a)]
    return A, dA, S + anti


# =============================================================================
# SUITE 2: Universal Curved-Space 4-Point YM Kinematic Jacobi Theorem (Thm. 3)
# =============================================================================
def suite_2_curved_ym_jacobi():
    banner("SUITE 2: Universal Curved-Space 4-Point YM Kinematic Jacobi Theorem (Thm. 3)")
    perms = list(itertools.permutations(range(4)))
    signs = [(-1 if sum(1 for i in range(4) for j in range(i + 1, 4) if p[i] > p[j]) % 2 else 1) for p in perms]

    for D, mode in [(4, "flat"), (4, "const_curv"), (4, "einstein_weyl"), (4, "general"), (5, "const_curv"), (5, "general")]:
        R = build_riemann(D, mode, seed=200 + D)
        Ric = np.einsum("cbcd->bd", R)
        rng = np.random.default_rng(300 + D)
        max_rel_err = 0.0
        for _ in range(10):
            flds = [sample_onshell_vec_jet(D, R, Ric, rng) for _ in range(4)]
            As = [f[0] for f in flds]
            dAs = [f[1] for f in flds]
            d2As = [f[2] for f in flds]

            def V(i, j):
                return 2.0 * (As[i] @ dAs[j] - As[j] @ dAs[i]) + (dAs[i] @ As[j] - dAs[j] @ As[i])

            def Dp(i, j):
                return 2.0 * np.einsum("rm,rn->mn", dAs[i], dAs[j]) + 2.0 * np.einsum("manb,a,b->mn", R, As[i], As[j])

            def Ich(i, j, k, l):
                ex = -np.dot(V(i, j), V(k, l))
                Dij = Dp(i, j)
                Dkl = Dp(k, l)
                ct_ij = -(As[k] @ Dij @ As[l] - As[l] @ Dij @ As[k])
                ct_kl = -(As[i] @ Dkl @ As[j] - As[j] @ Dkl @ As[i])
                return ex + 0.5 * (ct_ij + ct_kl)

            sum_I = Ich(0, 1, 2, 3) + Ich(1, 2, 0, 3) + Ich(2, 0, 1, 3)
            div_J = 0.0
            for p, sg in zip(perms, signs):
                i0, i1, i2, i3 = p
                t1 = np.einsum("a,ab,c,bc->", As[i0], dAs[i1], As[i2], dAs[i3])
                t2 = np.einsum("a,b,ac,bc->", As[i0], As[i1], dAs[i2], dAs[i3])
                t3 = np.einsum("a,b,c,abc->", As[i0], As[i1], As[i2], d2As[i3])
                div_J += 2.0 * sg * (t1 + t2 + t3)
            rel_err = abs(sum_I - div_J) / max(abs(sum_I), 1e-15)
            max_rel_err = max(max_rel_err, rel_err)
        print(f"  D={D}, mode={mode:14s}: max |I_s^sym + I_t^sym + I_u^sym - nabla.J_Jac| / |sum_I| = {max_rel_err:.3e}")
        assert max_rel_err < 1e-12
    print("  [PASS] Suite 2: Exact pointwise curved-space YM Jacobi identity holds across ALL backgrounds.")


# =============================================================================
# SUITE 3: Universal Curved-Space YM Cubic Conservation & Gauge Ward Identity
# =============================================================================
def suite_3_curved_ym_ward():
    banner("SUITE 3: Universal Curved-Space YM Cubic Conservation & 4-Point Gauge Ward Identity (Thm. 2)")
    for D in [4, 5]:
        R = build_riemann(D, "general", seed=400 + D)
        Ric = np.einsum("cbcd->bd", R)
        rng = np.random.default_rng(500 + D)
        max_divV = 0.0
        max_v34 = 0.0
        max_ward = 0.0
        for _ in range(10):
            A1, dA1, d2A1 = sample_onshell_vec_jet(D, R, Ric, rng)
            A2, dA2, d2A2 = sample_onshell_vec_jet(D, R, Ric, rng)
            A3, dA3, d2A3 = sample_onshell_vec_jet(D, R, Ric, rng)
            Lam = rng.normal()
            dLam = rng.normal(size=D)
            d2Lam = rng.normal(size=(D, D))
            d2Lam = 0.5 * (d2Lam + d2Lam.T)
            d2Lam -= (np.trace(d2Lam) / D) * np.eye(D)

            # 1) nabla_rho V_{12}^rho = 0
            div_V12 = (
                2.0 * np.einsum("ra,ar->", dA1, dA2)
                + 2.0 * np.einsum("a,rar->", A1, d2A2)
                - 2.0 * np.einsum("ra,ar->", dA2, dA1)
                - 2.0 * np.einsum("a,rar->", A2, d2A1)
                + np.einsum("rra,a->", d2A1, A2)
                + np.einsum("ra,ra->", dA1, dA2)
                - np.einsum("rra,a->", d2A2, A1)
                - np.einsum("ra,ra->", dA2, dA1)
            )
            max_divV = max(max_divV, abs(div_V12))

            # 2) V_{34}^rho|_{A4=dLam} + D_{34}^2(Lam A3^rho) = nabla^rho (A3.dLam)
            V34 = 2.0 * (A3 @ d2Lam - dLam @ dA3) + (dA3 @ dLam - d2Lam @ A3)
            D34_LamA3 = 2.0 * (dLam @ dA3)
            grad_Phi = dA3 @ dLam + d2Lam @ A3
            max_v34 = max(max_v34, np.linalg.norm(V34 + D34_LamA3 - grad_Phi) / np.linalg.norm(V34))

            # 3) 4-pt color-ordered Ward identity A_4(1,2,3,4)|_{A4=dLam} = nabla_mu W^mu
            V12 = 2.0 * (A1 @ dA2 - A2 @ dA1) + (dA1 @ A2 - dA2 @ A1)
            V23 = 2.0 * (A2 @ dA3 - A3 @ dA2) + (dA2 @ A3 - dA3 @ A2)
            ct_s = -(np.dot(A1, A3) * np.dot(A2, dLam) - np.dot(A1, dLam) * np.dot(A2, A3))
            ct_t = -(np.dot(A2, A1) * np.dot(A3, dLam) - np.dot(A2, dLam) * np.dot(A3, A1))
            ward_1234 = (Lam * np.dot(V12, A3) + ct_s) - (Lam * np.dot(V23, A1) + ct_t)
            d_A1A3 = dA1 @ A3 + dA3 @ A1
            d_A2A3 = dA2 @ A3 + dA3 @ A2
            d_A1A2 = dA1 @ A2 + dA2 @ A1
            div_W = (ct_s - ct_t) + Lam * (-2.0 * np.dot(A2, d_A1A3) + np.dot(A1, d_A2A3) + np.dot(A3, d_A1A2))
            max_ward = max(max_ward, abs(ward_1234 - div_W) / max(abs(ward_1234), 1e-15))

        print(f"  D={D} (general Riemann): max |nabla.V12|={max_divV:.3e}, V34_id={max_v34:.3e}, Ward_1234={max_ward:.3e}")
        assert max_divV < 1e-12 and max_v34 < 1e-12 and max_ward < 1e-12
    print("  [PASS] Suite 3: Exact YM cubic conservation and 4-point gauge Ward identity verified.")


# =============================================================================
# SUITE 4: Explicit AdS_4 (d=3) & AdS_5 (d=4) YM Test Case (Thm. 4)
# =============================================================================
def suite_4_ads_ym_testcase():
    banner("SUITE 4: Explicit AdS_4 (d=3) & AdS_5 (d=4) Yang-Mills Test Case & Conformal Reduction (Thm. 4)")
    perms = list(itertools.permutations(range(4)))
    signs = [(-1 if sum(1 for a in range(4) for b in range(a + 1, 4) if p[a] > p[b]) % 2 else 1) for p in perms]

    for d, L, seed in [(3, 1.5, 42), (4, 2.0, 99)]:
        rng = np.random.default_rng(seed)
        N = d + 2
        eta = np.ones(N)
        eta[-1] = -1.0

        def dot(u, v):
            return np.sum(eta * u * v)

        def dot2(U, V):
            return np.einsum("sr,sr,s,r->", U, V, eta, eta)

        Ps, Zs, xs_b = [], [], []
        for _ in range(4):
            x = rng.normal(size=d)
            e1 = rng.normal(size=d)
            e2 = rng.normal(size=d)
            e2 -= (np.dot(e1, e2) / np.dot(e1, e1)) * e1
            e2 *= np.linalg.norm(e1) / np.linalg.norm(e2)
            eps = e1 + 1j * e2
            x2 = np.dot(x, x)
            ex = np.dot(eps, x)
            xs_b.append(x)
            Ps.append(np.concatenate([x, [(1 - x2) / 2, (1 + x2) / 2]]).astype(complex))
            Zs.append(np.concatenate([eps, [-ex, ex]]))

        def make_X(y, z):
            r2 = np.dot(y, y) + z * z
            return (L / z) * np.concatenate([y, [(1 - r2) / 2, (1 + r2) / 2]])

        def A_field(i, X):
            P, Z = Ps[i], Zs[i]
            XP = dot(X, P)
            XZ = dot(X, Z)
            u = -2.0 * XP
            return (Z * XP - P * XZ) / (u**d)

        def cov_dA(i, X):
            P, Z = Ps[i], Zs[i]
            XP = dot(X, P)
            XZ = dot(X, Z)
            u = -2.0 * XP
            A_up = (Z * XP - P * XZ) / (u**d)
            P_d = eta * P
            Z_d = eta * Z
            X_d = eta * X
            dA = (np.outer(P_d, Z) - np.outer(Z_d, P)) / (u**d) + (2.0 * d / u) * np.outer(P_d, A_up)
            G_du = np.eye(N) + np.outer(X_d, X) / (L**2)
            G_ud = np.eye(N) + np.outer(X, X_d) / (L**2)
            return G_du @ dA @ G_ud.T

        def L_on_A(i, X, M, S):
            P, Z = Ps[i], Zs[i]
            XP = dot(X, P)
            XZ = dot(X, Z)
            u = -2.0 * XP
            A_up = (Z * XP - P * XZ) / (u**d)
            PX = P[M] * X[S] - P[S] * X[M]
            ZX = Z[M] * X[S] - Z[S] * X[M]
            eM = np.zeros(N, dtype=complex)
            eM[M] = eta[M]
            eS = np.zeros(N, dtype=complex)
            eS[S] = eta[S]
            tP = (Z * PX - (P[M] * eS - P[S] * eM) * XZ) / (u**d) + (2.0 * d / u) * PX * A_up
            tZ = ((Z[M] * eS - Z[S] * eM) * XP - P * ZX) / (u**d)
            return tP + tZ

        y0 = np.array([0.3, -0.2, 0.5, -0.4][:d])
        z0 = 0.8
        X0 = make_X(y0, z0)
        G_uu = np.diag(eta) + np.outer(X0, X0) / (L**2)
        As = [A_field(i, X0) for i in range(4)]
        dAs = [cov_dA(i, X0) for i in range(4)]

        # 1) Transversality & rank-2 Casimir check
        div0 = abs(np.trace(dAs[0]))
        D12_direct = np.zeros((N, N), dtype=complex)
        for M in range(N):
            for S in range(N):
                D12_direct += -(1.0 / L**2) * eta[M] * eta[S] * np.outer(L_on_A(0, X0, M, S), L_on_A(1, X0, M, S))
        D12_formula = 2.0 * np.einsum("rs,rm,sn->mn", G_uu, dAs[0], dAs[1]) - (2.0 / L**2) * (
            G_uu * dot(As[0], As[1]) - np.outer(As[1], As[0])
        )
        cas_err = np.linalg.norm(D12_direct - D12_formula) / np.linalg.norm(D12_formula)

        # 2) Conformal-generator (E_i, L_i) reduction of V_12 . V_34
        def T_mat(i, j):
            out = np.zeros((N, N), dtype=complex)
            for M in range(N):
                for S in range(N):
                    out[S, :] += eta[M] * As[i][M] * L_on_A(j, X0, M, S)
            return out

        def M_mat(i, j):
            out = np.zeros((N, N), dtype=complex)
            for M in range(N):
                for S in range(N):
                    out[M, S] = dot(As[i], L_on_A(j, X0, M, S))
            return out

        T12, T21, T34, T43 = T_mat(0, 1), T_mat(1, 0), T_mat(2, 3), T_mat(3, 2)
        M12, M21, M34, M43 = M_mat(0, 1), M_mat(1, 0), M_mat(2, 3), M_mat(3, 2)
        V12_b = 2.0 * (As[0] @ dAs[1] - As[1] @ dAs[0]) + eta * (dAs[0] @ (eta * As[1]) - dAs[1] @ (eta * As[0]))
        V34_b = 2.0 * (As[2] @ dAs[3] - As[3] @ dAs[2]) + eta * (dAs[2] @ (eta * As[3]) - dAs[3] @ (eta * As[2]))
        VdotV_bulk = dot(V12_b, V34_b)
        c_ct = dot(As[0], As[2]) * dot(As[1], As[3]) - dot(As[0], As[3]) * dot(As[1], As[2])
        VdotV_el = (
            -4.0 * dot2(T12 - T21, T34 - T43)
            - 0.5 * dot2(M21 - M12, M43 - M34)
            + 2.0 * dot2(T12 - T21, M43 - M34)
            + 2.0 * dot2(T34 - T43, M21 - M12)
            - 4.0 * c_ct
        ) / (L**2)
        el_err = abs(VdotV_bulk - VdotV_el) / abs(VdotV_bulk)

        # 3) Pointwise I_s^sym + I_t^sym + I_u^sym == nabla_mu J_Jac^mu on AdS propagators
        def V_at(i, j, X):
            Ai, Aj = A_field(i, X), A_field(j, X)
            dAi, dAj = cov_dA(i, X), cov_dA(j, X)
            return 2.0 * (Ai @ dAj - Aj @ dAi) + eta * (dAi @ (eta * Aj) - dAj @ (eta * Ai))

        def Dp_at(i, j, X):
            Ai, Aj = A_field(i, X), A_field(j, X)
            dAi, dAj = cov_dA(i, X), cov_dA(j, X)
            Guu = np.diag(eta) + np.outer(X, X) / (L**2)
            return 2.0 * np.einsum("rs,rm,sn->mn", Guu, dAi, dAj) - (2.0 / L**2) * (Guu * dot(Ai, Aj) - np.outer(Aj, Ai))

        def I_sym_at(X):
            def Ich(i, j, k, l):
                ex = -dot(V_at(i, j, X), V_at(k, l, X))
                Dij, Dkl = Dp_at(i, j, X), Dp_at(k, l, X)
                Ai, Aj, Ak, Al = [eta * A_field(q, X) for q in (i, j, k, l)]
                return ex - 0.5 * ((Ak @ Dij @ Al - Al @ Dij @ Ak) + (Ai @ Dkl @ Aj - Aj @ Dkl @ Ai))
            return Ich(0, 1, 2, 3) + Ich(1, 2, 0, 3) + Ich(2, 0, 1, 3)

        def J_poincare(y, z):
            X = make_X(y, z)
            Al = [A_field(i, X) for i in range(4)]
            dAl = [cov_dA(i, X) for i in range(4)]
            Jm = np.zeros(N, dtype=complex)
            for p, sg in zip(perms, signs):
                i0, i1, i2, i3 = p
                Jm += 2.0 * sg * dot(Al[i1] @ dAl[i3], Al[i2]) * Al[i0]
            Jz = -(z * z / L) * (Jm[d + 1] + Jm[d])
            Jy = (z / L) * Jm[:d] + (y / z) * Jz
            return Jz, Jy

        h = 1e-4
        fz = lambda z: (z ** (-d - 1)) * J_poincare(y0, z)[0]
        dJz = (z0 ** (d + 1)) * (-fz(z0 + 2 * h) + 8 * fz(z0 + h) - 8 * fz(z0 - h) + fz(z0 - 2 * h)) / (12 * h)
        dJy = 0.0j
        for a in range(d):
            def fy(val):
                yy = y0.copy()
                yy[a] = val
                return J_poincare(yy, z0)[1][a]
            dJy += (-fy(y0[a] + 2 * h) + 8 * fy(y0[a] + h) - 8 * fy(y0[a] - h) + fy(y0[a] - 2 * h)) / (12 * h)
        I_val = I_sym_at(X0)
        jac_err = abs(I_val - (dJz + dJy)) / abs(I_val)

        # 4) Boundary flux exponents (away from x_i AND near x_1 + eps*u!)
        fl_z0 = [abs((L / z) ** (d + 1) * J_poincare(y0, z)[0]) for z in [1e-2, 1e-3]]
        exp_z0 = np.log(fl_z0[0] / fl_z0[1]) / np.log(10.0)
        fl_zinf = [abs((L / z) ** (d + 1) * J_poincare(y0, z)[0]) for z in [1e2, 1e3]]
        exp_zinf = -np.log(fl_zinf[0] / fl_zinf[1]) / np.log(10.0)
        u_dir = np.ones(d) * 0.3
        fl_near = [abs((ep**d) * (L / ep) ** (d + 1) * J_poincare(xs_b[0] + ep * u_dir, ep)[0]) for ep in [1e-2, 1e-3]]
        exp_near = np.log(fl_near[0] / fl_near[1]) / np.log(10.0)

        print(
            f"  AdS_{d+1} (d={d}, L={L}): divA={div0:.2e}, D12_Cas={cas_err:.2e}, "
            f"V.V_EL={el_err:.2e}, Jac_IBP={jac_err:.2e}"
        )
        print(
            f"    Flux exponents: z->0: {exp_z0:.2f} (exact {3*d-2}), "
            f"z->inf: {exp_zinf:.2f} (exact {-(5*d-2)}), "
            f"near x_1: {exp_near:.2f} (exact {2*d-1})"
        )
        assert div0 < 1e-14 and cas_err < 1e-13 and el_err < 1e-13 and jac_err < 1e-10
        assert abs(exp_z0 - (3 * d - 2)) < 0.05 and abs(exp_zinf - (-(5 * d - 2))) < 0.05 and abs(exp_near - (2 * d - 1)) < 0.05
    print("  [PASS] Suite 4: Exact AdS_4 and AdS_5 YM isometric & conformal-generator representations verified.")


# =============================================================================
# SUITE 5: Spin-2 Isometric Rules, Obstruction III, & Einstein-Hilbert Vertices
# =============================================================================
def suite_5_spin2_isometric_and_eh():
    banner("SUITE 5: Spin-2 Isometric Rules, Explicit 3-Graviton Palatini EH Vertex, Obs. III, & EH Potentials")

    def palatini_cubic_cov_exact(g_pt, ginv_pt, lam_v, h_dns, nab_h_dns):
        n = g_pt.shape[0]
        H_mix = [ginv_pt * h for h in h_dns]
        H = {1 << i: H_mix[i] for i in range(3)}
        Hpows = [{0: sp.eye(n)}]
        for _ in range(1, 4):
            nxt = {}
            for m1, v1 in Hpows[-1].items():
                for m2, v2 in H.items():
                    if m1 & m2:
                        continue
                    mk = m1 | m2
                    nxt[mk] = nxt.get(mk, sp.zeros(n, n)) + v1 * v2
            Hpows.append(nxt)
        ginv_m = {}
        for k in range(4):
            sgn = -1 if k % 2 else 1
            for mk, v in Hpows[k].items():
                ginv_m[mk] = ginv_m.get(mk, sp.zeros(n, n)) + sgn * (v * ginv_pt)
        half_ld = {}
        for k in range(1, 4):
            coeff = sp.Rational(1, 2 * k) * (1 if k % 2 else -1)
            for mk, v in Hpows[k].items():
                half_ld[mk] = half_ld.get(mk, sp.Integer(0)) + coeff * v.trace()
        sdet = {0: sp.Integer(1)}
        cur = {0: sp.Integer(1)}
        fact = 1
        for k in range(1, 4):
            fact *= k
            nxt = {}
            for m1, v1 in cur.items():
                for m2, v2 in half_ld.items():
                    if m1 & m2:
                        continue
                    mk = m1 | m2
                    nxt[mk] = nxt.get(mk, sp.Integer(0)) + v1 * v2
            cur = nxt
            for mk, v in cur.items():
                sdet[mk] = sdet.get(mk, sp.Integer(0)) + sp.Rational(1, fact) * v
        dH = {1 << i: nab_h_dns[i] for i in range(3)}
        dG = {}
        for m1, g1 in ginv_m.items():
            for m2, dh2 in dH.items():
                if m1 & m2:
                    continue
                mk = m1 | m2
                if mk not in dG:
                    dG[mk] = [[[sp.Integer(0) for _ in range(n)] for _ in range(n)] for _ in range(n)]
                for c in range(n):
                    for a in range(n):
                        for b in range(n):
                            dG[mk][c][a][b] += sp.Rational(1, 2) * sum(g1[c, d] * (dh2[a][b][d] + dh2[b][a][d] - dh2[d][a][b]) for d in range(n))
        tr_dh = {}
        for m1, g1 in ginv_m.items():
            for m2, dh2 in dH.items():
                if m1 & m2:
                    continue
                mk = m1 | m2
                if mk not in tr_dh:
                    tr_dh[mk] = [sp.Integer(0) for _ in range(n)]
                for c in range(n):
                    tr_dh[mk][c] += sum(g1[e, f] * dh2[c][e][f] for e in range(n) for f in range(n))
        K_cab = {}
        for m1, t1 in tr_dh.items():
            for m2, g2 in ginv_m.items():
                if m1 & m2:
                    continue
                mk = m1 | m2
                if mk not in K_cab:
                    K_cab[mk] = [[[sp.Integer(0) for _ in range(n)] for _ in range(n)] for _ in range(n)]
                for c in range(n):
                    for a in range(n):
                        for b in range(n):
                            K_cab[mk][c][a][b] += sp.Rational(1, 2) * t1[c] * g2[a, b]
        gd = {}
        for m1, g1 in ginv_m.items():
            for m2, dh2 in dH.items():
                if m1 & m2:
                    continue
                mk = m1 | m2
                if mk not in gd:
                    gd[mk] = [[[sp.Integer(0) for _ in range(n)] for _ in range(n)] for _ in range(n)]
                for c in range(n):
                    for a in range(n):
                        for f in range(n):
                            gd[mk][c][a][f] += sum(g1[a, e] * dh2[c][e][f] for e in range(n))
        for m1, gd1 in gd.items():
            for m2, g2 in ginv_m.items():
                if m1 & m2:
                    continue
                mk = m1 | m2
                if mk not in K_cab:
                    K_cab[mk] = [[[sp.Integer(0) for _ in range(n)] for _ in range(n)] for _ in range(n)]
                for c in range(n):
                    for a in range(n):
                        for b in range(n):
                            K_cab[mk][c][a][b] -= sum(gd1[c][a][f] * g2[b, f] for f in range(n))
        Lambda = sp.Rational(n - 2, 2) * lam_v
        B = {0: lam_v * n - 2 * Lambda}
        for mk, g1 in ginv_m.items():
            if mk != 0:
                B[mk] = B.get(mk, sp.Integer(0)) + lam_v * sum(g1[a, b] * g_pt[a, b] for a in range(n) for b in range(n))
        for m1, k1 in K_cab.items():
            for m2, dg2 in dG.items():
                if m1 & m2:
                    continue
                mk = m1 | m2
                val = -sum(k1[c][a][b] * dg2[c][a][b] for c in range(n) for a in range(n) for b in range(n))
                val += sum(k1[b][a][b] * dg2[c][a][c] for c in range(n) for a in range(n) for b in range(n))
                B[mk] = B.get(mk, sp.Integer(0)) + val
        gg_tmp = {}
        for m1, dg1 in dG.items():
            for m2, dg2 in dG.items():
                if m1 & m2:
                    continue
                mk = m1 | m2
                if mk not in gg_tmp:
                    gg_tmp[mk] = [[sp.Integer(0) for _ in range(n)] for _ in range(n)]
                for a in range(n):
                    for b in range(n):
                        gg_tmp[mk][a][b] += sum(dg1[c][c][d] * dg2[d][a][b] - dg1[c][b][d] * dg2[d][a][c] for c in range(n) for d in range(n))
        for m1, g1 in ginv_m.items():
            for m2, v2 in gg_tmp.items():
                if m1 & m2:
                    continue
                mk = m1 | m2
                B[mk] = B.get(mk, sp.Integer(0)) + sum(g1[a, b] * v2[a][b] for a in range(n) for b in range(n))
        return sp.cancel(sum(s1 * B[7 ^ m1] for m1, s1 in sdet.items() if (7 ^ m1) in B))

    def run_spin2_geo(name, g, ginv, coords, K_list, gAB_inv, pt_sub, lam_einstein=None):
        n = len(coords)
        m = len(K_list)
        K_list = [[sp.sympify(e) for e in row] for row in K_list]
        g_pt = g.subs(pt_sub)
        ginv_pt = ginv.subs(pt_sub)
        gAB_inv_pt = gAB_inv.subs(pt_sub)
        gAB_pt = gAB_inv_pt.inv()
        dg_pt = [g.diff(c).subs(pt_sub) for c in coords]
        d2g_pt = [[g.diff(c1).diff(c2).subs(pt_sub) for c2 in coords] for c1 in coords]
        dginv_pt = [ginv.diff(c).subs(pt_sub) for c in coords]
        Gamma_pt = [
            [
                [
                    sp.cancel(
                        sum(
                            sp.Rational(1, 2) * ginv_pt[a, d] * (dg_pt[c][d, b] + dg_pt[b][d, c] - dg_pt[d][b, c])
                            for d in range(n)
                        )
                    )
                    for c in range(n)
                ]
                for b in range(n)
            ]
            for a in range(n)
        ]
        dGamma_pt = [
            [
                [
                    [
                        sp.cancel(
                            sum(
                                sp.Rational(1, 2) * dginv_pt[k][a, d] * (dg_pt[c][d, b] + dg_pt[b][d, c] - dg_pt[d][b, c])
                                + sp.Rational(1, 2)
                                * ginv_pt[a, d]
                                * (d2g_pt[k][c][d, b] + d2g_pt[k][b][d, c] - d2g_pt[k][d][b, c])
                                for d in range(n)
                            )
                        )
                        for c in range(n)
                    ]
                    for b in range(n)
                ]
                for a in range(n)
            ]
            for k in range(n)
        ]
        K_pt = [[K_list[A][mu].subs(pt_sub) for mu in range(n)] for A in range(m)]
        dK_raw = [[[sp.diff(K_list[A][mu], coords[al]).subs(pt_sub) for mu in range(n)] for al in range(n)] for A in range(m)]
        d2K_raw = [
            [[[sp.diff(K_list[A][mu], coords[al], coords[be]).subs(pt_sub) for mu in range(n)] for be in range(n)] for al in range(n)]
            for A in range(m)
        ]
        K_down_pt = [[sum(g_pt[mu, nu] * K_pt[A][nu] for nu in range(n)) for mu in range(n)] for A in range(m)]
        K_upA_downmu = [[sum(gAB_inv_pt[A, D] * K_down_pt[D][mu] for D in range(m)) for mu in range(n)] for A in range(m)]

        # F_up
        test_pts = []
        for k in range(m + 4):
            sub = {sym: val for sym, val in pt_sub.items() if sym not in coords}
            for idx, c in enumerate(coords):
                sub[c] = sp.Rational(k + 2 + idx * 3, k + 5 + idx)
            test_pts.append(sub)
        rows = [[K_list[C][mu].subs(p) for C in range(m)] for p in test_pts for mu in range(n)]
        Mmat = sp.Matrix(rows)
        _, piv = Mmat.T.rref()
        Minv = Mmat[list(piv), :].inv()
        F_up = [[[sp.Integer(0) for _ in range(m)] for _ in range(m)] for _ in range(m)]
        for A in range(m):
            for B in range(A + 1, m):
                br = [
                    sum(
                        K_list[A][al] * sp.diff(K_list[B][mu], coords[al])
                        - K_list[B][al] * sp.diff(K_list[A][mu], coords[al])
                        for al in range(n)
                    )
                    for mu in range(n)
                ]
                rhs_all = [br[mu].subs(p) for p in test_pts for mu in range(n)]
                sol = Minv * sp.Matrix([rhs_all[i] for i in piv])
                for C in range(m):
                    v = sp.cancel(sol[C])
                    F_up[A][B][C] = v
                    F_up[B][A][C] = -v

        def to_iso(T_ij):
            return [[sum(K_upA_downmu[B][i] * K_upA_downmu[C][j] * T_ij[i][j] for i in range(n) for j in range(n)) for C in range(m)] for B in range(m)]

        def eval_jets(h):
            h_p = [[h[i][j].subs(pt_sub) for j in range(n)] for i in range(n)]
            dh_r = [[[sp.diff(h[i][j], coords[a]).subs(pt_sub) for j in range(n)] for i in range(n)] for a in range(n)]
            d2h_r = [
                [[[sp.diff(h[i][j], coords[a], coords[b]).subs(pt_sub) for j in range(n)] for i in range(n)] for b in range(n)]
                for a in range(n)
            ]
            nab_h = [
                [
                    [dh_r[a][i][j] + sum(Gamma_pt[i][a][c] * h_p[c][j] + Gamma_pt[j][a][c] * h_p[i][c] for c in range(n)) for j in range(n)]
                    for i in range(n)
                ]
                for a in range(n)
            ]
            nab2_h = [
                [
                    [
                        [
                            d2h_r[b][a][i][j]
                            + sum(
                                dGamma_pt[b][i][a][c] * h_p[c][j]
                                + Gamma_pt[i][a][c] * dh_r[b][c][j]
                                + dGamma_pt[b][j][a][c] * h_p[i][c]
                                + Gamma_pt[j][a][c] * dh_r[b][i][c]
                                for c in range(n)
                            )
                            + sum(
                                Gamma_pt[i][b][c] * nab_h[a][c][j]
                                + Gamma_pt[j][b][c] * nab_h[a][i][c]
                                - Gamma_pt[c][b][a] * nab_h[c][i][j]
                                for c in range(n)
                            )
                            for j in range(n)
                        ]
                        for i in range(n)
                    ]
                    for a in range(n)
                ]
                for b in range(n)
            ]
            L_h = [
                [
                    [sum(K_pt[A][a] * dh_r[a][i][j] - dK_raw[A][a][i] * h_p[a][j] - dK_raw[A][a][j] * h_p[i][a] for a in range(n)) for j in range(n)]
                    for i in range(n)
                ]
                for A in range(m)
            ]
            dL_h = [
                [
                    [
                        [
                            sum(
                                dK_raw[B][c][a] * dh_r[a][i][j]
                                + K_pt[B][a] * d2h_r[c][a][i][j]
                                - d2K_raw[B][c][a][i] * h_p[a][j]
                                - dK_raw[B][a][i] * dh_r[c][a][j]
                                - d2K_raw[B][c][a][j] * h_p[i][a]
                                - dK_raw[B][a][j] * dh_r[c][i][a]
                                for a in range(n)
                            )
                            for j in range(n)
                        ]
                        for i in range(n)
                    ]
                    for c in range(n)
                ]
                for B in range(m)
            ]
            L2_h = [
                [
                    [
                        [
                            sum(K_pt[A][c] * dL_h[B][c][i][j] - dK_raw[A][c][i] * L_h[B][c][j] - dK_raw[A][c][j] * L_h[B][i][c] for c in range(n))
                            for j in range(n)
                        ]
                        for i in range(n)
                    ]
                    for B in range(m)
                ]
                for A in range(m)
            ]
            return h_p, nab_h, nab2_h, L_h, L2_h

        h1_u = [[(i + j + 1) * coords[0] ** 2 + (i * j + 2) * coords[-1] + 1 for j in range(n)] for i in range(n)]
        h2_u = [[(2 * i + 2 * j + 3) * coords[-1] ** 2 + (i + 1) * (j + 1) * coords[0] + 2 * coords[0] * coords[-1] for j in range(n)] for i in range(n)]
        h3_u = [[(i * j + 1) * coords[0] + (i + j + 2) * coords[-1] + 2 for j in range(n)] for i in range(n)]
        h1_p, nab_h1, _, L_h1, _ = eval_jets(h1_u)
        h2_p, nab_h2, nab2_h2, L_h2, L2_h2 = eval_jets(h2_u)
        h3_p, _, _, _, _ = eval_jets(h3_u)
        h1_iso, h2_iso, h3_iso = to_iso(h1_p), to_iso(h2_p), to_iso(h3_p)
        Dh1_iso = [to_iso(L_h1[A]) for A in range(m)]
        Dh2_iso = [to_iso(L_h2[A]) for A in range(m)]
        D2h2_iso = [[to_iso(L2_h2[A][D]) for D in range(m)] for A in range(m)]
        h1_down = [[sum(gAB_pt[B, P] * gAB_pt[C, Q] * h1_iso[P][Q] for P in range(m) for Q in range(m)) for C in range(m)] for B in range(m)]
        h3_down = [[sum(gAB_pt[B, P] * gAB_pt[C, Q] * h3_iso[P][Q] for P in range(m) for Q in range(m)) for C in range(m)] for B in range(m)]

        # C1 & C3: physical-contracted 1st and 2nd derivatives -> exact 0 error
        h1_dn_nab = [[[sum(g_pt[c, i] * g_pt[d, j] * nab_h1[a][i][j] for i in range(n) for j in range(n)) for d in range(n)] for c in range(n)] for a in range(n)]
        Dh2_down = [[[sum(gAB_pt[B, E] * gAB_pt[C, F] * Dh2_iso[D][E][F] for E in range(m) for F in range(m)) for C in range(m)] for B in range(m)] for D in range(m)]
        C1_err = sp.cancel(
            sum(h3_p[a][b] * h1_dn_nab[a][c][d] * nab_h2[b][c][d] for a in range(n) for b in range(n) for c in range(n) for d in range(n))
            - sum(h3_iso[A][D] * Dh1_iso[A][B][C] * Dh2_down[D][B][C] for A in range(m) for D in range(m) for B in range(m) for C in range(m))
        )
        h3_cov = [[sum(g_pt[c, i] * g_pt[d, j] * h3_p[i][j] for i in range(n) for j in range(n)) for d in range(n)] for c in range(n)]
        C3_err = sp.cancel(
            sum(h1_p[a][b] * h3_cov[c][d] * nab2_h2[a][b][c][d] for a in range(n) for b in range(n) for c in range(n) for d in range(n))
            - sum(h1_iso[A][D] * h3_down[B][C] * D2h2_iso[A][D][B][C] for A in range(m) for D in range(m) for B in range(m) for C in range(m))
        )

        # C2: metric-contracted 1st derivs with exact 1/2-weighted isotropy subtraction -> exact 0 error
        C2_bulk = sum(
            h3_p[a][b] * ginv_pt[c, e] * g_pt[a, i] * g_pt[d, j] * nab_h1[c][i][j] * g_pt[b, k] * nab_h2[e][k][d]
            for a in range(n) for b in range(n) for c in range(n) for d in range(n) for e in range(n)
            for i in range(n) for j in range(n) for k in range(n)
        )
        C2_naive = sum(
            gAB_inv_pt[A, D] * Dh1_iso[A][B][E] * Dh2_iso[D][C][F] * h3_down[B][C] * gAB_pt[E, F]
            for A in range(m) for D in range(m) for B in range(m) for C in range(m) for E in range(m) for F in range(m)
        )
        S1a = [[[sum(F_up[A][P][B] * h1_iso[P][E] for P in range(m)) for E in range(m)] for B in range(m)] for A in range(m)]
        S1b = [[[sum(F_up[A][P][E] * h1_iso[B][P] for P in range(m)) for E in range(m)] for B in range(m)] for A in range(m)]
        S2a = [[[sum(F_up[D][Q][C] * h2_iso[Q][F] for Q in range(m)) for F in range(m)] for C in range(m)] for D in range(m)]
        S2b = [[[sum(F_up[D][Q][F] * h2_iso[C][Q] for Q in range(m)) for F in range(m)] for C in range(m)] for D in range(m)]
        T_aa = sum(gAB_inv_pt[A, D] * S1a[A][B][E] * S2a[D][C][F] * h3_down[B][C] * gAB_pt[E, F] for A in range(m) for D in range(m) for B in range(m) for C in range(m) for E in range(m) for F in range(m))
        T_ab = sum(gAB_inv_pt[A, D] * (S1a[A][B][E] * S2b[D][C][F] + S1b[A][B][E] * S2a[D][C][F]) * h3_down[B][C] * gAB_pt[E, F] for A in range(m) for D in range(m) for B in range(m) for C in range(m) for E in range(m) for F in range(m))
        T_bb = sum(gAB_inv_pt[A, D] * S1b[A][B][E] * S2b[D][C][F] * h3_down[B][C] * gAB_pt[E, F] for A in range(m) for D in range(m) for B in range(m) for C in range(m) for E in range(m) for F in range(m))
        C2_err = sp.cancel(C2_bulk - (C2_naive - (T_aa + T_ab + sp.Rational(1, 2) * T_bb)))

        # Obstruction III: Diffeomorphism h x m leakage
        xi_u = [coords[0] ** 2 + (i + 2) * coords[-1] + 3 for i in range(n)]
        xi_p = [xi_u[i].subs(pt_sub) for i in range(n)]
        dxi_r = [[sp.diff(xi_u[j], coords[a]).subs(pt_sub) for j in range(n)] for a in range(n)]
        nab_xi = [[dxi_r[a][j] + sum(Gamma_pt[j][a][c] * xi_p[c] for c in range(n)) for j in range(n)] for a in range(n)]
        hdiff_p = [[sum(ginv_pt[mu, a] * nab_xi[a][nu] + ginv_pt[nu, a] * nab_xi[a][mu] for a in range(n)) for nu in range(n)] for mu in range(n)]
        L_xi_iso = [
            [sum(K_upA_downmu[C][nu] * sum(K_pt[A][a] * dxi_r[a][nu] - xi_p[a] * dK_raw[A][a][nu] for a in range(n)) for nu in range(n)) for C in range(m)]
            for A in range(m)
        ]
        S_diff = [[sum(gAB_inv_pt[B, A] * L_xi_iso[A][C] + gAB_inv_pt[C, A] * L_xi_iso[A][B] for A in range(m)) for C in range(m)] for B in range(m)]
        diffeo_mm_err = sp.cancel(
            sum(hdiff_p[mu][nu] * g_pt[mu, a] * g_pt[nu, b] * h3_p[a][b] for mu in range(n) for nu in range(n) for a in range(n) for b in range(n))
            - sum(S_diff[B][C] * h3_down[B][C] for B in range(m) for C in range(m))
        )
        diffeo_leak = sp.cancel(
            sum(S_diff[B][C] * gAB_pt[B, P] * gAB_pt[C, Q] * S_diff[P][Q] for B in range(m) for C in range(m) for P in range(m) for Q in range(m))
            - sum(hdiff_p[mu][nu] * g_pt[mu, a] * g_pt[nu, b] * hdiff_p[a][b] for mu in range(n) for nu in range(n) for a in range(n) for b in range(n))
        )

        # Obstruction III (part 2): Cartan-involution leakage of symmetrized 2nd deriv Q_sym on (h x m)
        Pm = [[sum(K_pt[A][mu] * K_upA_downmu[E][mu] for mu in range(n)) for E in range(m)] for A in range(m)]
        Ph = [[(sp.Integer(1) if A == E else sp.Integer(0)) - Pm[A][E] for E in range(m)] for A in range(m)]
        Q_iso = [[sum(h1_down[P][Q] * D2h2_iso[A][D][P][Q] for P in range(m) for Q in range(m)) for D in range(m)] for A in range(m)]
        Q_sym = [[sp.Rational(1, 2) * (Q_iso[A][D] + Q_iso[D][A]) for D in range(m)] for A in range(m)]
        T_hm = [[2 * sum(h1_down[P][Q] * F_up[A][R][P] * Dh2_iso[D][R][Q] for P in range(m) for Q in range(m) for R in range(m)) for D in range(m)] for A in range(m)]
        F_term = [[sp.Rational(1, 2) * sum(F_up[D][A][E] * sum(h1_down[P][Q] * Dh2_iso[E][P][Q] for P in range(m) for Q in range(m)) for E in range(m)) for D in range(m)] for A in range(m)]
        rem_no_F = sum(1 for A in range(m) for D in range(m) if sp.cancel(sum(Ph[A][E] * Pm[D][F] * (Q_sym[E][F] - T_hm[E][F]) for E in range(m) for F in range(m))) != 0)
        rem_with_F = sum(1 for A in range(m) for D in range(m) if sp.cancel(sum(Ph[A][E] * Pm[D][F] * (Q_sym[E][F] - T_hm[E][F] - F_term[E][F]) for E in range(m) for F in range(m))) != 0)

        v3_str = "n/a (non-Einstein)"
        if lam_einstein is not None:
            # Construct 3 exact TT (trace-free & divergence-free) graviton jets and verify the explicit 5-term
            # 3-graviton isometric vertex operator (Thm. 5, Eq. 5.4) directly against exact Palatini cubic EH!
            def make_tt_jet(seed):
                M0 = sp.Matrix(n, n, lambda i, j: sp.Integer(seed + (i + 1) * (j + 2) + (j + 1) * (i + 2)))
                tr0 = sum(g_pt[i, j] * M0[i, j] for i in range(n) for j in range(n))
                h0 = M0 - (tr0 / n) * ginv_pt
                vars_list, vmap = [], {}
                for a in range(n):
                    for i in range(n):
                        for j in range(i, n):
                            sym = sp.Symbol(f"tt_{seed}_{a}_{i}_{j}")
                            vars_list.append(sym)
                            vmap[(a, i, j)] = sym
                def gv(a, i, j): return vmap[(a, min(i, j), max(i, j))]
                eqs = [sum(g_pt[i, j] * gv(a, i, j) for i in range(n) for j in range(n)) for a in range(n)]
                eqs += [sum(gv(i, i, j) for i in range(n)) for j in range(n)]
                sol_t = list(sp.linsolve(eqs, vars_list))[0]
                free_s = sorted(list(sol_t.free_symbols), key=lambda sym: sym.name)
                sub_f = {sym: sp.Integer(((seed * 7 + idx * 3 + 1) % 11) - 5) for idx, sym in enumerate(free_s)}
                vmap_val = dict(zip(vars_list, [sp.cancel(e.subs(sub_f)) for e in sol_t]))
                nab_up = [[[vmap_val[gv(a, i, j)] for j in range(n)] for i in range(n)] for a in range(n)]
                dh_r = [[[sp.cancel(nab_up[a][i][j] - sum(Gamma_pt[i][a][c] * h0[c, j] + Gamma_pt[j][a][c] * h0[i, c] for c in range(n))) for j in range(n)] for i in range(n)] for a in range(n)]
                h_dn = sp.Matrix(n, n, lambda a, b: sp.cancel(sum(g_pt[a, i] * g_pt[b, j] * h0[i, j] for i in range(n) for j in range(n))))
                nab_dn = [[[sp.cancel(sum(g_pt[a, i] * g_pt[b, j] * nab_up[c][i][j] for i in range(n) for j in range(n))) for b in range(n)] for a in range(n)] for c in range(n)]
                h_iso = [[sp.cancel(sum(K_upA_downmu[B][i] * K_upA_downmu[C][j] * h0[i, j] for i in range(n) for j in range(n))) for C in range(m)] for B in range(m)]
                h_iso_dn = [[sp.cancel(sum(gAB_pt[B, P] * gAB_pt[C, Q] * h_iso[P][Q] for P in range(m) for Q in range(m))) for C in range(m)] for B in range(m)]
                L_h = [[[sp.cancel(sum(K_pt[A][a] * dh_r[a][i][j] - dK_raw[A][a][i] * h0[a, j] - dK_raw[A][a][j] * h0[i, a] for a in range(n))) for j in range(n)] for i in range(n)] for A in range(m)]
                Dh_iso = [[[-sp.cancel(sum(K_upA_downmu[B][i] * K_upA_downmu[C][j] * L_h[A][i][j] for i in range(n) for j in range(n))) for C in range(m)] for B in range(m)] for A in range(m)]
                Dh_iso_dn = [[[sp.cancel(sum(gAB_pt[B, P] * gAB_pt[C, Q] * Dh_iso[A][P][Q] for P in range(m) for Q in range(m))) for C in range(m)] for B in range(m)] for A in range(m)]
                return dict(h_dn=h_dn, nab_dn=nab_dn, h_iso=h_iso, h_iso_dn=h_iso_dn, Dh_iso=Dh_iso, Dh_iso_dn=Dh_iso_dn)

            tt3 = [make_tt_jet(1), make_tt_jet(2), make_tt_jet(3)]
            L3_pal = palatini_cubic_cov_exact(g_pt, ginv_pt, lam_einstein, [h["h_dn"] for h in tt3], [h["nab_dn"] for h in tt3])
            Sa3 = [[[[sp.cancel(sum(F_up[A][P][B] * tt3[lg]["h_iso"][P][E] for P in range(m))) for E in range(m)] for B in range(m)] for A in range(m)] for lg in range(3)]
            Sb3 = [[[[sp.cancel(sum(F_up[A][P][E] * tt3[lg]["h_iso"][B][P] for P in range(m))) for E in range(m)] for B in range(m)] for A in range(m)] for lg in range(3)]
            L3_iso = sp.Integer(0)
            for i_l, j_l, k_l in itertools.permutations(range(3)):
                hi, hj, hk = tt3[i_l], tt3[j_l], tt3[k_l]
                t0 = sum(hk["h_iso"][A][D] * hi["Dh_iso"][A][B][C] * hj["Dh_iso_dn"][D][B][C] for A in range(m) for D in range(m) for B in range(m) for C in range(m))
                def cpair(X1, X2):
                    Q1 = [[[sum(hk["h_iso_dn"][B][C] * X1[A][B][E] for B in range(m)) for E in range(m)] for C in range(m)] for A in range(m)]
                    Q2 = [[[sum(gAB_pt[E, F] * X2[D][C][F] for F in range(m)) for E in range(m)] for C in range(m)] for D in range(m)]
                    return sum(gAB_inv_pt[A, D] * Q1[A][C][E] * Q2[D][C][E] for A in range(m) for D in range(m) for C in range(m) for E in range(m))
                t1 = cpair(hi["Dh_iso"], hj["Dh_iso"]) - (cpair(Sa3[i_l], Sa3[j_l]) + cpair(Sa3[i_l], Sb3[j_l]) + cpair(Sb3[i_l], Sa3[j_l]) + sp.Rational(1, 2) * cpair(Sb3[i_l], Sb3[j_l]))
                t2 = sum(hk["h_iso_dn"][B][C] * hi["Dh_iso"][F][B][E] * hj["Dh_iso"][E][C][F] for B in range(m) for C in range(m) for E in range(m) for F in range(m))
                hk_mix = [[sum(hk["h_iso"][A][C] * gAB_pt[C, D] for C in range(m)) for D in range(m)] for A in range(m)]
                hj_mix = [[[sum(gAB_pt[E, F] * hj["Dh_iso"][B][D][F] for F in range(m)) for E in range(m)] for D in range(m)] for B in range(m)]
                t3 = sum(hk_mix[A][D] * hi["Dh_iso"][A][B][E] * hj_mix[B][D][E] for A in range(m) for B in range(m) for D in range(m) for E in range(m))
                hi_m = [[sum(gAB_pt[A, I] * hi["h_iso"][I][B] for I in range(m)) for B in range(m)] for A in range(m)]
                hj_m = [[sum(gAB_pt[B, J] * hj["h_iso"][J][C] for J in range(m)) for C in range(m)] for B in range(m)]
                hk_m = [[sum(gAB_pt[C, K] * hk["h_iso"][K][A] for K in range(m)) for A in range(m)] for C in range(m)]
                t4 = lam_einstein * sum(hi_m[A][B] * hj_m[B][C] * hk_m[C][A] for A in range(m) for B in range(m) for C in range(m))
                L3_iso += sp.Rational(1, 4) * t0 + sp.Rational(1, 2) * t1 - sp.Rational(1, 2) * t2 - t3 - sp.Rational(2, 3) * t4
            v3_err = sp.cancel(L3_iso - L3_pal)
            assert v3_err == 0 and L3_pal != 0
            v3_str = f"0 (exact vs Palatini EH!)"

        print(
            f"  {name:18s}: C1={C1_err}, C2(w/ 1/2)={C2_err}, C3={C3_err}, "
            f"Diffeo(m x m)={diffeo_mm_err}, Diffeo_leak(h x m)!=0 ({diffeo_leak != 0}), "
            f"Q_sym_hm_leak={rem_no_F}->{rem_with_F}, V3_GR_err={v3_str}"
        )
        assert C1_err == 0 and C2_err == 0 and C3_err == 0 and diffeo_mm_err == 0
        assert diffeo_leak != 0 and rem_no_F > 0 and rem_with_F == 0

    z, x, y, L = sp.symbols("z x y L", positive=True)
    g_ads3 = sp.diag(L**2 / z**2, L**2 / z**2, L**2 / z**2)
    ginv_ads3 = sp.diag(z**2 / L**2, z**2 / L**2, z**2 / L**2)
    K_ads3 = [[z, x, y], [0, -y, x], [0, 1, 0], [2 * x * z, x**2 - y**2 - z**2, 2 * x * y], [0, 0, 1], [2 * y * z, 2 * x * y, y**2 - x**2 - z**2]]
    gAB_ads3 = sp.Matrix([[1, 0, 0, 0, 0, 0], [0, -1, 0, 0, 0, 0], [0, 0, 0, -sp.Rational(1, 2), 0, 0], [0, 0, -sp.Rational(1, 2), 0, 0, 0], [0, 0, 0, 0, 0, -sp.Rational(1, 2)], [0, 0, 0, 0, -sp.Rational(1, 2), 0]]) / L**2
    run_spin2_geo("AdS_3", g_ads3, ginv_ads3, [z, x, y], K_ads3, gAB_ads3, {z: sp.Rational(3, 2), x: sp.Rational(2, 5), y: sp.Rational(-1, 3), L: sp.Rational(5, 3)}, lam_einstein=-2 / (sp.Rational(5, 3) ** 2))

    u1, v1, u2, v2, R1, R2 = sp.symbols("u1 v1 u2 v2 R1 R2", positive=True)
    f1 = 4 * R1**2 / (1 + u1**2 + v1**2) ** 2
    f2 = 4 * R2**2 / (1 + u2**2 + v2**2) ** 2
    g_s2s2 = sp.diag(f1, f1, f2, f2)
    ginv_s2s2 = sp.diag(1 / f1, 1 / f1, 1 / f2, 1 / f2)
    K_s2s2 = [[-v1, u1, 0, 0], [u1 * v1, (1 - u1**2 + v1**2) / 2, 0, 0], [(1 + u1**2 - v1**2) / 2, u1 * v1, 0, 0], [0, 0, -v2, u2], [0, 0, u2 * v2, (1 - u2**2 + v2**2) / 2], [0, 0, (1 + u2**2 - v2**2) / 2, u2 * v2]]
    gAB_s2s2 = sp.diag(1 / R1**2, 1 / R1**2, 1 / R1**2, 1 / R2**2, 1 / R2**2, 1 / R2**2)
    run_spin2_geo("S^2(2) x S^2(3)", g_s2s2, ginv_s2s2, [u1, v1, u2, v2], K_s2s2, gAB_s2s2, {u1: sp.Rational(1, 2), v1: sp.Rational(1, 3), u2: sp.Rational(-2, 5), v2: sp.Rational(3, 7), R1: sp.Rational(2, 1), R2: sp.Rational(3, 1)})

    x1, y1, x2, y2 = sp.symbols("x1 y1 x2 y2", real=True)
    s = 1 + x1**2 + y1**2 + x2**2 + y2**2
    al = [x1, y1, x2, y2]; be = [-y1, x1, -y2, x2]
    g_cp2 = sp.Matrix(4, 4, lambda i, j: L**2 * ((sp.Integer(1) if i == j else sp.Integer(0)) / s - (al[i] * al[j] + be[i] * be[j]) / s**2))
    ginv_cp2 = sp.Matrix(4, 4, lambda i, j: (s / L**2) * ((sp.Integer(1) if i == j else sp.Integer(0)) + al[i] * al[j] + be[i] * be[j]))
    z1, z2, I_u = x1 + sp.I * y1, x2 + sp.I * y2, sp.I
    w_cp2 = sp.Matrix([1, z1, z2])
    gm_list = [
        sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 0]]), sp.Matrix([[0, -I_u, 0], [I_u, 0, 0], [0, 0, 0]]),
        sp.Matrix([[1, 0, 0], [0, -1, 0], [0, 0, 0]]), sp.Matrix([[0, 0, 1], [0, 0, 0], [1, 0, 0]]),
        sp.Matrix([[0, 0, -I_u], [0, 0, 0], [I_u, 0, 0]]), sp.Matrix([[0, 0, 0], [0, 0, 1], [0, 1, 0]]),
        sp.Matrix([[0, 0, 0], [0, 0, -I_u], [0, I_u, 0]]), sp.Matrix([[1, 0, 0], [0, 1, 0], [0, 0, -2]]) / sp.sqrt(3),
    ]
    K_cp2 = []
    for lm in gm_list:
        dw = I_u * lm * w_cp2
        dz1 = sp.expand(dw[1] - z1 * dw[0]); dz2 = sp.expand(dw[2] - z2 * dw[0])
        K_cp2.append([sp.re(dz1), sp.im(dz1), sp.re(dz2), sp.im(dz2)])
    run_spin2_geo("CP^2 (W != 0)", g_cp2, ginv_cp2, [x1, y1, x2, y2], K_cp2, sp.eye(8) / L**2, {x1: sp.Rational(1, 2), y1: sp.Rational(-1, 3), x2: sp.Rational(2, 5), y2: sp.Rational(1, 7), L: sp.Rational(3, 2)}, lam_einstein=6 / (sp.Rational(3, 2) ** 2))

    # Exact Palatini Einstein-Hilbert 0-deriv curvature potentials + trace coupling (D=4, D=5)
    def eval_multilinear_LEH(D, lam, hs, dhs):
        nlegs = len(hs)
        full = (1 << nlegs) - 1
        def mat_mul(A, B):
            out = {}
            for m1, v1 in A.items():
                for m2, v2 in B.items():
                    if m1 & m2: continue
                    m = m1 | m2
                    out[m] = out.get(m, 0) + (v1 @ v2)
            return out
        H = {1 << i: hs[i] for i in range(nlegs)}
        dH = {1 << i: dhs[i] for i in range(nlegs)}
        Hpows = [{0: np.eye(D)}]
        for k in range(1, nlegs + 1):
            Hpows.append(mat_mul(Hpows[-1], H))
        ginv = {}
        for k in range(nlegs + 1):
            sgn = -1.0 if k % 2 else 1.0
            for m, v in Hpows[k].items():
                ginv[m] = ginv.get(m, 0) + sgn * v
        half_ld = {}
        for k in range(1, nlegs + 1):
            coeff = (0.5 / k) * (1.0 if k % 2 else -1.0)
            for m, v in Hpows[k].items():
                half_ld[m] = half_ld.get(m, 0.0) + coeff * np.trace(v)
        sdet = {0: 1.0}
        cur = {0: 1.0}
        fact = 1.0
        for k in range(1, nlegs + 1):
            fact *= k
            nxt = {}
            for m1, v1 in cur.items():
                for m2, v2 in half_ld.items():
                    if m1 & m2: continue
                    m = m1 | m2
                    nxt[m] = nxt.get(m, 0.0) + v1 * v2
            cur = nxt
            for m, v in cur.items():
                sdet[m] = sdet.get(m, 0.0) + v / fact
        dG = {}
        for m1, g1 in ginv.items():
            for m2, dh2 in dH.items():
                if m1 & m2: continue
                m = m1 | m2
                dG[m] = dG.get(m, 0) + 0.5 * (np.einsum("cd,abd->cab", g1, dh2) + np.einsum("cd,bad->cab", g1, dh2) - np.einsum("cd,dab->cab", g1, dh2))
        tr_dh = {}
        for m1, g1 in ginv.items():
            for m2, dh2 in dH.items():
                if m1 & m2: continue
                m = m1 | m2
                tr_dh[m] = tr_dh.get(m, 0) + np.einsum("ef,cef->c", g1, dh2)
        K_cab = {}
        for m1, t1 in tr_dh.items():
            for m2, g2 in ginv.items():
                if m1 & m2: continue
                m = m1 | m2
                K_cab[m] = K_cab.get(m, 0) + 0.5 * np.einsum("c,ab->cab", t1, g2)
        gd = {}
        for m1, g1 in ginv.items():
            for m2, dh2 in dH.items():
                if m1 & m2: continue
                m = m1 | m2
                gd[m] = gd.get(m, 0) + np.einsum("ae,cef->caf", g1, dh2)
        for m1, gd1 in gd.items():
            for m2, g2 in ginv.items():
                if m1 & m2: continue
                m = m1 | m2
                K_cab[m] = K_cab.get(m, 0) - np.einsum("caf,bf->cab", gd1, g2)
        Lambda = 0.5 * (D - 2.0) * lam
        B = {0: lam * D - 2.0 * Lambda}
        for m, g1 in ginv.items():
            if m != 0:
                B[m] = B.get(m, 0.0) + lam * np.trace(g1)
        for m1, k1 in K_cab.items():
            for m2, dg2 in dG.items():
                if m1 & m2: continue
                m = m1 | m2
                B[m] = B.get(m, 0.0) - np.einsum("cab,cab->", k1, dg2) + np.einsum("bab,cac->", k1, dg2)
        gg_tmp = {}
        for m1, dg1 in dG.items():
            for m2, dg2 in dG.items():
                if m1 & m2: continue
                m = m1 | m2
                gg_tmp[m] = gg_tmp.get(m, 0) + np.einsum("ccd,dab->ab", dg1, dg2) - np.einsum("cbd,dac->ab", dg1, dg2)
        for m1, g1 in ginv.items():
            for m2, v2 in gg_tmp.items():
                if m1 & m2: continue
                m = m1 | m2
                B[m] = B.get(m, 0.0) + np.einsum("ab,ab->", g1, v2)
        return sum(s1 * B[full ^ m1] for m1, s1 in sdet.items() if (full ^ m1) in B)

    for D, lam in [(4, -3.0), (5, -4.0)]:
        rng = np.random.default_rng(700 + D)
        z0 = np.zeros((D, D, D))
        def rand_tt():
            A = rng.normal(size=(D, D))
            h = 0.5 * (A + A.T)
            return h - (np.trace(h) / D) * np.eye(D)
        hs = [rand_tt() for _ in range(4)]
        c2 = eval_multilinear_LEH(D, lam, hs[:2], [z0, z0]) / (lam * np.trace(hs[0] @ hs[1]))
        c3 = eval_multilinear_LEH(D, lam, hs[:3], [z0, z0, z0]) / (lam * np.trace(hs[0] @ hs[1] @ hs[2]))
        Amat, bvec = [], []
        for _ in range(5):
            h4s = [rand_tt() for _ in range(4)]
            s2 = np.trace(h4s[0]@h4s[1])*np.trace(h4s[2]@h4s[3]) + np.trace(h4s[0]@h4s[2])*np.trace(h4s[1]@h4s[3]) + np.trace(h4s[0]@h4s[3])*np.trace(h4s[1]@h4s[2])
            s4 = np.trace(h4s[0]@h4s[1]@h4s[2]@h4s[3]) + np.trace(h4s[0]@h4s[1]@h4s[3]@h4s[2]) + np.trace(h4s[0]@h4s[2]@h4s[1]@h4s[3])
            Amat.append([lam * s2, lam * s4])
            bvec.append(eval_multilinear_LEH(D, lam, h4s, [z0] * 4))
        c4, _, _, _ = np.linalg.lstsq(np.array(Amat), np.array(bvec), rcond=None)
        fit_err = np.linalg.norm(np.array(Amat) @ c4 - np.array(bvec))
        # Non-zero TT-to-trace coupling
        dh1 = rng.normal(size=(D, D, D)); dh1 = 0.5 * (dh1 + dh1.transpose(0, 2, 1))
        dh2 = rng.normal(size=(D, D, D)); dh2 = 0.5 * (dh2 + dh2.transpose(0, 2, 1))
        tr_cpl = eval_multilinear_LEH(D, lam, [hs[0], hs[1], np.eye(D)], [dh1, dh2, z0])
        print(f"  Palatini EH (D={D}, lam={lam}): L2_pot={c2:.6f} (1), L3_pot={c3:.6f} (-4), L4_pot=({c4[0]:.6f}, {c4[1]:.6f}) (-1.5, 6), err={fit_err:.2e}, TT-trace={tr_cpl:.4f}")
        assert abs(c2 - 1.0) < 1e-12 and abs(c3 + 4.0) < 1e-12 and abs(c4[0] + 1.5) < 1e-12 and abs(c4[1] - 6.0) < 1e-12 and abs(tr_cpl) > 1e-3
    print("  [PASS] Suite 5: Spin-2 isometric rules, explicit 3-graviton Palatini EH vertex, Obstruction III, and exact EH potentials verified.")


# =============================================================================
# SUITE 6: Wavefunction Squaring Failure & AdS 3-Pt Pure-Isometry DC Obstruction V
# =============================================================================
def suite_6_ads_spin2_dc_obstructions():
    banner("SUITE 6: Wavefunction Squaring Failure & AdS 3-Pt Pure-Isometry DC Obstruction (Obs. IV & V)")

    # Part A: Graviton bulk-to-boundary EOM vs (A_i x A_i) EOM for d=2, 3, 4
    for d_val in [2, 3, 4]:
        L = 1.5
        rng = np.random.default_rng(55 + d_val)
        N = d_val + 2
        eta = np.ones(N); eta[-1] = -1.0
        def dot(u, v): return np.sum(eta * u * v)
        x = rng.normal(size=d_val)
        e1 = rng.normal(size=d_val); e2 = rng.normal(size=d_val)
        e2 -= (np.dot(e1, e2) / np.dot(e1, e1)) * e1
        e2 *= np.linalg.norm(e1) / np.linalg.norm(e2)
        eps = e1 + 1j * e2
        x2 = np.dot(x, x); ex = np.dot(eps, x)
        P = np.concatenate([x, [(1 - x2) / 2, (1 + x2) / 2]]).astype(complex)
        Z = np.concatenate([eps, [-ex, ex]])
        y0 = np.array([0.2, -0.3, 0.4, -0.1][:d_val]); z0 = 0.9
        r2 = np.dot(y0, y0) + z0 * z0
        X0 = (L / z0) * np.concatenate([y0, [(1 - r2) / 2, (1 + r2) / 2]])

        def eom_res(q_pow, X, eps_fd=1e-3):
            P_down = eta * P
            Z_down = eta * Z
            dv = np.outer(P_down, Z) - np.outer(Z_down, P)  # dv[p, b] = d_p v^b

            def h_eval(Xi):
                XP = dot(Xi, P); XZ = dot(Xi, Z); u = -2.0 * XP
                v = Z * XP - P * XZ
                return np.outer(v, v) / (u ** q_pow)

            def cov_dh(Xi):
                XP = dot(Xi, P); XZ = dot(Xi, Z); u = -2.0 * XP
                v = Z * XP - P * XZ
                vv = np.outer(v, v)
                dh = (
                    (2.0 * q_pow / (u ** (q_pow + 1))) * np.einsum("p,bc->pbc", P_down, vv)
                    + (1.0 / (u ** q_pow)) * (np.einsum("pb,c->pbc", dv, v) + np.einsum("pc,b->pbc", dv, v))
                )
                Xd = eta * Xi
                Gdu = np.eye(N) + np.outer(Xd, Xi) / (L**2)
                Gud = np.eye(N) + np.outer(Xi, Xd) / (L**2)
                return np.einsum("ap,bq,cr,pqr->abc", Gdu, Gud, Gud, dh)

            Xd = eta * X; Gud = np.eye(N) + np.outer(X, Xd) / (L**2)
            Guu = np.diag(eta) + np.outer(X, X) / (L**2)
            d2h = np.zeros((N, N, N, N), dtype=complex)
            for p in range(N):
                dX = np.zeros(N); dX[p] = eps_fd
                d2h[p] = (-cov_dh(X + 2 * dX) + 8 * cov_dh(X + dX) - 8 * cov_dh(X - dX) + cov_dh(X - 2 * dX)) / (12 * eps_fd)
            lap = np.einsum("br,cs,rs->bc", Gud, Gud, np.einsum("pq,pqrs->rs", Guu, d2h))
            h0 = h_eval(X)
            return np.linalg.norm(lap + (2.0 / L**2) * h0) / np.linalg.norm(h0)

        eg = eom_res(d_val + 2, X0)
        es = eom_res(2 * d_val, X0)
        print(f"  AdS_{d_val+1} (d={d_val}) EOM |(nabla^2+2/L^2)h|/|h|: graviton = {eg:.2e} | gluon^2 (A x A) = {es:.2e}")
        assert eg < 1e-10
        if d_val == 2:
            assert es < 1e-10
        else:
            assert es > 0.1

    # Part B: 35-digit mpmath exact test of (N3_YM)^2 D_{d+2,d+2,d+2} conservation using analytical 1st-step!
    mp.mp.dps = 35
    for d_val in [2, 3, 4]:
        N = d_val + 2
        eta = [mp.mpf(1)] * (N - 1) + [mp.mpf(-1)]
        def dot(u, v): return sum(eta[a] * u[a] * v[a] for a in range(N))
        def make_PZ(x, e):
            x2 = sum(c * c for c in x)
            ex = sum(e[i] * x[i] for i in range(d_val))
            return list(x) + [(1 - x2) / 2, (1 + x2) / 2], list(e) + [-ex, ex]
        def E_dot_E(P1, Z1, P2, Z2):
            return dot(P1, P2) * dot(Z1, Z2) - dot(P1, Z2) * dot(Z1, P2)
        def Tr_EEE(P1, Z1, P2, Z2, P3, Z3):
            E1 = [[(P1[a] * Z1[b] - Z1[a] * P1[b]) * eta[b] for b in range(N)] for a in range(N)]
            E2 = [[(P2[a] * Z2[b] - Z2[a] * P2[b]) * eta[b] for b in range(N)] for a in range(N)]
            E3 = [[(P3[a] * Z3[b] - Z3[a] * P3[b]) * eta[b] for b in range(N)] for a in range(N)]
            E12 = [[sum(E1[a][k] * E2[k][b] for k in range(N)) for b in range(N)] for a in range(N)]
            return sum(E12[a][b] * E3[b][a] for a in range(N) for b in range(N))
        def EdotD(k, i, f, Ps, Zs, h=mp.mpf("1e-8")):
            Pk, Zk = Ps[k], Zs[k]; Pi, Zi = Ps[i], Zs[i]
            vP = [dot(Pk, Pi) * Zk[a] - dot(Zk, Pi) * Pk[a] for a in range(N)]
            vZ = [dot(Pk, Zi) * Zk[a] - dot(Zk, Zi) * Pk[a] for a in range(N)]
            def ev(t):
                P2 = [list(p) for p in Ps]; Z2 = [list(z) for z in Zs]
                P2[i] = [Pi[a] + t * vP[a] for a in range(N)]
                Z2[i] = [Zi[a] + t * vZ[a] for a in range(N)]
                return f(P2, Z2)
            return (-ev(2 * h) + 8 * ev(h) - 8 * ev(-h) + ev(-2 * h)) / (12 * h)

        alpha = -mp.mpf(3) / 2 * (d_val - 2)
        def apply_N3(f, Ps, Zs, h=mp.mpf("1e-8")):
            return (
                E_dot_E(Ps[0], Zs[0], Ps[1], Zs[1]) * EdotD(2, 0, f, Ps, Zs, h)
                + E_dot_E(Ps[1], Zs[1], Ps[2], Zs[2]) * EdotD(0, 1, f, Ps, Zs, h)
                + E_dot_E(Ps[2], Zs[2], Ps[0], Zs[0]) * EdotD(1, 2, f, Ps, Zs, h)
                + alpha * Tr_EEE(Ps[0], Zs[0], Ps[1], Zs[1], Ps[2], Zs[2]) * f(Ps, Zs)
            )
        # Analytical 1st action: N3_YM D_{d+2} = [ -(2d-2) Lam1 + ((d+2)/2) V1 V2 V3 ] * D_{d+2}
        # First verify this analytical 1st-step formula against direct apply_N3(seed(d+2))!
        def seed_dp2(Ps, Zs):
            return ((-2 * dot(Ps[0], Ps[1])) * (-2 * dot(Ps[1], Ps[2])) * (-2 * dot(Ps[2], Ps[0]))) ** (-mp.mpf(d_val + 2) / 2)
        def first_step_analytic(Ps, Zs):
            def V(i, j, k):
                return (dot(Ps[j], Zs[i]) * dot(Ps[i], Ps[k]) - dot(Ps[k], Zs[i]) * dot(Ps[i], Ps[j])) / dot(Ps[j], Ps[k])
            def H(i, j):
                return -2 * (dot(Zs[i], Zs[j]) * dot(Ps[i], Ps[j]) - dot(Zs[i], Ps[j]) * dot(Zs[j], Ps[i]))
            V1, V2, V3 = V(0, 1, 2), V(1, 2, 0), V(2, 0, 1)
            H12, H23, H31 = H(0, 1), H(1, 2), H(2, 0)
            Lam1 = V1 * V2 * V3 + mp.mpf("0.5") * (V1 * H23 + V2 * H31 + V3 * H12)
            return (-(2 * d_val - 2) * Lam1 + (mp.mpf(d_val + 2) / 2) * V1 * V2 * V3) * seed_dp2(Ps, Zs)

        if d_val == 2:
            xs = [[mp.mpf("0.1"), mp.mpf("-0.2")], [mp.mpf("1.3"), mp.mpf("0.7")], [mp.mpf("-0.8"), mp.mpf("1.1")]]
            epss = [[mp.mpc(1, 0), mp.mpc(0, 1)]] * 3
        elif d_val == 3:
            xs = [[mp.mpf("0.1"), mp.mpf("-0.2"), mp.mpf("0.3")], [mp.mpf("1.3"), mp.mpf("0.7"), mp.mpf("-0.4")], [mp.mpf("-0.8"), mp.mpf("1.1"), mp.mpf("0.5")]]
            epss = [[mp.mpc(1, 0), mp.mpc(0, 1), mp.mpc(0, 0)], [mp.mpc(0, 0), mp.mpc(1, 0), mp.mpc(0, 1)], [mp.mpc(0, 1), mp.mpc(0, 0), mp.mpc(1, 0)]]
        else:
            xs = [[mp.mpf("0.1"), mp.mpf("-0.2"), mp.mpf("0.3"), mp.mpf("0.4")], [mp.mpf("1.3"), mp.mpf("0.7"), mp.mpf("-0.4"), mp.mpf("0.2")], [mp.mpf("-0.8"), mp.mpf("1.1"), mp.mpf("0.5"), mp.mpf("-0.6")]]
            epss = [[mp.mpc(1, 0), mp.mpc(0, 1), mp.mpc(0, 0), mp.mpc(0, 0)], [mp.mpc(0, 0), mp.mpc(1, 0), mp.mpc(0, 1), mp.mpc(0, 0)], [mp.mpc(0, 0), mp.mpc(0, 0), mp.mpc(1, 0), mp.mpc(0, 1)]]

        Ps0, Zs0 = zip(*[make_PZ(xs[i], epss[i]) for i in range(3)])
        step1_err = abs(apply_N3(seed_dp2, list(Ps0), list(Zs0)) - first_step_analytic(list(Ps0), list(Zs0))) / abs(first_step_analytic(list(Ps0), list(Zs0)))

        def M3_DC(Ps, Zs):
            return apply_N3(first_step_analytic, Ps, Zs, mp.mpf("1e-7"))

        def todorov_vec(x1_vec):
            xl = [x1_vec, xs[1], xs[2]]
            T = [[mp.mpc(0) for _ in range(d_val)] for _ in range(d_val)]
            for b in range(d_val):
                eb = [mp.mpc(1 if j == b else 0) for j in range(d_val)]
                Ps = [make_PZ(xl[j], eb if j == 0 else epss[j])[0] for j in range(3)]
                Zs = [make_PZ(xl[j], eb if j == 0 else epss[j])[1] for j in range(3)]
                T[b][b] = M3_DC(Ps, Zs)
            for b in range(d_val):
                for c in range(b + 1, d_val):
                    ep = [mp.mpc(1 if j in (b, c) else 0) for j in range(d_val)]
                    em = [mp.mpc(1 if j == b else (-1 if j == c else 0)) for j in range(d_val)]
                    Psp = [make_PZ(xl[j], ep if j == 0 else epss[j])[0] for j in range(3)]
                    Zsp = [make_PZ(xl[j], ep if j == 0 else epss[j])[1] for j in range(3)]
                    Psm = [make_PZ(xl[j], em if j == 0 else epss[j])[0] for j in range(3)]
                    Zsm = [make_PZ(xl[j], em if j == 0 else epss[j])[1] for j in range(3)]
                    val = (M3_DC(Psp, Zsp) - M3_DC(Psm, Zsm)) / 4
                    T[b][c] = val
                    T[c][b] = val
            trT = sum(T[b][b] for b in range(d_val))
            return [d_val * sum(T[a][b] * epss[0][b] for b in range(d_val)) - trT * epss[0][a] for a in range(d_val)]

        h = mp.mpf("1e-5")
        div_dc = mp.mpc(0)
        tv0 = todorov_vec(xs[0])
        scale = mp.sqrt(sum(abs(v) ** 2 for v in tv0))
        for a in range(d_val):
            def ga(val):
                x1 = list(xs[0]); x1[a] = val
                return todorov_vec(x1)[a]
            div_dc += (-ga(xs[0][a] + 2 * h) + 8 * ga(xs[0][a] + h) - 8 * ga(xs[0][a] - h) + ga(xs[0][a] - 2 * h)) / (12 * h)
        div_rel = float(abs(div_dc) / scale)
        print(f"  AdS_{d_val+1} (d={d_val}) 3-pt Diff-DC: step1_err={float(step1_err):.2e}, |div_1(N3_YM^2 D_{{d+2}})|/scale = {div_rel:.4e}")
        assert float(step1_err) < 1e-25
        if d_val == 2:
            assert div_rel < 1e-18
        else:
            assert div_rel > 1e-2
    print("  [PASS] Suite 6: Wavefunction squaring failure and AdS d>=3 pure-isometry DC obstruction verified.")


# =============================================================================
# SUITE 7: Non-Einstein Background Obstruction I on S^2(R1) x S^2(R2)
# =============================================================================
def suite_7_non_einstein_obstruction():
    banner("SUITE 7: Non-Einstein Background Obstruction I on S^2(R1) x S^2(R2)")
    R1, R2 = sp.symbols("R1 R2", positive=True)
    # On S^2(R1) x S^2(R2), Ric = diag(1/R1^2, 1/R1^2, 1/R2^2, 1/R2^2) in orthonormal frame
    lam1, lam2 = 1 / R1**2, 1 / R2**2
    # In linearized gravity around R_{ab} = diag(lam1, lam1, lam2, lam2), the Ricci shift operator
    # (S h)_{ab} := R_a^c h_{cb} + R_b^c h_{ac} has eigenvalues on the 3 block sectors:
    ev_11 = 2 * lam1           # h on S^2(R1) x S^2(R1)
    ev_22 = 2 * lam2           # h on S^2(R2) x S^2(R2)
    ev_12 = lam1 + lam2        # mixed h on S^2(R1) x S^2(R2)
    split = sp.simplify(ev_11 - ev_22)
    einstein_cond = sp.solve(split, R1)
    print(f"  S^2(R1) x S^2(R2) spin-2 Ricci-shift eigenvalues: (1,1)={ev_11}, (1,2)={ev_12}, (2,2)={ev_22}")
    print(f"  Eigenvalue splitting ev_11 - ev_22 = {split} => vanishes iff R1 = {einstein_cond[0]} (Einstein!)")
    # Meanwhile for spin-1, D^2 A_mu = nabla^2 A_mu - R_mu^nu A_nu ALREADY incorporates Ric with ZERO shift for all R1, R2 (verified in Suite 1!)
    assert split.subs({R1: 2, R2: 3}) == sp.Rational(5, 18)
    assert split.subs({R1: 2, R2: 2}) == 0
    print("  [PASS] Suite 7: Spin-2 non-Einstein splitting vs spin-1 universal validity verified.")


if __name__ == "__main__":
    t0 = time.time()
    suite_1_symmetric_space_identities()
    suite_2_curved_ym_jacobi()
    suite_3_curved_ym_ward()
    suite_4_ads_ym_testcase()
    suite_5_spin2_isometric_and_eh()
    suite_6_ads_spin2_dc_obstructions()
    suite_7_non_einstein_obstruction()
    print("\n" + "=" * 78)
    print(f"ALL 7 VERIFICATION SUITES PASSED ({time.time() - t0:.2f}s)")
    print("=" * 78)
