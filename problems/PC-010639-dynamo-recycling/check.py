"""Verification script for PC-10639 (two-population dynamo closure and GKS22 mapping).

Verifies:
1. Exact two-population closure threshold s_c(r), derivative sign test, marginal
   optimum r_*, saturated equilibrium, local stability (trace < 0, det > 0), and
   reconnection loss fraction f_rec.
2. Exact algebraic scaling identities connecting viscous tearing rate gamma_{t,max}
   in Galishnikova, Kunz, and Schekochihin (PRX 12, 041027, 2022; arXiv:2201.07757)
   to (Rm, Pm, Re, S_lambda) in kinematic and nonlinear stages for n=1 and n=2.
3. Regime evaluation and facilitation-vs-suppression crossover across representative
   Athena++ dynamo runs from GKS22 Table I.
"""

from math import sqrt

# --- Part 1: Two-population closure checks ---
k, d, l, q = 1.0, 0.2, 0.2, 0.1
s0 = 2.0


def L(s, r, kk=k, dd=d, ll=l, qq=q):
    a = s - kk - qq * r
    b = -r - dd
    return 0.5 * (a + b + sqrt((a - b) ** 2 + 4.0 * (1.0 - ll) * r * kk))


def s_crit(r, kk=k, dd=d, ll=l, qq=q):
    return kk + qq * r - (1.0 - ll) * kk * r / (r + dd)


print("=== Part 1: Two-population closure checks ===")
r_star = max(0.0, sqrt((1.0 - l) * k * d / q) - d)
sc_min = s_crit(r_star)
# Check marginal optimum r_* is indeed minimum of s_c(r)
if s_crit(r_star + 1e-5) < sc_min or s_crit(max(0.0, r_star - 1e-5)) < sc_min:
    raise ArithmeticError("r_star is not a minimum of s_c")
print(f"marginal_optimum r_*={r_star:.6f} s_c(r_*)={sc_min:.6f}")

for r in [0.02, 0.1, 0.4, 1.0, 2.0, 4.0, 8.0]:
    sc = s_crit(r)
    u = L(0.8, r)
    v = (L(0.8, r + 1e-6) - L(0.8, r - 1e-6)) / 2e-6
    sign_expr = (1.0 - l) * k * (u + d) - q * (u + r + d) ** 2
    if abs(L(sc, r)) > 1e-12 or sign_expr * v <= 0 or (u > 0) != (0.8 > sc):
        raise ArithmeticError((r, sc, u, v, sign_expr))
    m = s0 / sc - 1.0
    x = m / (1.0 + k / (r + d))
    y = m - x
    if max(abs((s0 / (1.0 + m) - k - q * r) * x + (1.0 - l) * r * y), abs(k * x - (r + d) * y)) > 1e-12:
        raise ArithmeticError("equilibrium residual failed")
    # Check Jacobian local stability at equilibrium with s(M) = s0/(1+M)
    sp = -s0 / ((1.0 + m) ** 2)
    j11 = (sc - k - q * r) + x * sp
    j12 = (1.0 - l) * r + x * sp
    j21 = k
    j22 = -(r + d)
    tr = j11 + j22
    det = j11 * j22 - j12 * j21
    det_expected = -x * sp * (r + d + k)
    if tr >= 0 or det <= 0 or abs(det - det_expected) > 1e-12:
        raise ArithmeticError((tr, det, det_expected))
    f_rec = (q * r + l * r * (y / x)) / sc
    print(
        f"r {r:.2f} sc {sc:.6f} lam {u:+.6f} dlam/dr {v:+.6f} "
        f"M* {m:.6f} f_rec {f_rec:.4f} tr {tr:.4f} det {det:.4f}"
    )

# --- Part 2: Exact GKS22 visco-resistive tearing scaling identities ---
print("\n=== Part 2: GKS22 tearing scaling identities (n=1 Harris, n=2 sinusoidal) ===")
for n in (1, 2):
    for stage in ("kinematic", "nonlinear"):
        for Re, Pm, B_over_U in [(100.0, 10.0, 0.05), (940.0, 10.0, 0.87), (4800.0, 10.0, 0.94), (22.0, 500.0, 1.28)]:
            Rm = Re * Pm
            # Normalize U=1, L=1 -> eta = 1/Rm, nu = 1/Re
            eta = 1.0 / Rm
            if stage == "kinematic":
                tau_nl = Re ** (-0.5)
                bu = min(B_over_U, 0.1 * Re ** (-0.25))  # ensure kinematic B^2 << Re^{-1/2}
            else:
                bu = max(B_over_U, 1.5 * Re ** (-0.25))
                tau_nl = bu ** 2
            l_eta = sqrt(eta * tau_nl)
            S_eta = l_eta * bu / eta
            # GKS22 Eq. (5a): gamma_{t,max}(lam) = (v_A/lam) * S_lam^{-(n+1)/(3n+1)} * Pm^{-n/(3n+1)}
            gamma_eta = (bu / l_eta) * (S_eta ** (-(n + 1) / (3 * n + 1))) * (Pm ** (-n / (3 * n + 1)))
            ratio_direct = gamma_eta * tau_nl
            ratio_S = (S_eta ** 2 / Pm) ** (n / (3 * n + 1))
            Xi = (bu ** 2) * sqrt(Re)
            ratio_Xi = Xi ** (n / (3 * n + 1)) if stage == "kinematic" else Xi ** (2 * n / (3 * n + 1))
            if max(abs(ratio_direct - ratio_S), abs(ratio_direct - ratio_Xi)) > 1e-12 * max(1.0, ratio_direct):
                raise ArithmeticError((n, stage, ratio_direct, ratio_S, ratio_Xi))
            # Check tearing scale lambda_* from gamma_{t,max}(lambda_*) * tau_nl = 1 in nonlinear stage
            if stage == "nonlinear":
                lam_star = ((bu ** (2 * (4 * n + 1))) / (Rm ** (n + 1) * Pm ** n)) ** (1.0 / (2 * (2 * n + 1)))
                S_star = lam_star * bu / eta
                gamma_star = (bu / lam_star) * (S_star ** (-(n + 1) / (3 * n + 1))) * (Pm ** (-n / (3 * n + 1)))
                if abs(gamma_star * tau_nl - 1.0) > 1e-12:
                    raise ArithmeticError((n, gamma_star * tau_nl))
                if abs((lam_star / l_eta) - Xi ** (n / (2 * n + 1))) > 1e-12 * (lam_star / l_eta):
                    raise ArithmeticError("lambda_*/l_eta mismatch")
    print(f"n={n}: kinematic and nonlinear tearing scaling identities verified to <1e-12")

# --- Part 3: Evaluation across GKS22 Table I Athena++ runs (n=2 sinusoidal folds) ---
# Columns from GKS22 Table I: (run, grid, Pm, Re_sat, Rm_sat, u_sat, B_sat, GKS22_regime)
gks_runs = [
    ("a2", "280^3",   10,    76.0,   760, 0.10, 0.07, "laminar"),
    ("b2", "560^3",   10,   189.0,  1890, 0.12, 0.09, "laminar"),
    ("c1", "1120^3",   1, 10400.0, 10400, 0.16, 0.12, "tearing"),
    ("c2", "1120^3",  10,   940.0,  9400, 0.15, 0.13, "marginal"),
    ("c3", "1120^3",  50,   163.0,  8200, 0.13, 0.13, "laminar"),
    ("c4", "1120^3", 100,    82.0,  8200, 0.13, 0.14, "laminar"),
    ("c7", "1120^3", 500,    22.0, 11200, 0.18, 0.23, "laminar(visc)"),
    ("d1", "2240^3",   1, 50000.0, 50000, 0.19, 0.16, "tearing"),
    ("d2", "2240^3",  10,  4800.0, 48000, 0.18, 0.17, "tearing"),
    ("d3", "2240^3",  50,   870.0, 43000, 0.16, 0.17, "marginal"),
    ("d4", "2240^3", 100,   430.0, 43000, 0.16, 0.16, "weak/onset"),
]

# Calibrated closure illustration: normalize gamma_eddy = 1, c_k = 1, c_d = 1, l = 0.2.
# Set c_r/c_d = 1/6 ~ 0.167 so r/d = 1 near c2 (Xi ~ 23 -> Xi^{4/7} ~ 6.0), matching GKS22's
# Re_sat ~ 10^3 onset. Test two collateral disruption values: q_sel = 0.05 (selective) and q_hi = 0.25.
n = 2
cr_cd = 1.0 / 6.0
ll_demo = 0.2
q_sel, q_hi = 0.05, 0.25
Xi_cross_sel = ((1.0 / cr_cd) * (sqrt((1.0 - ll_demo) / q_sel) - 1.0)) ** ((3 * n + 1) / (2 * n))
Xi_cross_hi = ((1.0 / cr_cd) * (sqrt((1.0 - ll_demo) / q_hi) - 1.0)) ** ((3 * n + 1) / (2 * n))

print("\n=== Part 3: GKS22 Table I runs (n=2) mapped to two-population closure ===")
print(
    f"calibration: c_k=c_d=1, c_r/c_d={cr_cd:.4f}, l={ll_demo} | "
    f"Xi_cross(q={q_sel})={Xi_cross_sel:.2f}, Xi_cross(q={q_hi})={Xi_cross_hi:.2f}"
)
print(
    f"{'run':3s} {'Pm':>3s} {'Re':>7s} {'Rm':>6s} {'Xi':>7s} {'lam*/le':>7s} "
    f"{'r/d_le':>6s} {'q_crit':>6s} {'q=0.05':>6s} {'q=0.25':>6s} {'GKS22':13s}"
)
for name, grid, Pm, Re, Rm, u_sat, B_sat, reg in gks_runs:
    bu = B_sat / u_sat
    Xi = (bu ** 2) * sqrt(Re)
    lam_ratio = Xi ** (n / (2 * n + 1))
    r_over_d = cr_cd * (Xi ** (2 * n / (3 * n + 1)))
    # Marginal sign test at lambda=0: sign[(1-l)*k*d - q*(r+d)^2] = sign[q_crit - q]
    q_crit = (1.0 - ll_demo) / ((r_over_d + 1.0) ** 2)
    s_sel = "facil" if q_sel < q_crit else "suppr"
    s_hi = "facil" if q_hi < q_crit else "suppr"
    # Verify agreement with exact derivative of s_c(r) at r = r_over_d
    dsc_sel = (s_crit(r_over_d + 1e-6, 1.0, 1.0, ll_demo, q_sel) - s_crit(r_over_d - 1e-6, 1.0, 1.0, ll_demo, q_sel)) / 2e-6
    dsc_hi = (s_crit(r_over_d + 1e-6, 1.0, 1.0, ll_demo, q_hi) - s_crit(r_over_d - 1e-6, 1.0, 1.0, ll_demo, q_hi)) / 2e-6
    if (dsc_sel < 0) != (s_sel == "facil") or (dsc_hi < 0) != (s_hi == "facil"):
        raise ArithmeticError((name, dsc_sel, dsc_hi))
    print(
        f"{name:3s} {Pm:3d} {Re:7.1f} {Rm:6d} {Xi:7.2f} {lam_ratio:7.3f} "
        f"{r_over_d:6.3f} {q_crit:6.4f} {s_sel:>6s} {s_hi:>6s} {reg:13s}"
    )

# Verify high-Pm viscous suppression comparison: c7 has larger Rm than c2 yet smaller Xi and r/d
Xi_c2 = ((0.13 / 0.15) ** 2) * sqrt(940.0)
Xi_c7 = ((0.23 / 0.18) ** 2) * sqrt(22.0)
if not (11200 > 9400 and Xi_c7 < Xi_c2):
    raise ArithmeticError("c7 vs c2 viscous suppression check failed")
print(f"viscous_suppression_check: Rm(c7)=11200 > Rm(c2)=9400, yet Xi(c7)={Xi_c7:.2f} < Xi(c2)={Xi_c2:.2f}")
print("ALL CHECKS PASSED")
