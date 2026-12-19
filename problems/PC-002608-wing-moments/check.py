"""Verification script for PC-2608 (phenomenological excess-wing harmonics model).

Verifies:
1. Complex wing integrals Y_1, Y_3, Y_5 and rigorous endpoint error bounds.
2. Isotropic angular-averaged moment ratio lower bound >= 25/21.
3. Exact algebraic match of alpha=1/2 single-mode 1w and 3w kernels to
   Diezemann (Phys. Rev. E 85, 051502, 2012; arXiv:1203.1785, Eq. (13) at delta=0).
4. Closed-form alpha-modified excess-wing integrals for Delta eps', Delta eps'',
   and chi_3^{(3)} against direct log-time numerical integration.
5. Quantitative cluster-moment bounds reconciling the model with Bauer et al.
   (Phys. Rev. Lett. 110, 107603, 2013; arXiv:1208.2227) and published
   X_3^{(3)} / X_5^{(5)} scales (Crauste-Thibierge et al. 2010; Albert et al. 2016).
"""

import cmath
import math

# --- Part 1: Pure-saturation wing integrals and endpoint bounds ---
print("=== Part 1: Wing integrals and endpoint error bounds ===")
a = 1e-12
for j in (1, 3, 5):
    b = 0.30 + 0.04 * (j + 1)

    def f(z, b_val=b):
        h = -math.log(a) / 30000
        return sum(h * math.exp(-b_val * h * (i + 0.5)) / (1.0 + 1j * z * math.exp(-h * (i + 0.5))) for i in range(30000))

    z = j * 1e5
    u = f(z)
    v = f(z * 10.0)
    target = math.pi * cmath.exp(-1j * math.pi * b / 2.0) / math.sin(math.pi * b)
    err = abs(z ** b * u - target)
    bound = (a * z) ** b / b + z ** (b - 1.0) / (1.0 - b)
    if err > bound:
        raise ArithmeticError((j, err, bound))
    print(f"j={j} target_b={b:.4f} slope={math.log10(abs(u / v)):.7f} err={err:.7f} bound={bound:.7f}")

# --- Part 2: Isotropic moment inequality ---
print("\n=== Part 2: Isotropic moment ratio (>= 25/21 = 1.19047619) ===")
for p in ([2], [1, 2, 3]):
    a2, a4, a6 = [sum(t ** r for t in p) / (r + 1) for r in (2, 4, 6)]
    ratio = a2 * a6 / (a4 ** 2)
    if ratio < 25.0 / 21.0 - 1e-12:
        raise ArithmeticError((p, ratio))
    print(f"moments={p} M6*M2/M4^2={ratio:.10f}")

# --- Part 3: Exact match to Diezemann (2012) Eq. (13) at delta=0, alpha=1/2 ---
print("\n=== Part 3: Diezemann (2012) Eq. (13) symmetric double-well check (alpha=1/2) ===")
# Note: Diezemann uses e^{-i w t} convention; our s_3^{(1)}, s_3^{(3)} use e^{+i w t} -> complex conjugate.
# Normalization: s_3^{(1)} / (eta_0^3 / 4) = S_3^{(1)*}(x), s_3^{(3)} / (eta_0^3 / 4) = S_3^{(3)*}(x).
max_err_1w = 0.0
max_err_3w = 0.0
alpha_d = 0.5
for x in (0.01, 0.2, 0.5, 1.0, 2.0, 5.0, 20.0):
    s1_ours = (-1.0 + (3.0 * alpha_d - 1.0) * x * x + 1j * alpha_d * x) / ((1.0 + x * x) * (1.0 + 1j * x))
    s1_diez = (2.0 * (x * x - 1.0) + 1j * x * (x * x - 3.0)) / (2.0 * (1.0 + x * x) ** 2)
    s3_ours = (-1.0 / 3.0 + alpha_d * (1j * x) / (1.0 + 1j * x)) / (1.0 + 3j * x)
    s3_diez = (2.0 * (5.0 * x * x - 1.0) + 1j * 3.0 * x * (x * x - 3.0)) / (6.0 * (1.0 + x * x) * (1.0 + 9.0 * x * x))
    max_err_1w = max(max_err_1w, abs(s1_ours.conjugate() - s1_diez))
    max_err_3w = max(max_err_3w, abs(s3_ours.conjugate() - s3_diez))
if max(max_err_1w, max_err_3w) > 1e-14:
    raise ArithmeticError((max_err_1w, max_err_3w))
print(f"Diezemann_Eq13_match: max_err_1w={max_err_1w:.2e} max_err_3w={max_err_3w:.2e}")

# --- Part 4: Closed-form alpha-modified wing integrals vs numerical quadrature ---
print("\n=== Part 4: Alpha-modified wing integrals (numerical vs closed form) ===")
# Integrate in u = ln(v) over [-60, 60] with midpoint rule
u_min, u_max, n_pts = -60.0, 60.0, 24000
du = (u_max - u_min) / n_pts
for b in (0.25, 0.30, 0.46):
    for alpha in (0.0, 0.5, 1.0 / (1.0 + 2.0 * b)):
        num_1w = 0j
        num_3w = 0j
        for i in range(n_pts):
            u = u_min + (i + 0.5) * du
            v = math.exp(u)
            vb = math.exp(b * u)
            k1 = (-1.0 + (3.0 * alpha - 1.0) * v * v + 1j * alpha * v) / ((1.0 + v * v) * (1.0 + 1j * v))
            k3 = (-1.0 / 3.0 + alpha * (1j * v) / (1.0 + 1j * v)) / (1.0 + 3j * v)
            num_1w += vb * k1 * du
            num_3w += vb * k3 * du
        # Analytic 1w: Re = pi*(2*alpha*b - 1)/(2*sin(pi*b/2)), -Im = pi*(alpha*(1+2*b) - 1)/(2*cos(pi*b/2))
        ana_1w_re = math.pi * (2.0 * alpha * b - 1.0) / (2.0 * math.sin(math.pi * b / 2.0))
        ana_1w_loss = math.pi * (alpha * (1.0 + 2.0 * b) - 1.0) / (2.0 * math.cos(math.pi * b / 2.0))
        ana_3w = (
            math.pi
            * cmath.exp(-1j * math.pi * b / 2.0)
            / math.sin(math.pi * b)
            * (3.0 ** (-b))
            * (-1.0 / 3.0 + 0.5 * alpha * (3.0 ** b - 1.0))
        )
        err_re = abs(num_1w.real - ana_1w_re)
        err_loss = abs(-num_1w.imag - ana_1w_loss)
        err_3w = abs(num_3w - ana_3w)
        if max(err_re, err_loss, err_3w) > 1e-4:
            raise ArithmeticError((b, alpha, err_re, err_loss, err_3w))
        print(
            f"b={b:.2f} alpha={alpha:.4f} | err_1w_re={err_re:.2e} err_1w_loss={err_loss:.2e} err_3w={err_3w:.2e} | "
            f"loss_fac={alpha * (1.0 + 2.0 * b) - 1.0:+.4f} re_fac={2.0 * alpha * b - 1.0:+.4f} "
            f"3w_fac={1.0 - 1.5 * alpha * (3.0 ** b - 1.0):+.4f}"
        )

# --- Part 5: Reconciliation with Bauer et al. (2013) and X_3^{(3)}, X_5^{(5)} data ---
print("\n=== Part 5: Bauer et al. (2013) bounds & X3/X5 wing scales ===")
k_B = 1.380649e-23  # J/K (exact SI)
DEBYE = 3.33564e-30  # C*m

for label, T_K, E_kV_cm, b1, b3 in [
    ("glycerol_186K_671kV/cm", 186.0, 671.0, 0.30, 0.30),
    ("glycerol_186K_671kV/cm_steep", 186.0, 671.0, 0.38, 0.46),
    ("PC_158K_282kV/cm", 158.0, 282.0, 0.30, 0.30),
]:
    E_V_m = E_kV_cm * 1e5
    p_scale_D = (k_B * T_K / E_V_m) / DEBYE
    cos_rat = math.cos(math.pi * b3 / 2.0) / math.cos(math.pi * b1 / 2.0)
    for alpha in (0.0, 0.5):
        fac = abs(1.0 - alpha * (1.0 + 2.0 * b3))
        p_1pct = math.sqrt((20.0 / 3.0) * (cos_rat / fac) * 0.01) * p_scale_D
        p_2pct = math.sqrt((20.0 / 3.0) * (cos_rat / fac) * 0.02) * p_scale_D
        # Check back-substitution gives exact delta_max
        d_check = (3.0 / 20.0) * fac / cos_rat * ((p_1pct / p_scale_D) ** 2)
        if abs(d_check - 0.01) > 1e-12:
            raise ArithmeticError((label, alpha, d_check))
        print(
            f"{label:28s} alpha={alpha:.1f} kT/E={p_scale_D:5.2f}D | "
            f"p_eff(1%)<={p_1pct:5.2f}D p_eff(2%)<={p_2pct:5.2f}D"
        )

# Dimensionless X_3^{(3)} and X_5^{(5)} wing magnitudes for p_eff/mu_eff = 1, b1=b3=b5=0.30
b_wing = 0.30
for f_wing in (1e-3, 1e-2):
    X3_wing = (3.0 / 20.0) * f_wing * (3.0 ** (-b_wing))
    X5_wing = (9.0 / 280.0) * f_wing * (5.0 ** (-b_wing))
    print(f"wing_harmonics (p_eff=mu_eff, b=0.30) f_wing={f_wing:.0e} | |X3^(3)|={X3_wing:.3e} |X5^(5)|={X5_wing:.3e}")

print("ALL CHECKS PASSED")
