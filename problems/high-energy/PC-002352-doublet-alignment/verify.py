"""PC-2352. Python 3 + SymPy verification. SPDX-License-Identifier: Apache-2.0"""
from math import sqrt, sin, cos, log, pi, acos
from cmath import exp
import sympy as sp

# 1. Exact symbolic check of the general-coefficient family z_j(a) = |w|^2 + a Re(w^2 e^{-2pi i j/3})
a_sym, rw, phi_sym = sp.symbols("a r_w phi", real=True, positive=True)
z_gen = [rw**2 * (1 + a_sym * sp.cos(phi_sym - 2 * sp.pi * j / 3)) for j in range(3)]
sum_z = sp.trigsimp(sum(z_gen))
sum_z2 = sp.trigsimp(sum(zj**2 for zj in z_gen))
K_gen = sp.simplify(sum_z2 / sum_z**2)
assert sp.simplify(sum_z - 3 * rw**2) == 0
assert sp.simplify(K_gen - (sp.Rational(1, 3) + a_sym**2 / 6)) == 0
assert sp.solve(sp.Eq(K_gen, sp.Rational(2, 3)), a_sym) == [sp.sqrt(2)]

# General symmetric 2x2 tensor Frobenius isometry check: sum z_j(a)^2 - 6 tr(T^2)
t11, t22, t12 = sp.symbols("t11 t22 t12", real=True)
T_mat = sp.Matrix([[t11, t12], [t12, t22]])
trT = T_mat.trace()
re_w2, im_w2 = t11 - t22, 2 * t12
z_T = [
    trT + a_sym * (re_w2 * sp.cos(2 * sp.pi * j / 3) + im_w2 * sp.sin(2 * sp.pi * j / 3))
    for j in range(3)
]
iso_diff = sp.simplify(sum(zj**2 for zj in z_T) - 6 * (T_mat * T_mat).trace())
assert sp.simplify(iso_diff - sp.Rational(3, 2) * (a_sym**2 - 2) * ((t11 - t22) ** 2 + 4 * t12**2)) == 0

# 2. Jacobian determinant of the 8 alignment equations at the aligned minimum (r_w=1, A_j=1/z_j, B_j=1/z_j^2)
A0, A1, A2, B0, B1, B2, C_sym = sp.symbols("A0 A1 A2 B0 B1 B2 C", real=True)
z_sq = [rw**2 * (1 + sp.sqrt(2) * sp.cos(phi_sym - 2 * sp.pi * j / 3)) for j in range(3)]
eqs = sp.Matrix(
    [
        rw**2 - 1,
        rw**6 * sp.cos(3 * phi_sym) - C_sym,
        z_sq[0] * A0 - 1,
        z_sq[1] * A1 - 1,
        z_sq[2] * A2 - 1,
        z_sq[0] * B0 - A0,
        z_sq[1] * B1 - A1,
        z_sq[2] * B2 - A2,
    ]
)
vars_vec = [rw, phi_sym, A0, A1, A2, B0, B1, B2]
J_mat = eqs.jacobian(vars_vec)
subs_min = {
    rw: 1,
    A0: 1 / z_sq[0].subs(rw, 1),
    A1: 1 / z_sq[1].subs(rw, 1),
    A2: 1 / z_sq[2].subs(rw, 1),
    B0: 1 / z_sq[0].subs(rw, 1) ** 2,
    B1: 1 / z_sq[1].subs(rw, 1) ** 2,
    B2: 1 / z_sq[2].subs(rw, 1) ** 2,
}
z_at_1 = [zj.subs(rw, 1) for zj in z_sq]
det_J = sp.simplify(J_mat.subs(subs_min).det())
assert sp.simplify(det_J + 6 * sp.sin(3 * phi_sym) * (z_at_1[0] * z_at_1[1] * z_at_1[2]) ** 2) == 0

# 3. Exact first-order spoiling of K_inv by a symmetry-allowed universal Yukawa y_0 delta_ij
z0s, z1s, z2s, g_sym, y0_sym = sp.symbols("z0 z1 z2 g y0", positive=True)
zs_sym = [z0s, z1s, z2s]
xs_pert = [1 / sp.sqrt(g_sym / zk**2 + y0_sym) for zk in zs_sym]
K_pert = sum(xk**2 for xk in xs_pert) / sum(xs_pert) ** 2
dK_dy0 = sp.simplify(sp.diff(K_pert, y0_sym).subs(y0_sym, 0))
expected_dK = -sum(
    zs_sym[i] * zs_sym[j] * (zs_sym[i] + zs_sym[j]) * (zs_sym[i] - zs_sym[j]) ** 2
    for i in range(3)
    for j in range(3)
) / (2 * g_sym * sum(zs_sym) ** 3)
assert sp.simplify(dK_dy0 - expected_dK) == 0

print("PASS: symbolic K_inv(a) =", K_gen, "(equals 2/3 iff a^2 = 2)")
print("PASS: symbolic Jacobian det at minimum = -6*sin(3*phi)*(z0*z1*z2)^2 != 0 on (0, pi/12)")
print("PASS: universal Yukawa perturbation dK_inv/dy0|_{y0=0} < 0 strictly for non-degenerate z_j")

# 4. Numerical matching at 100 TeV (Table 2 of arXiv:2510.01312, MS-bar, 2024 inputs)
s, b = 2.22e-4, 1.130e-2
r = sqrt(s / b)
u = 2 * (1 + r) + sqrt(3 * (1 + 4 * r + r * r))
d = s / (u * u)
z = [3 * t / (u + 1 + r) for t in [u, 1, r]]
angle = acos((z[0] - 1) / sqrt(2))
assert 0 < angle < pi / 3
for i, zi in enumerate(z):
    assert zi > 0 and abs(zi - (1 + sqrt(2) * cos(angle - i * 2 * pi / 3))) < 1.0e-13
assert abs(sum(x * x for x in z) - 6) < 1.0e-13
g = s * z[1] ** 2
for x, y in zip(z, (d, s, b)):
    assert abs(g / x**2 - y) < 1.0e-14
dK_bench = float(
    expected_dK.subs({z0s: z[0], z1s: z[1], z2s: z[2], g_sym: g})
)
assert dK_bench < -1.0e3
print(f"phi={angle:.9f} rad, cos(3 phi)={cos(3*angle):.9f}, common g={g:.9g}")
print("z =", *(f"{x:.8f}" for x in z))
print(f"100 TeV  y_d={d:.8g}, (y_d-1.12e-5)/2e-7 = {(d-1.12e-5)/2e-7:.4f}")
print(f"100 TeV  dK_inv/dy0|_{{y0=0}} = {dK_bench:.6g} (nonzero; spoils K_inv=2/3)")
assert abs(d - 1.12e-5) < 2.0e-7

# Independent check of one-loop ratio transport, keeping the full CKM
# matrix at its high-scale value. Up and down traces cancel in ratios.
a, h, t, delta = 0.22705, 0.04394, 0.00388, 1.139
c1, c2, c3 = cos(a), cos(h), cos(t)
s1, s2, s3 = sin(a), sin(h), sin(t)
e = exp(1j * delta)
V = [
    [c1 * c3, s1 * c3, s3 / e],
    [-s1 * c2 - c1 * s2 * s3 * e, c1 * c2 - s1 * s2 * s3 * e, s2 * c3],
    [s1 * s2 - c1 * c2 * s3 * e, -c1 * s2 - s1 * c2 * s3 * e, c2 * c3],
]
up = [5.07e-6, 2.57e-3, 0.7309]
down = [d, s, b]


# Leading-log integration with endpoint interpolation of y_t^2.
def ratios(low, top, b_low, centers, errors):
    upsq = [up[0] ** 2, up[1] ** 2, (up[2] ** 2 + top**2) / 2]
    q = [x * x - sum(y * abs(v[i]) ** 2 for y, v in zip(upsq, V)) for i, x in enumerate(down)]
    dt = log(low / 100) * 1.5 / (16 * pi * pi)
    pred = [x / b * exp(dt * (q[i] - q[2])).real for i, x in enumerate(down)]
    print(f"{low} TeV  d/b={pred[0]:.8g} s/b={pred[1]:.8g} (leading log)")
    for i in (0, 1):
        assert abs(pred[i] * b_low - centers[i]) < errors[i]


ratios(10, 0.7880, 0.01246, [1.22e-5, 2.42e-4], [2e-7, 3e-6])
ratios(1, 0.8616, 0.01401, [1.35e-5, 2.68e-4], [2e-7, 3e-6])
