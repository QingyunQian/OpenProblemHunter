"""Exact finite-dimensional checks for PC-5313. SPDX-License-Identifier: Apache-2.0"""
from sympy import I, Matrix, symbols, simplify, diag, eye, sqrt, exp, log, diff

m, z, t = symbols("m z t", nonzero=True)
pair = Matrix([[m * z, I * t], [I * t, m / z]])
assert simplify(pair.det() - (m * m + t * t)) == 0
for p in range(5):
    for n in range(5):
        D = diag(pair, pair.subs(t, 2 * t), *([m * z] * p), *([m / z] * n))
        assert simplify(D.det() / D.subs(z, 1).det() - z ** (p - n)) == 0
print("Paired-mode and 25 signed-index determinant checks passed.")

# A nonzero weak rephasing invariant with an independent determinant phase.
omega = (-1 + I * sqrt(3)) / 2
V = Matrix([[omega ** (i * j) for j in range(3)] for i in range(3)]) / sqrt(3)
assert (V.H * V - eye(3)).applyfunc(simplify) == Matrix.zeros(3)
J = (V[0, 0] * V[1, 1] * V[0, 1].conjugate() * V[1, 0].conjugate()).expand().as_real_imag()[1]
assert J == sqrt(3) / 18
Y = V * diag(1, 2, 3)
Yp = Y * diag(z, 1, 1)
assert simplify(Yp.det() / Y.det() - z) == 0
assert (Yp * Yp.H.subs(z.conjugate(), 1 / z) - Y * Y.H).applyfunc(simplify) == Matrix.zeros(3)
print("Weak invariant J =", J, "with left mass squares unchanged.")

# Three nonempty sectors: Fourier coefficient ratio recovers the unit phase,
# and mixed derivative at (phi, j) = (0, 0) equals -Var_0(Q).
am1, a0, a1 = symbols("a_m1 a_0 a_1", positive=True)
P = am1 / z + a0 + a1 * z
assert simplify((a1 * z / P) / (a0 / P) * a0 / a1 - z) == 0

phi, j = symbols("phi j", real=True)
G = (am1 * exp(-I * (phi + j)) + a0 + a1 * exp(I * (phi + j))) / (
    am1 * exp(-I * phi) + a0 + a1 * exp(I * phi)
)
mixed_deriv = simplify(diff(log(G), phi, j).subs({phi: 0, j: 0}))
Z0 = am1 + a0 + a1
mean_Q = (a1 - am1) / Z0
mean_Q2 = (a1 + am1) / Z0
var_Q = simplify(mean_Q2 - mean_Q**2)
assert simplify(mixed_deriv + var_Q) == 0

# UV phase-locked locus check: when UV symmetry/dynamics fixes alpha = -(theta_UV + arg det M_light)
# so phi_tot = 0, G_phi(j) reduces identically to the fixed-zero functional G_0(j).
theta_uv, arg_M = symbols("theta_UV arg_M", real=True)
alpha_locked = -(theta_uv + arg_M)
phi_locked = simplify(theta_uv + arg_M + alpha_locked)
assert phi_locked == 0
assert simplify(G.subs(phi, phi_locked) - G.subs(phi, 0)) == 0
print("Normalized sector ratio recovers the unit phase and d_phi d_j log G|_{0,0} = -Var_0(Q).")
print("UV phase-locked locus (phi = 0) reduces identically to the fixed-zero functional G_0(j).")
