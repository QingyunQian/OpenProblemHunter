"""Exact checks of the cut projection, non-constant cut boost law, orbital correction, and origin cocycle."""
import sympy as s

# 1. Projected connection coefficient on constant-u Bondi spheres
z, N, D, Q, V = s.symbols("z N D Q V")
# z=1/r, D=div C, Q=grad |C|^2, V=C div C
zeta = z*z*Q/32 - z*D/2 - z*z*V/2 - 3*z*z*(2*N/3 - Q/16 - V/2)/2
assert s.expand(zeta - (-z*D/2 + z*z*(-N + Q/8 + V/4))) == 0
assert s.expand(-zeta + z*z*Q/16 - z*D/2 - z*z*(N - Q/16 - V/4)) == 0
print("projected connection coefficient OK")

# 2. Exact normal-component identity tau_i[F] = F*n_i + (D^A n_i)(D_A F) = F_0*n_i + F_i
# for any Poincare cut F(n) = F_0 + F_vec . n on the unit sphere S^2
F0 = s.Symbol("F0", real=True)
Fv = s.Matrix(s.symbols("F1:4", real=True))
nv = s.Matrix(s.symbols("n1:4", real=True))
# On S^2, (D^A n_i)(D_A n_j) = delta_{ij} - n_i n_j, so (D^A n_i)(D_A F) = F_i - (F.n) n_i
for i in range(3):
    tau_i = (F0 + Fv.dot(nv)) * nv[i] + (Fv[i] - Fv.dot(nv) * nv[i])
    assert s.expand(tau_i - (F0 * nv[i] + Fv[i])) == 0
print("non-constant cut normal multiplier tau_i[F] = F0*n_i + F_i OK")

# 3. Exact non-axisymmetric integration-by-parts cancellation of the O(r'^{-2}) geometric shift
#    int_{S^2} (D^A n_i) [ -rho d_A + C_A^B D_B rho + (Lie_{D rho} d)_A ] dOmega = 0
#    for ALL 9 pairs (i, j) with rho = n_j and general non-axisymmetric spin-weight-2 shear (C_+, C_x)!
# Parameterize S^2 by x = cos(th) in [-1, 1], ph in [0, 2*pi] (polynomial in x -> exact & fast).
x, ph = s.symbols("x ph", real=True)
s2 = 1 - x**2
st = s.sqrt(s2)  # sin(th)
A1, A2, B1, B2 = s.symbols("A1 A2 B1 B2", real=True)
# Smooth non-axisymmetric spin-weight +-2 shear components in orthonormal frame (e_th, e_ph):
# Note C_+ + i C_x = sin^2(th) * smooth(cos th, sin th e^{+-i ph})
cp = s2 * (A1 * x * s.cos(ph) + A2 * s.sin(2*ph) + B1 * x)
cx = s2 * (B2 * x * s.sin(ph) + A1 * s.cos(2*ph) + B1 * x**2)
# Use d/dth = -st * d/dx, cot(th) = x / st:
# d_th = -st * d_x(cp) + 2*(x/st)*cp + d_ph(cx)/st  (so st * d_th = -s2*d_x(cp) + 2*x*cp + d_ph(cx))
# d_ph = -s2 * d_x(cx) + 2*x*cx - d_ph(cp)
# Note: in (x, ph) coordinates, dx = -st dth, so d_x_comp = -d_th / st, and d_up_x = -st * d_th = s2*d_x(cp) - 2*x*cp - d_ph(cx)!
# Let us keep (th, ph) components expressed algebraically via st, using d_th(expr) = -st * diff(expr, x):
def dth(e):
    return -st * s.diff(e, x)

d_th = s.simplify(dth(cp) + 2 * (x / st) * cp + s.diff(cx, ph) / st)
d_ph = s.simplify(st * dth(cx) + 2 * x * cx - s.diff(cp, ph))
n_vec = [st * s.cos(ph), st * s.sin(ph), x]

for i in range(3):
    for j in range(3):
        ni, rho = n_vec[i], n_vec[j]
        Dni_up = (dth(ni), s.diff(ni, ph) / s2)
        v_th, v_ph = dth(rho), s.diff(rho, ph) / s2
        # Lie derivative (Lie_v d)_A in (th, ph) coordinates:
        Ld_th = v_th * dth(d_th) + v_ph * s.diff(d_th, ph) + dth(v_th) * d_th + dth(v_ph) * d_ph
        Ld_ph = v_th * dth(d_ph) + v_ph * s.diff(d_ph, ph) + s.diff(v_th, ph) * d_th + s.diff(v_ph, ph) * d_ph
        Dr_th, Dr_ph = dth(rho), s.diff(rho, ph)
        CDr_th = cp * Dr_th + (cx / st) * Dr_ph
        CDr_ph = (cx * st) * Dr_th - cp * Dr_ph
        T_th = -rho * d_th + CDr_th + Ld_th
        T_ph = -rho * d_ph + CDr_ph + Ld_ph
        # Area element dOmega = sin(th) dth dph = dx dph! Integrate ph first (kills odd trig), then x in [-1, 1]:
        ig = s.expand(Dni_up[0] * T_th + Dni_up[1] * T_ph)
        ig_ph = s.simplify(s.integrate(ig, (ph, 0, 2 * s.pi)))
        val = s.simplify(s.integrate(ig_ph, (x, -1, 1)))
        assert val == 0, f"Nonzero shift for ({i},{j}): {val}"
print("all 9/9 non-axisymmetric geometric null-cone shift integrals = 0 OK")

# 4. Independent finite-translation Schwarzschild check in Bondi coordinates (u', r', x')
#    Under u = u' + (a0 - a*x) - a^2*(1-x^2)/(2*r') + ..., verifies N'_x = -3*M*a and k'_z = -M*a
M_s, a0_s, a_s = s.symbols("M a0 a", real=True)
f_s = a0_s - a_s * x
X1 = a_s * s2
U1 = -a_s**2 * s2 / 2
R0 = a_s * x
X2 = s.Rational(3, 2) * a_s**2 * x * (x**2 - 1)
U2 = a_s**3 * x * (1 - x**2) / 2
R1 = a_s**2 * (1 - x**2) / 2
X3 = a_s**3 * (-5*x**4 + 6*x**2 - 1) / 2
u_e = s.Symbol("up") + f_s + U1*z + U2*z**2
r_e = 1/z + R0 + R1*z
x_e = x + X1*z + X2*z**2 + X3*z**3
def pull_sch(c1, c2):
    du1, dr1, dx1 = c1(u_e), c1(r_e), c1(x_e)
    du2, dr2, dx2 = c2(u_e), c2(r_e), c2(x_e)
    return -(1 - 2*M_s/r_e)*du1*du2 - (du1*dr2 + dr1*du2) + (r_e**2 / (1 - x_e**2))*dx1*dx2
d_up = lambda e: s.diff(e, s.Symbol("up"))
d_rp = lambda e: -z**2 * s.diff(e, z)
d_x  = lambda e: s.diff(e, x)
assert s.simplify(s.series(pull_sch(d_rp, d_rp), z, 0, 4).removeO()) == 0
assert s.simplify(s.series(pull_sch(d_rp, d_x), z, 0, 3).removeO()) == 0
Wx_s = s.series(pull_sch(d_up, d_x) / pull_sch(d_x, d_x), z, 0, 4).removeO()
N_x_sch = s.simplify(s.Rational(3, 2) * Wx_s.coeff(z, 3) / s2)
assert N_x_sch == -3 * M_s * a_s
kz_sch = s.integrate(s.Rational(1, 4) * s2 * N_x_sch, (x, -1, 1))
assert kz_sch == -M_s * a_s
print("finite-translation Schwarzschild Bondi pullback (N'_x = -3Ma, k'_z = -Ma) OK")

# 5. Orbital completion, finite-radius cancellation, and Poincare cocycle J' = J - a ^ P
def vec(name):
    return s.Matrix(s.symbols(name + "0:3"))
a, p, j, K, w, U = map(vec, "apjKwU")
E, t, r = s.symbols("E t r", nonzero=True)
def check(value):
    assert all(s.cancel(v) == 0 for v in value)
raw = K + r * U
spin = E * j - K.cross(p)
rawj = (spin + raw.cross(p)) / E
x_orb = (K - raw) / E
check(rawj + x_orb.cross(p) - j)
kp = K - E * a + t * p
jp = (spin + kp.cross(p)) / E
check(jp - j + a.cross(p))
assert s.expand(jp.dot(p) - j.dot(p)) == 0
print("divergent orbital removal and all four translation components OK")

# 6. Infinitesimal generator translation signs on the unit sphere
n = s.Matrix([s.Rational(2, 3), s.Rational(-1, 3), s.Rational(2, 3)])
assert n.dot(n) == 1
f = t - a.dot(n)
for i in range(3):
    e = s.eye(3)[:, i]
    dy = e - n[i] * n
    rot = -e.cross(n)
    assert s.expand(-dy.dot(a) + n[i] * f - (-a[i] + t * n[i])) == 0
    assert s.expand(-rot.dot(a) + a.cross(n)[i]) == 0
print("generator translation signs OK")

# 7. Radiating shear on a tilted cut. x = cos(theta), det(q)=1.
# C^{xx}=w A, C^{phi phi}=-A. The two Christoffel terms cancel.
x, u, v, a, M = s.symbols("x u v a M", real=True)
w=(1-x**2)**2
A=u+u**2/2
C=w*A
assert s.cancel(x*C/(1-x**2)-x*(1-x**2)*A)==0
def dd(B):
    return s.diff(B,x,2)
F=a*x
Cp=C.subs(u,v-F)
# Only the value of the original m on u=0 is used.
at=lambda z:s.expand(z.subs(v,F))
naive=M+at(dd(Cp)-dd(C).subs(u,v-F))/4
news=s.diff(Cp,v)
corrected=naive+at(s.diff(F,x)*s.diff(news,x)/2
                    +s.diff(F,x)**2*s.diff(news,v)/4)
modified=naive-at(dd(Cp))/4
assert s.expand(corrected-M)==s.expand(modified-M)==0
mean=lambda z:s.integrate(z,(x,-1,1))/2
assert s.expand(mean(naive-M)-2*a**2/15)==0
assert s.expand(mean(x*naive)-4*a/15)==0
print("raw tilted-cut energy, z-momentum errors",mean(naive-M),mean(x*naive))
print("after news correction",mean(corrected-M),mean(x*corrected))
# General non-affine cut tests the Hessian term as well as the gradient.
F=x+x**2/3
Cp=C.subs(u,v-F)
news=s.diff(Cp,v)
graph=dd(at(Cp))-at(dd(Cp))
chain=at(2*s.diff(F,x)*s.diff(news,x)+s.diff(F,x)**2*s.diff(news,v)
         +s.diff(F,x,2)*news)
assert s.expand(graph-chain)==0
print("non-affine graph chain rule OK")
