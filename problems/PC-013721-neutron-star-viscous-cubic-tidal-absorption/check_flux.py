# SPDX-License-Identifier: Apache-2.0
"""Interior strain, radial Einstein boundary power and Zerilli normalization."""
import sympy as sp

r, s, w, H, K, h = sp.symbols('r r_s omega_squared H1 K H0')
# Remainder of script uses s = r_s, w = omega^2, H = H_1, h = H_0 = H_2.


def eq(a, b):
    assert sp.cancel(a - b) == 0, (a, b)


# Rest-frame strain with physical metric perturbation minus the displayed
# Regge-Wheeler amplitudes. L=exp(Lambda/2). Angular derivatives on unit S^2.
L, W, Wp, V, Vp, j = sp.symbols('L W Wp V Vp H2')
Y = sp.Symbol('Y')
E_rad = (r*Wp-W)/(r**2*L) - j/2
E_ang = W/(r**2*L) + 3*V/r**2 - K/2
E_cross = (-Vp+2*V/r+L*W/r)/2
theta = (r*Wp+W)/(r**2*L) + 6*V/r**2 - (j+2*K)/2
b1 = L*r**2*(j-K)+6*L*V-2*r*Wp+4*W
b2 = r*Vp-2*V-L*W
b3 = L*V
eq(E_rad + 2*E_ang, theta)
eq(E_rad - theta/3, -b1/(3*r**2*L))
eq(E_cross, -b2/(2*r))
# Angular norms with z=cos(theta), norm(Y_20)=1. The common 2*pi drops out.
z = sp.Symbol("z")
Y = (3*z**2-1)/2
norm = sp.integrate(Y**2,(z,-1,1))
gradient = sp.integrate((1-z**2)*sp.diff(Y,z)**2,(z,-1,1))/norm
tf_theta = (1-z**2)*sp.diff(Y,z,2)-z*sp.diff(Y,z)+3*Y
hessian = sp.integrate(2*tf_theta**2,(z,-1,1))/norm
eq(gradient, 6)
eq(hessian, 12)
strain_sq = ((E_rad-theta/3)**2 + 2*(E_ang-theta/3)**2
             + 2*gradient*E_cross**2/(L*r)**2 + hessian*V**2/r**4)
eq(strain_sq, (b1**2+18*b2**2+72*b3**2)/(6*r**4*L**2))
print("strain and angular norms passed")

# Vacuum equations for amplitudes at an arbitrary radius outside the star.
f = 1-s/r
ph = sp.diff(f,r)/f
Hp = (h+K)/f-ph*H
Kp = h/r+3*H/r**2+(ph/2-1/r)*K
hp = Kp-ph*h-w*H/f
rr = 2*w*H/(r*f)-(ph/2+1/r)*Kp+hp/r+(2/(f*r**2)-w/f**2)*K-2*h/(f*r**2)
h0 = sp.factor(sp.solve(rr,h)[0])


def dr(expr):
    return sp.factor((sp.diff(expr,r)+sp.diff(expr,H)*Hp+sp.diff(expr,K)*Kp).subs(h,h0))


def wedge(x,y):
    # Im(x* y) divided by Im(K* H), for real linear combinations of K and H.
    return sp.diff(x,K)*sp.diff(y,H)-sp.diff(x,H)*sp.diff(y,K)


psi = -2*(r*r*K-(r-s)*H)/(4*r+3*s)
eq(psi, -r/3*(K+2*f/(4+3*s/r)*(h-r*Kp)))
dpsi = dr(psi)
given = ((8*r**4-12*r**3*s-3*r**2*s**2)*K
         -(24*r**3-12*r**2*s-6*r*s**2-6*s**3)*H)/(r*(r-s)*(4*r+3*s)**2)
eq(dpsi, given)
potential = (96*r**3+48*r**2*s+36*r*s**2+9*s**3)/(r**3*(4*r+3*s)**2)
eq(dr(f*dpsi)+(w/f-potential)*psi, 0)
jf = sp.factor(f*wedge(psi,dpsi))
eq(jf, 2*(r-s)/(4*r+3*s))
print("Zerilli dictionary, radial potential and Wronskian passed")

# Mixed principal curvatures of the timelike r=constant tube. e is a
# perturbation parameter, angular metric suppressed, outward proper normal.
e = sp.Symbol("e")
gtt = -f*(1+e*h)
gtt_r = -sp.diff(f,r)*(1+e*h)-e*f*hp
gaa = r**2*(1-e*K)
gaa_r = 2*r*(1-e*K)-e*r**2*Kp
inv_lapse = 1+e*h/2  # divided by sqrt(f)
kt = inv_lapse*(gtt_r-2*e*w*H)/(2*gtt)
ka = inv_lapse*gaa_r/(2*gaa)
curv_t = sp.cancel(sp.diff(kt,e).subs(e,0))
curv_a = sp.cancel(sp.diff(ka,e).subs(e,0))
eq(curv_t, (hp+2*w*H/f+h*ph/2)/2)
eq(curv_a, (-Kp+h/r)/2)
u = h/2-K
P = (curv_a+u/r).subs(h,h0)
Q = (curv_a+curv_t+(1/r+ph/2)*u).subs(h,h0)
flux = sp.factor(r**2*f*(wedge(P,h0)-wedge(Q,K)))
eq(flux, 3*jf)
print("timelike boundary power / [omega Im(K* H1)/(16 pi G)]:", flux)

point = {r:3,s:1,w:sp.Rational(1,18),K:1,H:sp.I}
eq(h0.subs(point), sp.Rational(11,20))
wr = (2*sp.I*jf).subs(point)
eq(wr, 8*sp.I/15)
eq((-4*sp.I*flux).subs(point), -16*sp.I/5)
eq(sp.Rational(1,6)/(sp.Rational(3,16)), sp.Rational(8,9))
print("review point W_Z =", wr, "and J_vac =", -6*wr)
print("integrated coefficient = 8*pi*G*omega/9")
