"""PC-2352. Python 3 standard library. SPDX-License-Identifier: Apache-2.0"""
from math import sqrt, sin, cos, log, pi, acos
from cmath import exp

# Table 2 of arXiv:2510.01312, MS-bar, 2024 inputs
s, b = 2.22e-4, 1.130e-2
r = sqrt(s / b)
u = 2*(1+r) + sqrt(3*(1+4*r+r*r))
d = s/(u*u)
z = [3*t/(u+1+r) for t in [u, 1, r]]
angle = acos((z[0]-1)/sqrt(2))
assert 0 < angle < pi/3
for i, zi in enumerate(z):
    assert zi > 0 and abs(zi-(1+sqrt(2)*cos(angle-i*2*pi/3))) < 1.e-13
assert abs(sum(x*x for x in z)-6) < 1.e-13
g = s*z[1]**2
for x, y in zip(z, (d, s, b)):
    assert abs(g/x**2-y) < 1.e-14
print(f"phi={angle:.9f} rad, cos(3 phi)={cos(3*angle):.9f}, common g={g:.9g}")
print("z =", *(f"{x:.8f}" for x in z))
print(f"100 TeV  y_d={d:.8g}, (y_d-1.12e-5)/2e-7 = {(d-1.12e-5)/2e-7:.4f}")
assert abs(d - 1.12e-5) < 2.e-7

# Independent check of one-loop ratio transport, keeping the full CKM
# matrix at its high-scale value. Up and down traces cancel in ratios.
a, h, t, delta = .22705, .04394, .00388, 1.139
c1,c2,c3 = cos(a),cos(h),cos(t)
s1,s2,s3 = sin(a),sin(h),sin(t)
e = exp(1j*delta)
V = [[c1*c3,s1*c3,s3/e],
     [-s1*c2-c1*s2*s3*e,c1*c2-s1*s2*s3*e,s2*c3],
     [s1*s2-c1*c2*s3*e,-c1*s2-s1*c2*s3*e,c2*c3]]
up = [5.07e-6,2.57e-3,.7309]
down = [d,s,b]
# Leading-log integration with endpoint interpolation of y_t^2.
def ratios(low, top, b_low, centers, errors):
    upsq = [up[0]**2, up[1]**2, (up[2]**2+top**2)/2]
    q = [x*x-sum(y*abs(v[i])**2 for y,v in zip(upsq,V)) for i,x in enumerate(down)]
    dt = log(low/100)*1.5/(16*pi*pi)
    pred = [x/b*exp(dt*(q[i]-q[2])).real for i,x in enumerate(down)]
    print(f"{low} TeV  d/b={pred[0]:.8g} s/b={pred[1]:.8g} (leading log)")
    for i in (0,1):
        assert abs(pred[i]*b_low-centers[i]) < errors[i]
ratios(10,.7880,.01246,[1.22e-5,2.42e-4],[2e-7,3e-6])
ratios(1,.8616,.01401,[1.35e-5,2.68e-4],[2e-7,3e-6])
