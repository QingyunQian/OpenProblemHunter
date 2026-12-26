# SPDX-License-Identifier: Apache-2.0
"""Check the analytic derivatives, lift and invariant crosscut numerically."""
import numpy as np
from scipy.integrate import solve_ivp
from math import pi, sin, cos, sqrt
q, c, tau = 3, .25, .08
k = 2*pi*q

def vel(t, v):
    x, y = v
    r, s = 2*y-1, sin(k*x)
    return [s*(1-r*r)*(c*s-4*r-5*c*s*r*r)/8,
            -k*cos(k*x)*(1-r*r)**2*(1+2*c*r*s)/16]

def lifted(v):
    ans = solve_ivp(vel,(0,tau),v,method='DOP853',atol=2e-14,rtol=2e-13)
    assert ans.success
    return ans.y[:, -1] + (1/q,0)

def jac(v):
    e = 2e-6*np.eye(2)
    return np.column_stack([(lifted(v+d)-lifted(v-d))/(4e-6) for d in e])

for i in range(2):
    s = (-1)**i
    r = 2*c*s/(4+sqrt(16+20*c*c))
    xy = np.array([(1+2*i)/(4*q), (1+r)/2])
    z, m = xy.copy(), np.eye(2)
    for j in range(q):
        m = jac(z)@m
        z = lifted(z)
    assert max(abs(z-xy-(1,0))) < 1e-11
    assert abs(np.trace(m)) < 2 and abs(np.linalg.det(m)-1)<2e-8
    print('action, lifted advance, trace',*(round(b,7) for b in [xy[1], z[0]-xy[0], np.trace(m)]))
v = np.array([jac([1/(4*q),y])[0,1] for y in (.05,.5,.95)])
assert min(v[0],v[2])>0>v[1]
print("one-step twist samples", np.round(v,7))
z = np.array([0., .5])
for i in range(12):
    w = lifted(z)
    assert abs(w[0]-(i+1)/q)<1e-10 and 0<w[1]<z[1]
    z = w
print("last crosscut height",round(z[1],7))
