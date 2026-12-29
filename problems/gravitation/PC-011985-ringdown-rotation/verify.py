# SPDX-License-Identifier: Apache-2.0
"""Continued phases and physical nodal loci of the two London ringdown fits."""
import numpy as np
from numpy.polynomial import Polynomial as Poly


def f(r, p):
    return r*np.exp(1j*p)


def amp(mode, d, a, s):
    # Divide out eta, strictly positive for physical mass pairs.
    n = (1-d**2)/4
    if mode == 32:
        c = (f(2.5707,4.1427)*n + f(9.4216,.8076)*n**2
             + f(.2104,4.9043)*a**2 + f(.4417,5.4544)*a*d
             + f(.9439,1.7614)*d**2)
        b = f(.5973,2.1816)*n
    else:
        c = (f(1.3284,2.6831)*d**2 + f(1.1619,.4142)*d**3
             + f(42.3575,6.1418)*n**4)
        b = (f(1.2790,4.7226)*a**2*d + f(1.2387,4.5616)*a**3
             + f(1.2909,2.8120)*d**3)
    return c+s*b


def path(m, s1, s2):
    d = Poly([0., 1.])
    a = ((1+d)*s1-(1-d)*s2)/2
    s = ((1+d)*s1+(1-d)*s2)/2
    return amp(m, d, a, s)


def rotation(m, s1, s2):
    p = path(m, s1, s2)
    roots = p.roots()
    d = np.linspace(0, 7/9, 20001)
    z = p(d)
    speed = (p.deriv()(d)/z).imag
    terms = sum(t.imag/abs(d-t)**2 for t in roots)
    np.testing.assert_allclose(speed, terms, rtol=1e-7, atol=1.e-7)
    i = np.argmax(abs(speed))
    delta = d[i]
    approx = (np.sum(speed)-.5*(speed[0]+speed[-1]))*d[1]
    angle = np.unwrap(np.angle(z))
    change = angle[-1]-angle[0]
    assert abs(approx-change) < .0001
    lo,hi = np.searchsorted(d,[max(0,delta-.05),min(7/9,delta+.05)])
    selected = min(roots, key=lambda t: abs(t-delta))
    print("spins", s1,s2, "peak d, q, speed, |P|, total angle, local angle",
          *[round(r,5) for r in (delta,(1+delta)/(1-delta),speed[i],
                                abs(z[i]), change, angle[hi]-angle[lo])],
          "root",np.round(selected,5))


def nodes(m,d):
    a = Poly([0.,1.])
    c = amp(m,d,a,0)
    b = amp(m,d,a,1)-c
    ratio = (c*Poly(np.conj(b.coef)))
    for r in Poly(ratio.coef.imag).roots():
        if abs(r.imag)>1e-8 or abs(r.real)>1 or abs(b(r.real))<1e-9:
            continue
        a = r.real
        s = (-c(a)/b(a)).real
        u = (s+a)/(1+d)
        v = (s-a)/(1-d)
        if max(abs(u),abs(v))>1:
            continue
        assert abs(amp(m,d,a,s))<1e-9
        det = ((c.deriv()(a)+s*b.deriv()(a)).conjugate()*b(a)).imag
        phi = np.linspace(0,2*np.pi,513)
        radius = min(1e-3, (1-max(abs(u),abs(v)))*(1-d)/2)
        vals = amp(m,d,a+radius*np.cos(phi),s+radius*np.sin(phi))
        phases = np.unwrap(np.angle(vals))
        winding = round((phases[-1]-phases[0])/(2*np.pi))
        assert winding==np.sign(det)
        print("node, d, a, s, spins, Jacobian, index",
              *[round(t,6) for t in (d,a,s,u,v,det)],winding)


for m in (32,44):
    print("Mode",m)
    for u,v in [(0,0),(-.4,-.4),(.4,.4),(-.8,-.8),(.8,.8),(.3,-.3),(-.3,.3)]:
        rotation(m,u,v)
    for d in [0,.05,.1,.15,.2,.25,.3,.35,.4,.45,.5,.55,.6,.7]:
        nodes(m,d)
