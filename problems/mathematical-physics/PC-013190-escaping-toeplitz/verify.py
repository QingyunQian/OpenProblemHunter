"""Exact Berezin moments and escaping energy mesh. SPDX-License-Identifier: Apache-2.0"""
from fractions import Fraction as Q
import sympy as s

t, h, x = s.symbols("t h x", positive=True)
# On Bargmann z^n, put t=(n+1)/k.  T(|z|^{2d}) has the eigenvalue below.
moment = [s.prod(t + j*h for j in range(d)) for d in range(5)]
polys = [1]
u = s.symbols("u")
for d in range(1,5):
    # Recursively invert the triangular moment system.
    remainder = s.Poly(s.expand(moment[d]-t**d),t)
    a = u**d - sum(remainder.nth(j)*polys[j] for j in range(d))
    polys.append(s.expand(a))
    assert s.expand(sum(s.Poly(a,u).nth(j)*moment[j] for j in range(d+1)) - t**d) == 0
    assert polys[-1].subs(h,0) == u**d
a = sum(s.binomial(3,j)*(-h**3)**j * polys[j+1] for j in range(4))
assert a.subs(h,0) == u
assert s.expand(sum(s.Poly(a,u).nth(j)*moment[j] for j in range(5))
                - t*(1-h**3*t)**3) == 0
print("Bargmann contravariant symbol:", s.expand(a))
assert s.simplify((t*(1-h**3*t)**3).subs(t,h**(-3)+x/h**2)
                  + x**3*(1+h*x)) == 0
print("Escaping-branch identity verified.")
# Test the complete auxiliary branch on [-2,2] at these k.
for k in (8, 12, 16):
    vals = []
    for r in range(-2*k**3,2*k**3+1):
        n = k**4-1+r
        T = Q(n+1,k)
        val = T*(1-T/k**3)**3
        X = Q(r,k**3)
        assert val == -X**3*(1+X/k)
        vals.append(val)
    gap = max(a-b for a,b in zip(vals,vals[1:]))
    assert vals[0] >= 4 and vals[-1] <= -4 and gap <= Q(16,k**3)
    print(f"k={k}: endpoints {vals[0]}, {vals[-1]}, k^3 times max gap {float(gap*k**3):.6f}")

for k in [8,12,16]:
    e=Q(1,k)
    for n in [0,k-1,k**4-1,k**6]:
        t=Q(n+1,k)
        assert t-e*(1+t)>=t/2-e
        assert (1-2*e)-(-t+e*(1+t))>=1-3*e
print('Relative-symbol barrier: endpoint and escaping scales verified')
