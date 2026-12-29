"""Exact short orbit counts and independent phase tests. SPDX-License-Identifier: Apache-2.0"""
import math
from fractions import Fraction as Q
import random
import cmath

# A hyperbolic torus automorphism with trace 3, determinant one.
tr = [2,3]
for n in range(2,51):
    tr.append(3*tr[-1]-tr[-2])
points, primitive = {}, {}
for n in range(1,51):
    points[n] = tr[n]-2
    primitive[n] = points[n]-sum(primitive[d] for d in range(1,n) if n%d==0)
    assert primitive[n] % n == 0
    assert sum(Q(primitive[d], points[n]) for d in range(1,n+1) if n%d==0) == 1
    repeat = sum(Q(primitive[d]*d, points[n]) for d in range(1,n) if n%d==0)
    if n in (4,10,20,30,50):
        print(f"n={n}: primitive orbits {primitive[n]//n}, repeat variance {float(repeat):.8g}")
    if n>=20:
        assert Q(primitive[n],points[n]) > Q(999,1000)
# Haar integration for the real field, counting conjugate frequency only once.
rng=random.Random(2542)
L=7
weights=[(1-(n/L)**2)**3 for n in range(1,L)]
expect=sum(Q(primitive[n]*n,points[n])*weights[n-1]**2
           for n in range(1,L))/(2*math.pi**2*L**2)
ampl=[weights[n-1]*n/(math.pi*L*math.sqrt(points[n]))
      for n in range(1,L) for j in range(primitive[n]//n)]
num=12000
sample=sum(sum(a*math.cos(2*math.pi*rng.random()) for a in ampl)**2
           for _ in range(num))/num
assert abs(sample/expect-1)<0.05
print(f"Primitive phase variance: exact={expect:.8g}, sampled={sample:.8g}, draws={num}")
# An abstract trigonometric model with U diagonal at all Nth roots.
N=509
m=7
def trace(n):
    return N if n%N==0 else 0
for n in range(1,15):
    coefficient = (trace(n-m)-trace(n+m))/(2*N)
    assert coefficient == (0.5 if n==m else 0)
print("Single-harmonic trace defect sign and factor verified.")
