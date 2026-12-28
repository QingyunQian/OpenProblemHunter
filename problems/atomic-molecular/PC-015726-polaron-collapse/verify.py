"""Dimensionless checks of the inequalities in the proof. Python 3."""
from math import exp, dist, ceil, pi
from random import Random

def gram(x, y, L):
    return sum(exp(-(dist(a,b)/L)**2) for a in x for b in y)

rng = Random(15726)
def sample(n):
    s = 10**rng.uniform(-3, 1)
    return [[s*rng.random() for _ in range(3)] for _ in range(n)]

def check(B, N, u, v):
    x, y = sample(B), sample(N)
    a, d, e = gram(x,x,1), gram(y,y,1), gram(x,y,0.8)
    b = min(B/N, v/u)
    c = v*b-u*b*b/2
    assert u*a/2-v*e >= -c*N*N+c*(N*N-d)/2-1e-9
    assert u*a/2-v*gram(x,y,1)+v*v*d/(2*u) >= -1e-9
    return b == B/N

sat = sum(check(rng.randint(1,22),rng.randint(1,25),
                10**rng.uniform(-1,1),10**rng.uniform(-1,1))
          for _ in range(1000))
assert 0 < sat < 1000
print("checks", 1000, "boson cap active",sat)
# Explicit upper estimate, B=N, u=1, v=2, unit kinetic coefficients.
for j in (1,2,4,8,16,32,64,80):
    n = 2**(3*j)
    h = n**(-1/12)
    bound = (n*(3*pi*pi*(2**(2*j)+1)/h**2)
             + n*n*(.5-2*exp(-3*h*h))-.5*n)
    print("log2 N",3*j,"upper/N^2 %.9f"% (bound/n**2),
          "rescaled excess %.9f"%((bound/n**2+1.5)*n**(1/6)))
assert abs(bound/n**2+1.5)<1e-10
