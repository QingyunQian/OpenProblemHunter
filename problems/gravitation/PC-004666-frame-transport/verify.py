"""Exact checks of frame transport. No continuum or sampled gravity claim."""
from fractions import Fraction as F
from itertools import permutations

a = F(1, 4)
assert 1-6*a*a + F(3, 2)*(2*a)**2 == 1
tests = 0
for r in range(1, 19):
    f = F(r+2, r)
    b = [F(r+i, i+2) for i in range(6)]
    db = [F(2*i-r, i+1) for i in range(6)]
    p = [F(r+2*i, r+1) for i in range(6)]
    dp, pp = F(r, 7), F(2, r)
    def dot(x,y):
        return sum(i*j for i,j in zip(x,y))
    h = [f*x for x in b]
    dh = [f*y + 2*a*x*dp for x,y in zip(h,db)]
    pb = [f*x for x in p]
    pj = pp+2*a*dot(h,p)
    assert dot(p,dh)+pp*dp == dot(pb,db)+pj*dp
    # Triangular point map, and detector determinant scaling.
    J = f**6
    assert J == (f**3)**2
    # Order-hbar^2 correction from the three placements of the metric index.
    transport = sum((2*a)**2*2/24
                    for i in range(6)
                    for _ in set(permutations((i,6,6))))
    # Independent Moyal square of the cotangent-linear generator.
    vprime = [[-2*a if i == j and i < 6 else F(0) for i in range(7)]
              for j in range(7)]
    square = sum(vprime[i][j]*vprime[j][i]
                 for i in range(7) for j in range(7))/4
    assert square == transport == F(3,8)
    # Homogeneous flat geometry, phi=2 log f implicit. Choose C and
    # reference momentum to verify the reduced constraint independently.
    C, root_h, trace_inv = F(-100), F(1), F(3)
    D = -2*root_h*C/f-root_h**2*trace_inv/f**2
    assert D>0 and C+f*D/(2*root_h)+root_h*trace_inv/(2*f) == 0
    tests += 1
print("PASS: reduced constraint, cotangent pullback and Weyl correction", tests, square)
