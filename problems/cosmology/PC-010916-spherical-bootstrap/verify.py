"""Exact finite dual certificates. All variables denote moments of real modes."""
from sympy import Matrix, Rational as Q, symbols, eye, ones, factor

def test(d, Delta, U):
    n = d+1
    a = d-Delta
    b = Delta/(3*a)
    c = 4*a*Delta/3
    g = Q(d*d,4)
    assert g > c
    # m = <x^4>, z = sum <x^2 y_i^2>, t = sum <y_i^2 y_j^2>
    m, z, t = symbols("m z t")
    ward = 3*a*z - Delta*m
    objective = m + 2*z + t
    v = Matrix([-b,1])
    S = Matrix([[m,z],[z,t]])
    # dual identity for m at fixed <(x^2+|y|^2)^2>
    assert factor(objective-(1+b)**2*m-(v.T*S*v)[0]
                  -2*(1+b)/(3*a)*ward) == 0
    # independently check a rotation-invariant truncated crossing matrix
    # saturating the dual bound, x^2=1, y uniform on a sphere of radius sqrt(b)
    q = b**2/(n*(n+2))
    B = Matrix([[1]+[b/n]*n] + [[b/n]+[q*(1+2*(i==j)) for j in range(n)]
                                 for i in range(n)])
    assert B[1:,1:]-B[1:,:1]*B[:1,1:] == 2*q*(eye(n)-ones(n)/n)
    assert (v.T*S*v)[0].subs({m:1,z:b,t:b*b}) == 0
    assert 2*a*Delta-2*a*a*b == c
    assert factor(c*m - g*(m-1) - (g-c)*(g/(g-c)-m)) == 0
    print("d", d, "weight", Delta, "K-singlet mean", c, "tail", c/(g+U**2))
    print("no light exchange ceiling", g/(g-c),
          "monopole fraction", 1/(1+b)**2,
          "light lower bound at kurtosis 3", Q(2,3)-c/g)

test(3,Q(1,4),3)
test(2,Q(1,5),2)
