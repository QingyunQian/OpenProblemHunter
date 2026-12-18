"""Exact finite identities supporting Sections 3–4. Python 3.12."""
from itertools import combinations, permutations, product
from fractions import Fraction as F
from math import factorial, prod, comb


def det(a):
    n = len(a)
    return sum((-1)**sum(i > j for i, j in combinations(p, 2))
               * prod(a[i][j] for i, j in enumerate(p))
               for p in permutations(range(n)))


# Real orthogonal Hadamard conjugation, nonuniform atomic test measure.
H = [[1,1,1,1],[1,-1,1,-1],[1,1,-1,-1],[1,-1,-1,1]]
w = [1,2,3,4]
for ev in ([F(1,k) for k in range(1,5)], [F(3),F(3),F(1),F(0)]):
    g = [[sum(H[i][k]*ev[k]*H[j][k] for k in range(4))/(4*w[i]*w[j])
          for j in range(4)] for i in range(4)]
    coeff = []
    for n in range(1,5):
        # Repeated nodes vanish, so use ordered tuples of distinct nodes.
        d = sum(det([[g[i][j] for j in Y] for i in X])**2 *
                prod(w[i]**2 for i in X+Y)
                for X in permutations(range(4),n)
                for Y in permutations(range(4),n)) / factorial(n)**2
        assert d == sum(prod(x)**2 for x in combinations(ev,n))
        assert d >= ev[n-1]**(2*n)
        coeff.append(str(d))
    print("integrals", coeff)

# Exact noncommuting 2 by 2 rank-one path. Check derivative by quotient rule
# from the trace formula, independently of differentiating a resolvent.
cases = 0
for b,c,s,t in product([F(1,8),F(2),F(11)], [F(2,3),F(1),F(7)],
                       [F(1,5),F(1,2),F(1),F(3)], [F(1,2),F(2,3),F(1)]):
    # B=diag(b,0), C=c*(1,1)^T(1,1)/2
    u = b+t*c
    v = b*t*c/2
    h = v+s*u+s*s
    dh = b*c/2+s*c
    # tr f_s(T) = ((2v+su)/h)^2 - 2v/h
    z = (2*v+s*u)/h
    dz = ((b*c+s*c)-z*dh)/h
    deriv = 2*z*dz - b*c/h + 2*v*dh/h**2
    # y = (T+sI)^(-1)(1,1); x = (T+sI)^(-1)y
    y = [s/h,(b+s)/h]
    x = [((s+t*c/2)*y[0]-t*c*y[1]/2)/h,
         ((s+b+t*c/2)*y[1]-t*c*y[0]/2)/h]
    assert deriv == s*c*(b*x[0]*y[0]+t*c*sum(x)*sum(y)/2) >= 0
    # K=128 gives no upper-window loss by the trace bound.
    K = 128
    assert b+c <= K*s
    if c > s:
        assert deriv >= min(F(32,125), F(2*K,(1+K)**3))/2
    cases += 1
print("noncommuting path checks",cases)
