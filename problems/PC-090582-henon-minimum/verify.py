#!/usr/bin/env python3
"""Exact verification for PC-90582. Standard Python 3, assertions required."""
from fractions import Fraction as F
from pathlib import Path
from itertools import product
from math import floor, ceil
if not __debug__:
    raise SystemExit("Run without -O")

A, B = F(7, 5), F(3, 10)
R = [(F(x, 1000), F(y, 1000)) for x, y in
     [(-1330, 420), (1320, 133), (1245, -140), (-1060, -500)]]
eps = F(1, 10**19)
N = 512
S = 10**9
T = 8461  # threshold in units of 1/100000


def orient(p, q, x, y):
    return (q[0]-p[0])*(y-p[1]) - (q[1]-p[1])*(x-p[0])


def region():
    for i, p in enumerate(R):
        assert abs(p[0]) < F(134, 100) and p[0] + B*p[1] >= F(-121, 100)
        for j in (2, 3):
            assert orient(p, R[(i+1)%4], *R[(i+j)%4]) < 0


def inv(M):
    n = len(M)
    rows = [row + [F(i == j) for j in range(n)] for i, row in enumerate(M)]
    for j in range(n):
        k = next(k for k in range(j, n) if rows[k][j])
        rows[k], rows[j] = rows[j], rows[k]
        pivot = rows[j][j]
        rows[j] = [v/pivot for v in rows[j]]
        for i in range(n):
            if i != j and rows[i][j]:
                rows[i] = [v-rows[i][j]*u for v, u in zip(rows[i], rows[j])]
    assert all(rows[i][j] == (i == j) for i in range(n) for j in range(n))
    return [r[n:] for r in rows]


def norm(M):
    return max(sum(map(abs, r)) for r in M)


def root(n, primitive=False):
    """Certify the eps-ball and uniqueness even in the 1/50 ball."""
    k = n if primitive or n == 25 else 8
    z = list(map(F, Path(__file__).with_name('seed'+str(k)).read_text().split()))*(n//k)
    assert len(z) == n
    J = [[2*A*z[i]*(i == j) + (j == (i+1)%n) - B*(j == (i-1)%n)
          for j in range(n)] for i in range(n)]
    C = inv(J)
    m = norm(C)
    res = [z[(i+1)%n] - 1 + A*z[i]**2 - B*z[i-1] for i in range(n)]
    assert m*(max(map(abs, res))+A*eps**2) < eps
    assert 2*A*m*eps < 1
    assert m*A*(F(1, 50)+eps) < 1
    for i in range(n):
        for p, q in zip(R, R[1:]+R[:1]):
            for u, v in product([-eps, eps], repeat=2):
                assert orient(p, q, z[i]+u, B*(z[i-1]+v)) < 0
    assert all(abs(z[0]-z[j]) > 2*eps for j in range(1, k))
    mean = sum(z)/n
    print('period', n, 'inverse norm <', floor(m)+1, 'mean x 10^18 in',
          floor((mean-eps)*10**18), ceil((mean+eps)*10**18))
    return z, C


class I:
    """Closed rational intervals. All products use all four endpoints."""
    def __init__(self, l, h=None):
        self.l, self.h = l, l if h is None else h
        assert self.l <= self.h

    def __neg__(self):
        return I(-self.h, -self.l)

    def __add__(self, other):
        o = other if isinstance(other, I) else I(other)
        return I(self.l+o.l, self.h+o.h)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        o = other if isinstance(other, I) else I(other)
        a = [x*y for x in (self.l, self.h) for y in (o.l, o.h)]
        return I(min(a), max(a))

    __rmul__ = __mul__

    def mag(self):
        return max(abs(self.l), abs(self.h))


Q = [tuple(F(c, 100) for c in r) for r in [
    (-210,194,198), (-72,13,167), (-103,180,212), (-58,-82,252),
    (-18,-65,262), (-8,-156,-19), (-289,383,93), (-177,296,60)]]
radius = F(1, 10)


def jets(z, C):
    X = [I(t-eps, t+eps) for t in z]
    mean = sum(X)*F(1, 8)
    h = [-sum(col) for col in zip(*C)]
    alpha = norm(zip(*C))*2*A*eps
    e = F(1, 10**14)
    assert alpha < 1 and alpha*(max(map(abs, h))+e) < e
    H = [I(t-e, t+e) for t in h]
    for i in range(8):
        # Quadratic residual is D11*u^2+2*D12*u*v+D22*v^2.
        a, b, d = Q[i]
        q, r, s = Q[(i+1)%8]
        f = -2*A*X[i]
        D11 = a + A*H[i] - (q*f*f + 2*r*f*B + s*B*B)
        D12 = b - (q*f + r*B)
        D22 = d - q
        high = 2*A*radius*((q*f+r*B).mag()+abs(q)) + A*A*abs(q)*radius**2
        assert D11.l - D12.mag() - high > F(9, 10)
        assert D22 - D12.mag() > F(9, 10)
    print('local residual >= 9/10 times squared distance')
    return X, mean, H


def successors(p):
    i, j = p
    a, b = sorted((i*i, (i+1)**2))
    lo = N+(3*j*N-14*b)//(10*N)
    hi = N+(3*(j+1)*N-14*a)//(10*N)
    for k in range(lo, hi+1):
        yield k, i


def graph():
    r = 134*N//100
    K = {(i, j) for i in range(-r-1, r+1) for j in range(-r-1, r+1)
         if 100*(i+1)+9*(j+1) >= -121*N}
    print('initial cover', len(K))
    # Retain every bi-infinite orbit. Even stopping early here is safe.
    for _ in range(60):
        new = K.intersection(q for p in K for q in successors(p))
        if new == K:
            break
        K = new
    cells = sorted(K)
    index = {p:i for i,p in enumerate(cells)}
    E = [(i,index[q]) for i,p in enumerate(cells) for q in successors(p) if q in K]
    print('cover, edges', len(K), len(E))
    return cells, E


def local_data(cells, X, H, mean):
    # Outside the patches the polynomial part is zero.
    labels, low, high = [], [], []
    shifts = [sum(X[:i])-i*mean for i in range(8)]
    for k, j in cells:
        x, y = I(F(k,N), F(k+1,N)), I(F(3*j,10*N), F(3*(j+1),10*N))
        label, V = -1, I(0)
        for i in range(8):
            u, v = x-X[i], y-B*X[i-1]
            if max(u.mag(), v.mag()) <= radius:
                assert label == -1
                label = i
                a, b, d = Q[i]
                V = shifts[i]+H[i-1]*u+H[i]*v+a*u*u+2*b*u*v+d*v*v
        labels.append(label)
        low.append(floor(V.l*S))
        high.append(ceil(V.h*S))
    return labels, low, high


def potential(n, edges):
    w = [0]*n
    for t in range(200):
        changed = False
        for i, j, c in edges:
            if w[i]+c < w[j]:
                w[j] = w[i]+c
                changed = True
        if not changed:
            break
    assert all(w[j] <= w[i]+c for i,j,c in edges)
    print('potential', len(edges), 'inequalities checked, min', min(w))
    return w


def global_bound(cells, E, X, mean, H):
    label, low, high = local_data(cells, X, H, mean)
    base = [i*S//N - ceil(mean.h*S) for i,j in cells]
    W = []
    count = 0
    for i,j in E:
        if label[i] >= 0 and label[j] == (label[i]+1)%8:
            count += 1
            c = 0
        else:
            c = base[i]+low[i]-high[j]-100000
        W.append((i,j,c))
    print('patch transitions', count)
    potential(len(cells), W)
    print('all invariant measures: PASS')


if __name__ == '__main__':
    region()
    z, C = root(8)
    X, mean, H = jets(z,C)
    cells, E = graph()
    global_bound(cells, E, X, mean, H)
