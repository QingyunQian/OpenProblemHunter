"""Exact disk perturbation theory. Python >= 3.8, standard library only."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations
from math import factorial, comb, gcd, isqrt


def check(test):
    if not test:
        raise ArithmeticError("failed identity")


def partitions(n, L, lo=0):
    if n == 1:
        if L >= lo:
            yield (L,)
        return
    for a in range(lo, L//n + 1):
        for p in partitions(n-1, L-a, a):
            yield (a,)+p


def multiplicity(p):
    x = factorial(len(p))
    for k in Counter(p).values():
        x //= factorial(k)
    return x


def weight(p):
    x = multiplicity(p)
    for k in p:
        x *= factorial(k)
    return x


def vandermonde_square(n, P):
    # Sort each product of the two determinants, then divide by orbit size.
    # By permutation of particles the first determinant can be fixed.
    v = Counter()
    for p in permutations(range(n)):
        sign = (-1)**sum(p[i] > p[j] for i, j in combinations(range(n), 2))
        v[tuple(sorted(i+p[i] for i in range(n)))] += sign*factorial(n)
    return [F(v[p], multiplicity(p)) for p in P]


def lift(P, vec, S, relative):
    # Multiply by (sum z)^2 or n sum z^2 - (sum z)^2.
    d = dict(zip(P, vec))
    n = len(P[0])
    out = []
    for p in S:
        acc = 0
        for i in range(n):
            for j in range(n):
                a = list(p)
                a[i] -= 1
                a[j] -= 1
                acc += (n*(i == j)-1 if relative else 1)*d.get(tuple(sorted(a)), 0)
        out.append(acc)
    return out


def choose(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def projectors(P):
    """Matrices of 2^L times V0 and V2 in symmetric monomials."""
    index = {p:i for i, p in enumerate(P)}
    L = sum(P[0])
    v0, v2 = [], []
    for p in P:
        row0, row2 = [0]*len(P), [0]*len(P)
        for i, j in combinations(range(len(p)), 2):
            t, b = p[i]+p[j], p[j]
            a0 = comb(t, b) << (L-t)
            a2 = 0
            if t >= 2:
                a2 = (choose(t-2, b)-2*choose(t-2, b-1)+choose(t-2, b-2)) << (L-t)
            for c in range(t+1):
                u = list(p)
                u[i], u[j] = c, t-c
                k = index[tuple(sorted(u))]
                row0[k] += a0
                row2[k] += a2*(((2*c-t)**2-t)//2)
        v0.append(row0)
        v2.append(row2)
    W = list(map(weight, P))
    for A in (v0, v2):
        check(all(W[i]*A[i][j] == W[j]*A[j][i] for i, j in combinations(range(len(P)), 2)))
    return v0, v2


def dot(u, v):
    return sum(a*b for a, b in zip(u, v) if a and b)


def times(A, x):
    return [dot(row, x) for row in A]


def dual(P, x):
    return [weight(p)*a for p, a in zip(P, x)]


def primitive(row):
    denom = 1
    for x in row:
        denom = denom//gcd(denom, x.denominator)*x.denominator
    w = [int(x*denom) for x in row]
    g = 0
    for x in w:
        g = gcd(g, x)
    return [x//g for x in w] if g > 1 else w


def solve(A, b):
    # Integer row elimination with primitive rescaling and exact backsolve.
    M = [primitive(row+[z]) for row, z in zip(A, b)]
    n = len(M)
    for i in range(n):
        j = min((j for j in range(i, n) if M[j][i]), key=lambda j: abs(M[j][i]))
        M[i], M[j] = M[j], M[i]
        pivot = M[i][i]
        for j in range(i+1, n):
            a = M[j][i]
            if not a:
                continue
            g = gcd(a, pivot)
            c, d = pivot//g, a//g
            M[j][i:] = primitive([c*x-d*y for x, y in zip(M[j][i:], M[i][i:])])
    x = [0]*n
    for i in reversed(range(n)):
        x[i] = F(M[i][-1]-dot(M[i][i+1:n], x[i+1:]), M[i][i])
    check(times(A, x) == b)
    return x


def tangent(P, vec, kernel, pair):
    A, V = pair
    W = dual(P, vec)
    image = times(V, vec)
    lam = F(dot(W, image), dot(W, vec))
    check(not any(times(A, vec)))
    rhs = [lam*a-b for a, b in zip(vec, image)]
    check(all(dot(dual(P, z), rhs) == 0 for z in kernel))
    bordered = [row+[z[i] for z in kernel] for i, row in enumerate(A)]
    bordered.extend(dual(P, z)+[0]*len(kernel) for z in kernel)
    x = solve(bordered, rhs+[0]*len(kernel))
    check(not any(x[len(P):]))
    return x[:len(P)]


def normalized_square(x, norm):
    return F(x*x, norm)


def response(n):
    P = list(partitions(n, n*(n-1)))
    S = list(partitions(n, n*(n-1)+2))
    D = vandermonde_square(n, P)
    C, Q = (lift(P, D, S, r) for r in (False, True))
    DT = tangent(P, D, [D], projectors(P))
    CT = lift(P, DT, S, False)
    pair = projectors(S)
    QT = tangent(S, Q, [C, Q], pair)
    check(CT == tangent(S, C, [C, Q], pair))
    check(dot(dual(S, Q), C) == 0)
    normC = dot(dual(S, C), C)
    normQ = dot(dual(S, Q), Q)
    check(normC == 2*n*n*dot(dual(P, D), D))
    b = [F(0)]*(sum(S[0])+1)
    for p, x, y, u, v in zip(S, C, Q, CT, QT):
        w = weight(p)*(x*v+y*u)
        for m in p:
            b[m] += w
    check(sum(b) == sum(i*x for i, x in enumerate(b)) == 0)
    # Independently reconstruct the profile from the double commutator.
    # The normalization of C here is p_1^2 D, without the factor 1/N.
    ward = [F(0)]*len(b)
    index = {p:i for i, p in enumerate(P)}
    for p, q, qt in zip(S, Q, QT):
        for i, orbital in enumerate(p):
            if orbital < 2:
                continue
            lower = list(p)
            lower[i] -= 2
            j = index[tuple(sorted(lower))]
            value = weight(p)*(qt*D[j] + q*DT[j])
            ward[orbital] += value
            ward[orbital-1] -= 2*value
            ward[orbital-2] += value
    check(b == ward)
    check(b[2*n-1] == 0 and not any(b[2*n+1:]))
    if n == 3:
        check(b[6] < 0)
    print("Ward and missing orbital OK")
    while b and b[-1] == 0:
        b.pop()
    print("N", n, "dimensions", len(P), len(S))
    if n == 2:
        check(not b)
        print("zero")
        return
    check(b and b[0])
    z = primitive(b)
    scale = b[0]/z[0]
    check(scale > 0 and all(x == scale*y for x, y in zip(b, z)))
    S2 = normalized_square(scale, normC*normQ)
    print("primitive", *z)
    print("scale squared", S2)
    # Response for u_m=(m+1)(m+2), signed, multiplied by 10^6 and truncated.
    quartic = sum(x*(m+1)*(m+2) for m, x in enumerate(z))
    print("quartic factor", quartic)
    print("quartic x 10^6 (truncated)",
          (1 if quartic >= 0 else -1)*isqrt((S2*quartic**2*10**12)//1))


if __name__ == "__main__":
    for size in (2, 3, 4, 5):
        response(size)
