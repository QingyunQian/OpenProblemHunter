"""Exact contraction for the two reflectors of PC-4565. Python 3.9+, stdlib."""
P = 13


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y)) % P


def mv(A, x):
    return tuple(dot(row, x) for row in A)


def mm(A, B):
    cols = list(zip(*B))
    return [[dot(x, y) for y in cols] for x in A]


def add(x, y):
    return tuple((a+b) % P for a, b in zip(x, y))


def layer(n, sign, parity):
    """Monomial action (M,C), phase sum C_ijk x_i x_j x_k."""
    M = [[0]*n for _ in range(n)]
    C = {}
    for i in range(parity, n-1, 2):
        M[i][i] = M[i+1][i+1] = 4
        M[i][i+1] = M[i+1][i] = 11
        C[i, i, i+1] = 1
    if parity:
        M[0][0] = 2
        C[0, 0, 0] = 1
    if (n-1) % 2 == parity:
        M[-1][-1] = 4-2*sign
        C[n-1, n-1, n-1] = 2
    return M, C


def compose(after, before):
    A, C = after
    B, D = before
    # Pull C through B, contracting one index at a time.
    for _ in range(3):
        T = {}
        for (i, j, k), c in C.items():
            for h, b in enumerate(B[i]):
                if b:
                    T[j, k, h] = (T.get((j, k, h), 0) + c*b) % P
        C = T
    for key, d in D.items():
        C[key] = (C.get(key, 0) + d) % P
    return mm(A, B), {k: v for k, v in C.items() if v}


def power(n, sign, t):
    if n < 2 or sign not in (1, -1) or t < 0:
        raise ValueError('need L>=2, sign=+1 or -1, t>=0')
    R = (eye(n), {})
    U = compose(layer(n, sign, 1), layer(n, sign, 0))
    while t:
        if t & 1:
            R = compose(U, R)
        t >>= 1
        if t:
            U = compose(U, U)
    return R


def mul(x, y):
    return [sum(x[i]*y[(j-i) % P] for i in range(P)) for j in range(P)]


def reduce_hist(h):
    # Coordinates in 1,omega,...,omega^11, before division by 13^L.
    return tuple(x-h[-1] for x in h[:-1])


ZERO = (0,)*(P-1)


def gauss(Q, l, c):
    """Sum omega^(x' Q x + l' x + c), eliminating full field variables."""
    n = len(l)
    lin = list(l)
    M = [[(Q[i][j]+Q[j][i])*7 % P for j in range(n)] for i in range(n)]
    hist = [1]+[0]*(P-1)
    for k in range(n):
        # Replace e_k by e_k + s e_j if necessary, or remove a null row.
        if not M[k][k]:
            j = next((j for j in range(k+1, n) if M[k][j]), None)
            if j is None:
                if lin[k] % P:
                    return ZERO
                hist = [x*P for x in hist]
                continue
            s = 1 if (2*M[k][j]+M[j][j]) % P else -1
            lin[k] = (lin[k]+s*lin[j]) % P
            M[k] = [(x+s*y) % P for x, y in zip(M[k], M[j])]
            for row in M:
                row[k] = (row[k]+s*row[j]) % P
        q = M[k][k]
        inv = pow(q, -1, P)
        factor = [0]*P
        for x in range(P):
            factor[q*x*x % P] += 1
        hist = mul(hist, factor)
        c = (c-10*inv*lin[k]**2) % P  # 10 = 1/4
        for i in range(k+1, n):
            lin[i] = (lin[i]-M[k][i]*lin[k]*inv) % P
            for j in range(k+1, n):
                M[i][j] = (M[i][j]-M[k][i]*M[k][j]*inv) % P
    return reduce_hist([hist[(i-c) % P] for i in range(P)])


def trace(Ut, e, v, d, m):
    """Equation (3), final W(e,v), initial W(d,m). Divide output by 13^L."""
    F, C = Ut
    N = len(F)
    fd = mv(F, d)
    if any(add(e, fd)):
        return ZERO
    Q = [[0]*N for _ in range(N)]
    l = list(add(m, mv(zip(*F), v)))
    c = dot(v, fd)
    for (i, j, k), a in C.items():
        c += a*d[i]*d[j]*d[k]
        for r, s, h in ((i, j, k), (j, k, i), (k, i, j)):
            Q[r][s] += a*d[h]
            l[r] += a*d[s]*d[h]
    return gauss(Q, l, c)
