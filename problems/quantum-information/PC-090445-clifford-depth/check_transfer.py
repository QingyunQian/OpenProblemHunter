"""Check the alternating example of transfer.md over F2 using row bitsets."""

from itertools import chain


def bits(mask):
    while mask:
        b = mask & -mask
        yield b.bit_length() - 1
        mask ^= b


def xor(items):
    x = 0
    for a in items:
        x ^= a
    return x


def times(A, B):
    return [xor(B[j] for j in bits(row)) for row in A]


def plus(A, B):
    return [u ^ v for u, v in zip(A, B, strict=True)]


def trans(A, columns):
    return [sum(((row >> i) & 1) << j for j, row in enumerate(A))
            for i in range(columns)]


def apply(A, x):
    return sum(((row & x).bit_count() & 1) << i for i, row in enumerate(A))


def identity(n):
    return [1 << j for j in range(n)]


def inverse(A):
    n = len(A)
    rows = [r | (1 << (i+n)) for i, r in enumerate(A)]
    for i in range(n):
        j = next(j for j in range(i,n) if (rows[j] >> i) & 1)
        rows[i], rows[j] = rows[j], rows[i]
        for h in range(n):
            if i != h and ((rows[h] >> i) & 1):
                rows[h] ^= rows[i]
    assert [r & ((1 << n)-1) for r in rows] == identity(n)
    return [r >> n for r in rows]


def blocks(A,B,C,D):
    n = len(A)
    return [u | (v << n) for u,v in chain(zip(A,B,strict=True), zip(C,D,strict=True))]


def check(k):
    sizes = [k >> j for j in range(k.bit_length())]
    n = sum(sizes)
    indices = [list(range(sum(sizes[:j]),sum(sizes[:j+1])))
               for j in range(len(sizes))]
    D, Dp, J = [[0]*n for _ in range(3)]
    for j, level in enumerate(indices):
        if j % 2:
            for i in level:
                J[i] = 1 << i
        if j:
            for t, i in enumerate(level):
                a, b = indices[j-1][2*t:2*t+2]
                D[i] = (1 << a) | (1 << b)
                Dp[i] = 1 << a
    I, O = identity(n), [0]*n
    assert times(D, trans(Dp,n)) == [0]*k + I[k:]
    U, V = plus(I,D), plus(I,trans(Dp,n))
    M = blocks(U,O,I,V)
    N = blocks(trans(V,n),O,I,trans(U,n))
    P = blocks(D,J,J,O)
    Q = blocks(I,J,plus(I,J),O)
    X = identity(k) + [0]*(2*n-k)
    rhs = times(X, trans(X,k))
    assert plus(times(M,Q), times(P,trans(N,2*n))) == rhs
    bad = P[:]
    bad[0] ^= 1
    assert plus(times(M,Q), times(bad,trans(N,2*n))) != rhs
    Minv, Ninv = inverse(M), inverse(N)
    G = times(Ninv,X)
    logical = 0
    # Complete each unit in z' using the downward correction in Section 4.
    for j, level in enumerate(indices):
        for t,i in enumerate(level):
            b = 1 << (n+i)
            if j % 2:
                b |= 1 << indices[j-1][2*t]
            r = apply(P,b)
            assert not (r & ((1 << n)-1))
            a = apply(Minv,r)
            assert apply(M,a) == apply(P,b)
            label = apply(trans(G,k),b)
            if label:
                logical += 1
            else:
                z = apply(trans(Ninv,2*n),b)
                assert apply(Q,z) == a and apply(trans(X,k),z) == 0
    # A separate short logical from the first-step projector.
    x = 3
    a = apply(Minv,apply(X,x))
    assert apply(M,a) == apply(X,x)
    assert a == x | (x << n)
    assert a.bit_count() + x.bit_count() == 6
    print(f"k={k}, length={4*n+k}, levels={len(sizes)}, "
          f"z'-unit nonzero labels={logical}/{n}, direct logical weight=6")


if not __debug__:
    raise RuntimeError("enable assertions")
for k in (4,8,16,32):
    check(k)
print("PASS")
