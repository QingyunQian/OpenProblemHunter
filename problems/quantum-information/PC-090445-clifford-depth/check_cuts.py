"""Actual wire cuts on [[k+2,k,2]] CSS encoders with even k."""

from check_thresholds import rank, xor


def cx(p, i, j):
    return (p ^ (((p >> (2*i)) & 1) << (2*j))
            ^ (((p >> (2*j+1)) & 1) << (2*i+1)))


def parity_syndrome(p,n):
    return xor((p >> (2*i)) & 3 for i in range(n))


def check(k):
    n = k+2
    a, b = k, k+1
    SX = sum(1 << (2*i) for i in range(n))
    SZ = SX << 1
    assert parity_syndrome(SX,n) == parity_syndrome(SZ,n) == 0
    assert all(parity_syndrome(1 << j,n) for j in range(2*n))

    # Input a is zero, b is plus. Prepare plus by an initial H.
    def prefix(p):
        for i in range(k):
            p = cx(p,i,a)
        for i in range(k):
            p = cx(p,b,i)
        return p

    assert cx(prefix(2 << (2*a)),b,a) == SZ
    assert cx(prefix(1 << (2*b)),b,a) == SX
    W = [cx(1 << (2*a+j),b,a) for j in range(4)]
    P, F, M = [], [], []
    for i in range(2*k):
        v = prefix(1 << i)
        f = v >> (2*a)
        p = cx(v & ((1 << (2*a))-1),b,a)
        m = cx(v,b,a)
        assert m == p ^ xor(q for j,q in enumerate(W) if (f >> j) & 1)
        assert p == (1 << i)
        assert m.bit_count() == 2 and not parity_syndrome(m,n)
        P.append(p)
        F.append(f)
        M.append(m)
    assert rank(M+[SX,SZ]) == 2*k+2
    assert rank(P+[SX,SZ]) == 2*k+2
    assert rank(parity_syndrome(p,n) for p in P) == 2
    # Equal-syndrome pairs show exact distance two of the cut code here.
    assert parity_syndrome(P[0],n) == parity_syndrome(P[2],n) != 0
    assert all(parity_syndrome(p,n) for p in P)
    t = max(sum((f >> j) & 1 for f in F) for j in range(4))
    assert t == k
    # Weight zero for zero syndrome, otherwise one.
    total = sum(bool(parity_syndrome(q,n)) for q in W)
    assert t * total >= (2*k-4)*(2-1)
    minimum = 2*k
    for i in range(n):
        for j in range(n):
            def section(s):
                return ((s & 1) << (2*i)) ^ ((s & 2) << (2*j))
            R = [section(parity_syndrome(q,n)) for q in W]
            corrected = [p ^ xor(q for a,q in enumerate(R) if (f >> a) & 1)
                         for p,f in zip(P,F,strict=True)]
            assert corrected == [p ^ section(parity_syndrome(p,n)) for p in P]
            assert all(not parity_syndrome(q,n) for q in corrected)
            r = rank(corrected+[SX,SZ])-2
            assert r >= 2*k-4
            minimum = min(minimum,r)
    # Drop the first required correction and detect the failed syndrome.
    assert F[0] & 1 and parity_syndrome(P[0],n) != 0
    print(f"k={k} cut_bits=4 rank_bound={2*k-4} min_observed_rank={minimum} "
          f"linear_sections={n*n} missing_correction_detected=True")


if not __debug__:
    raise RuntimeError("enable assertions")
for k in (4,8,16):
    check(k)
print("PASS")
