"""Standard-library replay of the simultaneous correction in deletion.md."""

from itertools import combinations


def bits(x):
    while x:
        b = x & -x
        yield b.bit_length()-1
        x ^= b


def apply(M,x):
    return sum(1 << i for i,row in enumerate(M) if (row & x).bit_count() % 2)


def xor(words):
    t = 0
    for w in words:
        t ^= w
    return t


def mul(A,B):
    return [xor(B[j] for j in bits(row)) for row in A]


def transpose(A,n):
    return [sum(1 << i for i,row in enumerate(A) if (row >> j) & 1) for j in range(n)]


def rank(vecs):
    rows = {}
    for x in vecs:
        while x:
            i = x.bit_length()-1
            if i not in rows:
                rows[i] = x
                break
            x ^= rows[i]
    return len(rows)


def test(b,h):
    # The quotient.md test family, with a nonsource gauge bit in each
    # vertex and extra shortcuts. Nonzero shortcuts all cost one W bit.
    r = b+1
    nv, nw, m = (h+1)*r, h*b, h*r
    local = [(1 << (i-1) if i else 0) ^ (1 << i if i+1 < b else 0)
             for i in range(b)] + [1 << (b-1)]
    A = [row << (j*b) for j in range(h+1) for row in local]
    C = [row << (j*b) for j in range(h) for row in local]
    B = [1 << (i+r) for i in range(m)]
    J = [1 << (i+b) for i in range(nw)]
    for j in range(h):
        for t in range(b):
            B[j*r+t] ^= 1 << (j*r+t)
        for t in range(b-1):
            J[j*b+t] ^= 1 << (j*b+t)
    cuts = []
    for j in range(h-1):
        src, dest, correction = j*r+(j%b), (j+1)*r+b, (j+1)*b+b-1
        B[dest] ^= 1 << src
        J[correction] ^= A[src]
        cuts.append((src,dest,correction))
    assert mul(B,A) == mul(C,J)
    assert rank(B) == m and rank(J) == nw
    stabilizers = transpose(A+J,(h+1)*b)
    assert rank(stabilizers) == nv+nw-m-1
    # Pull all source units through B to verify the d_Z argument of quotient.md.
    def normalizer(B0,source,w):
        q = apply(C,w)
        v = source
        for i,row in enumerate(B0):
            assert row.bit_length() == r+i+1
            if ((row & v).bit_count() ^ (q >> i)) & 1:
                v |= 1 << (r+i)
        assert apply(B0,v) == q
        return v | (w << nv)
    data = [normalizer(B,1 << i,0) for i in range(r)]
    assert max(x.bit_count() for x in transpose(data,nv)) == 1
    # Every edge used in the cuts has nonzero DA. A missing correction
    # support is detectable even on a single column.
    for src,dest,c in cuts:
        assert A[src] and apply(C,1 << c) == (1 << dest)
    trials = 0
    for z in range(len(cuts)+1):
        for S in combinations(cuts,z):
            B0 = B[:]
            for src,dest,c in S:
                B0[dest] ^= 1 << src
            assert rank(B0) == m
            def psi(word):
                return word ^ xor(1 << (nv+c) for src,dest,c in S if (word >> src) & 1)
            outputs = []
            for i in range(r+nw):
                origin = 1 << i if i < r else 0
                w = 1 << (i-r) if i >= r else 0
                for start,finish in ((B0,B),(B,B0)):
                    x = normalizer(start,origin,w)
                    y = psi(x)
                    assert psi(y) == x
                    assert apply(finish,y) == apply(C,y >> nv)
                    if start is B0:
                        outputs.append(y)
            assert rank(outputs) == nv+nw-m
            assert rank(outputs+stabilizers) == len(outputs)
            assert any(rank(stabilizers+[v]) == len(stabilizers)+1 for v in outputs)
            trials += 1
    # Include a negative control: remove one active edge but omit its lift.
    src,dest,c = cuts[0]
    B0 = B[:]
    B0[dest] ^= 1 << src
    x = normalizer(B0,1,0)
    assert apply(B,x) != apply(C,x >> nv)
    print(f"b={b}, depth={h}, deleted subsets={trials}, "
          f"full kernel rank={nv+nw-m}, missing lift detected")


if not __debug__:
    raise RuntimeError("enable assertions")
for pair in ((4,4),(5,5),(6,6)):
    test(*pair)
print("PASS")
