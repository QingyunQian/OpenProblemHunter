"""Check the quotient lifting identity on noncommutative semidirect products."""
from random import Random


def test(d, seed):
    # A is the d-bit rotation module. H is cyclic of order d.
    rng = Random(seed)
    mask = (1 << d)-1

    def rot(x, j):
        j %= d
        return ((x << j) | (x >> (d-j))) & mask

    def mul(a, b):
        return a[0] ^ rot(b[0], a[1]), (a[1]+b[1]) % d

    def rand():
        return rng.randrange(mask+1), rng.randrange(d)

    # Two rows and three columns. First and second columns form a pivot
    # whose diagonal projects to identity and whose off-diagonal projects
    # to zero. One free column has otherwise arbitrary entries.
    for _ in range(120):
        mat = [[[], [], []] for _ in range(2)]
        for i in range(2):
            mat[i][i] = [(0, 0)]
            for j in range(2):
                h = rng.randrange(d)
                mat[i][j] += [(rng.randrange(mask+1), h) for _ in range(2)]
            mat[i][2] = [rand() for _ in range(2)]
        s = max(sum(len(row[j]) for row in mat) for j in range(3))
        x = set(rng.sample(range(d), rng.randrange(1, 4)))
        lift = []
        for row in mat:
            z = set()
            for _, h in row[2]:
                for a in x:
                    z ^= {(a+h) % d}
            lift.append({(rng.randrange(mask+1), a) for a in z})
        lift.append({(rng.randrange(mask+1), a) for a in x})
        length = sum(map(len, lift))

        def expand(row, vec):
            return [mul(a, b) for block, column in zip(row, vec)
                    for a in block for b in column]

        sub = {0}
        for row in mat:
            pairs = [[] for _ in range(d)]
            for a, h in expand(row, lift):
                pairs[h].append(a)
            for h, points in enumerate(pairs):
                assert len(points) % 2 == 0
                rng.shuffle(points)
                for a, b in zip(points[::2], points[1::2]):
                    v = rot(a ^ b, -h)
                    sub |= {u ^ v for u in sub}
        output = [{mul(a, (u, 0)) for a in col for u in sub} for col in lift]
        assert output[2]
        assert sum(map(len, output)) == len(sub)*length
        assert len(sub) <= 1 << min(d, s*length//2)
        for row in mat:
            residual = set()
            for term in expand(row, output):
                residual ^= {term}
            assert not residual
    print(f"d={d} passed 120 quotient lift tests")


if __name__ == "__main__":
    assert __debug__
    for dim in (3, 4, 5, 6, 7, 8):
        test(dim, 5900+dim)
