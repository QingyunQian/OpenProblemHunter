"""Finite checks for the parity projections and short-solution detector."""

from random import Random


rng = Random(90445)


def toggle(out, value):
    if value in out:
        out.remove(value)
    else:
        out.add(value)


class Extension:
    """Elements s^q a with s^h = marker and conjugation rotating h bits."""

    def __init__(self, d, h, twisted):
        assert d > h and h in (2, 4)
        self.d = d
        self.h = h
        self.marker = (1 << (d - 1)) if twisted else 0

    def mul(self, i, a, j, b):
        mask = (1 << self.h) - 1
        low = a & mask
        rotated = ((low >> j) | (low << (self.h - j))) & mask
        return ((i + j) % self.h, rotated ^ (a & ~mask) ^ b
                ^ (self.marker if i + j >= self.h else 0))

    def apply(self, matrix, vector):
        out = set()
        for src, j, b in vector:
            for dest, i, a in matrix[src]:
                toggle(out, (dest, *self.mul(i, a, j, b)))
        return out


def hash_bits(a, forms):
    return sum(((a & f).bit_count() & 1) << i
               for i, f in enumerate(forms))


def project(vector, forms):
    out = set()
    for r, q, a in vector:
        toggle(out, (r, q, hash_bits(a, forms)))
    return out


def average(vector, kernel):
    out = set()
    for r, q, a in vector:
        for u in kernel:
            toggle(out, (r, q, a ^ u))
    return out


def solve_prefix(group, matrix, preconditioner, x, p):
    acc, err = set(), x
    for _ in range(p + 1):
        current = group.apply(preconditioner, err)
        acc ^= current
        err = err ^ group.apply(matrix, current)
    return acc, err


def test_extension(h, twisted):
    d = 5
    group = Extension(d, h, twisted)
    for a in range(1 << d):
        q, b = 0, 0
        for _ in range(h):
            q, b = group.mul(q, b, 1, a)
        assert q == 0 and (b >> (d - 1)) == int(twisted)
        if not twisted and a == 0:
            assert (q, b) == (0, 0)
    count, nonnormal, largest = 0, 0, 0
    for _ in range(16):
        # On the quotient, both F and P are upper unitriangular
        # with off-diagonal entry 1+s, hence their product is I.
        quotient = [[(0, 0)], [(1, 0), (0, 0), (0, 1)]]

        def lift():
            return [[(r, q, rng.randrange(1 << d)) for r, q in col]
                    for col in quotient]

        matrix, pre = lift(), lift()
        for col in matrix:
            for _ in range(2):
                r, q = rng.randrange(2), rng.randrange(h)
                col.extend((r, q, a) for a in rng.sample(range(1 << d), 2))
        s, b = max(map(len, matrix)), max(map(len, pre))
        for register in range(2):
            x = {(register, rng.randrange(h), rng.randrange(1 << d))}
            y, err = solve_prefix(group, matrix, pre, x, d)
            assert not err and group.apply(matrix, y) == x
            largest = max(largest, len(y))
            for p in range(d + 1):
                while True:
                    forms = [rng.randrange(1 << d) for _ in range(p)]
                    kernel = {a for a in range(1 << d)
                              if not hash_bits(a, forms)}
                    if len(kernel) == (1 << (d - p)):
                        break
                nonnormal += any(group.mul(0, a, 1, 0)[1] not in kernel
                                 for a in kernel)
                short, residual = solve_prefix(group, matrix, pre, x, p)
                assert not average(residual, kernel)
                assert project(short, forms) == project(y, forms)
                avg = average(y, kernel)
                assert group.apply(matrix, avg) == average(x, kernel)
                assert len(avg) == len(kernel) * len(project(y, forms))
                assert len(project(y, forms)) <= b * (2 + s * b)**p
                count += 1
    assert nonnormal
    print(f"h={h} twist={int(twisted)} projections={count} "
          f"nonnormal={nonnormal} largest_inverse_weight={largest}")


def reconstruct(vector, forms):
    coords = {}
    for r, q, a in vector:
        key = (r, q, hash_bits(a, forms))
        coords[key] = coords.get(key, 0) ^ a
    return {(r, q, coords[r, q, cell])
            for r, q, cell in project(vector, forms)}


def test_detector():
    d, h = 32, 4
    for trial in range(96):
        group = Extension(d, h, trial % 2)
        # F^2 = I, with two registers and a random sparse shear.
        terms = [(0, rng.randrange(h), rng.randrange(1 << d))
                 for _ in range(trial % 6 + 1)]
        matrix = [[(0, 0, 0)], [(1, 0, 0)] + terms]
        x = {(1, rng.randrange(h), rng.randrange(1 << d))}
        y = group.apply(matrix, x)
        assert group.apply(matrix, y) == x
        s, bound = len(matrix[1]), len(y)
        k0 = (bound * bound).bit_length()
        k1 = ((s * bound + 1)**2).bit_length()
        assert k0 + k1 < d
        for _ in range(100):
            forms = [rng.randrange(1 << d) for _ in range(k0)]
            if len(project(y, forms)) == bound:
                break
        z = reconstruct(y, forms)
        assert z == y
        # A wrong lift has the same initial projection. A few more
        # linear forms detect its sparse residual without expanding A.
        delta = None
        seen = {}
        for a in range((1 << k0) + 1):
            label = hash_bits(a, forms)
            if label in seen:
                delta = a ^ seen[label]
                break
            seen[label] = a
        assert delta and not hash_bits(delta, forms)
        r, q, a = min(z)
        wrong = z ^ {(r, q, a), (r, q, a ^ delta)}
        assert project(wrong, forms) == project(y, forms)
        residual = group.apply(matrix, wrong) ^ x
        assert residual and not project(residual, forms)
        for _ in range(100):
            extra = [rng.randrange(1 << d) for _ in range(k1)]
            if len(project(residual, forms + extra)) == len(residual):
                break
        assert len(project(residual, forms + extra)) == len(residual)
    print("d=32 short solutions reconstructed=96 incorrect lifts detected=96")


if __name__ == "__main__":
    for order in (2, 4):
        for nonsplit in (False, True):
            test_extension(order, nonsplit)
    test_detector()
