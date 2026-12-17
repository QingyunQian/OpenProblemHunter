"""Optional replay using the proposers' verify.py, replacing FLINT by grid interpolation."""
import hashlib
import itertools as it
import math
from pathlib import Path
import sys
import numpy as np

PIN = '30f7e162130c8bfcd04ed106ac6ee04a1ba58bb12f7d463557950973cce5187a'


def interpolate(mask, d):
    """Recover coefficients from A(t) on the tensor grid 0,...,2d-2."""
    degree = 2*d-2
    n = degree+1
    shape = (n,)*d
    points = np.indices(shape, dtype=np.int64).reshape(d, -1)
    bits = np.array(list(it.product([0, 1], repeat=d)), dtype=np.int64)[:, ::-1]
    weights = np.array([1 + 4*((mask >> j) & 1) for j in range(2**d)], dtype=np.int64)
    mon = [np.where(bits[:, i, None], points[i], 1) for i in range(d)]

    def derivative(*variables):
        coeff = weights.copy()
        for i in variables:
            coeff *= bits[:, i]
        return coeff @ math.prod(mon[i] for i in range(d) if i not in variables) if len(variables) < d else coeff.sum()

    total = derivative()
    first = [derivative(i) for i in range(d)]
    # Each derivative and Z is at most 5*7**4. Products times grid
    # coordinates fit in int64. The determinant uses Python integers.
    matrix = []
    for i, f in enumerate(first):
        row = []
        for j, g in enumerate(first):
            entry = f*(total-points[i]*f) if i == j else points[j]*(f*g-total*derivative(i, j))
            row.append(entry.astype(object))
        matrix.append(row)
    values = 0
    for perm in it.permutations(range(d)):
        parity = sum(perm[i] > perm[j] for i in range(d) for j in range(i+1, d))
        values = values + (-1)**parity*math.prod(matrix[i][p] for i, p in enumerate(perm))
    # Integer Lagrange basis scaled by degree factorial.
    L = np.zeros((n, n), dtype=object)
    for i in range(n):
        v = [(-1)**(degree-i)*math.comb(degree, i)]
        for j in range(n):
            if i != j:
                v = [a - j*b for a, b in zip([0]+v, v+[0])]
        L[i] = v
    result = values.reshape(shape)
    divisor = math.factorial(degree)
    for _ in range(d):
        result = np.tensordot(result, L, axes=(0, 0))
        if (result % divisor).any():
            raise ArithmeticError('noninteger coefficient')
        result //= divisor
    return result


if __name__ == '__main__':
    raw = Path(sys.argv[1]).read_bytes()
    if hashlib.sha256(raw).hexdigest() != PIN:
        raise ValueError('Use the exact pinned verify.py cited in README.md')
    # Run only the reviewed version. The unchanged orbit and positivity tests
    # are Zhang and Cui's. Drop their FLINT import and replace determinant().
    source = raw.decode().replace('from flint import fmpz_mpoly_ctx', '')
    space = {'__name__': 'external_covariance'}
    exec(compile(source, 'verify.py', 'exec'), space)
    space['determinant'] = interpolate
    print('NumPy', np.__version__, 'source SHA-256', PIN, flush=True)
    for d in (2, 3, 4):
        space['census'](d)
