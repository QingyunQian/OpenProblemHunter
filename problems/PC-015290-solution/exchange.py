"""Check the small singlet representations by reduction modulo 101.
No probability or floating point in the rank test.
"""
from itertools import product
import numpy as np

MOD = 101


def require(x, what):
    if not x:
        raise ArithmeticError(what)


def kernel(a):
    # Reduced row echelon form, keeping the original basis order.
    a = a.copy()
    rows, cols = a.shape
    piv = []
    for j in range(cols):
        i = len(piv)
        nz = np.flatnonzero(a[i:, j])
        if len(nz) == 0:
            continue
        k = i + nz[0]
        a[[i, k]] = a[[k, i]]
        a[i] = a[i]*pow(int(a[i, j]), -1, MOD) % MOD
        col = a[:, j].copy()
        col[i] = 0
        a = (a-col[:, None]*a[i]) % MOD
        piv.append(j)
    require(len(piv) == rows, 'full row rank')
    free = [r for r in range(cols) if r not in piv]
    b = np.zeros((cols, len(free)), dtype=np.int64)
    b[free] = np.eye(len(free), dtype=np.int64)
    b[piv] = -a[:, free] % MOD
    return b, free


def restricted(n):
    strings = list(product((0, 1), repeat=n))
    zero = [x for x in strings if sum(x) == n//2]
    one = [x for x in strings if sum(x) == n//2-1]
    raise_spin = np.zeros((len(one), len(zero)), dtype=np.int64)
    for j, x in enumerate(zero):
        for k, c in enumerate(x):
            if c:
                raise_spin[one.index(x[:k]+(0,)+x[k+1:]), j] = 1
    basis, free = kernel(raise_spin)
    require(np.all(raise_spin@basis % MOD == 0), 'raising kernel')
    ops = []
    for k in range(n-1):
        perm = [zero.index(x[:k]+(x[k+1], x[k])+x[k+2:]) for x in zero]
        image = basis[perm]
        op = image[free]
        require(np.all(basis@op % MOD == image), 'invariance')
        require(np.all(op@op % MOD == np.eye(len(free))), 'involution')
        ops.append(op)
    return ops


def lie_rank(ops):
    mat = {}
    queue = []

    def add(x, degree):
        v = x.reshape(-1).copy()
        for j, w in mat.items():
            if v[j]:
                v = (v-v[j]*w) % MOD
        if np.any(v):
            j = int(np.flatnonzero(v)[0])
            mat[j] = v*pow(int(v[j]), -1, MOD) % MOD
            queue.append((x, degree))

    for x in ops:
        add(x, 1)
    for x, deg in queue:
        for y in ops:
            add((x@y-y@x) % MOD, deg+1)
    return len(mat), max(d for x, d in queue)


if __name__ == '__main__':
    for size, dim, wanted in [(4, 2, 3), (8, 14, 196)]:
        generators = restricted(size)
        require(generators[0].shape == (dim, dim), 'singlet dimension')
        rank, depth = lie_rank(generators)
        require(rank == wanted, 'commutator rank')
        print(size, 'spins, singlet dimension', dim,
              'commutator rank', rank, 'largest word degree used', depth)
