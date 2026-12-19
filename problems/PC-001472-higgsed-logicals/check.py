def rank(rows):
    piv = {}
    for x in rows:
        while x:
            k = x.bit_length() - 1
            if k not in piv:
                piv[k] = x
                break
            x ^= piv[k]
    return len(piv)

# 1. Binary triangular clock periodicity: L = 2^m - 1 yields L-1 periodic fractal shifts.
for n in (3, 7, 15, 31):
    def T(r):
        return r ^ ((r >> 1) | ((r & 1) << (n - 1)))

    def constraint(r):
        x = r
        for _ in range(n):
            x = T(x)
        return x ^ r

    k = n - rank([constraint(1 << i) for i in range(n)])
    if k != n - 1:
        raise ArithmeticError
    print("triangular", n, k)

# 2. Direct finite-torus check of the symplectic rank formula
#    k_invisible(1) = (dim L - u - z) / 2 = 0 on the L x L triangular Z-check model.
for n in (3, 7):
    V = n * n
    def idx(i, j):
        return (i % n) * n + (j % n)

    z_checks = [
        (1 << idx(i, j)) | (1 << idx(i + 1, j)) | (1 << idx(i, j + 1))
        for i in range(n)
        for j in range(n)
    ]
    dim_S = rank(z_checks)
    dim_L = 2 * (V - dim_S)
    # Single-site Z_r operators all lie in S^perp and mutually commute, so U_1 is isotropic (z = u).
    single_Z = [1 << s for s in range(V)]
    u = rank(z_checks + single_Z) - dim_S
    z = u
    k_inv = (dim_L - u - z) // 2
    if dim_L != 2 * (n - 1) or u != n - 1 or z != n - 1 or k_inv != 0:
        raise ArithmeticError((n, dim_L, u, z, k_inv))
    print(f"triangular_symplectic L={n} dimL={dim_L} u={u} z={z} k_invisible={k_inv}")

# 3. Benchmark: finite-torus logical qubit counts for Haah's 3D cubic code (arXiv:1204.1063).
for n in (2, 3, 4, 5):
    V = n ** 3
    F = [0, 1, n, n * n]
    G = [0, 1 + n, n + n * n, n * n + 1]

    def shift(a, b):
        return sum(((a // (n ** i) + b // (n ** i)) % n) * n ** i for i in range(3))

    def poly(a, P):
        return sum(1 << shift(a, b) for b in P)

    k = 2 * (V - rank([poly(a, F) | (poly(a, G) << V) for a in range(V)]))
    if k < 2:
        raise ArithmeticError
    print("cubic", n, k)

# 4. Odd-prime ternary (p=3) triangular transfer periodicity at L = 3^m - 1.
for n in (2, 8, 26):
    def transfer(v):
        return [(-v[j] - v[(j + 1) % n]) % 3 for j in range(n)]

    for i in range(n):
        row = transfer([int(i == j) for j in range(n)])
        w = row
        for _ in range(n):
            w = transfer(w)
        if row != w:
            raise ArithmeticError("ternary")
    print("ternary torus", n, "transfer periodic on image")
