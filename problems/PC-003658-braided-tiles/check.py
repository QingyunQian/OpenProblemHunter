from itertools import product
from math import exp as mexp

# Input labels m,n. Entries are output labels n,m and a base-3 exponent mn.
# Physically this is the Z_3 analogue of the fermionic SWAP gate on active legs.
def gate(l, r):
    return r, l, l[0] * r[1] % 3

for i in [0, 1]:
    inp = set()
    out = set()
    for a, b, c, d in product(range(3), repeat=4):
        l, r = (a, b), (c, d)
        p, q, phase = gate(l, r)
        # time or space scattering
        x, y = ((l, r), (p, q)) if not i else ((l, p), (r, q))
        inp.add(x)
        out.add(y)
    if len(inp) != 81 or len(out) != 81:
        raise ArithmeticError
print("dual maps have 81 distinct input and output pairs")

for m, n in product(range(3), repeat=2):
    for q in [1, 2]:
        if ((m + q) * n - m * n - q * n) % 3:
            raise ArithmeticError
        if (m * (n + q) - m * n - q * m) % 3:
            raise ArithmeticError

# Weyl words in X^x Z^z order, followed by a base-3 phase exponent.
def prod(A, B):
    x, z, p = A
    y, w, q = B
    return (
        tuple((a + b) % 3 for a, b in zip(x, y)),
        tuple((a + b) % 3 for a, b in zip(z, w)),
        (p + q + sum(a * b for a, b in zip(z, y))) % 3,
    )

def F(j, s, q):
    return (
        tuple(q * (i == j) % 3 for i in range(6)),
        tuple(s * q * (i < j) % 3 for i in range(6)),
        0,
    )

for i, j in product(range(6), repeat=2):
    if i == j:
        continue
    for s, t, q, r in product([1, -1], repeat=4):
        A = F(i, s, q)
        B = F(j, t, r)
        e = (-t if i < j else s) * q * r
        if (prod(A, B)[2] - prod(B, A)[2] - e) % 3:
            raise ArithmeticError

for n in range(2, 10):
    for a in product([-1, 1], repeat=n):
        if sum(a) % 3:
            continue
        if (n - sum(q * r for i, q in enumerate(a) for r in a[i + 1 :])) % 3:
            raise ArithmeticError

# Complete finite verification that the Z_3 parafermionic SWAP acts as exact
# one-site chiral translation on the string operators F^+ and F^-.
for m, n, q in product(range(3), repeat=3):
    # U X_left^q = Z_left^q X_right^q U  =>  U F_j^+(q) U^dagger = F_{j+1}^+(q)
    if (gate(((m + q) % 3, 0), (0, n))[2] - gate((m, 0), (0, n))[2] - n * q) % 3:
        raise ArithmeticError
    # U (Z_left^-q X_right^q) = X_left^q U  =>  U F_{j+1}^-(q) U^dagger = F_j^-(q)
    if (gate((m, 0), (0, (n + q) % 3))[2] - gate((m, 0), (0, n))[2] - m * q) % 3:
        raise ArithmeticError
print("free chiral transport on F+/F-, exchange statistics, and neutral phases pass")

# Rounding and cut error scaling for both the prescribed conformal kernel
# (u*v)^(-4/3) and an illustrative non-conformal damped kernel with identical
# Z_3 exchange phases (demonstrating that the construction reproduces arbitrary
# prescribed smooth neutral chiral data rather than identifying a CFT dynamically).
kernels = [
    ("conformal", lambda u, v: (u * v) ** (-4 / 3)),
    ("nonconformal_damped", lambda u, v: (u * v) ** (-4 / 3) * mexp(-0.3 * (u + v))),
]
for label, f in kernels:
    for m in [64, 256, 1024, 4096]:
        a = 1 / m
        U = 1.17
        V = 2.31
        u = 2 * a * round(U / (2 * a))
        v = 2 * a * round(V / (2 * a))
        M = 2 * m * m
        err = abs(f(u, v) - f(U, V))
        if err > 5 * a:
            raise ArithmeticError((label, m, err))
        print(f"{label} {m} rounding {err:.8f} cut bound {(v + 4 * a) / (a * M):.8f}")

# Timelike two-point exchange-statistics check by Schrodinger-basis permutations.
# Active sites 0,...,5, ordered time insertions B2(+1, 2) B2(-1, 0).
# The tile density coefficient is selected by the trace-orthogonal word D.
def layer(s, parity, sign):
    out = list(s)
    phase = 0
    for j in range(parity, 5, 2):
        phase += sign * s[j] * s[j + 1]
        out[j], out[j + 1] = s[j + 1], s[j]
    return out, phase

def B(s, q):
    out = list(s)
    for j in [2, 3]:
        out[j] = (out[j] + q) % 3
    return out, q * q - q * s[2]

def evolved(s):
    x, b = B(s, -1)
    x, c = layer(x, 0, 1)
    x, d = layer(x, 1, 1)
    x, e = B(x, 1)
    x, f = layer(x, 1, -1)
    x, g = layer(x, 0, -1)
    return x, (b + c + d + e + f + g) % 3

def canonical(s):
    x = list(s)
    p = 0
    # D = F_0^+(1) F_2^+(-1) F_3^-(-1) F_5^-(1)
    for j, sign, q in [(5, -1, 1), (3, -1, -1), (2, 1, -1), (0, 1, 1)]:
        p += sign * q * sum(x[:j])
        x[j] = (x[j] + q) % 3
    return x, p % 3

cnt = 0
for s in product(range(3), repeat=6):
    t, p = evolved(s)
    u, q = canonical(s)
    if t != u or (p - q) % 3 != 1:
        raise ArithmeticError("timelike phase")
    cnt += 1
print("timelike product equals omega times sorted word on", cnt, "basis vectors")
