"""Exact checks using exponents modulo three, rational arithmetic, and the explicit collision-free unitary."""
import cmath
import math
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product, permutations


def check(b, msg="identity failed"):
    if not b:
        raise ValueError(msg)


for d in range(2, 9):
    # Symmetric-square weights of the diagonal subgroup.
    labels = {tuple(int(k == i) + int(k == j) for k in range(1, d))
              for i, j in combinations_with_replacement(range(d), 2)}
    check(len(labels) == d*(d+1)//2)
    f = Q(2*d, d+1)
    check(f/d**2 == 2*(d-f)/(d*d*(d-1)) == Q(2, d*(d+1)))
    for m in range(2, d+2):
        v = Q(d*(d+1), 2)*(Q(1,d*d)+Q((d-1)**2,d*d*m*(d-1)))-1
        check(v == Q((d-1)*(d+1-m), 2*d*m))
print("monomial weights and frame variance identities through d=8")
for a, b, j, k in product(range(3), repeat=4):
    phases = [((a-b)*i*i+(j-k)*i) % 3 for i in range(3)]
    diffs = [(x-y) % 3 for x, y in product(phases, repeat=2)]
    check(diffs.count(1) == diffs.count(2))
    check(diffs.count(0)-diffs.count(1) == (3 if a!=b else 9*int(j==k)))
    if j != k:
        check(sorted(2*i*(j-k)%3 for i in range(3)) == [0,1,2])
print("qutrit chirps and squared Fourier orthogonality verified")


def make_U0(d, eps, theta):
    n = d - 1
    eta = cmath.exp(2j * math.pi / n)
    alpha = math.pi / (2 * n)
    inv_rn = 1.0 / math.sqrt(n)
    # V0 = 1 (+) F_n, then right-multiply by R_2(theta) (+) I_{d-2}
    V = [[0j] * d for _ in range(d)]
    V[0][0] = math.cos(theta)
    V[0][1] = -math.sin(theta)
    for r in range(n):
        c0 = inv_rn * (eta ** 0)
        V[r + 1][0] = c0 * math.sin(theta)
        V[r + 1][1] = c0 * math.cos(theta)
        for col in range(1, n):
            V[r + 1][col + 1] = inv_rn * (eta ** (r * col))
    # Left-multiply by G12(eps) * G13_tilde(eps)
    ce, se = math.cos(eps), math.sin(eps)
    ea = cmath.exp(1j * alpha)
    eac = ea.conjugate()
    U0 = [row[:] for row in V]
    w0 = [ce * ce, se, ea * ce * se]
    w1 = [-ce * se, ce, -ea * se * se]
    w2 = [-eac * se, 0.0j, ce]
    for j in range(d):
        v0, v1, v2 = V[0][j], V[1][j], V[2][j]
        U0[0][j] = w0[0] * v0 + w0[1] * v1 + w0[2] * v2
        U0[1][j] = w1[0] * v0 + w1[1] * v1 + w1[2] * v2
        U0[2][j] = w2[0] * v0 + w2[2] * v2
    return U0


def F_quartic(U):
    return sum((abs(z) ** 4) for row in U for z in row)


primes = [2, 3, 5, 7, 11, 13]
omega = cmath.exp(2j * math.pi / 3)
for d in range(3, 7):
    eps = 0.05
    th1 = 0.5 * math.asin(math.sqrt(2 * (d - 1) / (d * (d + 1))))
    sin2_2 = 5.0 / 6.0 if d == 3 else 6.0 * (d - 1) / (d * (d + 1))
    th2 = 0.5 * math.asin(math.sqrt(sin2_2))
    target = 2.0 * d / (d + 1.0)
    lo, hi = th1, th2
    check(F_quartic(make_U0(d, eps, lo)) > target > F_quartic(make_U0(d, eps, hi)))
    for _ in range(70):
        mid = 0.5 * (lo + hi)
        if F_quartic(make_U0(d, eps, mid)) > target:
            lo = mid
        else:
            hi = mid
    U0 = make_U0(d, eps, 0.5 * (lo + hi))
    tw = [cmath.exp(1j * math.sqrt(primes[k])) for k in range(d)]
    U = [[tw[k] * U0[k][j] for j in range(d)] for k in range(d)]
    u_err2 = 0.0
    for i in range(d):
        for j in range(d):
            ip = sum(U[k][i].conjugate() * U[k][j] for k in range(d))
            u_err2 += abs(ip - (1.0 if i == j else 0.0)) ** 2
    check(math.sqrt(u_err2) < 1e-13, "unitarity failed")
    check(abs(F_quartic(U) - target) < 1e-13, "F(U) mismatch")
    check(min(abs(z) for row in U for z in row) > 1e-3, "zero entry encountered")
    row1 = sorted(abs(U[0][j]) for j in range(d))
    check(min(row1[j + 1] - row1[j] for j in range(d - 1)) > 1e-3, "duplicate row-1 modulus")
    if d <= 4:
        # Full monomial orbit check + exact 2-design identity check.
        rays = []
        cols = [[U[k][j] for k in range(d)] for j in range(d)]
        for perm in permutations(range(d)):
            for exps in product((0, 1, 2), repeat=d - 1):
                ph = [1.0] + [omega ** e for e in exps]
                for c in cols:
                    rays.append([ph[r] * c[perm[r]] for r in range(d)])
        n_rays = len(rays)
        check(n_rays == d * (3 ** (d - 1)) * math.factorial(d))
        max_ov = 0.0
        for a_idx in range(n_rays):
            va = rays[a_idx]
            for b_idx in range(a_idx + 1, n_rays):
                vb = rays[b_idx]
                ov = abs(sum(va[k].conjugate() * vb[k] for k in range(d)))
                if ov > max_ov:
                    max_ov = ov
        check(max_ov < 1.0 - 1e-4, f"orbit ray collision at d={d}: max_ov={max_ov}")
        # Verify average (|v><v|)^{\otimes 2} = (2/(d(d+1))) P_sym on a test Hermitian matrix or entrywise
        des_err2 = 0.0
        coef = 2.0 / (d * (d + 1))
        for i, j, k, l in product(range(d), repeat=4):
            val = sum(v[i] * v[j] * v[k].conjugate() * v[l].conjugate() for v in rays) / n_rays
            exp_val = coef * 0.5 * (int(i == k and j == l) + int(i == l and j == k))
            des_err2 += abs(val - exp_val) ** 2
        check(math.sqrt(des_err2) < 1e-13, "2-design moment mismatch")
print("explicit collision-free F=2d/(d+1) unitary verified for d=3..6 and full G_d orbit for d=3,4")
