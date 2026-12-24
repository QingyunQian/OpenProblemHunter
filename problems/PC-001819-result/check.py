def check(value):
    if not value:
        raise ArithmeticError("test failed")

import cmath
from fractions import Fraction as F
from itertools import product
from math import cos, exp, pi, sin, sqrt

# 1. Exact conflict-set volumes and causal arrow equivalence
for d in range(1, 4):
    check(F(2 * (2 ** (d + 1) - 2), d + 1) == [2, 4, 7][d - 1])
for t, r in product(range(20), repeat=2):
    if r > t:
        check((r <= 8 + t and r <= 8 - t) == (r + t <= 8))

# 2. Exact nonselective collapse channel on commuting Z-smearing
for p, q in product([-1, 1], repeat=2):
    vals = []
    for z in [-1, 1]:
        x = p + 0.7 * z
        y = q + 0.7 * z
        vals.append(
            sum(exp(-((k / 100 - x) ** 2 + (k / 100 - y) ** 2) / 4) for k in range(-1500, 1501))
            / (100 * sqrt(2 * pi))
        )
    check(all(abs(v - exp(-((p - q) ** 2) / 8)) < 1e-12 for v in vals))

# 3. Non-commuting event-dependent spin axes + local one-site Hamiltonians on a 2-spin Bell state:
#    Verify (a) [Q1, Q2] != 0, (b) reversing causal order changes the joint state,
#    (c) Alice's reduced state rho_A is invariant under arbitrary local CPTP operations by Bob.
def matmul(A, B):
    n = len(A)
    return [[sum(A[i][k] * B[k][j] for k in range(n)) for j in range(n)] for i in range(n)]

def dagger(A):
    n = len(A)
    return [[A[j][i].conjugate() for j in range(n)] for i in range(n)]

def kron(A, B):
    ra, ca = len(A), len(A[0])
    rb, cb = len(B), len(B[0])
    return [[A[i // rb][j // cb] * B[i % rb][j % cb] for j in range(ca * cb)] for i in range(ra * rb)]

def frob_diff(A, B):
    return sqrt(sum(abs(A[i][j] - B[i][j]) ** 2 for i in range(len(A)) for j in range(len(A))))

def su2_exp(theta, nx, ny, nz):
    # exp(-i * theta * (n . sigma))
    c, s = cos(theta), sin(theta)
    return [
        [complex(c, -s * nz), complex(-s * ny, -s * nx)],
        [complex(s * ny, -s * nx), complex(c, s * nz)],
    ]

def pauli_combo(nx, ny, nz):
    return [
        [complex(nz, 0.0), complex(nx, -ny)],
        [complex(nx, ny), complex(-nz, 0.0)],
    ]

I2 = [[1 + 0j, 0j], [0j, 1 + 0j]]

def make_Q(wA, wB, n):
    P = pauli_combo(*n)
    QA = kron(P, I2)
    QB = kron(I2, P)
    return [[wA * QA[i][j] + wB * QB[i][j] for j in range(4)] for i in range(4)]

def collapse_channel(rho, wA, wB, n, s=1.0):
    # Exact nonselective Gaussian channel via fine midpoint quadrature over xi ~ N(0, 1/(4 s^2))
    # (Gaussian tail beyond 8 sigma < 1e-14)
    sig = 1.0 / (2.0 * s)
    M = 200
    dxi = 16.0 * sig / M
    out = [[0j] * 4 for _ in range(4)]
    for k in range(M):
        xi = -8.0 * sig + (k + 0.5) * dxi
        wt = exp(-0.5 * (xi / sig) ** 2) * dxi / (sqrt(2.0 * pi) * sig)
        U = kron(su2_exp(xi * wA, *n), su2_exp(xi * wB, *n))
        tmp = matmul(matmul(U, rho), dagger(U))
        for i in range(4):
            for j in range(4):
                out[i][j] += wt * tmp[i][j]
    return out

def apply_U(rho, U):
    return matmul(matmul(U, rho), dagger(U))

def ptrace_B(rho):
    return [
        [rho[0][0] + rho[1][1], rho[0][2] + rho[1][3]],
        [rho[2][0] + rho[3][1], rho[2][2] + rho[3][3]],
    ]

# Non-commuting axes n1 = z, n2 = x and local one-site Hamiltonians
n1, w1 = (0.0, 0.0, 1.0), (1.0, 0.7)
n2, w2 = (1.0, 0.0, 0.0), (0.8, 0.6)
Q1, Q2 = make_Q(w1[0], w1[1], n1), make_Q(w2[0], w2[1], n2)
comm = [[matmul(Q1, Q2)[i][j] - matmul(Q2, Q1)[i][j] for j in range(4)] for i in range(4)]
check(frob_diff(comm, [[0j] * 4 for _ in range(4)]) > 1.0)

# Initial maximally entangled Bell state |Phi+> = (|00> + |11>)/sqrt(2)
rho0 = [[0j] * 4 for _ in range(4)]
for i in (0, 3):
    for j in (0, 3):
        rho0[i][j] = 0.5 + 0j

# Local one-site Hamiltonian evolution between collapses
U_free = kron(su2_exp(0.45, 0.0, 1.0, 0.0), su2_exp(0.35, 0.6, 0.0, 0.8))

# Order 1 -> free -> 2 vs Order 2 -> free -> 1
rho_12 = collapse_channel(apply_U(collapse_channel(rho0, *w1, n1), U_free), *w2, n2)
rho_21 = collapse_channel(apply_U(collapse_channel(rho0, *w2, n2), U_free), *w1, n1)
order_gap = frob_diff(rho_12, rho_21)
check(order_gap > 0.05)

# Compare Alice's reduced state with Bob applying arbitrary local CPTP operations (unitary + amplitude damping)
rhoA_ref = ptrace_B(rho_12)
# Bob applies local unitary U_B before, between, and after
UB1 = kron(I2, su2_exp(0.9, 0.3, 0.4, sqrt(1.0 - 0.25)))
UB2 = kron(I2, su2_exp(1.2, 0.0, 1.0, 0.0))
rho_bob_u = collapse_channel(apply_U(apply_U(collapse_channel(apply_U(rho0, UB1), *w1, n1), U_free), UB2), *w2, n2)
check(frob_diff(ptrace_B(rho_bob_u), rhoA_ref) < 1e-12)

# Bob applies non-unitary amplitude damping channel (gamma = 0.6) between collapses
gam = 0.6
K0 = kron(I2, [[1 + 0j, 0j], [0j, complex(sqrt(1.0 - gam), 0.0)]])
K1 = kron(I2, [[0j, complex(sqrt(gam), 0.0)], [0j, 0j]])
mid = apply_U(collapse_channel(rho0, *w1, n1), U_free)
mid_ad = [[apply_U(mid, K0)[i][j] + apply_U(mid, K1)[i][j] for j in range(4)] for i in range(4)]
rho_bob_ad = collapse_channel(mid_ad, *w2, n2)
check(frob_diff(ptrace_B(rho_bob_ad), rhoA_ref) < 1e-12)

print(f"3 exclusion volumes, arrow tests, reduced dephasing, non-commuting order gap={order_gap:.4f} and Bell-state no-signaling (<1e-12)")
