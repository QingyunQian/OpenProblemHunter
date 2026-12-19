import cmath
import math

# 1. Nonnormal 2x2 transition matrix (trace 1)
a, b, c, d = 0.7 + 0.35j, 1.1 - 0.2j, 0.08j, 0.3 - 0.35j
p1 = a + d
p2 = a * a + d * d + 2 * b * c
e2 = (p1 * p1 - p2) / 2
if abs(e2 - (a * d - b * c)) > 1e-13:
    raise ArithmeticError("Newton identity failed for 2x2")
r = cmath.sqrt(p1 * p1 - 4 * e2)
roots = [(p1 + r) / 2, (p1 - r) / 2]
v = sum(z * cmath.log(z) for z in roots).imag


def phase_from_roots(rs, s):
    return cmath.phase(sum(z * cmath.exp(s * cmath.log(z)) for z in rs))


for h in (1e-3, 1e-4, 1e-5):
    q = (phase_from_roots(roots, h) - phase_from_roots(roots, -h)) / (2 * h)
    if abs(q - v) > h * h + 1e-10:
        raise ArithmeticError("2x2 finite difference failed")
    print("2x2 step %g phase %.9f target %.9f" % (h, q, v))

for s in (-0.003, 0.003):
    x, y = roots
    u, w = [cmath.exp(s * cmath.log(z)) for z in roots]
    c2 = (u - w) / (x - y)
    c1 = u - c2 * x
    w1 = 0.22 + 0.01j
    fringe = (c1 / w1 * (p1 * w1) + c2 / w1**2 * (p2 * w1**2)) / (
        abs(c1 / w1) + abs(c2 / w1**2)
    )
    if abs(cmath.phase(fringe) - phase_from_roots(roots, s)) > 1e-13:
        raise ArithmeticError("2x2 calibrated fringe failed")
    print("2x2 calibrated", s, round(cmath.phase(fringe), 10))


# 2. Non-diagonalizable 3x3 transition matrix with a 2x2 Jordan block (trace 1)
def matmul(A, B):
    n = len(A)
    return [
        [sum(A[i][k] * B[k][j] for k in range(n)) for j in range(n)]
        for i in range(n)
    ]


def matinv3(M):
    a00, a01, a02 = M[0]
    a10, a11, a12 = M[1]
    a20, a21, a22 = M[2]
    c00 = a11 * a22 - a12 * a21
    c01 = -(a10 * a22 - a12 * a20)
    c02 = a10 * a21 - a11 * a20
    c10 = -(a01 * a22 - a02 * a21)
    c11 = a00 * a22 - a02 * a20
    c12 = -(a00 * a21 - a01 * a20)
    c20 = a01 * a12 - a02 * a11
    c21 = -(a00 * a12 - a02 * a10)
    c22 = a00 * a11 - a01 * a10
    det = a00 * c00 + a01 * c01 + a02 * c02
    return [
        [c00 / det, c10 / det, c20 / det],
        [c01 / det, c11 / det, c21 / det],
        [c02 / det, c12 / det, c22 / det],
    ]


def trace(M):
    return sum(M[i][i] for i in range(len(M)))


def mat_sub_scalar(M, lam):
    n = len(M)
    return [[M[i][j] - (lam if i == j else 0.0) for j in range(n)] for i in range(n)]


lam1 = 0.35 + 0.15j
lam2 = 1.0 - 2.0 * lam1  # 0.30 - 0.30j
J = [
    [lam1, 1.0 + 0.0j, 0.0j],
    [0.0j, lam1, 0.0j],
    [0.0j, 0.0j, lam2],
]
S = [
    [1.0 + 0.0j, 0.4j, -0.3 + 0.0j],
    [0.2 + 0.0j, 1.1 + 0.0j, 0.5j],
    [-0.1j, 0.3 + 0.0j, 0.9 + 0.0j],
]
Sinv = matinv3(S)
T = matmul(matmul(S, J), Sinv)

# Confirm non-diagonalizability: (T - lam1 I)(T - lam2 I) != 0, while (T - lam1 I)^2 (T - lam2 I) == 0
A1 = mat_sub_scalar(T, lam1)
A2 = mat_sub_scalar(T, lam2)
M_red = matmul(A1, A2)
M_min = matmul(A1, M_red)
norm_red = max(abs(M_red[i][j]) for i in range(3) for j in range(3))
norm_min = max(abs(M_min[i][j]) for i in range(3) for j in range(3))
if norm_red < 1e-2 or norm_min > 1e-13:
    raise ArithmeticError("Jordan structure check failed")

# Integer swap moments p1, p2, p3 and Newton's identities
T2 = matmul(T, T)
T3 = matmul(T2, T)
jp1, jp2, jp3 = trace(T), trace(T2), trace(T3)
je1 = jp1
je2 = (je1 * jp1 - jp2) / 2
je3 = (je2 * jp1 - je1 * jp2 + jp3) / 3
true_e1 = 2 * lam1 + lam2
true_e2 = lam1 * lam1 + 2 * lam1 * lam2
true_e3 = lam1 * lam1 * lam2
if max(abs(je1 - true_e1), abs(je2 - true_e2), abs(je3 - true_e3)) > 1e-13:
    raise ArithmeticError("3x3 Newton identity failed")

# Functional calculus trace Tr(T^{1+s}): Jordan nilpotent drops out
j_roots = [lam1, lam1, lam2]
v_jordan = sum(z * cmath.log(z) for z in j_roots).imag
for s in (-0.003, 0.003):
    f1 = cmath.exp((1 + s) * cmath.log(lam1))
    df1 = (1 + s) * cmath.exp(s * cmath.log(lam1))
    f2 = cmath.exp((1 + s) * cmath.log(lam2))
    J_pow = [[f1, df1, 0.0j], [0.0j, f1, 0.0j], [0.0j, 0.0j, f2]]
    T_pow = matmul(matmul(S, J_pow), Sinv)
    tr_direct = trace(T_pow)
    u1, u2 = cmath.exp(s * cmath.log(lam1)), cmath.exp(s * cmath.log(lam2))
    jc2 = (u1 - u2) / (lam1 - lam2)
    jc1 = u1 - jc2 * lam1
    w1 = 0.18 - 0.04j
    fringe = (jc1 / w1 * (jp1 * w1) + jc2 / w1**2 * (jp2 * w1**2)) / (
        abs(jc1 / w1) + abs(jc2 / w1**2)
    )
    if abs(cmath.phase(fringe) - cmath.phase(tr_direct)) > 1e-13:
        raise ArithmeticError("3x3 Jordan calibrated fringe failed")
    print("3x3 Jordan calibrated", s, round(cmath.phase(fringe), 10))

h = 1e-5
q_j = (phase_from_roots(j_roots, h) - phase_from_roots(j_roots, -h)) / (2 * h)
if abs(q_j - v_jordan) > 1e-9:
    raise ArithmeticError("3x3 Jordan phase slope failed")
print(
    "3x3 Jordan non-diag norm %.3f slope %.9f target %.9f"
    % (norm_red, q_j, v_jordan)
)

# 3. Sheet-shift non-identifiability (same integer moments, shifted log branch)
v_shifted = (
    2 * lam1 * (cmath.log(lam1) + 2j * math.pi) + lam2 * cmath.log(lam2)
).imag
expected_shift = 2 * math.pi * (2 * lam1.real)
if abs((v_shifted - v_jordan) - expected_shift) > 1e-12:
    raise ArithmeticError("sheet shift mismatch")
print("sheet shift delta_v %.9f expected %.9f" % (v_shifted - v_jordan, expected_shift))

# 4. Contour error certificate verification on 2x2 example (p1 = 1 exact, p2 perturbed)
dp2 = -3e-4 + 2e-4j
p2_tilde = p2 + dp2
e2_tilde = (p1 * p1 - p2_tilde) / 2
r_tilde = cmath.sqrt(p1 * p1 - 4 * e2_tilde)
roots_tilde = [(p1 + r_tilde) / 2, (p1 - r_tilde) / 2]
v_tilde = sum(z * cmath.log(z) for z in roots_tilde).imag
actual_err = abs(v - v_tilde)

# Two disjoint circle contours Gamma_1, Gamma_2 in C \ (-inf, 0] enclosing each root
radius = 0.15
if abs(roots_tilde[0] - roots_tilde[1]) <= 2.0 * radius + 0.1:
    raise ArithmeticError("contours not disjoint")
if any(rt.real - radius <= 0.0 for rt in roots_tilde):
    raise ArithmeticError("contour crosses branch cut")
if any(min(abs(z - rt) for rt in roots_tilde) >= radius - 0.05 for z in roots):
    raise ArithmeticError("true root not strictly inside contour")

n_pts = 2048
cert_bound = 0.0
max_rho = 0.0
for center in roots_tilde:
    rho = 0.0
    sup_weight = 0.0
    for k in range(n_pts):
        th = 2.0 * math.pi * k / n_pts
        z = center + radius * cmath.exp(1j * th)
        Pz = z * z - p1 * z + e2
        Ptz = z * z - p1 * z + e2_tilde
        ratio = abs(Pz - Ptz) / abs(Ptz)
        if ratio > rho:
            rho = ratio
        wt = abs(1.0 + cmath.log(z))
        if wt > sup_weight:
            sup_weight = wt
    if rho >= 1.0:
        raise ArithmeticError("contour condition rho < 1 violated")
    if rho > max_rho:
        max_rho = rho
    cert_bound += radius * sup_weight * (-math.log(1.0 - rho))

if actual_err > cert_bound:
    raise ArithmeticError("contour bound violated")
print(
    "contour check max_rho %.6f actual_err %.9f bound %.9f"
    % (max_rho, actual_err, cert_bound)
)
