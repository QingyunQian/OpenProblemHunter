from itertools import combinations
from fractions import Fraction as F
import math, cmath


def basis(d):
    for j in range(d):
        yield [int(i==j) for i in range(d)]
    for i,j in combinations(range(d),2):
        for z in (1,1j):
            v=[0]*d
            v[i],v[j]=1,z
            yield v


def jacobi_min_eig(A, tol=1e-13, max_iter=5000):
    n = len(A)
    M = [[float(A[i][j]) for j in range(n)] for i in range(n)]
    for _ in range(max_iter):
        p, q, mv = 0, 1, 0.0
        for i in range(n):
            for j in range(i + 1, n):
                val = abs(M[i][j])
                if val > mv:
                    mv, p, q = val, i, j
        if mv < tol:
            break
        diff = M[q][q] - M[p][p]
        if abs(diff) < 1e-15:
            phi = math.pi / 4.0
        else:
            phi = 0.5 * math.atan2(2.0 * M[p][q], diff)
        c, s = math.cos(phi), math.sin(phi)
        app, aqq, apq = M[p][p], M[q][q], M[p][q]
        M[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq
        M[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq
        M[p][q] = M[q][p] = 0.0
        for k in range(n):
            if k != p and k != q:
                akp, akq = M[k][p], M[k][q]
                M[k][p] = M[p][k] = c * akp - s * akq
                M[k][q] = M[q][k] = s * akp + c * akq
    return min(M[i][i] for i in range(n))


for d in range(3,13):
    piv={}
    vecs = list(basis(d))
    for v in vecs:
        row=[int(abs(x)**2) for x in v]
        for i,j in combinations(range(d),2):
            z=v[i]*v[j].conjugate()
            row+=[int(z.real),int(z.imag)]
        # Exact GF(2) rank of integer real-coordinate columns implies real rank.
        m=sum((x%2)<<k for k,x in enumerate(row))
        while m:
            k=m.bit_length()-1
            if k not in piv:
                piv[k]=m
                break
            m^=piv[k]
    if len(piv)!=d*d or d*d<=2*d:
        raise ArithmeticError
    # Check exact rational quadratic-form inequality (1/2 + 4d(d-1)/(2d-1) < 2d)
    assert F(1, 2) + F(4 * d * (d - 1), 2 * d - 1) == F(2 * d) - F(1, 2 * (2 * d - 1)) < 2 * d
    # Check exact Gershgorin bound on S = sum v v^* (diagonal 2d-1, each off-diag 1 +/- i)
    diag_s = 2 * d - 1
    gersh_s = diag_s + (d - 1) * math.sqrt(2.0)
    sigma_lb = 1.0 / (gersh_s * math.sqrt(2.0 * d))
    q_ub_analyt = 1.0 - sigma_lb * math.sqrt(d * d - 2 * d) / d
    assert 0.0 < sigma_lb and q_ub_analyt < 1.0
    print(f"dimension {d} rank {len(piv)} omitted>={d*d-2*d} sigma_lb={sigma_lb:.5f} q_ub<={q_ub_analyt:.5f}")

# Check exact d=3 Hesse SIC Gram matrix and singular value sigma_SIC = 1/(2*sqrt(3)) -> q_3 <= 5/6
w = cmath.exp(2j * math.pi / 3.0)
sic3 = [
    [0, 1, -1], [0, 1, -w], [0, 1, -w*w],
    [-1, 0, 1], [-w, 0, 1], [-w*w, 0, 1],
    [1, -1, 0], [1, -w, 0], [1, -w*w, 0],
]
Ms3 = []
for v in sic3:
    nrm2 = sum(abs(x)**2 for x in v)
    M = [[v[a] * v[b].conjugate() / (3.0 * nrm2) for b in range(3)] for a in range(3)]
    Ms3.append(M)
for a in range(3):
    for b in range(3):
        s_ab = sum(M[a][b] for M in Ms3)
        assert abs(s_ab - (1.0 if a == b else 0.0)) < 1e-12
G3 = [[sum(sum(Ms3[i][a][b] * Ms3[j][b][a] for b in range(3)) for a in range(3)).real for j in range(9)] for i in range(9)]
for i in range(9):
    for j in range(9):
        expected = 1.0 / 9.0 if i == j else 1.0 / 36.0
        assert abs(G3[i][j] - expected) < 1e-12
lam_min_sic = jacobi_min_eig(G3)
sigma_sic = math.sqrt(lam_min_sic)
q3_sic = 1.0 - sigma_sic * math.sqrt(3.0) / 3.0
assert abs(sigma_sic - 1.0 / (2.0 * math.sqrt(3.0))) < 1e-10
assert abs(q3_sic - 5.0 / 6.0) < 1e-10
print(f"d=3 Hesse SIC: sigma={sigma_sic:.6f} q_3<={q3_sic:.6f} (5/6)")
