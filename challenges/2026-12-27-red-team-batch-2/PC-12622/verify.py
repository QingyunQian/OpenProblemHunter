"""Verify Eq. (38) vanishing, Theorem 6.2 counterexample, and Table 12 regression for PC-12622 (Zenodo 18453772)."""
import math

# 1. Explicit 2x2 verification of Eq. (38) failure for a two-step history x=(0,0), x'=(0,1)
# Choose Pauli-X Hamiltonian H = sigma_x so Pi_0(t) = U^dag Pi_0 U does not commute with Pi_0(0).
t1, t2 = 0.0, 0.7
c, s = math.cos(t2), math.sin(t2)
# U(t) = cos(t) I - i sin(t) sigma_x
# Pi_0 = [[1,0],[0,0]], Pi_1 = [[0,0],[0,1]]
def matmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(2)) for j in range(2)] for i in range(2)]

def dag(A):
    return [[A[j][i].conjugate() for j in range(2)] for i in range(2)]

def U(t):
    ct, st = math.cos(t), math.sin(t)
    return [[complex(ct, 0), complex(0, -st)], [complex(0, -st), complex(ct, 0)]]

P0 = [[1+0j, 0j], [0j, 0j]]
P1 = [[0j, 0j], [0j, 1+0j]]

def P_heis(P, t):
    return matmul(dag(U(t)), matmul(P, U(t)))

# True C_x^dag C_{x'} for x=(0,0), x'=(1,0) (differing at k=1, t1=0; matching at k=2, t2=0.7)
Cx = matmul(P_heis(P0, t2), P_heis(P0, t1))
Cxp = matmul(P_heis(P0, t2), P_heis(P1, t1))
true_prod = matmul(dag(Cx), Cxp)
true_norm = math.sqrt(sum(abs(true_prod[i][j]) ** 2 for i in range(2) for j in range(2)))

# Marquez Eq. (38) RHS: (prod_{k not in D} P_{x_k}(t_k)) * (prod_{k in D} P_{x_k}(t_k)^dag P_{x'_k}(t_k))
eq38_rhs = matmul(P_heis(P0, t2), matmul(dag(P_heis(P0, t1)), P_heis(P1, t1)))
eq38_norm = math.sqrt(sum(abs(eq38_rhs[i][j]) ** 2 for i in range(2) for j in range(2)))

assert true_norm > 0.3, f"Expected nonzero true C_x^dag C_x', got {true_norm}"
assert eq38_norm == 0.0, f"Expected identically zero Eq. (38) RHS, got {eq38_norm}"

# 2. Theorem 6.2 counterexample: Born probability p=0.9 vs maverick frequency q=0.5
p_born, q_mav = 0.9, 0.5
e_born = 2.0 * p_born * (1.0 - p_born)  # 0.18
e_mav = 2.0 * q_mav * (1.0 - q_mav)     # 0.50
assert e_mav > e_born and abs(e_born - 0.18) < 1e-12 and abs(e_mav - 0.50) < 1e-12

# 3. Table 12 regression check vs Sec. 7.2
t12 = [(50, 1.09), (100, 1.39), (150, 1.54), (200, 1.55), (300, 2.07), (400, 2.25), (500, 2.17)]
xs = [math.log(D) for D, _ in t12]
ys = [a for _, a in t12]
mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
inter = my - slope * mx
r_corr = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / math.sqrt(
    sum((x - mx) ** 2 for x in xs) * sum((y - my) ** 2 for y in ys)
)
assert min(ys) == 1.09 and max(ys) == 2.25
assert abs(slope - 0.5255) < 0.001 and abs(inter - (-1.0348)) < 0.001 and abs(r_corr - 0.9645) < 0.001

print(f"PASS PC-12622 check: ||C_x^dag C_x'||={true_norm:.4f} vs Eq.(38)={eq38_norm:.1f}; E_born/L={e_born:.2f} < E_mav/L={e_mav:.2f}; Table12 alpha={slope:.4f}*ln(D){inter:+.4f} (r={r_corr:.4f})")
