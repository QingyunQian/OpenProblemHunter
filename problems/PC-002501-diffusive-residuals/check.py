from fractions import Fraction as Q
from math import prod


def bound(t,k):
    # floor(sqrt(t)), sqrt(pi)>1 and e>8/3.
    s=max(a for a in range(1,t+1) if a*a<=t)
    return (Q(prod(2*j+1 for j in range(k)),(8*t)**k*s)
            +2*Q(3,8)**t+Q(1,10**6))


for k in (1,2,4):
    for t in (8,16,24,64,80,96):
        f=bound(t,k)*2**(t//4)
        print("order",k,"time",t,"relative radius ceil ppm",-((-10**6*f)//1))
        if k==4 and t<=24 and f>=Q(1,100):
            raise ArithmeticError
print("signal below measurement radius at time 80",Q(1,2**20)<Q(1,10**6))

# Coupled single-conservation-law cross-SWAP open Lindblad chain verification (L=8 ring + exact rational budget)
from math import comb

def double_fact_odd(k):
    return prod(2*j+1 for j in range(k))

# 1. Exact L=8 cross-SWAP adjoint generator on {Z_{j,A}, Z_{j,B}}
L_ring = 8
n_ops = 2 * L_ring
M_adj = [[Q(0) for _ in range(n_ops)] for _ in range(n_ops)]
for j in range(L_ring):
    jp = (j + 1) % L_ring
    for a in (0, 1):
        for b in (0, 1):
            u, v = 2 * j + a, 2 * jp + b
            M_adj[u][v] += Q(1, 2)
            M_adj[u][u] -= Q(1, 2)
            M_adj[v][u] += Q(1, 2)
            M_adj[v][v] -= Q(1, 2)

def apply_M(vec):
    return [sum(M_adj[row][col] * vec[col] for col in range(n_ops)) for row in range(n_ops)]

# Verify total magnetization conserved, single-species magnetization NOT conserved
tot_vec = [Q(1) for _ in range(n_ops)]
specA_vec = [Q(1) if i % 2 == 0 else Q(0) for i in range(n_ops)]
assert apply_M(tot_vec) == [Q(0)] * n_ops
assert apply_M(specA_vec) != [Q(0)] * n_ops

# Verify Zbar_j diffusion and DeltaZ_j flat-band rate lambda = 2
for j in range(L_ring):
    dz_j = [Q(1, 2) if i == 2*j else (Q(-1, 2) if i == 2*j + 1 else Q(0)) for i in range(n_ops)]
    assert apply_M(dz_j) == [Q(-2) * c for c in dz_j]
    jm, jp = (j - 1) % L_ring, (j + 1) % L_ring
    zbar_j = [Q(1, 2) if i in (2*j, 2*j + 1) else Q(0) for i in range(n_ops)]
    expected = [
        Q(1, 2) if i in (2*jm, 2*jm + 1, 2*jp, 2*jp + 1)
        else (Q(-1) if i in (2*j, 2*j + 1) else Q(0))
        for i in range(n_ops)
    ]
    assert apply_M(zbar_j) == expected
print("Coupled L=8 cross-SWAP generator verified (total mag conserved, species A non-conserved, Zbar diffusive, DeltaZ lambda=2)")

# 2. Exact rational upper bound for coupled model at K=6, t in (3, 4, 5, 6), meas=1e-7
sqrt_pi_lo = Q(1772, 1000)   # 1.772^2 = 3.139984 < pi
two_pi_lo = Q(6283, 1000)    # 6.283 < 2*pi
sqrt3_lo = Q(1732, 1000)     # 1.732^2 = 2.999824 < 3
e_lo = Q(2718, 1000)         # e > 2.718
e_hi = Q(2719, 1000)         # e < 2.719

def sqrt_lo(x):
    s = max(a for a in range(1, 1000 * x + 1) if a * a <= 1000000 * x)
    return Q(s, 1000)

def coupled_radius(t, K=6):
    E1 = Q(2) / sqrt_pi_lo * Q(comb(2*K, K) * double_fact_odd(K)) / ((32 * t)**K * sqrt_lo(t))
    e_m3t = Q(1) / (e_lo**(3 * t))
    E2 = Q(1, 3) * e_m3t
    s3 = Q(0)
    for j in range(K):
        p3 = Q(1) / sqrt3_lo if j == 0 else (Q(3)**j) / sqrt3_lo
        alpha_j = Q(max(0, 2*j - 1), 6)
        s3 += Q(comb(2*j, j), 16**j) * p3 / (Q(t) - alpha_j)
    E3 = (e_m3t / two_pi_lo) * s3
    return Q(1, 2) * (E1 + E2 + E3) + Q(1, 10**7)

rel_radii = {}
for t in (3, 4, 5, 6):
    rad = coupled_radius(t, K=6)
    sig_lo = Q(1, 2) / (e_hi**(2 * t))
    rel = rad / sig_lo
    rel_radii[t] = rel
    print(f"coupled K=6 time {t} relative radius upper {float(rel):.6f}")
    if t == 3:
        assert rel < Q(25, 1000)
    elif t in (4, 5):
        assert rel < Q(2, 100)
    else:
        assert rel < Q(5, 100)

# Certified two-point log-slope error bound on [4, 5] using -log(1-u) < u/(1-u) for 0 < u < 1
u4, u5 = rel_radii[4], rel_radii[5]
slope_err_hi = (u4 / (1 - u4) + u5 / (1 - u5)) / Q(5 - 4)
assert slope_err_hi < Q(26, 1000)
print(f"coupled [4, 5] two-point log-slope error bound < {float(slope_err_hi):.6f} (< 0.026 vs lambda=2)")
