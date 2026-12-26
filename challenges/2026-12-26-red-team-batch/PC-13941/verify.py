#!/usr/bin/env python3
"""
Verification script for PC-013941 challenge:
Verifies an explicit decoupled gapped classical auxiliary layer H_aux on Z^2 whose:
  1. T = 0 ground state is a UNIQUE gapped product state |0...0> with spectral
     gap >= Delta - 2K = 0.6 > 0 (leaving any tensored IR critical CFT H_0 and its
     condensable algebra A completely unchanged at low energy),
  2. Yet at finite temperature T_* = 1/15 > 0 (beta_* = 15), the Gibbs state
     undergoes entropy-driven ferromagnetic Z_2 ordering with macroscopic two-point
     correlation <O_x O_y>_c > 0.99 at arbitrary separation, refuting the literal
     "for every T > 0" lattice statement of PC-013941 without touching the CFT.

Model: On each site i of Z^2, local Hilbert space dimension d_loc = 1 + 2M:
  - unique vacuum state |0> (n_i = 0, s_i = 0)
  - M degenerate copies of |+, a> (n_i = 1, s_i = +1, a = 1..M)
  - M degenerate copies of |-, a> (n_i = 1, s_i = -1, a = 1..M)
Diagonal local Hamiltonian (trivial action of symmetry C):
  H_aux = Delta * sum_i n_i - K * sum_{<i,j>} n_i n_j s_i s_j
Parameters: Delta = 1.0, K = 0.2, log(M) = 35 (M = floor(e^35)), T_* = 1/15 (beta_* = 15).
"""
import math
import numpy as np

Delta = 1.0
K = 0.2
beta = 15.0
T_star = 1.0 / beta
logM = 35.0
M = int(math.floor(math.exp(logM)))
h_exc = math.log(M) - beta * Delta  # ~ 20.0
J_eff = beta * K                     # = 3.0

# 1. Exact T = 0 gap bound on Z^2
gap_per_site = Delta - 2.0 * K
print(f"=== Part 1: T = 0 spectral gap ===")
print(f"  Delta = {Delta}, K = {K}, gap per excited site >= Delta - 2K = {gap_per_site:.4f} > 0")
assert gap_per_site > 0.5

# 2. Exact effective Blume-Capel parameters at T_* = 1/15
beta_c_ising = 0.5 * math.log(1.0 + math.sqrt(2.0))
print(f"\n=== Part 2: Finite-temperature parameters at T_* = 1/15 ===")
print(f"  J_eff = beta_* K = {J_eff:.4f} >> beta_c(2D Ising) = {beta_c_ising:.6f}")
print(f"  h_exc = log(M) - beta_* Delta = {h_exc:.6f}")
assert J_eff == 3.0 and h_exc > 19.99

# 3. Exact transfer-matrix computation on 6 x 12 periodic torus
L = 6
n_states = 3 ** L
s_map = np.array([0, 1, -1], dtype=np.int8)
idx = np.arange(n_states)
cols = np.empty((n_states, L), dtype=np.int8)
tmp = idx.copy()
for y in range(L):
    cols[:, y] = s_map[tmp % 3]
    tmp //= 3

n_col = np.sum(cols != 0, axis=1)
vert_bond = np.sum(cols * np.roll(cols, -1, axis=1), axis=1)
log_w_col = h_exc * n_col + J_eff * vert_bond
max_log_col = float(np.max(log_w_col))
w_half = np.exp(0.5 * (log_w_col - max_log_col))
horiz_bond = cols.astype(np.int32) @ cols.astype(np.int32).T
T_mat = (w_half[:, None] * np.exp(J_eff * (horiz_bond - L))) * w_half[None, :]
evals, evecs = np.linalg.eigh(T_mat)
order = np.argsort(evals)[::-1]
evals, evecs = evals[order], evecs[:, order]

Lx = 12
lam_norm = evals / evals[0]
Z_norm = float(np.sum(lam_norm ** Lx))
O_diag = cols[:, 0].astype(np.float64)
O_eig = evecs.T @ (O_diag[:, None] * evecs)
K_top = 40
O_top = O_eig[:K_top, :K_top]
l_top = lam_norm[:K_top]
r_max = Lx // 2
corr_r = float(np.sum((l_top[:, None] ** (Lx - r_max)) * (l_top[None, :] ** r_max) * (O_top ** 2)) / Z_norm)
vac_prob = float(np.sum((cols[:, 0] == 0) * (evecs[:, 0] ** 2)))
print(f"\n=== Part 3: Exact transfer-matrix check on {L} x {Lx} periodic torus at T_* = 1/15 ===")
print(f"  lam_1 / lam_0 = {lam_norm[1]:.12f}, lam_2 / lam_0 = {lam_norm[2]:.6e}")
print(f"  Vacancy prob Pr(n_0 = 0) = {vac_prob:.3e}")
print(f"  Connected correlation <O_0 O_{{r={r_max}}}>_c = {corr_r:.10f}")
assert corr_r > 0.99999 and vac_prob < 1e-10

# 4. Rigorous infinite-volume Peierls bound on Z^2 (with explicit 2^L preimage factor!)
# Under +1 boundary conditions, for s_0 != +1, let C be the connected cluster of non-(+1) sites
# containing 0 and Gamma = dC its outer edge boundary (length L >= 4, |d_in C| <= L).
# Map Phi(s): flip all -1 sites in C to +1 (internal bonds unchanged), and flip all 0-sites on
# d_in C to +1. Preimage multiplicity given (Gamma, Phi(s)) is at most 2^{|d_in C|} <= 2^L.
# Weight ratio w(Phi(s))/w(s):
#   - Each of b_- edges in Gamma touching a (-1)-site gains 2*J_eff = 6.0.
#   - Each of m_0 zero-sites in d_in C gains at least h_exc - 3*J_eff + J_eff = h_exc - 2*J_eff = 14.0
#     (gains h_exc from single-site fugacity, >= +J_eff from its >=1 edges in Gamma, loses <= 3*J_eff
#      from <=3 internal neighbors). Since its b_0 <= 4*m_0 edges in Gamma satisfy 14*m_0 >= 3.5*b_0,
#   w(Phi(s))/w(s) >= exp(6*b_- + 3.5*b_0) >= exp(3.5 * L).
# Number of exterior contours of length L enclosing 0 is <= L * 3^{L-1}.
per_edge_gain = min(2.0 * J_eff, (h_exc - 2.0 * J_eff) / 4.0)  # min(6.0, 3.5) = 3.5
peierls_ub = sum(ell * (3 ** (ell - 1)) * (2 ** ell) * math.exp(-per_edge_gain * ell) for ell in range(4, 200))
m_plus_lb = 1.0 - 2.0 * peierls_ub
corr_inf_lb = m_plus_lb ** 2
print(f"\n=== Part 4: Rigorous infinite-volume Peierls lower bound on Z^2 ===")
print(f"  Per-edge energy gain >= {per_edge_gain:.4f}, factor 6*exp(-3.5) = {6*math.exp(-per_edge_gain):.6f}")
print(f"  Pr_+(s_0 != +1) <= {peierls_ub:.6e}")
print(f"  <s_0>_+         >= {m_plus_lb:.8f}")
print(f"  Long-range corr >= {corr_inf_lb:.8f} (> 0.99!)")
assert corr_inf_lb > 0.99

print("\nPC-013941 verify.py: ALL CHECKS PASSED.")
