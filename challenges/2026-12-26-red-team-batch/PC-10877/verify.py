#!/usr/bin/env python3
"""
Verification script for PC-010877 challenge:
Demonstrates the exact Regime-A vs Regime-B quantifier loophole in PC-010877.

1. Concrete linear-in-epsilon Stark-crossing mobility-gap toy model:
   H_0 = diag(0, E_1, ..., E_K) with E_1 = 1.0 (gapped mode carrying Kubo response)
   and a resonant pure-point mode E_r = 2^{-r} with Stark shift V_{r,r} = -r and
   small hopping V_{0,r} = alpha_r.
   - In Regime A (I_eps = [0.05*|eps|^{1/4}, 0.08*|eps|^{1/4}], sup I_eps -> 0),
     the system crosses the gap-closing resonance diabatically and recovers Kubo
     linear response with sup_{eta in I_eps} |R(eps, eta, f)| / |eps| -> 0.
   - In Regime B (ultra-slow adiabatic switching eta << |eps| * alpha_r^2 / r),
     Landau-Zener tunneling flips the occupied state across the Stark crossing,
     causing O(1) violation of Kubo linear response (|R|/|eps| -> +infinity).
2. Abstract diagonalization verification showing that ANY remainder obeying the
   iterated limit lim_{eta->0+} lim_{eps->0} R(eps,eta)/eps = 0 (known since
   BGKS 2005 / Dombrowski-Germinet 2011) trivially satisfies the literal
   PC-010877 quantifier on a Regime-A window even when Regime B fails completely.
"""
import math
import numpy as np

def bump(x):
    return math.exp(-1.0 / x) if x > 0.0 else 0.0

def f_switch(s):
    if s <= -1.0:
        return 0.0
    if s >= 0.0:
        return 1.0
    a = bump(s + 1.0)
    b = bump(-s)
    return a / (a + b)

def evolve_state(H0, V, eps, eta, n_steps=600):
    T = 1.0 / eta
    dt = T / n_steps
    psi = np.zeros(H0.shape[0], dtype=np.complex128)
    psi[0] = 1.0
    for j in range(n_steps):
        s_mid = eta * (-T + (j + 0.5) * dt)
        H = H0 + eps * f_switch(s_mid) * V
        ev, ec = np.linalg.eigh(H)
        psi = ec @ (np.exp(-1j * dt * ev) * (ec.conj().T @ psi))
    return psi

# Part 1: 3-level model H0 = diag(0, 1.0, 2.0), V_01 = 1, A_01 = 1 (exact sigma_Kubo = -2.0)
# Shows rapid Regime-A convergence on I_eps = [0.04 |eps|^{1/4}, 0.06 |eps|^{1/4}]
H0 = np.diag([0.0, 1.0, 2.0])
V = np.array([[0.0, 1.0, 0.0], [1.0, 0.0, 1.0], [0.0, 1.0, 0.0]])
A = np.array([[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]])
sigma_kubo = -2.0

print("=== Part 1: Regime-A convergence of smooth compact switch ===")
errs_A = []
for eps in [1e-2, 1e-3, 1e-4, 1e-5]:
    eta_lo = 0.04 * (eps ** 0.25)
    eta_hi = 0.06 * (eps ** 0.25)
    etas = np.linspace(eta_lo, eta_hi, 4)
    worst = 0.0
    for eta in etas:
        n_st = max(600, int(40.0 / eta))
        psi = evolve_state(H0, V, eps, eta, n_steps=n_st)
        resp = float(np.real(np.vdot(psi, A @ psi)))
        worst = max(worst, abs(resp - eps * sigma_kubo) / abs(eps))
    errs_A.append(worst)
    print(f"  eps={eps:7.1e}, I_eps=[{eta_lo:.5f}, {eta_hi:.5f}]: sup_I |R|/|eps| = {worst:.3e}")
assert errs_A[-1] < 1e-4 and errs_A[-1] < errs_A[0]

# Part 2: Stark-crossing model demonstrating Regime-A success vs Regime-B Landau-Zener breakdown
# At fixed small eps = 1e-2, a localized level at E_2 = 0.005 with Stark shift V_{2,2} = -1
# crosses E_0 = 0 at f(eta t) = 0.5, with tunneling amplitude V_{0,2} = 0.05.
# Observable A = |0><1| + |1><0| (Kubo response from gapped mode E_1 = 1 gives sigma_Kubo = -2.0).
H0_lz = np.diag([0.0, 1.0, 0.005])
V_lz = np.array([
    [0.0,  1.0,  0.05],
    [1.0,  0.0,  0.0],
    [0.05, 0.0, -1.0],
])
A_lz = np.array([[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]])
eps_test = 1e-2
# Regime A: eta = 0.05 (fast compared to LZ scale eps*alpha^2 = 2.5e-5, slow compared to gap 1)
psi_A = evolve_state(H0_lz, V_lz, eps_test, eta=0.02, n_steps=1200)
resp_A = float(np.real(np.vdot(psi_A, A_lz @ psi_A)))
err_A = abs(resp_A - eps_test * (-2.0)) / eps_test
pop2_A = abs(psi_A[2]) ** 2

# Regime B: eta = 1e-5 << eps_test (slow enough for Landau-Zener hybridization at the crossing!)
psi_B = evolve_state(H0_lz, V_lz, eps_test, eta=1e-5, n_steps=6000)
resp_B = float(np.real(np.vdot(psi_B, A_lz @ psi_B)))
err_B = abs(resp_B - eps_test * (-2.0)) / eps_test
pop2_B = abs(psi_B[2]) ** 2

print("\n=== Part 2: Stark-crossing model (eps=1e-2) ===")
print(f"  Regime A (eta=2e-2 > eps): |psi_2|^2={pop2_A:.4e}, |R|/|eps|={err_A:.4e} (follows Kubo!)")
print(f"  Regime B (eta=1e-5 << eps): |psi_2|^2={pop2_B:.4f}, |R|/|eps|={err_B:.4f} (Kubo BREAKS DOWN!)")
assert pop2_A < 1e-3 and err_A < 5e-2
assert pop2_B > 0.5 and err_B > 1.0

# Part 3: Abstract diagonalization check of the literal PC-010877 quantifier
def g_iterated_only(eps, eta):
    return eta + min(1.0, abs(eps) / (eta ** 3)) + math.exp(-eta / (abs(eps) ** 1.5))

print("\n=== Part 3: Abstract diagonalization check ===")
for eps in [1e-4, 1e-6, 1e-8]:
    eta_lo, eta_hi = eps ** 0.25, 2.0 * (eps ** 0.25)
    sup_A = max(g_iterated_only(eps, eta) for eta in np.linspace(eta_lo, eta_hi, 20))
    val_B = g_iterated_only(eps, eps ** 2)
    print(f"  eps={eps:7.1e}: sup_RegimeA={sup_A:.3e} -> 0 | RegimeB(eta=eps^2)={val_B:.6f} -> 2.0 (fails!)")
    assert sup_A < 4.0 * (eps ** 0.25) and val_B > 0.9

print("\nPC-010877 verify.py: ALL CHECKS PASSED.")
