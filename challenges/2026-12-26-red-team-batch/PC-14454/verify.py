#!/usr/bin/env python3
"""
Verification script for PC-014454 challenge:
Demonstrates both literal loopholes in PC-014454's unrestricted statement:

1. Loophole 1 (Isospectral translation-invariant finite-range spin chains with
   identical energy spectra — including all multiplicities in every momentum
   sector — and identical butterfly speed v_B = 1, yet different front exponents
   p = 1/2 vs p = 1/4):
   - Chain 1: eps_1(k) = -cos(k)                         => v_1(k) = sin(k) = 1 - (1/2) dk^2 + ... (p_1 = 1/2)
   - Chain 2: eps_2(k) = -(9/8) cos(k) - (1/24) cos(3k) => v_2(k) = (9/8) sin(k) + (1/8) sin(3k)
                                                                  = 1 - (3/8) dk^4 + O(dk^6)      (p_2 = 1/4)
   Bilayers H_A = H_1 (+) H_2 and H_B = H_2 (+) H_1 have identical spectra (layer swap)
   and identical butterfly speed v_B = 1, while the same first-layer probes give p = 1/2
   for H_A and p = 1/4 for H_B. Verified both by exact complex saddle-point ray rates
   (matching p_1 = 0.5000, p_2 = 0.2500 to 5 digits) and direct Cauchy-shifted Fourier
   evaluation of G(x, t) at t = 4000, 8000.

2. Loophole 2 (Spatially inhomogeneous Floquet nearest-neighbor unitary circuit):
   Because PC-014454 omits spatial translation invariance for local unitary circuits,
   a time-periodic (Floquet) brickwork qubit circuit U_F = U_even U_odd built from
   nearest-neighbor matchgates G(theta_j) = exp(i (theta_j/2) (Y_j X_{j+1} - X_j Y_{j+1}))
   yields on the causal edge x = 2n - 1 the exact closed-form infinite-temperature OTOC
   C(2n-1, n) = 8 P_n (1 - P_n) with P_n = prod_{j=0}^{2n-2} sin^2(theta_j)
   (verified on the full 2^6 Hilbert space to 1e-13), allowing arbitrary decay profiles.
"""
import cmath
import math
import numpy as np

# --- Part 1: Isospectral bilayer chains ---
L_spec = 6
def single_particle_mat(L, t1, t3):
    M = np.zeros((L, L))
    for i in range(L):
        M[i, (i + 1) % L] += -0.5 * t1
        M[i, (i - 1) % L] += -0.5 * t1
        M[i, (i + 3) % L] += -0.5 * t3
        M[i, (i - 3) % L] += -0.5 * t3
    return M

M1 = single_particle_mat(L_spec, 1.0, 0.0)
M2 = single_particle_mat(L_spec, 9.0 / 8.0, 1.0 / 24.0)
MA = np.block([[M1, np.zeros((L_spec, L_spec))], [np.zeros((L_spec, L_spec)), M2]])
MB = np.block([[M2, np.zeros((L_spec, L_spec))], [np.zeros((L_spec, L_spec)), M1]])
spec_diff = float(np.max(np.abs(np.linalg.eigvalsh(MA) - np.linalg.eigvalsh(MB))))
print("=== Part 1: Isospectral bilayer translation-invariant chains (v_B = 1, p = 1/2 vs p = 1/4) ===")
print(f"  Max eigenvalue difference |spec(H_A) - spec(H_B)| = {spec_diff:.2e}")
assert spec_diff < 1e-14

ks = np.linspace(-math.pi, math.pi, 100001)
v1_max = float(np.max(np.abs(np.sin(ks))))
v2_max = float(np.max(np.abs((9.0 / 8.0) * np.sin(ks) + (1.0 / 8.0) * np.sin(3.0 * ks))))
print(f"  Butterfly speeds: v_B(chain 1) = {v1_max:.8f}, v_B(chain 2) = {v2_max:.8f}")
assert abs(v1_max - 1.0) < 1e-8 and abs(v2_max - 1.0) < 1e-8

# Exact steepest-descent ray rate J(v) = 2 * Im(v * k_* - eps(k_*)) where eps'(k_*) = v, Im(k_*) > 0
def saddle_J1(v):
    k = 0.5 * math.pi + 1j * math.acosh(v)
    return 2.0 * (v * k - (-cmath.cos(k))).imag

def saddle_J2(v):
    # Solve (9/8) sin(k) + (1/8) sin(3k) = v via Newton starting from k = pi/2 + (8*(v-1)/3)^{1/4} e^{i pi/4}
    dlt = v - 1.0
    k = 0.5 * math.pi + ((8.0 * dlt / 3.0) ** 0.25) * cmath.exp(1j * math.pi / 4.0)
    for _ in range(30):
        f = (9.0 / 8.0) * cmath.sin(k) + (1.0 / 8.0) * cmath.sin(3.0 * k) - v
        df = (9.0 / 8.0) * cmath.cos(k) + (3.0 / 8.0) * cmath.cos(3.0 * k)
        k -= f / df
    eps_k = -(9.0 / 8.0) * cmath.cos(k) - (1.0 / 24.0) * cmath.cos(3.0 * k)
    return 2.0 * (v * k - eps_k).imag, k.imag

# Verify exact asymptotic exponents p_1 = 1/2 and p_2 = 1/4 from saddle rates at small delta
small_d = [1e-6, 1e-5, 1e-4, 1e-3]
j1_s = [saddle_J1(1.0 + d) for d in small_d]
j2_s = [saddle_J2(1.0 + d)[0] for d in small_d]
p1_exact = float(np.polyfit(np.log(small_d), np.log(j1_s), 1)[0] - 1.0)
p2_exact = float(np.polyfit(np.log(small_d), np.log(j2_s), 1)[0] - 1.0)
print(f"  Exact asymptotic exponents: p_1 = {p1_exact:.6f} (theory 0.500000), p_2 = {p2_exact:.6f} (theory 0.250000)")
assert abs(p1_exact - 0.5) < 1e-3 and abs(p2_exact - 0.25) < 2e-3

# Cross-check saddle-point J_1(v), J_2(v) directly against exact Fourier integral G(x, t) at t=4000, 8000!
def log_abs_G_contour(eps_fn, x, t, kappa, N_k=32768):
    k = np.linspace(-math.pi, math.pi, N_k, endpoint=False)
    expo = 1j * k * x - 1j * eps_fn(k + 1j * kappa) * t
    m_re = float(np.max(expo.real))
    integral = np.mean(np.exp(expo - m_re))
    return -kappa * x + m_re + math.log(abs(integral))

eps1_fn = lambda k: -np.cos(k)
eps2_fn = lambda k: -(9.0 / 8.0) * np.cos(k) - (1.0 / 24.0) * np.cos(3.0 * k)
v_chk = 1.05
t1, t2 = 4000.0, 8000.0
x1, x2 = int(round(v_chk * t1)), int(round(v_chk * t2))
j1_num = (-2.0 * (log_abs_G_contour(eps1_fn, x2, t2, math.acosh(v_chk)) - log_abs_G_contour(eps1_fn, x1, t1, math.acosh(v_chk))) - math.log(t2 / t1)) / (t2 - t1)
j1_th = saddle_J1(v_chk)
j2_th, kap2 = saddle_J2(v_chk)
j2_num = (-2.0 * (log_abs_G_contour(eps2_fn, x2, t2, kap2) - log_abs_G_contour(eps2_fn, x1, t1, kap2)) - math.log(t2 / t1)) / (t2 - t1)
print(f"  Direct Fourier check at v={v_chk}: J1_num={j1_num:.6f} vs J1_saddle={j1_th:.6f} (rel {abs(j1_num-j1_th)/j1_th:.2e})")
print(f"  Direct Fourier check at v={v_chk}: J2_num={j2_num:.6f} vs J2_saddle={j2_th:.6f} (rel {abs(j2_num-j2_th)/j2_th:.2e})")
assert abs(j1_num - j1_th) / j1_th < 1e-2 and abs(j2_num - j2_th) / j2_th < 2e-2

# --- Part 2: Spatially inhomogeneous Floquet (time-periodic) nearest-neighbor circuit ---
print("\n=== Part 2: Spatially inhomogeneous Floquet nearest-neighbor circuit ===")
# Matchgate G(theta) = exp(i * (theta/2) * (Y_j X_{j+1} - X_j Y_{j+1}))
# Under Jordan-Wigner, G(theta)^dag c_j G(theta) = cos(theta) c_j + sin(theta) c_{j+1}.
# For W = Z_0, V_x = Z_x, the exact infinite-temperature OTOC satisfies
#   C(x, n) = 8 * |u_{0,x}(n)|^2 * (1 - |u_{0,x}(n)|^2).
# With Floquet step U_F = U_even * U_odd (U_odd on even bonds (0,1),(2,3),...,
# U_even on odd bonds (1,2),(3,4),...), W(n) = (U_F^dag)^n Z_0 (U_F)^n reaches
# the causal light-cone edge x = 2n - 1 via the unique path 0 -> 1 -> ... -> 2n-1,
# giving |u_{0, 2n-1}(n)|^2 = prod_{j=0}^{2n-2} sin^2(theta_j) EXACTLY!
X = np.array([[0, 1], [1, 0]], dtype=np.complex128)
Y = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
Z = np.array([[1, 0], [0, -1]], dtype=np.complex128)

def two_qubit_matchgate(theta):
    # G(theta) = exp(i * (theta/2) * (Y x X - X x Y))
    # Note (Y x X - X x Y)/2 has eigenvalues +1, -1 on {|01>, |10>} and 0 on {|00>, |11>}.
    c, s = math.cos(theta), math.sin(theta)
    return np.array([
        [1, 0, 0, 0],
        [0, c, -s, 0],
        [0, s, c, 0],
        [0, 0, 0, 1],
    ], dtype=np.complex128)

def embed_2q(U2, j, N):
    M = np.array([[1.0]], dtype=np.complex128)
    k = 0
    while k < N:
        if k == j:
            M = np.kron(M, U2)
            k += 2
        else:
            M = np.kron(M, np.eye(2, dtype=np.complex128))
            k += 1
    return M

def single_op(op, j, N):
    M = np.array([[1.0]], dtype=np.complex128)
    for k in range(N):
        M = np.kron(M, op if k == j else np.eye(2, dtype=np.complex128))
    return M

N_q = 6
thetas = [0.61, 0.43, 0.29, 0.17, 0.09]  # 5 bonds (0,1), (1,2), (2,3), (3,4), (4,5)
U_odd = np.eye(2 ** N_q, dtype=np.complex128)
for j in range(0, N_q - 1, 2):
    U_odd = embed_2q(two_qubit_matchgate(thetas[j]), j, N_q) @ U_odd
U_even = np.eye(2 ** N_q, dtype=np.complex128)
for j in range(1, N_q - 1, 2):
    U_even = embed_2q(two_qubit_matchgate(thetas[j]), j, N_q) @ U_even
U_F = U_even @ U_odd

W = single_op(Z, 0, N_q)
U_pow = np.eye(2 ** N_q, dtype=np.complex128)
for n in range(1, N_q // 2 + 1):
    U_pow = U_F @ U_pow
    W_n = U_pow.conj().T @ W @ U_pow
    x_edge = 2 * n - 1
    Vx = single_op(Z, x_edge, N_q)
    comm = W_n @ Vx - Vx @ W_n
    C_val = float(np.real(np.trace(comm.conj().T @ comm))) / (2 ** N_q)
    P_n = math.prod(math.sin(thetas[j]) ** 2 for j in range(x_edge))
    pred = 8.0 * P_n * (1.0 - P_n)
    print(f"  Floquet step n={n}, edge x={x_edge}: exact C(x,n)={C_val:.10e}, analytical 8*P_n*(1-P_n)={pred:.10e}")
    assert abs(C_val - pred) < 1e-13

print("\nPC-014454 verify.py: ALL CHECKS PASSED.")
