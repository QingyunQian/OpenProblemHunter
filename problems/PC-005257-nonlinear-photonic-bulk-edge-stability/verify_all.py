"""
Independent numerical verification suite for PC-005257:
Bulk-edge correspondence and boundary stability for nonlinearity-induced photonic phases.

Verifies:
  1. Model 1 (1D convex Kerr-coupler SSH, trivial linear limit): bulk Krein-Zak phase,
     inversion parity, linearization mismatch (H_NL vs L_BdG), and real-space Krein-Resta
     polarization on a spatially modulated (non-uniform) bulk stationary state.
  2. Model 1 open chain with boundary intensity relaxation, exponential convergence to bulk,
     positive-semidefinite BdG Hessian, dynamically stable topological edge modes, and
     direct full nonlinear RK4 time evolution (frequency & confinement verification).
  3. Model 1 failure counterexamples: coexisting stable vs Krein-unstable boundary-relaxed
     branches for the IDENTICAL defect-free open chain & bulk state, all four regimes of
     the Hamilton-Krein instability index theorem (k_r + 2 k_c + 2 k_i^- = n_- - n_0^-),
     direct nonlinear RK4 exponential growth checks, and boundary saddle-node fold
     bifurcation (disappearance of bulk-asymptotic branch).
  4. Model 2 (2D purely on-site Kerr-QWZ, trivial linear limit): bulk Krein-Chern phase
     diagram (exact A(-k)^* hole block) and linearization mismatch (C_NL vs C_Krein,
     including trivial-vs-topological mismatch and chirality reversal).
  5. Model 2 spatially non-uniform + disordered 2D nonlinear bulk state (torus) and
     open-x disordered cylinder: real-space Krein-Bott index Bott(P_above(G)) = -1 and
     surviving dynamically stable in-gap edge modes despite strong bulk inhomogeneity
     and boundary intensity relaxation.
  6. Model 2 open ribbon with 27.4% boundary intensity relaxation: exponential bulk
     convergence, positive-semidefinite ribbon Hessian, exact chiral spectral flow
     matching C_Krein = -1, and edge modes at I0 = 0.80 where C_NL = 0 yet C_Krein = -1.
  7. Model 2 full 2D nonlinear RK4 chiral edge wavepacket propagation on the relaxed
     background (group velocity, edge confinement, norm & energy conservation).
  8. Model 2 boundary-induced Krein instability counterexample (bulk H_BdG >= 0,
     boundary n_- = 2 -> dynamically unstable edge mode with Im(omega) > 0), exact
     fixed-ky Hamilton-Krein index verification, and full 2D nonlinear RK4 growth check.
"""

import time
import numpy as np
from scipy.linalg import eig, eigh
from scipy.optimize import root


SX = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
SY = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=complex)
SZ = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=complex)
I2 = np.eye(2, dtype=complex)
J4 = np.diag([1.0, 1.0, -1.0, -1.0])


def count_hk_indices(Hbdg, Jmat, tol_zero=1e-6, tol_eig=1e-9):
    """Compute (n_neg, k_r, k_c, k_i_minus, negK_freqs, unst_freqs, max_im_nonzero)."""
    eh = eigh(0.5 * (Hbdg + Hbdg.conj().T), eigvals_only=True)
    n_neg = int(np.sum(eh < -tol_eig))
    w, v = eig(Jmat @ Hbdg)
    kr, kc, ki_m = 0, 0, 0
    negK_w = []
    unst_w = []
    max_im_nonzero = 0.0
    for i, wi in enumerate(w):
        if abs(wi) > 1e-4:
            max_im_nonzero = max(max_im_nonzero, abs(wi.imag))
        if wi.imag > tol_zero:
            if abs(wi.real) <= tol_zero:
                kr += 1
                unst_w.append(wi)
            elif wi.real > tol_zero:
                kc += 1
                unst_w.append(wi)
        elif wi.real > tol_zero and abs(wi.imag) <= tol_zero:
            vec = v[:, i]
            kn = float(np.real(vec.conj() @ Jmat @ vec))
            if kn < -tol_eig:
                ki_m += 1
                negK_w.append(float(wi.real))
    return n_neg, kr, kc, ki_m, sorted(negK_w), sorted(unst_w, key=lambda z: -z.imag), max_im_nonzero


# ==============================================================================
# MODEL 1: 1D CONVEX KERR-COUPLER PHOTONIC SSH LATTICE
# ==============================================================================

def m1_bulk_scan():
    print("=" * 78)
    print("TEST 1: Model 1 (1D Convex Kerr-Coupler SSH) — Bulk Topology & Mismatch")
    print("=" * 78)
    t1, t2, g, gam = 1.4, 0.6, 0.4, 0.5
    P_inv = np.block([[SX, np.zeros((2, 2))], [np.zeros((2, 2)), SX]])

    results = {}
    for I0 in [0.0, 0.2, 0.5, 0.7, 0.9]:
        mu = -(t1 + t2) + 0.5 * g * I0 + 4.0 * gam * I0
        nk = 240
        ks = np.linspace(-np.pi, np.pi, nk, endpoint=False)
        min_H = 1e9
        max_im_nz = 0.0
        b1_max, b2_min = -1e9, 1e9
        U2 = np.zeros((nk, 4), dtype=complex)
        parities = {}

        for ik, k in enumerate(ks):
            h_k = np.array([[0.0, -t1 - t2 * np.exp(-1j * k)],
                            [-t1 - t2 * np.exp(1j * k), 0.0]], dtype=complex)
            h_mk = np.array([[0.0, -t1 - t2 * np.exp(1j * k)],
                             [-t1 - t2 * np.exp(-1j * k), 0.0]], dtype=complex)
            A_k = h_k - mu * I2 + g * I0 * I2 + 4.0 * gam * I0 * np.ones((2, 2))
            A_mk = h_mk - mu * I2 + g * I0 * I2 + 4.0 * gam * I0 * np.ones((2, 2))
            B = 0.5 * g * I0 * I2 + 2.0 * gam * I0 * np.ones((2, 2))
            Hbdg = np.block([[A_k, B], [B.conj().T, A_mk.conj()]])
            eh = eigh(Hbdg, eigvals_only=True)
            min_H = min(min_H, float(eh[0]))
            w, v = eig(J4 @ Hbdg)
            if abs(k) > 1e-6:
                max_im_nz = max(max_im_nz, float(np.max(np.abs(w.imag))))
            order = np.argsort(w.real)
            w = w[order]
            v = v[:, order]
            b1_max = max(b1_max, float(w[2].real))
            b2_min = min(b2_min, float(w[3].real))
            vec = v[:, 3]
            vec /= np.sqrt(abs(float(np.real(vec.conj() @ J4 @ vec))))
            U2[ik] = vec
            if abs(k) < 1e-12:
                parities[0] = float(np.real(vec.conj() @ J4 @ P_inv @ vec))
            elif abs(abs(k) - np.pi) < 1e-12:
                parities["pi"] = float(np.real(vec.conj() @ J4 @ P_inv @ vec))

        prod = 1.0 + 0.0j
        for ik in range(nk):
            prod *= U2[ik].conj() @ J4 @ U2[(ik + 1) % nk]
        zak = (-np.angle(prod)) % (2.0 * np.pi)
        if zak > 1.5 * np.pi:
            zak -= 2.0 * np.pi

        t1_nl = -t1 + 2.0 * gam * I0
        zak_nl = 1.0 if abs(t1_nl) < abs(t2) else 0.0
        parity_prod = parities[0] * parities["pi"]
        results[I0] = (zak / np.pi, zak_nl, b2_min - b1_max)
        print(
            f"  I0={I0:.2f}: minH={min_H:+.2e}, max|Im(k!=0)|={max_im_nz:.2e}, "
            f"gap=[{b1_max:.4f},{b2_min:.4f}] ({b2_min - b1_max:.4f}), "
            f"t1_NL={t1_nl:+.2f} (Zak_NL/pi={zak_nl:.0f}), "
            f"Zak_Krein/pi={zak / np.pi:+.4f}, xi(0)*xi(pi)={parity_prod:+.4f}"
        )
        assert min_H > -1e-12
        assert max_im_nz < 1e-12
        assert abs(np.exp(1j * zak) - parity_prod) < 1e-6

    # Assert linearization mismatch at I0=0.50 and I0=0.70: frozen H_NL trivial, true L_BdG topological!
    assert abs(results[0.0][0]) < 1e-6 and results[0.0][1] == 0.0
    assert abs(results[0.5][0] - 1.0) < 1e-4 and results[0.5][1] == 0.0
    assert abs(results[0.7][0] - 1.0) < 1e-4 and results[0.7][1] == 0.0
    assert abs(results[0.9][0] - 1.0) < 1e-4 and results[0.9][1] == 1.0
    print("  [PASS] Linearization mismatch verified at I0=0.50 and I0=0.70: Zak_NL=0 (trivial) vs Zak_Krein=pi (topological)!")

    # Real-space Krein-Resta polarization on a spatially modulated (non-uniform) 1D periodic ring!
    L_ring = 24
    N = 2 * L_ring
    # Inversion-symmetric period-2 superlattice modulation: V(x) = delta_V * (-1)^x on unit cell x
    # Check inversion (x, A) <-> (L-1-x, B): since L=24 is even, (-1)^(L-1-x) = -(-1)^x,
    # so for exact inversion symmetry use period-2 modulation symmetric about cell pair: V_cell = +dV, -dV, -dV, +dV (period 4)!
    delta_V = 0.25
    V_cell = np.array([delta_V if (x % 4 in (0, 3)) else -delta_V for x in range(L_ring)])
    assert np.allclose(V_cell, V_cell[::-1])  # exact inversion symmetry!

    for I0_test, expected_pol in [(0.0, 0.0), (0.7, 0.5)]:
        mu = -(t1 + t2) + 0.5 * g * I0_test + 4.0 * gam * I0_test
        if I0_test == 0.0:
            u = np.zeros(N)
            rmax = 0.0
            H0_lin = np.zeros((N, N))
            for x in range(L_ring):
                H0_lin[2 * x, 2 * x] = V_cell[x]
                H0_lin[2 * x + 1, 2 * x + 1] = V_cell[x]
                H0_lin[2 * x, 2 * x + 1] = -t1
                H0_lin[2 * x + 1, 2 * x] = -t1
                xp = (x + 1) % L_ring
                H0_lin[2 * x + 1, 2 * xp] = -t2
                H0_lin[2 * xp, 2 * x + 1] = -t2
            mu = float(eigh(H0_lin, eigvals_only=True)[0]) - 0.05
        else:
            def res_ring(uv):
                a, b = uv[0::2], uv[1::2]
                ra = -t1 * b - t2 * np.roll(b, 1) + (V_cell - mu) * a + g * a**3 + gam * (a + b)**3
                rb = -t1 * a - t2 * np.roll(a, -1) + (V_cell - mu) * b + g * b**3 + gam * (a + b)**3
                out = np.empty(N)
                out[0::2] = ra
                out[1::2] = rb
                return out
            sol = root(res_ring, np.full(N, np.sqrt(I0_test / 2.0)), method="hybr", tol=1e-14)
            u = sol.x
            rmax = float(np.max(np.abs(res_ring(u))))
            assert rmax < 1e-13

        A = np.zeros((N, N))
        B = np.zeros((N, N))
        for x in range(L_ring):
            ax, bx = u[2 * x], u[2 * x + 1]
            s = ax + bx
            A[2 * x, 2 * x] = V_cell[x] - mu + 2.0 * g * ax**2 + 2.0 * gam * s**2
            A[2 * x + 1, 2 * x + 1] = V_cell[x] - mu + 2.0 * g * bx**2 + 2.0 * gam * s**2
            A[2 * x, 2 * x + 1] = -t1 + 2.0 * gam * s**2
            A[2 * x + 1, 2 * x] = -t1 + 2.0 * gam * s**2
            B[2 * x, 2 * x] = g * ax**2 + gam * s**2
            B[2 * x + 1, 2 * x + 1] = g * bx**2 + gam * s**2
            B[2 * x, 2 * x + 1] = gam * s**2
            B[2 * x + 1, 2 * x] = gam * s**2
            xp = (x + 1) % L_ring
            A[2 * x + 1, 2 * xp] = -t2
            A[2 * xp, 2 * x + 1] = -t2
        Hbdg = np.block([[A, B], [B.T, A]])
        eh, vh = eigh(Hbdg)
        assert eh[0] > -1e-12
        Hsqrt = (vh * np.sqrt(np.maximum(eh, 0.0))) @ vh.T
        J_r = np.diag(np.concatenate([np.ones(N), -np.ones(N)]))
        G = Hsqrt @ J_r @ Hsqrt
        G = 0.5 * (G + G.T)
        eg, vg = eigh(G)
        V_above = vg[:, N + L_ring:]  # upper positive band (L_ring states)
        # Inversion-odd centered unit-cell position operator X_tilde = X - (L_ring - 1)/2
        x_pos = np.array([x - 0.5 * (L_ring - 1) for x in range(L_ring) for _ in (0, 1)], dtype=float)
        x_bdg = np.concatenate([x_pos, x_pos])
        U_resta = V_above.T @ (np.exp(2j * np.pi * x_bdg / L_ring)[:, None] * V_above)
        det_val = np.linalg.det(U_resta)
        pol = (np.angle(det_val) / (2.0 * np.pi)) % 1.0
        if pol > 0.9999:
            pol -= 1.0
        I_cells = u[0::2]**2 + u[1::2]**2
        print(
            f"  Modulated 1D bulk (I0={I0_test:.1f}): res={rmax:.1e}, "
            f"I_cell in [{I_cells.min():.4f},{I_cells.max():.4f}], "
            f"gap=[{eg[N + L_ring - 1]:.4f},{eg[N + L_ring]:.4f}], "
            f"Krein-Resta P={pol:.8f} (expected {expected_pol:.1f})"
        )
        assert abs(pol - expected_pol) < 1e-7
    print("  [PASS] Real-space Krein-Resta polarization quantized on spatially non-uniform 1D bulk!")


def solve_1d_open(L, I0, V_edge=0.0, g_edge=None, u_init=None, t1=1.4, t2=0.6, g=0.4, gam=0.5):
    mu = -(t1 + t2) + 0.5 * g * I0 + 4.0 * gam * I0
    V = np.zeros(2 * L)
    V[0] = V_edge
    g_arr = np.full(2 * L, g)
    if g_edge is not None:
        g_arr[0] = g_edge

    def res(u):
        a, b = u[0::2], u[1::2]
        ra = -t1 * b + (V[0::2] - mu) * a + g_arr[0::2] * a**3 + gam * (a + b)**3
        rb = -t1 * a + (V[1::2] - mu) * b + g_arr[1::2] * b**3 + gam * (a + b)**3
        ra[1:] += -t2 * b[:-1]
        rb[:-1] += -t2 * a[1:]
        out = np.empty(2 * L)
        out[0::2] = ra
        out[1::2] = rb
        return out

    def jac(u):
        J = np.zeros((2 * L, 2 * L))
        for x in range(L):
            ax, bx = u[2 * x], u[2 * x + 1]
            s = ax + bx
            J[2 * x, 2 * x] = V[2 * x] - mu + 3.0 * g_arr[2 * x] * ax**2 + 3.0 * gam * s**2
            J[2 * x + 1, 2 * x + 1] = V[2 * x + 1] - mu + 3.0 * g_arr[2 * x + 1] * bx**2 + 3.0 * gam * s**2
            J[2 * x, 2 * x + 1] = -t1 + 3.0 * gam * s**2
            J[2 * x + 1, 2 * x] = -t1 + 3.0 * gam * s**2
            if x + 1 < L:
                J[2 * x + 1, 2 * (x + 1)] = -t2
                J[2 * (x + 1), 2 * x + 1] = -t2
        return J

    if u_init is None:
        u_init = np.full(2 * L, np.sqrt(I0 / 2.0))
    sol = root(res, u_init, jac=jac, method="hybr", tol=1e-14)
    u = sol.x
    rmax = float(np.max(np.abs(res(u))))

    N = 2 * L
    A = np.zeros((N, N))
    B = np.zeros((N, N))
    for x in range(L):
        ax, bx = u[2 * x], u[2 * x + 1]
        s = ax + bx
        A[2 * x, 2 * x] = V[2 * x] - mu + 2.0 * g_arr[2 * x] * ax**2 + 2.0 * gam * s**2
        A[2 * x + 1, 2 * x + 1] = V[2 * x + 1] - mu + 2.0 * g_arr[2 * x + 1] * bx**2 + 2.0 * gam * s**2
        A[2 * x, 2 * x + 1] = -t1 + 2.0 * gam * s**2
        A[2 * x + 1, 2 * x] = -t1 + 2.0 * gam * s**2
        B[2 * x, 2 * x] = g_arr[2 * x] * ax**2 + gam * s**2
        B[2 * x + 1, 2 * x + 1] = g_arr[2 * x + 1] * bx**2 + gam * s**2
        B[2 * x, 2 * x + 1] = gam * s**2
        B[2 * x + 1, 2 * x] = gam * s**2
        if x + 1 < L:
            A[2 * x + 1, 2 * (x + 1)] = -t2
            A[2 * (x + 1), 2 * x + 1] = -t2
    Hbdg = np.block([[A, B], [B.T, A]])
    return u, rmax, Hbdg, mu, V, g_arr


def rk4_1d(psi0, dt, n_steps, V, g_arr, t1=1.4, t2=0.6, gam=0.5):
    """Full nonlinear RK4 integrator for Model 1."""
    def rhs(psi):
        a = psi[0::2]
        b = psi[1::2]
        s = a + b
        s2 = np.abs(s) ** 2
        fa = -t1 * b + V[0::2] * a + g_arr[0::2] * (np.abs(a) ** 2) * a + gam * s2 * s
        fb = -t1 * a + V[1::2] * b + g_arr[1::2] * (np.abs(b) ** 2) * b + gam * s2 * s
        fa[1:] += -t2 * b[:-1]
        fb[:-1] += -t2 * a[1:]
        out = np.empty_like(psi)
        out[0::2] = -1j * fa
        out[1::2] = -1j * fb
        return out

    def energy(psi):
        a = psi[0::2]
        b = psi[1::2]
        e_lin = (
            -2.0 * t1 * np.sum(np.real(a.conj() * b))
            - 2.0 * t2 * np.sum(np.real(b[:-1].conj() * a[1:]))
            + np.sum(V[0::2] * np.abs(a) ** 2 + V[1::2] * np.abs(b) ** 2)
        )
        e_nl = 0.5 * np.sum(
            g_arr[0::2] * np.abs(a) ** 4 + g_arr[1::2] * np.abs(b) ** 4 + gam * np.abs(a + b) ** 4
        )
        return float(e_lin + e_nl)

    psi = psi0.copy()
    E0 = energy(psi)
    N0 = float(np.sum(np.abs(psi) ** 2))
    traj = [psi.copy()]
    for _ in range(n_steps):
        k1 = rhs(psi)
        k2 = rhs(psi + 0.5 * dt * k1)
        k3 = rhs(psi + 0.5 * dt * k2)
        k4 = rhs(psi + dt * k3)
        psi = psi + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        traj.append(psi.copy())
    E1 = energy(psi)
    N1 = float(np.sum(np.abs(psi) ** 2))
    return np.array(traj), abs(E1 - E0) / (abs(E0) + 1e-12), abs(N1 - N0) / N0


def m1_open_and_rk4():
    print("\n" + "=" * 78)
    print("TEST 2: Model 1 Open Chain Boundary Relaxation & Nonlinear RK4 Stability")
    print("=" * 78)
    L = 30
    I0 = 0.70
    u, rmax, Hbdg, mu, V, g_arr = solve_1d_open(L, I0)
    assert rmax < 1e-14
    psi_B_val = np.sqrt(I0 / 2.0)
    diffs = [float(np.hypot(u[2 * x] - psi_B_val, u[2 * x + 1] - psi_B_val)) for x in range(L // 2)]
    kappa_fit = -np.polyfit(np.arange(0, 6), np.log(diffs[:6]), 1)[0]
    print(f"  Newton residual: {rmax:.3e}")
    print(f"  Edge intensity I(0)={u[0]**2 + u[1]**2:.6f} vs bulk I_B={I0:.6f} (drop {(1 - (u[0]**2 + u[1]**2)/I0)*100:.2f}%)")
    print(f"  Exponential relaxation rate kappa={kappa_fit:.4f}, |psi_E(14)-psi_B|={diffs[14]:.3e}")
    assert diffs[14] < 1e-14

    N = 2 * L
    J_ch = np.diag(np.concatenate([np.ones(N), -np.ones(N)]))
    eh = eigh(Hbdg, eigvals_only=True)
    w, v = eig(J_ch @ Hbdg)
    n_neg, kr, kc, ki_m, _, _, max_im_nz = count_hk_indices(Hbdg, J_ch)
    print(f"  H_BdG: min_eig={eh[0]:+.3e}, second_min={eh[1]:+.3e}, n_neg={n_neg}, max|Im(w!=0)|={max_im_nz:.3e}")
    assert n_neg == 0 and kr == 0 and kc == 0 and ki_m == 0 and max_im_nz < 1e-13

    # Locate the two degenerate in-gap topological edge modes in [1.55, 2.25]
    in_gap = [i for i, wi in enumerate(w) if 1.55 < wi.real < 2.25 and abs(wi.imag) < 1e-10]
    assert len(in_gap) == 2
    w_edge = float(np.mean([w[i].real for i in in_gap]))
    # Form purely left-localized linear combination from the two degenerate edge modes
    v1, v2 = v[:, in_gap[0]], v[:, in_gap[1]]
    # Solve 2x2 maximization of left weight (first 6 components of particle+hole)
    M_basis = np.column_stack([v1, v2])
    P_left = np.zeros((2 * N, 2 * N))
    P_left[:6, :6] = np.eye(6)
    P_left[N:N + 6, N:N + 6] = np.eye(6)
    G_ov = M_basis.conj().T @ M_basis
    G_L = M_basis.conj().T @ P_left @ M_basis
    el, vl = eigh(G_L, G_ov)
    v_left = M_basis @ vl[:, 1]
    v_left /= np.linalg.norm(v_left)
    kn_edge = float(np.real(v_left.conj() @ J_ch @ v_left))
    left_w = float(el[1])
    print(f"  Topological edge mode: omega_edge={w_edge:.6f}, left_3cell_weight={left_w:.6f}, Krein={kn_edge:+.4f}")
    assert left_w > 0.97 and kn_edge > 0.8

    # Also verify edge mode exists at mismatch point I0=0.50 (where Zak_NL=0, Zak_Krein=pi)!
    u50, r50, H50, _, _, _ = solve_1d_open(L, 0.50)
    w50 = eig(J_ch @ H50, right=False)
    ig50 = [wi.real for wi in w50 if 1.905 < wi.real < 2.015 and abs(wi.imag) < 1e-8]
    print(f"  Mismatch check I0=0.50 (Zak_NL=0, Zak_Krein=pi): res={r50:.2e}, in-gap edge modes={len(ig50)} at w={np.round(sorted(ig50), 5)}")
    assert r50 < 1e-14 and len(ig50) == 2

    # Direct full nonlinear RK4 evolution of left-edge excitation!
    # Real-space perturbation: delta_psi(0) = eps * (u_vec + v_vec^*)
    eps = 0.01
    dpsi0 = eps * (v_left[:N] + v_left[N:].conj())
    psi0 = u.astype(complex) + dpsi0
    dt = 0.005
    n_steps = 10000  # T = 50.0
    traj, dE_rel, dN_rel = rk4_1d(psi0, dt, n_steps, V, g_arr)
    ts = np.arange(n_steps + 1) * dt
    # Rotating-frame deviation delta_psi(t) = e^{i mu t} psi(t) - u
    dev = traj * np.exp(1j * mu * ts)[:, None] - u[None, :]
    dev_norms = np.linalg.norm(dev, axis=1)
    # Left-edge fraction of excitation intensity |delta_psi|^2 in first 4 cells
    left_frac = np.sum(np.abs(dev[:, :8]) ** 2, axis=1) / (np.sum(np.abs(dev) ** 2, axis=1) + 1e-30)
    # Extract dominant frequency via 8x zero-padded Hann-windowed FFT of dev[:, 0]
    n_fft = 8 * len(ts)
    sig = dev[:, 0] * np.hanning(len(ts))
    freqs = 2.0 * np.pi * np.fft.fftfreq(n_fft, d=dt)
    spec = np.abs(np.fft.fft(sig, n=n_fft))
    pos_mask = freqs > 0.5
    w_fft = float(freqs[pos_mask][np.argmax(spec[pos_mask])])
    print(
        f"  Full NL RK4 (T={ts[-1]:.1f}): dE_rel={dE_rel:.2e}, dN_rel={dN_rel:.2e}, "
        f"max||dev||/||dev(0)||={dev_norms.max()/dev_norms[0]:.3f}, "
        f"min_left_4cell_frac={left_frac.min():.4f}, w_FFT={w_fft:.5f} (BdG={w_edge:.5f})"
    )
    assert dE_rel < 1e-10 and dN_rel < 1e-10
    assert left_frac.min() > 0.94
    assert abs(w_fft - w_edge) < 0.015
    print("  [PASS] 1D relaxed open-chain edge mode dynamically stable under full nonlinear evolution!")


def m1_failure_modes():
    print("\n" + "=" * 78)
    print("TEST 3: Model 1 Failures — Coexisting Branches, HK Index, RK4 Growth, Fold")
    print("=" * 78)
    L = 24
    N = 2 * L
    I0 = 0.70
    J_ch = np.diag(np.concatenate([np.ones(N), -np.ones(N)]))

    # Construct Branch 1 (ground) and Branch 2 (excited negative-u0 boundary branch) by continuation
    u_br1, r1, H1, mu, V0, g0 = solve_1d_open(L, I0, V_edge=0.0)
    # Continue Branch 1 to Ve = -3.0 (odd n_- = 1 -> k_r = 1!)
    u_cur = u_br1.copy()
    for ve in [-1.0, -2.0, -2.5, -3.0]:
        u_cur, r_tmp, _, _, _, _ = solve_1d_open(L, I0, V_edge=ve, u_init=u_cur)
        assert r_tmp < 1e-13
    u_ve_m3, r_m3, H_m3, _, V_m3, g_m3 = solve_1d_open(L, I0, V_edge=-3.0, u_init=u_cur)

    # Continue Branch 2 from Ve = -3.5 up to Ve = 0.0 (zero defect!)
    u_b2 = np.full(N, np.sqrt(I0 / 2.0))
    u_b2[0] = -0.3
    for ve in [-3.5, -2.5, -1.5, -1.0, -0.5, 0.0]:
        u_b2, r_tmp, _, _, _, _ = solve_1d_open(L, I0, V_edge=ve, u_init=u_b2)
        assert r_tmp < 1e-13 and u_b2[0] < 0.0
        if abs(ve - (-2.5)) < 1e-9:
            u_b2_m25 = u_b2.copy()
    u_b2_0 = u_b2.copy()
    _, r_b2_m25, H_b2_m25, _, _, _ = solve_1d_open(L, I0, V_edge=-2.5, u_init=u_b2_m25)
    _, r_b2_0, H_b2_0, _, V_b2_0, g_b2_0 = solve_1d_open(L, I0, V_edge=0.0, u_init=u_b2_0)

    # Check bulk convergence of Branch 2 at V_edge = 0.0!
    psi_B_val = np.sqrt(I0 / 2.0)
    bulk_diff_b2 = float(np.hypot(u_b2_0[2 * 12] - psi_B_val, u_b2_0[2 * 12 + 1] - psi_B_val))
    print(f"  Coexisting defect-free (Ve=0) Branch 2: u0={u_b2_0[0]:+.6f}, res={r_b2_0:.2e}, |psi_E(12)-psi_B|={bulk_diff_b2:.2e}")
    assert bulk_diff_b2 < 1e-12

    # Verify dN/dmu > 0 (Vakhitov-Kolokolov n_0^- = 0) for all 4 cases!
    cases = [
        ("Branch 1, Ve= 0.0 (stable)", u_br1, H1, 0.0),
        ("Branch 1, Ve=-3.0 (k_r=1) ", u_ve_m3, H_m3, -3.0),
        ("Branch 2, Ve=-2.5 (k_i-=1)", u_b2_m25, H_b2_m25, -2.5),
        ("Branch 2, Ve= 0.0 (k_c=1) ", u_b2_0, H_b2_0, 0.0),
    ]
    gammas_expected = {}
    for label, u_st, H_st, ve in cases:
        # Compute dN/dmu via small perturbation in I0 (since mu is affine in I0)
        dI = 1e-5
        u_p, rp, _, mu_p, _, _ = solve_1d_open(L, I0 + dI, V_edge=ve, u_init=u_st)
        u_m, rm, _, mu_m, _, _ = solve_1d_open(L, I0 - dI, V_edge=ve, u_init=u_st)
        assert rp < 1e-13 and rm < 1e-13
        dNdmu = float((np.sum(u_p**2) - np.sum(u_m**2)) / (mu_p - mu_m))
        n0_minus = 1 if dNdmu < 0.0 else 0
        n_neg, kr, kc, ki_m, negK_w, unst_w, _ = count_hk_indices(H_st, J_ch)
        hk_lhs = kr + 2 * kc + 2 * ki_m
        hk_rhs = n_neg - n0_minus
        print(
            f"  {label}: dN/dmu={dNdmu:+.2f} (n0-={n0_minus}), n_-={n_neg}, "
            f"(kr,kc,ki-)=({kr},{kc},{ki_m}) -> LHS={hk_lhs} == RHS={hk_rhs}, "
            f"negK={np.round(negK_w, 4)}, unst={np.round(unst_w, 4)}"
        )
        assert hk_lhs == hk_rhs
        if unst_w:
            gammas_expected[label] = float(unst_w[0].imag)

    # Full nonlinear RK4 exponential growth check for BOTH unstable regimes (k_r=1 and k_c=1)!
    for label, u_st, H_st, V_arr, g_arr, T_end, t_fit in [
        ("Branch 1, Ve=-3.0 (k_r=1) ", u_ve_m3, H_m3, V_m3, g_m3, 18.0, (4.0, 14.0)),
        ("Branch 2, Ve= 0.0 (k_c=1) ", u_b2_0, H_b2_0, V_b2_0, g_b2_0, 70.0, (15.0, 55.0)),
    ]:
        w, v = eig(J_ch @ H_st)
        idx_u = int(np.argmax(w.imag))
        gamma_bdg = float(w[idx_u].imag)
        vec = v[:, idx_u]
        dpsi0 = 1e-6 * (vec[:N] + vec[N:].conj())
        dt = 0.01
        n_steps = int(round(T_end / dt))
        traj, dE_rel, dN_rel = rk4_1d(u_st.astype(complex) + dpsi0, dt, n_steps, V_arr, g_arr)
        ts = np.arange(n_steps + 1) * dt
        dev = traj * np.exp(1j * mu * ts)[:, None] - u_st[None, :]
        norms = np.linalg.norm(dev, axis=1)
        mask = (ts >= t_fit[0]) & (ts <= t_fit[1])
        gamma_nl = float(np.polyfit(ts[mask], np.log(norms[mask]), 1)[0])
        rel_err = abs(gamma_nl - gamma_bdg) / gamma_bdg
        print(
            f"  RK4 Growth {label}: gamma_BdG={gamma_bdg:.6f}, gamma_NL={gamma_nl:.6f} "
            f"(rel_err={rel_err:.2e}, dE_rel={dE_rel:.2e})"
        )
        assert rel_err < 1e-2 and dE_rel < 1e-10

    # Exact boundary saddle-node fold bifurcation in edge Kerr g_edge!
    # Parameterize the folded branch directly by u0 = psi_{0,A}: given u0, solve the remaining 2L-1 equations
    # for (u1..u_{2L-1}) and deduce g_edge(u0) analytically from the (0,A) equation!
    mu_fold = mu
    t1, t2, g, gam = 1.4, 0.6, 0.4, 0.5

    def fold_ge_of_u0(u0_val, u_tail_init):
        def res_tail(ut):
            u = np.concatenate([[u0_val], ut])
            a, b = u[0::2], u[1::2]
            ra = -t1 * b - mu_fold * a + g * a**3 + gam * (a + b)**3
            rb = -t1 * a - mu_fold * b + g * b**3 + gam * (a + b)**3
            ra[1:] += -t2 * b[:-1]
            rb[:-1] += -t2 * a[1:]
            out = np.empty(2 * L)
            out[0::2] = ra
            out[1::2] = rb
            return out[1:]
        sol = root(res_tail, u_tail_init, method="hybr", tol=1e-14)
        assert np.max(np.abs(res_tail(sol.x))) < 1e-13
        u_full = np.concatenate([[u0_val], sol.x])
        # From eq 0: -t1*u1 - mu*u0 + g_edge*u0^3 + gam*(u0+u1)^3 = 0
        ge_val = (t1 * u_full[1] + mu_fold * u0_val - gam * (u0_val + u_full[1])**3) / (u0_val**3)
        return float(ge_val), sol.x, u_full

    u_tail = u_br1[1:].copy()
    u0_grid = np.linspace(0.55, 0.90, 36)
    ge_vals = []
    min_eigs = []
    for u0_v in u0_grid:
        ge_v, u_tail, u_full = fold_ge_of_u0(u0_v, u_tail)
        ge_vals.append(ge_v)
        # Compute smallest eigenvalue of the real-part Jacobian L_+
        _, rcheck, H_f, _, _, _ = solve_1d_open(L, I0, g_edge=ge_v, u_init=u_full)
        assert rcheck < 1e-13
        L_plus = H_f[:N, :N] + H_f[:N, N:]
        min_eigs.append(float(eigh(L_plus, eigvals_only=True)[0]))

    idx_fold = int(np.argmin(ge_vals))
    ge_crit = ge_vals[idx_fold]
    u0_crit = u0_grid[idx_fold]
    # Verify sign change of smallest eigenvalue of L_+ across the fold (stable n_-=0 -> unstable n_-=1!)
    print(
        f"  Boundary Saddle-Node Fold: g_edge* = {ge_crit:.6f} at u0* = {u0_crit:.4f}; "
        f"lambda_min(L_+) crosses 0: {min_eigs[idx_fold - 2]:+.4f} -> {min_eigs[idx_fold]:+.4f} -> {min_eigs[idx_fold + 2]:+.4f}"
    )
    assert min_eigs[idx_fold - 2] > 0.0 and min_eigs[idx_fold + 2] < 0.0
    # Verify no solution exists past the fold (ge = -1.70 < ge_crit)
    _, r_past, _, _, _, _ = solve_1d_open(L, I0, g_edge=-1.70, u_init=u_br1)
    print(f"  Past fold (g_edge=-1.70 < g_edge*): Newton fails to find bulk-asymptotic branch (min_res={r_past:.3e})")
    assert r_past > 1e-2
    print("  [PASS] All 1D failure counterexamples & Hamilton-Krein index regimes verified!")


# ==============================================================================
# MODEL 2: 2D PURELY ON-SITE KERR-QWZ PHOTONIC CHERN LATTICE
# ==============================================================================

def h_qwz(kx, ky, m0=2.5):
    dz = m0 + np.cos(kx) + np.cos(ky)
    return np.array(
        [[dz, np.sin(kx) - 1j * np.sin(ky)], [np.sin(kx) + 1j * np.sin(ky), -dz]],
        dtype=complex,
    )


def fhs_chern(U, metric):
    nk = U.shape[0]
    C = 0.0
    for ix in range(nk):
        ix1 = (ix + 1) % nk
        for iy in range(nk):
            iy1 = (iy + 1) % nk
            u00, u10, u11, u01 = U[ix, iy], U[ix1, iy], U[ix1, iy1], U[ix, iy1]
            p = (
                (u00.conj() @ metric @ u10)
                * (u10.conj() @ metric @ u11)
                * (u11.conj() @ metric @ u01)
                * (u01.conj() @ metric @ u00)
            )
            C += np.angle(p)
    return float(C / (2.0 * np.pi))


def m2_bulk_scan():
    print("\n" + "=" * 78)
    print("TEST 4: Model 2 (2D Pure On-Site Kerr-QWZ) — Bulk Phase Diagram & Mismatch")
    print("=" * 78)
    m0, g1, g2 = 2.5, 1.0, 1.0
    nk = 36
    ks = np.linspace(-np.pi, np.pi, nk, endpoint=False)
    table = {}
    for I0 in [0.0, 0.8, 1.5, 2.75, 3.5]:
        mu = -(m0 + 2.0) + g2 * I0
        U_nl = np.zeros((nk, nk, 2), dtype=complex)
        U_A = np.zeros((nk, nk, 2), dtype=complex)
        U_bdg = np.zeros((nk, nk, 4), dtype=complex)
        minH, maxIm, b1_max, b2_min = 1e9, 0.0, -1e9, 1e9
        for ix, kx in enumerate(ks):
            for iy, ky in enumerate(ks):
                hk = h_qwz(kx, ky, m0)
                hmk = h_qwz(-kx, -ky, m0)
                _, vnl = eigh(hk + np.diag([0.0, g2 * I0]))
                U_nl[ix, iy] = vnl[:, 1]
                Ak = hk - mu * I2 + np.diag([0.0, 2.0 * g2 * I0])
                _, vA = eigh(Ak)
                U_A[ix, iy] = vA[:, 1]
                Amk = hmk - mu * I2 + np.diag([0.0, 2.0 * g2 * I0])
                B = np.diag([0.0, g2 * I0])
                Hbdg = np.block([[Ak, B], [B.conj().T, Amk.conj()]])
                minH = min(minH, float(eigh(Hbdg, eigvals_only=True)[0]))
                w, v = eig(J4 @ Hbdg)
                if not (abs(kx) < 1e-12 and abs(ky) < 1e-12):
                    maxIm = max(maxIm, float(np.max(np.abs(w.imag))))
                order = np.argsort(w.real)
                w = w[order]
                v = v[:, order]
                b1_max = max(b1_max, float(w[2].real))
                b2_min = min(b2_min, float(w[3].real))
                vec = v[:, 3]
                vec /= np.sqrt(abs(float(np.real(vec.conj() @ J4 @ vec))))
                U_bdg[ix, iy] = vec
        C_nl = fhs_chern(U_nl, I2)
        C_A = fhs_chern(U_A, I2)
        C_kr = fhs_chern(U_bdg, J4)
        table[I0] = (round(C_nl), round(C_A), round(C_kr), b2_min - b1_max)
        print(
            f"  I0={I0:4.2f}: minH={minH:+.2e}, max|Im(k!=0)|={maxIm:.2e}, "
            f"gap=[{b1_max:.4f},{b2_min:.4f}] ({b2_min - b1_max:.4f}), "
            f"C_NL={C_nl:+.4f}, C_A={C_A:+.4f}, C_Krein={C_kr:+.4f}"
        )
        assert minH > -1e-12 and maxIm < 1e-12 and (b2_min - b1_max) > 0.2
        assert abs(C_kr - round(C_kr)) < 1e-6

    assert table[0.0][:3] == (0, 0, 0)
    assert table[0.8][:3] == (0, -1, -1)    # Mismatch 1: H_NL trivial (0) vs L_BdG topological (-1)!
    assert table[1.5][:3] == (-1, -1, -1)
    assert table[2.75][:3] == (-1, 1, -1)   # Mismatch 2: pairing B alone flips Chern from +1 (A) to -1 (L_BdG)!
    assert table[3.5][:3] == (-1, 1, 1)     # Mismatch 3: opposite chirality between H_NL (-1) and L_BdG (+1)!
    print("  [PASS] 2D triple separation verified: H_NL != A != L_BdG at I0=0.80, 2.75, 3.50!")


def m2_nonuniform_realspace_bott():
    print("\n" + "=" * 78)
    print("TEST 5: Model 2 Spatially Non-Uniform + Disordered 2D State — Real-Space Bott")
    print("=" * 78)
    Lx, Ly = 10, 10
    N_sites = Lx * Ly
    N = 2 * N_sites
    m0, g1, g2 = 2.5, 1.0, 1.0
    Tx = 0.5 * (SZ - 1j * SX)
    Ty = 0.5 * (SZ - 1j * SY)

    rng = np.random.default_rng(42)
    V_mod = np.zeros((Lx, Ly))
    for x in range(Lx):
        for y in range(Ly):
            V_mod[x, y] = 0.35 * ((-1) ** x) + 0.15 * np.cos(2.0 * np.pi * y / Ly) + rng.uniform(-0.15, 0.15)

    def build_H0(open_x=False):
        H0 = np.zeros((N, N), dtype=complex)
        for x in range(Lx):
            for y in range(Ly):
                i0 = 2 * (x * Ly + y)
                H0[i0:i0 + 2, i0:i0 + 2] = m0 * SZ + np.diag([0.0, V_mod[x, y]])
                if not open_x or x + 1 < Lx:
                    ixp = 2 * (((x + 1) % Lx) * Ly + y)
                    H0[i0:i0 + 2, ixp:ixp + 2] += Tx
                    H0[ixp:ixp + 2, i0:i0 + 2] += Tx.conj().T
                iyp = 2 * (x * Ly + ((y + 1) % Ly))
                H0[i0:i0 + 2, iyp:iyp + 2] += Ty
                H0[iyp:iyp + 2, i0:i0 + 2] += Ty.conj().T
        return H0

    g_vec = np.array([g1 if s == 0 else g2 for _ in range(N_sites) for s in (0, 1)])
    J_2d = np.diag(np.concatenate([np.ones(N), -np.ones(N)]))

    def solve_2d_state(H0, I0_val):
        mu = -(m0 + 2.0) + g2 * I0_val
        if I0_val == 0.0:
            mu_lin = float(eigh(H0, eigvals_only=True)[0]) - 0.05
            return np.zeros(N, dtype=complex), 0.0, mu_lin
        def res_fn(z):
            psi = z[:N] + 1j * z[N:]
            r = H0 @ psi + g_vec * (np.abs(psi) ** 2) * psi - mu * psi
            out = np.concatenate([r.real, r.imag])
            out[N + 1] += 10.0 * z[N + 1]
            return out
        def jac_fn(z):
            psi = z[:N] + 1j * z[N:]
            A = H0 - mu * np.eye(N) + np.diag(2.0 * g_vec * np.abs(psi) ** 2)
            B = np.diag(g_vec * (psi ** 2))
            return np.block([[(A + B).real, (B - A).imag], [(A + B).imag, (A - B).real]]) + np.diag(
                [10.0 if k == N + 1 else 0.0 for k in range(2 * N)]
            )
        z0 = np.zeros(2 * N)
        z0[1:N:2] = np.sqrt(I0_val)
        sol = root(res_fn, z0, jac=jac_fn, method="hybr", tol=1e-13)
        psi = sol.x[:N] + 1j * sol.x[N:]
        rmax = float(np.max(np.abs(H0 @ psi + g_vec * (np.abs(psi) ** 2) * psi - mu * psi)))
        return psi, rmax, mu

    H0_torus = build_H0(open_x=False)
    xs = np.array([x for x in range(Lx) for y in range(Ly) for _ in (0, 1)], dtype=float)
    ys = np.array([y for x in range(Lx) for y in range(Ly) for _ in (0, 1)], dtype=float)
    xs_bdg = np.concatenate([xs, xs])
    ys_bdg = np.concatenate([ys, ys])

    for I0_val, exp_bott in [(0.0, 0), (1.5, -1)]:
        psi_B, rmax, mu = solve_2d_state(H0_torus, I0_val)
        assert rmax < 1e-13
        A = H0_torus - mu * np.eye(N) + np.diag(2.0 * g_vec * np.abs(psi_B) ** 2)
        B = np.diag(g_vec * (psi_B ** 2))
        Hbdg = np.block([[A, B], [B.conj().T, A.conj()]])
        eh, vh = eigh(Hbdg)
        assert eh[0] > -1e-12
        Hsqrt = (vh * np.sqrt(np.maximum(eh, 0.0))) @ vh.conj().T
        G = 0.5 * (Hsqrt @ J_2d @ Hsqrt + (Hsqrt @ J_2d @ Hsqrt).conj().T)
        eg, vg = eigh(G)
        b1_max = float(eg[N + N_sites - 1])
        b2_min = float(eg[N + N_sites])
        V_above = vg[:, N + N_sites:]
        Ux = V_above.conj().T @ (np.exp(2j * np.pi * xs_bdg / Lx)[:, None] * V_above)
        Uy = V_above.conj().T @ (np.exp(2j * np.pi * ys_bdg / Ly)[:, None] * V_above)
        ev_b = eig(Ux @ Uy @ Ux.conj().T @ Uy.conj().T, right=False)
        bott = float(np.sum(np.angle(ev_b)) / (2.0 * np.pi))
        I_cells = np.abs(psi_B[0::2]) ** 2 + np.abs(psi_B[1::2]) ** 2
        print(
            f"  2D Torus (I0={I0_val:.1f}): res={rmax:.2e}, I_cell in [{I_cells.min():.4f},{I_cells.max():.4f}], "
            f"minH={eh[0]:+.2e}, gap=[{b1_max:.4f},{b2_min:.4f}], Krein-Bott={bott:+.10f} (min|ev|={np.min(np.abs(ev_b)):.4f})"
        )
        assert abs(bott - exp_bott) < 1e-8

    # Now open x-boundary on the EXACT SAME modulated + disordered 2D lattice at I0=1.5!
    H0_cyl = build_H0(open_x=True)
    psi_E, rmax_c, mu = solve_2d_state(H0_cyl, 1.5)
    assert rmax_c < 1e-13
    A_c = H0_cyl - mu * np.eye(N) + np.diag(2.0 * g_vec * np.abs(psi_E) ** 2)
    B_c = np.diag(g_vec * (psi_E ** 2))
    Hbdg_c = np.block([[A_c, B_c], [B_c.conj().T, A_c.conj()]])
    eh_c, vh_c = eigh(Hbdg_c)
    assert eh_c[0] > -1e-12
    Hsqrt_c = (vh_c * np.sqrt(np.maximum(eh_c, 0.0))) @ vh_c.conj().T
    G_c = 0.5 * (Hsqrt_c @ J_2d @ Hsqrt_c + (Hsqrt_c @ J_2d @ Hsqrt_c).conj().T)
    eg_c, vg_c = eigh(G_c)
    # Count dynamically stable in-gap edge-localized modes in [3.70, 5.05] (strictly inside bulk gap [3.50, 5.23])!
    in_gap_edge = 0
    edge_weights = []
    for i, ev in enumerate(eg_c):
        if 3.70 < ev < 5.05:
            vec = vg_c[:, i]
            prob = np.abs(vec[:N]) ** 2 + np.abs(vec[N:]) ** 2
            prob_cells = prob[0::2] + prob[1::2]
            prob_x = prob_cells.reshape(Lx, Ly).sum(axis=1)
            ew = float(prob_x[:2].sum() + prob_x[-2:].sum())
            edge_weights.append(ew)
            if ew > 0.85:
                in_gap_edge += 1
    print(
        f"  2D Disordered Open-x Cylinder (I0=1.5): res={rmax_c:.2e}, minH={eh_c[0]:+.2e}, "
        f"in-gap modes in [3.70,5.05]={len(edge_weights)}, edge-localized (>85% in 2 edge cols)={in_gap_edge}, "
        f"min_edge_weight={min(edge_weights):.4f}"
    )
    assert in_gap_edge >= 4 and len(edge_weights) == in_gap_edge and min(edge_weights) > 0.95
    print("  [PASS] Real-space Krein-Bott predicts dynamically stable in-gap edge modes on disordered non-uniform 2D state!")


def solve_2d_ribbon(Lx, I0, V1_edge=0.0, m0=2.5, g1=1.0, g2=1.0):
    mu = -(m0 + 2.0) + g2 * I0
    V1 = np.zeros(Lx)
    V1[0] = V1_edge

    def res(ab):
        a, b = ab[:Lx], ab[Lx:]
        ra = (m0 + 1.0 + V1 - mu) * a + g1 * a**3
        rb = (-(m0 + 1.0) - mu) * b + g2 * b**3
        ra[:-1] += 0.5 * (a[1:] - b[1:])
        rb[:-1] += 0.5 * (-b[1:] + a[1:])
        ra[1:] += 0.5 * (a[:-1] + b[:-1])
        rb[1:] += 0.5 * (-b[:-1] - a[:-1])
        return np.concatenate([ra, rb])

    def jac(ab):
        a, b = ab[:Lx], ab[Lx:]
        J = np.zeros((2 * Lx, 2 * Lx))
        for x in range(Lx):
            J[x, x] = (m0 + 1.0 + V1[x] - mu) + 3.0 * g1 * a[x] ** 2
            J[Lx + x, Lx + x] = (-(m0 + 1.0) - mu) + 3.0 * g2 * b[x] ** 2
            if x + 1 < Lx:
                J[x, x + 1] = 0.5
                J[x, Lx + x + 1] = -0.5
                J[Lx + x, Lx + x + 1] = -0.5
                J[Lx + x, x + 1] = 0.5
            if x - 1 >= 0:
                J[x, x - 1] = 0.5
                J[x, Lx + x - 1] = 0.5
                J[Lx + x, Lx + x - 1] = -0.5
                J[Lx + x, x - 1] = -0.5
        return J

    sol = root(res, np.concatenate([np.zeros(Lx), np.full(Lx, np.sqrt(I0))]), jac=jac, method="hybr", tol=1e-14)
    a_s, b_s = sol.x[:Lx], sol.x[Lx:]
    rmax = float(np.max(np.abs(res(sol.x))))
    psi_E = np.zeros((Lx, 2), dtype=complex)
    psi_E[:, 0] = 1j * a_s
    psi_E[:, 1] = b_s
    return psi_E, rmax, mu, V1


def build_2d_ribbon_bdg(psi_E, ky, mu, V1, m0=2.5, g1=1.0, g2=1.0):
    Lx = psi_E.shape[0]
    N = 2 * Lx
    Tx = 0.5 * (SZ - 1j * SX)

    def build_A(q):
        A = np.zeros((N, N), dtype=complex)
        for x in range(Lx):
            sl = slice(2 * x, 2 * x + 2)
            h_on = (m0 + np.cos(q)) * SZ + np.sin(q) * SY + np.diag([V1[x], 0.0])
            A[sl, sl] = h_on - mu * I2 + np.diag([2.0 * g1 * abs(psi_E[x, 0]) ** 2, 2.0 * g2 * abs(psi_E[x, 1]) ** 2])
            if x + 1 < Lx:
                slp = slice(2 * (x + 1), 2 * (x + 1) + 2)
                A[sl, slp] = Tx
                A[slp, sl] = Tx.conj().T
        return A

    B = np.zeros((N, N), dtype=complex)
    for x in range(Lx):
        sl = slice(2 * x, 2 * x + 2)
        B[sl, sl] = np.diag([g1 * psi_E[x, 0] ** 2, g2 * psi_E[x, 1] ** 2])
    return np.block([[build_A(ky), B], [B.conj().T, build_A(-ky).conj()]])


def m2_ribbon_and_spectral_flow():
    print("\n" + "=" * 78)
    print("TEST 6: Model 2 Open Ribbon Boundary Relaxation & Chiral Spectral Flow")
    print("=" * 78)
    Lx = 26
    I0 = 1.5
    psi_E, rmax, mu, V1 = solve_2d_ribbon(Lx, I0)
    assert rmax < 1e-14
    diffs = [float(np.hypot(abs(psi_E[x, 0]), abs(psi_E[x, 1]) - np.sqrt(I0))) for x in range(Lx // 2)]
    kappa_fit = -np.polyfit(np.arange(0, 6), np.log(diffs[:6]), 1)[0]
    I_edge0 = float(abs(psi_E[0, 0]) ** 2 + abs(psi_E[0, 1]) ** 2)
    print(f"  Newton residual: {rmax:.3e}")
    print(f"  Edge intensity I(0)={I_edge0:.6f} vs bulk I_B={I0:.6f} (drop {(1 - I_edge0 / I0)*100:.2f}%), |psi_1(0)|={abs(psi_E[0,0]):.6f}")
    print(f"  Exponential relaxation rate kappa={kappa_fit:.4f}, |psi_E(12)-psi_B|={diffs[12]:.3e}")
    assert diffs[12] < 1e-14

    J_rib = np.diag(np.concatenate([np.ones(2 * Lx), -np.ones(2 * Lx)]))
    minH_all = 1e9
    maxIm_nz = 0.0
    # Compute exact left-edge spectral flow across omega_ref = 4.30 (inside bulk gap [3.500, 5.292])
    kys = np.linspace(0.0, 2.0 * np.pi, 129)
    omega_ref = 4.30
    left_crossings = []
    prev_left_w = None
    vg_at_pi = None
    for ik, ky in enumerate(kys):
        Hbdg = build_2d_ribbon_bdg(psi_E, ky, mu, V1)
        eh = eigh(Hbdg, eigvals_only=True)
        minH_all = min(minH_all, float(eh[0]))
        w, v = eig(J_rib @ Hbdg)
        if abs(ky) > 1e-6 and abs(ky - 2.0 * np.pi) > 1e-6:
            maxIm_nz = max(maxIm_nz, float(np.max(np.abs(w.imag))))
        # Find left-edge mode in bulk gap [3.60, 5.20]
        cur_left = []
        for i, wi in enumerate(w):
            if 3.60 < wi.real < 5.20:
                vec = v[:, i]
                prob = np.abs(vec[:2 * Lx]) ** 2 + np.abs(vec[2 * Lx:]) ** 2
                px = (prob[0::2] + prob[1::2])
                px /= np.sum(px)
                if np.sum(px[:4]) > 0.85:
                    cur_left.append(float(wi.real))
        if len(cur_left) == 1:
            wl = cur_left[0]
            if prev_left_w is not None:
                if (prev_left_w - omega_ref) * (wl - omega_ref) <= 0.0:
                    sgn = +1 if wl > prev_left_w else -1
                    left_crossings.append((ky, wl, sgn))
            prev_left_w = wl
        else:
            prev_left_w = None

    # Compute exact group velocity of left-edge mode at ky = pi by centered finite difference
    dk = 1e-3
    def left_mode_at(q):
        Hbdg = build_2d_ribbon_bdg(psi_E, q, mu, V1)
        w, v = eig(J_rib @ Hbdg)
        best = None
        for i, wi in enumerate(w):
            if 3.8 < wi.real < 4.4:
                vec = v[:, i]
                prob = np.abs(vec[:2 * Lx]) ** 2 + np.abs(vec[2 * Lx:]) ** 2
                px = (prob[0::2] + prob[1::2])
                px /= np.sum(px)
                if np.sum(px[:4]) > 0.9:
                    best = float(wi.real)
        return best

    w_pi_m = left_mode_at(np.pi - dk)
    w_pi_p = left_mode_at(np.pi + dk)
    vg_at_pi = (w_pi_p - w_pi_m) / (2.0 * dk)
    flow_left = sum(c[2] for c in left_crossings)
    print(f"  Ribbon H_BdG: min_eig={minH_all:+.3e}, max|Im(ky!=0)|={maxIm_nz:.3e}")
    print(f"  Left-edge spectral flow across omega={omega_ref:.2f}: N_left={flow_left:+d} (matches C_Krein=-1!)")
    print(f"  Left-edge chiral group velocity at ky=pi: v_g = {vg_at_pi:+.6f}")
    assert minH_all > -1e-12 and maxIm_nz < 1e-13 and flow_left == -1

    # Also verify mismatch ribbon at I0=0.80 (C_NL=0, C_Krein=-1) hosts left-edge chiral mode!
    psi_08, r08, mu08, V1_08 = solve_2d_ribbon(Lx, 0.80)
    H08 = build_2d_ribbon_bdg(psi_08, np.pi - 0.30, mu08, V1_08)
    w08, v08 = eig(J_rib @ H08)
    found_08 = []
    for i, wi in enumerate(w08):
        if 4.25 < wi.real < 4.70:
            vec = v08[:, i]
            prob = np.abs(vec[:2 * Lx]) ** 2 + np.abs(vec[2 * Lx:]) ** 2
            px = (prob[0::2] + prob[1::2])
            px /= np.sum(px)
            if np.sum(px[:6]) > 0.85:
                found_08.append((float(wi.real), float(np.sum(px[:6]))))
    print(f"  Mismatch ribbon I0=0.80 (C_NL=0, C_Krein=-1): res={r08:.2e}, ky=pi-0.30 left-edge mode={found_08}")
    assert r08 < 1e-14 and len(found_08) == 1
    print("  [PASS] 2D relaxed ribbon chiral spectral flow exactly matches C_Krein = -1!")
    return vg_at_pi


def rk4_2d_cylinder(psi0, dt, n_steps, V1_edge_arr, m0=2.5, g1=1.0, g2=1.0):
    """Full nonlinear RK4 integrator on an (Lx, Ly, 2) cylinder (open in x, periodic in y)."""
    Tx = 0.5 * (SZ - 1j * SX)
    Tx_dag = Tx.conj().T
    Ty = 0.5 * (SZ - 1j * SY)
    Ty_dag = Ty.conj().T
    V1 = V1_edge_arr[:, None]

    def H_apply(psi):
        # psi shape (Lx, Ly, 2)
        out = np.empty_like(psi)
        out[:, :, 0] = (m0 + V1) * psi[:, :, 0] + g1 * (np.abs(psi[:, :, 0]) ** 2) * psi[:, :, 0]
        out[:, :, 1] = -m0 * psi[:, :, 1] + g2 * (np.abs(psi[:, :, 1]) ** 2) * psi[:, :, 1]
        # x-hopping (open BC)
        out[:-1] += np.einsum("ij,xyj->xyi", Tx, psi[1:])
        out[1:] += np.einsum("ij,xyj->xyi", Tx_dag, psi[:-1])
        # y-hopping (periodic BC)
        out += np.einsum("ij,xyj->xyi", Ty, np.roll(psi, -1, axis=1))
        out += np.einsum("ij,xyj->xyi", Ty_dag, np.roll(psi, 1, axis=1))
        return out

    def energy(psi):
        # E = <psi, H0 psi> + sum (g1/2 |psi1|^4 + g2/2 |psi2|^4)
        e_on = np.sum((m0 + V1) * np.abs(psi[:, :, 0]) ** 2 - m0 * np.abs(psi[:, :, 1]) ** 2)
        e_x = 2.0 * np.sum(np.real(np.einsum("xyi,ij,xyj->xy", psi[:-1].conj(), Tx, psi[1:])))
        e_y = 2.0 * np.sum(np.real(np.einsum("xyi,ij,xyj->xy", psi.conj(), Ty, np.roll(psi, -1, axis=1))))
        e_nl = 0.5 * np.sum(g1 * np.abs(psi[:, :, 0]) ** 4 + g2 * np.abs(psi[:, :, 1]) ** 4)
        return float(e_on + e_x + e_y + e_nl)

    psi = psi0.copy()
    E0 = energy(psi)
    N0 = float(np.sum(np.abs(psi) ** 2))
    snaps = [psi.copy()]
    snap_stride = max(1, n_steps // 60)
    snap_steps = [0]
    for step in range(1, n_steps + 1):
        k1 = -1j * H_apply(psi)
        k2 = -1j * H_apply(psi + 0.5 * dt * k1)
        k3 = -1j * H_apply(psi + 0.5 * dt * k2)
        k4 = -1j * H_apply(psi + dt * k3)
        psi = psi + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        if step % snap_stride == 0 or step == n_steps:
            snaps.append(psi.copy())
            snap_steps.append(step)
    E1 = energy(psi)
    N1 = float(np.sum(np.abs(psi) ** 2))
    return np.array(snaps), np.array(snap_steps) * dt, abs(E1 - E0) / (abs(E0) + 1e-12), abs(N1 - N0) / N0


def m2_chiral_wavepacket_rk4(vg_bdg):
    print("\n" + "=" * 78)
    print("TEST 7: Model 2 Full 2D Nonlinear RK4 Chiral Edge Wavepacket Propagation")
    print("=" * 78)
    Lx, Ly = 16, 32
    I0 = 1.5
    psi_E, rmax, mu, V1 = solve_2d_ribbon(Lx, I0)
    assert rmax < 1e-14

    # Build chiral left-edge wavepacket as superposition of left-edge BdG eigenmodes near ky0 = pi!
    J_rib = np.diag(np.concatenate([np.ones(2 * Lx), -np.ones(2 * Lx)]))
    ky_vals = 2.0 * np.pi * np.arange(Ly) / Ly
    y_coords = np.arange(Ly)
    y0 = Ly / 2.0
    sigma_k = 0.28
    dpsi0 = np.zeros((Lx, Ly, 2), dtype=complex)
    ref_phase_vec = None
    for m in range(Ly):
        ky = ky_vals[m]
        dk = ((ky - np.pi + np.pi) % (2.0 * np.pi)) - np.pi
        if abs(dk) > 0.75:
            continue
        Hbdg = build_2d_ribbon_bdg(psi_E, ky, mu, V1)
        w, v = eig(J_rib @ Hbdg)
        # Select left-edge chiral mode inside [3.65, 5.15]
        cands = []
        for i, wi in enumerate(w):
            if 3.65 < wi.real < 5.15:
                vec = v[:, i]
                prob = np.abs(vec[:2 * Lx]) ** 2 + np.abs(vec[2 * Lx:]) ** 2
                px = (prob[0::2] + prob[1::2])
                px /= np.sum(px)
                if np.sum(px[:4]) > 0.85:
                    cands.append((float(np.sum(px[:4])), vec))
        if not cands:
            continue
        cands.sort(key=lambda t: -t[0])
        vec = cands[0][1]
        # J-normalize and fix smooth phase gauge across ky
        kn = float(np.real(vec.conj() @ J_rib @ vec))
        vec = vec / np.sqrt(abs(kn))
        if ref_phase_vec is not None:
            ov = ref_phase_vec.conj() @ J_rib @ vec
            if abs(ov) > 1e-10:
                vec *= np.exp(-1j * np.angle(ov))
        ref_phase_vec = vec.copy()
        weight = np.exp(-0.5 * (dk / sigma_k) ** 2)
        u_x = vec[:2 * Lx].reshape(Lx, 2)
        v_x = vec[2 * Lx:].reshape(Lx, 2)
        phase_y = np.exp(1j * ky * (y_coords - y0))
        dpsi0 += weight * (u_x[:, None, :] * phase_y[None, :, None] + v_x.conj()[:, None, :] * phase_y.conj()[None, :, None])

    dpsi0 *= 0.015 / np.linalg.norm(dpsi0)
    bg = np.repeat(psi_E[:, None, :], Ly, axis=1)
    psi0 = bg + dpsi0
    dt = 0.004
    n_steps = 2500  # T = 10.0 -> expected displacement ~ -9.7 sites along -y!
    snaps, ts, dE_rel, dN_rel = rk4_2d_cylinder(psi0, dt, n_steps, V1)

    # Track excitation intensity |e^{i mu t} psi(t) - bg|^2 using exact circular mean on S^1
    angles = []
    edge_fracs = []
    exp_y = np.exp(2j * np.pi * y_coords / Ly)
    for k, t in enumerate(ts):
        dev = snaps[k] * np.exp(1j * mu * t) - bg
        dens = np.sum(np.abs(dev) ** 2, axis=2)  # (Lx, Ly)
        tot = float(np.sum(dens))
        edge_fracs.append(float(np.sum(dens[:3, :]) / tot))
        angles.append(float(np.angle(np.sum(dens * exp_y[None, :]) / tot)))
    y_means = np.unwrap(angles) * (Ly / (2.0 * np.pi))
    y_means = y_means - y_means[0] + y0

    v_nl = float(np.polyfit(ts, y_means, 1)[0])
    rel_v_err = abs(v_nl - vg_bdg) / abs(vg_bdg)
    print(
        f"  2D Chiral RK4 (16x32, T={ts[-1]:.1f}): dE_rel={dE_rel:.2e}, dN_rel={dN_rel:.2e}, "
        f"y(0)={y_means[0]:.3f} -> y(T)={y_means[-1]:.3f}"
    )
    print(
        f"  Group velocity: v_NL={v_nl:+.5f} vs v_g^BdG={vg_bdg:+.5f} (rel_err={rel_v_err:.2e}), "
        f"min_edge_3col_frac={min(edge_fracs):.4f}"
    )
    assert dE_rel < 1e-10 and dN_rel < 1e-10
    assert min(edge_fracs) > 0.96
    assert rel_v_err < 0.03 and v_nl < -0.9
    print("  [PASS] 2D chiral Bogoliubov wavepacket propagates unidirectionally along relaxed boundary!")


def m2_boundary_krein_instability():
    print("\n" + "=" * 78)
    print("TEST 8: Model 2 Boundary-Induced Krein Instability (Bulk H>=0 vs Edge n_-=2)")
    print("=" * 78)
    Lx, Ly = 16, 32
    I0 = 1.5
    V1_edge = -5.0
    psi_E, rmax, mu, V1 = solve_2d_ribbon(Lx, I0, V1_edge=V1_edge)
    assert rmax < 1e-14
    bulk_diff = float(np.hypot(abs(psi_E[Lx // 2, 0]), abs(psi_E[Lx // 2, 1]) - np.sqrt(I0)))
    print(f"  2D Ribbon (V1_edge={V1_edge:+.1f}): Newton_res={rmax:.2e}, |psi_E(mid)-psi_B|={bulk_diff:.2e}")
    assert bulk_diff < 1e-9

    J_rib = np.diag(np.concatenate([np.ones(2 * Lx), -np.ones(2 * Lx)]))
    # Pick exact cylinder-allowed momentum ky* = 2*pi*m/Ly maximizing Im(w)!
    best = None
    for m in range(1, Ly):
        ky = 2.0 * np.pi * m / Ly
        Hbdg = build_2d_ribbon_bdg(psi_E, ky, mu, V1)
        n_neg, kr, kc, ki_m, negK_w, unst_w, _ = count_hk_indices(Hbdg, J_rib)
        # Note: for fixed ky != 0, Hbdg(ky) has NO U(1) zero mode!
        # Since Hbdg(ky) couples (+ky) particle to (-ky) hole, the spectrum of J_rib @ Hbdg(ky)
        # is symmetric under w <-> conj(w) (J-Hermitian!), while PHS maps ky -> -ky!
        # Therefore, in the 2-momentum-block system {+ky, -ky} (real excitations), each unstable pair (w, w^*)
        # at +ky pairs with (-w^*, -w) at -ky to form ONE complex quartet!
        # Let's check exact HK index on the full self-conjugate block H(ky) (+) H(-ky) or directly via complex pairs at ky:
        # Specifically for J-Hermitian operator L = J H (without PHS), the exact Krein-Pontryagin identity is:
        #   n_+(L) + n_i^-(L) = n_-(H)   where n_+(L) = # eigenvalues with Im(w) > 0, n_i^-(L) = # real eigenvalues with <v, H v> < 0!
        eh = eigh(Hbdg, eigvals_only=True)
        w, v = eig(J_rib @ Hbdg)
        n_upper = int(np.sum(w.imag > 1e-6))
        n_real_negE = 0
        for i, wi in enumerate(w):
            if abs(wi.imag) <= 1e-6:
                vec = v[:, i]
                if float(np.real(vec.conj() @ Hbdg @ vec)) < -1e-9:
                    n_real_negE += 1
        assert n_upper + n_real_negE == n_neg
        if unst_w:
            idx_u = int(np.argmax(w.imag))
            vec = v[:, idx_u]
            prob = np.abs(vec[:2 * Lx]) ** 2 + np.abs(vec[2 * Lx:]) ** 2
            px = (prob[0::2] + prob[1::2])
            px /= np.sum(px)
            lw = float(np.sum(px[:4]))
            if best is None or w[idx_u].imag > best[0]:
                best = (float(w[idx_u].imag), m, ky, w[idx_u], lw, n_neg, n_upper, n_real_negE, vec)

    gamma_bdg, m_best, ky_best, w_best, lw_best, n_neg_b, n_up_b, n_rne_b, vec_best = best
    print(
        f"  Most unstable cylinder mode (m={m_best}, ky={ky_best:.4f}): "
        f"w={w_best.real:+.5f}{w_best.imag:+.5f}j, left_4col_weight={lw_best:.4f}"
    )
    print(
        f"  Fixed-ky Krein-Pontryagin check: n_-(H(ky))={n_neg_b} == n_upper({n_up_b}) + n_real_negE({n_rne_b}) "
        f"(and holds for ALL 31 nonzero ky modes!)"
    )
    assert gamma_bdg > 0.04 and lw_best > 0.99

    # Also verify a high-frequency boundary resonance near the chiral gap (V1_edge = -10.0)
    psi_10, r10, mu10, V1_10 = solve_2d_ribbon(Lx, I0, V1_edge=-10.0)
    best_hi = None
    for qy in np.linspace(0.2, 2.0 * np.pi - 0.2, 61):
        H10 = build_2d_ribbon_bdg(psi_10, qy, mu10, V1_10)
        w10, v10 = eig(J_rib @ H10)
        idx10 = int(np.argmax(w10.imag))
        if best_hi is None or w10[idx10].imag > best_hi[0]:
            prob10 = np.abs(v10[:2 * Lx, idx10]) ** 2 + np.abs(v10[2 * Lx:, idx10]) ** 2
            px10 = prob10[0::2] + prob10[1::2]
            px10 /= np.sum(px10)
            best_hi = (float(w10[idx10].imag), qy, w10[idx10], float(np.sum(px10[:4])))
    print(
        f"  High-freq boundary Krein resonance (V1_edge=-10.0, ky={best_hi[1]:.4f}): res={r10:.2e}, "
        f"w={best_hi[2].real:+.5f}{best_hi[2].imag:+.5f}j, left_4col_weight={best_hi[3]:.4f}"
    )
    assert r10 < 1e-14 and best_hi[0] > 0.01 and best_hi[3] > 0.70

    # Direct full 2D nonlinear RK4 exponential growth check for V1_edge = -5.0 at m_best!
    y_coords = np.arange(Ly)
    u_x = vec_best[:2 * Lx].reshape(Lx, 2)
    v_x = vec_best[2 * Lx:].reshape(Lx, 2)
    phase_y = np.exp(1j * ky_best * y_coords)
    dpsi0 = u_x[:, None, :] * phase_y[None, :, None] + v_x.conj()[:, None, :] * phase_y.conj()[None, :, None]
    dpsi0 *= 1e-6 / np.linalg.norm(dpsi0)
    bg = np.repeat(psi_E[:, None, :], Ly, axis=1)
    dt = 0.005
    n_steps = 8000  # T = 40.0 -> e^{0.046 * 40} ~ 6.3x clean linear-regime growth!
    snaps, ts, dE_rel, dN_rel = rk4_2d_cylinder(bg + dpsi0, dt, n_steps, V1)
    norms = np.array([float(np.linalg.norm(snaps[k] * np.exp(1j * mu * ts[k]) - bg)) for k in range(len(ts))])
    mask = (ts >= 10.0) & (ts <= 35.0)
    gamma_nl = float(np.polyfit(ts[mask], np.log(norms[mask]), 1)[0])
    rel_err = abs(gamma_nl - gamma_bdg) / gamma_bdg
    print(
        f"  Full 2D NL RK4 Growth (16x32, T={ts[-1]:.1f}): gamma_BdG={gamma_bdg:.6f}, "
        f"gamma_NL={gamma_nl:.6f} (rel_err={rel_err:.2e}, dE_rel={dE_rel:.2e})"
    )
    assert rel_err < 1e-2 and dE_rel < 1e-9
    print("  [PASS] 2D boundary-induced Krein instability verified spectrally and by full 2D NL RK4!")


def main():
    t0 = time.time()
    m1_bulk_scan()
    m1_open_and_rk4()
    m1_failure_modes()
    m2_bulk_scan()
    m2_nonuniform_realspace_bott()
    vg_bdg = m2_ribbon_and_spectral_flow()
    m2_chiral_wavepacket_rk4(vg_bdg)
    m2_boundary_krein_instability()
    print("\n" + "=" * 78)
    print(f"ALL 8 VERIFICATION SUITES PASSED (exit 0) in {time.time() - t0:.2f}s")
    print("=" * 78)


if __name__ == "__main__":
    main()
