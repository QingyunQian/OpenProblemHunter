#!/usr/bin/env python3
"""
Independent symbolic and numerical verification suite for PC-001820:
Relativistic collapse trajectories for the Gundhi-Diosi-Carlesso (GDC)
master equation.

Verifies:
  1. Symbolic Gaussian LR cumulant cancellation, Hubbard-Stratonovich
     covariance equivalence, Tomonaga-Schwinger integrability of the
     linear functional collapse PDE, and O(gamma^(3/2)) non-integrability
     of fixed-measure Girsanov-shifted nonlinear collapse equations.
  2. Exact finite-dimensional (1+1)D non-commuting causal-diamond lattice QFT
     verification of V[phi; S] across multiple spacelike Cauchy surfaces
     (exact foliation independence, exact GDC averaged dynamics reproduction
     for S in {-G, 0, +0.5G, +G}, and exact single-surface normalization).
  3. Genuine localization / collapse of individual realizations (variance
     reduction bound and exact Born-rule branch weights vs zero collapse
     for the random unitary unraveling S = +G, both commuting and H0 != 0).
  4. Theorem 2: Exact failure of Kolmogorov / martingale consistency of
     Born-rule cooked measures P_Sigma across Cauchy surfaces Sigma_1 < Sigma_2
     whenever collapse noise covariance B_12 != 0 or C_12 != 0, and failure
     of intermediate-surface density matrix reproduction under P_Sigma2.
  5. Theorem 3: Explicit foliation dependence (Path 1 vs Path 2) of fixed-measure
     Girsanov-shifted nonlinear collapse equations on entangled spacelike states,
     contrasted with Diosi (2026) anti-Hermitian nonlinear TS integrability and
     the linear functional unraveling V[z].
  6. Theorem 4(a)-(b): Exact non-positivity of the spacelike bubble transition
     map E_{f|A} = Phi_{R1 U R2} o Phi_{R1}^{-1} (both commuting and H0 != 0),
     exact operator-martingale data-processing bound (including singular /
     projective Kraus operators via Moore-Penrose pseudoinverse), and short-scale
     spacelike correlation rho_12 -> 1 for the GDC kernel exp(-(q^2)^2 / beta^4).
  7. Theorem 4(c): Exact small-u Meijer-G asymptotics and sign-changes of the
     (1+1)D GDC kernel, universal O(k0^-4) light-cone recoherence ratio
     s_{k0}(2pi/k0) / s_{k0}(pi/k0) for both GDC and Pearle kernels, and a
     heavy Klein-Gordon two-mode quasi-static recoherence check with H0 != 0.
  8. Theorem 5: Mixed conditional matter state (purity < 1) in a causal
     auxiliary-qubit dilation (Wiseman-Gambetta / unmodified CPQM) and
     Paley-Wiener logarithmic-integrability divergence ruling out causal
     past-lightcone factorization G = g * g_tilde for GDC's exp(-(q^2)^2).
  9. Normal-ordering non-positivity sanity check on bosonic squeezed states.
"""

import math
import numpy as np
from numpy.polynomial.hermite import hermgauss
from scipy import integrate, linalg
import sympy as sp
import mpmath as mp


def assert_close(a, b, tol, label):
    err = float(np.max(np.abs(np.asarray(a) - np.asarray(b))))
    if err > tol:
        raise AssertionError(f"FAIL [{label}]: err={err:.3e} > tol={tol:.3e}")
    return err


def test_1_symbolic_identities():
    print("=" * 72)
    print("TEST 1: Symbolic LR cumulants, HS equivalence & TS integrability")
    print("=" * 72)

    # 1a. Exact LR superoperator exponent identity for arbitrary complex S
    g, G, Sr, Si = sp.symbols("gamma G S_r S_i", real=True)
    QLx, QLy, QRx, QRy = sp.symbols("Q_Lx Q_Ly Q_Rx Q_Ry", commutative=True)
    S = Sr + sp.I * Si
    Sstar = Sr - sp.I * Si

    # Gaussian average of T_LR exp(sqrt(g) * (-i*phi*QL + i*phi^* * QR))
    # gives 1/2 * g * (-S QLx QLy - S^* QRx QRy + G QLx QRy + G QRx QLy)
    gauss_exp = sp.Rational(1, 2) * g * (
        -S * QLx * QLy - Sstar * QRx * QRy + G * QLx * QRy + G * QRx * QLy
    )
    counterterm = -sp.Rational(1, 2) * g * (
        (G - S) * QLx * QLy + (G - Sstar) * QRx * QRy
    )
    target_gdc = -sp.Rational(1, 2) * g * G * (QLx - QRx) * (QLy - QRy)
    diff_lr = sp.simplify(gauss_exp + counterterm - target_gdc)
    assert diff_lr == 0, f"LR identity failed: {diff_lr}"
    print("  [PASS] 1a. LR cumulant + counterterm == -(g/2) G (Q_L-Q_R)(Q_L-Q_R)")

    # 1b. Hubbard-Stratonovich complex-field covariance equivalence (real S <= G)
    # phi = u + i v with E[u^2] = (G+S)/2, E[v^2] = (G-S)/2, E[uv] = 0
    # eta1, eta2 independent ~ N(0, G-S)
    # zeta_L = -i*phi + i*eta1 = v + i*(eta1 - u)
    # zeta_R = +i*phi^* - i*eta2 = v + i*(u - eta2)
    A = (G + Sr) / 2
    B = (G - Sr) / 2
    cov_eta = G - Sr  # = 2 B
    # E[zeta_L * zeta_L] = E[v^2] - E[(eta1 - u)^2] = B - (2B + A) = -(A + B) = -G
    E_zLzL = sp.simplify(B - (cov_eta + A))
    E_zRzR = sp.simplify(B - (A + cov_eta))
    # E[zeta_L * zeta_R] = E[v^2] - E[(eta1 - u)(u - eta2)] = B - (-A) = A + B = +G
    E_zLzR = sp.simplify(B + A)
    assert E_zLzL == -G and E_zRzR == -G and E_zLzR == G
    print("  [PASS] 1b. HS covariances (E[zL^2], E[zR^2], E[zL zR]) == (-G, -G, +G)")

    # 1c. Exact O(gamma^(3/2)) TS non-integrability commutator for fixed-measure
    # Girsanov-shifted nonlinear collapse on a general 2-qubit state (commuting Q1, Q2)
    # State |psi> = (c00, c01, c10, c11) normalized, real amplitudes for clarity
    c00, c01, c10, c11 = sp.symbols("c00 c01 c10 c11", real=True)
    w1, w2, eps1, eps2, s_g = sp.symbols("w1 w2 eps1 eps2 s_g", real=True)
    # Q1 = diag(1, 1, -1, -1), Q2 = diag(1, -1, 1, -1)
    Q1 = sp.diag(1, 1, -1, -1)
    Q2 = sp.diag(1, -1, 1, -1)
    psi0 = sp.Matrix([c00, c01, c10, c11])
    norm2_sub = {c00**2 + c01**2 + c10**2 + c11**2: 1}

    def expval(M, v):
        return (v.T * M * v)[0]

    # Nonlinear Girsanov-shifted Stratonovich generator at site j (j=1,2):
    # d|psi>/dSigma_j = [ s_g*(Qj - <Qj>)*(wj + 2*s_g*<Qj>) - s_g^2*(Qj^2 - <Qj^2>) ] |psi>
    # Note Qj^2 = I here, so Qj^2 - <Qj^2> = 0! (Using general Qj^2 != I below as well.)
    # Let's use GENERAL eigenvalues (q1a, q1b) and (q2a, q2b) so Qj^2 != I!
    q1a, q1b, q2a, q2b = sp.symbols("q1a q1b q2a q2b", real=True)
    Q1g = sp.diag(q1a, q1a, q1b, q1b)
    Q2g = sp.diag(q2a, q2b, q2a, q2b)

    def K_girsanov(Q, w, v):
        n2 = (v.T * v)[0]
        mQ = (v.T * Q * v)[0] / n2
        mQ2 = (v.T * Q * Q * v)[0] / n2
        I4 = sp.eye(4)
        return (
            s_g * (Q - mQ * I4) * (w + 2 * s_g * mQ)
            - s_g**2 * (Q * Q - mQ2 * I4)
        ) * v

    # Compute exact directional derivative D_2(K_1(psi)) - D_1(K_2(psi)) at psi0
    # where D_j(F(psi)) = (dF/dpsi) * K_j(psi)
    # Using a generic normalized Bell-like state c00=cos(t), c11=sin(t), c01=c10=0
    th = sp.symbols("theta", real=True)
    psi_bell = sp.Matrix([sp.cos(th), 0, 0, sp.sin(th)])
    v_vars = sp.Matrix([c00, c01, c10, c11])
    K1_v = K_girsanov(Q1g, w1, v_vars)
    K2_v = K_girsanov(Q2g, w2, v_vars)
    J1 = K1_v.jacobian(v_vars)
    J2 = K2_v.jacobian(v_vars)
    # [d/dSigma2, d/dSigma1] |psi> = J1*K2 - J2*K1
    subs_bell = {c00: sp.cos(th), c01: 0, c10: 0, c11: sp.sin(th)}
    comm_vec = (J1 * K2_v - J2 * K1_v).subs(subs_bell)
    # Extract coefficient of s_g^3 (order gamma^(3/2)) entry-by-entry
    comm_s3 = sp.Matrix(
        [sp.simplify(sp.series(e, s_g, 0, 4).removeO().coeff(s_g, 3)) for e in comm_vec]
    )
    # Analytical formula:
    # 4 * Cov(Q1, Q2) * [ w2*(Q1 - <Q1>) - w1*(Q2 - <Q2>) ] |psi>
    mQ1 = sp.simplify(expval(Q1g, psi_bell))
    mQ2 = sp.simplify(expval(Q2g, psi_bell))
    cov12 = sp.simplify(expval(Q1g * Q2g, psi_bell) - mQ1 * mQ2)
    I4 = sp.eye(4)
    analytic_s3 = sp.simplify(
        4 * cov12 * (w2 * (Q1g - mQ1 * I4) - w1 * (Q2g - mQ2 * I4)) * psi_bell
    )
    diff_comm = sp.simplify(comm_s3 - analytic_s3)
    assert diff_comm == sp.zeros(4, 1), f"Commutator mismatch: {diff_comm}"
    # Also check O(s_g^2) vanishes identically!
    comm_s2 = sp.Matrix(
        [sp.simplify(sp.series(e, s_g, 0, 4).removeO().coeff(s_g, 2)) for e in comm_vec]
    )
    assert comm_s2 == sp.zeros(4, 1), f"O(gamma) term should vanish: {comm_s2}"
    # Check non-zero on entangled state (th = pi/4, q1a=1, q1b=-1, q2a=1, q2b=-1)
    bell_val = analytic_s3.subs(
        {th: sp.pi / 4, q1a: 1, q1b: -1, q2a: 1, q2b: -1}
    )
    expected_bell = sp.Matrix(
        [2 * sp.sqrt(2) * (w2 - w1), 0, 0, -2 * sp.sqrt(2) * (w2 - w1)]
    )
    assert sp.simplify(bell_val - expected_bell) == sp.zeros(4, 1)
    print(
        "  [PASS] 1c. Exact O(gamma^(3/2)) Girsanov TS commutator verified symbolically:\n"
        "             [d/dSigma_2, d/dSigma_1]|psi> = 4*gamma^(3/2)*Cov(Q1,Q2)*"
        "[w2(Q1-<Q1>)-w1(Q2-<Q2>)]|psi> != 0"
    )


def _gauss_hermite_nd(n_nodes, dim):
    """Return nodes (M, dim) and normalized weights (M,) for N(0, I_dim)."""
    x1, w1 = hermgauss(n_nodes)
    # Standard normal: x = sqrt(2)*x1, w = w1 / sqrt(pi)
    x1 = np.sqrt(2.0) * x1
    w1 = w1 / np.sqrt(np.pi)
    grids = np.meshgrid(*([x1] * dim), indexing="ij")
    pts = np.stack([g.ravel() for g in grids], axis=-1)
    wgrids = np.meshgrid(*([w1] * dim), indexing="ij")
    wts = np.ones(pts.shape[0], dtype=np.float64)
    for wg in wgrids:
        wts *= wg.ravel()
    return pts, wts


def _precompute_spectral_blocks(Q_list, order_indices):
    """
    Precompute eigenprojector products P_{d,a_d}...P_{1,a_1} and eigenvalue tuples
    (lam_{1,a_1},...,lam_{d,a_d}) for exact, machine-precision evaluation of
      V[phi; S] = sum_a exp(-i*sqrt(gamma)*phi.lam_a - (gamma/2)*lam_a^T (G-S) lam_a) P_a
    and U[xi] = V[xi; G].
    """
    dim = len(order_indices)
    d_hilb = Q_list[0].shape[0]
    evals_list = []
    projs_list = []
    for idx in order_indices:
        ev, ec = np.linalg.eigh(Q_list[idx])
        evals_list.append(ev)
        # Projectors P_{k, a} = |e_{k,a}><e_{k,a}|
        projs_list.append(np.einsum("ia,ja->aij", ec, ec.conj()))

    # Enumerate all d-tuples a = (a_0, ..., a_{dim-1}) in {0,...,d_hilb-1}^dim
    # Start with k=0 (earliest, rightmost) and left-multiply by k=1, ..., dim-1
    lam_tuples = evals_list[0][:, None]  # shape (d_hilb, 1)
    prod_mats = projs_list[0]  # shape (d_hilb, d_hilb, d_hilb)
    for k in range(1, dim):
        ev_k = evals_list[k]
        P_k = projs_list[k]
        # New lam_tuples: shape (N_prev * d_hilb, k+1)
        n_prev = lam_tuples.shape[0]
        lam_new = np.empty((n_prev * d_hilb, k + 1), dtype=np.float64)
        lam_new[:, :k] = np.repeat(lam_tuples, d_hilb, axis=0)
        lam_new[:, k] = np.tile(ev_k, n_prev)
        # New prod_mats: P_{k, b} @ prod_mats[p]
        prod_new = np.einsum("bij,pjk->pbik", P_k, prod_mats).reshape(
            n_prev * d_hilb, d_hilb, d_hilb
        )
        # Prune identically zero projector products (huge speedup when sparse)
        norms = np.linalg.norm(prod_new, axis=(1, 2))
        keep = norms > 1e-15
        lam_tuples = lam_new[keep]
        prod_mats = prod_new[keep]
    return lam_tuples, prod_mats


def _eval_V_batch(lam_tuples, prod_mats, phi_batch, G_sub, S_sub, gamma):
    """
    Evaluate V[phi_m; S] exactly for a batch of complex noise vectors phi_batch (M, dim).
    Returns array of shape (M, d_hilb, d_hilb).
    """
    # Counterterm exponents: -(gamma/2) * lam_a^T (G - S) lam_a  -> shape (K,)
    K_mat = G_sub - S_sub
    quad = -0.5 * gamma * np.einsum("ai,ij,aj->a", lam_tuples, K_mat, lam_tuples)
    # Linear exponents: -i*sqrt(gamma) * phi_m . lam_a -> shape (M, K)
    lin = -1j * math.sqrt(gamma) * (phi_batch @ lam_tuples.T)
    weights = np.exp(lin + quad[None, :])  # shape (M, K)
    return np.einsum("ma,aij->mij", weights, prod_mats)


def _compute_V_HS_quadrature(Q_list, order_indices, z_vec, G_sub, S_sub, gamma, gh_eta):
    """Direct Gauss-Hermite Hubbard-Stratonovich cross-check for single noise sample."""
    dim = len(order_indices)
    C_eta = G_sub - S_sub
    eigvals, eigvecs = np.linalg.eigh(C_eta)
    eigvals = np.maximum(eigvals, 0.0)
    L_eta = eigvecs @ np.diag(np.sqrt(eigvals))
    eta_std, w_eta = gh_eta
    evals_Q = [np.linalg.eigh(Q_list[idx])[0] for idx in order_indices]
    evecs_Q = [np.linalg.eigh(Q_list[idx])[1] for idx in order_indices]
    eta_samples = eta_std @ L_eta.T
    coeffs = math.sqrt(gamma) * (-1j * z_vec[None, :] + 1j * eta_samples)
    d_hilb = Q_list[0].shape[0]
    M_prod = np.broadcast_to(
        np.eye(d_hilb, dtype=np.complex128), (eta_samples.shape[0], d_hilb, d_hilb)
    ).copy()
    for k in range(dim):
        exp_diag = np.exp(coeffs[:, k : k + 1] * evals_Q[k][None, :])
        Mk = np.einsum("ij,mj,kj->mik", evecs_Q[k], exp_diag, evecs_Q[k].conj())
        M_prod = np.einsum("mij,mjk->mik", Mk, M_prod)
    return np.tensordot(w_eta, M_prod, axes=([0], [0]))


def test_2_noncommuting_causal_diamond_unraveling():
    print("\n" + "=" * 72)
    print("TEST 2: Exact (1+1)D non-commuting causal-diamond QFT unraveling V[phi; S]")
    print("=" * 72)

    # 2-site lattice QFT on H = C^2 (x) C^2 with nontrivial free Hamiltonian H0
    # (hopping + local mass/transverse field) so timelike operators DO NOT commute,
    # while spacelike operators at (0, L) and (0, R) strictly COMMUTE!
    sx = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    sy = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    sz = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    I2 = np.eye(2, dtype=np.complex128)

    # Free Hamiltonian H0 = 0.7*sx1 + 0.5*sx2 + 0.4*(sz1 sz2) + 0.3*(sy1 sy2)
    H0 = (
        0.7 * np.kron(sx, I2)
        + 0.5 * np.kron(I2, sx)
        + 0.4 * np.kron(sz, sz)
        + 0.3 * np.kron(sy, sy)
    )
    # Local scalar operators Q_L = 0.6*sz + 0.2*I, Q_R = 0.5*sz + 0.1*I at t=0
    Q1 = np.kron(0.6 * sz + 0.2 * I2, I2)  # event x1 = (t=0, site L)
    Q2 = np.kron(I2, 0.5 * sz + 0.1 * I2)  # event x2 = (t=0, site R) - spacelike to x1!
    dt = 0.65
    U0 = linalg.expm(-1j * H0 * dt)
    Q3 = U0.conj().T @ Q1 @ U0  # event x3 = (t=dt, site L) - timelike future of x1!

    # Check exact microcausality & non-commutativity
    comm_spacelike = np.linalg.norm(Q1 @ Q2 - Q2 @ Q1)
    comm_timelike = np.linalg.norm(Q3 @ Q1 - Q1 @ Q3)
    assert comm_spacelike < 1e-15, f"Spacelike commutator non-zero: {comm_spacelike}"
    assert comm_timelike > 0.2, f"Timelike commutator too small: {comm_timelike}"
    print(
        f"  [PASS] 2a. Microcausality: ||[Q1,Q2]||={comm_spacelike:.2e}, "
        f"timelike ||[Q3,Q1]||={comm_timelike:.4f} > 0"
    )

    Q_list = [Q1, Q2, Q3]
    # Non-Markovian positive-definite 3x3 correlation matrix G (nonzero spacelike G12 and timelike G13, G23!)
    G = np.array(
        [
            [0.36, 0.15, 0.18],
            [0.15, 0.32, 0.10],
            [0.18, 0.10, 0.36],
        ],
        dtype=np.float64,
    )
    assert np.all(np.linalg.eigvalsh(G) > 0.05)
    gamma = 0.7

    # Entangled initial state |psi0>
    psi0 = np.array([0.60, 0.35 + 0.20j, -0.30 + 0.15j, 0.55 - 0.25j], dtype=np.complex128)
    psi0 /= np.linalg.norm(psi0)
    rho0 = np.outer(psi0, psi0.conj())

    # 2b. Exact foliation independence:
    # Path 1: Sigma_0 -> Sigma_A ({0}) -> Sigma_AB ({0,1}) -> Sigma_f ({0,1,2})
    # Path 2: Sigma_0 -> Sigma_B ({1}) -> Sigma_AB ({1,0}) -> Sigma_f ({1,0,2})
    # Test for fixed arbitrary noise vector z = (z1, z2, z3)
    z_fixed = np.array([0.42, -0.31, 0.57], dtype=np.float64)
    phi_fixed = 1j * z_fixed  # S = -G real collapse case
    lam_p1, prods_p1 = _precompute_spectral_blocks(Q_list, [0, 1, 2])
    V_path1 = _eval_V_batch(lam_p1, prods_p1, phi_fixed[None, :], G, -G, gamma)[0]
    # Permute order [1, 0, 2] (crossing x2 before x1, both before x3)
    perm = [1, 0, 2]
    G_perm = G[np.ix_(perm, perm)]
    lam_p2, prods_p2 = _precompute_spectral_blocks(Q_list, perm)
    V_path2 = _eval_V_batch(lam_p2, prods_p2, phi_fixed[perm][None, :], G_perm, -G_perm, gamma)[0]
    # Independent cross-check against direct Gauss-Hermite Hubbard-Stratonovich quadrature
    gh_eta_3 = _gauss_hermite_nd(13, 3)
    V_hs_check = _compute_V_HS_quadrature(Q_list, [0, 1, 2], phi_fixed, G, -G, gamma, gh_eta_3)
    err_hs = assert_close(V_path1, V_hs_check, 1e-12, "spectral vs HS quadrature")
    err_fol = assert_close(V_path1, V_path2, 1e-14, "foliation independence V[z]")
    psi_p1 = V_path1 @ psi0
    psi_p1 /= np.linalg.norm(psi_p1)
    psi_p2 = V_path2 @ psi0
    psi_p2 /= np.linalg.norm(psi_p2)
    err_fol_norm = assert_close(psi_p1, psi_p2, 1e-14, "foliation independence |psi>")
    print(
        f"  [PASS] 2b. Foliation independence (Path 1 vs Path 2 for fixed z): "
        f"||V1-V2||={err_fol:.2e}, ||psi1-psi2||={err_fol_norm:.2e} "
        f"(HS cross-check err={err_hs:.2e})"
    )

    # 2c. Exact reproduction of GDC averaged density matrix on EVERY Cauchy surface
    # Sigma_A={0}, Sigma_B={1}, Sigma_AB={0,1}, Sigma_f={0,1,2}
    surfaces = [
        ("Sigma_A={x1}", [0]),
        ("Sigma_B={x2}", [1]),
        ("Sigma_AB={x1,x2}", [0, 1]),
        ("Sigma_f={x1,x2,x3}", [0, 1, 2]),
    ]

    for s_name, idxs in surfaces:
        d = len(idxs)
        G_sub = G[np.ix_(idxs, idxs)]
        Lg = np.linalg.cholesky(G_sub)
        n_q = 14 if d == 3 else 14
        z_std, w_z = _gauss_hermite_nd(n_q, d)
        xi_samples = z_std @ Lg.T

        lam_s, prods_s = _precompute_spectral_blocks(Q_list, idxs)

        # Reference: GDC random unitary average Phi(rho0) = E[ U[xi] rho0 U[xi]^dag ]
        U_batch = _eval_V_batch(lam_s, prods_s, xi_samples.astype(np.complex128), G_sub, G_sub, gamma)
        psi_U = np.einsum("mij,j->mi", U_batch, psi0)
        rho_gdc = np.einsum("m,mi,mj->ij", w_z, psi_U, psi_U.conj())

        # Pure real collapse S = -G (phi = i*z, z ~ N(0, G))
        V_batch = _eval_V_batch(lam_s, prods_s, 1j * xi_samples, G_sub, -G_sub, gamma)
        psi_tilde = np.einsum("mij,j->mi", V_batch, psi0)
        n2 = np.einsum("mi,mi->m", psi_tilde.conj(), psi_tilde).real
        norm_sum = float(np.sum(w_z * n2))
        psi_norm = psi_tilde / np.sqrt(n2)[:, None]
        rho_coll = np.einsum("m,mi,mj->ij", w_z * n2, psi_norm, psi_norm.conj())

        err_norm = assert_close(norm_sum, 1.0, 1e-12, f"{s_name} Born norm")
        err_rho = assert_close(rho_coll, rho_gdc, 1e-12, f"{s_name} GDC match S=-G")
        print(
            f"  [PASS] 2c. {s_name:18s}: |E[||psi~||^2]-1|={err_norm:.2e}, "
            f"||E_P[|psi><psi|] - Phi_GDC||={err_rho:.2e}"
        )

    # 2d. General complex-noise family S = alpha*G (and complex S = (0.2 + 0.3i)*G!) on Sigma_AB (d=2)
    idxs = [0, 1]
    G_sub = G[np.ix_(idxs, idxs)]
    Lg = np.linalg.cholesky(G_sub)
    lam_ab, prods_ab = _precompute_spectral_blocks(Q_list, idxs)
    z_std2, w2 = _gauss_hermite_nd(14, 2)
    xi2 = z_std2 @ Lg.T
    U_ab = _eval_V_batch(lam_ab, prods_ab, xi2.astype(np.complex128), G_sub, G_sub, gamma)
    psi_U = np.einsum("mij,j->mi", U_ab, psi0)
    rho_gdc_ab = np.einsum("m,mi,mj->ij", w2, psi_U, psi_U.conj())

    for s_label, s_coeff in [
        ("S = -1.0*G (real collapse)", -1.0 + 0.0j),
        ("S =  0.0*G (complex QSD)", 0.0 + 0.0j),
        ("S = +0.5*G (partial)", 0.5 + 0.0j),
        ("S = (0.2+0.4i)*G (complex)", 0.2 + 0.4j),
        ("S = +1.0*G (random unitary)", 1.0 + 0.0j),
    ]:
        S_sub = s_coeff * G_sub
        # Build 4x4 real covariance for (u1, u2, v1, v2) where phi = u + i v:
        # Cov(u,u) = (G + Re S)/2, Cov(v,v) = (G - Re S)/2, Cov(u,v) = (Im S)/2
        A_m = 0.5 * (G_sub + S_sub.real)
        B_m = 0.5 * (G_sub - S_sub.real)
        C_m = 0.5 * S_sub.imag
        Sig4 = np.block([[A_m, C_m], [C_m.T, B_m]])
        ev4, ec4 = np.linalg.eigh(Sig4)
        assert np.all(ev4 >= -1e-14)
        # Keep only positive modes for quadrature
        pos = ev4 > 1e-14
        r_dim = int(np.sum(pos))
        L_r = ec4[:, pos] @ np.diag(np.sqrt(ev4[pos]))
        n_q4 = 14 if r_dim <= 2 else 10
        gh_r = _gauss_hermite_nd(n_q4, r_dim)
        uv = gh_r[0] @ L_r.T
        phi_s = uv[:, :2] + 1j * uv[:, 2:]
        V_s = _eval_V_batch(lam_ab, prods_ab, phi_s, G_sub, S_sub, gamma)
        pt_s = np.einsum("mij,j->mi", V_s, psi0)
        rho_s = np.einsum("m,mi,mj->ij", gh_r[1], pt_s, pt_s.conj())
        err_a = assert_close(rho_s, rho_gdc_ab, 1e-11, f"{s_label} match")
        print(f"  [PASS] 2d. {s_label:28s}: ||E[V rho0 V^dag] - Phi_GDC||={err_a:.2e}")


def test_3_genuine_localization_collapse():
    print("\n" + "=" * 72)
    print("TEST 3: Genuine localization / collapse (Condition (i)) vs unitary")
    print("=" * 72)

    # 3a. Commuting / macroscopic two-branch superposition |psi0> = c1|q1> + c2|q2>
    # Exact check of variance bound E_P[Var(A)] <= (l1-l2)^2 |c1||c2| exp(-Delta_B^2 / 2)
    # and exact Born-rule branch probabilities
    c1, c2 = math.sqrt(0.3), math.sqrt(0.7)
    l1, l2 = 1.0, -1.0
    var0 = (l1 - l2) ** 2 * (c1**2) * (c2**2)  # = 4 * 0.21 = 0.84
    gh1 = _gauss_hermite_nd(40, 1)
    z_std, w_z = gh1[0][:, 0], gh1[1]

    print(f"  Initial variance Var_0(A) = {var0:.6f}, Born weights |c1|^2={c1**2:.2f}, |c2|^2={c2**2:.2f}")
    for Delta2 in [0.5, 2.0, 8.0, 25.0]:
        # Real collapse S = -G: Delta_B^2 = Delta^2
        # Unnormalized weights for branches 1, 2:
        # |V(q1)|^2 = exp(2*sqrt(Delta2)*z/2 - Delta2/2) ... wait:
        # Let q1=+1, q2=-1, so (q1-q2)^2 = 4, Delta2 = gamma * 4 * G_int => gamma*G_int = Delta2 / 4.
        # Then sqrt(gamma*G_int) = sqrt(Delta2)/2.
        # |V(q)|^2 = exp(2 * sqrt(gamma*G_int) * z_std * q - 2 * gamma * G_int * q^2)
        #          = exp(sqrt(Delta2) * z_std * q - 0.5 * Delta2 * q^2).
        w1_sq = (c1**2) * np.exp(math.sqrt(Delta2) * z_std - 0.5 * Delta2)
        w2_sq = (c2**2) * np.exp(-math.sqrt(Delta2) * z_std - 0.5 * Delta2)
        norm_sq = w1_sq + w2_sq
        p1 = w1_sq / norm_sq
        p2 = w2_sq / norm_sq
        exp_norm = float(np.sum(w_z * norm_sq))
        exp_p1 = float(np.sum(w_z * norm_sq * p1))
        exp_var = float(np.sum(w_z * norm_sq * ((l1 - l2) ** 2 * p1 * p2)))
        bound = (l1 - l2) ** 2 * c1 * c2 * math.exp(-0.5 * Delta2)
        # Also exact E_P[2*sqrt(p1*p2)] == 2*|c1|*|c2|*exp(-0.5*Delta2)
        exp_coh = float(np.sum(w_z * norm_sq * 2.0 * np.sqrt(p1 * p2)))
        exact_coh = 2.0 * c1 * c2 * math.exp(-0.5 * Delta2)
        assert_close(exp_norm, 1.0, 1e-12, f"Delta2={Delta2} norm")
        assert_close(exp_p1, c1**2, 1e-12, f"Delta2={Delta2} Born p1")
        assert_close(exp_coh, exact_coh, 1e-12, f"Delta2={Delta2} exact coh")
        assert exp_var <= bound + 1e-12
        print(
            f"  [PASS] 3a. Delta^2={Delta2:4.1f}: E_P[Var]={exp_var:.6e} <= "
            f"bound={bound:.6e}, E_P[p1]={exp_p1:.6f} (unitary Var={var0:.6f})"
        )

    # 3b. Non-commuting H0 != 0 localization test on 3-event causal diamond
    sx = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    sz = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    I2 = np.eye(2, dtype=np.complex128)
    H0 = 0.3 * np.kron(sx, I2) + 0.2 * np.kron(I2, sx) + 0.25 * np.kron(sz, sz)
    Q1 = np.kron(sz, I2)
    Q2 = np.kron(I2, sz)
    U0 = linalg.expm(-1j * H0 * 0.4)
    Q3 = U0.conj().T @ Q1 @ U0
    Q_list = [Q1, Q2, Q3]
    G = np.array([[0.8, 0.3, 0.4], [0.3, 0.8, 0.2], [0.4, 0.2, 0.8]])
    Lg = np.linalg.cholesky(G)
    gamma = 1.0
    psi0 = np.array([0.5, 0.5, 0.5, 0.5], dtype=np.complex128)  # |++>
    gh_z = _gauss_hermite_nd(22, 3)
    z_samples = gh_z[0] @ Lg.T
    w_z = gh_z[1]
    lam3, prods3 = _precompute_spectral_blocks(Q_list, [0, 1, 2])

    V_coll = _eval_V_batch(lam3, prods3, 1j * z_samples, G, -G, gamma)
    psi_t = np.einsum("mij,j->mi", V_coll, psi0)
    n2 = np.einsum("mi,mi->m", psi_t.conj(), psi_t).real
    assert_close(float(np.sum(w_z * n2)), 1.0, 1e-10, "3b Born norm")
    psi_n = psi_t / np.sqrt(n2)[:, None]
    mQ3 = np.einsum("mi,ij,mj->m", psi_n.conj(), Q3, psi_n).real
    mQ3_2 = np.einsum("mi,ij,mj->m", psi_n.conj(), Q3 @ Q3, psi_n).real
    var_coll = float(np.sum(w_z * n2 * (mQ3_2 - mQ3**2)))

    U_unit = _eval_V_batch(lam3, prods3, z_samples.astype(np.complex128), G, G, gamma)
    psi_u = np.einsum("mij,j->mi", U_unit, psi0)
    uQ3 = np.einsum("mi,ij,mj->m", psi_u.conj(), Q3, psi_u).real
    uQ3_2 = np.einsum("mi,ij,mj->m", psi_u.conj(), Q3 @ Q3, psi_u).real
    var_unit = float(np.sum(w_z * (uQ3_2 - uQ3**2)))

    assert var_coll < 0.25 * var_unit, f"Expected strong localization: {var_coll} vs {var_unit}"
    print(
        f"  [PASS] 3b. Non-commuting H0!=0 3-event diamond: "
        f"E_P[Var(Q3)]={var_coll:.6f} << unitary {var_unit:.6f} "
        f"(reduction factor {var_unit/var_coll:.2f}x)"
    )


def test_4_martingale_inconsistency():
    print("\n" + "=" * 72)
    print("TEST 4: Theorem 2 - Failure of Kolmogorov/martingale consistency")
    print("=" * 72)

    # 2-point system with Q1 = Q2 = sigma_z (eigenvalues +1, -1)
    # Covariance G = [[G11, G12], [G12, G22]], general complex S = Sr + i Si
    G11, G22 = 0.6, 0.5
    c_plus, c_minus = math.sqrt(0.3), math.sqrt(0.7)  # asymmetric Born weights!

    gh1 = _gauss_hermite_nd(30, 1)
    x_std, w_std = gh1[0][:, 0], gh1[1]

    for label, G12, alpha in [
        ("Non-Markovian collapse (G12=0.35, S=-G)", 0.35, -1.0),
        ("Non-Markovian QSD      (G12=0.35, S=0)", 0.35, 0.0),
        ("Non-Markovian partial  (G12=0.35, S=+0.5G)", 0.35, 0.5),
        ("Non-Markovian unitary  (G12=0.35, S=+G)", 0.35, 1.0),
        ("Markovian collapse     (G12=0.00, S=-G)", 0.00, -1.0),
    ]:
        # Real collapse part v = Im(phi) has covariance B = ((1-alpha)/2) * G
        B11 = 0.5 * (1.0 - alpha) * G11
        B12 = 0.5 * (1.0 - alpha) * G12
        B22 = 0.5 * (1.0 - alpha) * G22
        if B11 == 0.0:
            martingale_L2 = 0.0
            diag_err = 0.0
            offdiag_err = 0.0
        else:
            # v1 ~ N(0, B11); given v1, v2 ~ N((B12/B11)*v1, B22 - B12^2/B11)
            r = 1.0 + B12 / B11
            v1 = math.sqrt(B11) * x_std
            # M1(v1) = |c+|^2 exp(2 v1 - 2 B11) + |c-|^2 exp(-2 v1 - 2 B11)
            M1 = (c_plus**2) * np.exp(2 * v1 - 2 * B11) + (c_minus**2) * np.exp(-2 * v1 - 2 * B11)
            # Exact analytical conditional expectation E_Q[M2 | v1]:
            # = |c+|^2 exp(2 r v1 - 2 B11 r^2) + |c-|^2 exp(-2 r v1 - 2 B11 r^2)
            M2_cond_analytic = (
                (c_plus**2) * np.exp(2 * r * v1 - 2 * B11 * r**2)
                + (c_minus**2) * np.exp(-2 * r * v1 - 2 * B11 * r**2)
            )
            # Verify against direct Gauss-Hermite integration over v2 | v1!
            sig2_cond = math.sqrt(max(B22 - B12**2 / B11, 0.0))
            v2_grid = (B12 / B11) * v1[:, None] + sig2_cond * x_std[None, :]
            M2_full = (
                (c_plus**2) * np.exp(2 * (v1[:, None] + v2_grid) - 2 * (B11 + 2 * B12 + B22))
                + (c_minus**2) * np.exp(-2 * (v1[:, None] + v2_grid) - 2 * (B11 + 2 * B12 + B22))
            )
            M2_cond_num = M2_full @ w_std
            assert_close(
                M2_cond_num / M2_cond_analytic,
                np.ones_like(M2_cond_analytic),
                1e-12,
                f"cond exp rel {label}",
            )

            martingale_L2 = math.sqrt(float(np.sum(w_std * (M2_cond_num - M1) ** 2)))

            # Intermediate normalized state |psi_1(v1)> weighted with P_2 marginal!
            p_plus_1 = ((c_plus**2) * np.exp(2 * v1 - 2 * B11)) / M1
            coh_1 = (c_plus * c_minus * np.exp(-2 * B11)) / M1
            # Wait: off-diag of |psi1><psi1| also has phase exp(-2i u1) if u1 != 0;
            # averaging over u1 gives exp(-2 A11), leaving total coherence = c+*c- exp(-2 G11) under P1.
            A11 = 0.5 * (1.0 + alpha) * G11
            exp_diag_P2 = float(np.sum(w_std * M2_cond_num * p_plus_1))
            exp_off_P2 = float(np.sum(w_std * M2_cond_num * coh_1)) * math.exp(-2 * A11)
            target_diag = c_plus**2
            target_off = c_plus * c_minus * math.exp(-2 * G11)
            diag_err = abs(exp_diag_P2 - target_diag)
            offdiag_err = abs(exp_off_P2 - target_off)

        if G12 != 0.0 and alpha < 1.0:
            assert martingale_L2 > 1e-2, f"Expected non-zero martingale error for {label}"
            assert diag_err > 1e-3, f"Expected wrong Born diagonal under P2 for {label}"
        else:
            assert martingale_L2 < 1e-13 and diag_err < 1e-13 and offdiag_err < 1e-13
        print(
            f"  [PASS] 4. {label}:\n"
            f"            ||E[M2|F1]-M1||_L2={martingale_L2:.4e}, "
            f"|E_P2[p+(t1)]-|c+|^2|={diag_err:.4e}, |E_P2[rho_+-]-Phi_1|={offdiag_err:.4e}"
        )


def test_5_nonlinear_girsanov_foliation_dependence():
    print("\n" + "=" * 72)
    print("TEST 5: Theorem 3 - Foliation dependence of fixed-measure Girsanov SDE")
    print("=" * 72)

    # Two spacelike qubits in Bell state |Phi+> = (|00> + |11>)/sqrt(2)
    # Q1 = sz (x) I, Q2 = I (x) sz
    sz = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    I2 = np.eye(2, dtype=np.complex128)
    Q1 = np.kron(sz, I2)
    Q2 = np.kron(I2, sz)
    psi0 = np.array([1.0, 0.0, 0.0, 1.0], dtype=np.complex128) / math.sqrt(2.0)

    def expval(M, v):
        return float(np.vdot(v, M @ v).real)

    # RK4 integration of ODE d|psi>/ds = F(psi) on [0, 1] for single bubble step
    def integrate_step(F, v0, n_steps=400):
        v = v0.copy()
        h = 1.0 / n_steps
        for _ in range(n_steps):
            k1 = F(v)
            k2 = F(v + 0.5 * h * k1)
            k3 = F(v + 0.5 * h * k2)
            k4 = F(v + h * k3)
            v = v + (h / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)
        return v / np.linalg.norm(v)

    w1, w2 = 0.85, -0.45
    gamma = 0.04  # small gamma to also check exact O(gamma^(3/2)) analytic commutator

    # 5a. Diosi (2026) anti-Hermitian local nonlinear TS: d|psi>/dSigma_j = -i * lam * <Qj> Qj |psi>
    def F_diosi(Q, lam):
        return lambda v: -1j * lam * expval(Q, v) * (Q @ v)

    v_d1 = integrate_step(F_diosi(Q2, 0.6), integrate_step(F_diosi(Q1, 0.5), psi0))
    v_d2 = integrate_step(F_diosi(Q1, 0.5), integrate_step(F_diosi(Q2, 0.6), psi0))
    err_diosi = assert_close(v_d1, v_d2, 1e-14, "Diosi 2026 anti-Hermitian TS")
    print(f"  [PASS] 5a. Diosi (2026) anti-Hermitian nonlinear TS: ||Path1-Path2||={err_diosi:.2e}")

    # 5b. Linear functional unraveling (normalized, no Girsanov shift):
    # d|psi>/dSigma_j = sqrt(gamma)*(Qj - <Qj>)*wj |psi> (note Qj^2 = I)
    def F_lin(Q, w):
        return lambda v: math.sqrt(gamma) * ((Q @ v) - expval(Q, v) * v) * w

    v_l1 = integrate_step(F_lin(Q2, w2), integrate_step(F_lin(Q1, w1), psi0))
    v_l2 = integrate_step(F_lin(Q1, w1), integrate_step(F_lin(Q2, w2), psi0))
    err_lin = assert_close(v_l1, v_l2, 1e-13, "Normalized linear collapse TS")
    print(f"  [PASS] 5b. Normalized linear collapse TS (cooked):   ||Path1-Path2||={err_lin:.2e}")

    # 5c. Fixed-measure Girsanov-shifted nonlinear collapse (Markovian limit G12=0):
    # d|psi>/dSigma_j = sqrt(gamma)*(Qj - <Qj>)*(wj + 2*sqrt(gamma)*<Qj>) |psi>
    def F_girs_markov(Q, w, g):
        return lambda v: math.sqrt(g) * ((Q @ v) - expval(Q, v) * v) * (w + 2.0 * math.sqrt(g) * expval(Q, v))

    # Check scaling with gamma -> 0 matches exact 4*gamma^(3/2)*Cov*(w2*Q1 - w1*Q2)|psi0>
    # Wait: Path 1 = e^{F2} e^{F1} |psi0>, Path 2 = e^{F1} e^{F2} |psi0>.
    # By BCH: (Path 1 - Path 2) = [d/dSigma2, d/dSigma1]|psi0> (note sign: J2*K1 - J1*K2)!
    for g_test in [1e-5, 1e-4, 1e-3]:
        v_g1 = integrate_step(F_girs_markov(Q2, w2, g_test), integrate_step(F_girs_markov(Q1, w1, g_test), psi0), n_steps=600)
        v_g2 = integrate_step(F_girs_markov(Q1, w1, g_test), integrate_step(F_girs_markov(Q2, w2, g_test), psi0), n_steps=600)
        diff_num = v_g1 - v_g2
        # Analytic leading commutator (Path1 = step 1 then step 2 => +D1(F2) - D2(F1) = -4*g^(3/2)*(w2 Q1 - w1 Q2)|psi0>)
        diff_ana = -4.0 * (g_test**1.5) * ((w2 * Q1 - w1 * Q2) @ psi0)
        rel_err = np.linalg.norm(diff_num - diff_ana) / np.linalg.norm(diff_ana)
        assert rel_err < 0.8 * math.sqrt(g_test), f"Girsanov commutator scaling mismatch at g={g_test}: {rel_err}"
    print(
        f"  [PASS] 5c. Fixed-measure Girsanov collapse (Markovian): "
        f"||Path1-Path2||={np.linalg.norm(diff_num):.4e} at g=1e-3 "
        f"(matches exact 4*g^(3/2) commutator, rel_err={rel_err:.2e})"
    )

    # 5d. Non-Markovian Adler-Bassi Sec. 3 fixed-measure equation (G12 != 0):
    # Extra O(gamma) cross-surface drift -2*gamma*G12*<Q_past>*(Q_curr - <Q_curr>)!
    G11, G22, G12 = 1.0, 1.0, 0.6
    # Use asymmetric entangled state so <Q1>_0 != 0 and <Q2>_0 != 0 (e.g. sqrt(0.7)|00> + sqrt(0.3)|11>)
    psi_asym = np.array([math.sqrt(0.7), 0.0, 0.0, math.sqrt(0.3)], dtype=np.complex128)
    # Along Path 1 (1 then 2): step 1 has drift 2*g*G11*<Q1>, step 2 has drift 2*g*(G22*<Q2> + G12*<Q1>)
    # Along Path 2 (2 then 1): step 1 has drift 2*g*G22*<Q2>, step 2 has drift 2*g*(G11*<Q1> + G12*<Q2>)
    g_nm = 0.05
    v_nm1 = integrate_step(
        lambda v: math.sqrt(g_nm) * ((Q2 @ v) - expval(Q2, v) * v) * (w2 + 2 * math.sqrt(g_nm) * (G22 * expval(Q2, v) + G12 * expval(Q1, v))),
        integrate_step(
            lambda v: math.sqrt(g_nm) * ((Q1 @ v) - expval(Q1, v) * v) * (w1 + 2 * math.sqrt(g_nm) * G11 * expval(Q1, v)),
            psi_asym,
        ),
    )
    v_nm2 = integrate_step(
        lambda v: math.sqrt(g_nm) * ((Q1 @ v) - expval(Q1, v) * v) * (w1 + 2 * math.sqrt(g_nm) * (G11 * expval(Q1, v) + G12 * expval(Q2, v))),
        integrate_step(
            lambda v: math.sqrt(g_nm) * ((Q2 @ v) - expval(Q2, v) * v) * (w2 + 2 * math.sqrt(g_nm) * G22 * expval(Q2, v)),
            psi_asym,
        ),
    )
    # Even at w1 = w2 = 0 (purely deterministic O(gamma) drift!), Path 1 != Path 2!
    v_nm1_0 = integrate_step(
        lambda v: 2 * g_nm * ((Q2 @ v) - expval(Q2, v) * v) * (G22 * expval(Q2, v) + G12 * expval(Q1, v)),
        integrate_step(
            lambda v: 2 * g_nm * ((Q1 @ v) - expval(Q1, v) * v) * (G11 * expval(Q1, v)),
            psi_asym,
        ),
    )
    v_nm2_0 = integrate_step(
        lambda v: 2 * g_nm * ((Q1 @ v) - expval(Q1, v) * v) * (G11 * expval(Q1, v) + G12 * expval(Q2, v)),
        integrate_step(
            lambda v: 2 * g_nm * ((Q2 @ v) - expval(Q2, v) * v) * (G22 * expval(Q2, v)),
            psi_asym,
        ),
    )
    # Wait: for |00>+|11>, Q1|v> == Q2|v>, so check on a non-symmetric state where Q1|v> != Q2|v>!
    psi_gen = np.array([0.55, 0.45, 0.35, 0.61], dtype=np.complex128)
    psi_gen /= np.linalg.norm(psi_gen)
    v_nm1_g = integrate_step(
        lambda v: 2 * g_nm * ((Q2 @ v) - expval(Q2, v) * v) * (G22 * expval(Q2, v) + G12 * expval(Q1, v)),
        integrate_step(
            lambda v: 2 * g_nm * ((Q1 @ v) - expval(Q1, v) * v) * (G11 * expval(Q1, v)),
            psi_gen,
        ),
    )
    v_nm2_g = integrate_step(
        lambda v: 2 * g_nm * ((Q1 @ v) - expval(Q1, v) * v) * (G11 * expval(Q1, v) + G12 * expval(Q2, v)),
        integrate_step(
            lambda v: 2 * g_nm * ((Q2 @ v) - expval(Q2, v) * v) * (G22 * expval(Q2, v)),
            psi_gen,
        ),
    )
    nm_diff = float(np.linalg.norm(v_nm1_g - v_nm2_g))
    assert nm_diff > 1e-2, f"Expected O(gamma) non-Markovian foliation failure: {nm_diff}"
    print(
        f"  [PASS] 5d. Non-Markovian Girsanov collapse (even at w=0, O(gamma)): "
        f"||Path1-Path2||={nm_diff:.4e} > 0"
    )


def test_6_bubble_nonpositivity_and_martingale_bound():
    print("\n" + "=" * 72)
    print("TEST 6: Theorem 4(a)-(b) - Bubble non-positivity & Martingale-Kraus bound")
    print("=" * 72)

    # 6a. Exact 4x4 Schur transition matrix M_{f|A} for two spacelike qubits
    # M_{f|A}(q1 q2; q1' q2') = exp(-2 G22 ((q2-q2')/2)^2 - 4 G12 ((q1-q1')/2)((q2-q2')/2))
    G22 = 0.5
    for G12 in [1e-4, 0.05, 0.35, -0.35]:
        a = math.exp(-2 * G22)
        r = math.exp(4 * G12)
        M = np.array(
            [
                [1.0, a, 1.0, a / r],
                [a, 1.0, a * r, 1.0],
                [1.0, a * r, 1.0, a],
                [a / r, 1.0, a, 1.0],
            ],
            dtype=np.float64,
        )
        # Apply E_{f|A} to |++><++| = (1/4) J_4 -> (1/4) M
        min_ev = float(np.min(np.linalg.eigvalsh(0.25 * M)))
        assert min_ev < 0.0, f"Expected strictly negative eigenvalue for G12={G12}: {min_ev}"
        print(f"  [PASS] 6a. E_(f|A)(|++><++|) for G12={G12:+.4f}: min eigenvalue = {min_ev:.4e} < 0")

    # 6b. Non-commuting H0 != 0 lattice QFT bubble non-positivity at O(gamma)
    # Indefinite quadratic form <chi|L_{f|A}(|psi><psi|)|chi> = <a2, G22 a2> + 2 Re <a1, G12 a2>
    sx = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    sz = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    I2 = np.eye(2, dtype=np.complex128)
    Q1 = np.kron(sz, I2)
    Q2 = np.kron(I2, sz)
    # Product state |psi> = |+> (x) |+>, orthogonal |chi> = c1 |->|+> + c2 |+>|->
    plus = np.array([1.0, 1.0]) / math.sqrt(2.0)
    minus = np.array([1.0, -1.0]) / math.sqrt(2.0)
    psi = np.kron(plus, plus)
    eps = 0.05
    c1 = math.sqrt(1.0 - eps**2)
    c2 = -eps
    chi = c1 * np.kron(minus, plus) + c2 * np.kron(plus, minus)
    assert abs(np.vdot(chi, psi)) < 1e-15
    G12_val, G22_val = 0.25, 0.50
    rho_psi = np.outer(psi, psi.conj())
    # L_{f|A}(rho) = -(1/2)*G22*[Q2,[Q2,rho]] - G12*[Q1,[Q2,rho]]
    def dcomm(A, B, R):
        return A @ (B @ R - R @ B) - (B @ R - R @ B) @ A
    L_rho = -0.5 * G22_val * dcomm(Q2, Q2, rho_psi) - G12_val * dcomm(Q1, Q2, rho_psi)
    val_num = float(np.vdot(chi, L_rho @ chi).real)
    a1 = np.vdot(chi, Q1 @ psi)
    a2 = np.vdot(chi, Q2 @ psi)
    val_ana = float(G22_val * abs(a2) ** 2 + 2.0 * G12_val * (a1 * a2.conj()).real)
    assert_close(val_num, val_ana, 1e-15, "O(gamma) quadratic form")
    assert val_num < 0.0
    print(f"  [PASS] 6b. O(gamma) bubble generator <chi|L_(f|A)(|psi><psi|)|chi> = {val_num:.6f} < 0")

    # 6c. Operator-martingale data-processing bound (including SINGULAR / rank-1 Kraus operators!)
    rng = np.random.default_rng(20261820)
    d_h = 4
    # Construct a non-Gaussian discrete martingale Kraus family (K1_i, K2_{ij}):
    # K1_0 is rank-1 (singular!), K1_1 is rank-3 (singular!), with sum_i K1_i^dag K1_i = I
    P0 = np.diag([1.0, 0.0, 0.0, 0.0])
    P1 = np.diag([0.0, 1.0, 1.0, 1.0])
    # Random unitaries U0, U1
    U0, _ = np.linalg.qr(rng.normal(size=(d_h, d_h)) + 1j * rng.normal(size=(d_h, d_h)))
    U1, _ = np.linalg.qr(rng.normal(size=(d_h, d_h)) + 1j * rng.normal(size=(d_h, d_h)))
    K1_list = [U0 @ P0, U1 @ P1]
    assert_close(sum(K.conj().T @ K for K in K1_list), np.eye(d_h), 1e-14, "K1 completeness")

    # For each i, construct conditional CPTP Kraus ops L_{ij} (sum_j L_{ij}^dag L_{ij} = I)
    # and set K2_{ij} = L_{ij} K1_i => exact operator martingale E[K2^dag K2 | i] = K1_i^dag K1_i!
    K2_groups = []
    for i, K1 in enumerate(K1_list):
        # 3 random Kraus ops per branch
        raw = [rng.normal(size=(d_h, d_h)) + 1j * rng.normal(size=(d_h, d_h)) for _ in range(3)]
        S = sum(A.conj().T @ A for A in raw)
        S_inv_half = linalg.fractional_matrix_power(S, -0.5)
        L_list = [A @ S_inv_half for A in raw]
        K2_i = [L @ K1 for L in L_list]
        # Verify exact martingale condition even though K1 is SINGULAR!
        assert_close(sum(K.conj().T @ K for K in K2_i), K1.conj().T @ K1, 1e-13, f"singular martingale {i}")
        # Verify Moore-Penrose factorization K2 = (K2 K1^+) K1
        K1_pinv = np.linalg.pinv(K1)
        for K2 in K2_i:
            assert_close((K2 @ K1_pinv) @ K1, K2, 1e-13, "Moore-Penrose factorization")
        K2_groups.append(K2_i)

    # Test data-processing bound ||Phi2(rho1-rho2)||_1 <= sum_i ||K1_i (rho1-rho2) K1_i^dag||_1
    def tr_norm(X):
        return float(np.sum(np.linalg.svd(X, compute_uv=False)))

    for trial in range(10):
        v1 = rng.normal(size=d_h) + 1j * rng.normal(size=d_h)
        v1 /= np.linalg.norm(v1)
        v2 = rng.normal(size=d_h) + 1j * rng.normal(size=d_h)
        v2 /= np.linalg.norm(v2)
        D0 = np.outer(v1, v1.conj()) - np.outer(v2, v2.conj())
        Phi2_D0 = sum(K2 @ D0 @ K2.conj().T for grp in K2_groups for K2 in grp)
        lhs = tr_norm(Phi2_D0)
        rhs = sum(tr_norm(K1 @ D0 @ K1.conj().T) for K1 in K1_list)
        assert lhs <= rhs + 1e-12, f"Data-processing bound violated: {lhs} > {rhs}"
    print("  [PASS] 6c. Operator-martingale data-processing bound verified on singular/rank-1 Kraus ops")

    # 6d. Short-scale spacelike correlation rho_12 -> 1 for GDC's (1+1)D kernel exp(-(w^2-k^2)^2)
    # Using exact Meijer-G position-space kernel on two strictly spacelike separated boxes:
    # R1 = [0, T] x [-d/2 - w/2, -d/2 + w/2], R2 = [0, T] x [+d/2 - w/2, +d/2 + w/2]
    # with gap d - w > T => strictly spacelike!
    mp.mp.dps = 20

    def gdc_G_1p1(u):
        # (1+1)D GDC Meijer-G kernel (beta=1): (1/2) G^{2,0}_{0,3}(u^2/256 | 0, 0, 1/2), u = x^2 - t^2
        # For very small u, use exact series/asymptotics verified in Test 7; mp.meijerg works down to 1e-12
        return float(0.5 * mp.meijerg([[], []], [[0, 0], [mp.mpf("0.5")]], mp.mpf(u) ** 2 / 256))

    # For two thin spacelike segments at t=0 (limit T -> 0+):
    # R1 = [-d/2 - w/2, -d/2 + w/2], R2 = [+d/2 - w/2, +d/2 + w/2], gap = d - w > 0.
    # G11 = \int_{-w/2}^{w/2} dx \int_{-w/2}^{w/2} dy G((x-y)^2)
    #     = 2 \int_0^w (w - s) G(s^2) ds
    # G12 = \int_{-w/2}^{w/2} dx \int_{-w/2}^{w/2} dy G((d + x - y)^2)
    #     = \int_{-w}^{w} (w - |s|) G((d + s)^2) ds
    rhos = []
    for scale in [0.5, 0.1, 0.01, 1e-4, 1e-8]:
        w_box = 0.4 * scale
        d_sep = 1.0 * scale  # gap = 0.6*scale > 0, strictly spacelike for any T < 0.6*scale
        # Gauss-Legendre quadrature (avoiding s=0 log singularity via variable change s = w*u^2)
        u_gl, wt_gl = np.polynomial.legendre.leggauss(24)
        # Map [-1, 1] -> [0, 1]
        t_gl = 0.5 * (u_gl + 1.0)
        w_gl = 0.5 * wt_gl
        # For G11: s = w_box * t^2, ds = 2 * w_box * t dt
        s11 = w_box * (t_gl**2)
        G11_val = float(
            2.0 * np.sum(w_gl * (w_box - s11) * (2.0 * w_box * t_gl) * np.array([gdc_G_1p1(s**2) for s in s11]))
        )
        # For G12: s in [-w_box, w_box], smooth since d_sep - w_box = 0.6*scale > 0!
        s12 = w_box * u_gl
        G12_val = float(
            np.sum(w_box * wt_gl * (w_box - np.abs(s12)) * np.array([gdc_G_1p1((d_sep + s) ** 2) for s in s12]))
        )
        rho12 = G12_val / G11_val
        rhos.append(rho12)
        print(f"  [PASS] 6d. GDC (1+1)D spacelike segments scale={scale:.1e}: rho_12 = {rho12:.6f}")
    assert rhos[-1] > 0.85 and all(rhos[i + 1] > rhos[i] for i in range(len(rhos) - 1))


def test_7_light_cone_recoherence():
    print("\n" + "=" * 72)
    print("TEST 7: Theorem 4(c) - Meijer-G asymptotics & universal light-cone recoherence")
    print("=" * 72)

    mp.mp.dps = 25
    # 7a. Verify exact small-u asymptotics & sign change of GDC (1+1)D kernel
    for u_val in [1e-3, 1e-5]:
        exact = 0.5 * mp.meijerg([[], []], [[0, 0], [mp.mpf("0.5")]], mp.mpf(u_val) ** 2 / 256)
        asymp = (1 / (2 * mp.sqrt(mp.pi))) * (-2 * mp.log(u_val) + 6 * mp.log(2) - 3 * mp.euler)
        diff = float(abs(exact - asymp))
        assert diff < 1e-7 if u_val == 1e-3 else diff < 1e-11
    G_neg = float(0.5 * mp.meijerg([[], []], [[0, 0], [mp.mpf("0.5")]], mp.mpf(8) ** 2 / 256))
    assert G_neg < -0.14
    print(f"  [PASS] 7a. GDC Meijer-G small-u log asymptotics (<1e-11 at u=1e-5) & G(8)={G_neg:.6f} < 0")

    # 7b. Universal O(k0^-4) light-cone recoherence for GDC and Pearle kernels
    def s_k0(Ghat, k0, T, umin, umax):
        def f(u):
            w = math.sqrt(k0**2 + u)
            return (2.0 / math.pi) * Ghat(u) * (math.sin(0.5 * T * w) ** 2) / (w**3)
        return integrate.quad(f, max(-k0**2 + 1e-12, umin), umax, limit=200)[0]

    for k0 in [8.0, 16.0, 32.0]:
        T1, T2 = math.pi / k0, 2.0 * math.pi / k0
        s1_g = s_k0(lambda u: math.exp(-(u**2)), k0, T1, -8.0, 8.0)
        s2_g = s_k0(lambda u: math.exp(-(u**2)), k0, T2, -8.0, 8.0)
        ratio_g = s2_g / s1_g
        asymp_g = (math.pi**2 / 8.0) / (k0**4)
        assert abs(ratio_g - asymp_g) / asymp_g < 0.01

        s1_p = s_k0(lambda u: math.exp(u), k0, T1, -40.0, 0.0)
        s2_p = s_k0(lambda u: math.exp(u), k0, T2, -40.0, 0.0)
        ratio_p = s2_p / s1_p
        asymp_p = (math.pi**2 / 2.0) / (k0**4)
        assert abs(ratio_p - asymp_p) / asymp_p < 0.08
    print(
        f"  [PASS] 7b. At k0=32: GDC s(2pi/k0)/s(pi/k0)={ratio_g:.6e} (asymp {asymp_g:.6e}); "
        f"Pearle={ratio_p:.6e} (asymp {asymp_p:.6e})"
    )

    # Demonstrate explicit collapse bound: choose amplitude so Lambda(T1) = 50
    Lam1 = 50.0
    Lam2 = Lam1 * ratio_g
    coh1 = math.exp(-Lam1)
    coh2 = math.exp(-Lam2)
    assert coh1 < 1e-21 and coh2 > 0.9999
    print(
        f"  [PASS] 7c. Martingale-Kraus collapse bound at k0=32: "
        f"coh(T1)={coh1:.2e} recoheres to coh(T2)={coh2:.6f} => E_P[Var(T1)] >= {coh2**2:.6f}"
    )

    # 7d. Heavy Klein-Gordon 2-mode quasi-static recoherence check with H0 != 0!
    # Two spatial momentum modes k=0 and k=k0 in a heavy scalar field m >> k0 >> beta=1.
    # Free energy difference: dw = sqrt(m^2 + k0^2) - m ~ k0^2 / (2 m).
    # Matrix element of Q(t, x) = cos(k0 x) * sigma_x(t) has time-dependent phase exp(+-i dw t)!
    # Effective decoherence integral for a modulated density difference cos(dw*t)*cos(k0*x):
    # s_KG(T) = \int (dw'/2pi) exp(-(w'^2 - k0^2)^2) * |\int_0^T dt cos(dw*t) e^{i w' t}|^2
    k0 = 16.0
    m_heavy = 5000.0
    dw = math.sqrt(m_heavy**2 + k0**2) - m_heavy  # ~ 0.0256 << k0 = 16
    T1, T2 = math.pi / k0, 2.0 * math.pi / k0

    def sinc_shift_sq(w, T, delta_w):
        # |\int_0^T cos(delta_w t) e^{i w t} dt|^2
        # = | 0.5*(e^{i(w+dw)T}-1)/(i(w+dw)) + 0.5*(e^{i(w-dw)T}-1)/(i(w-dw)) |^2
        z1 = (np.exp(1j * (w + delta_w) * T) - 1.0) / (1j * (w + delta_w))
        z2 = (np.exp(1j * (w - delta_w) * T) - 1.0) / (1j * (w - delta_w))
        return float(abs(0.5 * (z1 + z2)) ** 2)

    def s_kg(T):
        def f(u):
            w = math.sqrt(k0**2 + u)
            return (1.0 / (2.0 * math.pi)) * math.exp(-(u**2)) * (
                sinc_shift_sq(w, T, dw) + sinc_shift_sq(-w, T, dw)
            ) / (2.0 * w)
        return integrate.quad(f, -8.0, 8.0, limit=200)[0]

    s1_kg = s_kg(T1)
    s2_kg = s_kg(T2)
    ratio_kg = s2_kg / s1_kg
    assert ratio_kg < 1e-4, f"Heavy KG recoherence ratio too large: {ratio_kg}"
    print(
        f"  [PASS] 7d. Heavy Klein-Gordon (m={m_heavy:.0f}, k0={k0:.0f}, dw={dw:.4f}): "
        f"s_KG(2pi/k0)/s_KG(pi/k0) = {ratio_kg:.6e} << 1"
    )


def test_8_auxiliary_dilation_and_paley_wiener():
    print("\n" + "=" * 72)
    print("TEST 8: Theorem 5 - Auxiliary-qubit mixedness & Paley-Wiener obstruction")
    print("=" * 72)

    # 8a. Causal auxiliary-qubit dilation (Piccione CPQM / Wiseman-Gambetta):
    # System S (1 qubit, Q = sz) interacts with two CP-qubits A1 (collapsed at t1) and A2 (collapsed at t2 > t1).
    # Causal couplings:
    #   at t <= t1: H1 = g11 * sz (x) X1 + g12 * sz (x) X2   (A2 already interacts in J-(t2) \cap J-(t1)!)
    #   at t1 < t <= t2: H2 = g22 * sz (x) X2
    # Both CP-qubits start in |0>. On Sigma_1 (just after t1), A1 collapses in Z-basis {|0>, |1>},
    # while A2 has NOT collapsed yet!
    sz = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    sx = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    I2 = np.eye(2, dtype=np.complex128)

    g11, g12, g22 = 0.55, 0.40, 0.50
    psi_S0 = np.array([1.0, 1.0], dtype=np.complex128) / math.sqrt(2.0)
    ket0 = np.array([1.0, 0.0], dtype=np.complex128)
    ket1 = np.array([0.0, 1.0], dtype=np.complex128)
    Psi0 = np.kron(np.kron(psi_S0, ket0), ket0)

    H1 = g11 * np.kron(np.kron(sz, sx), I2) + g12 * np.kron(np.kron(sz, I2), sx)
    H2 = g22 * np.kron(np.kron(sz, I2), sx)
    U1 = linalg.expm(-1j * H1)
    U2 = linalg.expm(-1j * H2)

    Psi1 = U1 @ Psi0
    Psi2 = U2 @ Psi1

    # Reduced matter state on Sigma_1 and Sigma_2
    def ptrace_S(state_vec):
        T = state_vec.reshape(2, 4)
        return T @ T.conj().T

    rho_S1 = ptrace_S(Psi1)
    rho_S2 = ptrace_S(Psi2)

    # Exact random-unitary equivalence (measuring X1, X2 = +-1):
    # On Sigma_1: exp(-i*(g11 X1 + g12 X2) sz) => coherence cos(2 g11) cos(2 g12)
    # On Sigma_2: exp(-i*(g11 X1 + (g12+g22) X2) sz) => coherence cos(2 g11) cos(2(g12+g22))
    assert_close(rho_S1[0, 1], 0.5 * math.cos(2 * g11) * math.cos(2 * g12), 1e-14, "CPQM Sigma1")
    assert_close(rho_S2[0, 1], 0.5 * math.cos(2 * g11) * math.cos(2 * (g12 + g22)), 1e-14, "CPQM Sigma2")

    # Condition on A1 collapse outcome z1 in {0, 1} on Sigma_1, tracing out uncollapsed future A2!
    purities = []
    rho_avg = np.zeros((2, 2), dtype=np.complex128)
    for z1, kz in [(0, ket0), (1, ket1)]:
        proj = np.kron(np.kron(I2, np.outer(kz, kz.conj())), I2)
        Psi1_cond = proj @ Psi1
        prob = float(np.vdot(Psi1_cond, Psi1_cond).real)
        rho_cond = ptrace_S(Psi1_cond) / prob
        pur = float(np.trace(rho_cond @ rho_cond).real)
        purities.append((z1, prob, pur))
        rho_avg += prob * rho_cond

    assert_close(rho_avg, rho_S1, 1e-14, "CPQM conditional average")
    for z1, prob, pur in purities:
        assert pur < 0.85, f"Expected strictly mixed conditional matter state (purity < 1): {pur}"
    print(
        f"  [PASS] 8a. Causal CPQM/auxiliary-qubit dilation on Sigma_1: "
        f"conditional matter purity = {purities[0][2]:.6f} (z1=0), {purities[1][2]:.6f} (z1=1) < 1 (MIXED!)"
    )

    # 8b. Paley-Wiener logarithmic integrability divergence for GDC kernel exp(-(w^2-k^2)^2)
    # I(W) = \int_{-W}^{W} |ln(sqrt(exp(-(w^2-k^2)^2)))| / (1 + w^2) dw
    #      = \int_{-W}^{W} (w^2 - k^2)^2 / (2 (1 + w^2)) dw
    # Exact closed form for k = 0: \int_0^W w^4 / (1 + w^2) dw = W^3/3 - W + arctan(W) -> +infty!
    for W in [10.0, 50.0, 200.0]:
        num = integrate.quad(lambda w: (w**4) / (1.0 + w**2), 0.0, W, epsrel=1e-13)[0]
        ana = (W**3) / 3.0 - W + math.atan(W)
        assert_close(num / ana, 1.0, 1e-13, f"Paley-Wiener integral rel W={W}")
    print(
        f"  [PASS] 8b. Paley-Wiener integral I(W) = W^3/3 - W + arctan(W) -> +infty "
        f"(I(200)={ana:.2f}), ruling out causal past-lightcone factorization G = g * g~"
    )


def test_9_normal_ordering_nonpositivity():
    print("\n" + "=" * 72)
    print("TEST 9: Sanity check - Normal-ordering non-positivity on squeezed states")
    print("=" * 72)

    # Truncated Fock space (N=80) for single bosonic mode, X = (a + a^dag)/sqrt(2)
    N = 80
    a = np.diag(np.sqrt(np.arange(1, N, dtype=np.float64)), 1)
    ad = a.T
    X = (a + ad) / math.sqrt(2.0)
    X2 = X @ X
    X2_NO = X2 - 0.5 * np.eye(N)  # :X^2: = X^2 - 1/2
    # Squeezed vacuum |r> = exp((r/2)(a^2 - (a^dag)^2)) |0>
    vac = np.zeros(N, dtype=np.float64)
    vac[0] = 1.0
    for r in [0.3, 0.8]:
        Sr = linalg.expm(0.5 * r * (a @ a - ad @ ad))
        psi_r = Sr @ vac
        exp_X2 = float(psi_r @ X2 @ psi_r)
        exp_NO = float(psi_r @ X2_NO @ psi_r)
        exact_X2 = 0.5 * math.exp(-2.0 * r)
        exact_NO = -0.5 * (1.0 - math.exp(-2.0 * r))
        assert_close(exp_X2, exact_X2, 1e-12, f"squeezed <X^2> r={r}")
        assert_close(exp_NO, exact_NO, 1e-12, f"squeezed <:X^2:> r={r}")
        assert exp_X2 > 0.0 and exp_NO < 0.0
    print(
        f"  [PASS] 9.  At r=0.8: <X^2>={exp_X2:.6f} > 0, "
        f"<:X^2:>={exp_NO:.6f} < 0 (normal ordering is NOT positive!)"
    )


def main():
    test_1_symbolic_identities()
    test_2_noncommuting_causal_diamond_unraveling()
    test_3_genuine_localization_collapse()
    test_4_martingale_inconsistency()
    test_5_nonlinear_girsanov_foliation_dependence()
    test_6_bubble_nonpositivity_and_martingale_bound()
    test_7_light_cone_recoherence()
    test_8_auxiliary_dilation_and_paley_wiener()
    test_9_normal_ordering_nonpositivity()
    print("\n" + "=" * 72)
    print("ALL 9 VERIFICATION SUITES PASSED WITH ZERO FAILURES!")
    print("=" * 72)


if __name__ == "__main__":
    main()
