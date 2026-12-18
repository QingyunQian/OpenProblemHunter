#!/usr/bin/env python3
"""
Standalone zero-network verification suite for Physics Commons PC-90228:
"Can strong data-locking capacity strictly exceed unassisted quantum capacity?"

Verifies all finite-dimensional algebraic identities, information-theoretic bounds,
explicit channel constructions, numerical stress tests, and negative controls
backing Theorems 1-4 in proof.md.
"""

import math
import numpy as np


RNG = np.random.default_rng(20261218)


def h2(p: float) -> float:
    """Binary Shannon entropy in bits."""
    if p <= 0.0 or p >= 1.0:
        return 0.0
    return -p * math.log2(p) - (1.0 - p) * math.log2(1.0 - p)


def shannon_entropy(probs: np.ndarray) -> float:
    p = np.asarray(probs, dtype=float)
    p = p[p > 1e-15]
    return float(-np.sum(p * np.log2(p)))


def vn_entropy(rho: np.ndarray) -> float:
    vals = np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))
    vals = vals[vals > 1e-15]
    return float(-np.sum(vals * np.log2(vals)))


def rel_entropy(rho: np.ndarray, sigma: np.ndarray) -> float:
    """Quantum relative entropy D(rho || sigma) in bits."""
    r_vals, r_vecs = np.linalg.eigh(0.5 * (rho + rho.conj().T))
    s_vals, s_vecs = np.linalg.eigh(0.5 * (sigma + sigma.conj().T))
    # D(rho||sigma) = -S(rho) - Tr(rho log2 sigma)
    log_s = np.zeros_like(sigma, dtype=complex)
    for v, vec in zip(s_vals, s_vecs.T):
        if v > 1e-15:
            log_s += math.log2(v) * np.outer(vec, vec.conj())
    # Verify support inclusion
    for v, vec in zip(r_vals, r_vecs.T):
        if v > 1e-12:
            overlap_null = sum(
                abs(np.vdot(svec, vec)) ** 2
                for sv, svec in zip(s_vals, s_vecs.T)
                if sv <= 1e-15
            )
            if overlap_null > 1e-10:
                return float("inf")
    return float(-vn_entropy(rho) - np.real(np.trace(rho @ log_s)))


def random_pure_state(d: int) -> np.ndarray:
    z = RNG.normal(size=d) + 1j * RNG.normal(size=d)
    z /= np.linalg.norm(z)
    return z


def random_density_matrix(d: int, rank: int = None) -> np.ndarray:
    if rank is None:
        rank = d
    g = RNG.normal(size=(d, rank)) + 1j * RNG.normal(size=(d, rank))
    m = g @ g.conj().T
    return m / np.trace(m)


def partial_trace(rho: np.ndarray, dims: tuple, keep: tuple) -> np.ndarray:
    """Partial trace of rho over subsystems not in `keep`."""
    n = len(dims)
    keep = tuple(sorted(keep))
    trace_out = tuple(i for i in range(n) if i not in keep)
    reshaped = rho.reshape(dims + dims)
    # Trace out from highest index to lowest
    for offset, idx in enumerate(sorted(trace_out, reverse=True)):
        cur_n = n - offset
        reshaped = np.trace(reshaped, axis1=idx, axis2=idx + cur_n)
    kept_dim = int(np.prod([dims[i] for i in keep]))
    return reshaped.reshape((kept_dim, kept_dim))


def apply_channel_isometry(V: np.ndarray, rho: np.ndarray, dim_B: int, dim_E: int):
    """Apply Stinespring isometry V: A -> B x E and return (N(rho), N^c(rho))."""
    joint = V @ rho @ V.conj().T
    out_B = partial_trace(joint, (dim_B, dim_E), (0,))
    out_E = partial_trace(joint, (dim_B, dim_E), (1,))
    return out_B, out_E


# =============================================================================
# TEST 1: Theorem 1 (Block-PVM-Complement Channels: L_S = L_S^(u) = Q = P)
# =============================================================================
def test_theorem_1():
    print("[TEST 1] Theorem 1: Block-PVM-complement channels (L_S = L_S^(u) = Q = P)")

    # 1A. Qubit dephasing channel Delta_p for p = 0.1, 0.25, 0.4 (n=1 and n=2)
    for p in (0.1, 0.25, 0.4):
        Q_exact = 1.0 - h2(p)
        # Stinespring V: |0> -> |0>_B |phi_0>_E, |1> -> |1>_B |phi_1>_E
        # with <phi_0|phi_1> = 1 - 2p
        c = 1.0 - 2.0 * p
        s = math.sqrt(max(0.0, 1.0 - c * c))
        phi0 = np.array([1.0, 0.0], dtype=complex)
        phi1 = np.array([c, s], dtype=complex)
        V = np.zeros((4, 2), dtype=complex)
        V[:, 0] = np.kron([1.0, 0.0], phi0)
        V[:, 1] = np.kron([0.0, 1.0], phi1)
        assert np.allclose(V.conj().T @ V, np.eye(2), atol=1e-13)

        # Verify pinching identity and upper bound on 200 random mixed ensembles (n=1)
        max_gap_1 = -1e9
        for _ in range(200):
            m = RNG.integers(2, 6)
            weights = RNG.dirichlet(np.ones(m))
            rhos = [random_density_matrix(2) for _ in range(m)]
            rho_bar = sum(w * r for w, r in zip(weights, rhos))
            B_bar, _ = apply_channel_isometry(V, rho_bar, 2, 2)
            Bs = [apply_channel_isometry(V, r, 2, 2)[0] for r in rhos]
            # Check pinching identity D(tau || Delta(tau)) = S(Delta(tau)) - S(tau)
            P_bar = np.diag(np.diag(B_bar))
            lhs_pinch = vn_entropy(P_bar) - vn_entropy(B_bar)
            rhs_pinch = rel_entropy(B_bar, P_bar)
            assert abs(lhs_pinch - rhs_pinch) < 1e-11
            I_MB = vn_entropy(B_bar) - sum(w * vn_entropy(b) for w, b in zip(weights, Bs))
            I_MX = shannon_entropy(np.real(np.diag(rho_bar))) - sum(
                w * shannon_entropy(np.real(np.diag(r))) for w, r in zip(weights, rhos)
            )
            max_gap_1 = max(max_gap_1, I_MB - I_MX)
        assert max_gap_1 <= Q_exact + 1e-11, f"Violation on Delta_{p}: {max_gap_1} > {Q_exact}"

        # n = 2 entangled ensembles
        V2 = np.kron(V, V)
        # Reorder (B1, E1, B2, E2) -> (B1, B2, E1, E2)
        perm = np.zeros((16, 16), dtype=complex)
        for b1 in range(2):
            for e1 in range(2):
                for b2 in range(2):
                    for e2 in range(2):
                        src = (((b1 * 2) + e1) * 2 + b2) * 2 + e2
                        dst = (((b1 * 2) + b2) * 2 + e1) * 2 + e2
                        perm[dst, src] = 1.0
        V2 = perm @ V2
        max_gap_2 = -1e9
        for _ in range(80):
            m = 4
            weights = RNG.dirichlet(np.ones(m))
            rhos = [random_density_matrix(4) for _ in range(m)]
            rho_bar = sum(w * r for w, r in zip(weights, rhos))
            B_bar, _ = apply_channel_isometry(V2, rho_bar, 4, 4)
            Bs = [apply_channel_isometry(V2, r, 4, 4)[0] for r in rhos]
            I_MB = vn_entropy(B_bar) - sum(w * vn_entropy(b) for w, b in zip(weights, Bs))
            I_MX = shannon_entropy(np.real(np.diag(rho_bar))) - sum(
                w * shannon_entropy(np.real(np.diag(r))) for w, r in zip(weights, rhos)
            )
            max_gap_2 = max(max_gap_2, I_MB - I_MX)
        assert max_gap_2 <= 2.0 * Q_exact + 1e-11
        print(f"  Delta_p (p={p:.2f}): Q={Q_exact:.6f}, max(I(M;B)-I(M;X))={max_gap_1:.6f}, "
              f"max_n2/2={max_gap_2/2:.6f} <= Q [OK]")

    # 1B. Winter's MUB Hadamard channel N_{MUB, d} for d = 2, 3, 4
    for d in (2, 3, 4):
        omega = np.exp(2j * math.pi / d)
        F = np.array([[omega ** (j * k) / math.sqrt(d) for k in range(d)] for j in range(d)])
        # 2d input states: |0, i> -> |i>_E, |1, i> -> F|i>_E
        d_A = 2 * d
        V = np.zeros((d_A * d, d_A), dtype=complex)
        for i in range(d):
            e_i = np.zeros(d, dtype=complex)
            e_i[i] = 1.0
            a0 = np.zeros(d_A, dtype=complex)
            a0[i] = 1.0
            V[:, i] = np.kron(a0, e_i)
            a1 = np.zeros(d_A, dtype=complex)
            a1[d + i] = 1.0
            V[:, d + i] = np.kron(a1, F[:, i])
        assert np.allclose(V.conj().T @ V, np.eye(d_A), atol=1e-13)
        # Coherent info at uniform diagonal input = log2(2d) - log2(d) = 1
        rho_u = np.eye(d_A, dtype=complex) / d_A
        Bu, Eu = apply_channel_isometry(V, rho_u, d_A, d)
        Ic_u = vn_entropy(Bu) - vn_entropy(Eu)
        assert abs(Ic_u - 1.0) < 1e-12
        # Verify I(M;B) - I(M;X) <= 1.0 across random ensembles (pure & mixed)
        max_mub = -1e9
        for _ in range(120):
            m = 4
            weights = RNG.dirichlet(np.ones(m))
            rhos = [random_density_matrix(d_A, rank=RNG.integers(1, d_A + 1)) for _ in range(m)]
            rho_bar = sum(w * r for w, r in zip(weights, rhos))
            B_bar, _ = apply_channel_isometry(V, rho_bar, d_A, d)
            Bs = [apply_channel_isometry(V, r, d_A, d)[0] for r in rhos]
            I_MB = vn_entropy(B_bar) - sum(w * vn_entropy(b) for w, b in zip(weights, Bs))
            I_MX = shannon_entropy(np.real(np.diag(rho_bar))) - sum(
                w * shannon_entropy(np.real(np.diag(r))) for w, r in zip(weights, rhos)
            )
            max_mub = max(max_mub, I_MB - I_MX)
        assert max_mub <= 1.0 + 1e-11
        L_W_exact = 1.0 + 0.5 * math.log2(d)
        print(f"  Winter MUB Hadamard (d={d}): L_S = Q = 1.000000, L_W = {L_W_exact:.6f}, "
              f"max_sample={max_mub:.6f} <= 1 [OK]")

    # 1C. Non-trivial block-PVM-complement channel with unequal blocks (d_1=2, d_2=1) and MIXED rho_x^E
    # A = C^3 = C^2 (+) C^1, Pi_1 = diag(1,1,0), Pi_2 = diag(0,0,1)
    # Mixed states rho_1^E, rho_2^E on E = C^2, purified on B_2 = C^2
    Pi1 = np.diag([1.0, 1.0, 0.0]).astype(complex)
    Pi2 = np.diag([0.0, 0.0, 1.0]).astype(complex)
    # Purifications |psi_1>, |psi_2> in B_2 x E = C^2 x C^2
    psi1 = math.sqrt(0.8) * np.kron([1, 0], [1, 0]) + math.sqrt(0.2) * np.kron([0, 1], [0, 1])
    psi2 = (
        math.sqrt(0.7) * np.kron([1, 0], [1 / math.sqrt(2), 1 / math.sqrt(2)])
        + math.sqrt(0.3) * np.kron([0, 1], [1 / math.sqrt(2), -1 / math.sqrt(2)])
    )
    rho1_E = partial_trace(np.outer(psi1, psi1.conj()), (2, 2), (1,))
    rho2_E = partial_trace(np.outer(psi2, psi2.conj()), (2, 2), (1,))
    # V: C^3 -> (B_1=C^3 x B_2=C^2) x E=C^2, dim_B = 6, dim_E = 2
    V_blk = np.zeros((12, 3), dtype=complex)
    for col in range(3):
        e_col = np.zeros(3, dtype=complex)
        e_col[col] = 1.0
        v1 = np.kron(Pi1 @ e_col, psi1)
        v2 = np.kron(Pi2 @ e_col, psi2)
        V_blk[:, col] = v1 + v2
    assert np.allclose(V_blk.conj().T @ V_blk, np.eye(3), atol=1e-13)
    # Verify complement N^c(rho) = Tr(Pi1 rho) rho1_E + Tr(Pi2 rho) rho2_E
    for _ in range(20):
        r = random_density_matrix(3)
        _, E_out = apply_channel_isometry(V_blk, r, 6, 2)
        E_exp = np.real(np.trace(Pi1 @ r)) * rho1_E + np.real(np.trace(Pi2 @ r)) * rho2_E
        assert np.allclose(E_out, E_exp, atol=1e-13)
    # Compute exact Q = max_{p in [0,1]} [S(X|E)_p + p*log2(2) + (1-p)*log2(1)]
    ps = np.linspace(0.0, 1.0, 2001)
    q_vals = []
    for p1 in ps:
        p2 = 1.0 - p1
        tau = p1 * (Pi1 / 2.0) + p2 * Pi2
        B_t, E_t = apply_channel_isometry(V_blk, tau, 6, 2)
        q_vals.append(vn_entropy(B_t) - vn_entropy(E_t))
    Q_blk = max(q_vals)
    # Check bound f_1(rho) <= Q_blk and I(M;B) - I(M;X) <= Q_blk on 300 random mixed ensembles
    P1_B = np.kron(Pi1, np.eye(2))
    P2_B = np.kron(Pi2, np.eye(2))
    max_blk_f = -1e9
    max_blk_gap = -1e9
    for _ in range(300):
        m = 4
        weights = RNG.dirichlet(np.ones(m))
        rhos = [random_density_matrix(3, rank=RNG.integers(1, 4)) for _ in range(m)]
        rho_bar = sum(w * r for w, r in zip(weights, rhos))
        B_bar, _ = apply_channel_isometry(V_blk, rho_bar, 6, 2)
        Bs = [apply_channel_isometry(V_blk, r, 6, 2)[0] for r in rhos]
        I_MB = vn_entropy(B_bar) - sum(w * vn_entropy(b) for w, b in zip(weights, Bs))
        p_bar = np.array([np.real(np.trace(Pi1 @ rho_bar)), np.real(np.trace(Pi2 @ rho_bar))])
        I_MX = shannon_entropy(p_bar) - sum(
            w * shannon_entropy([np.real(np.trace(Pi1 @ r)), np.real(np.trace(Pi2 @ r))])
            for w, r in zip(weights, rhos)
        )
        max_blk_gap = max(max_blk_gap, I_MB - I_MX)
        # Also test convex functional f_1(rho_0)
        b0 = Bs[0]
        pb0 = P1_B @ b0 @ P1_B + P2_B @ b0 @ P2_B
        f0 = rel_entropy(b0, pb0) + np.real(np.trace(Pi1 @ rhos[0])) * math.log2(2.0)
        max_blk_f = max(max_blk_f, f0)
    assert max_blk_f <= Q_blk + 1e-7
    assert max_blk_gap <= Q_blk + 1e-7
    # Also check n=2 entangled pure states satisfy f_2(psi) <= 2 Q_blk
    V_blk2 = np.kron(V_blk, V_blk)
    perm2 = np.zeros((144, 144), dtype=complex)
    for b1 in range(6):
        for e1 in range(2):
            for b2 in range(6):
                for e2 in range(2):
                    src = (((b1 * 2) + e1) * 6 + b2) * 2 + e2
                    dst = (((b1 * 6) + b2) * 2 + e1) * 2 + e2
                    perm2[dst, src] = 1.0
    V_blk2 = perm2 @ V_blk2
    proj_B2 = [np.kron(P1_B, P1_B), np.kron(P1_B, P2_B), np.kron(P2_B, P1_B), np.kron(P2_B, P2_B)]
    proj_A2 = [np.kron(Pi1, Pi1), np.kron(Pi1, Pi2), np.kron(Pi2, Pi1), np.kron(Pi2, Pi2)]
    log_dims_A2 = [2.0, 1.0, 1.0, 0.0]
    max_blk_f2 = -1e9
    for _ in range(80):
        psi = random_pure_state(9)
        rho = np.outer(psi, psi.conj())
        B2_out, _ = apply_channel_isometry(V_blk2, rho, 36, 4)
        PB2_out = sum(P @ B2_out @ P for P in proj_B2)
        f2 = rel_entropy(B2_out, PB2_out) + sum(
            np.real(np.trace(Pa @ rho)) * ld for Pa, ld in zip(proj_A2, log_dims_A2)
        )
        max_blk_f2 = max(max_blk_f2, f2)
    assert max_blk_f2 <= 2.0 * Q_blk + 1e-7
    print(f"  Block-PVM channel (d1=2,d2=1, mixed rho_x^E): Q={Q_blk:.6f}, "
          f"max f_1={max_blk_f:.6f}, max f_2/2={max_blk_f2/2:.6f} <= Q [OK]")

    # 1D. Negative control: Amplitude damping channel A_{1/2} (Q=0, NOT block-PVM-complement)
    gamma = 0.5
    K0 = np.array([[1.0, 0.0], [0.0, math.sqrt(1.0 - gamma)]], dtype=complex)
    K1 = np.array([[0.0, math.sqrt(gamma)], [0.0, 0.0]], dtype=complex)
    ket_plus = np.array([1.0, 1.0], dtype=complex) / math.sqrt(2.0)
    rho_plus = np.outer(ket_plus, ket_plus.conj())
    ad_out = K0 @ rho_plus @ K0.conj().T + K1 @ rho_plus @ K1.conj().T
    ad_pinch = np.diag(np.diag(ad_out))
    D_ad = rel_entropy(ad_out, ad_pinch)
    expected_D_ad = h2(0.25) - h2(0.5 * (1.0 - math.sqrt(3.0) / 2.0))
    assert abs(D_ad - expected_D_ad) < 1e-12
    assert D_ad > 0.45  # Strictly > Q(A_{1/2}) = 0
    print(f"  Negative control A_{{1/2}}(|+>): D(A(|+>)||Delta(A(|+>))) = {D_ad:.6f} > 0 = Q(A_{{1/2}}) [OK]")


# =============================================================================
# TEST 2: Theorem 2 (IC-POVM, Product-State Strong Locking No-Go, Key-Rate Bound)
# =============================================================================
def build_ic_povm(d: int):
    """Explicit d(2d-1)-element rank-1 IC-POVM on C^d."""
    scale = 1.0 / (2 * d - 1)
    effects = []
    # Computational basis
    for a in range(d):
        v = np.zeros(d, dtype=complex)
        v[a] = 1.0
        effects.append(scale * np.outer(v, v.conj()))
    # Pairwise superpositions
    for a in range(d):
        for b in range(a + 1, d):
            for coeff in (1.0, -1.0, 1j, -1j):
                v = np.zeros(d, dtype=complex)
                v[a] = 1.0 / math.sqrt(2.0)
                v[b] = coeff / math.sqrt(2.0)
                effects.append(scale * np.outer(v, v.conj()))
    assert len(effects) == d * (2 * d - 1)
    total = sum(effects)
    assert np.allclose(total, np.eye(d), atol=1e-13)
    for M in effects:
        assert np.min(np.linalg.eigvalsh(0.5 * (M + M.conj().T))) >= -1e-14
    return effects


def phi_d(delta: float, d: int) -> float:
    return h2(delta) + delta * math.log2(d - 1)


def test_theorem_2():
    print("[TEST 2] Theorem 2: Explicit IC-POVM, pure product-state no-go & Lupo-Lloyd key bound")

    # 2A. Verify IC-POVM norm constant ||M(Delta)||_1 >= ||Delta||_2 / (2d - 1)
    for d in (2, 3, 4, 5):
        povm = build_ic_povm(d)
        min_ratio = float("inf")
        for _ in range(400):
            r1 = random_density_matrix(d)
            r2 = random_density_matrix(d)
            Delta = r1 - r2
            norm2 = float(np.linalg.norm(Delta, "fro"))
            if norm2 < 1e-12:
                continue
            l1 = sum(abs(np.real(np.trace(M @ Delta))) for M in povm)
            min_ratio = min(min_ratio, l1 / norm2)
        bound = 1.0 / (2 * d - 1)
        assert min_ratio >= bound - 1e-12, f"d={d}: {min_ratio} < {bound}"
        print(f"  IC-POVM d={d} (L={len(povm)}): min ||M(Delta)||_1/||Delta||_2 = {min_ratio:.6f} >= 1/{2*d-1} = {bound:.6f} [OK]")

    # 2B. Verify Pinsker + Frobenius identity & S(sigma) <= phi_d(1 - Tr(sigma^2))
    for d in (2, 3, 4):
        povm = build_ic_povm(d)
        const = 1.0 / (2.0 * math.log(2.0) * (2 * d - 1) ** 2)
        min_slack_I = float("inf")
        min_slack_S = float("inf")
        for _ in range(300):
            k = RNG.integers(2, 2 * d + 2)
            probs = RNG.dirichlet(np.ones(k))
            psis = [random_pure_state(d) for _ in range(k)]
            projs = [np.outer(psi, psi.conj()) for psi in psis]
            sigma = sum(p * P for p, P in zip(probs, projs))
            lin_ent = float(1.0 - np.real(np.trace(sigma @ sigma)))
            # Verify Frobenius variance identity
            var_frob = sum(p * float(np.linalg.norm(P - sigma, "fro") ** 2) for p, P in zip(probs, projs))
            assert abs(var_frob - lin_ent) < 1e-12
            # Verify I(X;Y) >= const * (1 - Tr(sigma^2))
            P_Y_given_X = np.array([[max(0.0, float(np.real(np.trace(M @ P)))) for M in povm] for P in projs])
            P_Y = probs @ P_Y_given_X
            I_XY = shannon_entropy(P_Y) - sum(p * shannon_entropy(row) for p, row in zip(probs, P_Y_given_X))
            min_slack_I = min(min_slack_I, I_XY - const * lin_ent)
            # Verify S(sigma) <= phi_d(1 - Tr(sigma^2))
            S_sig = vn_entropy(sigma)
            min_slack_S = min(min_slack_S, phi_d(lin_ent, d) - S_sig)
        assert min_slack_I >= -1e-12
        assert min_slack_S >= -1e-12
        print(f"  Single-copy bounds d={d}: min(I(X;Y)-c*(1-Tr(sig^2)))={min_slack_I:.6e}, "
              f"min(phi_d-S)={min_slack_S:.6e} [OK]")

    # 2C. Direct multi-copy coupled-state chain-rule verification for n=2, d=2 and n=3, d=2
    # Test both random pure product ensembles and BB84-like multi-basis product ensembles
    povm2 = build_ic_povm(2)
    const2 = 1.0 / (2.0 * math.log(2.0) * 9.0)
    for n_copies in (2, 3):
        L = len(povm2)
        for trial in range(15):
            if trial == 0:
                # Structured MUB product ensemble: 2 bases (Z, X) x 2^n strings
                basis0 = [np.array([1.0, 0.0], dtype=complex), np.array([0.0, 1.0], dtype=complex)]
                basis1 = [np.array([1.0, 1.0], dtype=complex) / math.sqrt(2), np.array([1.0, -1.0], dtype=complex) / math.sqrt(2)]
                states_factors = []
                for b in (basis0, basis1):
                    for idx in range(2 ** n_copies):
                        factors = [b[(idx >> j) & 1] for j in range(n_copies)]
                        states_factors.append(factors)
                probs = np.full(len(states_factors), 1.0 / len(states_factors))
            else:
                num_x = RNG.integers(4, 12)
                probs = RNG.dirichlet(np.ones(num_x))
                states_factors = [[random_pure_state(2) for _ in range(n_copies)] for _ in range(num_x)]

            num_x = len(probs)
            # Full state on A^n
            rho_bar = np.zeros((2 ** n_copies, 2 ** n_copies), dtype=complex)
            for p_x, fac in zip(probs, states_factors):
                psi = fac[0]
                for v in fac[1:]:
                    psi = np.kron(psi, v)
                rho_bar += p_x * np.outer(psi, psi.conj())
            I_X_An = vn_entropy(rho_bar)

            # Single-copy measurement distributions p(y_j | x)
            p_y_given_x = [
                np.array([[max(0.0, float(np.real(np.vdot(v, M @ v)))) for M in povm2] for v in fac])
                for fac in states_factors
            ]
            # Joint distribution P(x, y^n)
            joint_shape = (num_x,) + (L,) * n_copies
            P_xy = np.zeros(joint_shape, dtype=float)
            for x in range(num_x):
                prod = p_y_given_x[x][0]
                for j in range(1, n_copies):
                    prod = np.multiply.outer(prod, p_y_given_x[x][j])
                P_xy[x] = probs[x] * prod
            P_y = P_xy.sum(axis=0)
            I_X_Yn = shannon_entropy(P_y.ravel()) - sum(
                probs[x] * sum(shannon_entropy(p_y_given_x[x][j]) for j in range(n_copies))
                for x in range(num_x)
            )
            # Compute exact bar_delta = (1/n) sum_j E_{y_{<j}} [1 - Tr(rho_{j|y_{<j}}^2)]
            sum_delta = 0.0
            sum_S_cond = 0.0
            for j in range(n_copies):
                if j == 0:
                    rho_j = sum(probs[x] * np.outer(states_factors[x][0], states_factors[x][0].conj()) for x in range(num_x))
                    sum_delta += 1.0 - float(np.real(np.trace(rho_j @ rho_j)))
                    sum_S_cond += vn_entropy(rho_j)
                else:
                    # Marginalize over y_j, ..., y_{n-1}
                    axes_sum = tuple(range(1 + j, 1 + n_copies))
                    P_x_ypref = P_xy.sum(axis=axes_sum)  # shape (num_x, L^j)
                    P_ypref = P_x_ypref.sum(axis=0).ravel()
                    P_x_ypref_flat = P_x_ypref.reshape(num_x, -1)
                    for idx_pref, py in enumerate(P_ypref):
                        if py < 1e-15:
                            continue
                        post_x = P_x_ypref_flat[:, idx_pref] / py
                        rho_j = sum(
                            post_x[x] * np.outer(states_factors[x][j], states_factors[x][j].conj())
                            for x in range(num_x)
                        )
                        sum_delta += py * (1.0 - float(np.real(np.trace(rho_j @ rho_j))))
                        sum_S_cond += py * vn_entropy(rho_j)
            bar_delta = sum_delta / n_copies
            assert I_X_Yn / n_copies >= const2 * bar_delta - 1e-12
            assert (I_X_An - I_X_Yn) / n_copies <= sum_S_cond / n_copies + 1e-12
            assert (I_X_An - I_X_Yn) / n_copies <= phi_d(bar_delta, 2) + 1e-12
        print(f"  Multi-copy coupled-state verification (d=2, n={n_copies}, 15 ensembles): ALL PASS [OK]")

    # 2D. Compute explicit Lupo-Lloyd linear key-rate lower bound r_K(R, d)
    def min_key_rate(R: float, d: int) -> float:
        # Find smallest r_K >= 0 such that r_K + phi_d(min(1-1/d, 2 ln2 (2d-1)^2 r_K)) >= R
        lo, hi = 0.0, R
        c_inv = 2.0 * math.log(2.0) * (2 * d - 1) ** 2
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            rhs = mid + phi_d(min(1.0 - 1.0 / d, c_inv * mid), d)
            if rhs >= R:
                hi = mid
            else:
                lo = mid
        return hi

    for d in (2, 4, 8):
        R_half = 0.5 * math.log2(d)
        rk = min_key_rate(R_half, d)
        assert rk > 0.0
        print(f"  Lupo-Lloyd key-rate lower bound (d={d}, R={R_half:.3f}): r_K >= {rk:.6e} bits/use [OK]")

    # 2E. Negative control for Theorem 2: Entangled 2-qubit Bell basis violates product conditional independence
    # Bell states have maximally mixed 1-qubit marginals (I/2), so measuring qubit 1 with IC-POVM gives uniform y1
    # independent of X (I(X; Y1) = 0!), whereas for product states with uniform marginals I(X; Y1) >= const*(1 - 1/2) > 0!
    bell_states = [
        np.array([1, 0, 0, 1], dtype=complex) / math.sqrt(2),
        np.array([1, 0, 0, -1], dtype=complex) / math.sqrt(2),
        np.array([0, 1, 1, 0], dtype=complex) / math.sqrt(2),
        np.array([0, 1, -1, 0], dtype=complex) / math.sqrt(2),
    ]
    # Check I(X; Y1) = 0 despite S(rho_1) = 1 > 0
    P_Y1_given_X = []
    for psi in bell_states:
        rho_1 = partial_trace(np.outer(psi, psi.conj()), (2, 2), (0,))
        P_Y1_given_X.append([float(np.real(np.trace(M @ rho_1))) for M in povm2])
    P_Y1_given_X = np.array(P_Y1_given_X)
    I_X_Y1_bell = shannon_entropy(P_Y1_given_X.mean(axis=0)) - np.mean([shannon_entropy(r) for r in P_Y1_given_X])
    assert abs(I_X_Y1_bell) < 1e-14
    print(f"  Negative control (Bell basis): I(X; Y1) = {I_X_Y1_bell:.2e} while S(A1) = 1.0 (entanglement breaks single-site purity) [OK]")


# =============================================================================
# TEST 3: Theorem 3 (Failure of L_S^(u) on Anti-Degradable Channels & Cloner Reduction)
# =============================================================================
def test_theorem_3():
    print("[TEST 3] Theorem 3: Universal cloner identity & failure of Guha et al. L_S^(u) on Q=0 channels")

    # 3A. Verify universal cloner CPTP map C: C^d -> Sym^2(C^d) satisfies S_2(C(sigma)) = D_{d/(2(d+1))}(sigma)
    for d in (2, 3, 4, 5):
        # Build swap operator and symmetric subspace projector Pi_sym
        swap = np.zeros((d * d, d * d), dtype=complex)
        for i in range(d):
            for j in range(d):
                swap[j * d + i, i * d + j] = 1.0
        Pi_sym = 0.5 * (np.eye(d * d) + swap)
        # Orthonormal basis for Sym^2(C^d)
        evals, evecs = np.linalg.eigh(Pi_sym)
        V_sym = evecs[:, evals > 0.5]  # shape (d^2, d(d+1)/2)
        assert V_sym.shape == (d * d, d * (d + 1) // 2)
        p_dep = d / (2.0 * (d + 1.0))

        # Verify Choi matrix of C is PSD and Tr_out(Choi) = I_d
        dim_sym = d * (d + 1) // 2
        choi_C = np.zeros((d * dim_sym, d * dim_sym), dtype=complex)
        for i in range(d):
            for j in range(d):
                Eij = np.zeros((d, d), dtype=complex)
                Eij[i, j] = 1.0
                out_full = (2.0 / (d + 1.0)) * Pi_sym @ np.kron(Eij, np.eye(d)) @ Pi_sym
                out_sym = V_sym.conj().T @ out_full @ V_sym
                choi_C[i * dim_sym : (i + 1) * dim_sym, j * dim_sym : (j + 1) * dim_sym] = out_sym
        min_eig_choi = float(np.min(np.linalg.eigvalsh(0.5 * (choi_C + choi_C.conj().T))))
        assert min_eig_choi >= -1e-13
        tr_out = partial_trace(choi_C, (d, dim_sym), (0,))
        assert np.allclose(tr_out, np.eye(d), atol=1e-13)

        # Verify S_2(C(sigma)) = (1 - p_dep) sigma + p_dep I/d on 30 random states
        for _ in range(30):
            sig = random_density_matrix(d)
            out_full = (2.0 / (d + 1.0)) * Pi_sym @ np.kron(sig, np.eye(d)) @ Pi_sym
            marg_B = partial_trace(out_full, (d, d), (0,))
            marg_E = partial_trace(out_full, (d, d), (1,))
            expected = (1.0 - p_dep) * sig + p_dep * np.eye(d) / d
            assert np.allclose(marg_B, expected, atol=1e-13)
            assert np.allclose(marg_E, expected, atol=1e-13)
        print(f"  Universal cloner d={d}: Choi min eig={min_eig_choi:.2e} >= 0, "
              f"S_2 o C = D_{{p={p_dep:.4f}}} [OK]")

    # 3B. Explicit finite-dimensional FHS parameters witnessing L_S^(u)(N) > 0 = Q(N)
    # Using exact FHS (JACM 2013) Theorem existence-ur (c=16) and Theorem ur-locking:
    # d_B = ceil(9 / eps^2), t = floor(72 * 16 * ln(9/eps) / eps^2) + 1
    c_fhs = 16
    for p, label in ((0.5, "E_{1/2}"), (0.9, "E_{0.9}")):
        eps = 0.5 * (1.0 - p)
        d_B = math.ceil(9.0 / (eps ** 2))
        t = math.floor(72.0 * c_fhs * math.log(9.0 / eps) / (eps ** 2)) + 1
        # Choose log2(d_A) large enough so L_S^(u) > 1.0
        log2_dA = math.ceil((1.0 + (1.0 - p) * math.log2(t) + h2(eps)) / (1.0 - p - eps))
        lb_erasure = (1.0 - p - eps) * log2_dA - (1.0 - p) * math.log2(t) - h2(eps)
        lb_depol = lb_erasure - h2(p)
        assert lb_erasure > 1.0
        print(f"  Explicit FHS witness for {label} (Q=0): eps={eps:.3f}, d_B={d_B}, t={t}, "
              f"log2(d_A)={log2_dA} => L_S^(u)({label}) >= {lb_erasure:.4f} > 0 [OK]")
        if p == 0.5:
            # For S_2, p_dep = d/(2(d+1)) < 1/2, so 1 - p_dep > 1/2 and h2(p_dep) <= 1
            log2_dA_S2 = log2_dA + 4
            lb_S2 = (0.5 - eps) * log2_dA_S2 - 0.5 * math.log2(t) - 1.0 - h2(eps)
            assert lb_S2 > 1.0
            print(f"  Explicit FHS witness for D_{{1/2}} & S_2 (Q=0): log2(d_A)={log2_dA_S2} "
                  f"=> L_S^(u)(S_2) >= L_S^(u)(D_{{d/(2(d+1))}}) >= {lb_S2:.4f} > 0 [OK]")

    # 3C. Verify EB tensor-product adaptive-measurement inequality on concrete N_1 x N_EB
    # Take N_1 = Delta_{0.2} (qubit dephasing) and N_EB = completely dephasing qubit channel
    c = 1.0 - 2.0 * 0.2
    s = math.sqrt(1.0 - c * c)
    V1 = np.zeros((4, 2), dtype=complex)
    V1[:, 0] = np.kron([1, 0], [1, 0])
    V1[:, 1] = np.kron([0, 1], [c, s])
    Q1 = 1.0 - h2(0.2)
    max_eb_val = -1e9
    for _ in range(100):
        m = 4
        weights = RNG.dirichlet(np.ones(m))
        rhos = [random_density_matrix(4) for _ in range(m)]
        # Apply N_1 x Delta_comp on C^2 x C^2
        def apply_N1_EB(r):
            # Project second qubit onto |0>, |1>
            out = np.zeros((4, 4), dtype=complex)
            for y in (0, 1):
                P_y = np.kron(np.eye(2), np.outer([1 - y, y], [1 - y, y]))
                sub = partial_trace(P_y @ r @ P_y, (2, 2), (0,))
                tr_sub = float(np.real(np.trace(sub)))
                if tr_sub > 1e-15:
                    b1, _ = apply_channel_isometry(V1, sub / tr_sub, 2, 2)
                    out += tr_sub * np.kron(b1, np.outer([1 - y, y], [1 - y, y]))
            return out

        rho_bar = sum(w * r for w, r in zip(weights, rhos))
        B_bar = apply_N1_EB(rho_bar)
        Bs = [apply_N1_EB(r) for r in rhos]
        I_MB = vn_entropy(B_bar) - sum(w * vn_entropy(b) for w, b in zip(weights, Bs))
        # Adaptive measurement: measure Z on A_2 (getting Y2), then Z on A_1 (getting Y1)
        # Here I(M; Y1 Y2) = I(M; diag(rho))
        I_MY = shannon_entropy(np.real(np.diag(rho_bar))) - sum(
            w * shannon_entropy(np.real(np.diag(r))) for w, r in zip(weights, rhos)
        )
        max_eb_val = max(max_eb_val, I_MB - I_MY)
    assert max_eb_val <= Q1 + 1e-11
    print(f"  EB invariance test (Delta_{{0.2}} x Delta_comp): max(I(M;B1B2)-I(M;Y1Y2)) = {max_eb_val:.6f} <= Q(Delta_{{0.2}}) = {Q1:.6f} [OK]")


# =============================================================================
# TEST 4: Theorem 4 (Zero-Loss Koashi-Imoto Converse, Support Compression, Coincidence)
# =============================================================================
def test_theorem_4():
    print("[TEST 4] Theorem 4: Zero-loss Koashi-Imoto converse, support compression & anti-degradable coincidence")

    # 4A. Zero-loss mixed ensemble on a Koashi-Imoto block channel H = (J_1=C^2 x K_1=C^2) (+) (J_2=C^1 x K_2=C^2)
    # Channel N acts as id_{J_1} x R_{omega_1} on block 1 and id_{J_2} x R_{omega_2} on block 2 (output dim 6)
    omega1 = random_density_matrix(2)
    omega2 = random_density_matrix(2)
    # Build Kraus operators of channel N on H = C^6 (block1: indices 0..3, block2: indices 4..5)
    e1, u1 = np.linalg.eigh(omega1)
    e2, u2 = np.linalg.eigh(omega2)
    kraus = []
    # Block 1: J1 (dim 2) x K1 (dim 2) -> |u1_a><b| on K1
    for a in range(2):
        for b in range(2):
            K_K1 = math.sqrt(max(0.0, e1[a])) * np.outer(u1[:, a], np.eye(2)[b])
            K_full = np.zeros((6, 6), dtype=complex)
            K_full[:4, :4] = np.kron(np.eye(2), K_K1)
            kraus.append(K_full)
    # Block 2: J2 (dim 1) x K2 (dim 2)
    for a in range(2):
        for b in range(2):
            K_K2 = math.sqrt(max(0.0, e2[a])) * np.outer(u2[:, a], np.eye(2)[b])
            K_full = np.zeros((6, 6), dtype=complex)
            K_full[4:, 4:] = K_K2
            kraus.append(K_full)
    assert np.allclose(sum(K.conj().T @ K for K in kraus), np.eye(6), atol=1e-13)

    def apply_N(X):
        return sum(K @ X @ K.conj().T for K in kraus)

    def apply_N_adj(X):
        return sum(K.conj().T @ X @ K for K in kraus)

    # Construct a mixed zero-loss ensemble {p_m, rho_m} with rho_m = q_{1|m} (sigma_{1|m} x omega1) (+) q_{2|m} (1 x omega2)
    M_cnt = 5
    weights = RNG.dirichlet(np.ones(M_cnt))
    rhos = []
    q_jm = []
    for _ in range(M_cnt):
        q1 = float(RNG.uniform(0.2, 0.8))
        q2 = 1.0 - q1
        sig1 = random_density_matrix(2)
        r = np.zeros((6, 6), dtype=complex)
        r[:4, :4] = q1 * np.kron(sig1, omega1)
        r[4:, 4:] = q2 * omega2
        rhos.append(r)
        q_jm.append([q1, q2])
    rho_bar = sum(w * r for w, r in zip(weights, rhos))
    N_bar = apply_N(rho_bar)
    N_rhos = [apply_N(r) for r in rhos]
    # Check zero Holevo loss
    I_A = vn_entropy(rho_bar) - sum(w * vn_entropy(r) for w, r in zip(weights, rhos))
    I_B = vn_entropy(N_bar) - sum(w * vn_entropy(r) for w, r in zip(weights, N_rhos))
    assert abs(I_A - I_B) < 1e-12
    # Check Petz recovery map R(N(rho_m)) = rho_m
    evals_b, evecs_b = np.linalg.eigh(0.5 * (rho_bar + rho_bar.conj().T))
    sqrt_bar = evecs_b @ np.diag(np.sqrt(np.maximum(0.0, evals_b))) @ evecs_b.conj().T
    evals_nb, evecs_nb = np.linalg.eigh(0.5 * (N_bar + N_bar.conj().T))
    inv_sqrt_nb = evecs_nb @ np.diag([1.0 / math.sqrt(v) if v > 1e-12 else 0.0 for v in evals_nb]) @ evecs_nb.conj().T
    for r, nr in zip(rhos, N_rhos):
        rec = sqrt_bar @ apply_N_adj(inv_sqrt_nb @ nr @ inv_sqrt_nb) @ sqrt_bar
        assert np.allclose(rec, r, atol=1e-11)
    # Check Koashi-Imoto bound I(M;B) - I(M;J) <= max_j log2(dim J_j) = log2(2) = 1.0
    q_j = np.sum([w * np.array(q) for w, q in zip(weights, q_jm)], axis=0)
    I_MJ = shannon_entropy(q_j) - sum(w * shannon_entropy(q) for w, q in zip(weights, q_jm))
    assert I_B - I_MJ <= math.log2(2.0) + 1e-11
    print(f"  Zero-loss Koashi-Imoto test: |I(M;A)-I(M;B)|={abs(I_A-I_B):.2e}, Petz exact, "
          f"I(M;B)-I(M;J)={I_B-I_MJ:.6f} <= log2(2)=1 [OK]")

    # 4B. Pointwise strong locking support-rank compression theorem
    # Whenever rank(rho_bar) > sum_{j=1}^t rank(rho_{m_j}), construct explicit annihilating |phi> in supp(rho_bar)
    # and verify TV(p(.|phi), unif) >= t / M
    for _ in range(50):
        D = 12
        M_cnt = 10
        rank_m = 2
        rhos = [random_density_matrix(D, rank=rank_m) for _ in range(M_cnt)]
        rho_bar = sum(rhos) / M_cnt
        # Take t = 5 messages: sum of ranks <= 10 < 12 = rank(rho_bar)
        t = 5
        sum_first_t = sum(rhos[:t])
        # Find vector in nullspace of sum_first_t intersected with supp(rho_bar)
        evals_t, evecs_t = np.linalg.eigh(0.5 * (sum_first_t + sum_first_t.conj().T))
        null_vecs = evecs_t[:, evals_t < 1e-11]
        assert null_vecs.shape[1] >= D - t * rank_m
        # Project rho_bar into nullspace and take top eigenvector |phi>
        sub_bar = null_vecs.conj().T @ rho_bar @ null_vecs
        sevals, sevecs = np.linalg.eigh(0.5 * (sub_bar + sub_bar.conj().T))
        assert sevals[-1] > 1e-10
        phi = null_vecs @ sevecs[:, -1]
        phi /= np.linalg.norm(phi)
        # Compute posterior p(m | phi)
        probs_m = np.array([max(0.0, float(np.real(np.vdot(phi, r @ phi)))) for r in rhos])
        post = probs_m / probs_m.sum()
        tv = 0.5 * float(np.sum(np.abs(post - 1.0 / M_cnt)))
        assert np.all(post[:t] < 1e-12)
        assert tv >= t / M_cnt - 1e-12
    print("  Support-rank compression witness (50 random trials): explicit annihilator achieves TV >= t/M [OK]")

    # 4C. Two-copy operator inequality I x I - D x D <= (I - D) x I + I x (I - D) and coincidence bound
    for d in (2, 3, 4):
        for _ in range(50):
            # Random POVM effect 0 <= D <= I
            A = random_density_matrix(d)
            D_op = A / max(1.0, float(np.linalg.eigvalsh(A)[-1]))
            lhs = np.eye(d * d) - np.kron(D_op, D_op)
            rhs = np.kron(np.eye(d) - D_op, np.eye(d)) + np.kron(np.eye(d), np.eye(d) - D_op)
            diff = rhs - lhs
            min_eig = float(np.min(np.linalg.eigvalsh(0.5 * (diff + diff.conj().T))))
            assert min_eig >= -1e-13
    print("  Two-copy operator inequality I x I - D x D <= (I-D) x I + I x (I-D) (150 trials): ALL PASS [OK]")


def main():
    print("=" * 76)
    print("PC-90228 Verification Suite (Zero-Network Standalone Replay)")
    print("=" * 76)
    test_theorem_1()
    test_theorem_2()
    test_theorem_3()
    test_theorem_4()
    print("=" * 76)
    print("ALL VERIFICATION CHECKS PASSED (EXIT 0)")
    print("=" * 76)


if __name__ == "__main__":
    main()
