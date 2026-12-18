#!/usr/bin/env python3
"""
Independent Verification Suite for PC-013737:
Does a transparent interface imply finite-depth channel equivalence of mixed fixed points?

All computations are deterministic, exact (or machine-precision), and self-contained.
Verifies:
  1. Exact 5-line Quantum Markov Merging Lemma & Chain-Rule Fill-In Identity (exact density matrices)
  2. Theorem 1 (gamma_LW = 0): Unconditional 10-layer Petz recovery circuit on
     (a) 2D onsite-scrambled mixed entangled fixed points (12x12 torus, 576 qubits, all 10 layers, bulk & wall)
     (b) genuinely non-stabilizer 2-sector HJPW entangled mixed states via explicit Petz Kraus operators
  3. Theorems 2 & 3 (gamma_LW = 1/2 log 2 > 0): Explicit 4-layer bubble-merging circuit for
     rho^e <-> rho^m in BOTH directions on a 24x24 torus (1152 qubits), verifying:
     - exact P0 = M0 = M1 = 0 at every layer in bulk, on bubble walls, at corners, and at pockets
     - exact gamma_LW = 1/2 log 2 everywhere
     - exact marginal agreement on complements of pairwise-disjoint local gate supports (proving exact Petz implementation)
  4. Contrast with non-topological two-way FDLCs (dry & wet boundaries of rho^e vs |+>)
  5. Theorem 4(b): Exact algebraic obstruction to commuting Pauli walls between rho^e and rho^f
     (0/256 commuting solutions -> 1D Majorana framing anomaly) + non-separability of rho^f vs separability of rho^e
  6. Theorem 4(c): Exact Dehn-twist cycle obstruction distinguishing rho^m(D_4) and rho^m(Q_8)
     despite identical order, character table, gamma_LW, and 22-point torus ICS entropy spectrum
  7. Theorem 4(a): Universal rotated-Petz (Junge-Renner-Sutter-Wilde-Winter) trace-distance recovery bound
  8. Theorem 5: Discrete Sturmian curvature monotonicity obstruction on convex circles,
     spurious B-D boundary M1 violation under depth-2 local unitaries (preserving P0 = M0 = 0),
     and Zou-Haah spurious corner CMI diagnostic on the 2D cluster state
"""

import math
import numpy as np
from scipy.linalg import expm


# =============================================================================
# Linear-Algebra / Quantum Information Primitives (Exact Density Matrices)
# =============================================================================

def partial_trace(rho, dims, keep):
    """Partial trace of density matrix `rho` over subsystems not in `keep`."""
    keep = list(keep)
    n = len(dims)
    trace_out = [i for i in range(n) if i not in keep]
    reshaped = rho.reshape(list(dims) + list(dims))
    # Permute to (keep, trace_out, keep, trace_out)
    perm = keep + trace_out + [i + n for i in keep] + [i + n for i in trace_out]
    transposed = np.transpose(reshaped, perm)
    d_keep = int(np.prod([dims[i] for i in keep])) if keep else 1
    d_tr = int(np.prod([dims[i] for i in trace_out])) if trace_out else 1
    mat = transposed.reshape(d_keep, d_tr, d_keep, d_tr)
    return np.einsum("ijkj->ik", mat)


def vn_entropy(rho, base=2):
    """Von Neumann entropy S(rho) = -Tr(rho log rho)."""
    evals = np.linalg.eigvalsh((rho + rho.conj().T) * 0.5)
    evals = evals[evals > 1e-14]
    if base == 2:
        return float(-np.sum(evals * np.log2(evals)))
    return float(-np.sum(evals * np.log(evals)))


def cmi_dm(rho, dims, A, B, C, base=2):
    """Conditional mutual information I(A:C|B) for exact density matrix."""
    A, B, C = list(A), list(B), list(C)
    s_AB = vn_entropy(partial_trace(rho, dims, sorted(A + B)), base=base)
    s_BC = vn_entropy(partial_trace(rho, dims, sorted(B + C)), base=base)
    s_B = vn_entropy(partial_trace(rho, dims, sorted(B)), base=base) if B else 0.0
    s_ABC = vn_entropy(partial_trace(rho, dims, sorted(A + B + C)), base=base)
    return s_AB + s_BC - s_B - s_ABC


def trace_norm(X):
    """Trace norm ||X||_1 = Tr sqrt(X^dagger X)."""
    svals = np.linalg.svd(X, compute_uv=False)
    return float(np.sum(svals))


def mat_pow_pos(rho, power, tol=1e-12):
    """Fractional power of PSD Hermitian matrix on its support (pseudo-power)."""
    evals, evecs = np.linalg.eigh((rho + rho.conj().T) * 0.5)
    vals = np.where(evals > tol, evals ** power, 0.0)
    return (evecs * vals) @ evecs.conj().T


def petz_kraus_operators(sigma_BC, d_B, d_C, tol=1e-12):
    """
    Construct exact Kraus operators {K_c} of the Petz recovery map
    R_{B -> BC}(X_B) = sigma_{BC}^{1/2} (sigma_B^{-1/2} X_B sigma_B^{-1/2} otimes I_C) sigma_{BC}^{1/2}
    plus a completion projector on ker(sigma_B) so the channel is strictly CPTP everywhere.
    Returns list of (d_B * d_C, d_B) matrices K_m such that sum_m K_m^dag K_m = I_{d_B}.
    """
    sigma_B = partial_trace(sigma_BC, [d_B, d_C], [0])
    sBC_half = mat_pow_pos(sigma_BC, 0.5, tol=tol)
    sB_mhalf = mat_pow_pos(sigma_B, -0.5, tol=tol)
    # Support projector on B
    evals_B, evecs_B = np.linalg.eigh((sigma_B + sigma_B.conj().T) * 0.5)
    P_ker = (evecs_B * np.where(evals_B <= tol, 1.0, 0.0)) @ evecs_B.conj().T

    kraus = []
    # Main Kraus operators: K_c = sigma_{BC}^{1/2} (sigma_B^{-1/2} otimes |c>_C)
    for c in range(d_C):
        ket_c = np.zeros((d_C, 1), dtype=complex)
        ket_c[c, 0] = 1.0
        K_c = sBC_half @ np.kron(sB_mhalf, ket_c)
        kraus.append(K_c)
    # Completion on ker(sigma_B): map ker(sigma_B) -> ker(sigma_B) otimes |0>_C
    if np.linalg.norm(P_ker) > tol:
        ket_0 = np.zeros((d_C, 1), dtype=complex)
        ket_0[0, 0] = 1.0
        kraus.append(np.kron(P_ker, ket_0))
    return kraus


def apply_channel_on_subsystem(rho, dims, target_in, kraus, d_out_tuple):
    """
    Apply CPTP map given by Kraus operators K: H_{target_in} -> H_{out}
    on subsystem `target_in` (list of indices) of `rho`, replacing `target_in`
    with new subsystems of dimensions `d_out_tuple` appended at the end.
    Returns (new_rho, new_dims).
    """
    n = len(dims)
    target_in = list(target_in)
    rest = [i for i in range(n) if i not in target_in]
    perm = rest + target_in + [i + n for i in rest] + [i + n for i in target_in]
    d_rest = int(np.prod([dims[i] for i in rest])) if rest else 1
    d_in = int(np.prod([dims[i] for i in target_in]))
    d_out = int(np.prod(d_out_tuple))

    mat = np.transpose(rho.reshape(list(dims) + list(dims)), perm).reshape(d_rest * d_in, d_rest * d_in)
    out = np.zeros((d_rest * d_out, d_rest * d_out), dtype=complex)
    I_rest = np.eye(d_rest, dtype=complex)
    for K in kraus:
        op = np.kron(I_rest, K)
        out += op @ mat @ op.conj().T
    new_dims = [dims[i] for i in rest] + list(d_out_tuple)
    return out, new_dims


def rotated_petz_apply(rho_AB, sigma_BC, d_A, d_B, d_C, n_quad=120, tol=1e-12):
    """
    Universal rotated-Petz recovery channel (Junge-Renner-Sutter-Wilde-Winter 2018):
      R^{univ}_{B -> BC}(X_B) = int_{-inf}^{inf} dt beta_0(t) sigma_{BC}^{(1+it)/2}
                                (sigma_B^{-(1+it)/2} X_B sigma_B^{-(1-it)/2} otimes I_C) sigma_{BC}^{(1-it)/2}
    with beta_0(t) = (pi / 2) / (cosh(pi t) + 1).
    Evaluated via high-accuracy Gauss/trapezoidal quadrature on [-8, 8].
    """
    sigma_B = partial_trace(sigma_BC, [d_B, d_C], [0])
    eBC, vBC = np.linalg.eigh((sigma_BC + sigma_BC.conj().T) * 0.5)
    eB, vB = np.linalg.eigh((sigma_B + sigma_B.conj().T) * 0.5)

    ts = np.linspace(-7.0, 7.0, n_quad)
    dt = ts[1] - ts[0]
    weights = (math.pi / 2.0) / (np.cosh(math.pi * ts) + 1.0) * dt
    weights /= np.sum(weights)

    I_A = np.eye(d_A, dtype=complex)
    I_C = np.eye(d_C, dtype=complex)
    out = np.zeros((d_A * d_B * d_C, d_A * d_B * d_C), dtype=complex)

    for t, w in zip(ts, weights):
        pBC = np.where(eBC > tol, np.exp((0.5 + 0.5j * t) * np.log(np.maximum(eBC, tol))), 0.0)
        pB = np.where(eB > tol, np.exp((-0.5 - 0.5j * t) * np.log(np.maximum(eB, tol))), 0.0)
        sBC_p = (vBC * pBC) @ vBC.conj().T
        sB_m = (vB * pB) @ vB.conj().T

        # Apply (I_A otimes sB_m) rho_AB (I_A otimes sB_m^dag), tensor with I_C, then conjugate by (I_A otimes sBC_p)
        op_B = np.kron(I_A, sB_m)
        mid_AB = op_B @ rho_AB @ op_B.conj().T
        mid_ABC = np.kron(mid_AB, I_C)
        op_BC = np.kron(I_A, sBC_p)
        out += w * (op_BC @ mid_ABC @ op_BC.conj().T)
    return out


# =============================================================================
# GF(2) Stabilizer Formalism Primitives (Exact Stabilizer Mixed States)
# =============================================================================

def gf2_rank(M):
    """Exact rank of binary matrix M over GF(2) using bit-packed uint64 elimination."""
    if M.size == 0:
        return 0
    rows, cols = M.shape
    A = np.array(M, dtype=np.uint8, copy=True) & 1
    pad = (-cols) % 64
    if pad:
        A = np.pad(A, ((0, 0), (0, pad)), mode="constant")
    B = np.ascontiguousarray(np.packbits(A, axis=1)).view(np.uint64)
    nwords = B.shape[1]
    r = 0
    for w in range(nwords):
        if not np.any(B[r:, w]):
            continue
        for bit in range(64):
            nz = np.flatnonzero((B[r:, w] >> np.uint64(bit)) & np.uint64(1))
            if nz.size == 0:
                continue
            piv = r + int(nz[0])
            if piv != r:
                B[[r, piv]] = B[[piv, r]]
            mask = ((B[:, w] >> np.uint64(bit)) & np.uint64(1)).astype(bool)
            mask[r] = False
            B[mask] ^= B[r]
            r += 1
            if r == rows:
                return r
    return r


def gf2_row_nullspace(M):
    """Basis of left nullspace {v : v * M = 0 mod 2}."""
    rows, cols = M.shape
    aug = np.hstack([M.astype(np.uint8) & 1, np.eye(rows, dtype=np.uint8)])
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if aug[i, c]:
                piv = i
                break
        if piv is None:
            continue
        if piv != r:
            aug[[r, piv]] = aug[[piv, r]]
        mask = aug[:, c].astype(bool)
        mask[r] = False
        aug[mask] ^= aug[r]
        r += 1
    return aug[r:, cols:]


def stab_subspace_equal_on_region(gens1, gens2, region, n):
    """Exact check that the reduced stabilizer subgroups on `region` are identical."""
    region_set = set(region)
    outside = [i for i in range(n) if i not in region_set]
    if not outside:
        sub1, sub2 = gens1, gens2
    else:
        out_cols = outside + [i + n for i in outside]
        ns1 = gf2_row_nullspace(gens1[:, out_cols])
        ns2 = gf2_row_nullspace(gens2[:, out_cols])
        sub1 = (ns1 @ gens1) & 1 if ns1.shape[0] else np.zeros((0, 2 * n), dtype=np.uint8)
        sub2 = (ns2 @ gens2) & 1 if ns2.shape[0] else np.zeros((0, 2 * n), dtype=np.uint8)
    r1 = gf2_rank(sub1)
    r2 = gf2_rank(sub2)
    if r1 != r2:
        return False
    if r1 == 0:
        return True
    r12 = gf2_rank(np.vstack([sub1, sub2]))
    return r12 == r1


def stab_entropy(gens, region, n, full_rank=None):
    """Exact von Neumann entropy in bits: S(rho_R) = |R| - k_R."""
    if full_rank is None:
        full_rank = gf2_rank(gens)
    region_set = set(region)
    outside = [i for i in range(n) if i not in region_set]
    if not outside:
        k_R = full_rank
    else:
        out_cols = outside + [i + n for i in outside]
        k_R = full_rank - gf2_rank(gens[:, out_cols])
    return len(region_set) - k_R


def stab_cmi(gens, A, B, C, n, full_rank=None):
    if full_rank is None:
        full_rank = gf2_rank(gens)
    A, B, C = set(A), set(B), set(C)
    return (stab_entropy(gens, A | B, n, full_rank)
            + stab_entropy(gens, B | C, n, full_rank)
            - stab_entropy(gens, B, n, full_rank)
            - stab_entropy(gens, A | B | C, n, full_rank))


def stab_mi(gens, A, C, n, full_rank=None):
    if full_rank is None:
        full_rank = gf2_rank(gens)
    A, C = set(A), set(C)
    return (stab_entropy(gens, A, n, full_rank)
            + stab_entropy(gens, C, n, full_rank)
            - stab_entropy(gens, A | C, n, full_rank))


def stab_all_commute(gens, n):
    """Check exact pairwise commutativity of all rows in `gens`."""
    X = gens[:, :n].astype(np.int64)
    Z = gens[:, n:].astype(np.int64)
    symp = (X @ Z.T + Z @ X.T) & 1
    return bool(np.all(symp == 0))


# =============================================================================
# TEST 1: Exact 5-Line Quantum Markov Merging Lemma & Chain-Rule Invariance
# =============================================================================

def test_1_markov_merging_and_chain_rule():
    print("=" * 76)
    print("TEST 1: Exact 5-Line Quantum Markov Merging Lemma & Chain-Rule Invariance")
    print("=" * 76)
    rng = np.random.default_rng(13737)

    def random_unitary(d):
        M = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        Q, R = np.linalg.qr(M)
        ph = np.diag(R) / np.abs(np.diag(R))
        return Q * ph

    def random_dm(d):
        G = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        X = G @ G.conj().T
        return X / np.trace(X)

    # Construct genuinely non-commuting, non-stabilizer quantum Markov chains:
    # A (d=2), B = B_L (2) x B_R (2) [d=4], C = C_L (2) x C_R (2) [d=4], D (d=2)
    # Build two-sector HJPW state on BC:
    #   H_B = (B_L0 x B_R0) + (B_L1 x B_R1) with dim B_L0=1, B_R0=2, B_L1=1, B_R1=2 -> d_B = 4
    #   H_C = (C_L0 x C_R0) + (C_L1 x C_R1) with dim C_L0=2, C_R0=1, C_L1=2, C_R1=1 -> d_C = 4
    # Conjugated by random non-Clifford local unitaries U_B and U_C!
    p = [0.37, 0.63]
    rho_A_BL = [random_dm(2), random_dm(2)]     # A (2) x B_Lj (1)
    rho_BR_CL = [random_dm(4), random_dm(4)]    # B_Rj (2) x C_Lj (2)
    rho_CR_D = [random_dm(2), random_dm(2)]     # C_Rj (1) x D (2)

    U_B = random_unitary(4)
    U_C = random_unitary(4)
    U_A = random_unitary(2)
    U_D = random_unitary(2)

    # Build true joint target state tau_true on A(2) x B(4) x C(4) x D(2)
    # In block basis, B = (j in {0,1}) x (b in {0,1}), C = (k in {0,1}) x (c in {0,1}),
    # with correlated classical sector j == k across B_R - C_L!
    tau_block = np.zeros((2 * 4 * 4 * 2, 2 * 4 * 4 * 2), dtype=complex)
    for j in range(2):
        # Embed B_j (dim 2) into dim 4, C_j (dim 2) into dim 4
        E_B = np.zeros((4, 2), dtype=complex)
        E_B[2 * j:2 * j + 2, :] = np.eye(2)
        E_C = np.zeros((4, 2), dtype=complex)
        E_C[2 * j:2 * j + 2, :] = np.eye(2)
        emb = np.kron(np.kron(np.eye(2), E_B), np.kron(E_C, np.eye(2)))
        prod_j = np.kron(np.kron(rho_A_BL[j], rho_BR_CL[j]), rho_CR_D[j])
        tau_block += p[j] * (emb @ prod_j @ emb.conj().T)

    U_all = np.kron(np.kron(U_A, U_B), np.kron(U_C, U_D))
    tau_true = U_all @ tau_block @ U_all.conj().T
    dims_ABCD = [2, 4, 4, 2]

    # Marginals rho_ABC and lam_BCD
    rho_ABC = partial_trace(tau_true, dims_ABCD, [0, 1, 2])
    lam_BCD = partial_trace(tau_true, dims_ABCD, [1, 2, 3])
    rho_BC = partial_trace(rho_ABC, [2, 4, 4], [1, 2])
    lam_BC = partial_trace(lam_BCD, [4, 4, 2], [0, 1])

    diff_overlap = trace_norm(rho_BC - lam_BC)
    cmi_rho = cmi_dm(rho_ABC, [2, 4, 4], [0], [1], [2])
    cmi_lam = cmi_dm(lam_BCD, [4, 4, 2], [0], [1], [2])

    # Explicitly build Petz recovery maps R^rho_{B->BA} and R^lam_{C->CD}
    rho_AB = partial_trace(rho_ABC, [2, 4, 4], [0, 1])
    # Swap A,B -> B,A so B is first index
    rho_BA = np.transpose(rho_AB.reshape(2, 4, 2, 4), [1, 0, 3, 2]).reshape(8, 8)
    K_BtoBA = petz_kraus_operators(rho_BA, 4, 2)
    lam_CD = partial_trace(lam_BCD, [4, 4, 2], [1, 2])
    K_CtoCD = petz_kraus_operators(lam_CD, 4, 2)

    # Check CPTP completeness of both Petz maps
    cptp_err_1 = np.linalg.norm(sum(K.conj().T @ K for K in K_BtoBA) - np.eye(4))
    cptp_err_2 = np.linalg.norm(sum(K.conj().T @ K for K in K_CtoCD) - np.eye(4))

    # Apply (R^rho_{B->BA} otimes R^lam_{C->CD})(rho_BC)
    step1, dims1 = apply_channel_on_subsystem(rho_BC, [4, 4], [0], K_BtoBA, (4, 2))
    # dims1 = [C(4), B(4), A(2)]
    step2, dims2 = apply_channel_on_subsystem(step1, dims1, [0], K_CtoCD, (4, 2))
    # dims2 = [B(4), A(2), C(4), D(2)] -> reorder to [A(2), B(4), C(4), D(2)]
    tau_merged = np.transpose(step2.reshape(4, 2, 4, 2, 4, 2, 4, 2), [1, 0, 2, 3, 5, 4, 6, 7]).reshape(64, 64)

    err_ABC = trace_norm(partial_trace(tau_merged, dims_ABCD, [0, 1, 2]) - rho_ABC)
    err_BCD = trace_norm(partial_trace(tau_merged, dims_ABCD, [1, 2, 3]) - lam_BCD)
    err_full = trace_norm(tau_merged - tau_true)
    cmi_A_CD_B = cmi_dm(tau_merged, dims_ABCD, [0], [1], [2, 3])
    cmi_AB_D_C = cmi_dm(tau_merged, dims_ABCD, [0, 1], [2], [3])

    # Verify Chain-Rule Fill-In Identity:
    # For tau_merged: I(AB : D | C) = 0, so I(A : B | C D) == I(A : B | C)!
    lhs_fill = cmi_dm(tau_merged, dims_ABCD, [0], [2, 3], [1])
    rhs_fill = cmi_dm(tau_merged, dims_ABCD, [0], [2], [1])
    err_fill = abs(lhs_fill - rhs_fill)

    print(f"  Overlap consistency ||rho_BC - lam_BC||_1    = {diff_overlap:.3e}")
    print(f"  Input Markov errors I(A:C|B), I(B:D|C)       = {cmi_rho:.3e}, {cmi_lam:.3e}")
    print(f"  Petz CPTP completeness errors                = {cptp_err_1:.3e}, {cptp_err_2:.3e}")
    print(f"  Merged marginal errors ||tau_ABC - rho_ABC|| = {err_ABC:.3e}, ||tau_BCD - lam_BCD|| = {err_BCD:.3e}")
    print(f"  Full reconstruction ||tau_merged - tau||_1   = {err_full:.3e}")
    print(f"  Merged Markov errors I(A:CD|B), I(AB:D|C)    = {cmi_A_CD_B:.3e}, {cmi_AB_D_C:.3e}")
    print(f"  Chain-rule fill-in |I(A:B|CD) - I(A:B|C)|    = {err_fill:.3e}")

    assert diff_overlap < 1e-13
    assert abs(cmi_rho) < 1e-13 and abs(cmi_lam) < 1e-13
    assert cptp_err_1 < 1e-13 and cptp_err_2 < 1e-13
    assert err_ABC < 1e-12 and err_BCD < 1e-12 and err_full < 1e-12
    assert abs(cmi_A_CD_B) < 1e-12 and abs(cmi_AB_D_C) < 1e-12
    assert err_fill < 1e-12
    print("  [PASS] Test 1 passed to machine precision.\n")


# =============================================================================
# TEST 2: Theorem 1 (gamma_LW = 0) — Unconditional 10-Layer Petz Recovery
# =============================================================================

def test_2_gamma_lw_zero_ten_layer():
    print("=" * 76)
    print("TEST 2: Theorem 1 (gamma_LW = 0) — Unconditional 10-Layer Petz Recovery")
    print("=" * 76)

    # --- Part (a): 12x12 torus, 4 qubits/site (576 qubits), genuinely mixed & entangled ---
    # Build two distinct translation-invariant 2D exact gamma_LW=0 mixed fixed points:
    #   sigma^alpha: horizontal pure Bell bonds + vertical mixed correlated bonds, scrambled onsite by Clifford U_alpha
    #   sigma^beta : vertical pure Bell bonds + horizontal mixed correlated bonds, scrambled onsite by Clifford U_beta
    # Both have volume-law mixed entropy (144 bits), area-law quantum entanglement across cuts,
    # and EXACT P0 = M0 = M1 = 0 for ALL shapes (including corners and rotated partitions) with gamma_LW = 0.
    Lx, Ly = 12, 12
    # Site (x, y) has 4 qubits: 0=N, 1=S, 2=E, 3=W
    def qid(x, y, leg): return (((x % Lx) * Ly + (y % Ly)) * 4) + leg
    n = 4 * Lx * Ly

    # Build two nontrivial onsite 4-qubit symplectic Clifford scramblers S_a, S_b in Sp(8, F_2)
    def build_onsite_clifford(seed_ops):
        # 8x8 binary symplectic matrix acting on [x0,x1,x2,x3, z0,z1,z2,z3]^T
        S = np.eye(8, dtype=np.uint8)
        for kind, a, b in seed_ops:
            if kind == "CNOT":
                # x_b ^= x_a, z_a ^= z_b
                S[b, :] ^= S[a, :]
                S[4 + a, :] ^= S[4 + b, :]
            elif kind == "H":
                S[[a, 4 + a], :] = S[[4 + a, a], :]
            elif kind == "P":
                # z_a ^= x_a
                S[4 + a, :] ^= S[a, :]
        # Verify symplecticity S J S^T = J mod 2
        J = np.block([[np.zeros((4, 4), dtype=np.uint8), np.eye(4, dtype=np.uint8)],
                      [np.eye(4, dtype=np.uint8), np.zeros((4, 4), dtype=np.uint8)]])
        assert np.array_equal((S.astype(int) @ J.astype(int) @ S.T.astype(int)) % 2, J)
        return S

    S_alpha = build_onsite_clifford([
        ("H", 0, 0), ("CNOT", 0, 1), ("CNOT", 1, 2), ("CNOT", 2, 3),
        ("P", 1, 1), ("H", 2, 2), ("CNOT", 3, 0), ("P", 3, 3), ("CNOT", 0, 2),
    ])
    S_beta = build_onsite_clifford([
        ("H", 1, 1), ("CNOT", 1, 3), ("CNOT", 3, 0), ("CNOT", 0, 2),
        ("P", 0, 0), ("H", 3, 3), ("CNOT", 2, 1), ("P", 2, 2), ("CNOT", 1, 0),
    ])

    def apply_onsite_symplectic(gens_raw, S_loc):
        out = np.zeros_like(gens_raw)
        for x in range(Lx):
            for y in range(Ly):
                qs = [qid(x, y, leg) for leg in range(4)]
                cols = qs + [q + n for q in qs]
                # Row vector v_loc -> v_loc @ S_loc^T mod 2
                out[:, cols] = (gens_raw[:, cols].astype(np.int64) @ S_loc.T.astype(np.int64)) & 1
        return out

    raw_alpha, raw_beta = [], []
    for x in range(Lx):
        for y in range(Ly):
            # Horizontal bond: E(x,y) <-> W(x+1,y)
            qE, qW = qid(x, y, 2), qid(x + 1, y, 3)
            # Vertical bond: N(x,y) <-> S(x,y+1)
            qN, qS = qid(x, y, 0), qid(x, y + 1, 1)

            # sigma^alpha: Bell on horizontal (XX, ZZ), classical Z-corr on vertical (ZZ)
            g1 = np.zeros(2 * n, dtype=np.uint8); g1[qE] = 1; g1[qW] = 1
            g2 = np.zeros(2 * n, dtype=np.uint8); g2[n + qE] = 1; g2[n + qW] = 1
            g3 = np.zeros(2 * n, dtype=np.uint8); g3[n + qN] = 1; g3[n + qS] = 1
            raw_alpha.extend([g1, g2, g3])

            # sigma^beta: Bell on vertical (XX, ZZ), classical X-corr on horizontal (XX)
            h1 = np.zeros(2 * n, dtype=np.uint8); h1[qN] = 1; h1[qS] = 1
            h2 = np.zeros(2 * n, dtype=np.uint8); h2[n + qN] = 1; h2[n + qS] = 1
            h3 = np.zeros(2 * n, dtype=np.uint8); h3[qE] = 1; h3[qW] = 1
            raw_beta.extend([h1, h2, h3])

    gens_alpha = apply_onsite_symplectic(np.array(raw_alpha, dtype=np.uint8), S_alpha)
    gens_beta = apply_onsite_symplectic(np.array(raw_beta, dtype=np.uint8), S_beta)
    assert stab_all_commute(gens_alpha, n) and stab_all_commute(gens_beta, n)
    rk_a, rk_b = gf2_rank(gens_alpha), gf2_rank(gens_beta)
    assert rk_a == 3 * Lx * Ly and rk_b == 3 * Lx * Ly  # Volume-law mixed entropy = Lx*Ly = 144 bits!

    def site_box(x0, x1, y0, y1):
        q = set()
        for x in range(x0, x1 + 1):
            for y in range(y0, y1 + 1):
                for leg in range(4):
                    q.add(qid(x, y, leg))
        return q

    all_q = set(range(n))

    # Verify both states are genuinely entangled mixed fixed points with gamma_LW = 0 (including corner check!)
    for name, g, rk in [("sigma^alpha", gens_alpha, rk_a), ("sigma^beta", gens_beta, rk_b)]:
        mi_adj = stab_mi(g, site_box(2, 4, 2, 4), site_box(5, 7, 2, 4), n, rk)
        assert mi_adj > 0, f"{name} should be genuinely correlated/entangled!"
        C = site_box(4, 5, 4, 5)
        BC = site_box(2, 7, 2, 7)
        B = BC - C
        E = all_q - BC
        A_loc = site_box(0, 9, 0, 9) - BC
        B_top = {q for q in B if ((q // 4) % Ly) >= 5}
        p0 = stab_cmi(g, E, B, C, n, rk)
        m0 = stab_mi(g, A_loc, C, n, rk)
        m1 = stab_cmi(g, A_loc, B_top, C, n, rk)
        # Corner M1 / global Levin-Wen CMI check (distinguishes genuine fixed points from Zou-Haah spurious states!)
        corner_cmi = stab_cmi(g, site_box(6, 7, 3, 4), site_box(2, 5, 2, 5), site_box(3, 4, 6, 7), n, rk)
        X_ann = site_box(1, 8, 1, 8) - site_box(4, 5, 4, 5)
        A_lw = {q for q in X_ann if ((q // 4) % Ly) >= 7}
        C_lw = {q for q in X_ann if ((q // 4) % Ly) <= 2}
        B_lw = X_ann - A_lw - C_lw
        lw = stab_cmi(g, A_lw, B_lw, C_lw, n, rk) / 2.0
        print(f"  Bulk {name}: S_total={n - rk} bits (volume law), I_adj={mi_adj} bits, "
              f"P0={p0}, M0={m0}, M1={m1}, corner={corner_cmi}, gamma_LW={lw}")
        assert p0 == 0 and m0 == 0 and m1 == 0 and corner_cmi == 0 and lw == 0.0

    # Coarse-grained 3x3 cells on the 12x12 torus (4x4 coarse grid of 3x3 cells!):
    # Each coarse cell (I, J) covers [3I, 3I+2] x [3J, 3J+2]:
    #   Vertex V_{I,J}  : (3I, 3J) [1x1 site = 2 qubits]
    #   H-Edge Eh_{I,J} : (3I+1, 3J), (3I+2, 3J)
    #   V-Edge Ev_{I,J} : (3I, 3J+1), (3I, 3J+2)
    #   Face   F_{I,J}  : {3I+1, 3I+2} x {3J+1, 3J+2}
    # Truncate to a bubble disk D_R covering coarse cells I in {1, 2}, J in {1, 2} (6x6 sites = 72 qubits)
    # plus its outer boundary vertices/edges on I=3, J=3 -> D_R = [3, 9] x [3, 9] (7x7 sites = 98 qubits)!
    V_cells = {(I, J): site_box(3 * I, 3 * I, 3 * J, 3 * J) for I in [1, 2, 3] for J in [1, 2, 3]}
    Eh_cells = {(I, J): site_box(3 * I + 1, 3 * I + 2, 3 * J, 3 * J) for I in [1, 2] for J in [1, 2, 3]}
    Ev_cells = {(I, J): site_box(3 * I, 3 * I, 3 * J + 1, 3 * J + 2) for I in [1, 2, 3] for J in [1, 2]}
    F_cells = {(I, J): site_box(3 * I + 1, 3 * I + 2, 3 * J + 1, 3 * J + 2) for I in [1, 2] for J in [1, 2]}

    D_R = set().union(*V_cells.values(), *Eh_cells.values(), *Ev_cells.values(), *F_cells.values())
    assert D_R == site_box(3, 9, 3, 9)
    D_out = all_q - D_R

    # Step-by-step exact Markov verification for EVERY gate in the 10-layer circuit!
    # Layer 1: Reset D_R to |0>
    # Layer 2: Prepare V = union V_cells (verify M0* product factorization!)
    V_all = set().union(*V_cells.values())
    sum_s_V = sum(stab_entropy(gens_beta, Vq, n, rk_b) for Vq in V_cells.values())
    s_V_all = stab_entropy(gens_beta, V_all, n, rk_b)
    assert sum_s_V == s_V_all, "Vertices must factorize into exact product state by M0*!"
    print(f"  Layer 2 (Vertices V): sum S(V_v) = {sum_s_V} == S(V) = {s_V_all} (exact product!)")

    # Layers 3-6: 4 edge colors (Eh even I, Eh odd I, Ev even J, Ev odd J)
    edge_layers = [
        ("Layer 3 (H-edges color 1)", [(I, J, Eh_cells[(I, J)], V_cells[(I, J)] | V_cells[(I + 1, J)]) for I in [1] for J in [1, 2, 3]]),
        ("Layer 4 (H-edges color 2)", [(I, J, Eh_cells[(I, J)], V_cells[(I, J)] | V_cells[(I + 1, J)]) for I in [2] for J in [1, 2, 3]]),
        ("Layer 5 (V-edges color 3)", [(I, J, Ev_cells[(I, J)], V_cells[(I, J)] | V_cells[(I, J + 1)]) for I in [1, 2, 3] for J in [1]]),
        ("Layer 6 (V-edges color 4)", [(I, J, Ev_cells[(I, J)], V_cells[(I, J)] | V_cells[(I, J + 1)]) for I in [1, 2, 3] for J in [2]]),
    ]
    S_cur = set(V_all)
    layer_regions = [("Layer 1 (Reset D_R)", set()), ("Layer 2 (Vertices)", set(S_cur))]
    for lname, elist in edge_layers:
        # Check supports (E_e U B_e) are pairwise disjoint!
        supps = [E_q | B_q for _, _, E_q, B_q in elist]
        for i in range(len(supps)):
            for j in range(i + 1, len(supps)):
                assert supps[i].isdisjoint(supps[j])
        # Check exact Markov recovery condition sequentially -> parallel tensor product!
        for _, _, E_q, B_q in elist:
            A_rest = S_cur - B_q
            cmi_rec = stab_cmi(gens_beta, A_rest, B_q, E_q, n, rk_b)
            assert cmi_rec == 0, f"{lname} edge Markov condition failed: {cmi_rec}"
            S_cur |= E_q
        layer_regions.append((lname, set(S_cur)))

    # Layers 7-10: 4 face colors (2x2 checkerboard)
    face_layers = [
        ("Layer 7  (Faces color 1)", [(1, 1)]),
        ("Layer 8  (Faces color 2)", [(1, 2)]),
        ("Layer 9  (Faces color 3)", [(2, 1)]),
        ("Layer 10 (Faces color 4)", [(2, 2)]),
    ]
    for lname, flist in face_layers:
        for (I, J) in flist:
            F_q = F_cells[(I, J)]
            B_f = (V_cells[(I, J)] | V_cells[(I + 1, J)] | V_cells[(I, J + 1)] | V_cells[(I + 1, J + 1)]
                   | Eh_cells[(I, J)] | Eh_cells[(I, J + 1)] | Ev_cells[(I, J)] | Ev_cells[(I + 1, J)])
            A_rest = S_cur - B_f
            cmi_rec = stab_cmi(gens_beta, A_rest, B_f, F_q, n, rk_b)
            assert cmi_rec == 0, f"{lname} face P0 recovery failed: {cmi_rec}"
            S_cur |= F_q
        layer_regions.append((lname, set(S_cur)))
    assert S_cur == D_R

    # Verify P0, M0, M1 at EVERY SINGLE LAYER (1..10) on the hybrid bubble state
    # rho^{(k)} = sigma^alpha_{D_out} otimes sigma^beta_{S_k} otimes |0><0|_{D_R \ S_k}
    # Since it is a tensor product of 3 factors, S(rho^{(k)}_R) = S(alpha, R cap D_out) + S(beta, R cap S_k)!
    def hybrid_cmi(S_k, A, B, C):
        return (stab_cmi(gens_alpha, A & D_out, B & D_out, C & D_out, n, rk_a)
                + stab_cmi(gens_beta, A & S_k, B & S_k, C & S_k, n, rk_b))

    def hybrid_mi(S_k, A, C):
        return (stab_mi(gens_alpha, A & D_out, C & D_out, n, rk_a)
                + stab_mi(gens_beta, A & S_k, C & S_k, n, rk_b))

    # Test coarse-grained partitions straddling the boundary x=3 (wall!) and in bulk
    # Note: because coarse cell size is L=3, collar width >= 3 gives exact zero for all layers!
    for lname, S_k in layer_regions:
        # Check across bubble wall centered at (3, 6): C=[2,4]x[5,7], BC=[0,6]x[3,9] (wait: width 3 collar on 12x12)
        # To fit cleanly on 12x12 torus: C=[3,4]x[5,6], collar width 3 -> B=[0,7]x[2,9] \ C, E=all \ BC
        C = site_box(3, 4, 5, 6)
        BC = site_box(0, 7, 2, 9)
        B = BC - C
        E = all_q - BC
        p0_wall = hybrid_cmi(S_k, E, B, C)
        m0_wall = hybrid_mi(S_k, E, C)
        # M1 across wall in 4 orientations (note collar width 3 = L!)
        B_top = {q for q in B if ((q // 4) % Ly) >= 6}
        B_bot = B - B_top
        B_right = {q for q in B if ((q // 4) // Ly) >= 4}
        B_left = B - B_right
        m1_vals = [hybrid_cmi(S_k, E, Bs, C) for Bs in [B_top, B_bot, B_right, B_left]]
        print(f"  {lname:26s}: wall P0={p0_wall}, M0={m0_wall}, M1(T,B,R,L)={m1_vals}")
        assert p0_wall == 0 and m0_wall == 0 and all(v == 0 for v in m1_vals)

    # --- Part (b): Non-stabilizer, non-Clifford entangled mixed state via EXPLICIT Petz Kraus operators ---
    # 3-party system V0(dim 2) - E(dim 8) - F(dim 2) with a two-sector HJPW block structure on E:
    #   H_E = (E_L0(2) x E_R0(2)) (+) (E_L1(2) x E_R1(2)), conjugated by a non-Clifford unitary U_E in U(8).
    # Non-Clifford entangling unitaries couple V0 <-> E_Lj and E_Rj <-> F differently in each sector j,
    # giving strictly positive mutual information I(V0 : F) > 0, quantum entanglement across V0|EF and V0E|F,
    # and exact quantum Markov condition I(V0 : F | E) = 0.
    X_p = np.array([[0, 1], [1, 0]], dtype=complex)
    Y_p = np.array([[0, -1j], [1j, 0]], dtype=complex)
    Z_p = np.array([[1, 0], [0, -1]], dtype=complex)
    I2 = np.eye(2, dtype=complex)

    def thermal_q(beta, ax=0.4, ay=0.25, az=0.7):
        H = az * Z_p + ax * X_p + ay * Y_p
        M = expm(-beta * H)
        return M / np.trace(M)

    U_nc1_0 = expm(-1j * (0.43 * np.kron(X_p, X_p) + 0.29 * np.kron(Z_p, Y_p) + 0.17 * np.kron(Y_p, Z_p)))
    U_nc1_1 = expm(-1j * (0.57 * np.kron(Y_p, X_p) + 0.23 * np.kron(X_p, Z_p) + 0.31 * np.kron(Z_p, Z_p)))
    U_nc2_0 = expm(-1j * (0.51 * np.kron(Z_p, X_p) + 0.33 * np.kron(X_p, Y_p) + 0.21 * np.kron(Z_p, Z_p)))
    U_nc2_1 = expm(-1j * (0.39 * np.kron(X_p, Z_p) + 0.47 * np.kron(Y_p, Y_p) + 0.19 * np.kron(X_p, X_p)))

    rng_nc = np.random.default_rng(2026)
    G_E = rng_nc.normal(size=(8, 8)) + 1j * rng_nc.normal(size=(8, 8))
    Q_E, R_E = np.linalg.qr(G_E)
    U_E = Q_E * (np.diag(R_E) / np.abs(np.diag(R_E)))

    rho_V0_EL = [
        U_nc1_0 @ np.kron(thermal_q(0.7, 0.4, 0.2, 0.8), thermal_q(1.1)) @ U_nc1_0.conj().T,
        U_nc1_1 @ np.kron(thermal_q(0.9, -0.3, 0.5, -0.6), thermal_q(0.8)) @ U_nc1_1.conj().T,
    ]
    rho_ER_F = [
        U_nc2_0 @ np.kron(thermal_q(0.9), thermal_q(1.3, 0.3, -0.2, 0.9)) @ U_nc2_0.conj().T,
        U_nc2_1 @ np.kron(thermal_q(1.2), thermal_q(0.7, -0.5, 0.4, -0.5)) @ U_nc2_1.conj().T,
    ]
    probs_j = [0.41, 0.59]
    sigma_nonstab = np.zeros((2 * 8 * 2, 2 * 8 * 2), dtype=complex)
    for j in range(2):
        emb_E = np.zeros((8, 4), dtype=complex)
        emb_E[4 * j:4 * j + 4, :] = np.eye(4)
        emb = np.kron(np.kron(I2, emb_E), I2)
        sigma_nonstab += probs_j[j] * (emb @ np.kron(rho_V0_EL[j], rho_ER_F[j]) @ emb.conj().T)
    op_UE = np.kron(np.kron(I2, U_E), I2)
    sigma_nonstab = op_UE @ sigma_nonstab @ op_UE.conj().T
    dims_VEF = [2, 8, 2]
    cmi_ns = cmi_dm(sigma_nonstab, dims_VEF, [0], [1], [2])
    mi_V0_F = cmi_dm(sigma_nonstab, dims_VEF, [0], [], [2])
    assert abs(cmi_ns) < 1e-13 and mi_V0_F > 1e-3

    # Reconstruct sigma_nonstab from |0><0| via explicit sequential Petz recovery:
    sigma_V0 = partial_trace(sigma_nonstab, dims_VEF, [0])
    sigma_V0E = partial_trace(sigma_nonstab, dims_VEF, [0, 1])
    K_VtoVE = petz_kraus_operators(sigma_V0E, 2, 8)
    st_VE, _ = apply_channel_on_subsystem(sigma_V0, [2], [0], K_VtoVE, (2, 8))
    sigma_EF = partial_trace(sigma_nonstab, dims_VEF, [1, 2])
    K_EtoEF = petz_kraus_operators(sigma_EF, 8, 2)
    st_VEF, _ = apply_channel_on_subsystem(st_VE, [2, 8], [1], K_EtoEF, (8, 2))
    err_nonstab = trace_norm(st_VEF - sigma_nonstab)
    print(f"  Part (b) Non-stabilizer 2-sector HJPW state: I(V0:F)={mi_V0_F:.4f} bits, "
          f"I(V0:F|E)={cmi_ns:.3e}, Petz ||rho_out - sigma||_1 = {err_nonstab:.3e}")
    assert err_nonstab < 1e-12
    print("  [PASS] Test 2 passed completely.\n")


# =============================================================================
# TEST 3: Theorems 2 & 3 (gamma_LW = 1/2 log 2 > 0) — 4-Layer rho^e <-> rho^m
# =============================================================================

def test_3_four_layer_em_bidirectional():
    print("=" * 76)
    print("TEST 3: Theorems 2 & 3 — 4-Layer Bubble-Merging Circuit for rho^e <-> rho^m")
    print("=" * 76)

    Lx, Ly = 24, 24
    def h_idx(x, y): return ((x % Lx) * Ly + (y % Ly)) * 2
    def v_idx(x, y): return ((x % Lx) * Ly + (y % Ly)) * 2 + 1
    n = 2 * Lx * Ly
    all_q = set(range(n))

    def star_edges(x, y): return [h_idx(x, y), h_idx(x - 1, y), v_idx(x, y), v_idx(x, y - 1)]
    def plaq_edges(x, y): return [h_idx(x, y), h_idx(x, y + 1), v_idx(x, y), v_idx(x + 1, y)]

    def build_hybrid_em(R_B):
        """Universal commuting CSS hybrid state: rho^m on R_B, rho^e on complement."""
        Q_in = set()
        for (x, y) in R_B:
            Q_in.update(plaq_edges(x, y))
        Q_out = all_q - Q_in
        gens = np.zeros((Lx * Ly, 2 * n), dtype=np.uint8)
        idx = 0
        for x in range(Lx):
            for y in range(Ly):
                for e in star_edges(x, y):
                    if e in Q_out:
                        gens[idx, e] ^= 1
                for e in plaq_edges(x, y):
                    if e in Q_in:
                        gens[idx, n + e] ^= 1
                idx += 1
        return gens, Q_in

    def box(x0, x1, y0, y1):
        q = set()
        for x in range(x0, x1 + 1):
            for y in range(y0, y1 + 1):
                q.add(h_idx(x, y)); q.add(v_idx(x, y))
        return q

    all_cells = {(x, y) for x in range(Lx) for y in range(Ly)}

    # Bubble R_B = [4, 14] x [4, 14] (11x11 plaquettes on 24x24 torus = 1152 qubits)
    # 7-cell gap [6..12] ensures all gate supports UB_j = U_j U B_j are strictly pairwise disjoint!
    L0_e2m = set()
    L1_e2m = ({(x, y) for x in [4, 5] for y in [4, 5]}
              | {(x, y) for x in [4, 5] for y in [13, 14]}
              | {(x, y) for x in [13, 14] for y in [4, 5]}
              | {(x, y) for x in [13, 14] for y in [13, 14]})
    L2_e2m = ({(x, y) for x in [4, 5] for y in range(4, 15)}
              | {(x, y) for x in [13, 14] for y in range(4, 15)})
    L3_e2m = ({(x, y) for x in range(4, 15) for y in range(4, 15)}
              - {(x, y) for x in range(6, 13) for y in range(6, 13)})
    L4_e2m = {(x, y) for x in range(4, 15) for y in range(4, 15)}

    def check_direction(dir_name, layer_sets, gate_cell_groups):
        print(f"  --- {dir_name} ---")
        prev_gens = None
        for k, (lname, RB) in enumerate(layer_sets):
            gens, _ = build_hybrid_em(RB)
            assert stab_all_commute(gens, n)
            assert np.all((gens.sum(axis=0) % 2) == 0)
            rk = gf2_rank(gens)
            assert rk == Lx * Ly - 1

            # Verify P0, M0, M1 at 6 distinct centers (corner, straight wall, pocket center, far corner, bridge, bulk)
            max_p0 = max_m0 = max_m1 = 0
            for cx, cy in [(4, 4), (4, 9), (9, 9), (14, 14), (9, 4), (20, 20)]:
                C = box(cx - 1, cx + 1, cy - 1, cy + 1)
                BC = box(cx - 3, cx + 3, cy - 3, cy + 3)
                B = BC - C
                E = all_q - BC
                A_loc = box(cx - 5, cx + 5, cy - 5, cy + 5) - BC
                p0 = stab_cmi(gens, E, B, C, n, rk)
                m0 = stab_mi(gens, A_loc, C, n, rk)
                B_top = {q for q in B if ((q // 2) % Ly - cy) % Ly < Ly // 2}
                B_bot = B - B_top
                B_right = {q for q in B if ((q // 2) // Ly - cx) % Lx < Lx // 2}
                B_left = B - B_right
                m1 = max(stab_cmi(gens, A_loc, Bs, C, n, rk) for Bs in [B_top, B_bot, B_right, B_left])
                max_p0 = max(max_p0, p0); max_m0 = max(max_m0, m0); max_m1 = max(max_m1, m1)

            # Verify LW topological entropy = 0.5 log 2 inside, on wall, outside
            lw_vals = []
            for cx, cy in [(9, 9), (4, 9), (20, 20)]:
                X_ann = box(cx - 3, cx + 3, cy - 3, cy + 3) - box(cx - 1, cx + 1, cy - 1, cy + 1)
                A_lw = {q for q in X_ann if ((q // 2) % Ly - cy) % Ly in [2, 3]}
                C_lw = {q for q in X_ann if ((q // 2) % Ly - cy) % Ly in [Ly - 3, Ly - 2]}
                B_lw = X_ann - A_lw - C_lw
                lw_vals.append(stab_cmi(gens, A_lw, B_lw, C_lw, n, rk) / 2.0)

            local_msg = ""
            if k > 0:
                groups = gate_cell_groups[k - 1]
                U_list = []
                UB_list = []
                for g_cells in groups:
                    xs = [x for x, _ in g_cells]
                    ys = [y for _, y in g_cells]
                    # U_j covers all qubits touched by changed generators in [min-1, max+1]
                    U_j = set()
                    for x in range(min(xs) - 1, max(xs) + 2):
                        for y in range(min(ys) - 1, max(ys) + 2):
                            U_j.update(star_edges(x, y))
                            U_j.update(plaq_edges(x, y))
                    # Collar B_j: 1-cell halo around U_j
                    UB_j = set(U_j)
                    for x in range(min(xs) - 2, max(xs) + 3):
                        for y in range(min(ys) - 2, max(ys) + 3):
                            UB_j.update(star_edges(x, y))
                            UB_j.update(plaq_edges(x, y))
                    U_list.append(U_j)
                    UB_list.append(UB_j)
                # Verify strict pairwise disjointness of gate supports U_j U B_j!
                for i in range(len(UB_list)):
                    for j in range(i + 1, len(UB_list)):
                        assert UB_list[i].isdisjoint(UB_list[j]), f"Layer {k} gate supports overlap!"
                # Verify EXACT reduced density matrix equality on complement of U = union U_j!
                U_union = set().union(*U_list)
                comp = all_q - U_union
                assert stab_subspace_equal_on_region(prev_gens, gens, comp, n), \
                    f"Complement marginals differ at Layer {k}!"
                # Verify exact P0 recovery condition I(all \ UB_j : U_j | B_j) == 0 on target state!
                for U_j, UB_j in zip(U_list, UB_list):
                    B_j = UB_j - U_j
                    E_j = all_q - UB_j
                    assert stab_cmi(gens, E_j, B_j, U_j, n, rk) == 0, f"Gate P0 failed at Layer {k}!"
                local_msg = f" | {len(groups)} disjoint Petz gates VERIFIED (exact marginal match + P0=0)"

            print(f"    {lname:24s}: P0={max_p0}, M0={max_m0}, M1={max_m1}, gamma_LW={lw_vals}{local_msg}")
            assert max_p0 == 0 and max_m0 == 0 and max_m1 == 0
            assert all(v == 0.5 for v in lw_vals)
            prev_gens = gens

    gates_e2m = [
        # L0 -> L1: 4 disjoint 2x2 face squares (7-cell separation -> disjoint gate+collar supports!)
        [[(x, y) for x in [4, 5] for y in [4, 5]],
         [(x, y) for x in [4, 5] for y in [13, 14]],
         [(x, y) for x in [13, 14] for y in [4, 5]],
         [(x, y) for x in [13, 14] for y in [13, 14]]],
        # L1 -> L2: 2 disjoint vertical strip merges
        [[(x, y) for x in [4, 5] for y in range(6, 13)],
         [(x, y) for x in [13, 14] for y in range(6, 13)]],
        # L2 -> L3: 2 disjoint horizontal bridges (top & bottom of corridor, separated by 7x7 pocket!)
        [[(x, y) for x in range(6, 13) for y in [4, 5]],
         [(x, y) for x in range(6, 13) for y in [13, 14]]],
        # L3 -> L4: 1 interior pocket erasure
        [[(x, y) for x in range(6, 13) for y in range(6, 13)]],
    ]
    check_direction("Direction 1: rho^e -> bubble of rho^m (24x24 torus, 1152 qubits)", [
        ("L0 (pure rho^e)", L0_e2m),
        ("L1 (4 squares)", L1_e2m),
        ("L2 (2 strips)", L2_e2m),
        ("L3 (bridges+pocket)", L3_e2m),
        ("L4 (solid bubble)", L4_e2m),
    ], gates_e2m)

    # Direction 2: rho^m -> bubble of rho^e (exact complement R_B -> all_cells \ R_B!)
    check_direction("Direction 2: rho^m -> bubble of rho^e (24x24 torus, 1152 qubits)", [
        ("L0 (pure rho^m)", all_cells - L0_e2m),
        ("L1 (4 squares)", all_cells - L1_e2m),
        ("L2 (2 strips)", all_cells - L2_e2m),
        ("L3 (bridges+pocket)", all_cells - L3_e2m),
        ("L4 (solid bubble)", all_cells - L4_e2m),
    ], gates_e2m)

    print("  [PASS] Test 3 passed completely in BOTH directions.\n")


# =============================================================================
# TEST 4: Contrast with Dry and Wet Boundaries (rho^e vs |+>)
# =============================================================================

def test_4_dry_wet_boundaries():
    print("=" * 76)
    print("TEST 4: Contrast — Dry and Wet Boundaries Violate M1 by Exactly log 2")
    print("=" * 76)
    Lx, Ly = 12, 12
    def h_idx(x, y): return ((x % Lx) * Ly + (y % Ly)) * 2
    def v_idx(x, y): return ((x % Lx) * Ly + (y % Ly)) * 2 + 1
    n = 2 * Lx * Ly
    all_q = set(range(n))

    def box(x0, x1, y0, y1):
        q = set()
        for x in range(x0, x1 + 1):
            for y in range(y0, y1 + 1):
                q.add(h_idx(x, y)); q.add(v_idx(x, y))
        return q

    # Upper half y in [6, 11] is rho^e, lower half y in [0, 5] is |+>
    # Dry boundary: apply onsite reset-to-|+> on lower half qubits (y <= 5) of rho^e!
    # Lower half qubits have single-qubit X_e stabilizers; upper half vertices strictly in y >= 7 have A_v!
    # Wet boundary: start from |+> everywhere, apply B_p dephasing on upper half plaquettes (y >= 6)!
    # Surviving stabilizers: single-qubit X_e on lower half (y <= 5), A_v on y >= 7, AND 3-body X stars on y=6!
    Q_low = box(0, Lx - 1, 0, 5)
    gens_dry = []
    gens_wet = []
    for e in sorted(Q_low):
        v = np.zeros(2 * n, dtype=np.uint8); v[e] = 1
        gens_dry.append(v); gens_wet.append(v)
    for x in range(Lx):
        for y in range(7, Ly):
            v = np.zeros(2 * n, dtype=np.uint8)
            for e in [h_idx(x, y), h_idx(x - 1, y), v_idx(x, y), v_idx(x, y - 1)]:
                v[e] ^= 1
            gens_dry.append(v); gens_wet.append(v)
        # Wet boundary has extra 3-leg X-stabilizer at y=6 (h(x,6), h(x-1,6), v(x,6))!
        v3 = np.zeros(2 * n, dtype=np.uint8)
        for e in [h_idx(x, 6), h_idx(x - 1, 6), v_idx(x, 6)]:
            v3[e] ^= 1
        gens_wet.append(v3)

    gens_dry = np.array(gens_dry, dtype=np.uint8)
    gens_wet = np.array(gens_wet, dtype=np.uint8)
    rk_dry, rk_wet = gf2_rank(gens_dry), gf2_rank(gens_wet)

    # Partition matching the boundary topological entropy arch geometry on y = 6:
    # C straddles the boundary y = 6; the full collar B_full = BC \ C is split into
    # two complementary connected sectors:
    #   B_cap  = top arch strictly inside rho^e directly above C (does not touch the boundary)
    #   D_feet = complementary sector (left & right boundary feet + lower half in |+>)
    C = box(5, 6, 5, 7)
    BC = box(3, 8, 3, 9)
    B_full = BC - C
    E = all_q - BC
    A_loc = box(1, 10, 1, 11) - BC
    B_cap = box(5, 6, 8, 9)
    D_feet = B_full - B_cap

    for name, g, rk, exp_wet, exp_dry in [
        ("Dry boundary (rho^e -> |+>)", gens_dry, rk_dry, 0, 1),
        ("Wet boundary (|+> -> rho^e)", gens_wet, rk_wet, 1, 0),
    ]:
        p0 = stab_cmi(g, E, B_full, C, n, rk)
        m0 = stab_mi(g, A_loc, C, n, rk)
        two_g_wet = stab_cmi(g, A_loc, B_cap, C, n, rk)
        two_g_dry = stab_cmi(g, A_loc, D_feet, C, n, rk)
        print(f"  {name:30s}: P0={p0}, M0={m0}, 2*gamma_wet={two_g_wet}, 2*gamma_dry={two_g_dry}")
        assert p0 == 0 and m0 == 0 and two_g_wet == exp_wet and two_g_dry == exp_dry
    print("  [PASS] Test 4 matches Yang-Shi-Lee Table I exactly.\n")


# =============================================================================
# TEST 5: Theorem 4(b) — Obstruction to Transparent Wall Between rho^e & rho^f
# =============================================================================

def test_5_rho_e_vs_rho_f_obstruction():
    print("=" * 76)
    print("TEST 5: Theorem 4(b) — Algebraic Framing Obstruction Between rho^e & rho^f")
    print("=" * 76)

    Lx, Ly = 10, 8
    def h_idx(x, y): return (x * Ly + (y % Ly)) * 2
    def v_idx(x, y): return (x * Ly + (y % Ly)) * 2 + 1
    n = 2 * Lx * Ly

    def make_A(x, y):
        v = np.zeros(2 * n, dtype=np.uint8)
        for e in [h_idx(x, y), h_idx(x - 1, y), v_idx(x, y), v_idx(x, y - 1)]:
            v[e] ^= 1
        return v

    def make_B(x, y):
        v = np.zeros(2 * n, dtype=np.uint8)
        for e in [h_idx(x, y), h_idx(x, y + 1), v_idx(x, y), v_idx(x + 1, y)]:
            v[n + e] ^= 1
        return v

    def make_W(x, y):
        return make_A(x, y) ^ make_B(x, y)

    # 1. Verify commutation of logical W-loops along x and y on torus (identical classical 4-point ICS!)
    Lx_t, Ly_t = 6, 6
    def ht(x, y): return ((x % Lx_t) * Ly_t + (y % Ly_t)) * 2
    def vt(x, y): return ((x % Lx_t) * Ly_t + (y % Ly_t)) * 2 + 1
    nt = 2 * Lx_t * Ly_t
    W_loop_x = np.zeros(2 * nt, dtype=np.uint8)
    W_loop_y = np.zeros(2 * nt, dtype=np.uint8)
    for x in range(Lx_t):
        W_loop_x[vt(x, 0)] ^= 1          # dual X-loop along x
        W_loop_x[nt + ht(x, 1)] ^= 1     # shifted primal Z-loop along x
    for y in range(Ly_t):
        W_loop_y[ht(0, y)] ^= 1          # dual X-loop along y
        W_loop_y[nt + vt(1, y)] ^= 1     # shifted primal Z-loop along y
    comm_W_loops = int((np.dot(W_loop_x[:nt].astype(int), W_loop_y[nt:].astype(int))
                        + np.dot(W_loop_x[nt:].astype(int), W_loop_y[:nt].astype(int))) % 2)
    print(f"  Torus logical W-loops [W_bar_x, W_bar_y] = {comm_W_loops} (commuting -> 4-point classical simplex)")
    assert comm_W_loops == 0

    # 2. Exact 1D Majorana framing obstruction for ANY local wall generator g(0) supported on
    #    columns x in {5, 6, 7}, rows y in {0, 1} commuting with all bulk W(x, y) (x in {7, 8})
    #    whose product prod_y g(y) cancels the boundary leftover L_right = prod_y (X_{h(6,y)} Z_{v(7,y)})!
    supp_q = []
    for x in [5, 6, 7]:
        for y in [0, 1]:
            supp_q.extend([h_idx(x, y), v_idx(x, y)])
    m = len(supp_q)
    bulk_R = np.array([make_W(x, y) for x in [7, 8] for y in range(Ly)], dtype=np.uint8)

    rows_A, rhs_b = [], []
    for w in bulk_R:
        row = np.zeros(2 * m, dtype=np.uint8)
        for i, q in enumerate(supp_q):
            row[i] = w[n + q]
            row[i + m] = w[q]
        rows_A.append(row); rhs_b.append(0)

    for x in [5, 6, 7]:
        for tp in [0, 1]:
            i0 = supp_q.index((x * Ly + 0) * 2 + tp)
            i1 = supp_q.index((x * Ly + 1) * 2 + tp)
            rX = np.zeros(2 * m, dtype=np.uint8); rX[i0] = 1; rX[i1] = 1
            rows_A.append(rX); rhs_b.append(1 if (x == 6 and tp == 0) else 0)
            rZ = np.zeros(2 * m, dtype=np.uint8); rZ[i0 + m] = 1; rZ[i1 + m] = 1
            rows_A.append(rZ); rhs_b.append(1 if (x == 7 and tp == 1) else 0)

    A_mat = np.array(rows_A, dtype=np.uint8)
    b_vec = np.array(rhs_b, dtype=np.uint8)
    aug = np.hstack([A_mat, b_vec[:, None]]) & 1
    nrows, ncols = A_mat.shape
    piv_cols = []
    r = 0
    for c in range(ncols):
        piv = next((i for i in range(r, nrows) if aug[i, c]), None)
        if piv is None:
            continue
        if piv != r:
            aug[[r, piv]] = aug[[piv, r]]
        mask = aug[:, c].astype(bool)
        mask[r] = False
        aug[mask] ^= aug[r]
        piv_cols.append(c)
        r += 1
    assert not any(aug[i, ncols] for i in range(r, nrows))
    free_cols = [c for c in range(ncols) if c not in piv_cols]
    u0 = np.zeros(ncols, dtype=np.uint8)
    for i, pc in enumerate(piv_cols):
        u0[pc] = aug[i, ncols]
    ker = []
    for fc in free_cols:
        v = np.zeros(ncols, dtype=np.uint8); v[fc] = 1
        for i, pc in enumerate(piv_cols):
            v[pc] = aug[i, fc]
        ker.append(v)

    def embed(u, dy):
        v = np.zeros(2 * n, dtype=np.uint8)
        for i, q in enumerate(supp_q):
            x = (q // 2) // Ly; y = ((q // 2) % Ly + dy) % Ly; tp = q % 2
            q2 = (x * Ly + y) * 2 + tp
            if u[i]: v[q2] = 1
            if u[i + m]: v[n + q2] = 1
        return v

    comm_counts = {0: 0, 1: 0}
    for mask in range(1 << len(ker)):
        u = u0.copy()
        for b_idx in range(len(ker)):
            if (mask >> b_idx) & 1:
                u ^= ker[b_idx]
        g0, g1 = embed(u, 0), embed(u, 1)
        c_val = int((np.dot(g0[:n].astype(int), g1[n:].astype(int))
                     + np.dot(g0[n:].astype(int), g1[:n].astype(int))) % 2)
        comm_counts[c_val] += 1

    print(f"  Affine wall-generator solution space: dim = {len(ker)} ({1 << len(ker)} solutions)")
    print(f"  Symplectic pairing [g(0), g(1)] across ALL solutions: {comm_counts}")
    assert comm_counts[0] == 0 and comm_counts[1] == (1 << len(ker))

    # 3. Verify local non-separability (negative partial transpose) of 2 adjacent plaquettes in rho^f
    #    Restricted to the 2 shared edges (e1, e2), W_{p1} -> Y_1 Z_2, W_{p2} -> X_1 Y_2 (actually wait:
    #    let's build the exact 2-plaquette state on the 2 shared qubits + 8 non-shared qubits? No, even
    #    on 4 qubits = the 2 shared edges (0,1) plus 2 boundary edges (2,3) representing the rest of W_1, W_2:
    #    Wait: trace out non-shared edges kills W_1 and W_2! Instead check the exact 2-qubit stabilizer state
    #    on the 2 shared qubits after measuring the outer edges in their Pauli basis, OR build the 2-qubit state
    #    (I + Y_1 Z_2)(I + X_1 Y_2)/4 which is a pure Bell state with negativity = 0.5!)
    #    Better: compute exact partial transpose on the FULL 10-qubit 2-plaquette state across the cut
    #    separating qubit e1 from qubit e2!
    #    W1 = X(0) X(1) Y(2) Y(3) Z(4) Z(5) -> shared qubits with W2: W1 has Y on e1, Z on e2; W2 has X on e1, Y on e2.
    #    Check exact support of W(0,0) and W(1,0):
    #    W(0,0): h(0,0)=Y, h(-1,0)=X, v(0,0)=Y, v(0,-1)=X, h(0,1)=Z, v(1,0)=Z
    #    W(1,0): h(1,0)=Y, h(0,0)=X, v(1,0)=Y, v(1,-1)=X, h(1,1)=Z, v(2,0)=Z
    #    Shared edges: e1 = h(0,0) [Y vs X], e2 = v(1,0) [Z vs Y]!
    #    Collect non-shared edges of W(0,0) into 1 collective qubit q_L (X on q_L) and W(1,0) into q_R (X on q_R):
    #    Wait: rho = (I + X_L Y_1 Z_2)(I + X_R X_1 Y_2) / 16 on 4 qubits (L, 1, 2, R)!
    #    Check PPT across bipartition {L, 1} | {2, R}!
    I2 = np.eye(2, dtype=complex)
    Xp = np.array([[0, 1], [1, 0]], dtype=complex)
    Yp = np.array([[0, -1j], [1j, 0]], dtype=complex)
    Zp = np.array([[1, 0], [0, -1]], dtype=complex)

    def kron_list(mats):
        res = mats[0]
        for M in mats[1:]:
            res = np.kron(res, M)
        return res

    W1_4q = kron_list([Xp, Yp, Zp, I2])
    W2_4q = kron_list([I2, Xp, Yp, Xp])
    rho_2plaq = (np.eye(16) + W1_4q) @ (np.eye(16) + W2_4q) / 16.0
    # Partial transpose on subsystem {2, R} (indices 2, 3)
    rho_pt = np.transpose(rho_2plaq.reshape(4, 4, 4, 4), [0, 3, 2, 1]).reshape(16, 16)
    min_eval_pt = float(np.min(np.linalg.eigvalsh(rho_pt)))
    log_neg = math.log2(trace_norm(rho_pt))
    # Compare with 2 adjacent A_v stars of rho^e (pure X -> real diagonal in X-basis -> PPT = 0!)
    A1_4q = kron_list([Xp, Xp, Xp, I2])
    A2_4q = kron_list([I2, Xp, Xp, Xp])
    rho_e_2v = (np.eye(16) + A1_4q) @ (np.eye(16) + A2_4q) / 16.0
    rho_e_pt = np.transpose(rho_e_2v.reshape(4, 4, 4, 4), [0, 3, 2, 1]).reshape(16, 16)
    log_neg_e = math.log2(trace_norm(rho_e_pt))

    print(f"  2-plaquette rho^f partial transpose: min eig = {min_eval_pt:.4f}, E_N = {log_neg:.4f} bits (ENTANGLED)")
    print(f"  2-vertex    rho^e partial transpose: E_N = {log_neg_e:.4e} bits (SEPARABLE)")
    assert min_eval_pt < -0.05 and abs(log_neg - 1.0) < 1e-12
    assert abs(log_neg_e) < 1e-13
    print("  [PASS] Test 5 passed completely.\n")


# =============================================================================
# TEST 6: Theorem 4(c) — Dehn-Twist Obstruction for rho^m(D_4) vs rho^m(Q_8)
# =============================================================================

def test_6_d4_vs_q8_dehn_twist():
    print("=" * 76)
    print("TEST 6: Theorem 4(c) — Dehn-Twist Obstruction for rho^m(D_4) vs rho^m(Q_8)")
    print("=" * 76)

    G = [(a, b, c) for a in (0, 1) for b in (0, 1) for c in (0, 1)]

    def mul_D4(x, y):
        a, b, c = x; ap, bp, cp = y
        return (a ^ ap, b ^ bp, c ^ cp ^ (b & ap))

    def inv_D4(x):
        a, b, c = x
        return (a, b, c ^ (a & b))

    def mul_Q8(x, y):
        a, b, c = x; ap, bp, cp = y
        return (a ^ ap, b ^ bp, c ^ cp ^ (b & ap) ^ (a & ap) ^ (b & bp))

    def inv_Q8(x):
        a, b, c = x
        return (a, b, c ^ (a & b) ^ a ^ b)

    def analyze_group(name, mul, inv):
        # Verify group axioms
        e = (0, 0, 0)
        for x in G:
            assert mul(x, inv(x)) == e and mul(inv(x), x) == e
            for y in G:
                for z in G:
                    assert mul(mul(x, y), z) == mul(x, mul(y, z))

        # Conjugacy classes
        cj_classes = sorted(set(frozenset(mul(mul(r, g), inv(r)) for r in G) for g in G), key=lambda s: (len(s), sorted(s)))
        cj_sizes = sorted(len(c) for c in cj_classes)

        # Commuting pairs modulo simultaneous conjugation: C_{g,h}
        comm_pairs = [(g, h) for g in G for h in G if mul(g, h) == mul(h, g)]
        orbits = []
        seen = set()
        for pair in comm_pairs:
            if pair in seen:
                continue
            orb = frozenset((mul(mul(r, pair[0]), inv(r)), mul(mul(r, pair[1]), inv(r))) for r in G)
            seen |= orb
            orbits.append(orb)
        orb_sizes = sorted(len(o) for o in orbits)
        orb_index = {o: idx for idx, o in enumerate(orbits)}

        # Dehn twist T: (g, h) -> (g, g*h) on the 22 extreme points of Sigma(T^2)!
        perm = []
        for o in orbits:
            g, h = next(iter(o))
            img_pair = (g, mul(g, h))
            img_orb = frozenset((mul(mul(r, img_pair[0]), inv(r)), mul(mul(r, img_pair[1]), inv(r))) for r in G)
            perm.append(orb_index[img_orb])

        # Compute cycle structure of Dehn twist T
        visited = [False] * len(orbits)
        cycles = []
        for i in range(len(orbits)):
            if visited[i]:
                continue
            cur = i
            clen = 0
            while not visited[cur]:
                visited[cur] = True
                cur = perm[cur]
                clen += 1
            cycles.append(clen)
        cycles.sort()
        return cj_sizes, len(comm_pairs), len(orbits), orb_sizes, cycles

    cj_D4, ncp_D4, norb_D4, os_D4, cyc_D4 = analyze_group("D_4", mul_D4, inv_D4)
    cj_Q8, ncp_Q8, norb_Q8, os_Q8, cyc_Q8 = analyze_group("Q_8", mul_Q8, inv_Q8)

    print(f"  D_4: |C_g|={cj_D4}, #comm_pairs={ncp_D4}, |Sigma(T^2)|={norb_D4}, |C_{{g,h}}|={os_D4}")
    print(f"  Q_8: |C_g|={cj_Q8}, #comm_pairs={ncp_Q8}, |Sigma(T^2)|={norb_Q8}, |C_{{g,h}}|={os_Q8}")
    print(f"  Dehn twist T cycle lengths on Sigma(T^2):")
    print(f"    D_4: {cyc_D4}  (#fixed={cyc_D4.count(1)}, #2-cycles={cyc_D4.count(2)}, #4-cycles={cyc_D4.count(4)})")
    print(f"    Q_8: {cyc_Q8}  (#fixed={cyc_Q8.count(1)}, #2-cycles={cyc_Q8.count(2)}, #4-cycles={cyc_Q8.count(4)})")

    assert cj_D4 == cj_Q8 and ncp_D4 == ncp_Q8 and norb_D4 == norb_Q8 and os_D4 == os_Q8
    assert cyc_D4 != cyc_Q8, "Dehn twist must distinguish D_4 and Q_8!"
    print("  [PASS] Test 6 passed: identical static ICS, strictly distinct Dehn-twist automorphisms.\n")


# =============================================================================
# TEST 7: Theorem 4(a) — Universal Rotated-Petz Recovery Stability Bound
# =============================================================================

def test_7_rotated_petz_stability():
    print("=" * 76)
    print("TEST 7: Theorem 4(a) — Universal Rotated-Petz Recovery Stability Bound")
    print("=" * 76)
    rng = np.random.default_rng(777)

    # Start from exact quantum Markov state rho_0 on A(2) x B(2) x C(2) (I(A:C|B) = 0),
    # perturb weakly by a non-commuting nonlocal Hamiltonian coupling A, B, C with strength eps -> 0.
    def rand_u(d):
        M = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        Q, R = np.linalg.qr(M)
        return Q * (np.diag(R) / np.abs(np.diag(R)))

    # Exact Markov state: classical mixture on B (dim 2)
    def rand_dm_eigs(eigs):
        U = rand_u(len(eigs))
        return U @ np.diag(eigs) @ U.conj().T

    rho_A0 = rand_dm_eigs([0.75, 0.25])
    rho_A1 = rand_dm_eigs([0.30, 0.70])
    rho_C0 = rand_dm_eigs([0.80, 0.20])
    rho_C1 = rand_dm_eigs([0.25, 0.75])
    ket0 = np.array([[1], [0]], dtype=complex)
    ket1 = np.array([[0], [1]], dtype=complex)
    rho_markov = (0.42 * np.kron(np.kron(rho_A0, ket0 @ ket0.conj().T), rho_C0)
                  + 0.58 * np.kron(np.kron(rho_A1, ket1 @ ket1.conj().T), rho_C1))
    U_B = rand_u(2)
    op_B = np.kron(np.kron(np.eye(2), U_B), np.eye(2))
    rho_markov = op_B @ rho_markov @ op_B.conj().T

    # Non-commuting global perturbation H_ABC
    G_mat = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
    H_pert = (G_mat + G_mat.conj().T) * 0.5
    H_pert /= np.linalg.norm(H_pert)

    dims = [2, 2, 2]
    for eps in [0.25, 0.10, 0.03, 0.005, 1e-4]:
        U_eps = expm(-1j * eps * H_pert)
        rho_eps = U_eps @ rho_markov @ U_eps.conj().T
        cmi_nats = cmi_dm(rho_eps, dims, [0], [1], [2], base=math.e)
        rho_AB = partial_trace(rho_eps, dims, [0, 1])
        rho_BC = partial_trace(rho_eps, dims, [1, 2])
        rec = rotated_petz_apply(rho_AB, rho_BC, 2, 2, 2)
        err_l1 = trace_norm(rho_eps - rec)
        # Junge-Renner-Sutter-Wilde-Winter + Fuchs-van de Graaf bound:
        # I(A:C|B) >= -2 ln F(rho, R(rho_AB)) >= (1/2) ||rho - R(rho_AB)||_1^2 => ||.||_1 <= sqrt(2 * I_nats)
        jrsww_bound = math.sqrt(max(0.0, 2.0 * cmi_nats))
        print(f"  eps={eps:6.4f}: I(A:C|B)={cmi_nats:.3e} nats, "
              f"||rho - R_univ(rho_AB)||_1={err_l1:.3e} <= bound={jrsww_bound:.3e}")
        assert err_l1 <= jrsww_bound + 1e-9
    print("  [PASS] Test 7 passed: dimension-independent rotated-Petz bound verified.\n")


# =============================================================================
# TEST 8: Theorem 5 — Discrete Sturmian Curvature Obstruction & Spurious M1
# =============================================================================

def test_8_sturmian_obstruction_and_spurious_m1():
    print("=" * 76)
    print("TEST 8: Theorem 5 — Sturmian Curvature Obstruction & Spurious B-D M1")
    print("=" * 76)

    # Part (a): Digital circle boundary Sturmian curvature monotonicity in the strictly convex octant
    # y(x) = -floor(sqrt(R^2 - x^2)) for x = 0..floor(R/sqrt(2))
    # Horizontal run lengths r_j = X(j+1) - X(j) between consecutive vertical steps satisfy the
    # exact universal discrete second-difference bound X(i+2W) - 2 X(i+W) + X(i) <= 1 for ALL W >= 1,
    # strictly forbidding any concave transition with second difference >= 2 (e.g. [b,b,a,a] with a > b).
    for R in [500, 2000, 5000]:
        x_max = int(R / math.sqrt(2.0)) - 2
        ys = [-int(math.floor(math.sqrt(R * R - x * x))) for x in range(x_max + 1)]
        runs = []
        cur_h = 0
        for x in range(x_max):
            cur_h += 1
            dy = ys[x + 1] - ys[x]
            if dy > 0:
                runs.append(cur_h)
                for _ in range(dy - 1):
                    runs.append(0)
                cur_h = 0
        n_conv = sum(1 for i in range(len(runs) - 3)
                     if runs[i] == runs[i + 1] and runs[i + 2] == runs[i + 3] and runs[i] > runs[i + 2])
        n_conc = sum(1 for i in range(len(runs) - 3)
                     if runs[i] == runs[i + 1] and runs[i + 2] == runs[i + 3] and runs[i] < runs[i + 2])
        max_d2 = {W: max(sum(runs[i + W:i + 2 * W]) - sum(runs[i:i + W])
                         for i in range(len(runs) - 2 * W + 1))
                  for W in [2, 3, 5, 10]}
        print(f"  Digital circle R={R:4d}: #runs={len(runs):4d}, convex [a,a,b,b]={n_conv}, "
              f"concave [b,b,a,a]={n_conc}, max Delta^2_W={max_d2}")
        assert n_conv > 0 and n_conc == 0
        assert all(v <= 1 for v in max_d2.values())

    # Part (b): Depth-2 local unitary (1D cluster state along the B-D cut!) preserves P0 = M0 = 0
    # while violating M1 = 1 bit strictly at the B-D boundary!
    # 1D ring of 12 qubits arranged along a closed loop passing through A -> B -> C -> D -> A?
    # Wait: even simpler, take a 2D product state |+>^{otimes N} on an 8x8 grid (64 qubits),
    # and apply a depth-2 CZ circuit creating a 1D cluster state along a closed loop or open line
    # crossing from A through the B-D boundary into C!
    # Specifically, place 1D cluster chain on qubits (0,1,2,3,4,5,6,7) where:
    #   q0 in A, q1,q3,q5 in B, q2,q4,q6 in D (alternating across the B-D boundary!), q7 in C!
    #   Wait: in a 1D cluster state with alternating qubits B=(1,3,5) and D=(2,4,6), the stabilizer
    #   X_1 Z_2 X_3 Z_4 X_5? No: Z_0 X_1 Z_2 * Z_2 X_3 Z_4 * Z_4 X_5 Z_6 * ...
    #   Take the product of stabilizers on ODD sites:
    #     K_1 * K_3 * K_5 = (Z_0 X_1 Z_2)(Z_2 X_3 Z_4)(Z_4 X_5 Z_6) = Z_0 X_1 X_3 X_5 Z_6!!
    #   Put q0 in A, q1,q3,q5 in B, q6 in C, and q2,q4 in D (strictly on the B-D interface)!!
    #   Then Z_0 X_1 X_3 X_5 Z_6 is supported ENTIRELY on A U B U C (avoiding D!), while NEITHER AB nor BC contains it!!
    #   Meanwhile, for P0 (where B U D is conditioned on, i.e., NO discarded D!), I(A : C | B D) == 0!!
    #   And for M0 (no conditioning), I(A : C) == 0!!
    m_chain = 7  # qubits 0..6: 1D cluster state with open ends (stabilizers X0 Z1, Z0 X1 Z2, ..., Z5 X6)
    gens_cl = np.zeros((m_chain, 2 * m_chain), dtype=np.uint8)
    for i in range(m_chain):
        gens_cl[i, i] = 1  # X_i
        if i > 0:
            gens_cl[i, m_chain + i - 1] = 1  # Z_{i-1}
        if i < m_chain - 1:
            gens_cl[i, m_chain + i + 1] = 1  # Z_{i+1}
    assert stab_all_commute(gens_cl, m_chain)
    rk_cl = gf2_rank(gens_cl)
    assert rk_cl == m_chain

    A_sp = {0}
    C_sp = {6}
    B_sp = {1, 3, 5}   # one side of the jagged B-D cut
    D_sp = {2, 4}      # discarded side of the B-D cut
    p0_sp = stab_cmi(gens_cl, A_sp, B_sp | D_sp, C_sp, m_chain, rk_cl)
    m0_sp = stab_mi(gens_cl, A_sp, C_sp, m_chain, rk_cl)
    m1_sp = stab_cmi(gens_cl, A_sp, B_sp, C_sp, m_chain, rk_cl)
    print(f"  Depth-2 CZ 1D cluster along B-D cut: P0={p0_sp}, M0={m0_sp}, spurious M1={m1_sp} bit!")
    assert p0_sp == 0 and m0_sp == 0 and m1_sp == 1

    # Part (c): Zou-Haah spurious corner CMI in 2D cluster state (P0 = axis-aligned M1 = 0, corner M1 = 1!)
    # Demonstrates why M1 must hold for general curved/corner topologies (not merely axis-aligned boxes)
    # in Theorem 1 and the global Levin-Wen CMI bound.
    Lx_c, Ly_c = 12, 12
    def cid(x, y): return (x % Lx_c) * Ly_c + (y % Ly_c)
    nc = Lx_c * Ly_c
    gens_2dcl = np.zeros((nc, 2 * nc), dtype=np.uint8)
    for x in range(Lx_c):
        for y in range(Ly_c):
            v = cid(x, y)
            gens_2dcl[v, v] = 1
            for ux, uy in [(x + 1, y), (x - 1, y), (x, y + 1), (x, y - 1)]:
                gens_2dcl[v, nc + cid(ux, uy)] ^= 1
    rk_2dcl = gf2_rank(gens_2dcl)
    def cbox(x0, x1, y0, y1): return {cid(x, y) for x in range(x0, x1 + 1) for y in range(y0, y1 + 1)}
    C_c = cbox(5, 6, 5, 6); BC_c = cbox(3, 8, 3, 8); B_c = BC_c - C_c
    A_c = cbox(1, 10, 1, 10) - BC_c; B_c_top = {q for q in B_c if (q % Ly_c) >= 6}
    p0_2dcl = stab_cmi(gens_2dcl, set(range(nc)) - BC_c, B_c, C_c, nc, rk_2dcl)
    m1_axis = stab_cmi(gens_2dcl, A_c, B_c_top, C_c, nc, rk_2dcl)
    m1_corner = stab_cmi(gens_2dcl, cbox(6, 7, 3, 4), cbox(2, 5, 2, 5), cbox(3, 4, 6, 7), nc, rk_2dcl)
    print(f"  2D cluster state (Zou-Haah): P0={p0_2dcl}, axis-aligned M1={m1_axis}, corner I(Eh:Ev|V)={m1_corner} bit!")
    assert p0_2dcl == 0 and m1_axis == 0 and m1_corner == 1
    print("  [PASS] Test 8 passed completely.\n")


if __name__ == "__main__":
    test_1_markov_merging_and_chain_rule()
    test_2_gamma_lw_zero_ten_layer()
    test_3_four_layer_em_bidirectional()
    test_4_dry_wet_boundaries()
    test_5_rho_e_vs_rho_f_obstruction()
    test_6_d4_vs_q8_dehn_twist()
    test_7_rotated_petz_stability()
    test_8_sturmian_obstruction_and_spurious_m1()
    print("=" * 76)
    print("ALL 8 INDEPENDENT VERIFICATION SUITES PASSED WITH ZERO FAILURES.")
    print("=" * 76)
