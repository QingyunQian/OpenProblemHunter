#!/usr/bin/env python3
"""
Complete verification suite for PC-012179:
Universality of nonadaptive X- and Z-type Pauli-based computation.

Verifies to machine precision:
  1. Exact Nonadaptive Clifford Pullback & Collapse of arbitrary non-commuting
     X/Z-type Pauli measurement sequences to commuting CSS stabilizer groups
     plus fair coins and F2-affine post-processing (Theorem 1).
  2. Exact purely-CNOT diagonalization of any commuting CSS stabilizer group
     and strictly Depth-5 parallel Bell-pair teleportation (Theorem 2).
  3. Exact coding-theoretic / BSC-QSample-Fourier probability formula and
     Delfosse et al. rebit Wigner function check (non-negative CSS POVMs vs
     negative K3 graph-state POVM and |H> mana = 1/2 + 1/sqrt(2)).
  4. Exact BPP inclusion via the fixed nonadaptive Z_1, X_1, ..., Z_r, X_r
     uniform-coin gadget (Theorem 3a).
  5. Exact 4-column AND-gate gadget, scale-sweep PP amplification bound
     cos^2(pi/8) = (2 + sqrt(2))/4, and end-to-end CSS postselection test
     proving Post-NA-XZ-PBC = Post-NA-CSS-PBC = PostBQP = PP (Theorem 4).
"""

import numpy as np
from itertools import product

np.set_printoptions(precision=10, suppress=True)

I2 = np.eye(2, dtype=complex)
X2 = np.array([[0, 1], [1, 0]], dtype=complex)
Y2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z2 = np.array([[1, 0], [0, -1]], dtype=complex)
H2 = np.array([[1, 1], [1, -1]], dtype=complex) / np.sqrt(2)
RY_PI4 = np.array([[np.cos(np.pi/8), -np.sin(np.pi/8)],
                   [np.sin(np.pi/8),  np.cos(np.pi/8)]], dtype=complex)
H_KET = np.array([np.cos(np.pi/8), np.sin(np.pi/8)], dtype=complex)
PAULIS = {'I': I2, 'X': X2, 'Y': Y2, 'Z': Z2}

def kron_list(mats):
    out = mats[0]
    for m in mats[1:]:
        out = np.kron(out, m)
    return out

def pauli_from_xz(x_vec, z_vec, sign=1):
    """Hermitian Pauli = sign * prod_i (i^{x_i z_i} X_i^{x_i} Z_i^{z_i}) = sign * prod_i P_i."""
    mats = []
    for x, z in zip(x_vec, z_vec):
        if x == 0 and z == 0: mats.append(I2)
        elif x == 1 and z == 0: mats.append(X2)
        elif x == 0 and z == 1: mats.append(Z2)
        else: mats.append(Y2)
    return sign * kron_list(mats)

def pauli_mat(label):
    return kron_list([PAULIS[c] for c in label])

def mat_to_signed_xz(M, m):
    """Convert a Hermitian Pauli matrix M on m qubits into (sign in {+1,-1}, x_vec, z_vec)."""
    # Use trace with tensor products of single-qubit Paulis
    # Efficient via recursive or direct basis lookup for small m <= 5
    dim = 2**m
    # Check non-zero entry in column 0 to determine x_vec immediately!
    col0 = M[:, 0]
    nz = np.where(np.abs(col0) > 0.5)[0]
    assert len(nz) == 1, "Not a Pauli matrix!"
    x_int = int(nz[0])
    x_vec = tuple((x_int >> (m - 1 - i)) & 1 for i in range(m))
    # Phase of M|0> = val * |x_int>
    # For P = sign * prod_i P_i: P_i |0> is |0> (I,Z), |1> (X), i|1> (Y).
    # Now check M|e_i> vs M|0> to determine z_i!
    z_list = []
    val0 = col0[x_int]
    for i in range(m):
        bit = 1 << (m - 1 - i)
        # M |bit> has entry at x_int ^ bit
        val_i = M[x_int ^ bit, bit]
        # Ratio val_i / val0:
        #   I: +1, X: +1, Z: -1, Y: -1 (since Y|0>=i|1>, Y|1>=-i|0>, ratio = -1!)
        ratio = val_i / val0
        if np.isclose(ratio, 1.0):
            z_list.append(0)
        elif np.isclose(ratio, -1.0):
            z_list.append(1)
        else:
            raise ValueError(f"Unexpected ratio {ratio}")
    z_vec = tuple(z_list)
    # Determine sign: Y contributes factor i to |0> -> |1>
    ny = sum(1 for x, z in zip(x_vec, z_vec) if x == 1 and z == 1)
    expected_phase = (1j) ** ny
    sign_complex = val0 / expected_phase
    if np.isclose(sign_complex, 1.0):
        sign = 1
    elif np.isclose(sign_complex, -1.0):
        sign = -1
    else:
        raise ValueError(f"Non-Hermitian phase {sign_complex}")
    return sign, x_vec, z_vec

def exact_seq_dist(m, P_list, psi0):
    """Exact probability distribution over all outcome strings s in {+1,-1}^L."""
    L = len(P_list)
    dist = {}
    def dfs(idx, vec, outcomes):
        norm2 = float(np.vdot(vec, vec).real)
        if norm2 < 1e-14:
            return
        if idx == L:
            dist[outcomes] = norm2
            return
        P = P_list[idx]
        for s in (+1, -1):
            v_next = 0.5 * (vec + s * (P @ vec))
            dfs(idx + 1, v_next, outcomes + (s,))
    dfs(0, psi0, ())
    return dist

# =====================================================================
# F2 linear algebra helpers
# =====================================================================
def f2_rref(A):
    """Return (RREF, pivot_cols, transform_T) such that T @ A = RREF (mod 2)."""
    A = np.array(A, dtype=int) % 2
    rows, cols = A.shape
    R = A.copy()
    T = np.eye(rows, dtype=int)
    pivots = []
    r = 0
    for c in range(cols):
        if r >= rows:
            break
        piv = None
        for i in range(r, rows):
            if R[i, c] == 1:
                piv = i
                break
        if piv is None:
            continue
        if piv != r:
            R[[r, piv]] = R[[piv, r]]
            T[[r, piv]] = T[[piv, r]]
        for i in range(rows):
            if i != r and R[i, c] == 1:
                R[i] ^= R[r]
                T[i] ^= T[r]
        pivots.append(c)
        r += 1
    return R, pivots, T

def f2_rank(A):
    _, pivs, _ = f2_rref(A)
    return len(pivs)

def f2_nullspace(A):
    """Basis rows of ker(A) = {x : A x = 0 mod 2}."""
    A = np.array(A, dtype=int) % 2
    rows, cols = A.shape
    R, pivs, _ = f2_rref(A)
    piv_set = set(pivs)
    free = [c for c in range(cols) if c not in piv_set]
    basis = []
    for f in free:
        v = np.zeros(cols, dtype=int)
        v[f] = 1
        for r_idx, p in enumerate(pivs):
            if R[r_idx, f] == 1:
                v[p] = 1
        basis.append(v)
    return np.array(basis, dtype=int) if basis else np.zeros((0, cols), dtype=int)

def f2_inv(M):
    """Inverse of invertible n x n matrix over F2."""
    n = M.shape[0]
    R, pivs, T = f2_rref(M)
    assert len(pivs) == n and np.array_equal(R, np.eye(n, dtype=int)), "Matrix not invertible over F2!"
    return T

# =====================================================================
# TEST 1: Exact Nonadaptive Clifford Pullback & Collapse to Commuting CSS
# =====================================================================
def add_affine(a1, a2):
    c0 = a1[0] ^ a2[0]
    dm = dict(a1[1])
    for k, v in a2[1].items():
        dm[k] = dm.get(k, 0) ^ v
        if dm[k] == 0: del dm[k]
    dc = dict(a1[2])
    for k, v in a2[2].items():
        dc[k] = dc.get(k, 0) ^ v
        if dc[k] == 0: del dc[k]
    return (c0, dm, dc)

def reduce_nonadaptive_pbc_to_css(m, P_mats, require_css=True):
    """
    Deterministic poly-time reduction of a FIXED sequence P_1,...,P_L of Hermitian Paulis
    to:
      - Commuting independent generators M_1,...,M_k (converted to CSS basis A_1..A_{kX}, B_1..B_{kZ} if require_css)
      - num_coins independent fair coins
      - F2-affine forms outcome_forms[t] expressing (1 - s_t)/2 in terms of (a, b, c)
    """
    dim = 2**m
    Im = np.eye(dim, dtype=complex)

    def commutes(A, B):
        return np.allclose(A @ B, B @ A)

    def find_dep(Q, M_list):
        # Solve over F2 for symplectic vectors, then check sign!
        k = len(M_list)
        if k == 0:
            if np.allclose(Q, Im): return (+1, ())
            if np.allclose(Q, -Im): return (-1, ())
            return None
        sq, xq, zq = mat_to_signed_xz(Q, m)
        q_vec = np.array(list(xq) + list(zq), dtype=int)
        mat = []
        for M in M_list:
            _, xm, zm = mat_to_signed_xz(M, m)
            mat.append(list(xm) + list(zm))
        mat = np.array(mat, dtype=int) # k x 2m
        # Solve coeffs @ mat = q_vec over F2 => mat.T @ coeffs = q_vec
        aug = np.hstack([mat.T, q_vec.reshape(-1, 1)])
        R, pivs, _ = f2_rref(aug)
        if k in pivs:
            return None
        # Extract unique solution (since M_list is independent)
        coeffs = [0] * k
        for r_idx, p in enumerate(pivs):
            coeffs[p] = int(R[r_idx, k])
        prod_M = Im.copy()
        for b, M in zip(coeffs, M_list):
            if b: prod_M = prod_M @ M
        if np.allclose(Q, prod_M): return (+1, tuple(coeffs))
        if np.allclose(Q, -prod_M): return (-1, tuple(coeffs))
        raise RuntimeError("Dependent Pauli phase mismatch!")

    M_list = []
    C = Im.copy()
    E_factors = []
    num_coins = 0
    outcome_forms = []

    for P in P_mats:
        alpha_form = (0, {}, {})
        for Q_mat, c0, dm, dc in E_factors:
            if not commutes(Q_mat, P):
                alpha_form = add_affine(alpha_form, (c0, dm, dc))
        P_tilde = C.conj().T @ P @ C
        anti_idx = None
        for j, M in enumerate(M_list):
            if not commutes(P_tilde, M):
                anti_idx = j
                break
        if anti_idx is not None:
            coin_id = num_coins
            num_coins += 1
            s_form = (0, {}, {coin_id: 1})
            outcome_forms.append(s_form)
            s_tilde_form = add_affine(alpha_form, s_form)
            exp_form = add_affine((0, {anti_idx: 1}, {}), s_tilde_form)
            Mr = M_list[anti_idx]
            Q_new = C @ (1j * Mr @ P_tilde) @ C.conj().T
            E_factors.append((Q_new, *exp_form))
            W_plus = (Mr + P_tilde) / np.sqrt(2)
            C = C @ W_plus
        else:
            dep = find_dep(P_tilde, M_list)
            if dep is not None:
                eta, bits = dep
                dm = {j: 1 for j, b in enumerate(bits) if b}
                pt_form = ((1 - eta) // 2, dm, {})
                outcome_forms.append(add_affine(alpha_form, pt_form))
            else:
                new_idx = len(M_list)
                M_list.append(P_tilde)
                outcome_forms.append(add_affine(alpha_form, (0, {new_idx: 1}, {})))

    if not require_css:
        return M_list, [], [], num_coins, outcome_forms

    # Now extract a PURELY CSS basis {A_1,...,A_{kX}, B_1,...,B_{kZ}} of <M_1,...,M_k>
    # and transform outcome_forms into the CSS outcome variables (a_1..a_{kX}, b_1..b_{kZ})!
    k = len(M_list)
    if k == 0:
        return [], [], [], num_coins, outcome_forms

    X_rows = np.zeros((k, m), dtype=int)
    Z_rows = np.zeros((k, m), dtype=int)
    for idx, M in enumerate(M_list):
        _, xm, zm = mat_to_signed_xz(M, m)
        X_rows[idx] = xm
        Z_rows[idx] = zm

    # Elements of <M_1,...,M_k> are c @ [X_rows | Z_rows] for c in F2^k.
    # Purely X-type subgroup: c such that c @ Z_rows = 0 (mod 2) => c in ker(Z_rows.T)
    # Purely Z-type subgroup: c such that c @ X_rows = 0 (mod 2) => c in ker(X_rows.T)
    cx_basis = f2_nullspace(Z_rows.T) # kX x k
    cz_basis = f2_nullspace(X_rows.T) # kZ x k
    kX = cx_basis.shape[0]
    kZ = cz_basis.shape[0]
    assert kX + kZ == k, f"Group is NOT CSS! k={k}, kX={kX}, kZ={kZ}"

    # Change-of-basis matrix B_mat (k x k): rows are cx_basis stacked with cz_basis
    B_mat = np.vstack([cx_basis, cz_basis]) # k x k, invertible over F2
    B_inv = f2_inv(B_mat) # so e_j = sum_l B_inv[j, l] * row_l(B_mat)

    # Build positive-sign CSS generators A_i = +X(r_i), B_j = +Z(s_j),
    # and record exact sign eta_l in {+1, -1} where prod_{j: B_mat[l,j]=1} M_j = eta_l * CSS_l
    A_vecs = []
    B_vecs = []
    css_mats = []
    eta_bits = []
    for l in range(k):
        prod_M = Im.copy()
        for j in range(k):
            if B_mat[l, j]:
                prod_M = prod_M @ M_list[j]
        sgn, xv, zv = mat_to_signed_xz(prod_M, m)
        if l < kX:
            assert all(z == 0 for z in zv), "Expected X-type!"
            A_vecs.append(list(xv))
            css_mats.append(pauli_from_xz(xv, [0]*m, sign=1))
        else:
            assert all(x == 0 for x in xv), "Expected Z-type!"
            B_vecs.append(list(zv))
            css_mats.append(pauli_from_xz([0]*m, zv, sign=1))
        eta_bits.append((1 - sgn) // 2)

    # Verify CSS commutation: H_X H_Z^T = 0 (mod 2)
    if kX > 0 and kZ > 0:
        HX = np.array(A_vecs, dtype=int)
        HZ = np.array(B_vecs, dtype=int)
        assert np.all((HX @ HZ.T) % 2 == 0), "CSS generators failed to commute!"

    # Express each original M_j in terms of CSS_l:
    # Since B_inv @ B_mat = I_k, M_j = sgn_j * prod_{l: B_inv[j,l]=1} CSS_l
    # Compute sgn_j directly by multiplying CSS_l (all pairwise commuting!)
    mu_in_css = []
    for j in range(k):
        prod_css = Im.copy()
        dm_j = {}
        for l in range(k):
            if B_inv[j, l]:
                prod_css = prod_css @ css_mats[l]
                dm_j[l] = 1
        if np.allclose(M_list[j], prod_css):
            c0_j = 0
        elif np.allclose(M_list[j], -prod_css):
            c0_j = 1
        else:
            raise RuntimeError("Basis inversion check failed!")
        mu_in_css.append((c0_j, dm_j, {}))

    # Substitute mu_j into outcome_forms
    css_outcome_forms = []
    for c0, dm, dc in outcome_forms:
        new_form = (c0, {}, dict(dc))
        for j, v in dm.items():
            if v:
                new_form = add_affine(new_form, mu_in_css[j])
        css_outcome_forms.append(new_form)

    return css_mats, A_vecs, B_vecs, num_coins, css_outcome_forms

def eval_reduced_dist(m, css_mats, num_coins, forms, psi0):
    mu_dist = exact_seq_dist(m, css_mats, psi0) if len(css_mats) > 0 else {(): 1.0}
    out_dist = {}
    cp = 1.0 / (2**num_coins)
    for mu_tup, p_mu in mu_dist.items():
        mu_bits = [(1 - x) // 2 for x in mu_tup]
        for c_bits in product([0, 1], repeat=num_coins):
            s_out = []
            for c0, dm, dc in forms:
                b = c0
                for j, v in dm.items():
                    if v: b ^= mu_bits[j]
                for j, v in dc.items():
                    if v: b ^= c_bits[j]
                s_out.append(1 - 2*b)
            key = tuple(s_out)
            out_dist[key] = out_dist.get(key, 0.0) + p_mu * cp
    return out_dist

print("=== TEST 1: Exact Nonadaptive Pullback & Collapse to Commuting CSS ===")
rng = np.random.default_rng(2026)
max_tvd_xz = 0.0
for m, L, trials in [(3, 9, 100), (4, 10, 50)]:
    psi0 = kron_list([H_KET]*m)
    for _ in range(trials):
        P_mats = []
        for _ in range(L):
            ptype = rng.choice(['X', 'Z'])
            while True:
                lab = ''.join(rng.choice(['I', ptype], size=m))
                if lab != 'I'*m:
                    break
            P_mats.append(pauli_mat(lab))
        d_exact = exact_seq_dist(m, P_mats, psi0)
        css_mats, A_vecs, B_vecs, nc, forms = reduce_nonadaptive_pbc_to_css(m, P_mats, require_css=True)
        d_css = eval_reduced_dist(m, css_mats, nc, forms, psi0)
        keys = set(d_exact.keys()) | set(d_css.keys())
        tvd = 0.5 * sum(abs(d_exact.get(k, 0.0) - d_css.get(k, 0.0)) for k in keys)
        max_tvd_xz = max(max_tvd_xz, tvd)
print(f"  150 random non-commuting X/Z sequences (m=3,4; L=9,10): ALL collapsed to CSS, max TVD = {max_tvd_xz:.3e}")
assert max_tvd_xz < 1e-13

# Also verify general Pauli pullback (with Y's)
max_tvd_gen = 0.0
psi0 = kron_list([H_KET]*3)
for _ in range(50):
    P_mats = []
    for _ in range(8):
        while True:
            lab = ''.join(rng.choice(['I', 'X', 'Y', 'Z'], size=3))
            if lab != 'III': break
        P_mats.append(pauli_mat(lab))
    d_exact = exact_seq_dist(3, P_mats, psi0)
    M_list, _, _, nc, forms = reduce_nonadaptive_pbc_to_css(3, P_mats, require_css=False)
    d_red = eval_reduced_dist(3, M_list, nc, forms, psi0)
    keys = set(d_exact.keys()) | set(d_red.keys())
    tvd = 0.5 * sum(abs(d_exact.get(k, 0.0) - d_red.get(k, 0.0)) for k in keys)
    max_tvd_gen = max(max_tvd_gen, tvd)
print(f"  50 random general non-commuting Pauli sequences (m=3, L=8): max TVD = {max_tvd_gen:.3e}")
assert max_tvd_gen < 1e-13

# =====================================================================
# TEST 2: Purely-CNOT Diagonalization & Depth-5 Parallel Bell Teleportation
# =====================================================================
def cnot_mat(c, t, n):
    dim = 2**n
    M = np.zeros((dim, dim), dtype=complex)
    for x in range(dim):
        cb = (x >> (n - 1 - c)) & 1
        y = x ^ (cb << (n - 1 - t))
        M[y, x] = 1.0
    return M

def gate_1q(mat, q, n):
    mats = [I2]*n
    mats[q] = mat
    return kron_list(mats)

def synthesize_gl_f2_cnots(M):
    """
    Decompose M in GL_m(F2) into a list of (control, target) CNOT gates such that
    the unitary U = prod CNOTs acts on computational basis as |x> -> |M x>,
    i.e., U X(r) U^dag = X(M r) and U^dag X(r) U = X(M^{-1} r),
    and U Z(s) U^dag = Z(M^{-T} s) and U^dag Z(s) U = Z(M^T s).
    """
    m = M.shape[0]
    A = M.copy() % 2
    ops = [] # row ops R_t ^= R_c on A to reduce A -> I_m (in reverse order of application)
    # Use Gaussian elimination with row ops only (remember SWAP(a,b) = CNOT(a,b) CNOT(b,a) CNOT(a,b))
    for col in range(m):
        piv = None
        for r in range(col, m):
            if A[r, col] == 1:
                piv = r
                break
        assert piv is not None, "M not invertible!"
        if piv != col:
            # Swap rows col and piv using 3 CNOTs:
            # R_col ^= R_piv; R_piv ^= R_col; R_col ^= R_piv
            A[col] ^= A[piv]; ops.append((piv, col))
            A[piv] ^= A[col]; ops.append((col, piv))
            A[col] ^= A[piv]; ops.append((piv, col))
        for r in range(m):
            if r != col and A[r, col] == 1:
                A[r] ^= A[col]
                ops.append((col, r))
    assert np.array_equal(A, np.eye(m, dtype=int))
    # ops reduced A to I: E_k ... E_1 M = I => M = E_1 ... E_k (since E_j^2 = I)!
    # Applying U = E_1 ... E_k means gate order (from first applied to last applied) is reversed(ops)!
    return list(reversed(ops))

def build_css_cnot_diagonalizer(m, A_vecs, B_vecs):
    """
    Given full-rank H_X (kX x m) and H_Z (kZ x m) with H_X H_Z^T = 0 (mod 2),
    construct M in GL_m(F2) and CNOT circuit U_M (mapping |x> -> |M x>) such that:
      U_M X(r_i) U_M^dag = X_i  (for i=0..kX-1),
      U_M Z(s_j) U_M^dag = Z_{kX+j} (for j=0..kZ-1).
    Wait: U_M X(r) U_M^dag = X(M r), U_M Z(s) U_M^dag = Z(M^{-T} s).
    So we need:
      M @ H_X.T = [I_{kX}; 0]  <=>  H_X @ M.T = [I_{kX}, 0]
      M^{-T} @ H_Z.T = [0; I_{kZ}; 0] <=> H_Z @ M^{-1} = [0, I_{kZ}, 0].
    Equivalently, setting P = M^{-T} (so M = P^{-T}):
      first kX columns of M^{-1} = rows of H_X? Wait: M @ r_i = e_i <=> r_i = M^{-1} e_i!
      YES!! Columns 0..kX-1 of M^{-1} are r_0..r_{kX-1}!
      And M^{-T} s_j = e_{kX+j} <=> s_j = M^T e_{kX+j} <=> rows kX..kX+kZ-1 of M are s_0..s_{kZ-1}!!
      Let's construct M^{-1} directly:
        1. Choose N = M^{-1} whose first kX columns are H_X.T, extended to a basis of F2^m.
           Then M = N^{-1} satisfies M @ H_X.T = [I_{kX}; 0]!
        2. Let H_Z' = H_Z @ N = H_Z @ M^{-1}. Since H_Z @ H_X.T = 0, the first kX columns of H_Z' are ZERO!
           So H_Z' = [0 | W] where W is kZ x (m - kX) of full row rank kZ.
        3. Extend the kZ rows of W to an invertible (m - kX) x (m - kX) matrix Q (rows 0..kZ-1 are W).
           Set R = block_diag(I_{kX}, Q^{-T}). Note R^{-T} = block_diag(I_{kX}, Q).
           Wait: replacing M_new = R @ M:
             - M_new @ H_X.T = R @ [I_{kX}; 0] = [I_{kX}; 0]!
             - M_new^{-T} @ H_Z.T = R^{-T} @ M^{-T} @ H_Z.T = block_diag(I_{kX}, Q) @ (H_Z @ M^{-1}).T... wait!
               Let's be super clean: H_Z @ M_new^{-1} = H_Z @ M^{-1} @ R^{-1} = [0 | W] @ block_diag(I_{kX}, Q^{-1}) = [0 | W @ Q^{-1}]!
               Since rows 0..kZ-1 of Q are W, we have W @ Q^{-1} = [I_{kZ} | 0]!!
               So choose R = block_diag(I_{kX}, Q), giving R^{-1} = block_diag(I_{kX}, Q^{-1})!
               Then M_new = R @ M satisfies:
                 M_new @ H_X.T = R @ [I_{kX}; 0] = [I_{kX}; 0], AND
                 H_Z @ M_new^{-1} = [0 | W @ Q^{-1}] = [0 | I_{kZ} | 0]!!
               Wait: check M_new^{-T} @ s_j = (s_j^T @ M_new^{-1})^T = e_{kX+j}!! EXACT!!
    """
    kX = len(A_vecs)
    kZ = len(B_vecs)
    HX = np.array(A_vecs, dtype=int).reshape(kX, m)
    HZ = np.array(B_vecs, dtype=int).reshape(kZ, m)
    # Step 1: extend columns of HX.T to a basis of F2^m
    cols = [HX[i].copy() for i in range(kX)]
    for e_idx in range(m):
        if len(cols) == m: break
        cand = np.zeros(m, dtype=int); cand[e_idx] = 1
        test = np.array(cols + [cand], dtype=int)
        if f2_rank(test) > len(cols):
            cols.append(cand)
    N = np.array(cols, dtype=int).T # m x m, columns 0..kX-1 are HX.T
    M1 = f2_inv(N)
    # Step 2: HZ_prime = HZ @ N
    HZp = (HZ @ N) % 2
    assert np.all(HZp[:, :kX] == 0)
    W = HZp[:, kX:] # kZ x (m - kX)
    rem = m - kX
    rows_Q = [W[j].copy() for j in range(kZ)]
    for e_idx in range(rem):
        if len(rows_Q) == rem: break
        cand = np.zeros(rem, dtype=int); cand[e_idx] = 1
        test = np.array(rows_Q + [cand], dtype=int)
        if f2_rank(test) > len(rows_Q):
            rows_Q.append(cand)
    Q = np.array(rows_Q, dtype=int).reshape(rem, rem)
    R = np.eye(m, dtype=int)
    if rem > 0:
        R[kX:, kX:] = Q
    M_tot = (R @ M1) % 2
    cnots = synthesize_gl_f2_cnots(M_tot)
    return M_tot, cnots

print("\n=== TEST 2: Purely-CNOT Diagonalization & Depth-5 Parallel Bell Teleportation ===")
max_diag_err = 0.0
for trial in range(50):
    m = 4
    # Generate a random commuting CSS group by picking random kX, random HX, then random subset of ker(HX)
    kX = int(rng.integers(0, m + 1))
    HX_rows = []
    while len(HX_rows) < kX:
        v = rng.integers(0, 2, size=m)
        if np.any(v) and f2_rank(np.array(HX_rows + [v])) > len(HX_rows):
            HX_rows.append(v)
    HX = np.array(HX_rows, dtype=int).reshape(kX, m)
    ker_HX = f2_nullspace(HX) if kX > 0 else np.eye(m, dtype=int)
    max_kZ = ker_HX.shape[0]
    kZ = int(rng.integers(0, max_kZ + 1))
    # Random invertible combo of ker_HX rows
    if kZ > 0:
        idx_perm = rng.permutation(max_kZ)[:kZ]
        HZ_rows = [ker_HX[i] for i in idx_perm]
    else:
        HZ_rows = []

    M_tot, cnots = build_css_cnot_diagonalizer(m, HX_rows, HZ_rows)
    U_M = np.eye(2**m, dtype=complex)
    for c, t in cnots:
        U_M = cnot_mat(c, t, m) @ U_M
    # Verify U_M A_i U_M^dag = X_i and U_M B_j U_M^dag = Z_{kX+j}
    for i, r in enumerate(HX_rows):
        A_i = pauli_from_xz(r, [0]*m, 1)
        X_i = pauli_from_xz([1 if q == i else 0 for q in range(m)], [0]*m, 1)
        max_diag_err = max(max_diag_err, np.max(np.abs(U_M @ A_i @ U_M.conj().T - X_i)))
    for j, s in enumerate(HZ_rows):
        B_j = pauli_from_xz([0]*m, s, 1)
        Z_j = pauli_from_xz([0]*m, [1 if q == kX + j else 0 for q in range(m)], 1)
        max_diag_err = max(max_diag_err, np.max(np.abs(U_M @ B_j @ U_M.conj().T - Z_j)))
print(f"  50 random CSS groups (m=4): purely-CNOT diagonalizer max operator error = {max_diag_err:.3e}")
assert max_diag_err < 1e-13

# Explicit Depth-5 Parallel Bell-Pair Teleportation test on m=2, D=2 layers!
# Target CNOT circuit: Layer 1 = CNOT(0->1), Layer 2 = CNOT(1->0) (i.e. U = CNOT(1->0) CNOT(0->1))
# Measure X_0 and Z_1 after U on |H>^{\otimes 2} (corresponds to CSS group A_1 = U^dag X_0 U = X_1? Let's compute!)
m_tp = 2
U_tp = cnot_mat(1, 0, 2) @ cnot_mat(0, 1, 2)
A1_mat = U_tp.conj().T @ pauli_mat("XI") @ U_tp
B1_mat = U_tp.conj().T @ pauli_mat("IZ") @ U_tp
psi_2 = kron_list([H_KET, H_KET])
d_target_css = exact_seq_dist(2, [A1_mat, B1_mat], psi_2)

# Build the STRICTLY DEPTH-5 quantum circuit on 10 qubits:
#   Register 0 (qubits 0,1): initial |H>^{\otimes 2} -> apply Layer 1 (CNOT 0->1)
#   Bell pair 1 (left=2,3; right=4,5): apply Layer 2 (CNOT 5->4) on right half (4,5)
#   Bell pair 2 (left=6,7; right=8,9): final readout on right half (8=X, 9=Z)
#   Bell measurements between (0,2), (1,3) [after layer 1] and (4,6), (5,7) [after layer 2]!
# Layer 1 (1q): RY_PI4 on 0,1; H on 2,3,6,7
# Layer 2 (2q): CNOT(2->4), CNOT(3->5), CNOT(6->8), CNOT(7->9)  [disjoint pairs!]
# Layer 3 (2q): CNOT(0->1) [G_1], CNOT(5->4) [G_2]              [disjoint pairs!]
# Layer 4 (2q): CNOT(0->2), CNOT(1->3), CNOT(4->6), CNOT(5->7)  [Bell meas CNOTs, disjoint!]
# Layer 5 (1q): H on 0,1,4,5 [Bell meas H's] and H on 8 [final X readout on 8, Z on 9]!
# Wait: EVERY layer acts on strictly disjoint qubits -> STRICT DEPTH 5!!
n_q = 10
st = np.zeros(2**n_q, dtype=complex); st[0] = 1.0
def apply_1q_state(vec, mat, q, n):
    vec = vec.reshape((2**q, 2, 2**(n - 1 - q)))
    vec = np.einsum('ab,ibj->iaj', mat, vec)
    return vec.reshape(-1)
def apply_cnot_state(vec, c, t, n):
    # Apply CNOT(c->t) directly on statevector
    shape = [2]*n
    arr = vec.reshape(shape)
    # Build index slices where axis c == 1 and flip axis t
    idx1 = [slice(None)]*n; idx1[c] = 1
    sub = arr[tuple(idx1)].copy()
    t_axis = t if t < c else t - 1
    arr[tuple(idx1)] = np.flip(sub, axis=t_axis)
    return arr.reshape(-1)

# Layer 1:
for q in [0, 1]: st = apply_1q_state(st, RY_PI4, q, n_q)
for q in [2, 3, 6, 7]: st = apply_1q_state(st, H2, q, n_q)
# Layer 2:
for c, t in [(2, 4), (3, 5), (6, 8), (7, 9)]: st = apply_cnot_state(st, c, t, n_q)
# Layer 3:
for c, t in [(0, 1), (5, 4)]: st = apply_cnot_state(st, c, t, n_q)
# Layer 4:
for c, t in [(0, 2), (1, 3), (4, 6), (5, 7)]: st = apply_cnot_state(st, c, t, n_q)
# Layer 5:
for q in [0, 1, 4, 5, 8]: st = apply_1q_state(st, H2, q, n_q)

# Now measure all 10 qubits in Z basis and apply F2-linear Pauli byproduct correction!
# Bell measurement on (a, b) with CNOT(a->b) then H_a gives bits (z_bit=m_a, x_bit=m_b),
# corresponding to Pauli byproduct X^{m_b} Z^{m_a} on the teleported partner!
# Specifically:
#   After layer 1 (teleport (0,1) -> (4,5)): byproduct E_1 = X_0^{m_2} Z_0^{m_0} X_1^{m_3} Z_1^{m_1}
#   Propagate E_1 through Layer 2 = CNOT(1->0) (on qubits 4,5, where qubit 5=logical 1, qubit 4=logical 0):
#     X_0 -> X_0,  X_1 -> X_0 X_1,  Z_0 -> Z_0 Z_1,  Z_1 -> Z_1!
#     So after Layer 2, x_bits = (m_2 ^ m_3, m_3), z_bits = (m_0, m_0 ^ m_1).
#   After layer 2 (teleport (4,5) -> (8,9)): add byproduct E_2 with x_bits = (m_6, m_7), z_bits = (m_4, m_5).
#   Total Pauli byproduct on final output (8=logical 0, 9=logical 1):
#     X-exponent: (m_2 ^ m_3 ^ m_6, m_3 ^ m_7)
#     Z-exponent: (m_0 ^ m_4, m_0 ^ m_1 ^ m_5)
#   Final measurements: X on logical 0 (qubit 8, outcome m_8) flipped by Z-exponent_0 = m_0 ^ m_4;
#                       Z on logical 1 (qubit 9, outcome m_9) flipped by X-exponent_1 = m_3 ^ m_7!
probs_10 = np.abs(st)**2
d_depth5 = {}
for idx in range(2**n_q):
    p = probs_10[idx]
    if p < 1e-16: continue
    bits = [(idx >> (n_q - 1 - q)) & 1 for q in range(n_q)]
    out_X0 = bits[8] ^ bits[0] ^ bits[4]
    out_Z1 = bits[9] ^ bits[3] ^ bits[7]
    key = (1 - 2*out_X0, 1 - 2*out_Z1)
    d_depth5[key] = d_depth5.get(key, 0.0) + p
tvd_depth5 = 0.5 * sum(abs(d_target_css.get(k, 0.0) - d_depth5.get(k, 0.0)) for k in set(d_target_css) | set(d_depth5))
print(f"  Depth-5 parallel Bell-pair teleportation (10 qubits, D=2 layers) vs exact CSS: TVD = {tvd_depth5:.3e}")
assert tvd_depth5 < 1e-14

# =====================================================================
# TEST 3: Exact Coding-Theoretic Formula & Rebit Wigner Function Checks
# =====================================================================
print("\n=== TEST 3: Exact Coding-Theoretic Formula & Rebit Wigner Functions ===")
theta = np.tan(np.pi / 8) # sqrt(2) - 1
alpha = np.cos(np.pi / 8)

def coding_css_dist(m, HX_rows, HZ_rows):
    kX = len(HX_rows)
    kZ = len(HZ_rows)
    HX = np.array(HX_rows, dtype=int).reshape(kX, m)
    HZ = np.array(HZ_rows, dtype=int).reshape(kZ, m)
    # Partition F2^m by b = HZ @ x, and within each A_b by cosets of C = row(HX)
    # List all codewords of C
    C_words = []
    for u in product([0, 1], repeat=kX):
        u_arr = np.array(u, dtype=int)
        c = (u_arr @ HX) % 2 if kX > 0 else np.zeros(m, dtype=int)
        C_words.append((u_arr, c))
    C_set = {tuple(c) for _, c in C_words}
    dist = {}
    # Group all x in F2^m by b = HZ x and coset representative
    seen = set()
    cosets_by_b = {b: [] for b in product([0, 1], repeat=kZ)}
    for x in product([0, 1], repeat=m):
        if x in seen: continue
        x_arr = np.array(x, dtype=int)
        b = tuple((HZ @ x_arr) % 2) if kZ > 0 else ()
        cosets_by_b[b].append(x_arr)
        for _, c in C_words:
            seen.add(tuple((x_arr ^ c).tolist()))
    for b, reps in cosets_by_b.items():
        for a in product([0, 1], repeat=kX):
            a_arr = np.array(a, dtype=int)
            total = 0.0
            for y in reps:
                s_val = 0.0
                for u_arr, c in C_words:
                    sgn = -1.0 if (kX > 0 and (int(a_arr @ u_arr) % 2 == 1)) else 1.0
                    wt = int(np.sum(y ^ c))
                    s_val += sgn * (theta ** wt)
                total += s_val ** 2
            prob = (alpha ** (2 * m)) / (2 ** kX) * total
            key = tuple(1 - 2*bit for bit in a) + tuple(1 - 2*bit for bit in b)
            dist[key] = prob
    return dist

max_formula_tvd = 0.0
psi_4 = kron_list([H_KET]*4)
for trial in range(40):
    m = 4
    kX = int(rng.integers(0, m + 1))
    HX_rows = []
    while len(HX_rows) < kX:
        v = rng.integers(0, 2, size=m)
        if np.any(v) and f2_rank(np.array(HX_rows + [v])) > len(HX_rows):
            HX_rows.append(v)
    HX = np.array(HX_rows, dtype=int).reshape(kX, m)
    ker_HX = f2_nullspace(HX) if kX > 0 else np.eye(m, dtype=int)
    kZ = int(rng.integers(0, ker_HX.shape[0] + 1))
    HZ_rows = [ker_HX[i] for i in rng.permutation(ker_HX.shape[0])[:kZ]] if kZ > 0 else []
    mats = [pauli_from_xz(r, [0]*m, 1) for r in HX_rows] + [pauli_from_xz([0]*m, s, 1) for s in HZ_rows]
    d_born = exact_seq_dist(m, mats, psi_4) if mats else {(): 1.0}
    d_form = coding_css_dist(m, HX_rows, HZ_rows)
    tvd = 0.5 * sum(abs(d_born.get(k, 0.0) - d_form.get(k, 0.0)) for k in set(d_born) | set(d_form))
    max_formula_tvd = max(max_formula_tvd, tvd)
print(f"  40 random complete/incomplete CSS groups (m=4): coding formula vs Born rule max TVD = {max_formula_tvd:.3e}")
assert max_formula_tvd < 1e-14

# Delfosse et al. (1409.5170) rebit Wigner function W_rho(u) = (1/2^n) Tr(A_u rho)
def rebit_wigner(rho, n):
    """Compute W_rho(u_Z, u_X) for all u in Z_2^{2n}, per Delfosse et al. Eqs. (11)-(13)."""
    # A_0 = (1/2^n) sum_{a_Z . a_X = 0 mod 2} Z(a_Z) X(a_X)
    # W_rho(u) = (1/2^n) Tr(A_u rho), A_u = (1/2^n) sum_{a in V_A} (-1)^{[u,a]} T_a
    # Note T_a = Z(a_Z) X(a_X) = (-1)^{...} Hermitian when a_Z . a_X = 0 mod 2
    dim = 2**n
    T_list = []
    for az in product([0, 1], repeat=n):
        for ax in product([0, 1], repeat=n):
            if sum(x*z for x, z in zip(ax, az)) % 2 == 0:
                Zm = pauli_from_xz([0]*n, az, 1)
                Xm = pauli_from_xz(ax, [0]*n, 1)
                Ta = Zm @ Xm # symmetric real matrix since az.ax = 0 mod 2!
                tr_val = float(np.trace(Ta @ rho).real)
                T_list.append((az, ax, tr_val))
    vals = []
    for uz in product([0, 1], repeat=n):
        for ux in product([0, 1], repeat=n):
            acc = 0.0
            for az, ax, tr_val in T_list:
                symp = (sum(u*a for u, a in zip(uz, ax)) + sum(a*u for a, u in zip(az, ux))) % 2
                acc += (-1.0 if symp else 1.0) * tr_val
            vals.append(acc / (4**n))
    return np.array(vals)

W_H = rebit_wigner(np.outer(H_KET, H_KET.conj()), 1)
mana_H = float(np.sum(np.abs(W_H)))
print(f"  |H> rebit Wigner values: {np.round(W_H, 8)}, sum|W| = {mana_H:.10f} (expected 0.5+1/sqrt(2) = {0.5+1/np.sqrt(2):.10f})")
assert np.isclose(mana_H, 0.5 + 1/np.sqrt(2), atol=1e-14)
assert np.min(W_H) < -0.1

# Triangle graph state |K_3> = CZ_{01} CZ_{12} CZ_{02} |+++> (stabilizers XZZ, ZXZ, ZZX)
K3_gens = [pauli_mat("XZZ"), pauli_mat("ZXZ"), pauli_mat("ZZX")]
rho_K3 = np.eye(8, dtype=complex)
for G in K3_gens:
    rho_K3 = rho_K3 @ (0.5 * (np.eye(8) + G))
W_K3 = rebit_wigner(rho_K3, 3)
print(f"  K_3 graph-state projector min Wigner = {np.min(W_K3):.6f} (strictly negative -> non-CSS!), sum(W) = {np.sum(W_K3):.6f}")
assert np.isclose(np.min(W_K3), -1/16, atol=1e-14)

# Verify CSS projectors have non-negative Wigner function
rho_css_ex = 0.25 * (np.eye(8) + pauli_mat("XXI")) @ (np.eye(8) + pauli_mat("ZZI")) @ (0.5 * (np.eye(8) + pauli_mat("IIZ")))
W_css_ex = rebit_wigner(rho_css_ex, 3)
print(f"  CSS projector min Wigner = {np.min(W_css_ex):.6e} (>= 0), sum(W) = {np.sum(W_css_ex):.6f}")
assert np.min(W_css_ex) >= -1e-15

# =====================================================================
# TEST 4: Exact BPP Inclusion via Z_1, X_1, ..., Z_r, X_r Coin Gadget
# =====================================================================
print("\n=== TEST 4: Exact BPP Inclusion (Uniform Random Coins from Z_i, X_i) ===")
max_coin_err = 0.0
for r in [1, 2, 3]:
    psi_r = kron_list([H_KET]*r)
    P_coins = []
    for i in range(r):
        labZ = ['I']*r; labZ[i] = 'Z'
        labX = ['I']*r; labX[i] = 'X'
        P_coins.append(pauli_mat(''.join(labZ)))
        P_coins.append(pauli_mat(''.join(labX)))
    dist = exact_seq_dist(r, P_coins, psi_r)
    # Marginal of X outcomes (indices 1, 3, ..., 2r-1)
    marg_X = {}
    for s_tup, p in dist.items():
        x_key = tuple(s_tup[2*i + 1] for i in range(r))
        marg_X[x_key] = marg_X.get(x_key, 0.0) + p
    for x_key in product([+1, -1], repeat=r):
        max_coin_err = max(max_coin_err, abs(marg_X.get(x_key, 0.0) - 2**(-r)))
print(f"  r=1,2,3 coin-flip gadget Z_1,X_1,...,Z_r,X_r on |H>^r: max deviation from 2^(-r) = {max_coin_err:.3e}")
assert max_coin_err < 1e-15

# =====================================================================
# TEST 5: Post-NA-CSS-PBC = PP via 4-Column AND-Gate Gadget & Scale Sweep
# =====================================================================
print("\n=== TEST 5: Post-NA-CSS-PBC = PP (4-Column AND-Gate Gadget & Scale Sweep) ===")
# 5a. Exhaustive check of 4-column AND gadget
for u1, u2, w in product([0, 1], repeat=3):
    wt = w + (u1 ^ w) + (u2 ^ w) + (u1 ^ u2 ^ w ^ 1)
    expected = 1 if (w == (u1 & u2)) else 3
    assert wt == expected, f"AND gadget failed at {(u1, u2, w)}"
print("  4-column AND-gate weight identity verified exhaustively over all 8 inputs: valid=1, invalid=3.")

# 5b. Scale-sweep exact bound
ratio_bound = (1 + theta)**2 / ((1 + theta)**2 + (1 - theta)**2)
cos2_pi8 = np.cos(np.pi / 8)**2
print(f"  Matched-scale bound (1+theta)^2 / ((1+theta)^2 + (1-theta)^2) = {ratio_bound:.10f}, cos^2(pi/8) = {cos2_pi8:.10f}")
assert np.isclose(ratio_bound, cos2_pi8, atol=1e-15)

# 5c. End-to-end verification on concrete Boolean circuits with positive and negative gaps!
# Take n=2 inputs (v1, v2).
# Circuit A (+gap): f(v1, v2) = v1 AND v2 => f takes values [0, 0, 0, 1], so Delta = sum (-1)^f = +2 > 0!
# Circuit B (-gap): f(v1, v2) = NOT(v1 AND v2) => f takes values [1, 1, 1, 0], so Delta = sum (-1)^f = -2 < 0!
# Circuit C (+1 gap on n=3): f(v1, v2, v3) = 0 on 5 inputs, 1 on 3 inputs? Use f(v1,v2,v3) = (v1 AND v2) XOR v3? No, that's balanced.
#   Use f(v1,v2,v3) = (v1 AND v2) AND v3 => one 1, seven 0s => Delta = +6; or f = (v1 AND v2) OR (v1 AND v3) => 3 ones, 5 zeros => Delta = +2!
# Even better, test Delta = +1 and Delta = -1 on n=3 using 3 AND gates? Wait: Delta for any n is always EVEN (since 2^n is even, #0 - #1 = 2^n - 2#1 is always even!).
# So minimal nonzero |Delta| for a Boolean function on n bits is 2! (To get odd gap on n+1 bits we could omit one input, or just use |Delta| >= 2!)
# Test Circuit A (Delta = +2) and Circuit B (Delta = -2) AND verify DIRECT Born rule on small R!

def build_and_circuit_css(negate_output, R, j_scale):
    """
    Variables u = (u0, v1, v2, w1, wout), kX = 5:
      w1 = v1 AND v2  (4*R columns)
      If negate_output == False: wout = u0 AND w1 (4*R columns)
      If negate_output == True:  wout = u0 AND (1 ^ w1)  -> columns: wout, u0^wout, (1^w1)^wout, u0^(1^w1)^wout^1
                                                                   = wout, u0^wout, w1^wout^1, u0^w1^wout
      Scale sweep: j_scale columns of (u0 ^ 1).
    Returns HX (5 x m), x0 (length m), and computes exact S0, S1 and conditional P(a0=0 | a_{>=1}, b=HZ x0).
    """
    cols = [] # each col is (vec_in_F2^5, x0_bit)
    # Gate 1: w1 = v1 AND v2  (indices: u0=0, v1=1, v2=2, w1=3, wout=4)
    g1 = [
        ([0,0,0,1,0], 0), # w1
        ([0,1,0,1,0], 0), # v1 ^ w1
        ([0,0,1,1,0], 0), # v2 ^ w1
        ([0,1,1,1,0], 1), # v1 ^ v2 ^ w1 ^ 1
    ]
    for _ in range(R):
        cols.extend(g1)
    # Gate 2: wout = u0 AND (w1 ^ negate_output)
    if not negate_output:
        g2 = [
            ([0,0,0,0,1], 0), # wout
            ([1,0,0,0,1], 0), # u0 ^ wout
            ([0,0,0,1,1], 0), # w1 ^ wout
            ([1,0,0,1,1], 1), # u0 ^ w1 ^ wout ^ 1
        ]
    else:
        g2 = [
            ([0,0,0,0,1], 0), # wout
            ([1,0,0,0,1], 0), # u0 ^ wout
            ([0,0,0,1,1], 1), # w1 ^ wout ^ 1
            ([1,0,0,1,1], 0), # u0 ^ w1 ^ wout
        ]
    for _ in range(R):
        cols.extend(g2)
    # Scale sweep: j_scale copies of (u0 ^ 1)
    for _ in range(j_scale):
        cols.append(([1,0,0,0,0], 1))
    m = len(cols)
    HX = np.array([c[0] for c in cols], dtype=int).T # 5 x m
    x0 = np.array([c[1] for c in cols], dtype=int)   # length m
    # Compute exact amplitudes for a = (a0, 0, 0, 0, 1) [so (-1)^{a.u} = (-1)^{a0*u0 + wout}]
    S0 = 0.0; S1 = 0.0
    for u in product([0, 1], repeat=5):
        u_arr = np.array(u, dtype=int)
        codeword = (u_arr @ HX) % 2
        wt = int(np.sum(x0 ^ codeword))
        term = (-1.0 if u[4] == 1 else 1.0) * (theta ** wt)
        if u[0] == 0: S0 += term
        else: S1 += term
    p_a0_0 = (S0 + S1)**2 / ((S0 + S1)**2 + (S0 - S1)**2)
    return HX, x0, S0, S1, p_a0_0

for label, neg in [("Delta = +2 (f = v1 AND v2)", False), ("Delta = -2 (f = NOT(v1 AND v2))", True)]:
    probs = []
    for j in range(5):
        HX, x0, S0, S1, p0 = build_and_circuit_css(neg, R=6, j_scale=j)
        probs.append(p0)
    score = max(probs) + min(probs)
    print(f"  {label}: P(a0=0 | post) for j=0..4 = {[round(p, 5) for p in probs]}, max+min = {score:.5f}")
    if not neg:
        assert min(probs) > 0.5 and max(probs) > cos2_pi8 - 1e-3 and score > 1.35
    else:
        assert max(probs) < 0.5 and min(probs) < (1 - cos2_pi8) + 1e-3 and score < 0.65

# Direct full Hilbert-space Born-rule verification of our CSS AND-gadget circuit on R=1, j=1 (m=9 qubits)!
# Wait: 2^9 = 512 dim, super fast!
HX_9, x0_9, S0_9, S1_9, p0_formula_9 = build_and_circuit_css(False, R=1, j_scale=1)
m9 = HX_9.shape[1]
HZ_9 = f2_nullspace(HX_9) # (m9 - 5) x m9
assert HZ_9.shape[0] == m9 - 5
assert np.all((HX_9 @ HZ_9.T) % 2 == 0)
b_post = (HZ_9 @ x0_9) % 2
# Compute direct Born-rule probabilities on |H>^{\otimes 9} for a0=0 and a0=1 with a_{>=1}=(0,0,0,1) and b=b_post
psi_9 = kron_list([H_KET]*m9)
# Project onto Z-checks B_j = (-1)^{b_post[j]}
v_proj = psi_9.copy()
for j_row, bj in enumerate(b_post):
    # Z(HZ_9[j_row]) is diagonal in computational basis!
    diag = np.ones(2**m9)
    mask = 0
    for q in range(m9):
        if HZ_9[j_row, q]: mask |= (1 << (m9 - 1 - q))
    for idx in range(2**m9):
        if bin(idx & mask).count('1') % 2 == 1:
            diag[idx] = -1.0
    v_proj = 0.5 * (v_proj + (1 - 2*int(bj)) * diag * v_proj)
# Project onto X-checks A_1, A_2, A_3, A_4 with outcomes a_1=0, a_2=0, a_3=0, a_4=1
def apply_X_vec(vec, r_vec, m):
    mask = 0
    for q in range(m):
        if r_vec[q]: mask |= (1 << (m - 1 - q))
    idx = np.arange(2**m) ^ mask
    return vec[idx]
for i_row, ai in [(1, 0), (2, 0), (3, 0), (4, 1)]:
    v_proj = 0.5 * (v_proj + (1 - 2*ai) * apply_X_vec(v_proj, HX_9[i_row], m9))
v_a0_0 = 0.5 * (v_proj + apply_X_vec(v_proj, HX_9[0], m9))
v_a0_1 = 0.5 * (v_proj - apply_X_vec(v_proj, HX_9[0], m9))
p_a0_0_born = float(np.vdot(v_a0_0, v_a0_0).real)
p_a0_1_born = float(np.vdot(v_a0_1, v_a0_1).real)
p_cond_born = p_a0_0_born / (p_a0_0_born + p_a0_1_born)
print(f"  Direct 9-qubit Hilbert-space Born check (R=1, j=1): formula={p0_formula_9:.12f}, Born={p_cond_born:.12f}, diff={abs(p0_formula_9 - p_cond_born):.3e}")
assert abs(p0_formula_9 - p_cond_born) < 1e-14

print("\nALL 5 VERIFICATION SUITES PASSED TO MACHINE PRECISION!")
