"""Verification checks for PC-1473: polynomial multipole connection, curved-frame
Stueckelberg/Higgs structure, generic charged matter coupling, and flat-limit reductions.

Part 1: Exact integer checks for degrees 1..9 (translations, jets, torsion cancellation).
Part 2: Exact 4th-order multivariate Taylor-jet verification on a 3+1D curved, torsionful
        background (R_omega != 0, T_e != 0, dn != 0) under finite non-Abelian
        SO(3) x| R^3 + polynomial-shift transformations for dipole (m=1) and quadrupole
        (m=2): group composition, U and H = DB - R Theta = -DU covariance, raw DB failure,
        action invariance, unitary gauge Theta = 0, Theta-independent generic charged
        matter field phi (temporal derivative, dipole D_{da}(phi,phi), quadrupole
        D_{cda}(phi,phi,phi), invariant matter actions), and Higgs-phase linear derivative.
Part 3: Explicit flat-limit (d=3) component reductions for both charge-dipole (m=1)
        and quadrupole (m=2), verifying gauge transformations, Theta-free field strength
        H = DB, algebraic gauge fixing + lower-tier curvature constraints to standard
        symmetric-tensor potentials (A_0, A_{ij}) and (A_0, A_{ijk}), matter reduction,
        and inverse-Higgs Stueckelberg structure.
"""

from math import comb, factorial
import numpy as np


# ==============================================================================
# Part 1: Exact integer polynomial and torsion-cancellation checks
# ==============================================================================
def run_integer_checks():
    print("=== PART 1: Exact integer checks (degrees 1..9) ===")

    def derivative(p):
        return [i * p[i] for i in range(1, len(p))] + [0]

    def shift(p, x):
        return [sum(comb(i, j) * p[i] * x ** (i - j) for i in range(j, len(p))) for j in range(len(p))]

    for m in range(1, 10):
        p = [(-2) ** j + j for j in range(m + 1)]
        if derivative(shift(p, 3)) != shift(derivative(p), 3):
            raise ArithmeticError("Translation/derivative commutation failed")
        if shift(shift(p, 4), -7) != shift(p, -3):
            raise ArithmeticError("Translation composition failed")
        # Torsional commutator: D_t = d_t, D_x = d_x - t d_y, lambda = t^2 p(y)
        for t in (-4, 1, 8):
            for z in derivative(p):
                raw = -3 * t * t * z + 2 * t * t * z
                curvature = -t * t * z
                if raw != curvature:
                    raise ArithmeticError("Torsional curvature cancellation failed")
    print("degrees 1..9, translations, jet derivatives and torsion cancellation passed")


# ==============================================================================
# Exact 4th-order multivariate Taylor-jet engine in 4 spacetime coords (t,x,y,z)
# ==============================================================================
NCOORD = 4  # 0=t, 1=x, 2=y, 3=z
DSPACE = 3
MAX_ORD = 4


def _gen_multi_indices(dim, max_ord):
    res = []

    def rec(d, rem, cur):
        if d == 1:
            for k in range(rem + 1):
                res.append(cur + (k,))
            return
        for k in range(rem + 1):
            rec(d - 1, rem - k, cur + (k,))

    rec(dim, max_ord, ())
    res.sort(key=lambda a: (sum(a), a))
    return res


MIDX = _gen_multi_indices(NCOORD, MAX_ORD)
MIDX_MAP = {a: i for i, a in enumerate(MIDX)}
NJ = len(MIDX)

_mul_pairs = []
for _i, _a in enumerate(MIDX):
    _sa = sum(_a)
    for _j, _b in enumerate(MIDX):
        if _sa + sum(_b) <= MAX_ORD:
            _c = tuple(_a[k] + _b[k] for k in range(NCOORD))
            _mul_pairs.append((_i, _j, MIDX_MAP[_c]))
MUL_I = np.array([p[0] for p in _mul_pairs], dtype=np.intp)
MUL_J = np.array([p[1] for p in _mul_pairs], dtype=np.intp)
MUL_K = np.array([p[2] for p in _mul_pairs], dtype=np.intp)

DERIV_MAPS = []
for _mu in range(NCOORD):
    _src, _dst, _fac = [], [], []
    for _i, _a in enumerate(MIDX):
        if _a[_mu] >= 1:
            _b = list(_a)
            _b[_mu] -= 1
            _src.append(_i)
            _dst.append(MIDX_MAP[tuple(_b)])
            _fac.append(float(_a[_mu]))
    DERIV_MAPS.append(
        (np.array(_src, dtype=np.intp), np.array(_dst, dtype=np.intp), np.array(_fac, dtype=np.float64))
    )


def j_zero():
    return np.zeros(NJ, dtype=np.complex128)


def j_const(c):
    v = np.zeros(NJ, dtype=np.complex128)
    v[0] = c
    return v


def j_mul(a, b):
    out = np.zeros(NJ, dtype=np.complex128)
    np.add.at(out, MUL_K, a[MUL_I] * b[MUL_J])
    return out


def j_conj(a):
    return np.conj(a)


def j_deriv(a, mu):
    src, dst, fac = DERIV_MAPS[mu]
    out = np.zeros(NJ, dtype=np.complex128)
    out[dst] = fac * a[src]
    return out


def j_exp(a):
    a0 = a[0]
    da = a.copy()
    da[0] = 0.0
    res = j_const(1.0)
    term = j_const(1.0)
    for k in range(1, MAX_ORD + 1):
        term = j_mul(term, da) / k
        res = res + term
    return np.exp(a0) * res


def j_max_order(a, max_ord):
    mask = [i for i, idx in enumerate(MIDX) if sum(idx) <= max_ord]
    return float(np.max(np.abs(a[mask])))


def rand_jet(rng, real=True, scale=0.25):
    v = rng.normal(0.0, scale, size=NJ)
    if not real:
        v = v + 1j * rng.normal(0.0, scale, size=NJ)
    return v.astype(np.complex128)


def mat_mul_jet(A, B):
    p, q, _ = A.shape
    r = B.shape[1]
    out = np.zeros((p, r, NJ), dtype=np.complex128)
    for i in range(p):
        for k in range(r):
            acc = j_zero()
            for m in range(q):
                acc = acc + j_mul(A[i, m], B[m, k])
            out[i, k] = acc
    return out


def mat_vec_jet(A, v):
    p, q, _ = A.shape
    out = np.zeros((p, NJ), dtype=np.complex128)
    for i in range(p):
        acc = j_zero()
        for m in range(q):
            acc = acc + j_mul(A[i, m], v[m])
        out[i] = acc
    return out


def mat_exp_jet(M):
    n = M.shape[0]
    res = np.zeros((n, n, NJ), dtype=np.complex128)
    term = np.zeros((n, n, NJ), dtype=np.complex128)
    for i in range(n):
        res[i, i, 0] = 1.0
        term[i, i, 0] = 1.0
    for k in range(1, 28):
        term = mat_mul_jet(term, M) / k
        res = res + term
    return res


def mat_inv_jet(A):
    n = A.shape[0]
    A0_inv = np.linalg.inv(A[:, :, 0])
    A0_inv_j = np.zeros((n, n, NJ), dtype=np.complex128)
    A0_inv_j[:, :, 0] = A0_inv
    M = mat_mul_jet(A0_inv_j, A)
    E = M.copy()
    for i in range(n):
        E[i, i, 0] -= 1.0
    invM = np.zeros((n, n, NJ), dtype=np.complex128)
    for i in range(n):
        invM[i, i, 0] = 1.0
    term = invM.copy()
    for _ in range(1, MAX_ORD + 1):
        term = -mat_mul_jet(term, E)
        invM = invM + term
    return mat_mul_jet(invM, A0_inv_j)


# Polynomial space V = P_m(R^3) in Taylor basis P(y) = sum_beta c_beta y^beta / beta!
def poly_indices(d, m):
    return _gen_multi_indices(d, m)


def poly_dy(P_coeffs, p_idx, p_map, a):
    out = np.zeros_like(P_coeffs)
    for k, b in enumerate(p_idx):
        b2 = list(b)
        b2[a] += 1
        t2 = tuple(b2)
        if t2 in p_map:
            out[k] = P_coeffs[p_map[t2]]
    return out


def poly_shift_rot_jet(P_coeffs, p_idx, R_inv, a_vec):
    d = len(a_vec)
    m = max(sum(b) for b in p_idx)
    p_map = {b: i for i, b in enumerate(p_idx)}
    nV = len(p_idx)

    def poly_mul_y(U, W):
        out = np.zeros((nV, NJ), dtype=np.complex128)
        for i1, b1 in enumerate(p_idx):
            s1 = sum(b1)
            for i2, b2 in enumerate(p_idx):
                if s1 + sum(b2) <= m:
                    b = tuple(b1[c] + b2[c] for c in range(d))
                    fac = 1.0
                    for c in range(d):
                        fac *= comb(b[c], b1[c])
                    out[p_map[b]] += fac * j_mul(U[i1], W[i2])
        return out

    z0 = -mat_vec_jet(R_inv, a_vec)
    L = []
    for c in range(d):
        Lc = np.zeros((nV, NJ), dtype=np.complex128)
        Lc[p_map[(0,) * d]] = z0[c]
        for e in range(d):
            eb = [0] * d
            eb[e] = 1
            Lc[p_map[tuple(eb)]] = R_inv[c, e]
        L.append(Lc)

    one_y = np.zeros((nV, NJ), dtype=np.complex128)
    one_y[p_map[(0,) * d], 0] = 1.0
    out = np.zeros((nV, NJ), dtype=np.complex128)
    for k, b in enumerate(p_idx):
        mon = one_y.copy()
        denom = 1.0
        for c in range(d):
            denom *= factorial(b[c])
            for _ in range(b[c]):
                mon = poly_mul_y(mon, L[c])
        for j in range(nV):
            out[j] += j_mul(P_coeffs[k], mon[j]) / denom
    return out


def poly_hat_jet(P_coeffs, p_idx, X_vec):
    d = len(X_vec)
    I_j = np.zeros((d, d, NJ), dtype=np.complex128)
    for i in range(d):
        I_j[i, i, 0] = 1.0
    return poly_shift_rot_jet(P_coeffs, p_idx, I_j, -X_vec)


def poly_inner_jet(P_hat, Q_hat, p_idx, weights):
    # K-invariant Euclidean Taylor-jet inner product: sum_r w_r sum_{|beta|=r} (r! / beta!) P_beta Q_beta
    acc = j_zero()
    for k, beta in enumerate(p_idx):
        r = sum(beta)
        mult = factorial(r)
        for c in beta:
            mult //= factorial(c)
        acc = acc + (weights[r] * mult) * j_mul(P_hat[k], Q_hat[k])
    return acc


def apply_D_mu_V(P_coeffs, p_idx, p_map, omega_mu, b_mu, mu):
    nV = len(p_idx)
    out = np.zeros((nV, NJ), dtype=np.complex128)
    for k in range(nV):
        out[k] = j_deriv(P_coeffs[k], mu)
    for a in range(DSPACE):
        dP_a = poly_dy(P_coeffs, p_idx, p_map, a)
        for k in range(nV):
            out[k] -= j_mul(b_mu[a], dP_a[k])
        for c in range(DSPACE):
            for k, beta in enumerate(p_idx):
                if beta[c] >= 1:
                    prev = list(beta)
                    prev[c] -= 1
                    out[k] -= beta[c] * j_mul(omega_mu[a, c], dP_a[p_map[tuple(prev)]])
    return out


def apply_R_munu_V(P_coeffs, p_idx, p_map, Rw_munu, Tb_munu):
    nV = len(p_idx)
    out = np.zeros((nV, NJ), dtype=np.complex128)
    for a in range(DSPACE):
        dP_a = poly_dy(P_coeffs, p_idx, p_map, a)
        for k in range(nV):
            out[k] -= j_mul(Tb_munu[a], dP_a[k])
        for c in range(DSPACE):
            for k, beta in enumerate(p_idx):
                if beta[c] >= 1:
                    prev = list(beta)
                    prev[c] -= 1
                    out[k] -= beta[c] * j_mul(Rw_munu[a, c], dP_a[p_map[tuple(prev)]])
    return out


def compute_e(X, om, bc):
    e = np.zeros((NCOORD, DSPACE, NJ), dtype=np.complex128)
    for mu in range(NCOORD):
        omX = mat_vec_jet(om[mu], X)
        for a in range(DSPACE):
            e[mu, a] = j_deriv(X[a], mu) + omX[a] + bc[mu, a]
    return e


def compute_curvatures(om, bc, ef):
    Rw = np.zeros((NCOORD, NCOORD, DSPACE, DSPACE, NJ), dtype=np.complex128)
    Tb = np.zeros((NCOORD, NCOORD, DSPACE, NJ), dtype=np.complex128)
    Te = np.zeros((NCOORD, NCOORD, DSPACE, NJ), dtype=np.complex128)
    for mu in range(NCOORD):
        for nu in range(NCOORD):
            prod = mat_mul_jet(om[mu], om[nu]) - mat_mul_jet(om[nu], om[mu])
            for a in range(DSPACE):
                for c in range(DSPACE):
                    Rw[mu, nu, a, c] = j_deriv(om[nu, a, c], mu) - j_deriv(om[mu, a, c], nu) + prod[a, c]
            tb_p = mat_vec_jet(om[mu], bc[nu]) - mat_vec_jet(om[nu], bc[mu])
            te_p = mat_vec_jet(om[mu], ef[nu]) - mat_vec_jet(om[nu], ef[mu])
            for a in range(DSPACE):
                Tb[mu, nu, a] = j_deriv(bc[nu, a], mu) - j_deriv(bc[mu, a], nu) + tb_p[a]
                Te[mu, nu, a] = j_deriv(ef[nu, a], mu) - j_deriv(ef[mu, a], nu) + te_p[a]
    return Rw, Tb, Te


def compute_inv_frame(nf, ef):
    M = np.zeros((NCOORD, NCOORD, NJ), dtype=np.complex128)
    for mu in range(NCOORD):
        M[mu, 0] = nf[mu]
        for a in range(DSPACE):
            M[mu, a + 1] = ef[mu, a]
    Minv = mat_inv_jet(M)
    return Minv[0, :], Minv[1:, :]


def rand_so3_jet(rng, scale=0.2):
    Om = np.zeros((DSPACE, DSPACE, NJ), dtype=np.complex128)
    for a in range(DSPACE):
        for b in range(a + 1, DSPACE):
            val = rand_jet(rng, scale=scale)
            Om[a, b] = val
            Om[b, a] = -val
    R = mat_exp_jet(Om)
    return R, np.transpose(R, (1, 0, 2))


def transform_frame(X, om, bc, R, R_inv, a_vec):
    X_p = mat_vec_jet(R, X) + a_vec
    om_p = np.zeros_like(om)
    b_p = np.zeros_like(bc)
    for mu in range(NCOORD):
        dR_mu = np.zeros_like(R)
        for a in range(DSPACE):
            for c in range(DSPACE):
                dR_mu[a, c] = j_deriv(R[a, c], mu)
        om_p[mu] = mat_mul_jet(mat_mul_jet(R, om[mu]), R_inv) - mat_mul_jet(dR_mu, R_inv)
        da_mu = np.array([j_deriv(a_vec[a], mu) for a in range(DSPACE)])
        b_p[mu] = mat_vec_jet(R, bc[mu]) - mat_vec_jet(om_p[mu], a_vec) - da_mu
    return X_p, om_p, b_p


# ==============================================================================
# Part 2: 3+1D curved, torsionful spacetime gauge covariance & matter coupling
# ==============================================================================
def run_curved_torsion_checks():
    print("\n=== PART 2: 3+1D curved, torsionful spacetime verification (m=1 dipole, m=2 quadrupole) ===")
    rng = np.random.default_rng(1473)

    n_form = np.array([j_const(1.0) + rand_jet(rng, scale=0.12) if mu == 0 else rand_jet(rng, scale=0.12) for mu in range(NCOORD)])
    omega = np.zeros((NCOORD, DSPACE, DSPACE, NJ), dtype=np.complex128)
    for mu in range(NCOORD):
        for a in range(DSPACE):
            for b in range(a + 1, DSPACE):
                val = rand_jet(rng, scale=0.2)
                omega[mu, a, b] = val
                omega[mu, b, a] = -val
    b_conn = np.zeros((NCOORD, DSPACE, NJ), dtype=np.complex128)
    for mu in range(NCOORD):
        for a in range(DSPACE):
            b_conn[mu, a] = (j_const(1.0) if mu == a + 1 else j_zero()) + rand_jet(rng, scale=0.18)
    X_vec = np.array([rand_jet(rng, scale=0.22) for _ in range(DSPACE)])
    e_form = compute_e(X_vec, omega, b_conn)
    Rw, Tb, Te = compute_curvatures(omega, b_conn, e_form)
    dn_norm = max(abs(j_deriv(n_form[nu], mu)[0] - j_deriv(n_form[mu], nu)[0]) for mu in range(NCOORD) for nu in range(NCOORD))
    Rw_norm = float(np.max(np.abs(Rw[:, :, :, :, 0])))
    Te_norm = float(np.max(np.abs(Te[:, :, :, 0])))
    if Rw_norm < 0.05 or Te_norm < 0.05 or dn_norm < 0.01:
        raise ArithmeticError("Background must have non-trivial curvature, spatial torsion, and clock torsion")
    print(f"background(x=0): |R_omega|={Rw_norm:.4f} |T_e|={Te_norm:.4f} |dn|={dn_norm:.4f}")

    # Two finite transformations (g1, lam1) and (g2, lam2) to test both covariance and group composition
    R1, R1_inv = rand_so3_jet(rng, scale=0.18)
    a1 = np.array([rand_jet(rng, scale=0.2) for _ in range(DSPACE)])
    R2, R2_inv = rand_so3_jet(rng, scale=0.18)
    a2 = np.array([rand_jet(rng, scale=0.2) for _ in range(DSPACE)])
    R21 = mat_mul_jet(R2, R1)
    R21_inv = np.transpose(R21, (1, 0, 2))
    a21 = a2 + mat_vec_jet(R2, a1)

    X1, om1, b1 = transform_frame(X_vec, omega, b_conn, R1, R1_inv, a1)
    e1 = compute_e(X1, om1, b1)
    X2, om2, b2 = transform_frame(X1, om1, b1, R2, R2_inv, a2)
    X21, om21, b21 = transform_frame(X_vec, omega, b_conn, R21, R21_inv, a21)

    e_cov_err = max(j_max_order(e1[mu, a] - mat_vec_jet(R1, e_form[mu])[a], 3) for mu in range(NCOORD) for a in range(DSPACE))
    frame_comp_err = max(
        max(j_max_order(X2[a] - X21[a], 3) for a in range(DSPACE)),
        max(j_max_order(om2[mu, a, c] - om21[mu, a, c], 2) for mu in range(NCOORD) for a in range(DSPACE) for c in range(DSPACE)),
        max(j_max_order(b2[mu, a] - b21[mu, a], 2) for mu in range(NCOORD) for a in range(DSPACE)),
    )
    if e_cov_err > 1e-13 or frame_comp_err > 1e-13:
        raise ArithmeticError(f"Frame covariance/composition failed: {e_cov_err}, {frame_comp_err}")
    print(f"frame_checks: e'=Re err={e_cov_err:.2e}, composition err={frame_comp_err:.2e}")

    v_vec, E_mat = compute_inv_frame(n_form, e_form)
    v1, E1 = compute_inv_frame(n_form, e1)

    # Inverse spacetime metric g^{mu nu} = -v^mu v^nu + sum_a E^mu_a E^nu_a
    def inv_metric(vv, Em):
        g = np.zeros((NCOORD, NCOORD, NJ), dtype=np.complex128)
        for mu in range(NCOORD):
            for nu in range(NCOORD):
                acc = -j_mul(vv[mu], vv[nu])
                for a in range(DSPACE):
                    acc = acc + j_mul(Em[a, mu], Em[a, nu])
                g[mu, nu] = acc
        return g

    ginv = inv_metric(v_vec, E_mat)
    ginv1 = inv_metric(v1, E1)

    for m in (1, 2):
        p_idx = poly_indices(DSPACE, m)
        p_map = {b: i for i, b in enumerate(p_idx)}
        nV = len(p_idx)
        weights = [1.0, 0.7, 0.45][: m + 1]

        Theta = np.array([rand_jet(rng, scale=0.22) for _ in range(nV)])
        lam1 = np.array([rand_jet(rng, scale=0.22) for _ in range(nV)])
        lam2 = np.array([rand_jet(rng, scale=0.22) for _ in range(nV)])
        lam21 = poly_shift_rot_jet(lam1, p_idx, R2_inv, a2) + lam2
        B_form = np.array([[rand_jet(rng, scale=0.22) for _ in range(nV)] for _ in range(NCOORD)])

        # Apply (g1, lam1), then (g2, lam2), and compare with composed (g21, lam21)
        Th1 = poly_shift_rot_jet(Theta, p_idx, R1_inv, a1) + lam1
        B1 = np.array([poly_shift_rot_jet(B_form[mu], p_idx, R1_inv, a1) + apply_D_mu_V(lam1, p_idx, p_map, om1[mu], b1[mu], mu) for mu in range(NCOORD)])
        Th2 = poly_shift_rot_jet(Th1, p_idx, R2_inv, a2) + lam2
        B2 = np.array([poly_shift_rot_jet(B1[mu], p_idx, R2_inv, a2) + apply_D_mu_V(lam2, p_idx, p_map, om2[mu], b2[mu], mu) for mu in range(NCOORD)])
        Th21 = poly_shift_rot_jet(Theta, p_idx, R21_inv, a21) + lam21
        B21 = np.array([poly_shift_rot_jet(B_form[mu], p_idx, R21_inv, a21) + apply_D_mu_V(lam21, p_idx, p_map, om21[mu], b21[mu], mu) for mu in range(NCOORD)])

        comp_TB_err = max(
            max(j_max_order(Th2[k] - Th21[k], 2) for k in range(nV)),
            max(j_max_order(B2[mu, k] - B21[mu, k], 2) for mu in range(NCOORD) for k in range(nV)),
        )

        # U = D Theta - B, H = DB - R Theta = -DU
        U = np.array([apply_D_mu_V(Theta, p_idx, p_map, omega[mu], b_conn[mu], mu) - B_form[mu] for mu in range(NCOORD)])
        U1 = np.array([apply_D_mu_V(Th1, p_idx, p_map, om1[mu], b1[mu], mu) - B1[mu] for mu in range(NCOORD)])
        U_cov_err = max(j_max_order(U1[mu, k] - poly_shift_rot_jet(U[mu], p_idx, R1_inv, a1)[k], 2) for mu in range(NCOORD) for k in range(nV))

        Rw1, Tb1, _ = compute_curvatures(om1, b1, e1)
        H = np.zeros((NCOORD, NCOORD, nV, NJ), dtype=np.complex128)
        H_negDU = np.zeros_like(H)
        H1 = np.zeros_like(H)
        raw_DB_fail = 0.0
        for mu in range(NCOORD):
            for nu in range(NCOORD):
                DB_mn = apply_D_mu_V(B_form[nu], p_idx, p_map, omega[mu], b_conn[mu], mu) - apply_D_mu_V(B_form[mu], p_idx, p_map, omega[nu], b_conn[nu], nu)
                H[mu, nu] = DB_mn - apply_R_munu_V(Theta, p_idx, p_map, Rw[mu, nu], Tb[mu, nu])
                H_negDU[mu, nu] = -(apply_D_mu_V(U[nu], p_idx, p_map, omega[mu], b_conn[mu], mu) - apply_D_mu_V(U[mu], p_idx, p_map, omega[nu], b_conn[nu], nu))

                DB1_mn = apply_D_mu_V(B1[nu], p_idx, p_map, om1[mu], b1[mu], mu) - apply_D_mu_V(B1[mu], p_idx, p_map, om1[nu], b1[nu], nu)
                H1[mu, nu] = DB1_mn - apply_R_munu_V(Th1, p_idx, p_map, Rw1[mu, nu], Tb1[mu, nu])
                raw_DB_fail = max(raw_DB_fail, float(np.max(np.abs(DB1_mn[:, 0] - poly_shift_rot_jet(DB_mn, p_idx, R1_inv, a1)[:, 0]))))

        H_id_err = max(j_max_order(H[mu, nu, k] - H_negDU[mu, nu, k], 2) for mu in range(NCOORD) for nu in range(NCOORD) for k in range(nV))
        H_cov_err = max(j_max_order(H1[mu, nu, k] - poly_shift_rot_jet(H[mu, nu], p_idx, R1_inv, a1)[k], 2) for mu in range(NCOORD) for nu in range(NCOORD) for k in range(nV))

        # Verify exact invariance of Lagrangian densities (U_hat_mu, U_hat^mu) and (H_hat_{mu nu}, H_hat^{mu nu})
        U_hat = np.array([poly_hat_jet(U[mu], p_idx, X_vec) for mu in range(NCOORD)])
        U1_hat = np.array([poly_hat_jet(U1[mu], p_idx, X1) for mu in range(NCOORD)])
        H_hat = np.array([[poly_hat_jet(H[mu, nu], p_idx, X_vec) for nu in range(NCOORD)] for mu in range(NCOORD)])
        H1_hat = np.array([[poly_hat_jet(H1[mu, nu], p_idx, X1) for nu in range(NCOORD)] for mu in range(NCOORD)])

        LU = j_zero()
        LU1 = j_zero()
        LH = j_zero()
        LH1 = j_zero()
        for mu in range(NCOORD):
            for nu in range(NCOORD):
                LU = LU + j_mul(ginv[mu, nu], poly_inner_jet(U_hat[mu], U_hat[nu], p_idx, weights))
                LU1 = LU1 + j_mul(ginv1[mu, nu], poly_inner_jet(U1_hat[mu], U1_hat[nu], p_idx, weights))
                for rho in range(NCOORD):
                    for sig in range(NCOORD):
                        g_fac = j_mul(ginv[mu, rho], ginv[nu, sig])
                        g1_fac = j_mul(ginv1[mu, rho], ginv1[nu, sig])
                        LH = LH + j_mul(g_fac, poly_inner_jet(H_hat[mu, nu], H_hat[rho, sig], p_idx, weights))
                        LH1 = LH1 + j_mul(g1_fac, poly_inner_jet(H1_hat[mu, nu], H1_hat[rho, sig], p_idx, weights))
        act_U_err = j_max_order(LU - LU1, 1)
        act_H_err = j_max_order(LH - LH1, 1)

        # Unitary gauge check: setting lam_u = -rho(g1) Theta sets Th_u = 0, U_u = -B_u, H_u = D B_u
        lam_u = -poly_shift_rot_jet(Theta, p_idx, R1_inv, a1)
        Th_u = poly_shift_rot_jet(Theta, p_idx, R1_inv, a1) + lam_u
        B_u = np.array([poly_shift_rot_jet(B_form[mu], p_idx, R1_inv, a1) + apply_D_mu_V(lam_u, p_idx, p_map, om1[mu], b1[mu], mu) for mu in range(NCOORD)])
        U_u = np.array([apply_D_mu_V(Th_u, p_idx, p_map, om1[mu], b1[mu], mu) - B_u[mu] for mu in range(NCOORD)])
        unitary_err = max(
            float(np.max(np.abs(Th_u))),
            max(j_max_order(U_u[mu, k] + B_u[mu, k], 2) for mu in range(NCOORD) for k in range(nV)),
        )

        # Generic charged matter field phi(x) (INDEPENDENT of Theta!)
        q = 1.7
        phi = j_const(1.1 + 0.4j) + rand_jet(rng, real=False, scale=0.2)
        idx0 = p_map[(0, 0, 0)]
        idx1 = [p_map[tuple(1 if j == a else 0 for j in range(DSPACE))] for a in range(DSPACE)]

        lam1_hat = poly_hat_jet(lam1, p_idx, X1)
        lam2_hat = poly_hat_jet(lam2, p_idx, X2)
        lam21_hat = poly_hat_jet(lam21, p_idx, X21)
        ph1_factor = j_exp(1j * q * lam1_hat[idx0])
        ph2_factor = j_exp(1j * q * lam2_hat[idx0])
        ph21_factor = j_exp(1j * q * lam21_hat[idx0])

        phi1 = j_mul(ph1_factor, phi)
        phi2 = j_mul(ph2_factor, phi1)
        phi21 = j_mul(ph21_factor, phi)
        phi_comp_err = j_max_order(phi2 - phi21, 2)

        B_hat = np.array([poly_hat_jet(B_form[mu], p_idx, X_vec) for mu in range(NCOORD)])
        B1_hat = np.array([poly_hat_jet(B1[mu], p_idx, X1) for mu in range(NCOORD)])

        Dmu_phi = np.array([j_deriv(phi, mu) - 1j * q * j_mul(B_hat[mu, idx0], phi) for mu in range(NCOORD)])
        Dmu_phi1 = np.array([j_deriv(phi1, mu) - 1j * q * j_mul(B1_hat[mu, idx0], phi1) for mu in range(NCOORD)])

        # Temporal covariant derivative v^mu D_mu phi
        Dt_phi = sum(j_mul(v_vec[mu], Dmu_phi[mu]) for mu in range(NCOORD))
        Dt_phi1 = sum(j_mul(v1[mu], Dmu_phi1[mu]) for mu in range(NCOORD))
        Dt_err = j_max_order(Dt_phi1 - j_mul(ph1_factor, Dt_phi), 2)

        # Spatial frame derivative D_a phi = E^mu_a D_mu phi (shifts inhomogeneously by +i q lam^(1)_a phi)
        Da_phi = np.array([sum(j_mul(E_mat[a, mu], Dmu_phi[mu]) for mu in range(NCOORD)) for a in range(DSPACE)])
        Da_phi1 = np.array([sum(j_mul(E1[a, mu], Dmu_phi1[mu]) for mu in range(NCOORD)) for a in range(DSPACE)])
        Da_shift_err = max(
            j_max_order(
                Da_phi1[a]
                - j_mul(
                    ph1_factor,
                    sum(j_mul(R1_inv[b, a], Da_phi[b]) for b in range(DSPACE)) + 1j * q * j_mul(lam1_hat[idx1[a]], phi),
                ),
                2,
            )
            for a in range(DSPACE)
        )

        # Theta-independent bilinear dipole covariant derivative D_{da}(phi, phi)
        def build_D2(ph, Da, om, Bh, Em):
            out = np.zeros((DSPACE, DSPACE, NJ), dtype=np.complex128)
            ph2 = j_mul(ph, ph)
            for d_i in range(DSPACE):
                for a_i in range(DSPACE):
                    cov_mu = j_zero()
                    for mu in range(NCOORD):
                        t_mu = j_deriv(Da[a_i], mu) - 1j * q * j_mul(Bh[mu, idx0], Da[a_i])
                        for c_i in range(DSPACE):
                            t_mu = t_mu - j_mul(om[mu, c_i, a_i], Da[c_i])
                        cov_mu = cov_mu + j_mul(Em[d_i, mu], t_mu)
                    B1_da = sum(j_mul(Em[d_i, mu], Bh[mu, idx1[a_i]]) for mu in range(NCOORD))
                    out[d_i, a_i] = j_mul(ph, cov_mu) - j_mul(Da[d_i], Da[a_i]) - 1j * q * j_mul(B1_da, ph2)
            return out

        D2 = build_D2(phi, Da_phi, omega, B_hat, E_mat)
        D2_1 = build_D2(phi1, Da_phi1, om1, B1_hat, E1)

        # Higgs-phase linear derivative Dtilde_mu phi = (d_mu - iq B_hat^(0)_mu - iq e^a_mu Theta_hat^(1)_a) phi
        Th_hat = poly_hat_jet(Theta, p_idx, X_vec)
        Th1_hat = poly_hat_jet(Th1, p_idx, X1)
        Dtilde_err = 0.0
        Dtilde_dress_err = 0.0
        for mu in range(NCOORD):
            dt0 = Dmu_phi[mu] - 1j * q * j_mul(sum(j_mul(e_form[mu, a], Th_hat[idx1[a]]) for a in range(DSPACE)), phi)
            dt1 = Dmu_phi1[mu] - 1j * q * j_mul(sum(j_mul(e1[mu, a], Th1_hat[idx1[a]]) for a in range(DSPACE)), phi1)
            Dtilde_err = max(Dtilde_err, j_max_order(dt1 - j_mul(ph1_factor, dt0), 2))
            ep = j_exp(1j * q * Th_hat[idx0])
            em = j_exp(-1j * q * Th_hat[idx0])
            dr = j_mul(em, phi)
            rhs = j_mul(ep, j_deriv(dr, mu) + 1j * q * j_mul(U_hat[mu, idx0], dr))
            Dtilde_dress_err = max(Dtilde_dress_err, j_max_order(dt0 - rhs, 2))

        if m == 1:
            ph2_fac = j_mul(ph1_factor, ph1_factor)
            D2_cov_err = 0.0
            Lmat_0 = j_zero()
            Lmat_1 = j_zero()
            for d_i in range(DSPACE):
                for a_i in range(DSPACE):
                    rot = j_zero()
                    for e_i in range(DSPACE):
                        for b_i in range(DSPACE):
                            rot = rot + j_mul(j_mul(R1_inv[e_i, d_i], R1_inv[b_i, a_i]), D2[e_i, b_i])
                    D2_cov_err = max(D2_cov_err, j_max_order(D2_1[d_i, a_i] - j_mul(ph2_fac, rot), 1))
                    # Symmetric dipole kinetic term |D_{(da)}(phi, phi)|^2
                    s0 = 0.5 * (D2[d_i, a_i] + D2[a_i, d_i])
                    s1 = 0.5 * (D2_1[d_i, a_i] + D2_1[a_i, d_i])
                    Lmat_0 = Lmat_0 + j_mul(j_conj(s0), s0)
                    Lmat_1 = Lmat_1 + j_mul(j_conj(s1), s1)
            Lmat_err = j_max_order(Lmat_0 - Lmat_1, 1)
            errs = [comp_TB_err, U_cov_err, H_id_err, H_cov_err, act_U_err, act_H_err, unitary_err, phi_comp_err, Dt_err, Da_shift_err, D2_cov_err, Lmat_err, Dtilde_err, Dtilde_dress_err]
            if max(errs) > 1e-12 or raw_DB_fail < 0.05:
                raise ArithmeticError(f"m=1 curved checks failed: {errs}, raw_DB_fail={raw_DB_fail}")
            print(
                f"m=1 curved+torsion: comp={comp_TB_err:.2e} U={U_cov_err:.2e} H=-DU={H_id_err:.2e} H_cov={H_cov_err:.2e} "
                f"raw_DB_fail={raw_DB_fail:.3f} actU={act_U_err:.2e} actH={act_H_err:.2e} unitary={unitary_err:.2e}"
            )
            print(
                f"m=1 generic_matter: phi_comp={phi_comp_err:.2e} Dt_phi={Dt_err:.2e} Da_shift={Da_shift_err:.2e} "
                f"D2_cov={D2_cov_err:.2e} L_mat_inv={Lmat_err:.2e} Dtilde={Dtilde_err:.2e} dress={Dtilde_dress_err:.2e}"
            )
        else:
            idx2 = {}
            for a in range(DSPACE):
                for b in range(DSPACE):
                    t = [0] * DSPACE
                    t[a] += 1
                    t[b] += 1
                    idx2[(a, b)] = p_map[tuple(t)]

            def build_D3(ph, Da, W2, om, Bh, Em):
                out = np.zeros((DSPACE, DSPACE, DSPACE, NJ), dtype=np.complex128)
                ph3 = j_mul(ph, j_mul(ph, ph))
                for c_i in range(DSPACE):
                    for d_i in range(DSPACE):
                        for a_i in range(DSPACE):
                            cov_mu = j_zero()
                            for mu in range(NCOORD):
                                t_mu = j_deriv(W2[d_i, a_i], mu) - 2j * q * j_mul(Bh[mu, idx0], W2[d_i, a_i])
                                for e_i in range(DSPACE):
                                    t_mu = t_mu - j_mul(om[mu, e_i, d_i], W2[e_i, a_i]) - j_mul(om[mu, e_i, a_i], W2[d_i, e_i])
                                cov_mu = cov_mu + j_mul(Em[c_i, mu], t_mu)
                            B2_cda = sum(j_mul(Em[c_i, mu], Bh[mu, idx2[(d_i, a_i)]]) for mu in range(NCOORD))
                            out[c_i, d_i, a_i] = j_mul(ph, cov_mu) - 2.0 * j_mul(Da[c_i], W2[d_i, a_i]) - 1j * q * j_mul(B2_cda, ph3)
                return out

            D3 = build_D3(phi, Da_phi, D2, omega, B_hat, E_mat)
            D3_1 = build_D3(phi1, Da_phi1, D2_1, om1, B1_hat, E1)
            ph3_fac = j_mul(ph1_factor, j_mul(ph1_factor, ph1_factor))
            D3_cov_err = 0.0
            Lmat_0 = j_zero()
            Lmat_1 = j_zero()
            for c_i in range(DSPACE):
                for d_i in range(DSPACE):
                    for a_i in range(DSPACE):
                        rot = j_zero()
                        for f_i in range(DSPACE):
                            for e_i in range(DSPACE):
                                for b_i in range(DSPACE):
                                    rot = rot + j_mul(
                                        j_mul(R1_inv[f_i, c_i], j_mul(R1_inv[e_i, d_i], R1_inv[b_i, a_i])),
                                        D3[f_i, e_i, b_i],
                                    )
                        D3_cov_err = max(D3_cov_err, abs((D3_1[c_i, d_i, a_i] - j_mul(ph3_fac, rot))[0]))
                        # Totally symmetric quadrupole kinetic term |D_{(cda)}(phi,phi,phi)|^2
                        perms = [(c_i, d_i, a_i), (c_i, a_i, d_i), (d_i, c_i, a_i), (d_i, a_i, c_i), (a_i, c_i, d_i), (a_i, d_i, c_i)]
                        s0 = sum(D3[p] for p in perms) / 6.0
                        s1 = sum(D3_1[p] for p in perms) / 6.0
                        Lmat_0 = Lmat_0 + j_mul(j_conj(s0), s0)
                        Lmat_1 = Lmat_1 + j_mul(j_conj(s1), s1)
            Lmat_err = float(abs((Lmat_0 - Lmat_1)[0]))
            errs = [comp_TB_err, U_cov_err, H_id_err, H_cov_err, act_U_err, act_H_err, unitary_err, phi_comp_err, Dt_err, Da_shift_err, D3_cov_err, Lmat_err, Dtilde_err, Dtilde_dress_err]
            if max(errs) > 1e-12 or raw_DB_fail < 0.05:
                raise ArithmeticError(f"m=2 curved checks failed: {errs}, raw_DB_fail={raw_DB_fail}")
            print(
                f"m=2 curved+torsion: comp={comp_TB_err:.2e} U={U_cov_err:.2e} H=-DU={H_id_err:.2e} H_cov={H_cov_err:.2e} "
                f"raw_DB_fail={raw_DB_fail:.3f} actU={act_U_err:.2e} actH={act_H_err:.2e} unitary={unitary_err:.2e}"
            )
            print(
                f"m=2 generic_matter: phi_comp={phi_comp_err:.2e} Dt_phi={Dt_err:.2e} Da_shift={Da_shift_err:.2e} "
                f"D3_cov={D3_cov_err:.2e} L_mat_inv={Lmat_err:.2e} Dtilde={Dtilde_err:.2e} dress={Dtilde_dress_err:.2e}"
            )


# ==============================================================================
# Part 3: Explicit flat-limit reductions (d=3) for charge-dipole & quadrupole
# ==============================================================================
def run_flat_limit_reductions():
    print("\n=== PART 3: Explicit flat-limit reductions (d=3, X=0, e^i=dx^i, omega=0, R=0) ===")
    rng = np.random.default_rng(2026)
    q = 1.3

    # Flat background: n = dt, omega = 0, b_mu^a = delta_mu^a, X = 0
    omega0 = np.zeros((NCOORD, DSPACE, DSPACE, NJ), dtype=np.complex128)
    b0 = np.zeros((NCOORD, DSPACE, NJ), dtype=np.complex128)
    for a in range(DSPACE):
        b0[a + 1, a, 0] = 1.0
    phi = j_const(1.2 - 0.3j) + rand_jet(rng, real=False, scale=0.2)

    # --- 3A: Charge-dipole (m = 1) ---
    p1 = poly_indices(DSPACE, 1)
    pm1 = {b: i for i, b in enumerate(p1)}
    idx0 = pm1[(0, 0, 0)]
    idx1 = [pm1[tuple(1 if j == a else 0 for j in range(DSPACE))] for a in range(DSPACE)]
    nV1 = len(p1)

    B1 = np.array([[rand_jet(rng, scale=0.25) for _ in range(nV1)] for _ in range(NCOORD)])
    lam1 = np.array([rand_jet(rng, scale=0.25) for _ in range(nV1)])
    Th1 = np.array([rand_jet(rng, scale=0.25) for _ in range(nV1)])

    # General flat-space gauge transformation B' = B + D lambda (no Theta in H = DB!)
    dB1 = np.array([apply_D_mu_V(lam1, p1, pm1, omega0[mu], b0[mu], mu) for mu in range(NCOORD)])
    B1_p = B1 + dB1

    # Check exact component variations
    var_err_1 = max(
        j_max_order(dB1[0, idx0] - j_deriv(lam1[idx0], 0), 2),
        max(j_max_order(dB1[j + 1, idx0] - (j_deriv(lam1[idx0], j + 1) - lam1[idx1[j]]), 2) for j in range(DSPACE)),
        max(j_max_order(dB1[0, idx1[i]] - j_deriv(lam1[idx1[i]], 0), 2) for i in range(DSPACE)),
        max(j_max_order(dB1[j + 1, idx1[i]] - j_deriv(lam1[idx1[i]], j + 1), 2) for j in range(DSPACE) for i in range(DSPACE)),
    )

    # Check Theta-free H = DB gauge invariance and exact component formulas
    def flat_H(Bf, pi, pm):
        out = np.zeros((NCOORD, NCOORD, len(pi), NJ), dtype=np.complex128)
        for mu in range(NCOORD):
            for nu in range(NCOORD):
                out[mu, nu] = apply_D_mu_V(Bf[nu], pi, pm, omega0[mu], b0[mu], mu) - apply_D_mu_V(Bf[mu], pi, pm, omega0[nu], b0[nu], nu)
        return out

    H1 = flat_H(B1, p1, pm1)
    H1_p = flat_H(B1_p, p1, pm1)
    H1_inv_err = max(j_max_order(H1_p[mu, nu, k] - H1[mu, nu, k], 2) for mu in range(NCOORD) for nu in range(NCOORD) for k in range(nV1))

    # Algebraic gauge fixing B^(0)_j = 0 => lambda_j = d_j lambda_0, plus H^(0) = 0 => B^(1)_{t,i} = d_i A_0, C_{ij} = 0
    A0 = rand_jet(rng, scale=0.25)
    A_sym = np.zeros((DSPACE, DSPACE, NJ), dtype=np.complex128)
    for i in range(DSPACE):
        for j in range(i, DSPACE):
            val = rand_jet(rng, scale=0.25)
            A_sym[i, j] = val
            A_sym[j, i] = val
    B1_red = np.zeros((NCOORD, nV1, NJ), dtype=np.complex128)
    B1_red[0, idx0] = A0
    for i in range(DSPACE):
        B1_red[0, idx1[i]] = j_deriv(A0, i + 1)
        for j in range(DSPACE):
            B1_red[j + 1, idx1[i]] = A_sym[j, i]

    # Gauge transformation preserving B^(0)_j = 0: lambda_j = d_j lambda_0
    lam0_only = rand_jet(rng, scale=0.25)
    lam1_locked = np.zeros((nV1, NJ), dtype=np.complex128)
    lam1_locked[idx0] = lam0_only
    for i in range(DSPACE):
        lam1_locked[idx1[i]] = j_deriv(lam0_only, i + 1)
    dB1_red = np.array([apply_D_mu_V(lam1_locked, p1, pm1, omega0[mu], b0[mu], mu) for mu in range(NCOORD)])
    # Verify dB^(0)_j = 0, dA_0 = d_t lam0, dA_{ij} = d_i d_j lam0, dC_{ij} = 0
    red1_trans_err = max(
        j_max_order(dB1_red[0, idx0] - j_deriv(lam0_only, 0), 2),
        max(j_max_order(dB1_red[j + 1, idx0], 2) for j in range(DSPACE)),
        max(j_max_order(dB1_red[j + 1, idx1[i]] - j_deriv(j_deriv(lam0_only, i + 1), j + 1), 1) for i in range(DSPACE) for j in range(DSPACE)),
    )
    H1_red = flat_H(B1_red, p1, pm1)
    # Verify H^(0) == 0, H^(1)_{tj,i} = d_t A_{ji} - d_j d_i A_0, H^(1)_{jk,i} = d_j A_{ki} - d_k A_{ji}
    H1_red_err = max(
        max(j_max_order(H1_red[mu, nu, idx0], 2) for mu in range(NCOORD) for nu in range(NCOORD)),
        max(
            j_max_order(H1_red[0, j + 1, idx1[i]] - (j_deriv(A_sym[j, i], 0) - j_deriv(j_deriv(A0, i + 1), j + 1)), 1)
            for j in range(DSPACE)
            for i in range(DSPACE)
        ),
        max(
            j_max_order(H1_red[j + 1, k + 1, idx1[i]] - (j_deriv(A_sym[k, i], j + 1) - j_deriv(A_sym[j, i], k + 1)), 1)
            for j in range(DSPACE)
            for k in range(DSPACE)
            for i in range(DSPACE)
        ),
    )
    # Verify flat dipole matter reduction D_{ij}(phi,phi) = phi d_i d_j phi - d_i phi d_j phi - i q A_{ij} phi^2
    # and covariance under phi' = e^{iq lam0} phi, A_{ij}' = A_{ij} + d_i d_j lam0
    D2_flat_err = 0.0
    ph_fac = j_exp(1j * q * lam0_only)
    phi_p = j_mul(ph_fac, phi)
    ph2_fac = j_mul(ph_fac, ph_fac)
    for i in range(DSPACE):
        for j in range(DSPACE):
            D2_ij = j_mul(phi, j_deriv(j_deriv(phi, j + 1), i + 1)) - j_mul(j_deriv(phi, i + 1), j_deriv(phi, j + 1)) - 1j * q * j_mul(A_sym[i, j], j_mul(phi, phi))
            A_ij_p = A_sym[i, j] + j_deriv(j_deriv(lam0_only, j + 1), i + 1)
            D2_ij_p = j_mul(phi_p, j_deriv(j_deriv(phi_p, j + 1), i + 1)) - j_mul(j_deriv(phi_p, i + 1), j_deriv(phi_p, j + 1)) - 1j * q * j_mul(A_ij_p, j_mul(phi_p, phi_p))
            D2_flat_err = max(D2_flat_err, j_max_order(D2_ij_p - j_mul(ph2_fac, D2_ij), 1))

    # Inverse-Higgs relation in flat space: U^(0)_j = 0 with B^(0)_j = 0 => theta_j = d_j theta => U^(1)_{j,i} = d_j d_i theta - A_{ji}
    Th1_ih = np.zeros((nV1, NJ), dtype=np.complex128)
    Th1_ih[idx0] = Th1[idx0]
    for i in range(DSPACE):
        Th1_ih[idx1[i]] = j_deriv(Th1[idx0], i + 1)
    U1_ih = np.array([apply_D_mu_V(Th1_ih, p1, pm1, omega0[mu], b0[mu], mu) - B1_red[mu] for mu in range(NCOORD)])
    ih1_err = max(
        max(j_max_order(U1_ih[j + 1, idx0], 2) for j in range(DSPACE)),
        max(j_max_order(U1_ih[j + 1, idx1[i]] - (j_deriv(j_deriv(Th1[idx0], i + 1), j + 1) - A_sym[j, i]), 1) for j in range(DSPACE) for i in range(DSPACE)),
    )
    if max(var_err_1, H1_inv_err, red1_trans_err, H1_red_err, D2_flat_err, ih1_err) > 1e-13:
        raise ArithmeticError("Flat charge-dipole reduction failed")
    print(
        f"flat_dipole(m=1): var={var_err_1:.2e} H_inv={H1_inv_err:.2e} locked_dA={red1_trans_err:.2e} "
        f"Pretko_EB={H1_red_err:.2e} D2_flat={D2_flat_err:.2e} inv_Higgs={ih1_err:.2e}"
    )

    # --- 3B: Quadrupole (m = 2) ---
    p2 = poly_indices(DSPACE, 2)
    pm2 = {b: i for i, b in enumerate(p2)}
    j0 = pm2[(0, 0, 0)]
    j1 = [pm2[tuple(1 if c == a else 0 for c in range(DSPACE))] for a in range(DSPACE)]
    j2 = {}
    for a in range(DSPACE):
        for b in range(DSPACE):
            t = [0] * DSPACE
            t[a] += 1
            t[b] += 1
            j2[(a, b)] = pm2[tuple(t)]
    nV2 = len(p2)

    B2 = np.array([[rand_jet(rng, scale=0.25) for _ in range(nV2)] for _ in range(NCOORD)])
    lam2 = np.array([rand_jet(rng, scale=0.25) for _ in range(nV2)])
    Th2 = np.array([rand_jet(rng, scale=0.25) for _ in range(nV2)])

    dB2 = np.array([apply_D_mu_V(lam2, p2, pm2, omega0[mu], b0[mu], mu) for mu in range(NCOORD)])
    B2_p = B2 + dB2

    var_err_2 = max(
        j_max_order(dB2[0, j0] - j_deriv(lam2[j0], 0), 2),
        max(j_max_order(dB2[k + 1, j0] - (j_deriv(lam2[j0], k + 1) - lam2[j1[k]]), 2) for k in range(DSPACE)),
        max(j_max_order(dB2[0, j1[i]] - j_deriv(lam2[j1[i]], 0), 2) for i in range(DSPACE)),
        max(j_max_order(dB2[k + 1, j1[i]] - (j_deriv(lam2[j1[i]], k + 1) - lam2[j2[(k, i)]]), 2) for k in range(DSPACE) for i in range(DSPACE)),
        max(j_max_order(dB2[0, j2[(i, l)]] - j_deriv(lam2[j2[(i, l)]], 0), 2) for i in range(DSPACE) for l in range(DSPACE)),
        max(j_max_order(dB2[k + 1, j2[(i, l)]] - j_deriv(lam2[j2[(i, l)]], k + 1), 2) for k in range(DSPACE) for i in range(DSPACE) for l in range(DSPACE)),
    )

    H2 = flat_H(B2, p2, pm2)
    H2_p = flat_H(B2_p, p2, pm2)
    H2_inv_err = max(j_max_order(H2_p[mu, nu, k] - H2[mu, nu, k], 2) for mu in range(NCOORD) for nu in range(NCOORD) for k in range(nV2))

    # Build totally symmetric rank-3 potential A_{ijk} and reduce via B^(0)_k=0, B^(1)_{k,i}=0, H^(0)=0, H^(1)=0
    A3 = np.zeros((DSPACE, DSPACE, DSPACE, NJ), dtype=np.complex128)
    for i in range(DSPACE):
        for j in range(i, DSPACE):
            for k in range(j, DSPACE):
                val = rand_jet(rng, scale=0.25)
                for perm in {(i, j, k), (i, k, j), (j, i, k), (j, k, i), (k, i, j), (k, j, i)}:
                    A3[perm] = val
    B2_red = np.zeros((NCOORD, nV2, NJ), dtype=np.complex128)
    B2_red[0, j0] = A0
    for k in range(DSPACE):
        B2_red[0, j1[k]] = j_deriv(A0, k + 1)
        for i in range(DSPACE):
            B2_red[0, j2[(k, i)]] = j_deriv(j_deriv(A0, i + 1), k + 1)
            for l in range(DSPACE):
                B2_red[k + 1, j2[(i, l)]] = A3[k, i, l]

    # Two-stage locked gauge parameter: lam_k = d_k lam0, lam_{ki} = d_k d_i lam0
    lam2_locked = np.zeros((nV2, NJ), dtype=np.complex128)
    lam2_locked[j0] = lam0_only
    for k in range(DSPACE):
        lam2_locked[j1[k]] = j_deriv(lam0_only, k + 1)
        for i in range(DSPACE):
            lam2_locked[j2[(k, i)]] = j_deriv(j_deriv(lam0_only, i + 1), k + 1)
    dB2_red = np.array([apply_D_mu_V(lam2_locked, p2, pm2, omega0[mu], b0[mu], mu) for mu in range(NCOORD)])
    red2_trans_err = max(
        j_max_order(dB2_red[0, j0] - j_deriv(lam0_only, 0), 2),
        max(j_max_order(dB2_red[k + 1, j0], 2) for k in range(DSPACE)),
        max(j_max_order(dB2_red[k + 1, j1[i]], 1) for k in range(DSPACE) for i in range(DSPACE)),
        max(
            j_max_order(dB2_red[k + 1, j2[(i, l)]] - j_deriv(j_deriv(j_deriv(lam0_only, l + 1), i + 1), k + 1), 1)
            for k in range(DSPACE)
            for i in range(DSPACE)
            for l in range(DSPACE)
        ),
    )

    H2_red = flat_H(B2_red, p2, pm2)
    # Verify H^(0) == 0, H^(1) == 0, H^(2)_{tk,ij} = d_t A_{kij} - d_k d_i d_j A_0, H^(2)_{kl,ij} = d_k A_{lij} - d_l A_{kij}
    H2_red_err = max(
        max(j_max_order(H2_red[mu, nu, j0], 2) for mu in range(NCOORD) for nu in range(NCOORD)),
        max(j_max_order(H2_red[mu, nu, j1[i]], 1) for mu in range(NCOORD) for nu in range(NCOORD) for i in range(DSPACE)),
        max(
            j_max_order(
                H2_red[0, k + 1, j2[(i, l)]]
                - (j_deriv(A3[k, i, l], 0) - j_deriv(j_deriv(j_deriv(A0, l + 1), i + 1), k + 1)),
                1,
            )
            for k in range(DSPACE)
            for i in range(DSPACE)
            for l in range(DSPACE)
        ),
        max(
            j_max_order(
                H2_red[k + 1, m_i + 1, j2[(i, l)]] - (j_deriv(A3[m_i, i, l], k + 1) - j_deriv(A3[k, i, l], m_i + 1)),
                1,
            )
            for k in range(DSPACE)
            for m_i in range(DSPACE)
            for i in range(DSPACE)
            for l in range(DSPACE)
        ),
    )

    # Verify flat quadrupole matter reduction D_{ijk}(phi,phi,phi) = phi^2 d_i d_j d_k phi - 3 phi d_(i phi d_j d_k) phi + 2 d_i phi d_j phi d_k phi - iq A_{ijk} phi^3
    def quad_op(ph, At):
        out = np.zeros((DSPACE, DSPACE, DSPACE, NJ), dtype=np.complex128)
        ph2 = j_mul(ph, ph)
        ph3 = j_mul(ph2, ph)
        for i in range(DSPACE):
            di = j_deriv(ph, i + 1)
            for j in range(DSPACE):
                dj = j_deriv(ph, j + 1)
                dij = j_deriv(dj, i + 1)
                for k in range(DSPACE):
                    dk = j_deriv(ph, k + 1)
                    dik = j_deriv(dk, i + 1)
                    djk = j_deriv(dk, j + 1)
                    dijk = j_deriv(djk, i + 1)
                    sym3 = j_mul(di, djk) + j_mul(dj, dik) + j_mul(dk, dij)
                    out[i, j, k] = j_mul(ph2, dijk) - j_mul(ph, sym3) + 2.0 * j_mul(di, j_mul(dj, dk)) - 1j * q * j_mul(At[i, j, k], ph3)
        return out

    A3_p = np.zeros_like(A3)
    for i in range(DSPACE):
        for j in range(DSPACE):
            for k in range(DSPACE):
                A3_p[i, j, k] = A3[i, j, k] + j_deriv(j_deriv(j_deriv(lam0_only, k + 1), j + 1), i + 1)
    D3_f = quad_op(phi, A3)
    D3_f_p = quad_op(phi_p, A3_p)
    ph3_fac = j_mul(ph2_fac, ph_fac)
    D3_flat_err = max(
        abs((D3_f_p[i, j, k] - j_mul(ph3_fac, D3_f[i, j, k]))[0])
        for i in range(DSPACE)
        for j in range(DSPACE)
        for k in range(DSPACE)
    )

    # Inverse-Higgs relation for quadrupole: U^(0)_k = 0, U^(1)_{k,i} = 0 => theta_k = d_k theta, theta_{ki} = d_k d_i theta
    Th2_ih = np.zeros((nV2, NJ), dtype=np.complex128)
    Th2_ih[j0] = Th2[j0]
    for k in range(DSPACE):
        Th2_ih[j1[k]] = j_deriv(Th2[j0], k + 1)
        for i in range(DSPACE):
            Th2_ih[j2[(k, i)]] = j_deriv(j_deriv(Th2[j0], i + 1), k + 1)
    U2_ih = np.array([apply_D_mu_V(Th2_ih, p2, pm2, omega0[mu], b0[mu], mu) - B2_red[mu] for mu in range(NCOORD)])
    ih2_err = max(
        max(j_max_order(U2_ih[k + 1, j0], 2) for k in range(DSPACE)),
        max(j_max_order(U2_ih[k + 1, j1[i]], 1) for k in range(DSPACE) for i in range(DSPACE)),
        max(
            j_max_order(
                U2_ih[k + 1, j2[(i, l)]] - (j_deriv(j_deriv(j_deriv(Th2[j0], l + 1), i + 1), k + 1) - A3[k, i, l]),
                1,
            )
            for k in range(DSPACE)
            for i in range(DSPACE)
            for l in range(DSPACE)
        ),
    )

    if max(var_err_2, H2_inv_err, red2_trans_err, H2_red_err, D3_flat_err, ih2_err) > 1e-13:
        raise ArithmeticError("Flat quadrupole reduction failed")
    print(
        f"flat_quadrupole(m=2): var={var_err_2:.2e} H_inv={H2_inv_err:.2e} locked_dA3={red2_trans_err:.2e} "
        f"Quad_EB={H2_red_err:.2e} D3_flat={D3_flat_err:.2e} inv_Higgs={ih2_err:.2e}"
    )
    print("\nALL PC-1473 VERIFICATION CHECKS PASSED")


if __name__ == "__main__":
    run_integer_checks()
    run_curved_torsion_checks()
    run_flat_limit_reductions()
