#!/usr/bin/env python3
"""Deterministic verification and calibration suite for QIQCOP op_92fc12b81d55a704:
Uniform modified log-Sobolev constant for one-dimensional Chen-Kastoryano-Gilyen Gibbs samplers.

Pure Python 3 standard library implementation (zero external dependencies).
Checks:
  1. Exact frequency-domain construction of the Chen-Kastoryano-Gilyen (CKG) Lindbladian
     L_{H,beta} with all single-site Pauli jumps, Gaussian filter width sigma = 1/beta,
     Gaussian KMS weights, and exact coherent correction B (arXiv:2311.09207v2 Cor. II.2;
     arXiv:2510.08533v2 Sec. II.5).
  2. Exact trace preservation, Gibbs stationarity L_{H,beta,*}(rho_beta) = 0, exact KMS
     detailed balance, and nonzero GNS asymmetry for noncommuting 1D spin chains (n = 1, 2, 3).
  3. Exact infinite-temperature / H = 0 depolarizing benchmark: exact n-independent spectral
     gap 4*alpha_{0,0} = 2*sqrt(2)*exp(-1/4) and MLSI lower bound alpha >= 2*alpha_{0,0}.
  4. Exact KMS spectral gap, GNS coercivity gap lambda_GNS (arXiv:2609.15902v1 Thm. 1.2 &
     Prop. 7.3), direct entropy-production MLSI ratios, and time-evolved relative entropy decay.
  5. Exponential Pimsner-Popa index collapse: C(E) = lambda_min(rho_beta)^{-1} >= d^n
     verified numerically on noncommuting chains and analytically on 1D Ising chains up to n=20,
     showing why finite-dimensional positivity in arXiv:2609.15902v1 does not yield uniform MLSI.
  6. --check-json candidate checker for finite 1D Hamiltonians and candidate states.
"""

import argparse
import cmath
import json
import math
import random
import sys
import time


# ---------------------------------------------------------------------------
# Pure Python complex linear algebra primitives
# ---------------------------------------------------------------------------

def zeros(n, m=None):
    if m is None:
        m = n
    return [[0j for _ in range(m)] for _ in range(n)]


def eye(n):
    M = zeros(n, n)
    for i in range(n):
        M[i][i] = 1.0 + 0j
    return M


def mat_add(A, B):
    n, m = len(A), len(A[0])
    return [[A[i][j] + B[i][j] for j in range(m)] for i in range(n)]


def mat_sub(A, B):
    n, m = len(A), len(A[0])
    return [[A[i][j] - B[i][j] for j in range(m)] for i in range(n)]


def mat_scale(c, A):
    return [[c * x for x in row] for row in A]


def mat_mul(A, B):
    n = len(A)
    k = len(A[0])
    m = len(B[0])
    C = zeros(n, m)
    for i in range(n):
        row_i = A[i]
        for t in range(k):
            a_it = row_i[t]
            if a_it == 0j:
                continue
            row_b = B[t]
            for j in range(m):
                C[i][j] += a_it * row_b[j]
    return C


def mat_dag(A):
    n, m = len(A), len(A[0])
    return [[A[j][i].conjugate() for j in range(n)] for i in range(m)]


def mat_trace(A):
    return sum(A[i][i] for i in range(len(A)))


def mat_norm_frob(A):
    return math.sqrt(sum(abs(x) ** 2 for row in A for x in row))


def kron(A, B):
    na, ma = len(A), len(A[0])
    nb, mb = len(B), len(B[0])
    C = zeros(na * nb, ma * mb)
    for i in range(na):
        for j in range(ma):
            a_ij = A[i][j]
            if a_ij == 0j:
                continue
            for p in range(nb):
                for q in range(mb):
                    C[i * nb + p][j * mb + q] = a_ij * B[p][q]
    return C


def kron_list(mats):
    res = mats[0]
    for m in mats[1:]:
        res = kron(res, m)
    return res


def hermitian_eigh(H, tol=1e-13, max_sweeps=80):
    """Sorted (ascending) eigenvalues and eigenvectors (columns) of a complex Hermitian matrix."""
    n = len(H)
    A = [[H[i][j] for j in range(n)] for i in range(n)]
    for i in range(n):
        A[i][i] = complex(A[i][i].real, 0.0)
        for j in range(i + 1, n):
            avg = 0.5 * (A[i][j] + A[j][i].conjugate())
            A[i][j] = avg
            A[j][i] = avg.conjugate()
    V = eye(n)
    for _ in range(max_sweeps):
        off_sq = 0.0
        for i in range(n):
            for j in range(i + 1, n):
                off_sq += abs(A[i][j]) ** 2
        if math.sqrt(2.0 * off_sq) <= tol:
            break
        for p in range(n):
            for q in range(p + 1, n):
                apq = A[p][q]
                mag = abs(apq)
                if mag <= tol * 1e-2:
                    continue
                phase = apq / mag
                app = A[p][p].real
                aqq = A[q][q].real
                tau = (aqq - app) / (2.0 * mag)
                t = 1.0 / (abs(tau) + math.sqrt(1.0 + tau * tau))
                if tau < 0.0:
                    t = -t
                c = 1.0 / math.sqrt(1.0 + t * t)
                s = t * c
                u_pp = c
                u_qp = -s * phase.conjugate()
                u_pq = s * phase
                u_qq = c
                for r in range(n):
                    arp, arq = A[r][p], A[r][q]
                    A[r][p] = arp * u_pp + arq * u_qp
                    A[r][q] = arp * u_pq + arq * u_qq
                u_pp_d, u_qp_d = u_pp.conjugate(), u_qp.conjugate()
                u_pq_d, u_qq_d = u_pq.conjugate(), u_qq.conjugate()
                for k in range(n):
                    apk, aqk = A[p][k], A[q][k]
                    A[p][k] = u_pp_d * apk + u_qp_d * aqk
                    A[q][k] = u_pq_d * apk + u_qq_d * aqk
                A[p][q] = 0j
                A[q][p] = 0j
                A[p][p] = complex(A[p][p].real, 0.0)
                A[q][q] = complex(A[q][q].real, 0.0)
                for r in range(n):
                    vrp, vrq = V[r][p], V[r][q]
                    V[r][p] = vrp * u_pp + vrq * u_qp
                    V[r][q] = vrp * u_pq + vrq * u_qq
    evals = [A[i][i].real for i in range(n)]
    order = sorted(range(n), key=lambda idx: evals[idx])
    sorted_evals = [evals[i] for i in order]
    evecs = [[V[r][i] for i in order] for r in range(n)]
    return sorted_evals, evecs


def herm_func(H, fn):
    """Apply scalar function fn to eigenvalues of Hermitian matrix H."""
    evals, V = hermitian_eigh(H)
    n = len(H)
    Vd = mat_dag(V)
    D_Vd = [[fn(evals[i]) * Vd[i][j] for j in range(n)] for i in range(n)]
    return mat_mul(V, D_Vd)


def vec_mat(M):
    """Row-major vectorization of an n x n matrix into length n^2 list."""
    return [x for row in M for x in row]


def unvec_mat(v, n):
    return [v[i * n:(i + 1) * n] for i in range(n)]


def mat_vec_mul(M, v):
    return [sum(row[j] * v[j] for j in range(len(v))) for row in M]


def mat_exp_taylor(A, t, steps=16):
    """Compute exp(t * A) by scaling-and-squaring with 8-term Taylor series."""
    n = len(A)
    normA = mat_norm_frob(A) * abs(t)
    s = max(0, int(math.ceil(math.log2(max(1.0, normA * 2.0)))))
    dt = t / (2 ** s)
    B = mat_scale(dt, A)
    res = eye(n)
    term = eye(n)
    for k in range(1, steps + 1):
        term = mat_scale(1.0 / k, mat_mul(term, B))
        res = mat_add(res, term)
        if mat_norm_frob(term) < 1e-15:
            break
    for _ in range(s):
        res = mat_mul(res, res)
    return res


# ---------------------------------------------------------------------------
# Spin-chain Hamiltonians & Exact CKG Lindbladian
# ---------------------------------------------------------------------------

I2 = eye(2)
X2 = [[0j, 1.0 + 0j], [1.0 + 0j, 0j]]
Y2 = [[0j, -1j], [1j, 0j]]
Z2 = [[1.0 + 0j, 0j], [0j, -1.0 + 0j]]
PAULIS_1 = [X2, Y2, Z2]


def single_site_op(n, site, op):
    return kron_list([op if i == site else I2 for i in range(n)])


def two_site_op(n, s1, op1, s2, op2):
    mats = [I2] * n
    mats[s1] = op1
    mats[s2] = op2
    return kron_list(mats)


def build_1d_tilted_ising(n, J=0.6, g=0.45, h=0.25):
    """1D open-boundary noncommuting tilted-field Ising chain with ||H_{b,b+1}|| <= 1."""
    dim = 2 ** n
    H = zeros(dim, dim)
    if n == 1:
        H = mat_add(mat_scale(g, X2), mat_scale(h, Z2))
        return H, abs(math.sqrt(g * g + h * h))
    max_bond_norm = 0.0
    for b in range(n - 1):
        # Split on-site fields cleanly across adjacent bonds
        wl = 1.0 if b == 0 else 0.5
        wr = 1.0 if b == n - 2 else 0.5
        Hb = mat_scale(J, two_site_op(n, b, Z2, b + 1, Z2))
        Hb = mat_add(Hb, mat_scale(wl * g, single_site_op(n, b, X2)))
        Hb = mat_add(Hb, mat_scale(wr * g, single_site_op(n, b + 1, X2)))
        Hb = mat_add(Hb, mat_scale(wl * h, single_site_op(n, b, Z2)))
        Hb = mat_add(Hb, mat_scale(wr * h, single_site_op(n, b + 1, Z2)))
        evals_b, _ = hermitian_eigh(Hb)
        max_bond_norm = max(max_bond_norm, max(abs(e) for e in evals_b))
        H = mat_add(H, Hb)
    return H, max_bond_norm


def ckg_alpha(nu1, nu2, beta):
    """Exact closed-form CKG Gaussian-filtered kernel alpha_{nu1, nu2} at sigma = 1/beta,
    omega_gamma = sigma_gamma = 1/beta (arXiv:2311.09207v2 Eq. (55)-(56), (69)).
    """
    x1 = beta * nu1
    x2 = beta * nu2
    expo = -0.25 - 0.25 * (x1 + x2) - (3.0 * x1 * x1 - 2.0 * x1 * x2 + 3.0 * x2 * x2) / 16.0
    return (1.0 / math.sqrt(2.0)) * math.exp(expo)


def build_ckg_generator(H, beta, n):
    """Construct exact CKG Lindbladian in energy eigenbasis and computational basis.
    Returns dict with energies, eigenbasis U, rho_beta, coherent B, and action helpers.
    """
    dim = len(H)
    evals, U = hermitian_eigh(H)
    Ud = mat_dag(U)
    # Gibbs state in eigenbasis and computational basis
    e_min = min(evals)
    weights = [math.exp(-beta * (e - e_min)) for e in evals]
    Z = sum(weights)
    probs = [w / Z for w in weights]
    rho_eig = zeros(dim, dim)
    for i in range(dim):
        rho_eig[i][i] = complex(probs[i], 0.0)
    rho_beta = mat_mul(mat_mul(U, rho_eig), Ud)

    # Single-site Pauli jump operators transformed to energy eigenbasis
    jumps_eig = []
    for site in range(n):
        for P in PAULIS_1:
            A_comp = single_site_op(n, site, P)
            A_eig = mat_mul(mat_mul(Ud, A_comp), U)
            jumps_eig.append(A_eig)

    # Precompute Bohr frequency matrix nu_{ij} = E_i - E_j
    # In energy eigenbasis: (A_nu)_{ij} = A_{ij} if E_i - E_j == nu else 0.
    # For general pair (i,j) with nu1 = E_i - E_j and (k,l) with nu2 = E_k - E_l:
    # Transition part on X (in eigenbasis):
    #   T_*(X)_{ik} = sum_a sum_{j,l} alpha(E_i - E_j, E_k - E_l) A^a_{ij} X_{jl} (A^a_{kl})^*
    # Decay operator R_diss (in eigenbasis):
    #   (R_diss)_{jl} = sum_a sum_{i,k?} Wait: (A_{nu2})^dag A_{nu1} has matrix element:
    #   ((A_{nu2})^dag A_{nu1})_{jl} = sum_i (A_{ij})^* ... careful!
    #   (A_{nu2})^dag has (j, i) entry (A_{ij})^* with nu2 = E_i - E_j;
    #   A_{nu1} has (i, l) entry A_{il} with nu1 = E_i - E_l!
    #   So (R_diss)_{jl} = sum_a sum_i alpha(E_i - E_l, E_i - E_j) (A^a_{ij})^* A^a_{il}.
    #   And its Bohr frequency is E_j - E_l = (E_i - E_l) - (E_i - E_j) = nu1 - nu2!
    # Coherent term B (in eigenbasis):
    #   B_{jl} = (i/2) * tanh(beta * (E_j - E_l) / 4) * (R_diss)_{jl}.

    # Precompute alpha table indexed by (i, j) pairs? Even faster: store jump entries!
    R_diss_eig = zeros(dim, dim)
    for A in jumps_eig:
        for i in range(dim):
            ei = evals[i]
            for j in range(dim):
                aij_c = A[i][j].conjugate()
                if abs(aij_c) < 1e-15:
                    continue
                nu2 = ei - evals[j]
                for l in range(dim):
                    ail = A[i][l]
                    if abs(ail) < 1e-15:
                        continue
                    nu1 = ei - evals[l]
                    R_diss_eig[j][l] += ckg_alpha(nu1, nu2, beta) * aij_c * ail

    B_eig = zeros(dim, dim)
    for j in range(dim):
        for l in range(dim):
            nu = evals[j] - evals[l]
            B_eig[j][l] = 0.5j * math.tanh(0.25 * beta * nu) * R_diss_eig[j][l]

    def apply_schrodinger_eig(X):
        """Apply L_{H,beta,*} to operator X expressed in energy eigenbasis."""
        out = zeros(dim, dim)
        # Coherent: -i [B, X]
        BX = mat_mul(B_eig, X)
        XB = mat_mul(X, B_eig)
        # Decay: -1/2 {R_diss, X}
        RX = mat_mul(R_diss_eig, X)
        XR = mat_mul(X, R_diss_eig)
        for i in range(dim):
            for k in range(dim):
                out[i][k] = -1j * (BX[i][k] - XB[i][k]) - 0.5 * (RX[i][k] + XR[i][k])
        # Transition: sum_a sum_{j,l} alpha(E_i - E_j, E_k - E_l) A_{ij} X_{jl} A_{kl}^*
        for A in jumps_eig:
            # Sparse nonzero lists per row
            nz = [[(j, A[i][j]) for j in range(dim) if abs(A[i][j]) > 1e-15] for i in range(dim)]
            for i in range(dim):
                ei = evals[i]
                nzi = nz[i]
                if not nzi:
                    continue
                for k in range(dim):
                    ek = evals[k]
                    nzk = nz[k]
                    if not nzk:
                        continue
                    s = 0j
                    for j, aij in nzi:
                        nu1 = ei - evals[j]
                        row_x = X[j]
                        for l, akl in nzk:
                            xjl = row_x[l]
                            if xjl == 0j:
                                continue
                            nu2 = ek - evals[l]
                            s += ckg_alpha(nu1, nu2, beta) * aij * xjl * akl.conjugate()
                    out[i][k] += s
        return out

    def apply_heisenberg_eig(Y):
        """Apply adjoint L_{H,beta} to observable Y in energy eigenbasis."""
        out = zeros(dim, dim)
        # Coherent: +i [B, Y]
        BY = mat_mul(B_eig, Y)
        YB = mat_mul(Y, B_eig)
        # Decay: -1/2 {R_diss, Y}
        RY = mat_mul(R_diss_eig, Y)
        YR = mat_mul(Y, R_diss_eig)
        for j in range(dim):
            for l in range(dim):
                out[j][l] = 1j * (BY[j][l] - YB[j][l]) - 0.5 * (RY[j][l] + YR[j][l])
        # Transition adjoint: sum_a sum_{i,k} alpha(E_i - E_j, E_k - E_l)^* A_{ij}^* Y_{ik} A_{kl}
        # Wait: Tr(Y^dag T_*(X)) = sum_{i,k} Y_{ik}^* sum_{j,l} alpha(E_i-E_j, E_k-E_l) A_{ij} X_{jl} A_{kl}^*
        # For Tr((T(Y))^dag X) = sum_{j,l} (T(Y)_{jl})^* X_{jl}, so:
        # T(Y)_{jl} = sum_{i,k} alpha(E_i-E_j, E_k-E_l)^* A_{ij}^* Y_{ik} A_{kl}.
        # Since alpha is real, alpha^* = alpha.
        for A in jumps_eig:
            nz_col = [[(i, A[i][j]) for i in range(dim) if abs(A[i][j]) > 1e-15] for j in range(dim)]
            for j in range(dim):
                ej = evals[j]
                nzj = nz_col[j]
                if not nzj:
                    continue
                for l in range(dim):
                    el = evals[l]
                    nzl = nz_col[l]
                    if not nzl:
                        continue
                    s = 0j
                    for i, aij in nzj:
                        nu1 = evals[i] - ej
                        row_y = Y[i]
                        aij_c = aij.conjugate()
                        for k, akl in nzl:
                            yik = row_y[k]
                            if yik == 0j:
                                continue
                            nu2 = evals[k] - el
                            s += ckg_alpha(nu1, nu2, beta) * aij_c * yik * akl
                    out[j][l] += s
        return out

    # Build dim^2 x dim^2 superoperator matrices in energy eigenbasis
    d2 = dim * dim
    L_sch_mat = zeros(d2, d2)
    L_hei_mat = zeros(d2, d2)
    for r in range(dim):
        for c in range(dim):
            col_idx = r * dim + c
            Erc = zeros(dim, dim)
            Erc[r][c] = 1.0 + 0j
            img_s = apply_schrodinger_eig(Erc)
            img_h = apply_heisenberg_eig(Erc)
            vs = vec_mat(img_s)
            vh = vec_mat(img_h)
            for row_idx in range(d2):
                L_sch_mat[row_idx][col_idx] = vs[row_idx]
                L_hei_mat[row_idx][col_idx] = vh[row_idx]

    return {
        "dim": dim,
        "evals": evals,
        "U": U,
        "Ud": Ud,
        "probs": probs,
        "rho_eig": rho_eig,
        "rho_beta": rho_beta,
        "B_eig": B_eig,
        "R_diss_eig": R_diss_eig,
        "L_sch_mat": L_sch_mat,
        "L_hei_mat": L_hei_mat,
        "apply_sch_eig": apply_schrodinger_eig,
        "apply_hei_eig": apply_heisenberg_eig,
    }


def relative_entropy(sigma, rho):
    """Quantum relative entropy D(sigma || rho) = Tr[sigma (ln sigma - ln rho)] using natural logs."""
    es, Vs = hermitian_eigh(sigma)
    er, Vr = hermitian_eigh(rho)
    # Tr(sigma ln sigma)
    s_log_s = sum(e * math.log(e) for e in es if e > 1e-15)
    # ln rho
    log_rho = herm_func(rho, lambda x: math.log(max(x, 1e-300)))
    s_log_r = mat_trace(mat_mul(sigma, log_rho)).real
    return max(0.0, s_log_s - s_log_r)


def entropy_production_ratio(ckg, sigma_eig):
    """Compute instantaneous differential MLSI quotient:
       hat_alpha(sigma) = -Tr[L_*(sigma) (ln sigma - ln rho_beta)] / (2 D(sigma || rho_beta)).
    """
    rho_eig = ckg["rho_eig"]
    D_val = relative_entropy(sigma_eig, rho_eig)
    if D_val < 1e-13:
        return None, D_val
    L_sig = ckg["apply_sch_eig"](sigma_eig)
    log_sig = herm_func(sigma_eig, lambda x: math.log(max(x, 1e-300)))
    log_rho = zeros(ckg["dim"], ckg["dim"])
    for i, p in enumerate(ckg["probs"]):
        log_rho[i][i] = complex(math.log(p), 0.0)
    diff_log = mat_sub(log_sig, log_rho)
    ep = -mat_trace(mat_mul(L_sig, diff_log)).real
    return ep / (2.0 * D_val), D_val


def analyze_gaps(ckg):
    """Compute KMS symmetry error, GNS asymmetry norm, KMS spectral gap, and GNS coercivity gap."""
    dim = ckg["dim"]
    d2 = dim * dim
    probs = ckg["probs"]
    L_h = ckg["L_hei_mat"]

    # KMS similarity: K = D_kms * L_hei * D_kms^{-1} where D_kms_{rc, rc} = (p_r p_c)^{1/4}
    # Because <X, Y>_KMS = Tr(rho^{1/2} X^dag rho^{1/2} Y) = sum_{r,c} (p_r p_c)^{1/2} X_{rc}^* Y_{rc}.
    d_kms = [((probs[r] * probs[c]) ** 0.25) for r in range(dim) for c in range(dim)]
    K_mat = [[(d_kms[i] * L_h[i][j] / d_kms[j]) for j in range(d2)] for i in range(d2)]
    kms_sym_err = mat_norm_frob(mat_sub(K_mat, mat_dag(K_mat)))

    # GNS similarity: G = D_gns * L_hei * D_gns^{-1} where D_gns_{rc, rc} = p_r^{1/2}
    # Because <X, Y>_GNS = Tr(rho X^dag Y) = sum_{r,c} p_r X_{rc}^* Y_{rc} (wait: Tr(rho X^dag Y)
    # = sum_{r,c} p_r (X^dag)_{rc} Y_{cr} = sum_{r,c} p_r X_{cr}^* Y_{cr} = sum_{r,c} p_c X_{rc}^* Y_{rc}!)
    # Check: (X^dag Y)_{rr} = sum_c (X^dag)_{rc} Y_{cr} = sum_c X_{cr}^* Y_{cr}, weighted by p_r ->
    # index (c, r) carries weight p_r, i.e., matrix entry (row=a, col=b) carries weight p_b!
    d_gns = [math.sqrt(probs[c]) for r in range(dim) for c in range(dim)]
    G_mat = [[(d_gns[i] * L_h[i][j] / d_gns[j]) for j in range(d2)] for i in range(d2)]
    gns_asym = mat_norm_frob(mat_sub(G_mat, mat_dag(G_mat)))

    # BKM similarity: B = D_bkm * L_hei * D_bkm^{-1} where <X, Y>_BKM = sum_{r,c} L(p_r, p_c) X_{rc}^* Y_{rc}
    # with logarithmic mean L(a, b) = (a - b) / (ln a - ln b) (and L(a, a) = a).
    def log_mean(a, b):
        if abs(a - b) < 1e-13 * max(a, b):
            return 0.5 * (a + b)
        return (a - b) / (math.log(a) - math.log(b))

    d_bkm = [math.sqrt(log_mean(probs[r], probs[c])) for r in range(dim) for c in range(dim)]
    B_mat = [[(d_bkm[i] * L_h[i][j] / d_bkm[j]) for j in range(d2)] for i in range(d2)]
    neg_B_sym = mat_scale(-0.5, mat_add(B_mat, mat_dag(B_mat)))
    evals_bkm, evecs_bkm = hermitian_eigh(neg_B_sym)

    # Symmetrized operators (-K) and (-(G + G^dag)/2)
    neg_K = mat_scale(-0.5, mat_add(K_mat, mat_dag(K_mat)))
    evals_kms, _ = hermitian_eigh(neg_K)
    neg_G_sym = mat_scale(-0.5, mat_add(G_mat, mat_dag(G_mat)))
    evals_gns, _ = hermitian_eigh(neg_G_sym)

    # Extract slowest non-trivial BKM mode as a traceless Hermitian state perturbation Delta = J_rho(X_slow)
    v_slow = [evecs_bkm[i][1] for i in range(d2)]
    # Perturbation in state space: Delta_{rc} = d_bkm[rc] * v_slow[rc] (since X_{rc} = v_slow[rc] / d_bkm[rc],
    # and J_rho(X)_{rc} = L(p_r, p_c) X_{rc} = d_bkm[rc] * v_slow[rc])
    delta_raw = unvec_mat([d_bkm[i] * v_slow[i] for i in range(d2)], dim)
    delta_h = mat_scale(0.5, mat_add(delta_raw, mat_dag(delta_raw)))
    if mat_norm_frob(delta_h) < 1e-10:
        delta_h = mat_scale(-0.5j, mat_sub(delta_raw, mat_dag(delta_raw)))
    # Remove any tiny trace drift and normalize
    tr_d = mat_trace(delta_h).real / dim
    for i in range(dim):
        delta_h[i][i] -= tr_d
    dnrm = mat_norm_frob(delta_h)
    delta_slow = mat_scale(1.0 / dnrm, delta_h) if dnrm > 1e-14 else delta_h

    # Smallest eigenvalue is 0 (corresponding to identity I); second smallest is the gap
    return {
        "kms_sym_err": kms_sym_err,
        "gns_asym_norm": gns_asym,
        "kms_zero_eig": evals_kms[0],
        "lambda_KMS": evals_kms[1],
        "bkm_zero_eig": evals_bkm[0],
        "lambda_BKM": evals_bkm[1],
        "gns_zero_eig": evals_gns[0],
        "lambda_GNS": evals_gns[1],
        "delta_slow": delta_slow,
        "C_E": 1.0 / min(probs),
    }


# ---------------------------------------------------------------------------
# Verification stages
# ---------------------------------------------------------------------------

def verify_kernel_and_stationarity():
    print("[1/5] Exact CKG Gaussian Kernel Identity, Stationarity & KMS vs. GNS Symmetry")
    # Check Eq. (69) exact KMS kernel identity across arbitrary frequencies and beta
    max_k_err = 0.0
    for beta in [0.5, 1.0, 2.5]:
        for nu1 in [-2.3, -0.7, 0.0, 1.1, 3.4]:
            for nu2 in [-1.9, 0.0, 0.4, 2.2]:
                lhs = ckg_alpha(nu1, nu2, beta) * math.exp(0.5 * beta * (nu1 + nu2))
                rhs = ckg_alpha(-nu2, -nu1, beta)
                max_k_err = max(max_k_err, abs(lhs - rhs))
    assert max_k_err < 1e-14
    print(f"  CKG Eq. (69) kernel identity max |alpha(nu1,nu2)e^{{beta(nu1+nu2)/2}} - alpha(-nu2,-nu1)| = {max_k_err:.3e}")

    # Test noncommuting tilted-field Ising chains n = 1, 2 at beta = 1.0
    for n in [1, 2]:
        H, bnorm = build_1d_tilted_ising(n, J=0.40, g=0.25, h=0.15)
        assert bnorm <= 1.0 + 1e-12
        ckg = build_ckg_generator(H, beta=1.0, n=n)
        B_herm = mat_norm_frob(mat_sub(ckg["B_eig"], mat_dag(ckg["B_eig"])))
        stat_err = mat_norm_frob(ckg["apply_sch_eig"](ckg["rho_eig"]))
        tp_err = mat_norm_frob(ckg["apply_hei_eig"](eye(ckg["dim"])))
        gaps = analyze_gaps(ckg)
        assert B_herm < 1e-14
        assert stat_err < 1e-13
        assert tp_err < 1e-13
        assert gaps["kms_sym_err"] < 1e-13
        if n == 1:
            # Single-qubit isotropic Pauli jumps {X,Y,Z} are SU(2)-invariant, so B=0 and GNS holds
            assert gaps["gns_asym_norm"] < 1e-13
        else:
            # Interacting noncommuting 1D chain breaks GNS symmetry while keeping exact KMS detailed balance
            assert gaps["gns_asym_norm"] > 1e-3
        assert abs(gaps["kms_zero_eig"]) < 1e-12 and abs(gaps["gns_zero_eig"]) < 1e-12
        assert 0.0 < gaps["lambda_GNS"] <= gaps["lambda_KMS"] + 1e-12
        print(
            f"  n={n} tilted Ising (||H_b||={bnorm:.4f}, beta=1.0): "
            f"||L_*(rho)||_F={stat_err:.2e}, ||L(I)||_F={tp_err:.2e}, "
            f"KMS_err={gaps['kms_sym_err']:.2e}, GNS_asym={gaps['gns_asym_norm']:.4f}"
        )


def verify_h0_depolarizing_benchmark():
    print("\n[2/5] Exact H = 0 Depolarizing Benchmark (Uniform-in-n Spectral Gap & MLSI)")
    a00 = ckg_alpha(0.0, 0.0, 1.0)
    expected_gap = 4.0 * a00  # 2*sqrt(2)*exp(-1/4)
    expected_mlsi = 2.0 * a00  # sqrt(2)*exp(-1/4) (exact depolarizing tensorized CMLSI)
    for n in [1, 2]:
        dim = 2 ** n
        H0 = zeros(dim, dim)
        ckg = build_ckg_generator(H0, beta=1.0, n=n)
        gaps = analyze_gaps(ckg)
        assert abs(gaps["lambda_KMS"] - expected_gap) < 1e-12
        assert abs(gaps["lambda_GNS"] - expected_gap) < 1e-12
        assert gaps["gns_asym_norm"] < 1e-14
        # Sample states and verify differential MLSI >= expected_mlsi
        rng = random.Random(20261219 + n)
        min_alpha = 1e9
        for trial in range(25):
            if trial == 0:
                # Near-pure state |0...0> mixed with tiny epsilon*I to avoid log(0)
                eps = 1e-6
                sig = mat_scale(eps / dim, eye(dim))
                sig[0][0] += (1.0 - eps)
            else:
                psi = [complex(rng.gauss(0.0, 1.0), rng.gauss(0.0, 1.0)) for _ in range(dim)]
                nrm = math.sqrt(sum(abs(x) ** 2 for x in psi))
                psi = [x / nrm for x in psi]
                p_mix = 0.05 + 0.85 * rng.random()
                sig = mat_add(
                    mat_scale(p_mix, [[psi[i] * psi[j].conjugate() for j in range(dim)] for i in range(dim)]),
                    mat_scale((1.0 - p_mix) / dim, eye(dim)),
                )
            a_val, _ = entropy_production_ratio(ckg, sig)
            if a_val is not None:
                min_alpha = min(min_alpha, a_val)
        assert min_alpha >= expected_mlsi - 1e-9
        print(
            f"  H=0, n={n}: lambda_KMS = lambda_GNS = {gaps['lambda_KMS']:.6f} "
            f"(exact 2*sqrt(2)*e^(-1/4) = {expected_gap:.6f}); "
            f"min_sample hat_alpha = {min_alpha:.6f} >= {expected_mlsi:.6f}"
        )


def verify_noncommuting_gaps_and_entropy_decay():
    print("\n[3/5] Noncommuting 1D Chains (n=1,2,3): Gaps, Differential MLSI & Time Decay")
    rng = random.Random(92072026)
    # n=1, 2 across beta = 0.5, 1.0, 2.0 (full superoperator diagonalization)
    for beta in [0.5, 1.0, 2.0]:
        for n in [1, 2]:
            H, bnorm = build_1d_tilted_ising(n, J=0.40, g=0.25, h=0.15)
            ckg = build_ckg_generator(H, beta=beta, n=n)
            gaps = analyze_gaps(ckg)
            dim = ckg["dim"]
            min_hat_alpha = 1e9
            for trial in range(20):
                psi = [complex(rng.gauss(0.0, 1.0), rng.gauss(0.0, 1.0)) for _ in range(dim)]
                nrm = math.sqrt(sum(abs(x) ** 2 for x in psi))
                psi = [x / nrm for x in psi]
                p_mix = 0.1 + 0.88 * rng.random()
                sig = mat_add(
                    mat_scale(p_mix, [[psi[i] * psi[j].conjugate() for j in range(dim)] for i in range(dim)]),
                    mat_scale((1.0 - p_mix) / dim, eye(dim)),
                )
                a_val, _ = entropy_production_ratio(ckg, sig)
                if a_val is not None:
                    min_hat_alpha = min(min_hat_alpha, a_val)
            # Include infinitesimal perturbation along slowest BKM mode to test upper bound alpha <= lambda_BKM
            eps_p = 1e-4 * min(ckg["probs"])
            sig_slow = mat_add(ckg["rho_eig"], mat_scale(eps_p, gaps["delta_slow"]))
            a_slow, _ = entropy_production_ratio(ckg, sig_slow)
            assert a_slow is not None
            min_hat_alpha = min(min_hat_alpha, a_slow)
            gg_lb = gaps["lambda_GNS"] / (2.0 * gaps["C_E"])
            bkm_lb = gaps["lambda_BKM"] / (2.0 * gaps["C_E"])
            assert 0.0 < gaps["lambda_GNS"] <= gaps["lambda_BKM"] + 1e-11
            assert gg_lb <= bkm_lb + 1e-12 <= min_hat_alpha + 1e-10
            assert abs(a_slow - gaps["lambda_BKM"]) < 1e-3 * gaps["lambda_BKM"] + 1e-4
            print(
                f"  n={n}, beta={beta:.1f}: lKMS={gaps['lambda_KMS']:.5f}, "
                f"lBKM={gaps['lambda_BKM']:.5f}, lGNS={gaps['lambda_GNS']:.5f}, "
                f"C(E)={gaps['C_E']:.3f}, GG_LB={gg_lb:.5f} <= min_hat_a={min_hat_alpha:.5f}"
            )

    # Direct time-evolution relative entropy contraction check on n=2, beta=1.0
    H2, _ = build_1d_tilted_ising(2, J=0.40, g=0.25, h=0.15)
    ckg2 = build_ckg_generator(H2, beta=1.0, n=2)
    gaps2 = analyze_gaps(ckg2)
    sig0_comp = zeros(4, 4)
    sig0_comp[0][0] = 0.94 + 0j
    sig0_comp[1][1] = 0.02 + 0j
    sig0_comp[2][2] = 0.02 + 0j
    sig0_comp[3][3] = 0.02 + 0j
    sig0_eig = mat_mul(mat_mul(ckg2["Ud"], sig0_comp), ckg2["U"])
    D0 = relative_entropy(sig0_eig, ckg2["rho_eig"])
    rates = []
    for t in [0.25, 0.5, 1.0]:
        P_t = mat_exp_taylor(ckg2["L_sch_mat"], t)
        sig_t = unvec_mat(mat_vec_mul(P_t, vec_mat(sig0_eig)), 4)
        Dt = relative_entropy(sig_t, ckg2["rho_eig"])
        eff_alpha = -math.log(Dt / D0) / (2.0 * t)
        rates.append((t, Dt, eff_alpha))
        assert Dt < D0 and eff_alpha >= gaps2["lambda_GNS"] / (2.0 * gaps2["C_E"])
    print("  Time-evolution check (n=2, beta=1.0, D0={:.6f}): ".format(D0) +
          ", ".join(f"t={t:.2f}: D={Dt:.6f} (alpha_eff={ae:.4f})" for t, Dt, ae in rates))

    # n=3 noncommuting chain (dim=8): direct action checks (no 64x64 eigensolve needed for <1s runtime)
    H3, bnorm3 = build_1d_tilted_ising(3, J=0.40, g=0.25, h=0.15)
    assert bnorm3 <= 1.0 + 1e-12
    # Build direct apply_sch_eig without assembling full 64x64 superoperator for speed
    evals3, U3 = hermitian_eigh(H3)
    Ud3 = mat_dag(U3)
    e_min3 = min(evals3)
    w3 = [math.exp(-1.0 * (e - e_min3)) for e in evals3]
    Z3 = sum(w3)
    p3 = [w / Z3 for w in w3]
    rho3_eig = zeros(8, 8)
    for i in range(8):
        rho3_eig[i][i] = complex(p3[i], 0.0)
    jumps3 = [mat_mul(mat_mul(Ud3, single_site_op(3, s, P)), U3) for s in range(3) for P in PAULIS_1]
    R3 = zeros(8, 8)
    for A in jumps3:
        for i in range(8):
            ei = evals3[i]
            for j in range(8):
                aij_c = A[i][j].conjugate()
                if abs(aij_c) < 1e-15:
                    continue
                nu2 = ei - evals3[j]
                for l in range(8):
                    ail = A[i][l]
                    if abs(ail) < 1e-15:
                        continue
                    R3[j][l] += ckg_alpha(ei - evals3[l], nu2, 1.0) * aij_c * ail
    B3 = [[0.5j * math.tanh(0.25 * (evals3[j] - evals3[l])) * R3[j][l] for l in range(8)] for j in range(8)]

    def apply_sch3(X):
        BX, XB = mat_mul(B3, X), mat_mul(X, B3)
        RX, XR = mat_mul(R3, X), mat_mul(X, R3)
        out = [[-1j * (BX[i][k] - XB[i][k]) - 0.5 * (RX[i][k] + XR[i][k]) for k in range(8)] for i in range(8)]
        for A in jumps3:
            nz = [[(j, A[i][j]) for j in range(8) if abs(A[i][j]) > 1e-15] for i in range(8)]
            for i in range(8):
                ei = evals3[i]
                for k in range(8):
                    ek = evals3[k]
                    s = 0j
                    for j, aij in nz[i]:
                        nu1 = ei - evals3[j]
                        for l, akl in nz[k]:
                            xjl = X[j][l]
                            if xjl != 0j:
                                s += ckg_alpha(nu1, ek - evals3[l], 1.0) * aij * xjl * akl.conjugate()
                    out[i][k] += s
        return out

    stat3 = mat_norm_frob(apply_sch3(rho3_eig))
    assert stat3 < 1e-13
    # Check differential MLSI quotient on 5 seeded states for n=3, beta=1.0
    ckg3_stub = {"dim": 8, "probs": p3, "rho_eig": rho3_eig, "apply_sch_eig": apply_sch3}
    min_a3 = 1e9
    for _ in range(5):
        psi = [complex(rng.gauss(0.0, 1.0), rng.gauss(0.0, 1.0)) for _ in range(8)]
        nrm = math.sqrt(sum(abs(x) ** 2 for x in psi))
        psi = [x / nrm for x in psi]
        sig = mat_add(
            mat_scale(0.85, [[psi[i] * psi[j].conjugate() for j in range(8)] for i in range(8)]),
            mat_scale(0.15 / 8.0, eye(8)),
        )
        av, _ = entropy_production_ratio(ckg3_stub, sig)
        min_a3 = min(min_a3, av)
    C_E3 = 1.0 / min(p3)
    assert C_E3 > 2 ** 3
    print(f"  n=3 tilted Ising (beta=1.0, ||H_b||={bnorm3:.4f}): ||L_*(rho)||_F={stat3:.2e}, C(E)={C_E3:.4f} > 2^3=8, min_5 hat_alpha={min_a3:.6f}")


def verify_pimsner_popa_index_collapse():
    print("\n[4/5] Pimsner-Popa Order Constant C(E) = lambda_min(rho_beta)^{-1} >= d^n Scaling")
    # For open 1D ferromagnetic Ising chain H = -sum_{b=1}^{n-1} Z_b Z_{b+1} (||H_b|| = 1):
    # Exact partition function Z_n(beta) = 2 * (2 cosh(beta))^{n-1}, max energy E_max = +(n-1).
    # Hence lambda_min(rho_beta) = e^{-beta(n-1)} / Z_n(beta), so:
    #   C(E) = 2 * (2 cosh(beta) * e^{beta})^{n-1} = 2 * (1 + e^{2 beta})^{n-1} >= 2^n!
    for beta in [0.5, 1.0, 2.0]:
        vals = []
        for n in [2, 5, 10, 20]:
            Z_exact = 2.0 * ((2.0 * math.cosh(beta)) ** (n - 1))
            lam_min = math.exp(-beta * (n - 1)) / Z_exact
            C_E = 1.0 / lam_min
            assert C_E >= (2 ** n) - 1e-9
            vals.append((n, C_E, 2 ** n))
        print(f"  1D Ising chain (||H_b||=1, beta={beta:.1f}): " +
              ", ".join(f"n={n}: C(E)={ce:.3e} (d^n={dn})" for n, ce, dn in vals))
    # Cross-check exact formula against direct diagonalization at n=4, beta=1.0
    H4_ising = zeros(16, 16)
    for b in range(3):
        H4_ising = mat_sub(H4_ising, two_site_op(4, b, Z2, b + 1, Z2))
    ev4, _ = hermitian_eigh(H4_ising)
    Z4_num = sum(math.exp(-1.0 * e) for e in ev4)
    C_E4_num = Z4_num / math.exp(-1.0 * max(ev4))
    C_E4_exact = 2.0 * ((1.0 + math.exp(2.0)) ** 3)
    assert abs(C_E4_num - C_E4_exact) / C_E4_exact < 1e-14
    print(f"  Exact formula cross-check at n=4, beta=1.0: C(E)_num = {C_E4_num:.6f} vs exact = {C_E4_exact:.6f}")


def check_candidate_dict(data):
    """Check a JSON candidate with keys: n, beta, J, g, h, and optional claimed_alpha or sigma."""
    n = int(data["n"])
    if n < 1 or n > 3:
        raise ValueError("Candidate checker supports n in {1, 2, 3}")
    beta = float(data["beta"])
    if beta <= 0.0:
        raise ValueError("beta must be strictly positive")
    J = float(data.get("J", 0.55))
    g = float(data.get("g", 0.40))
    h = float(data.get("h", 0.25))
    H, bnorm = build_1d_tilted_ising(n, J=J, g=g, h=h)
    ckg = build_ckg_generator(H, beta=beta, n=n)
    gaps = analyze_gaps(ckg)
    res = {
        "n": n,
        "beta": beta,
        "max_bond_norm": bnorm,
        "stationarity_err": mat_norm_frob(ckg["apply_sch_eig"](ckg["rho_eig"])),
        "kms_sym_err": gaps["kms_sym_err"],
        "lambda_KMS": gaps["lambda_KMS"],
        "lambda_GNS": gaps["lambda_GNS"],
        "C_E": gaps["C_E"],
        "gao_guo_lower_bound": gaps["lambda_GNS"] / (2.0 * gaps["C_E"]),
    }
    if "sigma" in data:
        raw = data["sigma"]
        dim = 2 ** n
        if len(raw) != dim or any(len(r) != dim for r in raw):
            raise ValueError(f"sigma must be {dim}x{dim}")
        sig_comp = [[complex(x[0], x[1]) if isinstance(x, list) else complex(x) for x in r] for r in raw]
        sig_eig = mat_mul(mat_mul(ckg["Ud"], sig_comp), ckg["U"])
        av, D_val = entropy_production_ratio(ckg, sig_eig)
        res["D_sigma_rho"] = D_val
        res["hat_alpha_sigma"] = av
        if "claimed_alpha" in data and av is not None:
            res["satisfies_claimed_alpha"] = (av >= float(data["claimed_alpha"]) - 1e-10)
    return res


def verify_candidate_checker():
    print("\n[5/5] In-Memory Candidate Checker (--check-json logic) Tests")
    # Positive control: n=2 tilted Ising with valid conservative claimed_alpha = 0.05
    cand_ok = {
        "n": 2, "beta": 1.0, "J": 0.40, "g": 0.25, "h": 0.15,
        "claimed_alpha": 0.05,
        "sigma": [[0.7, 0, 0, 0], [0, 0.1, 0, 0], [0, 0, 0.1, 0], [0, 0, 0, 0.1]],
    }
    r1 = check_candidate_dict(cand_ok)
    assert r1["stationarity_err"] < 1e-13 and r1["kms_sym_err"] < 1e-13
    assert r1["satisfies_claimed_alpha"] is True
    print(f"  Positive JSON check (n=2, claimed_alpha=0.05): hat_alpha={r1['hat_alpha_sigma']:.6f}, satisfies={r1['satisfies_claimed_alpha']}")

    # Negative control: unrealistically high claimed_alpha = 5.0 (exceeds lambda_KMS)
    cand_bad = dict(cand_ok)
    cand_bad["claimed_alpha"] = 5.0
    r2 = check_candidate_dict(cand_bad)
    assert r2["satisfies_claimed_alpha"] is False
    print(f"  Negative JSON check (n=2, claimed_alpha=5.00): hat_alpha={r2['hat_alpha_sigma']:.6f} < 5.0, satisfies={r2['satisfies_claimed_alpha']}")


def main():
    parser = argparse.ArgumentParser(description="Verification suite for QIQCOP op_92fc12b81d55a704")
    parser.add_argument("--check-json", type=str, default=None, help="Path to JSON candidate file")
    args = parser.parse_args()

    if args.check_json is not None:
        with open(args.check_json, "r", encoding="utf-8") as f:
            data = json.load(f)
        print(json.dumps(check_candidate_dict(data), indent=2))
        return

    t0 = time.perf_counter()
    print("=== QIQCOP op_92fc12b81d55a704: 1D CKG Gibbs Sampler Uniform MLSI Calibration Suite ===")
    verify_kernel_and_stationarity()
    verify_h0_depolarizing_benchmark()
    verify_noncommuting_gaps_and_entropy_decay()
    verify_pimsner_popa_index_collapse()
    verify_candidate_checker()
    dt = time.perf_counter() - t0
    print(f"\nALL CHECKS PASSED in {dt:.4f} s")


if __name__ == "__main__":
    main()
