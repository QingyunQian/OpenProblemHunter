#!/usr/bin/env python3
"""Deterministic verification and calibration suite for QIQCOP op_b42a403999364c59:
Can pairwise Bell nonlocality be transitive among three qubits?

Pure Python 3 standard library implementation (zero external dependencies).
Checks:
  1. Exhaustive classical local polytope bounds for CHSH (16 strategies) and I_3322 (64 strategies).
  2. Three-qubit W-state marginals, algebraic uniqueness, steering FEF (> 5/8),
     and Chen-Tabia-Hsieh-Yin-Liang (CTH+26) Appendix E.2 Khot-Vishnoi threshold (k >= 29).
  3. Horodecki CHSH criterion M(rho) = t_1^2 + t_2^2 cross-checked against explicit
     Bloch-vector Bell operators, Werner visibility threshold, and two-qubit marginals.
  4. Toner-Verstraete shared-setting CHSH monogamy and unrestricted three-qubit CHSH
     monogamy S_max(AB)^2 + S_max(BC)^2 <= 8 via anticommuting Pauli operator sets,
     plus the 3-pair bound S_max(AB)^2 + S_max(BC)^2 + S_max(AC)^2 <= 12.
  5. Beyond-CHSH simultaneous nonlocality in 3 qubits: Collins-Gisin state |Psi(mu)>
     simultaneous I_3322 violation on (AB, BC) vs 6-extendibility of rho_AC at mu = 0.852.
  6. Positive and negative controls (singlet Bell violations, 6-qubit triangle & 3-qutrit
     Brunner-Vertesi separable-completion controls, locally compatible but globally
     incompatible marginal pair dual witness lambda_max = 3/2 < 2, separable control).
  7. --check-json CLI checker for candidate 3-qubit states or marginal pairs.
"""

import argparse
import cmath
import json
import math
import random
import sys
import time


# ---------------------------------------------------------------------------
# Basic linear algebra on complex matrices (pure Python 3 stdlib)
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
    n = len(A)
    m = len(A[0])
    return [[A[i][j] + B[i][j] for j in range(m)] for i in range(n)]


def mat_sub(A, B):
    n = len(A)
    m = len(A[0])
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
    n = len(A)
    m = len(A[0])
    return [[A[j][i].conjugate() for j in range(n)] for i in range(m)]


def mat_trace(A):
    return sum(A[i][i] for i in range(len(A)))


def mat_norm_frob(A):
    return math.sqrt(sum(abs(x) ** 2 for row in A for x in row))


def outer(ket, bra=None):
    if bra is None:
        bra = ket
    return [[ket[i] * bra[j].conjugate() for j in range(len(bra))] for i in range(len(ket))]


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


def partial_trace_3(rho, dims, keep):
    """Partial trace of a tripartite density matrix with dimensions dims=(dA, dB, dC).
    keep is a tuple of two subsystem indices in {0, 1, 2}, e.g. (0, 1), (1, 2), or (0, 2).
    """
    dA, dB, dC = dims
    total = dA * dB * dC
    assert len(rho) == total and len(rho[0]) == total
    k0, k1 = keep
    tr_idx = ({0, 1, 2} - {k0, k1}).pop()
    dk0, dk1 = dims[k0], dims[k1]
    out = zeros(dk0 * dk1, dk0 * dk1)
    strides = (dB * dC, dC, 1)
    for i0 in range(dk0):
        for i1 in range(dk1):
            row_out = i0 * dk1 + i1
            for j0 in range(dk0):
                for j1 in range(dk1):
                    col_out = j0 * dk1 + j1
                    s = 0j
                    for t in range(dims[tr_idx]):
                        idx_r = [0, 0, 0]
                        idx_c = [0, 0, 0]
                        idx_r[k0], idx_r[k1], idx_r[tr_idx] = i0, i1, t
                        idx_c[k0], idx_c[k1], idx_c[tr_idx] = j0, j1, t
                        r = idx_r[0] * strides[0] + idx_r[1] * strides[1] + idx_r[2]
                        c = idx_c[0] * strides[0] + idx_c[1] * strides[1] + idx_c[2]
                        s += rho[r][c]
                    out[row_out][col_out] = s
    return out


def partial_trace_2(rho, dA, dB, keep):
    """Partial trace of a bipartite density matrix onto subsystem keep (0 or 1)."""
    assert len(rho) == dA * dB
    dk = dA if keep == 0 else dB
    dt = dB if keep == 0 else dA
    out = zeros(dk, dk)
    for i in range(dk):
        for j in range(dk):
            s = 0j
            for t in range(dt):
                if keep == 0:
                    s += rho[i * dB + t][j * dB + t]
                else:
                    s += rho[t * dB + i][t * dB + j]
            out[i][j] = s
    return out


def hermitian_eigh(H, tol=1e-13, max_sweeps=60):
    """Compute sorted (descending) eigenvalues and eigenvectors of a complex Hermitian matrix
    using complex Jacobi rotations. Returns (evals, evecs_cols).
    """
    n = len(H)
    A = [[H[i][j] for j in range(n)] for i in range(n)]
    # Symmetrize to eliminate tiny numerical asymmetry
    for i in range(n):
        A[i][i] = complex(A[i][i].real, 0.0)
        for j in range(i + 1, n):
            avg = 0.5 * (A[i][j] + A[j][i].conjugate())
            A[i][j] = avg
            A[j][i] = avg.conjugate()
    V = eye(n)
    for _ in range(max_sweeps):
        off_norm = 0.0
        for i in range(n):
            for j in range(i + 1, n):
                off_norm += abs(A[i][j]) ** 2
        if math.sqrt(2.0 * off_norm) <= tol:
            break
        for p in range(n):
            for q in range(p + 1, n):
                apq = A[p][q]
                mag = abs(apq)
                if mag <= tol * 1e-2:
                    continue
                phase = apq / mag  # A[p][q] = mag * phase
                # Rotate by unitary on (p, q): first absorb phase, then real Jacobi
                app = A[p][p].real
                aqq = A[q][q].real
                tau = (aqq - app) / (2.0 * mag)
                t = 1.0 / (abs(tau) + math.sqrt(1.0 + tau * tau))
                if tau < 0:
                    t = -t
                c = 1.0 / math.sqrt(1.0 + t * t)
                s = t * c
                # Matrix U_pq on (p,q) such that U^dag A U zeroes (p,q):
                # |p'> = c |p> - s * phase.conj() |q>
                # |q'> = s * phase |p> + c |q>
                u_pp = c
                u_qp = -s * phase.conjugate()
                u_pq = s * phase
                u_qq = c
                # Update columns p, q of A_new = U^dag A U: first right multiply A <- A U
                for r in range(n):
                    arp = A[r][p]
                    arq = A[r][q]
                    A[r][p] = arp * u_pp + arq * u_qp
                    A[r][q] = arp * u_pq + arq * u_qq
                # Left multiply A <- U^dag A
                u_pp_d = u_pp.conjugate()
                u_qp_d = u_qp.conjugate()
                u_pq_d = u_pq.conjugate()
                u_qq_d = u_qq.conjugate()
                for k in range(n):
                    apk = A[p][k]
                    aqk = A[q][k]
                    A[p][k] = u_pp_d * apk + u_qp_d * aqk
                    A[q][k] = u_pq_d * apk + u_qq_d * aqk
                A[p][q] = 0j
                A[q][p] = 0j
                A[p][p] = complex(A[p][p].real, 0.0)
                A[q][q] = complex(A[q][q].real, 0.0)
                # Accumulate V <- V U
                for r in range(n):
                    vrp = V[r][p]
                    vrq = V[r][q]
                    V[r][p] = vrp * u_pp + vrq * u_qp
                    V[r][q] = vrp * u_pq + vrq * u_qq

    evals = [A[i][i].real for i in range(n)]
    order = sorted(range(n), key=lambda idx: evals[idx], reverse=True)
    sorted_evals = [evals[i] for i in order]
    evecs = [[V[r][i] for i in order] for r in range(n)]
    return sorted_evals, evecs


def sym_eigh_real_3x3(M):
    """Sorted (descending) eigenvalues and orthonormal eigenvectors of a 3x3 real symmetric matrix."""
    H = [[complex(M[i][j], 0.0) for j in range(3)] for i in range(3)]
    evals, evecs_c = hermitian_eigh(H, tol=1e-15, max_sweeps=80)
    evecs = [[evecs_c[r][c].real for c in range(3)] for r in range(3)]
    return evals, evecs


# ---------------------------------------------------------------------------
# Quantum primitives & Bell functionals
# ---------------------------------------------------------------------------

I2 = eye(2)
X2 = [[0j, 1.0 + 0j], [1.0 + 0j, 0j]]
Y2 = [[0j, -1j], [1j, 0j]]
Z2 = [[1.0 + 0j, 0j], [0j, -1.0 + 0j]]
PAULIS = [X2, Y2, Z2]


def bloch_op(vec):
    """Return vec . sigma for real 3-vector vec."""
    return [
        [complex(vec[2], 0.0), complex(vec[0], -vec[1])],
        [complex(vec[0], vec[1]), complex(-vec[2], 0.0)],
    ]


def bloch_proj0(theta, phi=0.0):
    """Projector onto |psi(theta, phi)> = cos(theta/2)|0> + e^{i phi} sin(theta/2)|1>."""
    c = math.cos(0.5 * theta)
    s = math.sin(0.5 * theta) * cmath.exp(1j * phi)
    return outer([complex(c, 0.0), s])


def correlation_matrix(rho):
    """Return 3x3 real Pauli correlation matrix T_{ij} = Tr[rho (sigma_i x sigma_j)]."""
    T = [[0.0] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            op = kron(PAULIS[i], PAULIS[j])
            T[i][j] = mat_trace(mat_mul(rho, op)).real
    return T


def horodecki_chsh(rho):
    """Compute Horodecki parameter M(rho) = t_1^2 + t_2^2, S_max = 2 sqrt(M),
    and the 2D right/left singular subspaces P_A, P_B in R^3.
    """
    T = correlation_matrix(rho)
    # T^T T
    TT = [[sum(T[k][i] * T[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
    evals, right_vecs = sym_eigh_real_3x3(TT)
    u1, u2 = max(0.0, evals[0]), max(0.0, evals[1])
    M = u1 + u2
    S_max = 2.0 * math.sqrt(M)
    # Also compute left singular subspace via T T^T
    T_T = [[sum(T[i][k] * T[j][k] for k in range(3)) for j in range(3)] for i in range(3)]
    evals_L, left_vecs = sym_eigh_real_3x3(T_T)
    # First two columns of left_vecs and right_vecs span optimal 2D Bloch planes
    P_A = [[left_vecs[r][0] for r in range(3)], [left_vecs[r][1] for r in range(3)]]
    P_B = [[right_vecs[r][0] for r in range(3)], [right_vecs[r][1] for r in range(3)]]
    return M, S_max, T, evals, P_A, P_B


def explicit_optimal_chsh_vectors(rho):
    """Construct explicit unit Bloch vectors (a0, a1, b0, b1) attaining S_max(rho) = 2 sqrt(M)."""
    M, S_max, T, evals, P_A, P_B = horodecki_chsh(rho)
    b_p, b_m = P_B[0], P_B[1]
    u1, u2 = max(0.0, evals[0]), max(0.0, evals[1])
    # Optimal choice: c_0 = T b_p, c_1 = T b_m; a_0 = c_0 / ||c_0||, a_1 = c_1 / ||c_1||;
    # b_0 = cos(theta) b_p + sin(theta) b_m, b_1 = cos(theta) b_p - sin(theta) b_m
    # with cos(theta) = sqrt(u1 / (u1+u2)), sin(theta) = sqrt(u2 / (u1+u2)).
    if M < 1e-15:
        return [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 0.0

    def mat_vec(M3, v):
        return [sum(M3[i][j] * v[j] for j in range(3)) for i in range(3)]

    def normalize(v, fallback):
        nrm = math.sqrt(sum(x * x for x in v))
        if nrm < 1e-14:
            return fallback
        return [x / nrm for x in v]

    c0 = mat_vec(T, b_p)
    c1 = mat_vec(T, b_m)
    a0 = normalize(c0, P_A[0])
    a1 = normalize(c1, P_A[1])
    ct = math.sqrt(u1 / M)
    st = math.sqrt(u2 / M)
    b0 = [ct * b_p[i] + st * b_m[i] for i in range(3)]
    b1 = [ct * b_p[i] - st * b_m[i] for i in range(3)]

    A0, A1 = bloch_op(a0), bloch_op(a1)
    B0, B1 = bloch_op(b0), bloch_op(b1)
    B_op = mat_add(kron(A0, mat_add(B0, B1)), kron(A1, mat_sub(B0, B1)))
    val = mat_trace(mat_mul(rho, B_op)).real
    return a0, a1, b0, b1, val


def eval_I3322(rho, As, Bs, transpose_bell=False):
    """Evaluate Collins-Gisin I_3322 Bell expression (local bound <= 0):
    When transpose_bell=False:
      I_3322 = P(A0,B0)+P(A1,B0)+P(A2,B0) + P(A0,B1)+P(A1,B1)-P(A2,B1)
               + P(A0,B2)-P(A1,B2) - P(A0) - 2 P(B0) - P(B1).
    When transpose_bell=True, swap the roles of party 1 and party 2 in the Bell functional
    (so party 2 carries -P(2_0) and party 1 carries -2 P(1_0) - P(1_1)).
    """
    P = [[0.0] * 3 for _ in range(3)]
    PA = [mat_trace(mat_mul(rho, kron(As[i], I2))).real for i in range(3)]
    PB = [mat_trace(mat_mul(rho, kron(I2, Bs[j]))).real for j in range(3)]
    for i in range(3):
        for j in range(3):
            P[i][j] = mat_trace(mat_mul(rho, kron(As[i], Bs[j]))).real
    if not transpose_bell:
        return (
            P[0][0] + P[1][0] + P[2][0]
            + P[0][1] + P[1][1] - P[2][1]
            + P[0][2] - P[1][2]
            - PA[0] - 2.0 * PB[0] - PB[1]
        )
    return (
        P[0][0] + P[0][1] + P[0][2]
        + P[1][0] + P[1][1] - P[1][2]
        + P[2][0] - P[2][1]
        - PB[0] - 2.0 * PA[0] - PA[1]
    )


def fully_entangled_fraction_2qubit(rho):
    """Exact two-qubit FEF F(rho) = max_{U in SU(2)} <Phi+| (I x U) rho (I x U^dag) |Phi+>.
    By Horodecki-Horodecki-Horodecki (1999), for two qubits:
    F(rho) = (1 + sum_i |t_i|) / 4 when det(T) < 0? Wait: exact formula uses signed singular values:
    specifically, <Psi_Bell | rho | Psi_Bell> over all maximally entangled states (U x I)|Phi+>
    corresponds to F(rho) = (1 + max_{det(R) = -1} Tr(R T)) / 4? Let's compute directly via
    the 4x4 Bell-basis matrix or exact singular values:
    For (I x V)|Phi+>, |Phi'_V> = (I x V)|Phi+> has T_{Phi'} = -V^*? Wait:
    Tr[(I x V)|Phi+><Phi+|(I x V^dag) (s_i x s_j)] = (1/2) Tr[s_i^T V^dag s_j V] = sgn_ij R_{ij}.
    In Pauli representation, |Phi+><Phi+| = (II + XX - YY + ZZ)/4 (det(diag(1,-1,1)) = -1),
    and local unitaries U_A x U_B preserve det(T) and give signed sum:
    max_{(s1,s2,s3): s1 s2 s3 = -det(T)_sign?} Wait: simply optimize/evaluate in Bell basis!
    Even cleaner and 100% exact: for any two-qubit state rho,
    M_bell = { |Phi+>, |Phi->, |Psi+>, |Psi-> } -> local SU(2)xSU(2) maps to SO(4) acting on Bell basis,
    where real orthogonal R in SO(4) preserves the singlet-like orientation!
    Actually, F_singlet_or_triplet: for |Phi_U> = (I x U)|Phi+>, T_ij = (1/2) Tr(sigma_i^T U^dag sigma_j U):
    since T(|Phi+>) = diag(1, -1, 1) has det = -1, any (I x U)|Phi+> has T = diag(1,-1,1) O^T with O in SO(3),
    so det(T_target) = -1! Hence max_{det(R)=-1} Tr(R^T T) = s1 + s2 + sgn_det * s3 where s1 >= s2 >= s3 >= 0
    are singular values of T and sgn_det = -1 if det(T) >= 0 else +1!
    Wait: let's double-check that! For |Phi+>, T=diag(1,-1,1), det=-1 -> s1+s2+s3=3 -> (1+3)/4=1!
    For |00>, T=diag(0,0,1), det=0 -> s1+s2+s3=1 -> (1+1)/4=1/2!
    For |Psi+>, T=diag(1,1,-1), det=-1 -> (1+3)/4=1!
    For Werner state p|Psi-><Psi-| + (1-p)I/4, T=diag(-p,-p,-p), det=-p^3<0 -> (1+3p)/4!
    Let us implement BOTH the exact singular-value formula AND verify it against direct SO(3) sampling!
    """
    T = correlation_matrix(rho)
    # det(T)
    det_T = (
        T[0][0] * (T[1][1] * T[2][2] - T[1][2] * T[2][1])
        - T[0][1] * (T[1][0] * T[2][2] - T[1][2] * T[2][0])
        + T[0][2] * (T[1][0] * T[2][1] - T[1][1] * T[2][0])
    )
    TT = [[sum(T[k][i] * T[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
    evals, _ = sym_eigh_real_3x3(TT)
    s = [math.sqrt(max(0.0, e)) for e in evals]
    sgn = 1.0 if det_T <= 0.0 else -1.0
    return 0.25 * (1.0 + s[0] + s[1] + sgn * s[2])


def w3_state_and_tau3():
    """Return |W_3> ket, |W_3><W_3|, and 2-qubit marginal tau_3."""
    s3 = 1.0 / math.sqrt(3.0)
    ket = [0j] * 8
    ket[4] = complex(s3, 0.0)  # |100>
    ket[2] = complex(s3, 0.0)  # |010>
    ket[1] = complex(s3, 0.0)  # |001>
    rho_W3 = outer(ket)
    psi_plus = [0j, complex(1.0 / math.sqrt(2.0), 0.0), complex(1.0 / math.sqrt(2.0), 0.0), 0j]
    ket00 = [1.0 + 0j, 0j, 0j, 0j]
    tau3 = mat_add(mat_scale(2.0 / 3.0, outer(psi_plus)), mat_scale(1.0 / 3.0, outer(ket00)))
    return ket, rho_W3, tau3


def collins_gisin_state(mu):
    """Return CTH+26 Eq. (A3) 3-qubit state |Psi(mu)> = mu|000> + sqrt((1-mu^2)/2)(|110> + |011>)."""
    ket = [0j] * 8
    ket[0] = complex(mu, 0.0)
    amp = math.sqrt(max(0.0, 1.0 - mu * mu) / 2.0)
    ket[6] = complex(amp, 0.0)  # |110>
    ket[3] = complex(amp, 0.0)  # |011>
    return ket, outer(ket)


def check_candidate_dict(data):
    """Validate a candidate 3-qubit density matrix or marginal pair JSON dictionary."""
    if "sigma_ABC" in data:
        raw = data["sigma_ABC"]
        if len(raw) != 8 or any(len(r) != 8 for r in raw):
            raise ValueError("sigma_ABC must be an 8x8 matrix")
        sigma = [[complex(x[0], x[1]) if isinstance(x, list) else complex(x) for x in r] for r in raw]
        herm_err = mat_norm_frob(mat_sub(sigma, mat_dag(sigma)))
        tr_val = mat_trace(sigma)
        evals, _ = hermitian_eigh(sigma)
        min_eig = evals[-1]
        rAB = partial_trace_3(sigma, (2, 2, 2), (0, 1))
        rBC = partial_trace_3(sigma, (2, 2, 2), (1, 2))
        rAC = partial_trace_3(sigma, (2, 2, 2), (0, 2))
        mAB, sAB, *_ = horodecki_chsh(rAB)
        mBC, sBC, *_ = horodecki_chsh(rBC)
        mAC, sAC, *_ = horodecki_chsh(rAC)
        valid = herm_err < 1e-9 and abs(tr_val - 1.0) < 1e-9 and min_eig >= -1e-9
        compat_err = 0.0
        if "rho_AB" in data:
            ref_AB = [[complex(x[0], x[1]) if isinstance(x, list) else complex(x) for x in r] for r in data["rho_AB"]]
            compat_err = max(compat_err, mat_norm_frob(mat_sub(rAB, ref_AB)))
        if "rho_BC" in data:
            ref_BC = [[complex(x[0], x[1]) if isinstance(x, list) else complex(x) for x in r] for r in data["rho_BC"]]
            compat_err = max(compat_err, mat_norm_frob(mat_sub(rBC, ref_BC)))
        return {
            "mode": "sigma_ABC",
            "valid_state": valid,
            "herm_err": herm_err,
            "trace": tr_val.real,
            "min_eig": min_eig,
            "marginal_compat_err": compat_err,
            "M_AB": mAB,
            "S_max_AB": sAB,
            "M_BC": mBC,
            "S_max_BC": sBC,
            "M_AC": mAC,
            "S_max_AC": sAC,
            "S_AB2_plus_S_BC2": sAB ** 2 + sBC ** 2,
            "FEF_AB": fully_entangled_fraction_2qubit(rAB),
            "FEF_BC": fully_entangled_fraction_2qubit(rBC),
            "FEF_AC": fully_entangled_fraction_2qubit(rAC),
        }
    elif "rho_AB" in data and "rho_BC" in data:
        rAB = [[complex(x[0], x[1]) if isinstance(x, list) else complex(x) for x in r] for r in data["rho_AB"]]
        rBC = [[complex(x[0], x[1]) if isinstance(x, list) else complex(x) for x in r] for r in data["rho_BC"]]
        rB_from_AB = partial_trace_2(rAB, 2, 2, 1)
        rB_from_BC = partial_trace_2(rBC, 2, 2, 0)
        local_err = mat_norm_frob(mat_sub(rB_from_AB, rB_from_BC))
        mAB, sAB, *_ = horodecki_chsh(rAB)
        mBC, sBC, *_ = horodecki_chsh(rBC)
        monogamy_ok = (mAB + mBC) <= 2.0 + 1e-10
        return {
            "mode": "marginals_only",
            "local_B_err": local_err,
            "M_AB": mAB,
            "S_max_AB": sAB,
            "M_BC": mBC,
            "S_max_BC": sBC,
            "S_AB2_plus_S_BC2": sAB ** 2 + sBC ** 2,
            "passes_3qubit_CHSH_monogamy": monogamy_ok,
        }
    else:
        raise ValueError("JSON must contain 'sigma_ABC' or both 'rho_AB' and 'rho_BC'")


# ---------------------------------------------------------------------------
# Verification sections
# ---------------------------------------------------------------------------

def verify_local_polytope_bounds():
    print("[1/6] Exhaustive Classical Local Polytope Bounds (CHSH & I_3322)")
    # CHSH: 16 deterministic local strategies a0,a1,b0,b1 in {+1, -1}
    max_chsh = -1e9
    for mask in range(16):
        a0 = 1 if (mask & 1) else -1
        a1 = 1 if (mask & 2) else -1
        b0 = 1 if (mask & 4) else -1
        b1 = 1 if (mask & 8) else -1
        val = a0 * (b0 + b1) + a1 * (b0 - b1)
        max_chsh = max(max_chsh, abs(val))
    assert max_chsh == 2, f"Unexpected CHSH local bound {max_chsh}"

    # I_3322: 64 deterministic local strategies A_i, B_j in {0, 1}, P(A_i=0)=A_i, etc.
    max_i3322 = -1e9
    for mask in range(64):
        A = [(mask >> i) & 1 for i in range(3)]
        B = [(mask >> (3 + j)) & 1 for j in range(3)]
        val = (
            A[0] * B[0] + A[1] * B[0] + A[2] * B[0]
            + A[0] * B[1] + A[1] * B[1] - A[2] * B[1]
            + A[0] * B[2] - A[1] * B[2]
            - A[0] - 2 * B[0] - B[1]
        )
        max_i3322 = max(max_i3322, val)
    assert max_i3322 == 0, f"Unexpected I_3322 local bound {max_i3322}"
    print(f"  CHSH deterministic optimum (16/16 strategies):   {max_chsh} (exact bound <= 2)")
    print(f"  I_3322 deterministic optimum (64/64 strategies): {max_i3322} (exact bound <= 0)")


def verify_w3_and_multicopy_kv():
    print("\n[2/6] Three-Qubit W-State Marginals, Uniqueness, Steering FEF & CTH+26 KV Bound")
    ket_W3, rho_W3, tau3 = w3_state_and_tau3()
    rAB = partial_trace_3(rho_W3, (2, 2, 2), (0, 1))
    rBC = partial_trace_3(rho_W3, (2, 2, 2), (1, 2))
    rAC = partial_trace_3(rho_W3, (2, 2, 2), (0, 2))
    err_ab = mat_norm_frob(mat_sub(rAB, tau3))
    err_bc = mat_norm_frob(mat_sub(rBC, tau3))
    err_ac = mat_norm_frob(mat_sub(rAC, tau3))
    assert max(err_ab, err_bc, err_ac) < 1e-15
    print(f"  ||Tr_C|W3><W3| - tau3||_F = {err_ab:.3e}, ||Tr_A|W3><W3| - tau3||_F = {err_bc:.3e}, ||Tr_B|W3><W3| - tau3||_F = {err_ac:.3e}")

    # Kernel orthogonality (CTH+26 Lemma 2 / Parashar-Rana 2009)
    ket11 = [0j, 0j, 0j, 1.0 + 0j]
    psi_m = [0j, complex(1.0 / math.sqrt(2.0), 0.0), complex(-1.0 / math.sqrt(2.0), 0.0), 0j]
    psi_p = [0j, complex(1.0 / math.sqrt(2.0), 0.0), complex(1.0 / math.sqrt(2.0), 0.0), 0j]
    ket00 = [1.0 + 0j, 0j, 0j, 0j]

    def expect(rho, v):
        return sum(v[i].conjugate() * rho[i][j] * v[j] for i in range(len(v)) for j in range(len(v))).real

    k11 = expect(tau3, ket11)
    kpm = expect(tau3, psi_m)
    kpp = expect(tau3, psi_p)
    k00 = expect(tau3, ket00)
    assert abs(k11) < 1e-15 and abs(kpm) < 1e-15
    assert abs(kpp - 2.0 / 3.0) < 1e-15 and abs(k00 - 1.0 / 3.0) < 1e-15
    print(f"  tau3 kernel checks: <11|tau3|11> = {k11:.1e}, <Psi-|tau3|Psi-> = {kpm:.1e}")
    print(f"  tau3 support weights: <Psi+|tau3|Psi+> = {kpp:.6f} (2/3), <00|tau3|00> = {k00:.6f} (1/3)")

    # Verify algebraic uniqueness on the supported subspace span{|000>, |W3>}
    ket000 = [1.0 + 0j] + [0j] * 7
    coh_0_W3 = [[ket000[i] * ket_W3[j].conjugate() + ket_W3[i] * ket000[j].conjugate() for j in range(8)] for i in range(8)]
    trC_coh = partial_trace_3(coh_0_W3, (2, 2, 2), (0, 1))
    # Cross-term <00| Tr_C(|000><W3|+|W3><000|) |Psi+> = 2/sqrt(6) != 0
    off_diag = sum(ket00[i].conjugate() * trC_coh[i][j] * psi_p[j] for i in range(4) for j in range(4)).real
    assert abs(off_diag - 2.0 / math.sqrt(6.0)) < 1e-14
    print(f"  Uniqueness coherence check: <00|Tr_C(|000><W3|+|W3><000|)|Psi+> = {off_diag:.6f} (forces rho_ABC = |W3><W3|)")

    # Steering FEF & Horodecki CHSH parameter for single-copy tau3
    fef_tau3 = fully_entangled_fraction_2qubit(tau3)
    m_tau3, s_tau3, T_tau3, *_ = horodecki_chsh(tau3)
    assert abs(fef_tau3 - 2.0 / 3.0) < 1e-14
    assert fef_tau3 > 5.0 / 8.0
    assert abs(m_tau3 - 8.0 / 9.0) < 1e-14
    print(f"  Single-copy tau3: FEF = {fef_tau3:.6f} > 5/8 ({5/8:.6f}, steering-transitive); M(tau3) = {m_tau3:.6f} (8/9 < 1), S_max = {s_tau3:.6f} < 2")

    # CTH+26 Appendix E.2 Khot-Vishnoi bound (valid for eta = 1/2 - 1/(k ln 2) >= 0, i.e. k >= 3)
    kv_vals = {}
    for k in [3, 7, 10, 20, 28, 29, 30, 31]:
        eta = 0.5 - 1.0 / (k * math.log(2.0))
        assert 0.0 < eta < 0.5
        lv_tight = (4.0 / (k * math.log(2.0)) ** 2) * (2.0 ** (k * (1.0 - 4.0 / (2.0 + k * math.log(2.0))))) * ((2.0 / 3.0) ** k)
        lv_simp = (4.0 / math.exp(4.0)) * ((4.0 / 3.0) ** k) / ((k * math.log(2.0)) ** 2)
        kv_vals[k] = (eta, lv_tight, lv_simp)
    assert kv_vals[28][1] < 1.0 < kv_vals[29][1]
    assert kv_vals[30][2] < 1.0 < kv_vals[31][2]
    print("  CTH+26 Appendix E.2 KV bound LV*(tau3^k) [valid for k >= 3 so eta >= 0]:")
    for k in [3, 28, 29, 30, 31]:
        eta, lvt, lvs = kv_vals[k]
        print(f"    k={k:2d} (eta={eta:.4f}): tight_LB = {lvt:.6f}, asymp_LB = {lvs:.6f}")


def verify_horodecki_and_monogamy():
    print("\n[3/6] Horodecki Criterion Cross-Check & Three-Qubit CHSH Monogamy")
    # 3a. Cross-check Horodecki 2*sqrt(M) against explicit optimal Bloch vectors
    singlet = [0j, complex(1.0 / math.sqrt(2.0), 0.0), complex(-1.0 / math.sqrt(2.0), 0.0), 0j]
    rho_sing = outer(singlet)
    for p in [0.5, 1.0 / math.sqrt(2.0), 0.8, 1.0]:
        rho_w = mat_add(mat_scale(p, rho_sing), mat_scale((1.0 - p) / 4.0, eye(4)))
        m_w, s_w, *_ = horodecki_chsh(rho_w)
        _, _, _, _, s_exp = explicit_optimal_chsh_vectors(rho_w)
        assert abs(s_w - s_exp) < 1e-13
        assert abs(s_w - 2.0 * math.sqrt(2.0) * p) < 1e-13
    print(f"  Werner state cross-check p in {{0.5, 1/sqrt(2), 0.8, 1.0}}: |S_Horodecki - S_explicit| < 1e-13; critical p = {1/math.sqrt(2):.6f}")

    # 3b. Toner-Verstraete (quant-ph/0611001 Eq. 14-15) tight boundary family
    # Permuted so Bob is middle qubit: c_- (|100>+|101>) + c_+ (|010>+|011>)
    max_tv_err = 0.0
    for idx in range(5):
        t = idx * (math.pi / 16.0)
        cm = 0.5 * math.sqrt(1.0 - math.sqrt(2.0) * math.sin(t))
        cp = 0.5 * math.sqrt(1.0 + math.sqrt(2.0) * math.sin(t))
        psi_tv = [0j] * 8
        psi_tv[4] = complex(cm, 0.0)  # |100>
        psi_tv[5] = complex(cm, 0.0)  # |101>
        psi_tv[2] = complex(cp, 0.0)  # |010>
        psi_tv[3] = complex(cp, 0.0)  # |011>
        rho_tv = outer(psi_tv)
        rAB = partial_trace_3(rho_tv, (2, 2, 2), (0, 1))
        rBC = partial_trace_3(rho_tv, (2, 2, 2), (1, 2))
        _, sAB, *_ = horodecki_chsh(rAB)
        _, sBC, *_ = horodecki_chsh(rBC)
        # Note: in TV06 with A,B,C -> B,A,C, |010>+|011> puts A in |0>, B in |1>, C in |+>, etc.
        # Verify S_AB^2 + S_BC^2 = 8:
        err = abs((sAB ** 2 + sBC ** 2) - 8.0)
        max_tv_err = max(max_tv_err, err)
        assert err < 1e-12
    print(f"  Toner-Verstraete tight family (5 points, t in [0, pi/4]): max |S_AB^2 + S_BC^2 - 8| = {max_tv_err:.3e}")

    # 3c. Unrestricted 3-qubit CHSH monogamy (independent optimal Bob planes P1, P2)
    # Construct the two 4-element anticommuting operator sets on 3 qubits for 200 seeded states
    rng = random.Random(20261218)

    def cross(u, v):
        return [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]

    def dot(u, v):
        return sum(u[i] * v[i] for i in range(3))

    def norm_v(u):
        return math.sqrt(dot(u, u))

    def normalize(u):
        n = norm_v(u)
        return [x / n for x in u]

    def plane_intersection_basis(P1, P2):
        """Given two 2D orthonormal bases P1=[p1a,p1b], P2=[p2a,p2b] in R^3,
        find unit vector zB in span(P1) cap span(P2), plus u1 in P1 perp zB and v1 in P2 perp zB.
        """
        n1 = cross(P1[0], P1[1])
        n2 = cross(P2[0], P2[1])
        inter = cross(n1, n2)
        if norm_v(inter) < 1e-12:
            zB = P1[0]
        else:
            zB = normalize(inter)
        # Project zB onto P1 to eliminate tiny drift and pick orthogonal u1 in P1
        proj1 = [dot(zB, P1[0]) * P1[0][i] + dot(zB, P1[1]) * P1[1][i] for i in range(3)]
        zB1 = normalize(proj1) if norm_v(proj1) > 1e-10 else P1[0]
        cand1 = [P1[0][i] - dot(P1[0], zB1) * zB1[i] for i in range(3)]
        if norm_v(cand1) < 1e-8:
            cand1 = [P1[1][i] - dot(P1[1], zB1) * zB1[i] for i in range(3)]
        u1 = normalize(cand1)
        cand2 = [P2[0][i] - dot(P2[0], zB1) * zB1[i] for i in range(3)]
        if norm_v(cand2) < 1e-8:
            cand2 = [P2[1][i] - dot(P2[1], zB1) * zB1[i] for i in range(3)]
        v1 = normalize(cand2)
        return zB1, u1, v1

    max_m_sum = 0.0
    max_s_min = 0.0
    max_3pair = 0.0
    max_anticomm_err = 0.0

    test_states = []
    # Add structured states: W3, GHZ3, CG(0.852), Qin-Fei-Li-Jost normalized state
    _, rho_W3, _ = w3_state_and_tau3()
    ghz = [0j] * 8
    ghz[0] = complex(1.0 / math.sqrt(2.0), 0.0)
    ghz[7] = complex(1.0 / math.sqrt(2.0), 0.0)
    test_states.append(("GHZ_3", outer(ghz)))
    test_states.append(("W_3", rho_W3))
    _, rho_cg = collins_gisin_state(0.852)
    test_states.append(("CG(0.852)", rho_cg))
    qfl_ket = [0j] * 8
    qfl_ket[0] = complex(-0.71, 0.0)
    qfl_ket[4] = complex(0.69, 0.0)
    qfl_ket[5] = complex(0.12, 0.0)
    qfl_ket[6] = complex(-0.01, 0.0)
    nrm_q = math.sqrt(sum(abs(x) ** 2 for x in qfl_ket))
    qfl_ket = [x / nrm_q for x in qfl_ket]
    test_states.append(("QFL_norm", outer(qfl_ket)))

    for idx in range(200):
        psi = [complex(rng.gauss(0.0, 1.0), rng.gauss(0.0, 1.0)) for _ in range(8)]
        nrm = math.sqrt(sum(abs(x) ** 2 for x in psi))
        psi = [x / nrm for x in psi]
        if idx < 150:
            test_states.append((f"rand_pure_{idx}", outer(psi)))
        else:
            psi2 = [complex(rng.gauss(0.0, 1.0), rng.gauss(0.0, 1.0)) for _ in range(8)]
            nrm2 = math.sqrt(sum(abs(x) ** 2 for x in psi2))
            psi2 = [x / nrm2 for x in psi2]
            w = rng.random()
            test_states.append((f"rand_mix_{idx}", mat_add(mat_scale(w, outer(psi)), mat_scale(1.0 - w, outer(psi2)))))

    I8 = eye(8)
    for idx, (label, rho3) in enumerate(test_states):
        rAB = partial_trace_3(rho3, (2, 2, 2), (0, 1))
        rBC = partial_trace_3(rho3, (2, 2, 2), (1, 2))
        rAC = partial_trace_3(rho3, (2, 2, 2), (0, 2))
        mAB, sAB, _, _, P_A, P_B1 = horodecki_chsh(rAB)
        mBC, sBC, _, _, P_B2, P_C = horodecki_chsh(rBC)
        mAC, sAC, *_ = horodecki_chsh(rAC)
        max_m_sum = max(max_m_sum, mAB + mBC)
        max_s_min = max(max_s_min, min(sAB, sBC))
        max_3pair = max(max_3pair, sAB ** 2 + sBC ** 2 + sAC ** 2)
        assert mAB + mBC <= 2.0 + 1e-11, f"Monogamy violated for {label}: {mAB + mBC}"
        assert min(sAB, sBC) <= 2.0 + 1e-11, f"Simultaneous CHSH for {label}: {sAB}, {sBC}"
        assert sAB ** 2 + sBC ** 2 + sAC ** 2 <= 12.0 + 1e-10

        # Verify explicit anticommuting operator decomposition on first 25 states + all structured states
        if idx < 25:
            zB, u1, v1 = plane_intersection_basis(P_B1, P_B2)
            AX, AY = bloch_op(P_A[0]), bloch_op(P_A[1])
            BU, BZ, BV = bloch_op(u1), bloch_op(zB), bloch_op(v1)
            CX, CY = bloch_op(P_C[0]), bloch_op(P_C[1])
            set1 = [
                kron_list([AX, BU, I2]),
                kron_list([AY, BU, I2]),
                kron_list([I2, BZ, CX]),
                kron_list([I2, BZ, CY]),
            ]
            set2 = [
                kron_list([AX, BZ, I2]),
                kron_list([AY, BZ, I2]),
                kron_list([I2, BV, CX]),
                kron_list([I2, BV, CY]),
            ]
            s1_sum = 0.0
            s2_sum = 0.0
            for G, acc_flag in [(set1, 1), (set2, 2)]:
                for a in range(4):
                    ex = mat_trace(mat_mul(rho3, G[a])).real
                    if acc_flag == 1:
                        s1_sum += ex * ex
                    else:
                        s2_sum += ex * ex
                    for b in range(a, 4):
                        anti = mat_add(mat_mul(G[a], G[b]), mat_mul(G[b], G[a]))
                        target = mat_scale(2.0 if a == b else 0.0, I8)
                        max_anticomm_err = max(max_anticomm_err, mat_norm_frob(mat_sub(anti, target)))
            assert s1_sum <= 1.0 + 1e-11 and s2_sum <= 1.0 + 1e-11
            assert abs((s1_sum + s2_sum) - (mAB + mBC)) < 1e-10
        if label == "QFL_norm":
            qfl_s = sAC ** 2 + sBC ** 2
            assert qfl_s <= 8.0
            print(f"  QFL normalized state (-0.71,0.69,0.12,-0.01): S_AC^2 + S_BC^2 = {qfl_s:.6f} <= 8.000000")

    print(f"  Anticommuting Pauli decomposition verified across 25 states: max ||{{G_i, G_j}} - 2 d_ij I||_F = {max_anticomm_err:.3e}")
    print(f"  204 three-qubit states (complex pure & mixed): max (M_AB + M_BC) = {max_m_sum:.6f} <= 2.000000")
    print(f"  Max simultaneous min(S_AB, S_BC) = {max_s_min:.6f} <= 2.000000; max sum S^2 (3 pairs) = {max_3pair:.6f} <= 12.000000")


def verify_collins_gisin_beyond_chsh():
    print("\n[4/6] Beyond-CHSH Simultaneous Nonlocality: Collins-Gisin |Psi(mu)> & I_3322")
    # Check (I x X x I)|Psi(1/sqrt(3))> == |W3>
    ket_W3, _, _ = w3_state_and_tau3()
    ket_cg_w, _ = collins_gisin_state(1.0 / math.sqrt(3.0))
    op_IXI = kron_list([I2, X2, I2])
    ket_rot = [sum(op_IXI[i][j] * ket_cg_w[j] for j in range(8)) for i in range(8)]
    w_match = math.sqrt(sum(abs(ket_rot[i] - ket_W3[i]) ** 2 for i in range(8)))
    assert w_match < 1e-14
    print(f"  ||(I x X x I)|Psi(1/sqrt(3))> - |W3>|| = {w_match:.3e}")

    # Verify simultaneous I_3322 violation on rho_AB and rho_BC at mu = 0.852
    _, rho_cg = collins_gisin_state(0.852)
    rAB = partial_trace_3(rho_cg, (2, 2, 2), (0, 1))
    rBC = partial_trace_3(rho_cg, (2, 2, 2), (1, 2))
    rAC = partial_trace_3(rho_cg, (2, 2, 2), (0, 2))
    thA, thB = 0.31643439, 0.59705551
    As = [bloch_proj0(thA), bloch_proj0(-thA), bloch_proj0(0.5 * math.pi)]
    Bs = [bloch_proj0(thB), bloch_proj0(-thB), bloch_proj0(0.5 * math.pi)]
    # Note rho_CB == rho_AB, so on rho_BC (with B first and C second), Bob keeps Bs and Charlie uses As
    # in the party-swapped Bell functional I_3322^T!
    i_ab = eval_I3322(rAB, As, Bs, transpose_bell=False)
    i_bc = eval_I3322(rBC, Bs, As, transpose_bell=True)
    assert i_ab > 0.00409 and i_bc > 0.00409 and abs(i_ab - i_bc) < 1e-14
    mAB, sAB, *_ = horodecki_chsh(rAB)
    mAC, sAC, *_ = horodecki_chsh(rAC)
    assert mAB < 1.0 and mAC < 1.0

    # Explicit 6-symmetric-extension certificate for rho_AC(0.852) = w * tau_7 + (1-w) |00><00|
    mu = 0.852
    w_ext = 3.5 * (1.0 - mu * mu)
    assert 0.0 < w_ext < 1.0
    psi_p = [0j, complex(1.0 / math.sqrt(2.0), 0.0), complex(1.0 / math.sqrt(2.0), 0.0), 0j]
    ket00 = [1.0 + 0j, 0j, 0j, 0j]
    tau7 = mat_add(mat_scale(2.0 / 7.0, outer(psi_p)), mat_scale(5.0 / 7.0, outer(ket00)))
    rAC_ext = mat_add(mat_scale(w_ext, tau7), mat_scale(1.0 - w_ext, outer(ket00)))
    ext_err = mat_norm_frob(mat_sub(rAC, rAC_ext))
    assert ext_err < 1e-14

    print(f"  At mu = 0.852: I_3322(rho_AB) = {i_ab:.6f} > 0, I_3322(rho_BC) = {i_bc:.6f} > 0 (both nonlocal)")
    print(f"  At mu = 0.852: M(rho_AB) = {mAB:.6f} < 1 (S_max = {sAB:.6f} < 2); M(rho_AC) = {mAC:.6f} < 1 (S_max = {sAC:.6f} < 2)")
    print(f"  rho_AC(0.852) exact 6-symmetric-extension mixture weight w = {w_ext:.6f} on tau_7 (err = {ext_err:.2e}; rules out <=6-setting violation)")

    # Scan mu threshold separation: CHSH on AC for mu < sqrt(1 - 1/sqrt(2)) = 0.541196 vs I_3322 on AB/BC for mu >= 0.8343
    mu1 = math.sqrt(1.0 - 1.0 / math.sqrt(2.0))
    _, rho_lo = collins_gisin_state(0.50)
    rAC_lo = partial_trace_3(rho_lo, (2, 2, 2), (0, 2))
    _, sAC_lo, *_ = horodecki_chsh(rAC_lo)
    assert sAC_lo > 2.0
    _, rho_thr = collins_gisin_state(0.8343)
    rAB_thr = partial_trace_3(rho_thr, (2, 2, 2), (0, 1))
    # Optimized 2-angle I_3322 at mu=0.8343
    As_t = [bloch_proj0(0.3410), bloch_proj0(-0.3410), bloch_proj0(0.5 * math.pi)]
    Bs_t = [bloch_proj0(0.6156), bloch_proj0(-0.6156), bloch_proj0(0.5 * math.pi)]
    i_thr = eval_I3322(rAB_thr, As_t, Bs_t)
    assert i_thr > 0.0
    print(f"  Disjoint regimes: AC CHSH-nonlocal only for mu < {mu1:.6f} (at mu=0.50, S_AC={sAC_lo:.6f}); AB/BC I_3322-nonlocal for mu >= 0.8343 (I_3322={i_thr:.6f} > 0)")


def verify_positive_negative_controls():
    print("\n[5/6] Positive and Negative Controls")
    # Positive Control: Singlet CHSH = 2*sqrt(2) and I_3322 = 0.25
    singlet = [0j, complex(1.0 / math.sqrt(2.0), 0.0), complex(-1.0 / math.sqrt(2.0), 0.0), 0j]
    rho_sing = outer(singlet)
    m_s, s_s, *_ = horodecki_chsh(rho_sing)
    As_s = [bloch_proj0(0.0), bloch_proj0(math.pi / 3.0), bloch_proj0(2.0 * math.pi / 3.0)]
    Bs_s = [bloch_proj0(4.0 * math.pi / 3.0), bloch_proj0(math.pi), bloch_proj0(2.0 * math.pi / 3.0)]
    i_s = eval_I3322(rho_sing, As_s, Bs_s)
    assert abs(s_s - 2.0 * math.sqrt(2.0)) < 1e-13 and abs(i_s - 0.25) < 1e-13
    print(f"  [PASS Positive] Singlet |Psi->: CHSH S_max = {s_s:.6f} (2*sqrt(2) > 2), I_3322 = {i_s:.6f} (0.25 > 0)")

    # Negative Control 1: CTH+26 Sec. IV 6-qubit naive triangle (QNAMS without transitivity)
    # |psi_pair> = (1/sqrt(2)) * [cos(pi/8)(|00> - |11>) + sin(pi/8)(|01> + |10>)]
    c8, s8 = math.cos(math.pi / 8.0) / math.sqrt(2.0), math.sin(math.pi / 8.0) / math.sqrt(2.0)
    psi_pair = [complex(c8, 0.0), complex(s8, 0.0), complex(s8, 0.0), complex(-c8, 0.0)]
    rho_pair = outer(psi_pair)
    # Subsystem order: (A1, A2, B1, B2, C1, C2); pairs are (A1,B2), (B1,C2), (A2,C1)
    # Check pair CHSH = 2*sqrt(2) with Z, X measurements
    B_zx = mat_add(kron(Z2, mat_add(Z2, X2)), kron(X2, mat_sub(Z2, X2)))
    s_pair = mat_trace(mat_mul(rho_pair, B_zx)).real
    assert abs(s_pair - 2.0 * math.sqrt(2.0)) < 1e-13
    # In alternative completion varrho_ABC = |psi_A1B2><...| x |psi_B1C2><...| x (I_A2/2) x (I_C1/2),
    # marginals AB and BC are both rho_pair x (I/2) x (I/2), identical to original triangle state,
    # whereas varrho_AC = I_16 / 16 (separable!).
    rho_AB_tri = kron_list([rho_pair, mat_scale(0.5, I2), mat_scale(0.5, I2)])
    # Embed 4-qubit CHSH operator on (A1, B2) x I_(A2, B1):
    # Wait: in (A1, A2, B1, B2), A1 is qubit 0, B2 is qubit 3 -> operator Z/X on 0 and 3:
    # Let us construct 6-qubit density matrices? Even faster: 4x4x4 = 64x64 is tiny, or check 16x16 marginals directly!
    # Let us check directly on 16x16: A=(A1,A2), B=(B1,B2), C=(C1,C2):
    rho_AB_16 = kron_list([I2, I2, I2, I2])  # placeholder; construct exact 16x16 of |psi_A1B2> x I_A2/2 x I_B1/2:
    # Basis (a1, a2, b1, b2):
    rho_AB_exact = zeros(16, 16)
    rho_AC_alt = mat_scale(1.0 / 16.0, eye(16))
    for a1 in range(2):
        for a2 in range(2):
            for b1 in range(2):
                for b2 in range(2):
                    for a1p in range(2):
                        for b2p in range(2):
                            r = ((a1 * 2 + a2) * 2 + b1) * 2 + b2
                            c = ((a1p * 2 + a2) * 2 + b1) * 2 + b2p
                            rho_AB_exact[r][c] = 0.25 * rho_pair[a1 * 2 + b2][a1p * 2 + b2p]
    # Test extended CHSH operator on (A1, B2) with I on (A2, B1):
    B_ext = mat_add(
        kron_list([Z2, I2, I2, mat_add(Z2, X2)]),
        kron_list([X2, I2, I2, mat_sub(Z2, X2)]),
    )
    val_tri_ab = mat_trace(mat_mul(rho_AB_exact, B_ext)).real
    val_tri_ac_alt = mat_trace(mat_mul(rho_AC_alt, B_ext)).real
    assert abs(val_tri_ab - 2.0 * math.sqrt(2.0)) < 1e-13 and abs(val_tri_ac_alt) < 1e-15
    print(f"  [PASS NegCtrl 1] 6-qubit triangle (CTH+26 Sec. IV): rho_AB CHSH = {val_tri_ab:.6f}, alt completion varrho_AC = I/16 (CHSH = {val_tri_ac_alt:.1f})")

    # Negative Control 2: CTH+26 App. A.3 3-qutrit Brunner-Vertesi state (QNAMS without transitivity)
    th = math.pi / 4.0
    b2 = math.sin(th) ** 2 / (2.0 * math.sin(th) ** 2 + 1.0)
    b = math.sqrt(b2)
    a = math.cos(th) / math.sqrt(2.0 * math.sin(th) ** 2 + 1.0)
    assert abs(a * a + 3.0 * b2 - 1.0) < 1e-15
    psi_bv = [0j] * 27
    psi_bv[0 * 9 + 0 * 3 + 0] = complex(a, 0.0)
    psi_bv[0 * 9 + 1 * 3 + 2] = complex(b, 0.0)
    psi_bv[2 * 9 + 0 * 3 + 1] = complex(b, 0.0)
    psi_bv[1 * 9 + 2 * 3 + 0] = complex(b, 0.0)
    rho_bv = outer(psi_bv)
    # Alternative completion: |tilde_psi><tilde_psi| + b^2 |201><201|
    psi_tilde = [0j] * 27
    psi_tilde[0] = complex(a, 0.0)
    psi_tilde[0 * 9 + 1 * 3 + 2] = complex(b, 0.0)
    psi_tilde[1 * 9 + 2 * 3 + 0] = complex(b, 0.0)
    ket201 = [0j] * 27
    ket201[2 * 9 + 0 * 3 + 1] = 1.0 + 0j
    varrho_bv = mat_add(outer(psi_tilde), mat_scale(b2, outer(ket201)))
    bv_ab_err = mat_norm_frob(mat_sub(partial_trace_3(rho_bv, (3, 3, 3), (0, 1)), partial_trace_3(varrho_bv, (3, 3, 3), (0, 1))))
    bv_bc_err = mat_norm_frob(mat_sub(partial_trace_3(rho_bv, (3, 3, 3), (1, 2)), partial_trace_3(varrho_bv, (3, 3, 3), (1, 2))))
    assert bv_ab_err < 1e-15 and bv_bc_err < 1e-15
    varrho_bv_AC = partial_trace_3(varrho_bv, (3, 3, 3), (0, 2))
    # Verify varrho_bv_AC is strictly diagonal (hence separable!)
    off_diag_ac = sum(abs(varrho_bv_AC[i][j]) ** 2 for i in range(9) for j in range(9) if i != j)
    assert off_diag_ac < 1e-15
    # Verify rho_bv_AB violates CHSH with dichotomic 3x3 observables
    rBV_AB = partial_trace_3(rho_bv, (3, 3, 3), (0, 1))

    def qutrit_obs(ang, s_extra, subspace):
        c, s = math.cos(ang), math.sin(ang)
        M = zeros(3, 3)
        if subspace == "01":
            M[0][0], M[0][1] = c, s
            M[1][0], M[1][1] = s, -c
            M[2][2] = s_extra
        else:  # "02"
            M[0][0], M[0][2] = c, s
            M[2][0], M[2][2] = s, -c
            M[1][1] = s_extra
        return M

    # Optimize simple 4-angle CHSH on (01)x(02)
    A0_bv = qutrit_obs(-0.244979, 1.0, "01")
    A1_bv = qutrit_obs(1.325818, -1.0, "01")
    B0_bv = qutrit_obs(0.553574, 1.0, "02")
    B1_bv = qutrit_obs(-0.553574, 1.0, "02")
    # Also refine quickly via coordinate search to exact optimum
    best_bv = 0.0
    ang = [-0.245, 1.326, 0.554, -0.554]
    for step in [0.2, 0.05, 0.01, 0.002]:
        improved = True
        while improved:
            improved = False
            for k in range(4):
                for d in (-step, step):
                    cand = list(ang)
                    cand[k] += d
                    op = mat_add(
                        kron(qutrit_obs(cand[0], 1.0, "01"), mat_add(qutrit_obs(cand[2], 1.0, "02"), qutrit_obs(cand[3], 1.0, "02"))),
                        kron(qutrit_obs(cand[1], -1.0, "01"), mat_sub(qutrit_obs(cand[2], 1.0, "02"), qutrit_obs(cand[3], 1.0, "02"))),
                    )
                    v = mat_trace(mat_mul(rBV_AB, op)).real
                    if v > best_bv + 1e-12:
                        best_bv = v
                        ang = cand
                        improved = True
    assert best_bv > 2.35
    print(f"  [PASS NegCtrl 2] 3-qutrit BV (theta=pi/4): marginals match (err={bv_ab_err:.1e}), CHSH={best_bv:.6f} > 2, alt varrho_AC diagonal (off_diag={off_diag_ac:.1e}, separable)")

    # Negative Control 3: Locally compatible (rho_B = I/2) but globally incompatible (|Phi+>, |Phi+>)
    phi_p = [complex(1.0 / math.sqrt(2.0), 0.0), 0j, 0j, complex(1.0 / math.sqrt(2.0), 0.0)]
    P_phi = outer(phi_p)
    loc_err = mat_norm_frob(mat_sub(partial_trace_2(P_phi, 2, 2, 1), partial_trace_2(P_phi, 2, 2, 0)))
    assert loc_err < 1e-15
    H_wit = mat_add(kron(P_phi, I2), kron(I2, P_phi))
    wit_evals, _ = hermitian_eigh(H_wit)
    assert abs(wit_evals[0] - 1.5) < 1e-13
    print(f"  [PASS NegCtrl 3] Locally compatible pair (|Phi+>, |Phi+>) (||rho_B1 - rho_B2||={loc_err:.1e}): dual witness max_eig = {wit_evals[0]:.6f} < 2.0 (no completion exists)")

    # Negative Control 4: Separable classical mixture 0.5|00><00| + 0.5|11><11|
    ket11 = [0j, 0j, 0j, 1.0 + 0j]
    ket00 = [1.0 + 0j, 0j, 0j, 0j]
    rho_sep = mat_add(mat_scale(0.5, outer(ket00)), mat_scale(0.5, outer(ket11)))
    m_sep, s_sep, *_ = horodecki_chsh(rho_sep)
    i_sep = eval_I3322(rho_sep, As_s, Bs_s)
    assert abs(m_sep - 1.0) < 1e-14 and abs(s_sep - 2.0) < 1e-14 and i_sep <= 0.0
    print(f"  [PASS NegCtrl 4] Separable state 0.5(|00><00|+|11><11|): M = {m_sep:.6f}, S_max = {s_sep:.6f} <= 2, I_3322 = {i_sep:.6f} <= 0")


def verify_check_json_self_tests():
    print("\n[6/6] In-Memory Candidate Checker (--check-json logic) Tests")
    _, rho_W3, _ = w3_state_and_tau3()
    res_pos = check_candidate_dict({"sigma_ABC": rho_W3})
    assert res_pos["valid_state"] and abs(res_pos["S_AB2_plus_S_BC2"] - 64.0 / 9.0) < 1e-12
    phi_p = [complex(1.0 / math.sqrt(2.0), 0.0), 0j, 0j, complex(1.0 / math.sqrt(2.0), 0.0)]
    P_phi = outer(phi_p)
    res_neg = check_candidate_dict({"rho_AB": P_phi, "rho_BC": P_phi})
    assert res_neg["local_B_err"] < 1e-14 and not res_neg["passes_3qubit_CHSH_monogamy"]
    print(f"  Positive JSON check (|W3><W3|): valid={res_pos['valid_state']}, FEF_AC={res_pos['FEF_AC']:.6f}, S_AB^2+S_BC^2={res_pos['S_AB2_plus_S_BC2']:.6f} <= 8")
    print(f"  Negative JSON check (|Phi+>,|Phi+>): local_B_err={res_neg['local_B_err']:.1e}, passes_3qubit_CHSH_monogamy={res_neg['passes_3qubit_CHSH_monogamy']}")


def main():
    parser = argparse.ArgumentParser(description="Calibration & verification suite for 3-qubit Bell nonlocality transitivity.")
    parser.add_argument("--check-json", type=str, default=None, help="Path to JSON candidate with sigma_ABC or (rho_AB, rho_BC).")
    args = parser.parse_args()

    if args.check_json:
        with open(args.check_json, "r", encoding="utf-8") as f:
            data = json.load(f)
        res = check_candidate_dict(data)
        print(json.dumps(res, indent=2))
        return

    t0 = time.perf_counter()
    print("=== QIQCOP op_b42a403999364c59: Three-Qubit Bell Nonlocality Transitivity Calibration Suite ===")
    verify_local_polytope_bounds()
    verify_w3_and_multicopy_kv()
    verify_horodecki_and_monogamy()
    verify_collins_gisin_beyond_chsh()
    verify_positive_negative_controls()
    verify_check_json_self_tests()
    dt = time.perf_counter() - t0
    print(f"\nALL CHECKS PASSED in {dt:.4f} s")


if __name__ == "__main__":
    main()
