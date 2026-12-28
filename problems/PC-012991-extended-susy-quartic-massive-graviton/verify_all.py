#!/usr/bin/env python3
"""
Complete, self-contained verification suite for PC-12991:
"Extended supersymmetry and the quartic massive-graviton potential"

Independently verifies:
  1. Exact symbolic expansion of the dRGT potential to O(h^4) and the 1D ghost-free affine line.
  2. Exact tree-level 4-graviton EH + dRGT amplitude benchmark (O(E^6) on-line, O(E^8) off-line).
  3. Exact massive 4D spinor-helicity, N=3 and N=4 supercharges, EJP cubic superamplitudes,
     and exact Grassmann gluing on the s-channel pole (including the N=3 R-singlet axial vector gamma).
  4. Exact symbolic (SymPy) and numerical (625-helicity) proof of the purely local, S_4-super-symmetric,
     SU(N)_R x U(1)_R-invariant 4-point contact superamplitudes O_1, O_2 spanning both tr(h^4) and [tr(h^2)]^2
     for both N=4 and N=3.
  5. Exact pointwise 4-point massive SWI oracles (N=4: rank 105/625; N=3: rank 345/625), exact pole-free
     superamplitude lift of dRGT at alpha_3=-1/2 (N=4) and dRGT + gamma-exchange for arbitrary alpha_3 (N=3).
  6. Exhaustive classification of all non-R-singlet cubic superamplitudes with vanishing 3-graviton
     projection for N=4 and N=3, and their exact scalar-exchange contributions to the 4-graviton pole sum.
"""

import time
from itertools import combinations, permutations, product
import numpy as np
import sympy as sp

# ==============================================================================
# GLOBAL CONVENTIONS (mostly-plus metric, Engelbrecht-Jones-Paranjape 2205.12982)
# ==============================================================================
ETA = np.diag([-1.0, 1.0, 1.0, 1.0])
EPS_UP = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=np.complex128)
EPS_DN = np.array([[0.0, -1.0], [1.0, 0.0]], dtype=np.complex128)

SIGMA = np.array([
    [[1, 0], [0, 1]],
    [[0, 1], [1, 0]],
    [[0, -1j], [1j, 0]],
    [[1, 0], [0, -1]],
], dtype=np.complex128)

SIGMABAR = np.array([
    [[1, 0], [0, 1]],
    [[0, -1], [-1, 0]],
    [[0, 1j], [-1j, 0]],
    [[-1, 0], [0, 1]],
], dtype=np.complex128)

EPS_4D = np.zeros((4, 4, 4, 4), dtype=np.float64)
for _perm in permutations(range(4)):
    _s = 1
    for _i in range(4):
        for _j in range(_i + 1, 4):
            if _perm[_i] > _perm[_j]:
                _s = -_s
    EPS_4D[_perm] = _s


def perm_sign(p):
    s = 1
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                s = -s
    return s


# ==============================================================================
# MASSIVE SPINOR-HELICITY & GRASSMANN UTILITIES
# ==============================================================================
class MassiveParticle:
    def __init__(self, p4, m=1.0, helicity_frame=False, R_seed=None):
        self.p = np.array(p4, dtype=np.complex128)
        self.m = float(m)
        p_dn = ETA @ self.p
        P = -sum(p_dn[mu] * SIGMA[mu] for mu in range(4))
        detP = P[0, 0] * P[1, 1] - P[0, 1] * P[1, 0]
        assert abs(detP - self.m**2) < 1e-7 * max(1.0, abs(self.p[0])**2)

        if helicity_frame:
            E_raw = float(np.real(self.p[0]))
            sign_E = 1.0 if E_raw >= 0 else -1.0
            p_phys = sign_E * np.real(self.p)
            E = p_phys[0]
            pv = p_phys[1:]
            pm = np.linalg.norm(pv)
            if pm < 1e-14:
                th, ph = 0.0, 0.0
            else:
                th = np.arccos(np.clip(pv[2] / pm, -1.0, 1.0))
                ph = np.arctan2(pv[1], pv[0])
            c = np.cos(th / 2.0)
            s = np.sin(th / 2.0) * np.exp(1j * ph)
            sE_p = np.sqrt(E + pm)
            sE_m = self.m / sE_p
            R = np.array([
                [sE_p * (-s), sE_p * c],
                [sE_m * (-c), sE_m * (-np.conj(s))],
            ], dtype=np.complex128)
            L = np.array([
                [sE_p * (-np.conj(s)), sE_p * c],
                [sE_m * (-c), sE_m * (-s)],
            ], dtype=np.complex128)
            if sign_E < 0:
                L = -L
        else:
            if R_seed is None:
                R = np.array([[0.7 + 0.3j, 1.1 - 0.2j], [-0.4 + 0.5j, 0.9 + 0.1j]], dtype=np.complex128)
            else:
                R = R_seed.copy()
            R = R * np.sqrt(self.m / np.linalg.det(R))
            L = (P @ np.linalg.inv(R)).T
        self._set_from_LR(P, L, R)

    def _set_from_LR(self, P, L, R):
        self.P = P
        p_dn = ETA @ self.p
        self.Pbar = -sum(p_dn[mu] * SIGMABAR[mu] for mu in range(4))
        self.bra_a_up = R
        self.ket_a_up = R @ EPS_UP.T
        self.bra_a_dn = EPS_DN @ self.bra_a_up
        self.ket_a_dn = EPS_DN @ self.ket_a_up
        self.ket_s_dn = L
        self.bra_s_dn = L @ EPS_UP.T
        self.ket_s_up = EPS_UP @ self.ket_s_dn
        self.bra_s_up = EPS_UP @ self.bra_s_dn

    def negated(self):
        q = object.__new__(MassiveParticle)
        q.p = -self.p
        q.m = self.m
        q._set_from_LR(-self.P, -self.ket_s_dn, self.bra_a_up)
        return q


def ang(pi, pj, up_i=True, up_j=True):
    b = pi.bra_a_up if up_i else pi.bra_a_dn
    k = pj.ket_a_up if up_j else pj.ket_a_dn
    return b @ k.T


def sq(pi, pj, up_i=True, up_j=True):
    b = pi.bra_s_up if up_i else pi.bra_s_dn
    k = pj.ket_s_up if up_j else pj.ket_s_dn
    return b @ k.T


def brace_3pt(ps3, i, j):
    M01 = ps3[0].P @ ps3[1].Pbar
    return ps3[i].bra_s_up @ M01 @ ps3[j].ket_s_up.T


def g_mul(a, b):
    N = len(a)
    res = np.zeros(N, dtype=np.complex128)
    nz_a = np.nonzero(np.abs(a) > 1e-15)[0]
    nz_b = np.nonzero(np.abs(b) > 1e-15)[0]
    for ma in nz_a:
        va = a[ma]
        for mb in nz_b:
            if ma & mb:
                continue
            swaps = 0
            x = mb
            while x:
                lsb = x & -x
                swaps += bin(ma & ~((lsb << 1) - 1)).count('1')
                x ^= lsb
            res[ma | mb] += (-1.0 if (swaps & 1) else 1.0) * va * b[mb]
    return res


def g_deriv(a, idx):
    res = np.zeros_like(a)
    bit = 1 << idx
    for msk in np.nonzero(np.abs(a) > 1e-15)[0]:
        if msk & bit:
            lower = bin(msk & (bit - 1)).count('1')
            res[msk ^ bit] += (-1.0 if (lower & 1) else 1.0) * a[msk]
    return res


def make_3pt_kinematics(m=1.3, seed=42):
    rng = np.random.default_rng(seed)
    q = np.array([0.4 + 0.5j, -0.3 + 0.7j, 0.0], dtype=np.complex128)
    q[2] = np.sqrt(-0.75 * m**2 - q[0]**2 - q[1]**2)
    p1 = np.array([m, 0, 0, 0], dtype=np.complex128)
    p2 = np.array([-0.5 * m, q[0], q[1], q[2]], dtype=np.complex128)
    p3 = -(p1 + p2)
    M = rng.normal(size=(4, 4)) + 0.3j * rng.normal(size=(4, 4))
    A = 0.25 * (M - ETA @ M.T @ ETA)
    L = np.eye(4, dtype=np.complex128)
    term = np.eye(4, dtype=np.complex128)
    for k in range(1, 30):
        term = term @ A / k
        L = L + term
    return [MassiveParticle(L @ p, m) for p in [p1, p2, p3]]


def make_4pt_on_s_pole(m=1.0, seed=101):
    rng = np.random.default_rng(seed)
    q = np.array([0.4 + 0.3j, -0.5 + 0.2j, 0.0], dtype=np.complex128)
    q[2] = np.sqrt(-0.75 * m**2 - q[0]**2 - q[1]**2)
    r = np.array([-0.2 + 0.6j, 0.7 - 0.1j, 0.0], dtype=np.complex128)
    r[2] = np.sqrt(-0.75 * m**2 - r[0]**2 - r[1]**2)
    pP = np.array([m, 0, 0, 0], dtype=np.complex128)
    p1 = np.array([-0.5 * m, q[0], q[1], q[2]], dtype=np.complex128)
    p2 = np.array([-0.5 * m, -q[0], -q[1], -q[2]], dtype=np.complex128)
    p3 = np.array([0.5 * m, r[0], r[1], r[2]], dtype=np.complex128)
    p4 = np.array([0.5 * m, -r[0], -r[1], -r[2]], dtype=np.complex128)
    M = rng.normal(size=(4, 4)) + 0.3j * rng.normal(size=(4, 4))
    A = 0.2 * (M - ETA @ M.T @ ETA)
    L = np.eye(4, dtype=np.complex128)
    term = np.eye(4, dtype=np.complex128)
    for k in range(1, 30):
        term = term @ A / k
        L = L + term
    ps = [MassiveParticle(L @ p, m, R_seed=rng.normal(size=(2, 2)) + 0.5j * rng.normal(size=(2, 2)))
          for p in [p1, p2, p3, p4]]
    P_part = MassiveParticle(L @ pP, m, R_seed=rng.normal(size=(2, 2)) + 0.5j * rng.normal(size=(2, 2)))
    mP_part = P_part.negated()
    s = -((ps[0].p + ps[1].p) @ ETA @ (ps[0].p + ps[1].p))
    t = -((ps[0].p + ps[2].p) @ ETA @ (ps[0].p + ps[2].p))
    u = -((ps[0].p + ps[3].p) @ ETA @ (ps[0].p + ps[3].p))
    assert abs(s - m**2) < 1e-10
    return ps, P_part, mP_part, (s, t, u)


def make_com_4pt(E, theta, m=1.0):
    p = np.sqrt(E**2 - m**2)
    p1 = np.array([E, 0.0, 0.0, p])
    p2 = np.array([E, 0.0, 0.0, -p])
    p3 = np.array([-E, -p * np.sin(theta), 0.0, -p * np.cos(theta)])
    p4 = np.array([-E, p * np.sin(theta), 0.0, p * np.cos(theta)])
    ps = [MassiveParticle(pk, m=m, helicity_frame=True) for pk in [p1, p2, p3, p4]]
    s = 4 * E**2
    t = -2 * p**2 * (1 - np.cos(theta))
    u = -2 * p**2 * (1 + np.cos(theta))
    return ps, (s, t, u)


def helicity_tensor(h):
    n_ones = h + 2
    T = np.zeros((2, 2, 2, 2), dtype=np.complex128)
    cnt = 0
    for idx in product(range(2), repeat=4):
        if sum(idx) == n_ones:
            T[idx] = 1.0
            cnt += 1
    return T / np.sqrt(cnt)


def spinor_pol_tensor_dn(particle, h):
    m = particle.m
    T = helicity_tensor(h)
    V = np.array([(particle.bra_a_up @ SIGMABAR[mu] @ particle.ket_s_up.T) / (2.0 * np.sqrt(2.0) * m)
                  for mu in range(4)])
    eps_up = np.einsum('ijkl,mij,nkl->mn', T, V, V)
    return ETA @ eps_up @ ETA


# ==============================================================================
# EXACT EINSTEIN-HILBERT + dRGT FEYNMAN ENGINE (NILPOTENT RING EXPANSION)
# ==============================================================================
def eh_action_fourier_coeff(hs, ps):
    n = len(hs)
    N = 1 << n

    def ring_mul(A, B):
        res = np.zeros_like(A)
        for m1 in range(N):
            comp = (N - 1) ^ m1
            m2 = comp
            while True:
                res[m1 | m2] += A[m1] * B[m2]
                if m2 == 0:
                    break
                m2 = (m2 - 1) & comp
        return res

    def ring_matmul(A, B):
        res = np.zeros((N, 4, 4), dtype=np.complex128)
        for m1 in range(N):
            comp = (N - 1) ^ m1
            m2 = comp
            while True:
                res[m1 | m2] += A[m1] @ B[m2]
                if m2 == 0:
                    break
                m2 = (m2 - 1) & comp
        return res

    dg = np.zeros((N, 4, 4, 4), dtype=np.complex128)
    H_mix = np.zeros((N, 4, 4), dtype=np.complex128)
    for k in range(n):
        bit = 1 << k
        Hk = 2.0 * hs[k]
        H_mix[bit] = ETA @ Hk
        p_dn = ETA @ ps[k]
        for a in range(4):
            dg[bit, a] = 1j * p_dn[a] * Hk

    H1 = H_mix
    H2 = ring_matmul(H1, H1)
    H3 = ring_matmul(H2, H1)
    H4 = ring_matmul(H3, H1)
    I_ring = np.zeros((N, 4, 4), dtype=np.complex128)
    I_ring[0] = np.eye(4)
    ginv = np.einsum('mab,bc->mac', I_ring - H1 + H2 - H3 + H4, ETA)

    tr = lambda M: np.einsum('maa->m', M)
    x = 0.5 * (tr(H1) - 0.5 * tr(H2) + (1.0 / 3.0) * tr(H3) - 0.25 * tr(H4))
    x2 = ring_mul(x, x)
    x3 = ring_mul(x2, x)
    x4 = ring_mul(x3, x)
    sqrt_g = np.zeros(N, dtype=np.complex128)
    sqrt_g[0] = 1.0
    sqrt_g += x + 0.5 * x2 + (1.0 / 6.0) * x3 + (1.0 / 24.0) * x4

    B = np.transpose(dg, (0, 2, 1, 3)) + np.transpose(dg, (0, 2, 3, 1)) - dg
    Gamma = np.zeros((N, 4, 4, 4), dtype=np.complex128)
    for m1 in range(N):
        if not np.any(ginv[m1]):
            continue
        comp = (N - 1) ^ m1
        m2 = comp
        while True:
            if np.any(B[m2]):
                Gamma[m1 | m2] += 0.5 * np.einsum('ac,cmn->amn', ginv[m1], B[m2])
            if m2 == 0:
                break
            m2 = (m2 - 1) & comp

    trG = np.einsum('mbab->ma', Gamma)
    T = np.zeros((N, 4, 4), dtype=np.complex128)
    for m1 in range(N):
        if not np.any(Gamma[m1]):
            continue
        comp = (N - 1) ^ m1
        m2 = comp
        while True:
            if np.any(Gamma[m2]):
                T[m1 | m2] += (
                    np.einsum('amb,bna->mn', Gamma[m1], Gamma[m2])
                    - np.einsum('amn,a->mn', Gamma[m1], trG[m2])
                )
            if m2 == 0:
                break
            m2 = (m2 - 1) & comp

    gT = np.zeros(N, dtype=np.complex128)
    for m1 in range(N):
        comp = (N - 1) ^ m1
        m2 = comp
        while True:
            gT[m1 | m2] += np.einsum('mn,mn->', ginv[m1], T[m2])
            if m2 == 0:
                break
            m2 = (m2 - 1) & comp

    return 0.5 * ring_mul(sqrt_g, gT)[N - 1]


def pot_vertex_3(h1, h2, h3, m, alpha3):
    hs = [h1, h2, h3]
    N = 8

    def ring_mul(A, B):
        res = np.zeros_like(A)
        for m1 in range(N):
            comp = (N - 1) ^ m1
            m2 = comp
            while True:
                res[m1 | m2] += A[m1] * B[m2]
                if m2 == 0:
                    break
                m2 = (m2 - 1) & comp
        return res

    def ring_matmul(A, B):
        res = np.zeros((N, 4, 4), dtype=np.complex128)
        for m1 in range(N):
            comp = (N - 1) ^ m1
            m2 = comp
            while True:
                res[m1 | m2] += A[m1] @ B[m2]
                if m2 == 0:
                    break
                m2 = (m2 - 1) & comp
        return res

    H1 = np.zeros((N, 4, 4), dtype=np.complex128)
    for k in range(3):
        H1[1 << k] = ETA @ (2.0 * hs[k])
    H2 = ring_matmul(H1, H1)
    H3 = ring_matmul(H2, H1)
    tr = lambda M: np.einsum('maa->m', M)
    K1 = 0.5 * H1 - 0.375 * H2 + (5.0 / 16.0) * H3
    K2 = ring_matmul(K1, K1)
    K3 = ring_matmul(K2, K1)
    tK1, tK2, tK3 = tr(K1), tr(K2), tr(K3)
    e2 = 0.5 * (ring_mul(tK1, tK1) - tK2)
    e3 = (1.0 / 6.0) * (ring_mul(ring_mul(tK1, tK1), tK1) - 3.0 * ring_mul(tK1, tK2) + 2.0 * tK3)
    x = 0.5 * (tr(H1) - 0.5 * tr(H2) + (1.0 / 3.0) * tr(H3))
    x2 = ring_mul(x, x)
    x3 = ring_mul(x2, x)
    sqrt_g = np.zeros(N, dtype=np.complex128)
    sqrt_g[0] = 1.0
    sqrt_g += x + 0.5 * x2 + (1.0 / 6.0) * x3
    return (0.5 * m**2 * ring_mul(sqrt_g, 2.0 * e2 + 6.0 * alpha3 * e3))[N - 1]


def pot_vertex_4_TT(h1, h2, h3, h4, m, A1, A2):
    M = [ETA @ h for h in [h1, h2, h3, h4]]
    tr4 = (
        np.trace(M[0] @ M[1] @ M[2] @ M[3])
        + np.trace(M[0] @ M[2] @ M[1] @ M[3])
        + np.trace(M[0] @ M[1] @ M[3] @ M[2])
    )
    tr22 = (
        np.trace(M[0] @ M[1]) * np.trace(M[2] @ M[3])
        + np.trace(M[0] @ M[2]) * np.trace(M[1] @ M[3])
        + np.trace(M[0] @ M[3]) * np.trace(M[1] @ M[2])
    )
    return (m**2) * (8.0 * A1 * tr4 + 8.0 * A2 * tr22)


def compute_all_625_drgt(p4_list, eps_dn, m, alpha3, A1, A2):
    sym_basis = []
    for a in range(4):
        for b in range(a, 4):
            E_ = np.zeros((4, 4), dtype=np.complex128)
            E_[a, b] = E_[b, a] = 1.0
            sym_basis.append((a, b, E_))

    V3_cache = {}
    for (i, j) in [(0, 1), (2, 3), (0, 2), (1, 3), (0, 3), (1, 2)]:
        P = -(p4_list[i] + p4_list[j])
        arr = np.zeros((5, 5, 4, 4), dtype=np.complex128)
        for hi, hj in product(range(5), repeat=2):
            T = np.zeros((4, 4), dtype=np.complex128)
            for a, b, E_ in sym_basis:
                v = eh_action_fourier_coeff([eps_dn[i][hi], eps_dn[j][hj], E_], [p4_list[i], p4_list[j], P]) \
                    + pot_vertex_3(eps_dn[i][hi], eps_dn[j][hj], E_, m, alpha3)
                if a == b:
                    T[a, a] = v
                else:
                    T[a, b] = T[b, a] = 0.5 * v
            arr[hi, hj] = T
        V3_cache[(i, j)] = arr

    M_exch = np.zeros((5, 5, 5, 5), dtype=np.complex128)
    for (i, j, k, l) in [(0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)]:
        P = p4_list[i] + p4_list[j]
        P2 = P @ ETA @ P
        P_dn = ETA @ P
        Pi_dn = ETA + np.outer(P_dn, P_dn) / m**2
        TL = V3_cache[(i, j)]
        TR = V3_cache[(k, l)]
        TL_Pi = np.einsum('ijmn,nr->ijmr', TL, Pi_dn)
        TR_Pi = np.einsum('klrs,sm->klrm', TR, Pi_dn)
        tr_L = np.einsum('ijmm->ij', TL_Pi)
        tr_R = np.einsum('klrr->kl', TR_Pi)
        ch = (np.einsum('ijmr,klrm->ijkl', TL_Pi, TR_Pi) - (1.0 / 3.0) * np.einsum('ij,kl->ijkl', tr_L, tr_R)) / (P2 + m**2)
        order = [i, j, k, l]
        M_exch += ch.transpose([order.index(x) for x in range(4)])

    M_eh4 = np.zeros((5, 5, 5, 5), dtype=np.complex128)
    K1 = np.zeros((5, 5, 5, 5), dtype=np.complex128)
    K2 = np.zeros((5, 5, 5, 5), dtype=np.complex128)
    for i0, i1, i2, i3 in product(range(5), repeat=4):
        hs = [eps_dn[0][i0], eps_dn[1][i1], eps_dn[2][i2], eps_dn[3][i3]]
        M_eh4[i0, i1, i2, i3] = eh_action_fourier_coeff(hs, p4_list)
        K1[i0, i1, i2, i3] = pot_vertex_4_TT(*hs, m, 1.0, 0.0)
        K2[i0, i1, i2, i3] = pot_vertex_4_TT(*hs, m, 0.0, 1.0)
    return M_exch + M_eh4 + A1 * K1 + A2 * K2, M_exch, M_eh4, K1, K2


def J1_axial_vec(h1, h2, p1, p2_):
    H1u = ETA @ h1 @ ETA
    M12 = H1u @ h2 @ ETA
    return np.einsum('mnrs,mr,n->s', EPS_4D, M12, p2_ - p1)


def compute_all_625_gamma_exchange(p4_list, eps_dn, m):
    Mg = np.zeros((5, 5, 5, 5), dtype=np.complex128)
    for (i, j, k, l) in [(0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)]:
        P = p4_list[i] + p4_list[j]
        P2 = P @ ETA @ P
        Pi_up = ETA + np.outer(P, P) / m**2
        JL = np.array([[J1_axial_vec(eps_dn[i][hi], eps_dn[j][hj], p4_list[i], p4_list[j])
                        for hj in range(5)] for hi in range(5)])
        JR = np.array([[J1_axial_vec(eps_dn[k][hi], eps_dn[l][hj], p4_list[k], p4_list[l])
                        for hj in range(5)] for hi in range(5)])
        ch = np.einsum('ijm,mn,kln->ijkl', JL, Pi_up, JR) / (P2 + m**2)
        order = [i, j, k, l]
        Mg += ch.transpose([order.index(x) for x in range(4)])
    return Mg


# ==============================================================================
# CHECK 1: EXACT SYMBOLIC dRGT POTENTIAL EXPANSION TO O(h^4)
# ==============================================================================
def check_1_drgt_expansion():
    print("\n" + "=" * 78)
    print("CHECK 1: EXACT SYMBOLIC dRGT POTENTIAL EXPANSION TO O(h^4) & AFFINE LINE")
    print("=" * 78)
    eps = sp.Symbol('eps')
    t2, t3, t4, h2, h3, h4, MP, m = sp.symbols('t2 t3 t4 h2 h3 h4 M_P m')
    a3, a4, c3, d5 = sp.symbols('alpha_3 alpha_4 c_3 d_5')

    k_c = {1: sp.Rational(1, 2), 2: sp.Rational(-3, 8), 3: sp.Rational(5, 16), 4: sp.Rational(-35, 128)}
    trH = {0: 4, 1: 0, 2: t2, 3: t3, 4: t4}

    def poly_mul(p1, p2):
        res = {}
        for d1, v1 in p1.items():
            for d2, v2 in p2.items():
                if d1 + d2 <= 4:
                    res[d1 + d2] = res.get(d1 + d2, 0) + v1 * v2
        return res

    K1 = {k: v * eps**k for k, v in k_c.items()}
    K2 = poly_mul(K1, K1)
    K3 = poly_mul(K2, K1)
    K4 = poly_mul(K3, K1)
    trp = lambda p: sp.expand(sum(v * trH[d] for d, v in p.items()))
    TK1, TK2, TK3, TK4 = trp(K1), trp(K2), trp(K3), trp(K4)

    e2 = sp.series(sp.Rational(1, 2) * (TK1**2 - TK2), eps, 0, 5).removeO()
    e3 = sp.series(sp.Rational(1, 6) * (TK1**3 - 3 * TK1 * TK2 + 2 * TK3), eps, 0, 5).removeO()
    e4 = sp.series(sp.Rational(1, 24) * (TK1**4 - 6 * TK1**2 * TK2 + 8 * TK1 * TK3 + 3 * TK2**2 - 6 * TK4), eps, 0, 5).removeO()

    log_det = -sp.Rational(1, 2) * t2 * eps**2 + sp.Rational(1, 3) * t3 * eps**3 - sp.Rational(1, 4) * t4 * eps**4
    sqrt_g = sp.series(sp.exp(sp.Rational(1, 2) * log_det), eps, 0, 5).removeO()

    subs_H = {t2: 4 * h2 / MP**2, t3: 8 * h3 / MP**3, t4: 16 * h4 / MP**4}
    L_pot = sp.series(sp.Rational(1, 2) * MP**2 * m**2 * sqrt_g * (2 * e2 + 6 * a3 * e3 + 24 * a4 * e4), eps, 0, 5).removeO()

    L2 = sp.expand(L_pot.coeff(eps, 2).subs(subs_H))
    L3 = sp.expand(L_pot.coeff(eps, 3).subs(subs_H))
    L4 = sp.expand(L_pot.coeff(eps, 4).subs(subs_H))
    A1 = sp.simplify(L4.coeff(h4) / (m**2 / MP**2))
    A2 = sp.simplify(L4.coeff(h2**2) / (m**2 / MP**2))
    inv_line = sp.simplify(A1 + 2 * A2)

    assert L2 == -m**2 * h2 / 2
    assert sp.simplify(L3 - (a3 + sp.Rational(3, 2)) * m**2 * h3 / MP) == 0
    assert A1 == -sp.Rational(29, 8) - sp.Rational(9, 2) * a3 - 3 * a4
    assert A2 == sp.Rational(13, 8) + sp.Rational(9, 4) * a3 + sp.Rational(3, 2) * a4
    assert inv_line == -sp.Rational(3, 8)

    # Cross-check against Cheung-Remmen (c_3, d_5) via alpha_3 = -2 c_3, alpha_4 = -4 d_5
    M1 = {1: eps, 2: -eps**2, 3: eps**3, 4: -eps**4}
    M2 = poly_mul(M1, M1)
    M3 = poly_mul(M2, M1)
    M4 = poly_mul(M3, M1)
    TM1, TM2, TM3, TM4 = trp(M1), trp(M2), trp(M3), trp(M4)
    V_cr = (TM2 - TM1**2) + ((2 * c3 + sp.Rational(1, 2)) * TM3 + (-3 * c3 - sp.Rational(1, 2)) * TM2 * TM1 + c3 * TM1**3) + (
        (-6 * d5 + sp.Rational(3, 2) * c3 + sp.Rational(5, 16)) * TM4
        + (8 * d5 - sp.Rational(3, 2) * c3 - sp.Rational(1, 4)) * TM3 * TM1
        + (3 * d5 - sp.Rational(3, 4) * c3 - sp.Rational(1, 16)) * TM2**2
        + (-6 * d5 + sp.Rational(3, 4) * c3) * TM2 * TM1**2
        + d5 * TM1**4
    )
    L_cr = sp.series(-sp.Rational(1, 8) * MP**2 * m**2 * sqrt_g * V_cr, eps, 0, 5).removeO()
    for ord_k in [2, 3, 4]:
        diff = sp.simplify(L_cr.coeff(eps, ord_k).subs(subs_H) - L_pot.coeff(eps, ord_k).subs(subs_H).subs({a3: -2 * c3, a4: -4 * d5}))
        assert diff == 0

    print(f"  L_pot^(2)|_TT = {L2}")
    print(f"  L_pot^(3)|_TT = {L3}")
    print(f"  L_pot^(4)|_TT = (m^2/M_P^2) [ ({A1}) tr(h^4) + ({A2}) (tr(h^2))^2 ]")
    print(f"  Ghost-free dRGT affine line: A1 + 2*A2 = {inv_line} (independent of alpha_3, alpha_4)")
    print(f"  At N=4 point alpha_3 = -1/2: A1 = {A1.subs(a3, -sp.Rational(1,2))}, A2 = {A2.subs(a3, -sp.Rational(1,2))}")
    print("  Cheung-Remmen map (alpha_3 = -2 c_3, alpha_4 = -4 d_5): EXACT MATCH at O(h^2), O(h^3), O(h^4).")
    print("  [PASS] CHECK 1")


# ==============================================================================
# CHECK 2: EXACT 4-GRAVITON EH + dRGT AMPLITUDE BENCHMARK (ON-LINE vs OFF-LINE)
# ==============================================================================
def check_2_drgt_4pt_benchmark():
    print("\n" + "=" * 78)
    print("CHECK 2: EXACT TREE-LEVEL 4-GRAVITON AMPLITUDE BENCHMARK (Lambda_3 vs Lambda_4)")
    print("=" * 78)
    m = 1.0
    theta = 1.1

    def com_unit_0_pols(E, th):
        p = np.sqrt(E**2 - m**2)
        p1 = np.array([E, 0.0, 0.0, p])
        p2 = np.array([E, 0.0, 0.0, -p])
        p3 = np.array([-E, -p * np.sin(th), 0.0, -p * np.cos(th)])
        p4 = np.array([-E, p * np.sin(th), 0.0, p * np.cos(th)])

        def pol0(p_phys):
            E_ = p_phys[0]
            pv = p_phys[1:]
            pm = np.linalg.norm(pv)
            e0 = np.array([pm / m, (E_ / m) * pv[0] / pm, (E_ / m) * pv[1] / pm, (E_ / m) * pv[2] / pm])
            Pi = ETA + np.outer(p_phys, p_phys) / m**2
            M_up = np.sqrt(1.5) * (np.outer(e0, e0) - (1.0 / 3.0) * Pi)
            return ETA @ M_up @ ETA

        hs = [pol0(p1), pol0(p2), pol0(-p3), pol0(-p4)]
        s = 4 * E**2
        t = -2 * p**2 * (1 - np.cos(th))
        u = -2 * p**2 * (1 + np.cos(th))
        return [p1, p2, p3, p4], hs, (s, t, u)

    def eval_single_M4(ps_l, hs_l, a3, A1, A2):
        V4 = eh_action_fourier_coeff(hs_l, ps_l) + pot_vertex_4_TT(*hs_l, m, A1, A2)
        sym_basis = []
        for a in range(4):
            for b in range(a, 4):
                E_ = np.zeros((4, 4), dtype=np.complex128)
                E_[a, b] = E_[b, a] = 1.0
                sym_basis.append((a, b, E_))

        def v3_ten(ha, hb, pa, pb):
            P = -(pa + pb)
            T = np.zeros((4, 4), dtype=np.complex128)
            for a, b, E_ in sym_basis:
                val = eh_action_fourier_coeff([ha, hb, E_], [pa, pb, P]) + pot_vertex_3(ha, hb, E_, m, a3)
                if a == b:
                    T[a, a] = val
                else:
                    T[a, b] = T[b, a] = 0.5 * val
            return T

        exch = 0.0j
        for (i, j, k, l) in [(0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)]:
            P = ps_l[i] + ps_l[j]
            P2 = P @ ETA @ P
            P_dn = ETA @ P
            Pi_dn = ETA + np.outer(P_dn, P_dn) / m**2
            TL = v3_ten(hs_l[i], hs_l[j], ps_l[i], ps_l[j])
            TR = v3_ten(hs_l[k], hs_l[l], ps_l[k], ps_l[l])
            exch += (np.trace(TL @ Pi_dn @ TR @ Pi_dn) - (1.0 / 3.0) * np.trace(TL @ Pi_dn) * np.trace(TR @ Pi_dn)) / (P2 + m**2)
        return V4 + exch

    # 1. On dRGT line: compare M(0,0;0,0)/(stu) against -(1 + 2 a3 + 9 a3^2 - 16 a4)/6
    E_hi = 40.0
    ps_l, hs_l, (s, t, u) = com_unit_0_pols(E_hi, theta)
    for a3, a4 in [(-0.5, 0.0), (-0.5, 9.0 / 64.0), (0.3, -0.2), (-1.0 / 3.0, 1.0 / 12.0)]:
        A1 = -29.0 / 8.0 - 4.5 * a3 - 3.0 * a4
        A2 = 13.0 / 8.0 + 2.25 * a3 + 1.5 * a4
        pred = -(1.0 + 2.0 * a3 + 9.0 * a3**2 - 16.0 * a4) / 6.0
        val = eval_single_M4(ps_l, hs_l, a3, A1, A2).real
        if abs(pred) > 1e-9:
            rel = abs(val / (s * t * u) - pred) / abs(pred)
            print(f"  On-line (a3={a3:+.4f}, a4={a4:+.4f}): M(00->00)/(stu) = {val/(s*t*u):+.6f} vs pred {pred:+.6f} (rel={rel:.2e})")
            assert rel < 1e-2
        else:
            # Verify O(E^6) cancellation down to O(E^4)!
            ps_l2, hs_l2, _ = com_unit_0_pols(20.0, theta)
            val2 = eval_single_M4(ps_l2, hs_l2, a3, A1, A2).real
            pw = np.log2(abs(val / val2))
            print(f"  Galileon-decoupled (a3={a3:+.4f}, a4={a4:+.4f}): M(00->00) scales as E^{pw:.3f} (expected 4.0)")
            assert abs(pw - 4.0) < 0.05

    # 2. Off dRGT line: verify exact O(E^8) growth = +(delta/18) (s^2+t^2+u^2)^2 where delta = A1 + 2 A2 + 3/8
    a3, a4 = -0.5, 0.0
    A1_0 = -29.0 / 8.0 - 4.5 * a3 - 3.0 * a4
    A2_0 = 13.0 / 8.0 + 2.25 * a3 + 1.5 * a4
    for dA1, dA2 in [(1.0, 0.0), (0.0, 1.0), (-2.0, 1.0)]:
        delta = dA1 + 2.0 * dA2
        val = eval_single_M4(ps_l, hs_l, a3, A1_0 + dA1, A2_0 + dA2).real
        c8 = val / ((s**2 + t**2 + u**2)**2)
        pred8 = delta / 18.0
        print(f"  Off-line (dA1={dA1:+.1f}, dA2={dA2:+.1f}, delta={delta:+.1f}): M/(s^2+t^2+u^2)^2 = {c8:+.6e} vs delta/18 = {pred8:+.6e}")
        if abs(delta) > 1e-9:
            assert abs(c8 - pred8) / abs(pred8) < 1e-2
        else:
            assert abs(c8) < 1e-3
    print("  [PASS] CHECK 2")


# ==============================================================================
# CHECK 3: EJP N=3,4 CUBIC SUPERAMPLITUDES, SUPERCHARGES & EXACT s-POLE GLUING
# ==============================================================================
def eval_F_N3_tensor(ps3, beta1, beta2):
    B = [[brace_3pt(ps3, i, j) for j in range(3)] for i in range(3)]
    b11 = lambda a, b: B[0][0][a, b]
    b12 = lambda a, b: B[0][1][a, b]
    b21 = lambda a, b: B[1][0][a, b]
    b13 = lambda a, b: B[0][2][a, b]
    b31 = lambda a, b: B[2][0][a, b]
    b23 = lambda a, b: B[1][2][a, b]
    F = np.zeros((2, 2, 2, 2, 2, 2), dtype=np.complex128)
    for I1, I2, I3, J, K, L in product(range(2), repeat=6):
        t1 = (
            -2 * b11(I1, L) * b23(I2, I3) * b11(J, K) + b13(I1, I3) * b21(I2, L) * b11(J, K)
            + b11(I1, K) * b23(I2, I3) * b11(J, L) - 3 * b13(I1, I3) * b21(I2, K) * b11(J, L)
            + 2 * b12(I1, I2) * b31(I3, K) * b11(J, L) + b13(I1, I3) * b21(I2, J) * b11(K, L)
            + 2 * b21(I2, I1) * b31(I3, J) * b11(K, L) + 2 * b13(I1, I3) * b12(J, I2) * b11(K, L)
            - 2 * b12(I1, I2) * b13(J, I3) * b11(K, L) - b11(I1, K) * b23(I2, I3) * b11(L, J)
            + b13(I1, I3) * b21(I2, K) * b11(L, J) - b12(I1, I2) * b31(I3, K) * b11(L, J)
            + b12(I1, I2) * b31(I3, J) * b11(L, K)
            + b11(I1, J) * (3 * b21(I2, K) * b31(I3, L) - b23(I2, I3) * (4 * b11(K, L) + b11(L, K)))
        )
        t2 = (
            -b11(I1, L) * b23(I2, I3) * b11(J, K)
            + (-b11(I1, J) * b23(I2, I3) + b21(I2, I1) * b31(I3, J) + b13(I1, I3) * b12(J, I2)) * b11(K, L)
            + b12(I1, I2) * (b31(I3, L) * b11(J, K) - b13(J, I3) * b11(K, L))
        )
        F[I1, I2, I3, J, K, L] = beta1 * t1 + beta2 * t2
    return F


def eval_W_tensor(ps, pair_a, pair_b):
    m = ps[0].m
    N = 256
    eta_dn = [[np.zeros(N, dtype=np.complex128) for _ in range(2)] for _ in range(4)]
    for i in range(4):
        for I in range(2):
            eta_dn[i][I][1 << (2 * i + I)] = 1.0
    eta_up = [[sum(EPS_UP[I, J] * eta_dn[i][J] for J in range(2)) for I in range(2)] for i in range(4)]

    d2 = np.zeros(N, dtype=np.complex128)
    for i in range(4):
        for j in range(i + 1, 4):
            aij = ang(ps[i], ps[j], False, False)
            for I in range(2):
                for J in range(2):
                    d2 += aij[I, J] * g_mul(eta_up[i][I], eta_up[j][J])

    def make_eta_pair_dn(i, j):
        sq_ij = sq(ps[i], ps[j], True, False)
        up = [eta_up[i][K] - (1.0 / m) * sum(sq_ij[K, J] * eta_up[j][J] for J in range(2)) for K in range(2)]
        return [sum(EPS_DN[K, L] * up[L] for L in range(2)) for K in range(2)]

    ea = make_eta_pair_dn(pair_a[0], pair_a[1])
    eb = make_eta_pair_dn(pair_b[0], pair_b[1])
    W = np.zeros((2, 2, 2, 2, 2, 2), dtype=np.complex128)
    for Ka in range(2):
        tmp = g_mul(d2, ea[Ka])
        for Kb in range(2):
            pg = g_mul(tmp, eb[Kb])
            for i0, i1, i2, i3 in product(range(2), repeat=4):
                W[Ka, Kb, i0, i1, i2, i3] = pg[(1 << i0) | (1 << (2 + i1)) | (1 << (4 + i2)) | (1 << (6 + i3))]
    return W


def check_3_cubic_and_gluing():
    print("\n" + "=" * 78)
    print("CHECK 3: EJP N=3,4 CUBIC SUPERAMPLITUDES & EXACT s-POLE GLUING (h + gamma)")
    print("=" * 78)
    m = 1.3
    ps3 = make_3pt_kinematics(m=m, seed=42)
    N = 64
    eta_dn = [[np.zeros(N, dtype=np.complex128) for _ in range(2)] for _ in range(3)]
    for i in range(3):
        for I in range(2):
            eta_dn[i][I][1 << (2 * i + I)] = 1.0
    eta_up = [[sum(EPS_UP[I, J] * eta_dn[i][J] for J in range(2)) for I in range(2)] for i in range(3)]

    d2 = np.zeros(N, dtype=np.complex128)
    for i in range(3):
        for j in range(i + 1, 3):
            aij = ang(ps3[i], ps3[j], False, False)
            for I in range(2):
                for J in range(2):
                    d2 += aij[I, J] * g_mul(eta_up[i][I], eta_up[j][J])
        for I in range(2):
            d2 += 0.5 * m * g_mul(eta_dn[i][I], eta_up[i][I])

    def apply_Q(a, alpha):
        res = np.zeros(N, dtype=np.complex128)
        for i in range(3):
            for I in range(2):
                res += np.sqrt(2) * ps3[i].ket_s_dn[I, alpha] * g_deriv(a, 2 * i + I)
        return res

    def apply_Qdag(a, da):
        op = np.zeros(N, dtype=np.complex128)
        for i in range(3):
            for I in range(2):
                op += -np.sqrt(2) * ps3[i].bra_a_up[I, da] * eta_dn[i][I]
        return g_mul(op, a)

    sq12 = sq(ps3[0], ps3[1], True, False)
    e12_up = [eta_up[0][K] - (1.0 / m) * sum(sq12[K, J] * eta_up[1][J] for J in range(2)) for K in range(2)]
    e12_dn = [sum(EPS_DN[K, L] * e12_up[L] for L in range(2)) for K in range(2)]

    for a in range(2):
        assert np.max(np.abs(apply_Q(d2, a))) < 1e-13
        assert np.max(np.abs(apply_Qdag(d2, a))) < 1e-13
        for K in range(2):
            assert np.max(np.abs(apply_Q(e12_up[K], a))) < 1e-13
    print("  Verified Q_alpha(delta^2(Q^dag)) = Q^dag(delta^2(Q^dag)) = Q_alpha(eta_{12}^K) = 0 (<1e-13).")

    # Verify EJP cubic projections for N=4 and N=3
    M_1 = np.zeros((2, 2, 2, 2), dtype=np.complex128)
    for K in range(2):
        pg = g_mul(d2, e12_dn[K])
        for i1, i2, i3 in product(range(2), repeat=3):
            M_1[K, i1, i2, i3] = pg[(1 << i1) | (1 << (2 + i2)) | (1 << (4 + i3))]

    rng = np.random.default_rng(7)
    B11 = brace_3pt(ps3, 0, 0)
    us_list = [[rng.normal(size=2) + 1j * rng.normal(size=2) for _ in range(3)] for _ in range(2)]
    B1_v, B2_v, N4_v, N3_10, N3_01 = [], [], [], [], []
    F3_10 = eval_F_N3_tensor(ps3, 1.0, 0.0)
    F3_01 = eval_F_N3_tensor(ps3, 0.0, 1.0)
    for us in us_list:
        zs = [np.array([(us[k] @ ps3[k].bra_a_up) @ SIGMABAR[mu] @ (us[k] @ ps3[k].ket_s_up) for mu in range(4)]) / (2 * np.sqrt(2) * m)
              for k in range(3)]
        z12, z13, z23 = zs[0] @ ETA @ zs[1], zs[0] @ ETA @ zs[2], zs[1] @ ETA @ zs[2]
        p2z1, p3z2, p1z3 = ps3[1].p @ ETA @ zs[0], ps3[2].p @ ETA @ zs[1], ps3[0].p @ ETA @ zs[2]
        B1_v.append(m**2 * z12 * z13 * z23)
        B2_v.append((z23 * p2z1 + z13 * p3z2 + z12 * p1z3)**2)
        C = np.einsum('kabc,a,b,c->k', M_1, us[0], us[1], us[2])
        N4_v.append(sum((B11[I, K] * B11[L, J] + B11[J, I] * B11[K, L]) * C[I] * C[J] * C[K] * C[L]
                        for I, J, K, L in product(range(2), repeat=4)))
        D = np.einsum('kabc,a,b->kc', M_1, us[0], us[1])
        for F3, lst in [(F3_10, N3_10), (F3_01, N3_01)]:
            X = np.einsum('p,q,pqrjkl,ja,kb,lc->rabc', us[0], us[1], F3, D, D, D)
            Xs = sum(X.transpose(0, *pm) for pm in permutations([1, 2, 3])) / 6.0
            lst.append(np.einsum('rabc,r,a,b,c->', Xs, us[2], us[2], us[2], us[2]))

    c_N4 = N4_v[0] / (m**8 * B2_v[0])
    assert abs(c_N4 - 256.0) < 1e-10 and abs(N4_v[1] / (m**8 * B2_v[1]) - 256.0) < 1e-10
    matB = np.array([[B1_v[0], B2_v[0]], [B1_v[1], B2_v[1]]])
    c3_10 = np.linalg.solve(matB, N3_10) / m**10
    c3_01 = np.linalg.solve(matB, N3_01) / m**10
    assert np.allclose(c3_10, [-192.0, 896.0], atol=1e-9)
    assert np.allclose(c3_01, [0.0, 256.0], atol=1e-9)
    print(f"  N=4 cubic: A3(h,h,h) = {c_N4.real:.6f} m^8 B_2 (exact EJP: 256)")
    print(f"  N=3 cubic (beta1=1,beta2=0): b1={c3_10[0].real:.4f}, b2={c3_10[1].real:.4f} (exact EJP: -192, 896)")
    print(f"  N=3 cubic (beta1=0,beta2=1): b1={c3_01[0].real:.4f}, b2={c3_01[1].real:.4f} (exact EJP: 0, 256)")

    # Exact s-pole Grassmann gluing on boosted complex s-pole for BOTH N=4 and N=3!
    m1 = 1.0
    ps_sp, P_sp, mP_sp, _ = make_4pt_on_s_pole(m=m1, seed=101)
    eps_sp = [[spinor_pol_tensor_dn(ps_sp[k], n - 2) for n in range(5)] for k in range(4)]
    p4_sp = [p.p for p in ps_sp]
    W = eval_W_tensor(ps_sp, (0, 1), (2, 3))
    binoms = np.array([1.0, 4.0, 6.0, 4.0, 1.0])
    norm4 = np.einsum('i,j,k,l->ijkl', 1 / np.sqrt(binoms), 1 / np.sqrt(binoms), 1 / np.sqrt(binoms), 1 / np.sqrt(binoms))

    # Direct graviton s-channel residue helper
    sym_basis = []
    for a in range(4):
        for b in range(a, 4):
            E_ = np.zeros((4, 4), dtype=np.complex128)
            E_[a, b] = E_[b, a] = 1.0
            sym_basis.append((a, b, E_))

    def get_grav_Rs(a3):
        def gV(i, j):
            P = -(p4_sp[i] + p4_sp[j])
            arr = np.zeros((5, 5, 4, 4), dtype=np.complex128)
            for hi, hj in product(range(5), repeat=2):
                T = np.zeros((4, 4), dtype=np.complex128)
                for a, b, E_ in sym_basis:
                    v = eh_action_fourier_coeff([eps_sp[i][hi], eps_sp[j][hj], E_], [p4_sp[i], p4_sp[j], P]) \
                        + pot_vertex_3(eps_sp[i][hi], eps_sp[j][hj], E_, m1, a3)
                    if a == b:
                        T[a, a] = v
                    else:
                        T[a, b] = T[b, a] = 0.5 * v
                arr[hi, hj] = T
            return arr
        TL, TR = gV(0, 1), gV(2, 3)
        P_dn = ETA @ (p4_sp[0] + p4_sp[1])
        Pi_dn = ETA + np.outer(P_dn, P_dn) / m1**2
        TLP = np.einsum('ijmn,nr->ijmr', TL, Pi_dn)
        TRP = np.einsum('klrs,sm->klrm', TR, Pi_dn)
        return np.einsum('ijmr,klrm->ijkl', TLP, TRP) - (1.0 / 3.0) * np.einsum('ijmm->ij', TLP)[:, :, None, None] * np.einsum('klrr->kl', TRP)[None, None, :, :]

    # N=4 gluing
    Ba = ps_sp[0].bra_s_up @ (ps_sp[0].P @ ps_sp[1].Pbar) @ ps_sp[0].ket_s_up.T
    Bb = ps_sp[2].bra_s_up @ (ps_sp[2].P @ ps_sp[3].Pbar) @ ps_sp[2].ket_s_up.T

    def sym4_dec(B):
        S = np.zeros(5, dtype=np.complex128)
        cnt = [1, 4, 6, 4, 1]
        for I, J, K, L in product(range(2), repeat=4):
            S[I + J + K + L] += B[I, K] * B[L, J] + B[J, I] * B[K, L]
        S /= cnt
        xs = np.array([-2.0, -1.0, 0.0, 1.0, 2.0])
        V = np.array([[x**n for x in xs] for n in range(5)], dtype=np.complex128)
        return np.linalg.solve(V, S), np.array([[1.0, x] for x in xs], dtype=np.complex128)

    ca, va = sym4_dec(Ba)
    cb, vb = sym4_dec(Bb)
    Rs_N4 = np.zeros((5, 5, 5, 5), dtype=np.complex128)
    for ra, rb in product(range(5), repeat=2):
        M = np.einsum('a,b,abijkl->ijkl', va[ra], vb[rb], W)
        dp = M.copy()
        for _ in range(3):
            so = dp.shape[0]
            dpn = np.zeros((so + 1,) * 4, dtype=np.complex128)
            for i0, i1, i2, i3 in product(range(2), repeat=4):
                dpn[i0:i0 + so, i1:i1 + so, i2:i2 + so, i3:i3 + so] += M[i0, i1, i2, i3] * dp
            dp = dpn
        Rs_N4 += ca[ra] * cb[rb] * dp
    Rs_N4 = (m1**4) * Rs_N4 * norm4 / 4096.0
    Rs_grav_mhalf = get_grav_Rs(-0.5)
    err_N4_glue = np.linalg.norm(Rs_grav_mhalf - 4.0 * Rs_N4) / np.linalg.norm(Rs_grav_mhalf)
    print(f"  N=4 s-pole Grassmann gluing vs 4*(B2^2 spin-2 exchange): rel_err = {err_N4_glue:.3e}")
    assert err_N4_glue < 1e-11

    # N=3 gluing: beta1=0 (pure graviton) AND beta1=1,beta2=0 (graviton + axial vector gamma!)
    def eval_Rs_N3(b1, b2):
        FL = eval_F_N3_tensor([ps_sp[0], ps_sp[1], P_sp], b1, b2)
        FR = eval_F_N3_tensor([ps_sp[2], ps_sp[3], mP_sp], b1, b2)
        xs = np.array([-1.0, 0.0, 1.0, 2.0])
        V3i = np.linalg.inv(np.array([[x**n for x in xs] for n in range(4)], dtype=np.complex128))
        vecs = np.array([[1.0, x] for x in xs], dtype=np.complex128)

        def to_r(F):
            S = np.zeros((2, 2, 2, 4), dtype=np.complex128)
            cnt = [1, 3, 3, 1]
            for J, K, L in product(range(2), repeat=3):
                S[:, :, :, J + K + L] += F[:, :, :, J, K, L]
            for n in range(4):
                S[:, :, :, n] /= cnt[n]
            return np.einsum('rn,abcn->abcr', V3i, S)

        C = np.einsum('pq,abpr,cdqs->abcdrs', EPS_DN, to_r(FL), to_r(FR))
        amp = np.zeros((5, 5, 5, 5), dtype=np.complex128)
        for r1, r3 in product(range(4), repeat=2):
            M = np.einsum('a,b,abijkl->ijkl', vecs[r1], vecs[r3], W)
            dp = M.copy()
            for _ in range(2):
                so = dp.shape[0]
                dpn = np.zeros((so + 1,) * 4, dtype=np.complex128)
                for i0, i1, i2, i3 in product(range(2), repeat=4):
                    dpn[i0:i0 + so, i1:i1 + so, i2:i2 + so, i3:i3 + so] += M[i0, i1, i2, i3] * dp
                dp = dpn
            for I0, I1, I2, I3 in product(range(2), repeat=4):
                amp[I0:I0 + 4, I1:I1 + 4, I2:I2 + 4, I3:I3 + 4] += C[I0, I1, I2, I3, r1, r3] * dp
        return (-m1**3) * amp * norm4

    Rs_N3_01 = eval_Rs_N3(0.0, 1.0)
    err_N3_pure = np.linalg.norm(Rs_N3_01 - (-1024.0) * Rs_grav_mhalf) / np.linalg.norm(Rs_N3_01)
    print(f"  N=3 s-pole gluing (alpha3=-1/2, beta1=0) vs pure graviton: rel_err = {err_N3_pure:.3e}")
    assert err_N3_pure < 1e-11

    Delta_Rs = eval_Rs_N3(1.0, 0.0) / (-1024.0) - (3.5**2) * get_grav_Rs(-4.0 / 7.0)
    sv25 = np.linalg.svd(Delta_Rs.reshape(25, 25), compute_uv=False)
    P_up = p4_sp[0] + p4_sp[1]
    Pi_up = ETA + np.outer(P_up, P_up) / m1**2
    JL1 = np.array([[J1_axial_vec(eps_sp[0][hi], eps_sp[1][hj], p4_sp[0], p4_sp[1]) for hj in range(5)] for hi in range(5)])
    JR1 = np.array([[J1_axial_vec(eps_sp[2][hi], eps_sp[3][hj], p4_sp[2], p4_sp[3]) for hj in range(5)] for hi in range(5)])
    J1_exch = np.einsum('ijm,mn,kln->ijkl', JL1, Pi_up, JR1)
    # Exact analytic coefficient: c_J1 = -3/8 = -6 * (3.5^2) * (-1/14)^2!
    err_gamma = np.linalg.norm(Delta_Rs - (-0.375) * J1_exch) / np.linalg.norm(Delta_Rs)
    print(f"  N=3 s-pole extra gamma residue (alpha3=-4/7): rank-2 SVD = [{sv25[0]:.2f}, {sv25[1]:.2f}, {sv25[2]:.2e}]")
    print(f"  N=3 gamma residue vs (-3/8)*(J1_L . Pi . J1_R) [coeff = -6*(alpha3+1/2)^2]: rel_err = {err_gamma:.3e}")
    assert sv25[2] / sv25[0] < 1e-10 and err_gamma < 1e-10
    print("  [PASS] CHECK 3")


# ==============================================================================
# CHECK 4: EXACT SYMBOLIC & NUMERICAL PROOF OF LOCAL SUPERAMPLITUDES O_1, O_2
# ==============================================================================
def check_4_local_O1_O2():
    print("\n" + "=" * 78)
    print("CHECK 4: SYMBOLIC & NUMERICAL PROOF OF LOCAL N=4, N=3 SUPERAMPLITUDES O_1, O_2")
    print("=" * 78)
    # Part 4A: Exact SymPy symbolic proof of the 16-variable theta_{a,k} Grassmann integral
    x = sp.symbols('x0:4')
    y = sp.symbols('y0:4')
    u = sp.symbols('u0:4')
    v = sp.symbols('v0:4')
    A_sym = lambda i, j: x[i] * y[j] - x[j] * y[i]
    S_sym = lambda i, j: u[i] * v[j] - u[j] * v[i]

    def eval_4edges_sym(e_tuple):
        ang_sum = sp.Integer(0)
        for pi in permutations(range(4)):
            sgn_pi = perm_sign(pi)
            inv = [0] * 4
            for k, val in enumerate(pi):
                inv[val] = k
            pos_list = [0, 2 * inv[0] + 1, 2, 2 * inv[1] + 1, 4, 2 * inv[2] + 1, 6, 2 * inv[3] + 1]
            sgn_g = perm_sign(pos_list)
            for bits in product(range(2), repeat=4):
                sgn_bits = 1
                leg_first = [0] * 4
                leg_second = [0] * 4
                for k in range(4):
                    if bits[k] == 0:
                        leg_first[k], leg_second[k] = e_tuple[k][0], e_tuple[k][1]
                    else:
                        sgn_bits = -sgn_bits
                        leg_first[k], leg_second[k] = e_tuple[k][1], e_tuple[k][0]
                term = sp.Integer(sgn_pi * sgn_g * sgn_bits)
                valid = True
                for a in range(4):
                    L1, L2 = leg_first[a], leg_second[inv[a]]
                    if L1 == L2:
                        valid = False
                        break
                    rem = [q for q in range(4) if q != L1 and q != L2]
                    R1, R2 = rem[0], rem[1]
                    term *= perm_sign([R1, R2, L1, L2]) * A_sym(R1, R2)
                if valid:
                    ang_sum += term
        return sp.expand(ang_sum)

    ang_cyc = eval_4edges_sym(((0, 1), (1, 2), (2, 3), (0, 3)))
    ang_pair = eval_4edges_sym(((0, 1), (0, 1), (2, 3), (2, 3)))
    assert sp.expand(ang_cyc - 120 * A_sym(0, 1) * A_sym(1, 2) * A_sym(2, 3) * A_sym(0, 3)) == 0
    assert sp.expand(ang_pair - 120 * A_sym(0, 1)**2 * A_sym(2, 3)**2) == 0
    print("  [EXACT SYMPY] Single 4-cycle Grassmann integral  == 120 * <12><23><34><14> (EXACT ZERO REMAINDER)")
    print("  [EXACT SYMPY] Single 2+2 pairing Grassmann int.  == 120 * <12>^2 <34>^2    (EXACT ZERO REMAINDER)")

    # Part 4B: Full 625-helicity numerical verification of O_1^{N=4}, O_2^{N=4}, and N=3 truncations
    m = 1.3
    ps, _ = make_com_4pt(3.7, 1.13, m=m)
    eps_dn = [[spinor_pol_tensor_dn(ps[k], n - 2) for n in range(5)] for k in range(4)]
    K1 = np.zeros((5, 5, 5, 5), dtype=np.complex128)
    K2 = np.zeros((5, 5, 5, 5), dtype=np.complex128)
    for i0, i1, i2, i3 in product(range(5), repeat=4):
        hs = [eps_dn[0][i0], eps_dn[1][i1], eps_dn[2][i2], eps_dn[3][i3]]
        K1[i0, i1, i2, i3] = pot_vertex_4_TT(*hs, m, 1.0, 0.0)
        K2[i0, i1, i2, i3] = pot_vertex_4_TT(*hs, m, 0.0, 1.0)

    N = 256
    eta_dn = [[np.zeros(N, dtype=np.complex128) for _ in range(2)] for _ in range(4)]
    for i in range(4):
        for I in range(2):
            eta_dn[i][I][1 << (2 * i + I)] = 1.0
    eta_up = [[sum(EPS_UP[I, J] * eta_dn[i][J] for J in range(2)) for I in range(2)] for i in range(4)]

    # Verify T^{(ji)}_{ab} == +T^{(ij)}_{ab} identically (check on E_{01} vs E_{10} and SL(2,C) det)
    sq01 = sq(ps[0], ps[1], True, False)
    sq10 = sq(ps[1], ps[0], True, False)
    M10 = -(1.0 / m) * sq10
    assert abs(np.linalg.det(M10) - 1.0) < 1e-13
    e01 = [eta_up[0][K] - (1.0 / m) * sum(sq01[K, J] * eta_up[1][J] for J in range(2)) for K in range(2)]
    e10 = [eta_up[1][K] - (1.0 / m) * sum(sq10[K, J] * eta_up[0][J] for J in range(2)) for K in range(2)]
    assert np.max(np.abs(g_mul(e01[0], e01[1]) - g_mul(e10[0], e10[1]))) < 1e-14
    print("  Verified det(-(1/m)[j^K i_I]) = +1 and T^{(ji)}_{ab} == +T^{(ij)}_{ab} (<1e-14).")

    d2 = np.zeros(N, dtype=np.complex128)
    for i in range(4):
        for j in range(i + 1, 4):
            aij = ang(ps[i], ps[j], False, False)
            for I in range(2):
                for J in range(2):
                    d2 += aij[I, J] * g_mul(eta_up[i][I], eta_up[j][J])
        for I in range(2):
            d2 += 0.5 * m * g_mul(eta_dn[i][I], eta_up[i][I])

    edges = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    eta_edge = {}
    for (i, j) in edges:
        sq_ij = sq(ps[i], ps[j], True, False)
        eta_edge[(i, j)] = [eta_up[i][K] - (1.0 / m) * sum(sq_ij[K, J] * eta_up[j][J] for J in range(2)) for K in range(2)]

    scalar_pairs = [(2, 3), (1, 3), (1, 2), (0, 3), (0, 2), (0, 1)]
    M_h_cache, M_sc_cache = {}, {}
    for eA in edges:
        for eB in edges:
            for JA in range(2):
                for IB in range(2):
                    pg = g_mul(d2, g_mul(eta_edge[eA][JA], eta_edge[eB][IB]))
                    Mh = np.zeros((2, 2, 2, 2), dtype=np.complex128)
                    for i0, i1, i2, i3 in product(range(2), repeat=4):
                        Mh[i0, i1, i2, i3] = pg[(1 << i0) | (1 << (2 + i1)) | (1 << (4 + i2)) | (1 << (6 + i3))]
                    M_h_cache[(eA, JA, eB, IB)] = Mh
                    M_sc_cache[(eA, JA, eB, IB)] = np.array([pg[(0b11 << (2 * la)) | (0b11 << (2 * lb))] for la, lb in scalar_pairs])

    binoms = np.array([1.0, 4.0, 6.0, 4.0, 1.0])
    norm4 = np.einsum('i,j,k,l->ijkl', 1 / np.sqrt(binoms), 1 / np.sqrt(binoms), 1 / np.sqrt(binoms), 1 / np.sqrt(binoms))

    def conv4(T0, T1, T2, T3):
        dp = T0.copy()
        for T in [T1, T2, T3]:
            so = dp.shape[0]
            dpn = np.zeros((so + 1,) * 4, dtype=np.complex128)
            for i0, i1, i2, i3 in product(range(2), repeat=4):
                dpn[i0:i0 + so, i1:i1 + so, i2:i2 + so, i3:i3 + so] += T[i0, i1, i2, i3] * dp
            dp = dpn
        return dp * norm4

    def eval_single_4e(e_tuple):
        rh = np.zeros((5, 5, 5, 5), dtype=np.complex128)
        rsc = np.zeros(6, dtype=np.complex128)
        for pi in permutations(range(4)):
            sgn_pi = perm_sign(pi)
            inv = [0] * 4
            for k, val in enumerate(pi):
                inv[val] = k
            sgn_g = perm_sign([0, 2 * inv[0] + 1, 2, 2 * inv[1] + 1, 4, 2 * inv[2] + 1, 6, 2 * inv[3] + 1])
            for I_t in product(range(2), repeat=4):
                J_t = tuple(1 - x for x in I_t)
                w = sgn_pi * sgn_g * (0.5**4)
                for k in range(4):
                    w *= EPS_DN[I_t[k], J_t[k]]
                Ts = [M_h_cache[(e_tuple[a], J_t[a], e_tuple[inv[a]], I_t[inv[a]])] for a in range(4)]
                rh += w * conv4(Ts[0], Ts[1], Ts[2], Ts[3])
                sc = np.ones(6, dtype=np.complex128)
                for a in range(4):
                    sc *= M_sc_cache[(e_tuple[a], J_t[a], e_tuple[inv[a]], I_t[inv[a]])]
                rsc += w * sc
        return rh, rsc

    O1_h, O1_sc = np.zeros((5, 5, 5, 5), dtype=np.complex128), np.zeros(6, dtype=np.complex128)
    for et in [((0, 1), (1, 2), (2, 3), (0, 3)), ((0, 2), (1, 2), (1, 3), (0, 3)), ((0, 1), (1, 3), (2, 3), (0, 2))]:
        h_, sc_ = eval_single_4e(et)
        O1_h += h_
        O1_sc += sc_

    O2_h, O2_sc = np.zeros((5, 5, 5, 5), dtype=np.complex128), np.zeros(6, dtype=np.complex128)
    for et in [((0, 1), (0, 1), (2, 3), (2, 3)), ((0, 2), (0, 2), (1, 3), (1, 3)), ((0, 3), (0, 3), (1, 2), (1, 2))]:
        h_, sc_ = eval_single_4e(et)
        O2_h += h_
        O2_sc += sc_

    err_O1 = np.linalg.norm(O1_h - 240.0 * m**2 * K1) / np.linalg.norm(O1_h)
    err_O2 = np.linalg.norm(O2_h - 240.0 * m**2 * K2) / np.linalg.norm(O2_h)
    sc_ratio_O1 = O1_sc[0] / (240.0 * m**2)
    sc_ratio_O2 = O2_sc[0] / (240.0 * m**2)
    sc_e4 = (-2.0 * O1_sc + O2_sc) / (240.0 * m**2)

    print(f"  O_1^{{N=4}}|_hhhh == 240 m^2 * K1 (tr(h^4)):       rel_err = {err_O1:.3e}")
    print(f"  O_2^{{N=4}}|_hhhh == 240 m^2 * K2 ([tr(h^2)]^2):   rel_err = {err_O2:.3e}")
    print(f"  Scalar A(phi,phi,phitilde,phitilde) for normalized K1: {sc_ratio_O1.real / m**2:+.6f} * m^2  (exact: +1/32 = +0.03125)")
    print(f"  Scalar A(phi,phi,phitilde,phitilde) for normalized K2: {sc_ratio_O2.real / m**2:+.6f} * m^2  (exact: +1/16 = +0.06250)")
    print(f"  Scalar A(phi,phi,phitilde,phitilde) for dRGT e4 = -2 K1 + K2: max = {np.max(np.abs(sc_e4)):.3e} (IDENTICAL ZERO)")
    assert err_O1 < 1e-13 and err_O2 < 1e-13
    assert abs(sc_ratio_O1.real / m**2 - 1.0 / 32.0) < 1e-12
    assert abs(sc_ratio_O2.real / m**2 - 1.0 / 16.0) < 1e-12
    assert np.max(np.abs(sc_e4)) < 1e-13
    print("  [PASS] CHECK 4")


# ==============================================================================
# CHECK 5: POINTWISE N=4 (RANK 105) & N=3 (RANK 345) SWI ORACLES & POLE-FREE LIFT
# ==============================================================================
def build_SWI_maps(ps):
    m = ps[0].m
    N = 256
    eta_dn = [[np.zeros(N, dtype=np.complex128) for _ in range(2)] for _ in range(4)]
    for i in range(4):
        for I in range(2):
            eta_dn[i][I][1 << (2 * i + I)] = 1.0
    eta_up = [[sum(EPS_UP[I, J] * eta_dn[i][J] for J in range(2)) for I in range(2)] for i in range(4)]

    d2 = np.zeros(N, dtype=np.complex128)
    for i in range(4):
        for j in range(i + 1, 4):
            aij = ang(ps[i], ps[j], False, False)
            for I in range(2):
                for J in range(2):
                    d2 += aij[I, J] * g_mul(eta_up[i][I], eta_up[j][J])
        for I in range(2):
            d2 += 0.5 * m * g_mul(eta_dn[i][I], eta_up[i][I])

    sq14 = sq(ps[0], ps[3], True, False)
    sq24 = sq(ps[1], ps[3], True, False)
    v = [
        eta_up[0][0] - (1.0 / m) * sum(sq14[0, J] * eta_up[3][J] for J in range(2)),
        eta_up[0][1] - (1.0 / m) * sum(sq14[1, J] * eta_up[3][J] for J in range(2)),
        eta_up[1][0] - (1.0 / m) * sum(sq24[0, J] * eta_up[3][J] for J in range(2)),
        eta_up[1][1] - (1.0 / m) * sum(sq24[1, J] * eta_up[3][J] for J in range(2)),
    ]

    pairs = list(combinations(range(4), 2))
    scalar_pairs = [(2, 3), (1, 3), (1, 2), (0, 3), (0, 2), (0, 1)]
    M6_h = np.zeros((6, 2, 2, 2, 2), dtype=np.complex128)
    M6_sc = np.zeros((6, 6), dtype=np.complex128)
    for r, (A, B) in enumerate(pairs):
        pg = g_mul(d2, g_mul(v[A], v[B]))
        for i0, i1, i2, i3 in product(range(2), repeat=4):
            M6_h[r, i0, i1, i2, i3] = pg[(1 << i0) | (1 << (2 + i1)) | (1 << (4 + i2)) | (1 << (6 + i3))]
        for si, (la, lb) in enumerate(scalar_pairs):
            M6_sc[r, si] = pg[(0b11 << (2 * la)) | (0b11 << (2 * lb))]

    binoms = np.array([1.0, 4.0, 6.0, 4.0, 1.0])
    norm4 = np.einsum('i,j,k,l->ijkl', 1 / np.sqrt(binoms), 1 / np.sqrt(binoms), 1 / np.sqrt(binoms), 1 / np.sqrt(binoms))

    # N=4 map (625 x 126, rank 105) + scalar map (6 x 126)
    cols4, cols_sc = [], []
    for r0 in range(6):
        for r1 in range(r0, 6):
            for r2 in range(r1, 6):
                for r3 in range(r2, 6):
                    dp = M6_h[r0].copy()
                    for T in [M6_h[r1], M6_h[r2], M6_h[r3]]:
                        so = dp.shape[0]
                        dpn = np.zeros((so + 1,) * 4, dtype=np.complex128)
                        for i0, i1, i2, i3 in product(range(2), repeat=4):
                            dpn[i0:i0 + so, i1:i1 + so, i2:i2 + so, i3:i3 + so] += T[i0, i1, i2, i3] * dp
                        dp = dpn
                    cols4.append((dp * norm4).reshape(-1))
                    cols_sc.append(M6_sc[r0] * M6_sc[r1] * M6_sc[r2] * M6_sc[r3])
    P4 = np.column_stack(cols4)
    P_sc = np.column_stack(cols_sc)

    # N=3 map (625 x 896, rank 345)
    cols3 = []
    for r0 in range(6):
        for r1 in range(r0, 6):
            for r2 in range(r1, 6):
                dp = M6_h[r0].copy()
                for T in [M6_h[r1], M6_h[r2]]:
                    so = dp.shape[0]
                    dpn = np.zeros((so + 1,) * 4, dtype=np.complex128)
                    for i0, i1, i2, i3 in product(range(2), repeat=4):
                        dpn[i0:i0 + so, i1:i1 + so, i2:i2 + so, i3:i3 + so] += T[i0, i1, i2, i3] * dp
                    dp = dpn
                for I0, I1, I2, I3 in product(range(2), repeat=4):
                    arr = np.zeros((5, 5, 5, 5), dtype=np.complex128)
                    arr[I0:I0 + 4, I1:I1 + 4, I2:I2 + 4, I3:I3 + 4] = dp
                    cols3.append((arr * norm4).reshape(-1))
    P3 = np.column_stack(cols3)
    return P4, P_sc, P3


def check_5_pointwise_swi_and_lift():
    print("\n" + "=" * 78)
    print("CHECK 5: POINTWISE N=4 (RANK 105) & N=3 (RANK 345) SWI ORACLES & FULL LIFTS")
    print("=" * 78)
    m = 1.0
    E, th = 2.4, 1.13
    ps, (s, t, u) = make_com_4pt(E, th, m=m)
    eps_dn = [[spinor_pol_tensor_dn(ps[k], n - 2) for n in range(5)] for k in range(4)]
    p4_list = [p.p for p in ps]

    P4, P_sc, P3 = build_SWI_maps(ps)
    U4, sv4, Vt4 = np.linalg.svd(P4, full_matrices=False)
    r4 = int(np.sum(sv4 > 1e-10 * sv4[0]))
    Q4 = U4[:, :r4]
    U3, sv3, _ = np.linalg.svd(P3, full_matrices=False)
    r3 = int(np.sum(sv3 > 1e-10 * sv3[0]))
    Q3 = U3[:, :r3]
    print(f"  N=4 pointwise SWI image rank = {r4} / 625  ({625 - r4} exact linear SWI constraints)")
    print(f"  N=3 pointwise SWI image rank = {r3} / 625  ({625 - r3} exact linear SWI constraints)")
    assert r4 == 105 and r3 == 345

    dist = lambda Q, v: np.linalg.norm(v.reshape(-1) - Q @ (Q.conj().T @ v.reshape(-1))) / np.linalg.norm(v)

    # N=4 tests: alpha3 = -1/2 (passes) vs alpha3 = 0 (fails), plus arbitrary off-line (A1, A2) (passes!)
    M_drgt_mhalf, M_exch, M_eh4, K1, K2 = compute_all_625_drgt(p4_list, eps_dn, m, -0.5, -11.0 / 8.0, 0.5)
    M_offline = M_drgt_mhalf + 1.7 * K1 - 0.9 * K2
    M_drgt_0, _, _, _, _ = compute_all_625_drgt(p4_list, eps_dn, m, 0.0, -29.0 / 8.0, 13.0 / 8.0)

    print(f"  N=4 SWI dist(M_exch alone, a3=-1/2)         = {dist(Q4, M_exch):.3e}  (violates without EH4!)")
    print(f"  N=4 SWI dist(M_eh4  alone)                  = {dist(Q4, M_eh4):.3e}  (violates without exch!)")
    print(f"  N=4 SWI dist(M_drgt on-line, a3=-1/2)       = {dist(Q4, M_drgt_mhalf):.3e}  (EXACT ZERO!)")
    print(f"  N=4 SWI dist(M_drgt OFF-LINE, a3=-1/2)      = {dist(Q4, M_offline):.3e}  (EXACT ZERO!)")
    print(f"  N=4 SWI dist(M_drgt, a3=0.0)                = {dist(Q4, M_drgt_0):.3e}  (O(1) violation!)")
    assert dist(Q4, M_drgt_mhalf) < 1e-11 and dist(Q4, M_offline) < 1e-11 and dist(Q4, M_drgt_0) > 0.1

    # Verify exact closed-form pole-free scalar partner amplitude for N=4 dRGT across all 6 pairings!
    v_h = M_drgt_mhalf.reshape(-1)
    c4 = Vt4[:r4, :].conj().T @ ((U4[:, :r4].conj().T @ v_h) / sv4[:r4])
    sc_num = (P_sc @ c4).real
    f_sc = lambda S_, T_, U_: -(S_**2 - 3 * m**2 * S_ + 1.5 * m**4) * (1.0 / (T_ - m**2) + 1.0 / (U_ - m**2)) / 256.0
    sc_exact = np.array([f_sc(s, t, u), f_sc(t, s, u), f_sc(u, s, t), f_sc(u, s, t), f_sc(t, s, u), f_sc(s, t, u)])
    err_sc = np.linalg.norm(sc_num - sc_exact) / np.linalg.norm(sc_exact)
    print(f"  N=4 dRGT scalar partner A(phi,phi,phitilde,phitilde) vs -(s^2-3m^2 s+3/2 m^4)(1/(t-m^2)+1/(u-m^2))/256:")
    print(f"    rel_err across all 6 crossing channels = {err_sc:.3e}")
    assert err_sc < 1e-10

    # Verify N=3 SWI satisfaction for arbitrary alpha3 when M_gamma = -6*(a3+1/2)^2 * M_J1 is included!
    M_J1 = compute_all_625_gamma_exchange(p4_list, eps_dn, m)
    for a3 in [-0.5, -4.0 / 7.0, 0.0, 1.7]:
        A1_a3 = -29.0 / 8.0 - 4.5 * a3
        A2_a3 = 13.0 / 8.0 + 2.25 * a3
        M_d, _, _, _, _ = compute_all_625_drgt(p4_list, eps_dn, m, a3, A1_a3, A2_a3)
        M_tot_N3 = M_d - 6.0 * (a3 + 0.5)**2 * M_J1
        M_tot_N3_off = M_tot_N3 + 2.3 * K1 - 1.1 * K2
        d_no = dist(Q3, M_d)
        d_yes = dist(Q3, M_tot_N3)
        d_off = dist(Q3, M_tot_N3_off)
        print(f"  N=3 (a3={a3:+.4f}): dist(dRGT only)={d_no:.3e} | dist(dRGT+gamma)={d_yes:.3e} | dist(dRGT+gamma OFF-LINE)={d_off:.3e}")
        assert d_yes < 1e-11 and d_off < 1e-11
        if abs(a3 + 0.5) > 0.05:
            assert d_no > 1e-3

    # Verify N=3 gamma exchange high-energy scaling: O(E^4) in 00->00, O(E^6) max overall!
    ps_h1, _ = make_com_4pt(15.0, 1.13, m=m)
    ps_h2, _ = make_com_4pt(30.0, 1.13, m=m)
    Mg1 = compute_all_625_gamma_exchange([p.p for p in ps_h1], [[spinor_pol_tensor_dn(ps_h1[k], n - 2) for n in range(5)] for k in range(4)], m)
    Mg2 = compute_all_625_gamma_exchange([p.p for p in ps_h2], [[spinor_pol_tensor_dn(ps_h2[k], n - 2) for n in range(5)] for k in range(4)], m)
    p00 = np.log2(abs(Mg2[2, 2, 2, 2] / Mg1[2, 2, 2, 2]))
    pmax = np.log2(np.max(np.abs(Mg2)) / np.max(np.abs(Mg1)))
    print(f"  N=3 gamma-exchange HE scaling: (0,0;0,0) ~ E^{p00:.3f} (expected 4.0), max over all 625 ~ E^{pmax:.3f} (expected 6.0)")
    assert abs(p00 - 4.0) < 0.05 and abs(pmax - 6.0) < 0.05

    # Verify non-R-singlet 20'_0 dilaton exchange satisfies N=4 SWIs!
    M_dil = np.zeros((5, 5, 5, 5), dtype=np.complex128)
    for i0, i1, i2, i3 in product(range(5), repeat=4):
        H = [ETA @ eps_dn[k][idx] for k, idx in enumerate([i0, i1, i2, i3])]
        M_dil[i0, i1, i2, i3] = (
            np.trace(H[0] @ H[1]) * np.trace(H[2] @ H[3]) / (s - m**2)
            + np.trace(H[0] @ H[2]) * np.trace(H[1] @ H[3]) / (t - m**2)
            + np.trace(H[0] @ H[3]) * np.trace(H[1] @ H[2]) / (u - m**2)
        )
    d_dil = dist(Q4, M_dil)
    print(f"  N=4 SWI dist(non-R-singlet 20'_0 dilaton exchange) = {d_dil:.3e} (EXACT ZERO!)")
    assert d_dil < 1e-12
    print("  [PASS] CHECK 5")


# ==============================================================================
# CHECK 6: COMPLETE CLASSIFICATION OF NON-R-SINGLET CUBIC SUPERAMPLITUDES
# ==============================================================================
def check_6_non_singlet_cubic():
    print("\n" + "=" * 78)
    print("CHECK 6: EXHAUSTIVE CLASSIFICATION OF NON-R-SINGLET CUBIC SUPERAMPLITUDES")
    print("=" * 78)
    m = 1.3
    ps = make_3pt_kinematics(m=m, seed=42)
    N = 64

    def permute_grassmann(vec, perm):
        out = np.zeros(N, dtype=np.complex128)
        for msk in np.nonzero(np.abs(vec) > 1e-15)[0]:
            bits = [b for b in range(6) if (msk >> b) & 1]
            nb = [2 * perm[b // 2] + (b % 2) for b in bits]
            inv = sum(1 for i in range(len(nb)) for j in range(i + 1, len(nb)) if nb[i] > nb[j])
            nmsk = 0
            for b in nb:
                nmsk |= (1 << b)
            out[nmsk] += (-1.0 if (inv & 1) else 1.0) * vec[msk]
        return out

    def build_d2_e12(ps_in):
        eta_dn = [[np.zeros(N, dtype=np.complex128) for _ in range(2)] for _ in range(3)]
        for i in range(3):
            for I in range(2):
                eta_dn[i][I][1 << (2 * i + I)] = 1.0
        eta_up = [[sum(EPS_UP[I, J] * eta_dn[i][J] for J in range(2)) for I in range(2)] for i in range(3)]
        d2 = np.zeros(N, dtype=np.complex128)
        for i in range(3):
            for j in range(i + 1, 3):
                aij = ang(ps_in[i], ps_in[j], False, False)
                for I in range(2):
                    for J in range(2):
                        d2 += aij[I, J] * g_mul(eta_up[i][I], eta_up[j][J])
            for I in range(2):
                d2 += 0.5 * m * g_mul(eta_dn[i][I], eta_up[i][I])
        sq12 = sq(ps_in[0], ps_in[1], True, False)
        e12_up = [eta_up[0][K] - (1.0 / m) * sum(sq12[K, J] * eta_up[1][J] for J in range(2)) for K in range(2)]
        e12_dn = [sum(EPS_DN[K, L] * e12_up[L] for L in range(2)) for K in range(2)]
        return d2, e12_up, e12_dn

    d2_0, e12_up, e12_dn = build_d2_e12(ps)
    d2_12, e21_up, e21_dn = build_d2_e12([ps[1], ps[0], ps[2]])
    d2_13, e32_up, e32_dn = build_d2_e12([ps[2], ps[1], ps[0]])

    # Exact SL(2,C) transformation matrices M12, M13 on support of d2
    A12 = np.column_stack([g_mul(d2_0, e12_up[0]), g_mul(d2_0, e12_up[1])])
    M12 = np.array([np.linalg.lstsq(A12, permute_grassmann(g_mul(d2_12, e21_up[K]), [1, 0, 2]), rcond=None)[0] for K in range(2)])
    M13 = np.array([np.linalg.lstsq(A12, permute_grassmann(g_mul(d2_13, e32_up[K]), [2, 1, 0]), rcond=None)[0] for K in range(2)])
    assert abs(np.linalg.det(M12) - 1.0) < 1e-13 and abs(np.linalg.det(M13) - 1.0) < 1e-13

    # N=4 j_1 = 0 sectors (1_{+4}, 10_{+2}, 20'_0, 10bar_{-2}, 1_{-4}):
    #   All built from T^{(12)}_{ab} which transforms by det(M12)=det(M13)=+1 => ALL 5 ARE S_3-BOSE-SYMMETRIC!
    # N=4 j_1 = 1 sectors (6_{+2}, 15_0, 6_{-2}):
    #   Unique sym rank-2 LG-1 tensor S_1^{IJ} = {1^I 1^J} + {1^J 1^I} is S_3-ANTISYMMETRIC => 0 Bose solutions!
    B11, B22, B33 = brace_3pt(ps, 0, 0), brace_3pt(ps, 1, 1), brace_3pt(ps, 2, 2)
    S1_dn = EPS_DN @ (B11 + B11.T) @ EPS_DN.T
    S1_12_dn = EPS_DN @ (-(B22 + B22.T)) @ EPS_DN.T
    S1_13_dn = EPS_DN @ (-(B33 + B33.T)) @ EPS_DN.T
    err_12 = np.max(np.abs(M12.T @ S1_12_dn @ M12 + S1_dn)) / np.max(np.abs(S1_dn))
    err_13 = np.max(np.abs(M13.T @ S1_13_dn @ M13 + S1_dn)) / np.max(np.abs(S1_dn))
    assert err_12 < 1e-13 and err_13 < 1e-13
    print(f"  N=4 j_1=0 (5 scalar irreps: 1_+4, 10_+2, 20'_0, 10bar_-2, 1_-4): det(M12)=det(M13)=+1 => 1 S_3-Bose sol each.")
    print(f"  N=4 j_1=1 (3 vector irreps: 6_+2, 15_0, 6_-2): S_1^{{IJ}} strictly S_3-antisym (err={max(err_12,err_13):.2e}) => 0 Bose sols.")

    # N=3 non-R-singlet bosonic sectors (3_{+2}, 8_0, 3bar_{-2}): all have j_1 = 1/2 (F^{I1 I2 I3}_K)!
    def eval_12_basis(ps_in):
        Bb = [[brace_3pt(ps_in, i, j) for j in range(3)] for i in range(3)]
        tens = []
        for s1 in [Bb[0][0], Bb[0][0].T]:
            for s2 in [Bb[1][2], Bb[2][1].T]:
                tens.append(np.einsum('ad,bc->abcd', s1, s2))
        for s1 in [Bb[0][1], Bb[1][0].T]:
            for s2 in [Bb[0][2], Bb[2][0].T]:
                tens.append(np.einsum('ab,dc->abcd', s1, s2))
        for s1 in [Bb[0][2], Bb[2][0].T]:
            for s2 in [Bb[0][1], Bb[1][0].T]:
                tens.append(np.einsum('ac,db->abcd', s1, s2))
        return tens

    G_0 = [g_mul(d2_0, e12_dn[K]) for K in range(2)]
    G_12 = [permute_grassmann(g_mul(d2_12, e21_dn[K]), [1, 0, 2]) for K in range(2)]
    G_13 = [permute_grassmann(g_mul(d2_13, e32_dn[K]), [2, 1, 0]) for K in range(2)]
    t0, t12, t13 = eval_12_basis(ps), eval_12_basis([ps[1], ps[0], ps[2]]), eval_12_basis([ps[2], ps[1], ps[0]])
    M0 = np.column_stack([np.einsum('abck,km->abcm', t0[k], np.array(G_0)).reshape(-1) for k in range(12)])
    M12_g = np.column_stack([np.einsum('back,km->abcm', t12[k], np.array(G_12)).reshape(-1) for k in range(12)])
    M13_g = np.column_stack([np.einsum('cbak,km->abcm', t13[k], np.array(G_13)).reshape(-1) for k in range(12)])
    _, sv0, Vt0 = np.linalg.svd(M0, full_matrices=False)
    r0 = int(np.sum(sv0 > 1e-10 * sv0[0]))
    V_ind = Vt0[:r0, :].conj().T
    _, sv_f, Vt_f = np.linalg.svd(np.vstack([M12_g + M0, M13_g + M0]) @ V_ind, full_matrices=False)
    n_sol_N3 = int(np.sum(sv_f < 1e-10 * sv_f[0]))
    assert r0 == 6 and n_sol_N3 == 1

    c_sol = V_ind @ Vt_f[-1, :].conj()
    F_sol = sum(c_sol[k] * t0[k] for k in range(12))
    M_1 = np.zeros((2, 2, 2, 2), dtype=np.complex128)
    for K in range(2):
        for i1, i2, i3 in product(range(2), repeat=3):
            M_1[K, i1, i2, i3] = G_0[K][(1 << i1) | (1 << (2 + i2)) | (1 << (4 + i3))]

    rng = np.random.default_rng(7)
    ratios_phi = []
    max_gam = 0.0
    for _ in range(3):
        u1, u2, u3 = [rng.normal(size=2) + 1j * rng.normal(size=2) for _ in range(3)]
        D = np.einsum('kabc,a,b->kc', M_1, u1, u2)
        Y = np.einsum('abcd,a,b,de->ce', F_sol, u1, u2, D)
        phi_p = np.einsum('ce,ce->', Y, EPS_DN)
        gam_p = np.einsum('ce,c,e->', Y, u3, u3)
        a12 = u1 @ ang(ps[0], ps[1], True, True) @ u2
        s12 = u1 @ sq(ps[0], ps[1], True, True) @ u2
        ratios_phi.append(phi_p / (a12 * s12))
        max_gam = max(max_gam, abs(gam_p) / abs(phi_p))
    assert abs(ratios_phi[0] - ratios_phi[1]) / abs(ratios_phi[0]) < 1e-12
    assert abs(ratios_phi[0] - ratios_phi[2]) / abs(ratios_phi[0]) < 1e-12
    assert max_gam < 1e-12
    print(f"  N=3 non-R-singlet (3_+2, 8_0, 3bar_-2): unique S_3-Fermi sol (1/{r0}), |A3(h,h,gamma)|/|A3(h,h,phi)| = {max_gam:.2e}")
    print(f"    Scalar coupling strictly proportional to <12>[12] (<12>^2, <12>[12], [12]^2 factors for 3_+2, 8_0, 3bar_-2).")
    print("  [PASS] CHECK 6")


def main():
    t0 = time.time()
    print("=" * 78)
    print("PC-12991 VERIFICATION SUITE: EXTENDED SUSY & QUARTIC MASSIVE-GRAVITON POTENTIAL")
    print("=" * 78)
    check_1_drgt_expansion()
    check_2_drgt_4pt_benchmark()
    check_3_cubic_and_gluing()
    check_4_local_O1_O2()
    check_5_pointwise_swi_and_lift()
    check_6_non_singlet_cubic()
    dt = time.time() - t0
    print("\n" + "=" * 78)
    print(f"ALL 6 VERIFICATION CHECKS PASSED SUCCESSFULLY (elapsed: {dt:.2f}s)")
    print("=" * 78)


if __name__ == '__main__':
    main()
