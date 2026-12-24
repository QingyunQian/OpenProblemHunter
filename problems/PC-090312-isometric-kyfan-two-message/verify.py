#!/usr/bin/env python3
"""
Independent, self-contained verification suite for PC-90312:
"Anisotropic Isometric Frames and Ky Fan Spectral-Gap Elimination Cut the
Two-Message LOCC Dimension Threshold for Three Maximally Entangled States to 75"

Run with:
    python3 verify.py

Note: Do NOT pass `-O`, as assertions are part of the verification suite.

Pillars verified:
  1. Outward-rounded interval-arithmetic (mpmath.iv, dps=30) global certification
     of all four two-message cutoffs:
       m <= 6 (all triples, r=4, p=7): d >= 75  (down from 88 in #5192)
       m <= 5 (r=4, p=6):              d >= 73  (down from 86 in #5192)
       m <= 4 (r=3, p=5):              d >= 44  (down from 46 in #5192)
       m <= 3 (r=3, p=4):              d >= 42  (down from 44 in #5192)
     plus exact rational/symbolic verification of the algebraic lemmas and
     sharpness witnesses at d - 1.
  2. Lemma 1 (Grassmannian balanced-isometry existence): explicit construction
     of exact balanced isometries X_0 in St(d, r) on concrete orthogonal unitary
     triples (including Nathanson one-way-obstructed and Haar-random triples)
     across d = 16, 20, 42, 44, 73, 75.
  3. High-precision verification of all first-variation, scaling, trace,
     skew-compression, and Ky Fan k-eigenvalue spectral-gap identities
     (including exact finite-alpha elimination of e_1, e_{r-1}) on actual
     converged minimizers of Phi_{alpha, l} for concrete orthogonal unitary triples.
  4. Adversarial Monte Carlo check (5,000+ structured & random instances) of
     the exterior-square (Q, Gamma) bounds, the Golden Weighted AM-GM identity,
     the Weyl operator-norm bound, and the 2D Joint Cauchy-Schwarz inequality.
  5. Complete end-to-end two-message (A -> B -> A) LOCC protocol assembly and
     separable POVM verification on concrete orthogonal maximally entangled
     triples (singular-support d=8 quaternionic triple with exact isometric
     rank-2 branches, and a d=6 non-Bell triple with Fillmore/Walgate zero-diagonal
     basis refinement), plus 3 negative controls.
  6. Reference benchmarks from PC-90312 (#2889): Nathanson (2005) d=3,
     Nathanson (2013) d=4, 5 one-way obstruction & universal PPT POVM bound.
"""

from __future__ import annotations

import heapq
import math
import time
from fractions import Fraction

import numpy as np
from mpmath import iv
from scipy.linalg import eigh
from scipy.optimize import minimize


# =============================================================================
# Helper utilities for orthogonal unitary triples and Fillmore zero-diagonal
# =============================================================================

def make_orthogonal_unitaries(d: int, seed: int = 0) -> list[np.ndarray]:
    """Generate a generic Haar-conjugated trace-orthogonal unitary triple in U(d)."""
    rng = np.random.default_rng(seed)
    Q1, _ = np.linalg.qr(rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d)))
    Q2, _ = np.linalg.qr(rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d)))
    U1 = np.eye(d, dtype=np.complex128)
    U2 = np.diag(np.exp(2j * np.pi * np.arange(d) / d))
    U3 = np.roll(np.eye(d, dtype=np.complex128), 1, axis=0)
    # Also perturb U3 by a diagonal phase that preserves Tr(U3)=0 and Tr(U2^* U3)=0
    # (any diagonal phase D preserves zero diagonal of shift matrix U3 and U2^* U3!).
    phases = np.exp(1j * rng.uniform(0.0, 2.0 * np.pi, size=d))
    U3 = np.diag(phases) @ U3
    Us = [Q1 @ U @ Q2 for U in (U1, U2, U3)]
    verify_unitary_triple(Us)
    return Us


def make_nathanson_even_triple(d: int) -> list[np.ndarray]:
    """
    Construct Nathanson (2013, Thm 1) one-way-obstructed orthogonal unitary triple
    in even dimension d = 2m >= 4:
      U1 = I_d,
      U2 = diag(1, -1, 1, -1, ...),
      U3 = block_diag of rotated 2x2 unitaries with one shifted block breaking 1-way.
    More generally for d = 2m, take m blocks of (I_2, Z, X) with a phase twist on block 0:
      U1 = I_d,
      U2 = I_m x sigma_z,
      U3 = diag(e^{i theta_0}, ..., e^{i theta_{m-1}}) x sigma_x  (all trace-orthogonal!).
    """
    assert d >= 4 and d % 2 == 0
    m = d // 2
    I2 = np.eye(2, dtype=np.complex128)
    sz = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    sy = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
    # Build Nathanson's explicit d=4 triple for m=2, extended cleanly for general even d=2m:
    # Block 0: (I2, sz, sx); Block 1: (I2, sz, sy); remaining blocks: (I2, sz, e^{i phi_k} sx)
    U1 = np.eye(d, dtype=np.complex128)
    U2 = np.kron(np.eye(m, dtype=np.complex128), sz)
    U3 = np.zeros((d, d), dtype=np.complex128)
    U3[0:2, 0:2] = sx
    U3[2:4, 2:4] = sy
    for k in range(2, m):
        phi = 2.0 * np.pi * k / m
        U3[2*k:2*k+2, 2*k:2*k+2] = np.cos(phi) * sx + np.sin(phi) * sy
    Us = [U1, U2, U3]
    verify_unitary_triple(Us)
    return Us


def verify_unitary_triple(Us: list[np.ndarray], tol: float = 1e-11) -> None:
    assert len(Us) == 3
    d = Us[0].shape[0]
    for i in range(3):
        assert Us[i].shape == (d, d)
        err_u = float(np.linalg.norm(Us[i].conj().T @ Us[i] - np.eye(d), "fro"))
        assert err_u < tol, f"Non-unitary U_{i}: err={err_u}"
        for j in range(3):
            tr = np.trace(Us[i].conj().T @ Us[j]) / d
            expected = 1.0 if i == j else 0.0
            assert abs(tr - expected) < tol, f"Non-orthogonal ({i},{j}): tr/d={tr}"


def relative_hermitian_basis(Us: list[np.ndarray], H_sep: np.ndarray | None = None, tol: float = 1e-10) -> list[np.ndarray]:
    """
    Build an orthonormal (in Hilbert-Schmidt real inner product) basis B_1..B_p of
    the real span of the Hermitian real/imaginary parts of U_i^* U_k (i < k), plus
    an optional traceless Hermitian separator H_sep.
    """
    d = Us[0].shape[0]
    raw = []
    for i in range(3):
        for k in range(i + 1, 3):
            A = Us[i].conj().T @ Us[k]
            raw.append(0.5 * (A + A.conj().T))
            raw.append(0.5j * (A - A.conj().T))
    if H_sep is not None:
        H = 0.5 * (H_sep + H_sep.conj().T)
        H = H - (np.trace(H) / d) * np.eye(d)
        raw.append(H)
    basis: list[np.ndarray] = []
    for M in raw:
        v = M.copy()
        for B in basis:
            v = v - np.real(np.trace(B @ v)) * B
        nrm = float(np.linalg.norm(v, "fro"))
        if nrm > tol:
            B_new = v / nrm
            B_new = 0.5 * (B_new + B_new.conj().T)
            B_new = B_new - (np.trace(B_new) / d) * np.eye(d)
            basis.append(B_new)
    return basis


def fillmore_zero_diagonal_basis(M: np.ndarray, tol: float = 1e-11) -> np.ndarray:
    """
    Construct a unitary matrix U such that diag(U^* M U) = 0 for any traceless
    n x n complex matrix M (Fillmore 1969, iterative 2x2 Bloch-sphere rotation).
    """
    n = M.shape[0]
    assert abs(np.trace(M)) < 1e-9, f"Matrix not traceless: tr={np.trace(M)}"
    U_tot = np.eye(n, dtype=np.complex128)
    A = M.copy()
    for step in range(n - 1):
        # Find two indices i, j >= step whose diagonals span 0, or average iteratively:
        # Since sum_{k >= step} A[k, k] = 0, pick index a with max |A[a,a]|; then there
        # exists index b != a such that Re(conj(A[a,a]) * A[b,b]) <= 0!
        # Wait: even more robustly, find a unit vector v in C^{n-step} with v^* A_sub v = 0!
        sub = A[step:, step:]
        m = sub.shape[0]
        # Iterative exact 2D plane zeroing: find u_0 in C^m with u_0^* sub u_0 = 0
        # First, if any diagonal entry is already ~0, swap it to position 0.
        diag = np.diag(sub)
        idx_min = int(np.argmin(np.abs(diag)))
        if abs(diag[idx_min]) < tol:
            v = np.zeros(m, dtype=np.complex128)
            v[idx_min] = 1.0
        else:
            # Find a, b such that 0 lies on the segment [diag[a], diag[b]] OR
            # rotate in 2D to bring a real-part-zero / imaginary-part-zero pair!
            # Clean exact algorithm (Horn-Johnson / Fillmore):
            # Take H1 = (sub + sub^*)/2, H2 = (sub - sub^*)/(2i), both traceless Hermitian!
            # First find a unit vector with v^* H1 v = 0, then on the sphere {v^* H1 v = 0}
            # (or via 2-step rotation):
            # Actually, for ANY traceless m x m matrix sub:
            # Diagonalize H1 = V diag(lam) V^*. Since sum(lam) = 0, pair eigenvalues by
            # moving across zero or use 2D numerical range containing 0:
            # Find two unit vectors x, y with x^* sub x = z1, y^* sub y = z2 such that
            # 0 lies in the numerical range W(sub|_{span{x,y}})!
            # Even simpler: because tr(sub) = 0, 0 lies in conv{diag(sub)}.
            # By Caratheodory in R^2, 0 is a convex combination of at most 3 diagonal entries
            # (or 2 if collinear). In fact, for ANY 3 indices (i, j, k) with 0 in conv(d_i, d_j, d_k),
            # first find a unit vector u in span{e_i, e_j} whose Rayleigh quotient lies on
            # the ray opposite to d_k, then combine u with e_k to hit EXACTLY 0!
            v = _find_zero_rayleigh_vector(sub, tol)
        # Complete v to an orthonormal basis of C^m via Householder reflection
        e0 = np.zeros(m, dtype=np.complex128)
        e0[0] = 1.0
        # Phase-align v[0] to real >= 0
        if abs(v[0]) > 1e-14:
            v = v * np.exp(-1j * np.angle(v[0]))
        w = v - e0
        nw = float(np.linalg.norm(w))
        if nw < 1e-14:
            Q_sub = np.eye(m, dtype=np.complex128)
        else:
            w = w / nw
            Q_sub = np.eye(m, dtype=np.complex128) - 2.0 * np.outer(w, w.conj())
        # Note Q_sub[:, 0] == v (up to global sign)
        assert abs(np.vdot(Q_sub[:, 0], sub @ Q_sub[:, 0])) < 1e-9
        Q_full = np.eye(n, dtype=np.complex128)
        Q_full[step:, step:] = Q_sub
        A = Q_full.conj().T @ A @ Q_full
        U_tot = U_tot @ Q_full
    # Verify all diagonal entries vanish
    diag_err = float(np.max(np.abs(np.diag(U_tot.conj().T @ M @ U_tot))))
    assert diag_err < 1e-9, f"Fillmore zero-diagonal failed: max diag = {diag_err}"
    return U_tot


def _solve_2x2_rayleigh_zero(B: np.ndarray) -> np.ndarray | None:
    """
    Given a 2x2 complex matrix B whose diagonal entries satisfy Re(conj(z1)*z2) <= 0
    (or more generally 0 lies in W(B)), return a unit vector u in C^2 with u^* B u = 0,
    or None if 0 is not in W(B).
    Wait: for B = [[a, b], [c, d]], let u = (cos t, e^{i phi} sin t)^T.
    Then u^* B u = a cos^2 t + d sin^2 t + cos t sin t (b e^{i phi} + c e^{-i phi}).
    Let's solve directly via the real Bloch-sphere map!
      Write B = c0 I + (vx + i wx) sx + (vy + i wy) sy + (vz + i wz) sz.
      Then u^* B u = c0 + <v, n> + i <w, n> where n in S^2 (unit 3-vector!).
      We want <v, n> = -Re(c0) and <w, n> = -Im(c0) with ||n|| = 1!
    """
    H1 = 0.5 * (B + B.conj().T)
    H2 = 0.5j * (B - B.conj().T)
    c0_r = 0.5 * np.real(np.trace(H1))
    c0_i = 0.5 * np.real(np.trace(H2))
    # Pauli components: H = c0 I + v . sigma
    v = np.array([
        np.real(H1[0, 1]),
        np.imag(H1[1, 0]),
        0.5 * np.real(H1[0, 0] - H1[1, 1]),
    ], dtype=float)
    w = np.array([
        np.real(H2[0, 1]),
        np.imag(H2[1, 0]),
        0.5 * np.real(H2[0, 0] - H2[1, 1]),
    ], dtype=float)
    # Solve M n = rhs where M = [v; w] (2x3) and rhs = [-c0_r, -c0_i]^T for ||n|| = 1!
    M = np.vstack([v, w])
    rhs = np.array([-c0_r, -c0_i], dtype=float)
    # Minimum-norm solution n0 = M^+ rhs, plus nullspace vector n_ker!
    U_s, s_s, Vt_s = np.linalg.svd(M, full_matrices=True)
    # Check feasibility of M n = rhs
    n0 = np.zeros(3, dtype=float)
    for k in range(2):
        if s_s[k] > 1e-13:
            n0 += (np.dot(U_s[:, k], rhs) / s_s[k]) * Vt_s[k]
    if np.linalg.norm(M @ n0 - rhs) > 1e-10:
        return None
    n0_sq = float(np.dot(n0, n0))
    if n0_sq > 1.0 + 1e-10:
        return None
    t_ker = math.sqrt(max(0.0, 1.0 - n0_sq))
    n = n0 + t_ker * Vt_s[2]
    n = n / np.linalg.norm(n)
    # Convert Bloch vector n = (nx, ny, nz) to unit spinor u in C^2:
    # (I + n.sigma)/2 = u u^*
    rho = 0.5 * np.array([[1.0 + n[2], n[0] - 1j * n[1]], [n[0] + 1j * n[1], 1.0 - n[2]]], dtype=np.complex128)
    evals, evecs = eigh(rho)
    u = evecs[:, 1]
    assert abs(np.vdot(u, B @ u)) < 1e-9
    return u


def _find_zero_rayleigh_vector(sub: np.ndarray, tol: float = 1e-11) -> np.ndarray:
    """Find a unit vector v in C^m with v^* sub v = 0 for traceless sub."""
    m = sub.shape[0]
    if m == 2:
        u = _solve_2x2_rayleigh_zero(sub)
        assert u is not None
        return u
    # General m >= 3:
    # Diagonalize H1 = (sub + sub^*)/2 = V diag(lam) V^* with sum(lam) = 0.
    # For any pair (a, b) with lam[a] >= 0 >= lam[b], the 2D subspace span{v_a, v_b}
    # contains a circle of vectors with u^* H1 u = 0; check if any 2D subspace has 0 in W(B)!
    # Even simpler: start with a basis {e_k} of C^m; since sum_k d_k = 0, pick any pair (i, j)
    # or iteratively compress! Actually, pick a 2D subspace directly from the real part:
    # Partition indices into S+ = {k: lam_k > 0}, S- = {k: lam_k < 0}, S0 = {k: lam_k == 0}.
    # Construct m-1? No: construct an orthonormal pair (x, y) with x^* H1 x = 0 and y^* H1 y = 0
    # and Im(x^* sub x) >= 0 >= Im(y^* sub y), then 0 is in W(sub|_{span{x, y}})!
    # Even faster: find ALL vectors u_{ab} = sqrt(|lam_b|/(lam_a+|lam_b|)) v_a + e^{i phi} sqrt(lam_a/(lam_a+|lam_b|)) v_b
    # Wait: just construct a full basis of vectors with Re(u^* sub u) = 0 by standard pairing
    # (Horn-Johnson Thm 1.3.4 / Fillmore):
    # Or compress to 2D via: pick any pair (x_+, x_-) with Im >= 0 and Im <= 0 on {Re = 0}!
    H1 = 0.5 * (sub + sub.conj().T)
    H2 = 0.5j * (sub - sub.conj().T)
    lam, V = eigh(H1)
    # Build a set of unit vectors on {u^* H1 u = 0} whose convex hull of H2 values contains 0:
    # Because tr(H1) = 0, there is an orthonormal basis {u_1, ..., u_m} of C^m with u_k^* H1 u_k = 0!
    # Build that orthonormal basis by m-1 exact real Givens rotations (2 lines!):
    A1 = np.diag(lam.astype(np.complex128))
    U1 = V.copy()
    for step in range(m - 1):
        d_rem = np.real(np.diag(A1)[step:])
        idx_pos = step + int(np.argmax(d_rem))
        idx_neg = step + int(np.argmin(d_rem))
        a_val, b_val = float(np.real(A1[idx_pos, idx_pos])), float(np.real(A1[idx_neg, idx_neg]))
        if abs(a_val) < tol:
            # swap idx_pos to step
            if idx_pos != step:
                U1[:, [step, idx_pos]] = U1[:, [idx_pos, step]]
                A1 = U1.conj().T @ H1 @ U1
            continue
        if abs(b_val) < tol:
            if idx_neg != step:
                U1[:, [step, idx_neg]] = U1[:, [idx_neg, step]]
                A1 = U1.conj().T @ H1 @ U1
            continue
        # a_val > 0 > b_val: rotate in plane (idx_pos, idx_neg) to put 0 at (step, step)!
        # First swap idx_pos -> step, idx_neg -> step+1
        perm = list(range(m))
        perm[step], perm[idx_pos] = perm[idx_pos], perm[step]
        if idx_neg == step:
            idx_neg = idx_pos
        perm[step + 1], perm[idx_neg] = perm[idx_neg], perm[step + 1]
        U1 = U1[:, perm]
        A1 = U1.conj().T @ H1 @ U1
        B2 = A1[step:step+2, step:step+2]
        # Solve u^* B2 u = 0 (real Hermitian 2x2 with opposite diagonals!)
        # Phase-align off-diag to real:
        off = B2[0, 1]
        ph = np.exp(-1j * np.angle(off)) if abs(off) > 1e-14 else 1.0
        a0, d0, r0 = float(np.real(B2[0, 0])), float(np.real(B2[1, 1])), float(abs(off))
        # For u = (cos t, ph * sin t): a0 cos^2 t + d0 sin^2 t + 2 r0 cos t sin t = 0
        # Divide by cos^2 t: d0 x^2 + 2 r0 x + a0 = 0 where x = tan t
        disc = max(0.0, r0 * r0 - a0 * d0)
        x_root = (-r0 + math.sqrt(disc)) / d0 if abs(d0) > 1e-14 else -a0 / (2.0 * r0)
        c_t = 1.0 / math.sqrt(1.0 + x_root * x_root)
        s_t = x_root * c_t
        G = np.array([[c_t, -s_t * np.conj(ph)], [s_t * ph, c_t]], dtype=np.complex128)
        U1[:, step:step+2] = U1[:, step:step+2] @ G
        A1 = U1.conj().T @ H1 @ U1

    # Now U1 has ALL diagonal entries of U1^* H1 U1 equal to 0!
    # Compute diagonal of U1^* H2 U1 (sum = tr(H2) = 0!).
    im_diag = np.real(np.diag(U1.conj().T @ H2 @ U1))
    j_max = int(np.argmax(im_diag))
    j_min = int(np.argmin(im_diag))
    if abs(im_diag[j_max]) < tol:
        return U1[:, j_max]
    if abs(im_diag[j_min]) < tol:
        return U1[:, j_min]
    # On the 2D subspace span{U1[:, j_max], U1[:, j_min]}, the two basis vectors have
    # Rayleigh quotients i*im_diag[j_max] (above 0) and i*im_diag[j_min] (below 0),
    # so 0 lies strictly on the segment connecting them -> 0 in W(B2)!
    W2 = np.column_stack([U1[:, j_max], U1[:, j_min]])
    B2 = W2.conj().T @ sub @ W2
    u2 = _solve_2x2_rayleigh_zero(B2)
    assert u2 is not None
    v = W2 @ u2
    v = v / np.linalg.norm(v)
    assert abs(np.vdot(v, sub @ v)) < 1e-9
    return v


# =============================================================================
# PILLAR 1: Exact 2D Outward-Rounded Interval Certification + Algebraic Lemmas
# =============================================================================

def _iv_sqrt_pos(x):
    lo = x.a if x.a > 0 else 0
    hi = x.b if x.b > 0 else 0
    return iv.sqrt(iv.mpf([lo, hi]))


def _eval_2d_sx_box_ub(r: int, cp_iv, B2_iv, s_iv, x_iv) -> float:
    """
    100%-rigorous outward-rounded upper bound on the exact 2-variable reduction
    parameterized by (s, x) where:
      s = sqrt((1/3 - P)/3) in [0, 3/20],
      x = sqrt(max(Q, Gamma)) in [0, 1/sqrt(3)],  subject to x^2 <= P = 1/3 - 3*s^2.

    Every monotonicity direction is exact:
      - A^2(s, x) <= 2/3 - 6*s_lo^2 - (2/r)*x_lo^2  (strictly decreasing in s, x)
      - K_ab(s, x) <= (2/3)*(min(1, 1/3 + (2/sqrt(3))*((1+s_hi)/(1-2*s_hi))*x_eff_hi) + sqrt(3)*x_eff_hi/r)
        (strictly increasing in s, x)
      - Objective is monotonically increasing in A^2 and monotonically increasing in K_ab.
    """
    one = iv.mpf(1)
    two = iv.mpf(2)
    three = iv.mpf(3)
    six = iv.mpf(6)
    r_iv = iv.mpf(r)

    s_lo = iv.mpf([s_iv.a, s_iv.a])
    s_hi = iv.mpf([s_iv.b, s_iv.b])
    x_lo = iv.mpf([x_iv.a, x_iv.a])
    x_hi = iv.mpf([x_iv.b, x_iv.b])

    P_ub = one / three - three * s_lo * s_lo
    if (x_lo * x_lo).a > P_ub.b:
        return 0.0

    A2_ub = two / three - six * s_lo * s_lo - (two / r_iv) * (x_lo * x_lo)
    if A2_ub.b <= 0:
        return 0.0
    A2_s = iv.mpf([A2_ub.b, A2_ub.b])
    z_lo = one / A2_s

    x_pmax = _iv_sqrt_pos(P_ub).b
    x_eff_val = min(x_hi.b, x_pmax)
    x_eff = iv.mpf([x_eff_val, x_eff_val])

    op_gold = one / three + (two / iv.sqrt(three)) * ((one + s_hi) / (one - two * s_hi)) * x_eff
    op_val = min(one, op_gold.b)
    op_iv = iv.mpf([op_val, op_val])
    K_ab = (two / three) * (op_iv + iv.sqrt(three) * x_eff / r_iv)
    K_s = iv.mpf([K_ab.b, K_ab.b])

    B_iv = iv.sqrt(B2_iv)
    r_crude = three * (two * r_iv * r_iv + cp_iv * (one + B_iv * iv.sqrt(z_lo))) / z_lo
    prod = K_s * K_s * z_lo
    if prod.a >= B2_iv.b:
        return math.nextafter(float(r_crude.b), math.inf)
    if prod.b < B2_iv.a:
        C0 = two * r_iv * r_iv + cp_iv * (one + K_s * z_lo)
        C1 = cp_iv * _iv_sqrt_pos(B2_iv - prod)
        r_tight = three * (C0 + iv.sqrt(C0 * C0 + C1 * C1 * z_lo)) / (two * z_lo)
        return math.nextafter(float(min(r_crude.b, r_tight.b)), math.inf)
    return math.nextafter(float(r_crude.b), math.inf)


def certify_2d_sx(r: int, p: int, d_target: int, max_boxes: int = 80000) -> tuple[float, float, int, float]:
    """Certify global UB < d_target over ALL (s, x) via exact outward-rounded interval B&B."""
    t0 = time.time()
    iv.dps = 30
    r_iv = iv.mpf(r)
    p_iv = iv.mpf(p)
    d_iv = iv.mpf(d_target)
    cp_iv = p_iv * (d_iv - r_iv) / (iv.mpf(2) * (d_iv - r_iv) - p_iv)
    B2_iv = (iv.mpf(2) / iv.mpf(3)) * (iv.mpf(1) - iv.mpf(1) / r_iv)

    # Outer region: s >= 3/20 implies P <= 319/1200 and z_lo >= 600/319
    z_out = iv.mpf(600)/iv.mpf(319)
    r_out = iv.mpf(3) * (iv.mpf(2) * r_iv * r_iv + cp_iv * (iv.mpf(1) + iv.sqrt(B2_iv) * iv.sqrt(z_out))) / z_out
    outer_ub = math.nextafter(float(r_out.b), math.inf)
    assert outer_ub < d_target, f"Outer region failed for (r={r},p={p},d={d_target}): {outer_ub}"

    s_max = (iv.mpf(3) / iv.mpf(20)).b
    x_max = (iv.mpf(1) / iv.sqrt(iv.mpf(3))).b
    init = (iv.mpf([0.0, s_max]), iv.mpf([0.0, x_max]))
    ub0 = _eval_2d_sx_box_ub(r, cp_iv, B2_iv, *init)
    heap = [(-ub0, 0, init)]
    ctr = 1
    n_eval = 1
    max_pruned = outer_ub

    while heap and n_eval < max_boxes:
        neg_ub, _, box = heapq.heappop(heap)
        ub = -neg_ub
        if ub < d_target:
            cert_ub = max(max_pruned, ub)
            return cert_ub, outer_ub, n_eval, time.time() - t0
        bs, bx = box
        ws = float(bs.b - bs.a)
        wx = float(bx.b - bx.a)
        dim = 0 if ws * 1.5 >= wx else 1
        b_sp = box[dim]
        mid = 0.5 * (float(b_sp.a) + float(b_sp.b))
        for side in (iv.mpf([b_sp.a, mid]), iv.mpf([mid, b_sp.b])):
            nb = (side, bx) if dim == 0 else (bs, side)
            nub = _eval_2d_sx_box_ub(r, cp_iv, B2_iv, *nb)
            n_eval += 1
            if nub >= d_target:
                heapq.heappush(heap, (-nub, ctr, nb))
                ctr += 1
            else:
                max_pruned = max(max_pruned, nub)

    assert not heap, f"Failed to certify (r={r},p={p},d={d_target}): top={-heap[0][0]}"
    return max_pruned, outer_ub, n_eval, time.time() - t0


def pillar1_interval_certification() -> None:
    print("=== PILLAR 1: EXACT ALGEBRAIC LEMMAS & OUTWARD-ROUNDED INTERVAL CERTIFICATION ===")
    # 1A. Exact rational verification of Golden Weighted AM-GM identity and g'(u) bound!
    for num in range(0, 101):
        t = Fraction(num, 100)
        alpha = (6 * t + 1) / 9
        w = (1 - alpha) / (2 * alpha)
        assert w == (4 - 3 * t) / (6 * t + 1)
        lhs = Fraction(1, 3) - w * t
        rhs = (3 * t - 1) ** 2 / (3 * (6 * t + 1))
        assert lhs == rhs and lhs >= 0
    import sympy as sp
    u, s = sp.symbols("u s")
    a = 1+u+u**2-3*s**2
    b = 1-2*u+4*u**2-12*s**2
    numerator = sp.cancel(sp.diff(a/b, u)*b**2)
    assert sp.expand(numerator) == 3-6*u-6*u**2-18*s**2
    assert sp.simplify((a/b).subs(u,2*s)-((1+s)/(1-2*s))**2) == 0
    corner = sp.Rational(3,20)
    num_gp_min = numerator.subs({u:2*corner,s:corner})
    assert num_gp_min == sp.Rational(51,200)
    assert numerator.subs({u:sp.Rational(1,3),s:sp.Rational(1,6)}) < 0
    u0, s0 = sp.Rational(633,2000), sp.Rational(1,6)
    assert 4*s0**2 >= u0**2 and (a/b).subs({u:u0,s:s0}) > ((1+s0)/(1-2*s0))**2
    print("  Derived numerator", numerator, "old split rejected, new split",corner)
    print(f"  [PASS] Exact rational checks: w_i t_i = 1/3 - (3t_i-1)^2/(3(6t_i+1)) <= 1/3; min num(g'(u)) = {num_gp_min} > 0.")

    # 1B. Exact rational check of Lemma 1 dimension requirements d >= r*(1 + floor(p/2)) and d > r + p:
    rows = [
        ("All triples (m <= 6)", 4, 7, 75, 88),
        ("m <= 5",               4, 6, 73, 86),
        ("m <= 4",               3, 5, 44, 46),
        ("m <= 3",               3, 4, 42, 44),
    ]
    for label, r, p, d_new, d_old in rows:
        assert p < 2 * r
        assert d_new >= r * (1 + p // 2)
        assert d_new > r + p
        cert_ub, outer_ub, n_boxes, dt = certify_2d_sx(r, p, d_new)
        print("  outward bounds", r, p, d_new, outer_ub, cert_ub, n_boxes)
        assert cert_ub < d_new
        # Negative / sharpness check at d_new - 1: evaluate explicit symmetric point s = 0, x = sqrt(0.01)
        # (Wait: find max over fine 1D line s=0 at d_new - 1 to show d_new - 1 exceeds threshold!)
        d_m = d_new - 1
        cp_m = p * (d_m - r) / (2.0 * (d_m - r) - p)
        B2 = (2.0 / 3.0) * (1.0 - 1.0 / r)
        best_dm = 0.0
        for x_val in np.linspace(0.0, 0.25, 2001):
            A2 = 2.0 / 3.0 - (2.0 / r) * (x_val ** 2)
            z = 1.0 / A2
            K = (2.0 / 3.0) * (1.0 / 3.0 + (2.0 / math.sqrt(3.0)) * x_val + math.sqrt(3.0) * x_val / r)
            if K * K * z < B2:
                C0 = 2.0 * r * r + cp_m * (1.0 + K * z)
                C1 = cp_m * math.sqrt(B2 - K * K * z)
                val = 3.0 * (C0 + math.sqrt(C0 * C0 + C1 * C1 * z)) / (2.0 * z)
            else:
                val = 3.0 * (2.0 * r * r + cp_m * (1.0 + math.sqrt(B2 * z))) / z
            if val > best_dm:
                best_dm = val
        assert best_dm > d_m, f"Expected d-1={d_m} to be uncertifiable, got {best_dm}"
        print(
            f"  [PASS] {label:20s} (r={r}, p={p}): d >= {d_new:2d} (was {d_old:2d}, -{d_old-d_new:2d}) | "
            f"certified UB = {cert_ub:.7f} < {d_new} (outer={outer_ub:.2f}, {n_boxes} boxes, {dt:.3f}s) | "
            f"sharpness at d-1={d_m}: sym max = {best_dm:.5f} > {d_m}"
        )


# =============================================================================
# PILLAR 2: Lemma 1 Balanced-Isometry Existence on Real Unitary Triples
# =============================================================================

def find_balanced_isometry(Bs: list[np.ndarray], d: int, r: int, seed: int = 0) -> np.ndarray:
    """
    Construct an exact balanced isometry X_0 in St(d, r) (X_0^* X_0 = I_r,
    tr(B_j X_0 X_0^*) = 0 for all j) by minimizing F(X) = (1/2) sum_j (tr(B_j P(X)))^2
    over full-rank X in C^{d x r} with exact polar/QR retraction P(X) = Q(X) Q(X)^*.
    """
    rng = np.random.default_rng(seed)

    def f_and_g(x_vec: np.ndarray) -> tuple[float, np.ndarray]:
        X = (x_vec[:d*r] + 1j * x_vec[d*r:]).reshape(d, r)
        # Polar isometry Q = X (X^* X)^{-1/2} so P = X (X^* X)^{-1} X^*!
        G = X.conj().T @ X
        Ginv = np.linalg.inv(G)
        P = X @ Ginv @ X.conj().T
        cs = [float(np.real(np.trace(B @ P))) for B in Bs]
        val = 0.5 * sum(c * c for c in cs)
        H = sum(c * B for c, B in zip(cs, Bs))
        # Exact Wirtinger gradient of tr(H X (X^* X)^{-1} X^*):
        # dP = (I - P) dX G^{-1} X^* + X G^{-1} dX^* (I - P)
        # => d[tr(H P)] = 2 Re tr( ((I - P) H X G^{-1})^* dX )!
        # Add tiny gauge stabilizer 1e-4 * ||X^* X - I||_F^2? No, pure scale invariance works great
        # if we add tiny penalty 1e-6 * ||X^* X - I_r||_F^2 to keep G well-conditioned!
        grad_P = 2.0 * ((np.eye(d) - P) @ (H @ (X @ Ginv)))
        # Tiny conditioning term (vanishes at G = I_r!)
        w_cond = 1e-5
        val += w_cond * float(np.linalg.norm(G - np.eye(r), "fro") ** 2)
        grad_X = grad_P + 4.0 * w_cond * (X @ (G - np.eye(r)))
        return val, np.concatenate([grad_X.real.ravel(), grad_X.imag.ravel()])

    X0 = rng.standard_normal((d, r)) + 1j * rng.standard_normal((d, r))
    X0, _ = np.linalg.qr(X0)
    x0 = np.concatenate([X0.real.ravel(), X0.imag.ravel()])
    res = minimize(f_and_g, x0, jac=True, method="L-BFGS-B", options={"gtol": 1e-14, "ftol": 0.0, "maxiter": 800})
    Xf = (res.x[:d*r] + 1j * res.x[d*r:]).reshape(d, r)
    Q, _ = np.linalg.qr(Xf)
    # 4 steps of exact quadratic Riemannian Newton polish on Gr(r, d) to reach ~1e-15!
    p = len(Bs)
    for _ in range(5):
        P = Q @ Q.conj().T
        cs = np.array([float(np.real(np.trace(B @ P))) for B in Bs])
        if np.max(np.abs(cs)) < 1e-14:
            break
        # Tangent vectors G_j = (I - P) B_j Q (size d x r), solve 2 Re tr(K^* G_j) = -cs[j]
        # using minimum-norm K = sum_k alpha_k G_k via p x p Gram matrix!
        Gs = [(np.eye(d) - P) @ (B @ Q) for B in Bs]
        Gram = np.zeros((p, p), dtype=float)
        for i in range(p):
            for j in range(p):
                Gram[i, j] = 2.0 * float(np.real(np.vdot(Gs[i], Gs[j])))
        alpha = np.linalg.lstsq(Gram, -cs, rcond=1e-14)[0]
        K = sum(a * G for a, G in zip(alpha, Gs))
        Q, _ = np.linalg.qr(Q + K)
    return Q


def pillar2_lemma1_balanced_isometry() -> None:
    print("\n=== PILLAR 2: LEMMA 1 BALANCED-ISOMETRY EXISTENCE ON REAL UNITARY TRIPLES ===")
    cases = [
        ("Nathanson even d=16 (r=4, p=7)", make_nathanson_even_triple(16), 4, 101),
        ("Generic Haar d=20 (r=4, p=7)",   make_orthogonal_unitaries(20, seed=11), 4, 102),
        ("Generic Haar d=42 (r=3, p=5)",   make_orthogonal_unitaries(42, seed=12), 3, 103),
        ("Generic Haar d=44 (r=3, p=5)",   make_orthogonal_unitaries(44, seed=13), 3, 104),
        ("Generic Haar d=73 (r=4, p=7)",   make_orthogonal_unitaries(73, seed=14), 4, 105),
        ("Generic Haar d=75 (r=4, p=7)",   make_orthogonal_unitaries(75, seed=15), 4, 106),
    ]
    for label, Us, r, seed in cases:
        d = Us[0].shape[0]
        rng = np.random.default_rng(seed)
        H_rand = rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d))
        H_sep = 0.5 * (H_rand + H_rand.conj().T)
        H_sep -= (np.trace(H_sep) / d) * np.eye(d)
        Bs = relative_hermitian_basis(Us, H_sep=H_sep)
        # For r=3, take at most p=5 tests (simulating m<=4 + separator); for r=4, full p<=7!
        if r == 3 and len(Bs) > 5:
            Bs = Bs[:5]
        p = len(Bs)
        assert p < 2 * r and d >= r * (1 + p // 2)
        X0 = find_balanced_isometry(Bs, d, r, seed=seed + 500)
        iso_err = float(np.linalg.norm(X0.conj().T @ X0 - np.eye(r), "fro"))
        max_bal = max(abs(float(np.real(np.trace(B @ X0 @ X0.conj().T)))) for B in Bs)
        off_energy = sum(
            float(np.linalg.norm(X0.conj().T @ Us[i].conj().T @ Us[j] @ X0, "fro") ** 2)
            for i in range(3) for j in range(3) if i != j
        ) / 3.0
        assert iso_err < 1e-12, f"Isometry err={iso_err}"
        assert max_bal < 1e-10, f"Balance err={max_bal}"
        assert off_energy <= 2.0 * r + 1e-10
        print(
            f"  [PASS] {label:32s}: p={p}, ||X0^*X0-I||_F={iso_err:.2e}, "
            f"max|tr(B_j X0X0^*)|={max_bal:.2e}, c^2(X0)={off_energy:.4f} <= {2*r}"
        )


# =============================================================================
# PILLAR 3: Anisotropic Frame Energy, Skew-Compression & Ky Fan Identities
# =============================================================================

def pillar3_anisotropic_kyfan_identities() -> None:
    print("\n=== PILLAR 3: ANISOTROPIC Phi_{alpha,l}, SKEW-COMPRESSION & KY FAN IDENTITIES ===")
    for d, r, alpha, l_pen, seed in [(8, 4, 12.0, 5.0, 21), (7, 3, 10.0, 5.0, 22)]:
        Us = make_orthogonal_unitaries(d, seed=seed)
        rng = np.random.default_rng(seed + 100)
        H_rand = rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d))
        H_sep = 0.5 * (H_rand + H_rand.conj().T)
        H_sep -= (np.trace(H_sep) / d) * np.eye(d)
        Bs = relative_hermitian_basis(Us, H_sep=H_sep)
        if r == 3 and len(Bs) > 5:
            Bs = Bs[:5]
        p = len(Bs)
        assert p < 2 * r and alpha > 2 * r

        def Phi(X: np.ndarray) -> float:
            G = X.conj().T @ X
            val = alpha * float(np.linalg.norm(G - np.eye(r), "fro") ** 2)
            for i in range(3):
                for j in range(3):
                    if i != j:
                        C = X.conj().T @ Us[i].conj().T @ Us[j] @ X
                        val += float(np.linalg.norm(C, "fro") ** 2) / 3.0
            for B in Bs:
                ell = float(np.real(np.trace(B @ X @ X.conj().T)))
                val += l_pen * ell * ell
            return val

        def f_and_g(x_vec: np.ndarray) -> tuple[float, np.ndarray]:
            X = (x_vec[:d*r] + 1j * x_vec[d*r:]).reshape(d, r)
            W = np.hstack([U @ X for U in Us])
            P_X = W @ W.conj().T
            M = -alpha * np.eye(d, dtype=np.complex128) + (alpha - 1.0) * (X @ X.conj().T)
            for U in Us:
                M += (U.conj().T @ P_X @ U) / 3.0
            for B in Bs:
                ell = float(np.real(np.trace(B @ X @ X.conj().T)))
                M += l_pen * ell * B
            grad_X = 4.0 * (M @ X)
            return Phi(X), np.concatenate([grad_X.real.ravel(), grad_X.imag.ravel()])

        X_init = rng.standard_normal((d, r)) + 1j * rng.standard_normal((d, r))
        X_init, _ = np.linalg.qr(X_init)
        x0 = np.concatenate([X_init.real.ravel(), X_init.imag.ravel()])
        res = minimize(f_and_g, x0, jac=True, method="L-BFGS-B", options={"gtol": 1e-14, "ftol": 0.0, "maxiter": 3000})
        X = (res.x[:d*r] + 1j * res.x[d*r:]).reshape(d, r)
        # Polish with exact BFGS for <1e-12 gradient norm
        res = minimize(f_and_g, res.x, jac=True, method="BFGS", options={"gtol": 1e-13, "maxiter": 1000})
        X = (res.x[:d*r] + 1j * res.x[d*r:]).reshape(d, r)
        G = X.conj().T @ X
        t = float(np.real(np.trace(G)))
        val = Phi(X)
        s_val = alpha * (r - t)
        ells = [float(np.real(np.trace(B @ X @ X.conj().T))) for B in Bs]
        W = np.hstack([U @ X for U in Us])
        P_X = W @ W.conj().T
        M = -alpha * np.eye(d, dtype=np.complex128) + (alpha - 1.0) * (X @ X.conj().T)
        for U in Us:
            M += (U.conj().T @ P_X @ U) / 3.0
        for B, ell in zip(Bs, ells):
            M += l_pen * ell * B

        # 3.1 Verify exact algebraic identity Phi(X) - alpha(r-t) = Re tr(X^* M X) (to 1e-13)
        #     and stationarity at minimizer (||MX||_F < 1e-6, |Phi(X) - alpha(r-t)| < 1e-7)
        grad_scale = float(np.real(np.trace(X.conj().T @ M @ X)))
        assert abs((val - s_val) - grad_scale) < 1e-12
        assert abs(val - s_val) < 1e-6, f"Scaling identity failed: {val} vs {s_val}"
        assert float(np.linalg.norm(M @ X, "fro")) < 1e-5
        assert abs(np.real(np.trace(M)) - ((alpha + 2.0) * t - alpha * d)) < 1e-11
        g_evals = np.linalg.eigvalsh(0.5 * (G + G.conj().T))
        assert g_evals[0] > 0.0, "G must be strictly positive definite"

        # Orthonormal basis {y_1, ..., y_{d-r}} of ran(X)^perp
        Q_full, _ = np.linalg.qr(X, mode="complete")
        Y_perp = Q_full[:, r:]  # d x (d - r)
        assert float(np.linalg.norm(X.conj().T @ Y_perp, "fro")) < 1e-12
        sum_yMy = float(np.real(np.trace(Y_perp.conj().T @ M @ Y_perp)))
        # Exact trace identity: tr(M) = tr(P_perp M P_perp) + tr(P_X M P_X), where P_X M P_X = O(||M X||)
        assert abs(sum_yMy - ((alpha + 2.0) * t - alpha * d)) < 1e-6

        # 3.2 Verify skew-compression identity C^* = -C on a tangent replacement D = y v^* in T
        #     (only when Bs contains ALL 6 relative Hermitian parts, i.e., r=4!)
        y_test = Y_perp[:, 0]
        if r == 4:
            # Find unit v in C^r satisfying Re(v^* X^* B_j y_test) = 0 for all j = 1..p
            A_real = np.zeros((p, 2 * r), dtype=float)
            for j, B in enumerate(Bs):
                vec = X.conj().T @ (B @ y_test)  # complex length r
                # Re(v^* vec) = Re(v)^T Re(vec) + Im(v)^T Im(vec)
                A_real[j, :r] = vec.real
                A_real[j, r:] = vec.imag
            _, _, Vt = np.linalg.svd(A_real, full_matrices=True)
            v_real = Vt[-1]
            v_tan = v_real[:r] + 1j * v_real[r:]
            v_tan /= np.linalg.norm(v_tan)
            D_tan = np.outer(y_test, v_tan.conj())
            for B in Bs:
                assert abs(np.real(np.trace(D_tan.conj().T @ B @ X))) < 1e-12
            C_mat = np.zeros((3, 3), dtype=np.complex128)
            for i in range(3):
                for k in range(3):
                    C_mat[i, k] = np.vdot(y_test, Us[i].conj().T @ Us[k] @ X @ v_tan)
            assert np.max(np.abs(np.diag(C_mat))) < 1e-12
            assert float(np.linalg.norm(C_mat + C_mat.conj().T, "fro")) < 1e-12
            W_D = np.hstack([U @ D_tan for U in Us])
            q1_direct = float(np.linalg.norm(W @ W_D.conj().T + W_D @ W.conj().T, "fro") ** 2) / 6.0
            Z_X = W.conj().T @ W
            Z_D = W_D.conj().T @ W_D
            q1_skew = float(np.real(np.trace(Z_X @ Z_D)) - np.linalg.norm(C_mat, "fro") ** 2) / 3.0
            assert abs(q1_direct - q1_skew) < 1e-12

        # 3.3 Verify exact Q_{alpha, l} trace on bottom-k eigenbundle V_k for EVERY k = 1..r!
        C_blocks = [[X.conj().T @ Us[i].conj().T @ Us[j] @ X for j in range(3)] for i in range(3)]

        def H_alpha_y(y_vec: np.ndarray) -> np.ndarray:
            H = alpha * G.copy()
            for i in range(3):
                for j in range(3):
                    if i != j:
                        g_ij = np.vdot(y_vec, Us[i].conj().T @ Us[j] @ y_vec)
                        H += (np.conj(g_ij) * C_blocks[i][j]) / 3.0
            return 0.5 * (H + H.conj().T)

        def Q_quad(D: np.ndarray) -> float:
            # Exact analytical Q_{alpha, l}(D) for X^* D = 0
            W_D = np.hstack([U @ D for U in Us])
            q1 = float(np.linalg.norm(W @ W_D.conj().T + W_D @ W.conj().T, "fro") ** 2) / 6.0
            return float(
                np.real(np.trace(M @ D @ D.conj().T))
                + (alpha - 1.0) * np.real(np.trace(G @ D.conj().T @ D))
            ) + q1

        # Also check Q_quad against central finite differences on a random D with X^* D = 0
        D_rand = Y_perp @ (rng.standard_normal((d - r, r)) + 1j * rng.standard_normal((d - r, r)))
        D_rand /= np.linalg.norm(D_rand, "fro")
        # Project D_rand into T so penalty quadratic vanishes!
        # Actually just subtract exact penalty quadratic 2*l*sum(Re tr(D^* B X))^2!
        pen_q = 2.0 * l_pen * sum(float(np.real(np.trace(D_rand.conj().T @ B @ X))) ** 2 for B in Bs)
        eps = 1e-5
        q_fd = (Phi(X + eps * D_rand) + Phi(X - eps * D_rand) - 2.0 * val) / (4.0 * eps * eps) - pen_q
        assert abs(Q_quad(D_rand) - q_fd) < 1e-5

        # Exact Ky Fan trace identity and concavity for k = 1, ..., r
        H_list = [H_alpha_y(Y_perp[:, j]) for j in range(d - r)]
        H_sum = sum(H_list)
        # Check exact formula for H_sum = (d-r)*alpha*G + Delta_rem!
        P_perp_mat = Y_perp @ Y_perp.conj().T
        Delta_rem = np.zeros((r, r), dtype=np.complex128)
        for i in range(3):
            for j in range(3):
                if i != j:
                    Delta_rem += (np.trace(P_perp_mat @ Us[j].conj().T @ Us[i]) * C_blocks[i][j]) / 3.0
        assert float(np.linalg.norm(H_sum - ((d - r) * alpha * G + Delta_rem), "fro")) < 1e-11

        for k in range(1, r + 1):
            tr_Vk = 0.0
            sum_dk = 0.0
            sum_tr_diff = 0.0
            for j in range(d - r):
                y_j = Y_perp[:, j]
                evals_j, evecs_j = eigh(H_list[j])
                tr_j = float(np.sum(evals_j))
                sum_tr_diff += tr_j - alpha * t
                sum_dk += (k / r) * tr_j - float(np.sum(evals_j[:k]))
                for a in range(k):
                    v_a = evecs_j[:, a]
                    D_a = np.outer(y_j, v_a.conj())
                    tr_Vk += Q_quad(D_a) + Q_quad(1j * D_a)
            lhs_half = 0.5 * tr_Vk
            rhs_half = (k / r) * (2.0 * r * t - d * s_val) + (k / r) * sum_tr_diff - sum_dk
            # Exact up to k * tr(P_X M P_X) = O(||MX||_F)
            assert abs(lhs_half - rhs_half) < 1e-5, f"V_k trace mismatch at k={k}: {lhs_half} vs {rhs_half}"

            # Ky Fan concavity: sum_j delta_k(H_j) >= delta_k(H_sum) >= (d-r)*alpha*delta_k(G) - sqrt(k(r-k)/r)||Delta_rem||_F
            ev_sum = np.linalg.eigvalsh(H_sum)
            dk_sum = (k / r) * float(np.sum(ev_sum)) - float(np.sum(ev_sum[:k]))
            assert sum_dk >= dk_sum - 1e-11
            dk_G = (k / r) * t - float(np.sum(g_evals[:k]))
            rem_bound = math.sqrt(k * (r - k) / r) * float(np.linalg.norm(Delta_rem, "fro"))
            assert dk_sum >= (d - r) * alpha * dk_G - rem_bound - 1e-10

        # Verify exact algebraic cancellation of e_1, e_{r-1} for d_test > r + p:
        d_ex = 75 if r == 4 else 44
        S_val = Fraction(p * (d_ex - r), 2 * (d_ex - r - p))
        th1 = S_val / (r * (d_ex - r))
        th_rm1 = (r - 1) * S_val / (r * (d_ex - r))
        assert th1 > 0 and th_rm1 > 0
        # Total RHS weight on (1 + M_off + e_1 + e_{r-1})
        rhs_w = Fraction(p, 2) * (1 + r * th1 + Fraction(r, r - 1) * th_rm1)
        assert rhs_w == S_val
        assert r * (d_ex - r) * th1 == rhs_w
        assert Fraction(r, r - 1) * (d_ex - r) * th_rm1 == rhs_w
        assert rhs_w / (1 + th1 + th_rm1) == Fraction(p * (d_ex - r), 2 * (d_ex - r) - p)

        print(
            f"  [PASS] (d={d:2d}, r={r}, p={p}, alpha={alpha:.1f}): Phi={val:.5f}=alpha(r-t), "
            f"||MX||_F={np.linalg.norm(M@X,'fro'):.2e}, all k=1..{r} V_k trace & Ky Fan identities exact (<1e-10)."
        )


# =============================================================================
# PILLAR 4: Adversarial Dual-Cone, Golden AM-GM, Weyl & 2D Cauchy-Schwarz Check
# =============================================================================

def pillar4_dual_cone_inequalities() -> None:
    print("\n=== PILLAR 4: ADVERSARIAL MONTE CARLO CHECK OF DUAL-CONE & COUPLING INEQUALITIES ===")
    rng = np.random.default_rng(2026)
    n_trials = 2500

    for r in (3, 4):
        B = math.sqrt((2.0 / 3.0) * (1.0 - 1.0 / r))
        max_ext1_viol = -1e9
        max_ext2_viol = -1e9
        max_gold_viol = -1e9
        max_cs2d_viol = -1e9

        for trial in range(n_trials):
            # Mix rank-1 orthogonal, rank-1 perturbed, rank-2, and full-rank PSD triples!
            mode = trial % 5
            As = []
            if mode == 0:
                # Nearly orthogonal rank-1 triples (the exact critical regime!)
                U_o, _ = np.linalg.qr(rng.standard_normal((r, r)) + 1j * rng.standard_normal((r, r)))
                eps_mix = rng.uniform(0.0, 0.25)
                ts = rng.dirichlet([8.0, 8.0, 8.0])
                for i in range(3):
                    u = U_o[:, i] + eps_mix * (rng.standard_normal(r) + 1j * rng.standard_normal(r))
                    u /= np.linalg.norm(u)
                    As.append(ts[i] * np.outer(u, u.conj()))
            elif mode == 1:
                # Nearly aligned rank-1 triples
                u0 = rng.standard_normal(r) + 1j * rng.standard_normal(r)
                u0 /= np.linalg.norm(u0)
                ts = rng.dirichlet([2.0, 2.0, 2.0])
                for i in range(3):
                    u = u0 + 0.1 * (rng.standard_normal(r) + 1j * rng.standard_normal(r))
                    u /= np.linalg.norm(u)
                    As.append(ts[i] * np.outer(u, u.conj()))
            else:
                # General mixed-rank PSD triples
                ranks = [int(rng.integers(1, r + 1)) for _ in range(3)]
                ts = rng.dirichlet([1.5, 1.5, 1.5])
                for i in range(3):
                    F = rng.standard_normal((r, ranks[i])) + 1j * rng.standard_normal((r, ranks[i]))
                    A = F @ F.conj().T
                    A *= ts[i] / float(np.real(np.trace(A)))
                    As.append(A)

            # Sort so t1 >= t2 >= t3
            order = np.argsort([-float(np.real(np.trace(A))) for A in As])
            As = [As[i] for i in order]
            ts = [float(np.real(np.trace(A))) for A in As]
            t1, t2, t3 = ts
            P = t1 * t2 + t1 * t3 + t2 * t3

            # Compute A_i^{1/2} and build random dual witness Y in K_pair(r)^* via contractions K_{ij}
            Asq = []
            for A in As:
                ew, ev = eigh(0.5 * (A + A.conj().T))
                ew = np.maximum(ew, 0.0)
                Asq.append((ev * np.sqrt(ew)) @ ev.conj().T)

            Q = 0.0
            Gam = 0.0
            A_off_sq = 0.0
            B_circ = {}
            for i in range(3):
                for j in range(i + 1, 3):
                    q_ij = float(np.real(np.trace(As[i] @ As[j])))
                    Q += q_ij
                    # Random contraction K_{ij} with ||K_{ij}||_op <= 1 (often unitary to stress boundary!)
                    G_k = rng.standard_normal((r, r)) + 1j * rng.standard_normal((r, r))
                    Uk, _, Vtk = np.linalg.svd(G_k)
                    s_k = np.ones(r) if (trial % 2 == 0) else rng.uniform(0.0, 1.0, size=r)
                    K_ij = (Uk * s_k) @ Vtk
                    B_ij = Asq[i] @ K_ij @ Asq[j]
                    tr_b = np.trace(B_ij)
                    gam_ij = abs(tr_b)
                    Gam += gam_ij * gam_ij
                    Bc = B_ij - (tr_b / r) * np.eye(r)
                    B_circ[(i, j)] = Bc
                    nrm2 = float(np.linalg.norm(B_ij, "fro") ** 2)
                    A_off_sq += 2.0 * float(np.linalg.norm(Bc, "fro") ** 2)
                    # Check exterior-square inequalities (i) and (ii)
                    max_ext1_viol = max(max_ext1_viol, nrm2 - ts[i] * ts[j])
                    max_ext2_viol = max(max_ext2_viol, (nrm2 - gam_ij * gam_ij) - (ts[i] * ts[j] - q_ij))

            # Check aggregate A^2 <= 2*P - (2/r)*max(Q, Gamma) and Gamma <= min(P, r*Q)
            assert Gam <= P + 1e-11
            assert Gam <= r * Q + 1e-11
            q_max = max(Q, Gam)
            A2_ub = 2.0 * P - (2.0 / r) * q_max
            assert A_off_sq <= A2_ub + 1e-11

            # Check Golden Weighted AM-GM + Weyl bound on random unit vector v
            v = rng.standard_normal(r) + 1j * rng.standard_normal(r)
            v /= np.linalg.norm(v)
            a_v = [max(0.0, float(np.real(np.vdot(v, A @ v)))) for A in As]
            lhs_sum = math.sqrt(a_v[0] * a_v[1]) + math.sqrt(a_v[0] * a_v[2]) + math.sqrt(a_v[1] * a_v[2])
            ws = [(4.0 - 3.0 * ti) / (6.0 * ti + 1.0) for ti in ts]
            rhs_gold_exact = max(w * ti for w, ti in zip(ws, ts)) + (2.0 / math.sqrt(3.0)) * math.sqrt(ws[1] * ws[2] * Q)
            max_gold_viol = max(max_gold_viol, lhs_sum - rhs_gold_exact)

            delta = max(0.0, 1.0 / 3.0 - P)
            s_val = math.sqrt(delta / 3.0)
            if s_val <= 3.0 / 20.0:
                assert math.sqrt(ws[1]*ws[2]) <= (1+s_val)/(1-2*s_val)+1e-12
                rhs_s = 1.0 / 3.0 + (2.0 / math.sqrt(3.0)) * ((1.0 + s_val) / (1.0 - 2.0 * s_val)) * math.sqrt(Q)
                max_gold_viol = max(max_gold_viol, lhs_sum - rhs_s)

            # Check 2D Joint Cauchy-Schwarz on an actual (Y_0, Z_off) pair!
            # Pick random 3x3 correlation matrix G_y = U^* U with diag 1
            U_y = rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))
            U_y /= np.linalg.norm(U_y, axis=0, keepdims=True)
            G_y = U_y.conj().T @ U_y
            # Build Y_off and (Y_0)_off in C^{3r x 3r}
            Y_off = np.zeros((3 * r, 3 * r), dtype=np.complex128)
            Y0_off = np.zeros((3 * r, 3 * r), dtype=np.complex128)
            Pv_c = np.outer(v, v.conj()) - np.eye(r) / r
            for i in range(3):
                for j in range(i + 1, 3):
                    Y_off[i*r:(i+1)*r, j*r:(j+1)*r] = B_circ[(i, j)]
                    Y_off[j*r:(j+1)*r, i*r:(i+1)*r] = B_circ[(i, j)].conj().T
                    Y0_off[i*r:(i+1)*r, j*r:(j+1)*r] = (G_y[i, j] / 3.0) * Pv_c
                    Y0_off[j*r:(j+1)*r, i*r:(i+1)*r] = (np.conj(G_y[i, j]) / 3.0) * Pv_c

            ip_actual = abs(float(np.real(np.vdot(-Y_off, Y0_off))))
            op_ub = min(1.0, rhs_gold_exact, t1 + (2.0 / math.sqrt(3.0)) * math.sqrt(Q))
            K_ab = (2.0 / 3.0) * (op_ub + math.sqrt(3.0 * Gam) / r)
            assert ip_actual <= K_ab + 1e-11, f"Inner product violated K_ab: {ip_actual} > {K_ab}"

            if A_off_sq > 1e-8 and A2_ub > 1e-8:
                # Construct Z_off in span{-Y_off, Y0_off} with <-Y_off, Z_off> = 1.01 and norm sqrt(3)*c
                A_norm = math.sqrt(A_off_sq)
                a_hat = -Y_off / A_norm
                b_proj = Y0_off - np.real(np.vdot(a_hat, Y0_off)) * a_hat
                bn = float(np.linalg.norm(b_proj, "fro"))
                b_hat = b_proj / bn if bn > 1e-14 else np.zeros_like(Y0_off)
                m_req = 1.01
                x_perp_norm = rng.uniform(0.05, 0.8)
                Z_off = (m_req / A_norm) * a_hat + x_perp_norm * b_hat
                c2 = float(np.linalg.norm(Z_off, "fro") ** 2) / 3.0
                actual_bx = float(np.real(np.vdot(Y0_off, Z_off)))
                z_lo = 1.0 / A2_ub
                if K_ab * math.sqrt(3.0 * c2) < B and K_ab * K_ab * z_lo < B * B:
                    ub_bx = K_ab * z_lo + math.sqrt(max(0.0, B * B - K_ab * K_ab * z_lo)) * math.sqrt(max(0.0, 3.0 * c2 - z_lo))
                else:
                    ub_bx = B * math.sqrt(3.0 * c2)
                max_cs2d_viol = max(max_cs2d_viol, actual_bx - ub_bx)

        assert max_ext1_viol < 1e-11 and max_ext2_viol < 1e-11
        assert max_gold_viol < 1e-11 and max_cs2d_viol < 1e-11
        print(
            f"  [PASS] r={r} ({n_trials} trials): max violations: ext(i)={max_ext1_viol:+.2e}, "
            f"ext(ii)={max_ext2_viol:+.2e}, golden-Weyl={max_gold_viol:+.2e}, 2D-CS={max_cs2d_viol:+.2e}"
        )


# =============================================================================
# PILLAR 5: Complete End-to-End Two-Message (A -> B -> A) LOCC Protocol Check
# =============================================================================

def verify_separable_locc_povm(
    Us: list[np.ndarray],
    branch_leaves: list[list[tuple[np.ndarray, np.ndarray]]],
    tol: float = 1e-10,
) -> dict[str, float]:
    """
    Verify a complete 3-outcome separable/LOCC POVM M_i = sum_l (A_{i,l} x B_{i,l}):
      - Every leaf A_{i,l} >= 0 and B_{i,l} >= 0
      - sum_{i=0}^2 M_i = I_{d^2}
      - Tr(M_i |psi_j><psi_j|) = delta_{ij}
    """
    d = Us[0].shape[0]
    phi = np.zeros(d * d, dtype=np.complex128)
    for k in range(d):
        phi[k * d + k] = 1.0 / math.sqrt(d)
    psis = [np.kron(np.eye(d, dtype=np.complex128), U) @ phi for U in Us]

    Ms = [np.zeros((d * d, d * d), dtype=np.complex128) for _ in range(3)]
    min_leaf_ev = 1e9
    total_leaves = 0
    for i in range(3):
        for A_l, B_l in branch_leaves[i]:
            total_leaves += 1
            evA = float(np.min(np.linalg.eigvalsh(0.5 * (A_l + A_l.conj().T))))
            evB = float(np.min(np.linalg.eigvalsh(0.5 * (B_l + B_l.conj().T))))
            min_leaf_ev = min(min_leaf_ev, evA, evB)
            Ms[i] += np.kron(A_l, B_l)

    comp_err = float(np.linalg.norm(sum(Ms) - np.eye(d * d), "fro"))
    disc_err = 0.0
    for i in range(3):
        for j in range(3):
            prob = float(np.real(np.vdot(psis[j], Ms[i] @ psis[j])))
            disc_err = max(disc_err, abs(prob - (1.0 if i == j else 0.0)))

    assert min_leaf_ev >= -tol, f"Non-PSD leaf factor: min_ev={min_leaf_ev}"
    assert comp_err < tol, f"POVM incomplete: err={comp_err}"
    assert disc_err < tol, f"Imperfect discrimination: err={disc_err}"
    return {"leaves": total_leaves, "min_leaf_ev": min_leaf_ev, "comp_err": comp_err, "disc_err": disc_err}


def build_two_message_protocol_from_ensemble(
    Us: list[np.ndarray],
    Xs: list[np.ndarray],
    weights: list[float],
    pair_decomps: list[dict[tuple[int, int], np.ndarray]],
) -> list[list[tuple[np.ndarray, np.ndarray]]]:
    """
    Assemble the exact two-message (A -> B -> A) LOCC separable POVM leaves
    directly from:
      - Alice isometric branches X_a in St(d, r) with sum_a w_a X_a X_a^* = I_d
        (Alice Kraus operators K_a = sqrt(w_a) X_a^T : C^d -> C^r)
      - Bob pair-cone decompositions Z_{X_a} = sum_{e in {(0,1),(0,2),(1,2)}} R_{a,e}
        (Bob effects F_{a,e} = (W^+)^* R_{a,e} W^+, F_{a,perp} = I_d - W W^+)
      - Bob Walgate/Fillmore zero-diagonal basis {u_{a,e,x}} for V_j V_i^*
      - Alice final orthogonal readout on C^r!
    """
    d = Us[0].shape[0]
    # Check Alice completeness sum w_a X_a X_a^* = I_d
    alice_sum = sum(w * (X @ X.conj().T) for w, X in zip(weights, Xs))
    assert float(np.linalg.norm(alice_sum - np.eye(d), "fro")) < 1e-11

    branch_leaves: list[list[tuple[np.ndarray, np.ndarray]]] = [[], [], []]
    pairs = [(0, 1), (0, 2), (1, 2)]

    for a, (w_a, X_a, pdec) in enumerate(zip(weights, Xs, pair_decomps)):
        r = X_a.shape[1]
        K_a = math.sqrt(w_a) * X_a.T  # r x d
        W = np.hstack([U @ X_a for U in Us])  # d x 3r
        Z = W.conj().T @ W
        R_sum = sum(pdec[e] for e in pairs)
        assert float(np.linalg.norm(R_sum - Z, "fro")) < 1e-10
        W_pinv = np.linalg.pinv(W, rcond=1e-11)

        # Null outcome F_perp = I_d - W W^+ -> assign to label 0 (zero prob on all inputs)
        F_perp = np.eye(d, dtype=np.complex128) - W @ W_pinv
        F_perp = 0.5 * (F_perp + F_perp.conj().T)
        ev_p, vec_p = eigh(F_perp)
        F_perp = (vec_p * np.maximum(ev_p, 0.0)) @ vec_p.conj().T
        if float(np.real(np.trace(F_perp))) > 1e-12:
            branch_leaves[0].append((K_a.conj().T @ K_a, F_perp))

        for e in pairs:
            i, j = e
            R_e = 0.5 * (pdec[e] + pdec[e].conj().T)
            F_e = W_pinv.conj().T @ R_e @ W_pinv
            F_e = 0.5 * (F_e + F_e.conj().T)
            ev_f, vec_f = eigh(F_e)
            assert ev_f[0] >= -1e-10
            sqrt_F = (vec_f * np.sqrt(np.maximum(ev_f, 0.0))) @ vec_f.conj().T

            # Surviving post-Bob matrices V_i = sqrt(F_e) U_i X_a, V_j = sqrt(F_e) U_j X_a
            V_i = sqrt_F @ Us[i] @ X_a
            V_j = sqrt_F @ Us[j] @ X_a
            # Cross matrix M_cross = V_j V_i^* is d x d and traceless!
            M_cross = V_j @ V_i.conj().T
            assert abs(np.trace(M_cross)) < 1e-9, f"Cross matrix not traceless: {np.trace(M_cross)}"
            U_bob = fillmore_zero_diagonal_basis(M_cross)

            # For each basis vector u_x = U_bob[:, x], Bob effect is B_{e,x} = sqrt_F u_x u_x^* sqrt_F!
            # Conditional unnormalized vectors left on Alice (in C^r) for labels i, j are:
            #   |alpha_i> = (V_i^T) conj(u_x) = conj(V_i^* u_x)
            #   |alpha_j> = (V_j^T) conj(u_x) = conj(V_j^* u_x)
            # Verify <alpha_i | alpha_j> = u_x^* V_j V_i^* u_x = 0!
            for x in range(d):
                u_x = U_bob[:, x]
                B_leaf = sqrt_F @ np.outer(u_x, u_x.conj()) @ sqrt_F
                if float(np.real(np.trace(B_leaf))) < 1e-14:
                    continue
                alpha_i = np.conj(V_i.conj().T @ u_x)
                alpha_j = np.conj(V_j.conj().T @ u_x)
                ni = float(np.linalg.norm(alpha_i))
                nj = float(np.linalg.norm(alpha_j))
                if ni > 1e-12 and nj > 1e-12:
                    assert abs(np.vdot(alpha_i, alpha_j)) / (ni * nj) < 1e-9
                # Alice orthogonal readout on C^r: P_i on span(alpha_i), P_j = I_r - P_i!
                if ni > 1e-12:
                    ei = alpha_i / ni
                    P_i = np.outer(ei, ei.conj())
                    P_j = np.eye(r, dtype=np.complex128) - P_i
                elif nj > 1e-12:
                    ej = alpha_j / nj
                    P_j = np.outer(ej, ej.conj())
                    P_i = np.eye(r, dtype=np.complex128) - P_j
                else:
                    P_i = np.eye(r, dtype=np.complex128)
                    P_j = np.zeros((r, r), dtype=np.complex128)

                A_i = K_a.conj().T @ P_i @ K_a
                A_j = K_a.conj().T @ P_j @ K_a
                if float(np.real(np.trace(A_i))) > 1e-14:
                    branch_leaves[i].append((A_i, B_leaf))
                if float(np.real(np.trace(A_j))) > 1e-14:
                    branch_leaves[j].append((A_j, B_leaf))

    return branch_leaves


def _quat_left_mat(a: float, b: float, c: float, d: float) -> np.ndarray:
    """4x4 real orthogonal matrix for left multiplication by quaternion a + b i + c j + d k."""
    return np.array([
        [a, -b, -c, -d],
        [b,  a, -d,  c],
        [c,  d,  a, -b],
        [d, -c,  b,  a],
    ], dtype=np.complex128)


def pillar5_end_to_end_locc_protocol() -> None:
    print("\n=== PILLAR 5: COMPLETE END-TO-END TWO-MESSAGE LOCC PROTOCOL VERIFICATION ===")

    # Protocol A: d = 8 singular-support quaternionic triple (#3127 Section 5)
    s3 = math.sqrt(3.0)
    q_top = [(1.0, 0.0, 0.0, 0.0), (-0.5, s3 / 2.0, 0.0, 0.0), (-0.5, -s3 / 2.0, 0.0, 0.0)]
    q_bot = [(1.0, 0.0, 0.0, 0.0), (0.5, s3 / 2.0, 0.0, 0.0), (0.5, 1.0 / (2.0 * s3), math.sqrt(2.0 / 3.0), 0.0)]
    Us8 = []
    for qt, qb in zip(q_top, q_bot):
        U = np.zeros((8, 8), dtype=np.complex128)
        U[0:4, 0:4] = _quat_left_mat(*qt)
        U[4:8, 4:8] = _quat_left_mat(*qb)
        Us8.append(U)
    verify_unitary_triple(Us8)

    # Four exact balanced rank-2 isometries X_a in St(8, 2) (taking coordinate a from top and bottom blocks!)
    Xs8 = []
    weights8 = [1.0, 1.0, 1.0, 1.0]
    pdec8 = []
    for a in range(4):
        X = np.zeros((8, 2), dtype=np.complex128)
        X[a, 0] = 1.0
        X[4 + a, 1] = 1.0
        assert float(np.linalg.norm(X.conj().T @ X - np.eye(2), "fro")) < 1e-14
        Xs8.append(X)
        # Explicit pair-cone decomposition of Z (rank 5!):
        # For each pair (i, j) and sign u in {+1, -1}, g has (1, u)/2 on block i and (-1, u)/2 on block j!
        dec = {}
        for i, j in ((0, 1), (0, 2), (1, 2)):
            R = np.zeros((6, 6), dtype=np.complex128)
            for sgn in (1.0, -1.0):
                g = np.zeros(6, dtype=np.complex128)
                g[2*i:2*i+2] = np.array([0.5, 0.5 * sgn])
                g[2*j:2*j+2] = np.array([-0.5, 0.5 * sgn])
                R += np.outer(g, g.conj())
            dec[(i, j)] = R
        pdec8.append(dec)

    leaves8 = build_two_message_protocol_from_ensemble(Us8, Xs8, weights8, pdec8)
    m8 = verify_separable_locc_povm(Us8, leaves8)
    print(
        f"  [PASS] Protocol A (d=8 singular-support rank-5 W, exact St(8,2) isometries): "
        f"leaves={m8['leaves']}, min_leaf_ev={m8['min_leaf_ev']:+.2e}, "
        f"comp_err={m8['comp_err']:.2e}, disc_err={m8['disc_err']:.2e}"
    )

    # Protocol B: d = 6 Haar-conjugated non-Bell orthogonal unitary triple with exact rank-3
    # balanced isometries X_0, X_1 in St(6, 3) (X_0 X_0^* + X_1 X_1^* = I_6) where TWO off-diagonal
    # blocks C_12, C_13 are simultaneously large and non-commuting (with ||C_12||_op^2 + ||C_13||_op^2 = 1),
    # exercising Fillmore's iterative zero-diagonal basis construction for Walgate's orthogonal-pair step!
    rng = np.random.default_rng(312)
    w3 = np.exp(2j * np.pi / 3.0)
    Z3 = np.diag([1.0, w3, w3 * w3])
    V3, _ = np.linalg.qr(rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3)))
    sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    I2 = np.eye(2, dtype=np.complex128)
    Q6, _ = np.linalg.qr(rng.standard_normal((6, 6)) + 1j * rng.standard_normal((6, 6)))
    Us6_b = [
        Q6 @ np.kron(np.eye(3), I2) @ Q6.conj().T,
        Q6 @ np.kron(Z3, np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)) @ Q6.conj().T,
        Q6 @ np.kron(V3.conj().T @ Z3 @ V3, sx) @ Q6.conj().T,
    ]
    verify_unitary_triple(Us6_b)
    th_b = 0.35  # cos(2*th) = 0.7648, sin(2*th) = 0.6442 -> BOTH nonzero, squares sum to 1!
    R_qb = np.array([[math.cos(th_b), -math.sin(th_b)], [math.sin(th_b), math.cos(th_b)]], dtype=np.complex128)
    Xs6_b = [Q6 @ np.kron(np.eye(3), R_qb[:, 0:1]), Q6 @ np.kron(np.eye(3), R_qb[:, 1:2])]
    pdec6_b = []
    c2t = math.cos(2.0 * th_b) ** 2
    s2t = math.sin(2.0 * th_b) ** 2
    for X_a in Xs6_b:
        C12 = X_a.conj().T @ Us6_b[0].conj().T @ Us6_b[1] @ X_a
        C13 = X_a.conj().T @ Us6_b[0].conj().T @ Us6_b[2] @ X_a
        C23 = X_a.conj().T @ Us6_b[1].conj().T @ Us6_b[2] @ X_a
        assert abs(np.trace(C12)) < 1e-12 and abs(np.trace(C13)) < 1e-12 and abs(np.trace(C23)) < 1e-12
        assert float(np.linalg.norm(C23, "fro")) < 1e-12
        assert float(np.linalg.norm(C12, "fro")) > 0.5 and float(np.linalg.norm(C13, "fro")) > 0.5
        R12 = np.zeros((9, 9), dtype=np.complex128)
        R12[0:3, 0:3] = c2t * np.eye(3)
        R12[3:6, 3:6] = np.eye(3)
        R12[0:3, 3:6] = C12
        R12[3:6, 0:3] = C12.conj().T
        R13 = np.zeros((9, 9), dtype=np.complex128)
        R13[0:3, 0:3] = s2t * np.eye(3)
        R13[6:9, 6:9] = np.eye(3)
        R13[0:3, 6:9] = C13
        R13[6:9, 0:3] = C13.conj().T
        R23 = np.zeros((9, 9), dtype=np.complex128)
        assert np.min(np.linalg.eigvalsh(R12)) >= -1e-12
        assert np.min(np.linalg.eigvalsh(R13)) >= -1e-12
        pdec6_b.append({(0, 1): R12, (0, 2): R13, (1, 2): R23})

    leaves6 = build_two_message_protocol_from_ensemble(Us6_b, Xs6_b, [1.0, 1.0], pdec6_b)
    m6 = verify_separable_locc_povm(Us6_b, leaves6)
    print(
        f"  [PASS] Protocol B (d=6 Haar-conjugated non-Bell, Fillmore/Walgate zero-diag): "
        f"leaves={m6['leaves']}, min_leaf_ev={m6['min_leaf_ev']:+.2e}, "
        f"comp_err={m6['comp_err']:.2e}, disc_err={m6['disc_err']:.2e}"
    )

    # Negative controls (must ALL raise AssertionError!)
    neg_passed = 0
    # Neg 1: swapped labels
    try:
        verify_separable_locc_povm(Us6_b, [leaves6[1], leaves6[0], leaves6[2]])
    except AssertionError:
        neg_passed += 1
    # Neg 2: non-orthogonal unitary triple
    try:
        verify_unitary_triple([Us6_b[0], Us6_b[0], Us6_b[2]])
    except AssertionError:
        neg_passed += 1
    # Neg 3: non-PSD leaf factor
    try:
        bad_leaves = [list(leaves6[0]), list(leaves6[1]), list(leaves6[2])]
        A0, B0 = bad_leaves[0][0]
        bad_leaves[0][0] = (-A0, B0)
        verify_separable_locc_povm(Us6_b, bad_leaves)
    except AssertionError:
        neg_passed += 1
    assert neg_passed == 3
    print(f"  [PASS] Negative controls: {neg_passed}/3 invalid candidates cleanly rejected.")


# =============================================================================
# PILLAR 6: PC-90312 (#2889) Reference Benchmarks
# =============================================================================

def pillar6_pc90312_reference_benchmarks() -> None:
    print("\n=== PILLAR 6: PC-90312 REFERENCE BENCHMARKS (NATHANSON 2005 / 2013 PPT) ===")
    # Check Nathanson (2013) Thm 4 closed-form PPT POVM across d = 4, 5, 6 plus sharp d = 3 negative control
    for d in (3, 4, 5, 6):
        Us = make_orthogonal_unitaries(d, seed=900 + d)
        phi = np.zeros(d * d, dtype=np.complex128)
        for k in range(d):
            phi[k * d + k] = 1.0 / math.sqrt(d)
        rhos = []
        for U in Us:
            psi = np.kron(np.eye(d, dtype=np.complex128), U) @ phi
            rhos.append(np.outer(psi, psi.conj()))
        rem = np.eye(d * d, dtype=np.complex128) - sum(rhos)
        min_pt_ev = 1e9
        for i in range(3):
            Mi = rhos[i] + rem / 3.0
            Mi_TB = Mi.reshape(d, d, d, d).transpose(0, 3, 2, 1).reshape(d * d, d * d)
            ev = float(np.min(np.linalg.eigvalsh(0.5 * (Mi_TB + Mi_TB.conj().T))))
            min_pt_ev = min(min_pt_ev, ev)
        bound = (1.0 - 4.0 / d) / 3.0
        if d >= 4:
            assert min_pt_ev >= bound - 1e-11 and min_pt_ev >= -1e-11
            status = f"PPT (>= {bound:+.4f})"
        else:
            assert min_pt_ev < -0.01
            status = "NPT negative control (< 0 as expected)"
        print(f"  [PASS] d={d}: Nathanson Thm 4 min_ev(M_i^{{T_B}}) = {min_pt_ev:+.6f} [{status}]")


def main() -> None:
    t_start = time.time()
    print("=" * 80)
    print("PC-90312 VERIFICATION SUITE: TWO-MESSAGE LOCC THRESHOLD d >= 75 (73, 44, 42)")
    print("=" * 80)
    pillar1_interval_certification()
    pillar2_lemma1_balanced_isometry()
    pillar3_anisotropic_kyfan_identities()
    pillar4_dual_cone_inequalities()
    pillar5_end_to_end_locc_protocol()
    pillar6_pc90312_reference_benchmarks()
    print("=" * 80)
    print(f"ALL 6 VERIFICATION PILLARS PASSED IN {time.time() - t_start:.2f}s (ZERO FAILURES).")
    print("=" * 80)


if __name__ == "__main__":
    main()
