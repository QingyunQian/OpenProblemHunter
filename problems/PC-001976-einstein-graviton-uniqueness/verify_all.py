#!/usr/bin/env python3
"""
Standalone 6-stage verification suite for Physics Commons PC-1976:
"Uniqueness of the Einstein four-graviton amplitude with bounded-spin exchange" in D = 4, 5, 6.

Stages:
  Stage 1: Cyclic-vector lemma (Lemma 3) in D=5 (SO(3), dim 25) and D=6 (SO(4), dim 81):
           orbit ranks 25/25 and 81/81 + exact symbolic Clebsch-Gordan weights.
  Stage 2: Complete massless 3-graviton classification (Lemma 2(1)-(2)) over Q:
           dim=3 parity-even in general D, dim=0 parity-odd in D=5 (and D=6 trivially).
  Stage 3: First-principles symbolic massless graviton residues of f(s,u) in general D (Lemma 2(3)):
           Res_{s=0} f = |c1|^2 / (4 u^2),
           Res_{t=0} f = |c1|^2 / (4 u^2) + ((D-4)/(32(D-2))) |c2|^2 + (1/64) |c3|^2 u^2.
  Stage 4: Covariant in-plane unit vectors v_hat_i = w_i / sqrt(stu) and exact S_4 equivariance
           (Pillar 1 & Pillar 4).
  Stage 5: Zero-probability exact certification over C for all 14 quartic contact-term sectors
           (D in {5, 6}, parity in {even, odd}, k <= 6):
             rank_FP(B_identities) + rank_FP(G_gauge) == dim V_k,
           plus exact Q (Fraction) on-shell verification of the rational evaluation points.
  Stage 6: Positive control at (D=7, even, k=6) confirming dim = 1 (Lovelock contact term G).
"""

import time
from fractions import Fraction
from itertools import combinations
import numpy as np
import sympy as sp
from sympy.physics.quantum.cg import CG

t_start = time.time()

# ==============================================================================
# STAGE 1: Cyclic-Vector Lemma for SO(D-2) on (V_2 \otimes V_2)_C in D = 5, 6
# ==============================================================================
def stage_1_cyclic_vector():
    print("=" * 92)
    print("STAGE 1: Cyclic-Vector Positivity Lemma (Lemma 3) in D = 5 and D = 6")
    print("=" * 92)

    def sym2_traceless_basis(n):
        basis = []
        for i in range(n):
            for j in range(i + 1, n):
                M = np.zeros((n, n), dtype=complex)
                M[i, j] = 1.0 / np.sqrt(2)
                M[j, i] = 1.0 / np.sqrt(2)
                basis.append(M)
        for k in range(1, n):
            M = np.zeros((n, n), dtype=complex)
            for i in range(k):
                M[i, i] = 1.0
            M[k, k] = -float(k)
            M /= np.sqrt(k * (k + 1))
            basis.append(M)
        for i in range(len(basis)):
            for j in range(len(basis)):
                ip = np.trace(basis[i].conj().T @ basis[j])
                assert abs(ip - (1.0 if i == j else 0.0)) < 1e-12
        return basis

    def tensor_to_coords(M, basis):
        return np.array([np.trace(B.conj().T @ M) for B in basis], dtype=complex)

    for D in [5, 6]:
        n = D - 2
        basis = sym2_traceless_basis(n)
        dim_V2 = len(basis)
        dim_tot = dim_V2 ** 2
        ep = np.zeros(n, dtype=complex); ep[0] = 1 / np.sqrt(2); ep[1] = 1j / np.sqrt(2)
        em = np.zeros(n, dtype=complex); em[0] = 1 / np.sqrt(2); em[1] = -1j / np.sqrt(2)
        h1_0 = np.outer(em, em)
        h2_0 = np.outer(ep, ep)

        rng = np.random.default_rng(123 + D)
        orbit_vecs = []
        for _ in range(dim_tot + 30):
            A = rng.normal(size=(n, n))
            Q, _ = np.linalg.qr(A)
            if np.linalg.det(Q) < 0:
                Q[:, 0] *= -1
            c1 = tensor_to_coords(Q @ h1_0 @ Q.T, basis)
            c2 = tensor_to_coords(Q @ h2_0 @ Q.T, basis)
            orbit_vecs.append(np.kron(c1, c2))
        sv = np.linalg.svd(np.array(orbit_vecs), compute_uv=False)
        rk = int(np.sum(sv > 1e-8 * sv[0]))
        print(f"  D={D} (SO({n}), dim V_2={dim_V2}, dim V_2^2={dim_tot}): orbit rank = {rk}/{dim_tot}, min_sv/max_sv = {sv[dim_tot-1]/sv[0]:.3e}")
        assert rk == dim_tot

    expected_d5 = [sp.Rational(1, 5), sp.Rational(2, 15), sp.Rational(2, 35), sp.Rational(1, 70), sp.Rational(1, 630)]
    print("  Exact symbolic SO(3) Clebsch-Gordan weights (D=5):")
    for L, exp_w in enumerate(expected_d5):
        cg_val = sp.simplify(CG(2, -2, 2, 2, L, 0).doit())
        w = sp.simplify(cg_val**2 / (2 * L + 1))
        print(f"    L={L}: <2,-2; 2,+2 | {L},0> = {cg_val}, |CG|^2/(2L+1) = {w}")
        assert w == exp_w and cg_val != 0

    expected_d6 = [sp.Rational(1, 3), sp.Rational(1, 6), sp.Rational(1, 30)]
    print("  Exact symbolic SU(2) Clebsch-Gordan weights for SO(4) = (SU(2)_L x SU(2)_R)/Z_2 (D=6):")
    for j, exp_w in enumerate(expected_d6):
        cg_val = sp.simplify(CG(1, -1, 1, 1, j, 0).doit())
        w = sp.simplify(cg_val**2 / (2 * j + 1))
        print(f"    j={j}: <1,-1; 1,+1 | {j},0> = {cg_val}, |CG|^2/(2j+1) = {w}")
        assert w == exp_w and cg_val != 0
    print("  STAGE 1 PASSED\n")


# ==============================================================================
# STAGE 2: Exact Q Classification of Massless 3-Graviton Couplings (Lemma 2(1)-(2))
# ==============================================================================
def stage_2_three_graviton():
    print("=" * 92)
    print("STAGE 2: Complete Massless 3-Graviton Classification over Q (Lemma 2(1)-(2))")
    print("=" * 92)

    a1, a2, a3, b12, b13, b23 = sp.symbols("a1 a2 a3 b12 b13 b23")
    eps1, eps2, eps3 = sp.symbols("eps1 eps2 eps3")

    def gs1(e): return e.subs({b12: b12 - eps1 * a2, b13: b13 + eps1 * a3})
    def gs2(e): return e.subs({b12: b12 + eps2 * a1, b23: b23 - eps2 * a3})
    def gs3(e): return e.subs({b13: b13 - eps3 * a1, b23: b23 + eps3 * a2})
    def swap12(e): return e.subs({a1: -a2, a2: -a1, a3: -a3, b13: b23, b23: b13}, simultaneous=True)
    def cyc123(e): return e.subs({a1: a2, a2: a3, a3: a1, b12: b23, b23: b13, b13: b12}, simultaneous=True)

    # Parity-even (degree 2 in each e_i)
    mon2 = []
    for n12 in range(3):
        for n13 in range(3):
            for n23 in range(3):
                m1, m2, m3 = 2 - n12 - n13, 2 - n12 - n23, 2 - n13 - n23
                if m1 >= 0 and m2 >= 0 and m3 >= 0:
                    mon2.append(b12**n12 * b13**n13 * b23**n23 * a1**m1 * a2**m2 * a3**m3)
    c = sp.symbols(f"c0:{len(mon2)}")
    P2 = sum(c[i] * mon2[i] for i in range(len(mon2)))
    eqs2 = []
    for diff in [gs1(P2) - P2, gs2(P2) - P2, gs3(P2) - P2, swap12(P2) - P2, cyc123(P2) - P2]:
        eqs2.extend(sp.Poly(sp.expand(diff), a1, a2, a3, b12, b13, b23, eps1, eps2, eps3).coeffs())
    sol2 = list(sp.linsolve(eqs2, c))[0]
    free2 = sorted(sol2.free_symbols, key=str)
    print(f"  Parity-even 3-graviton space (general D): dim = {len(free2)}")
    for f in free2:
        sub = {v: (1 if v == f else 0) for v in free2}
        print("    Basis:", sp.factor(P2.subs(dict(zip(c, [s.subs(sub) for s in sol2])))))
    assert len(free2) == 3

    # D=5 parity-odd (O5 * P1, with P1 linear in each e_i, S_3-symmetric, gauge-invariant)
    mon1 = []
    for n12 in range(2):
        for n13 in range(2):
            for n23 in range(2):
                m1, m2, m3 = 1 - n12 - n13, 1 - n12 - n23, 1 - n13 - n23
                if m1 >= 0 and m2 >= 0 and m3 >= 0:
                    mon1.append(b12**n12 * b13**n13 * b23**n23 * a1**m1 * a2**m2 * a3**m3)
    d = sp.symbols(f"d0:{len(mon1)}")
    P1 = sum(d[i] * mon1[i] for i in range(len(mon1)))
    eqs1_sym, eqs1_asym = [], []
    for diff in [gs1(P1) - P1, gs2(P1) - P1, gs3(P1) - P1, cyc123(P1) - P1]:
        coeffs = sp.Poly(sp.expand(diff), a1, a2, a3, b12, b13, b23, eps1, eps2, eps3).coeffs()
        eqs1_sym.extend(coeffs)
        eqs1_asym.extend(coeffs)
    eqs1_sym.extend(sp.Poly(sp.expand(swap12(P1) - P1), a1, a2, a3, b12, b13, b23).coeffs())
    eqs1_asym.extend(sp.Poly(sp.expand(swap12(P1) + P1), a1, a2, a3, b12, b13, b23).coeffs())
    dim_sym = len(list(sp.linsolve(eqs1_sym, d))[0].free_symbols)
    dim_asym = len(list(sp.linsolve(eqs1_asym, d))[0].free_symbols)
    print(f"  D=5 parity-odd 3-graviton (O5 * S_3-sym P1): dim = {dim_sym} (control S_3-antisym YM/F^3: dim = {dim_asym})")
    assert dim_sym == 0 and dim_asym == 2
    print("  STAGE 2 PASSED\n")


# ==============================================================================
# STAGE 3: First-Principles Symbolic Massless Graviton Residues in General D
# ==============================================================================
def stage_3_massless_residues():
    print("=" * 92)
    print("STAGE 3: Exact Symbolic Massless Graviton Residues of f(s, u) in General D (Lemma 2(3))")
    print("=" * 92)

    D, c1, c2, c3, c1b, c2b, c3b, a, b = sp.symbols("D c1 c2 c3 c1b c2b c3b a b")
    eta4 = sp.diag(-1, 1, 1, 1)
    dot4 = lambda x, y: sp.simplify((x.T * eta4 * y)[0, 0])

    def get_T(pa, pb, ea, eb, k1, k2, k3):
        vA1 = dot4(ea, eb) * pa - dot4(pa, eb) * ea + dot4(pb, ea) * eb
        vA2 = -dot4(pb, ea) * dot4(pa, eb) * pa
        return k1 * (vA1 * vA1.T) + sp.Rational(1, 2) * k2 * (vA1 * vA2.T + vA2 * vA1.T) + k3 * (vA2 * vA2.T)

    def sew_T(TL, TR):
        return sp.simplify((TL * eta4 * TR * eta4).trace() - sp.Rational(1, 1) / (D - 2) * (TL * eta4).trace() * (TR * eta4).trace())

    def spinor_to_vec(lam, tlam):
        p00, p01 = lam[0] * tlam[0], lam[0] * tlam[1]
        p10, p11 = lam[1] * tlam[0], lam[1] * tlam[1]
        return sp.Matrix([(p00 + p11) / 2, (p01 + p10) / 2, sp.I * (p01 - p10) / 2, (p00 - p11) / 2])

    def ang(l1, l2): return l1[0] * l2[1] - l1[1] * l2[0]
    def sqr(t1, t2): return t1[0] * t2[1] - t1[1] * t2[0]
    def pol_p(lam, tlam, rl): return sp.sqrt(2) * spinor_to_vec(rl, tlam) / ang(rl, lam)
    def pol_m(lam, tlam, rt): return sp.sqrt(2) * spinor_to_vec(lam, rt) / sqr(tlam, rt)

    ref_l, ref_t = [sp.Integer(3), sp.Integer(7)], [sp.Integer(5), sp.Integer(11)]

    # t = 0 kinematics (s = -a*b, t = 0, u = a*b, <23>^4[14]^4 = a^4 b^4)
    l1, l4, l2, l3 = [1, 0], [1, 0], [1, a], [0, -a]
    t2, t3, t1, t4 = [1, 0], [1, 0], [-1, b], [0, -b]
    p1, p2, p3, p4 = [spinor_to_vec(l, t) for l, t in [(l1, t1), (l2, t2), (l3, t3), (l4, t4)]]
    assert p1 + p2 + p3 + p4 == sp.zeros(4, 1)
    u_t = sp.simplify(-2 * dot4(p1, p3))
    e1, e2, e3, e4 = pol_p(l1, t1, ref_l), pol_m(l2, t2, ref_t), pol_m(l3, t3, ref_t), pol_p(l4, t4, ref_l)
    for pi, ei in [(p1, e1), (p2, e2), (p3, e3), (p4, e4)]:
        assert dot4(pi, pi) == 0 and dot4(ei, ei) == 0 and dot4(pi, ei) == 0
    pref_t = sp.simplify(ang(l2, l3)**4 * sqr(t1, t4)**4)
    res_t = sp.simplify(sew_T(get_T(p2, p3, e2, e3, c1, c2, c3), get_T(p1, p4, e1, e4, c1b, c2b, c3b)) / pref_t)
    expected_t = c1 * c1b / (4 * u_t**2) + (D - 4) / (32 * (D - 2)) * c2 * c2b + c3 * c3b * u_t**2 / 64
    assert sp.simplify(res_t - expected_t) == 0
    print(f"  t=0 residue weight (u = {u_t}): {sp.factor(res_t)}")
    print("    Exact match with |c1|^2/(4 u^2) + ((D-4)/(32(D-2))) |c2|^2 + (1/64) |c3|^2 u^2: YES")

    # s = 0 kinematics (s = 0, t = a*b, u = -a*b, <23>^4[14]^4 = a^4 b^4)
    l1s, l2s, l3s, l4s = [1, 0], [1, 0], [1, a], [0, -a]
    t3s, t4s, t1s, t2s = [1, 0], [1, 0], [-1, b], [0, -b]
    p1s, p2s, p3s, p4s = [spinor_to_vec(l, t) for l, t in [(l1s, t1s), (l2s, t2s), (l3s, t3s), (l4s, t4s)]]
    assert p1s + p2s + p3s + p4s == sp.zeros(4, 1)
    u_s = sp.simplify(-2 * dot4(p1s, p3s))
    e1s, e2s, e3s, e4s = pol_p(l1s, t1s, ref_l), pol_m(l2s, t2s, ref_t), pol_m(l3s, t3s, ref_t), pol_p(l4s, t4s, ref_l)
    pref_s = sp.simplify(ang(l2s, l3s)**4 * sqr(t1s, t4s)**4)
    res_s = sp.simplify(sew_T(get_T(p1s, p2s, e1s, e2s, c1, c2, c3), get_T(p3s, p4s, e3s, e4s, c1b, c2b, c3b)) / pref_s)
    expected_s = c1 * c1b / (4 * u_s**2)
    assert sp.simplify(res_s - expected_s) == 0
    print(f"  s=0 residue weight (u = {u_s}): {sp.factor(res_s)}")
    print("    Exact match with |c1|^2/(4 u^2): YES")
    print("  STAGE 3 PASSED\n")


# ==============================================================================
# STAGE 4: Covariant In-Plane Unit Vectors & S_4 Equivariance
# ==============================================================================
def stage_4_covariant_vectors():
    print("=" * 92)
    print("STAGE 4: Covariant Unit In-Plane Vectors v_hat_i = w_i / sqrt(stu) & S_4 Equivariance")
    print("=" * 92)

    s, t = sp.symbols("s t")
    u = -s - t
    G_p = sp.Matrix([[0, -s / 2, -u / 2], [-s / 2, 0, -t / 2], [-u / 2, -t / 2, 0]])
    dot_p = lambda v, w: sp.simplify((sp.Matrix(v).T * G_p * sp.Matrix(w))[0, 0])
    p_vecs = [sp.Matrix([1, 0, 0]), sp.Matrix([0, 1, 0]), sp.Matrix([0, 0, 1]), sp.Matrix([-1, -1, -1])]
    w_vecs = [
        u * p_vecs[1] - s * p_vecs[2],
        t * p_vecs[0] - s * p_vecs[2],
        t * p_vecs[0] - u * p_vecs[1],
        u * p_vecs[0] - t * p_vecs[1],
    ]
    stu = sp.expand(s * t * u)
    for i in range(4):
        assert dot_p(w_vecs[i], p_vecs[i]) == 0
        assert sp.simplify(dot_p(w_vecs[i], w_vecs[i]) - stu) == 0
    print("  Verified w_i . p_i = 0 and w_i^2 = s*t*u identically for all i = 1, 2, 3, 4.")

    for name, perm in [("(12)", [1, 0, 2, 3]), ("(23)", [0, 2, 1, 3]), ("(34)", [0, 1, 3, 2])]:
        sp_v = sp.simplify(-2 * dot_p(p_vecs[perm[0]], p_vecs[perm[1]]))
        tp_v = sp.simplify(-2 * dot_p(p_vecs[perm[1]], p_vecs[perm[2]]))
        up_v = sp.simplify(-2 * dot_p(p_vecs[perm[0]], p_vecs[perm[2]]))
        pp = [p_vecs[perm[k]] for k in range(4)]
        wp = [up_v * pp[1] - sp_v * pp[2], tp_v * pp[0] - sp_v * pp[2], tp_v * pp[0] - up_v * pp[1], up_v * pp[0] - tp_v * pp[1]]
        signs = []
        for i in range(4):
            j = perm[i]
            found = None
            for sgn in (1, -1):
                M2 = sp.Matrix.hstack(sp.simplify(wp[i] - sgn * w_vecs[j]), p_vecs[j])
                if all(sp.simplify(M2.extract([a, b], [0, 1]).det()) == 0 for a, b in [(0, 1), (0, 2), (1, 2)]):
                    found = sgn
                    break
            assert found is not None
            signs.append(found)
        print(f"  Generator {name}: w_i -> sgn * w_{{perm(i)}} (mod p_{{perm(i)}}), signs = {signs}")
    print("  STAGE 4 PASSED\n")


# ==============================================================================
# STAGES 5 & 6: Zero-Probability Certification Over C (D=5,6, k<=6) + D=7 Control
# ==============================================================================
P_MOD = 1000003


def inv_mod(a):
    return pow(int(a) % P_MOD, P_MOD - 2, P_MOD)


def dot_m(D, a, b):
    res = (-(a[0] * b[1] + a[1] * b[0]) + a[2] * b[2] - a[3] * b[3]) % P_MOD
    for k in range(4, D):
        res = (res + a[k] * b[k]) % P_MOD
    return int(res % P_MOD)


def det_mod(M):
    n = M.shape[0]
    A = M.copy() % P_MOD
    det = 1
    for i in range(n):
        piv = -1
        for r in range(i, n):
            if A[r, i] != 0:
                piv = r
                break
        if piv == -1:
            return 0
        if piv != i:
            A[[i, piv]] = A[[piv, i]]
            det = (-det) % P_MOD
        val = int(A[i, i])
        det = (det * val) % P_MOD
        inv = inv_mod(val)
        for r in range(i + 1, n):
            if A[r, i] != 0:
                fac = (int(A[r, i]) * inv) % P_MOD
                A[r, i:] = (A[r, i:] - fac * A[i, i:]) % P_MOD
    return int(det % P_MOD)


def make_point_mod(D, rng):
    while True:
        m = int(rng.integers(2, 50))
        n = int(rng.integers(1, m))
        a, b, c = m * m - n * n, 2 * m * n, m * m + n * n
        if a % P_MOD != 0 and b % P_MOD != 0 and c % P_MOD != 0:
            break
    s_v = (c * c) % P_MOD
    t_v = (-a * a) % P_MOD
    u_v = (-b * b) % P_MOD
    q_v = (a * b * inv_mod(c)) % P_MOD
    inv2, invs, invq = inv_mod(2), inv_mod(s_v), inv_mod(q_v)
    ps = np.zeros((4, D), dtype=np.int64)
    ps[0, 0] = 1
    ps[1, 1] = (s_v * inv2) % P_MOD
    ps[2, 0], ps[2, 1], ps[2, 2] = (t_v * invs) % P_MOD, (u_v * inv2) % P_MOD, q_v
    ps[3, 0], ps[3, 1], ps[3, 2] = (u_v * invs) % P_MOD, (t_v * inv2) % P_MOD, (-q_v) % P_MOD
    vs = np.zeros((4, D), dtype=np.int64)
    vs[0, 2] = 1
    vs[1, 2] = 1
    vs[2, 0], vs[2, 2] = (2 * t_v * invs * invq) % P_MOD, 1
    vs[3, 1], vs[3, 2] = (-t_v * invq) % P_MOD, 1
    es = np.zeros((4, D), dtype=np.int64)
    for i in range(4):
        rs = [int(rng.integers(-20, 21)) for _ in range(D - 4)]
        sum_r2 = sum(r * r for r in rs) % P_MOD
        sgn = 1 if rng.integers(0, 2) == 0 else -1
        c_v = (1 - sum_r2) % P_MOD
        c_y0 = (sgn * (1 + sum_r2)) % P_MOD
        es[i] = (c_v * vs[i]) % P_MOD
        es[i, 3] = (es[i, 3] + c_y0) % P_MOD
        for idx_r, r in enumerate(rs):
            es[i, 4 + idx_r] = (es[i, 4 + idx_r] + 2 * r) % P_MOD
        cg = int(rng.integers(1, 50))
        es[i] = (es[i] + cg * ps[i]) % P_MOD
    return ps, es


def eval_vars_batch(D, ps, es):
    s_m = (-2 * dot_m(D, ps[0], ps[1])) % P_MOD
    t_m = (-2 * dot_m(D, ps[1], ps[2])) % P_MOD
    return np.array([
        dot_m(D, es[0], es[1]), dot_m(D, es[0], es[2]), dot_m(D, es[0], es[3]),
        dot_m(D, es[1], es[2]), dot_m(D, es[1], es[3]), dot_m(D, es[2], es[3]),
        dot_m(D, es[0], ps[1]), dot_m(D, es[0], ps[2]),
        dot_m(D, es[1], ps[0]), dot_m(D, es[1], ps[2]),
        dot_m(D, es[2], ps[0]), dot_m(D, es[2], ps[1]),
        dot_m(D, es[3], ps[0]), dot_m(D, es[3], ps[1]),
        s_m, t_m,
    ], dtype=np.int64)


def eval_monoms_vec(vars_arr, exps_arr):
    pows = np.ones((16, 4), dtype=np.int64)
    pows[:, 1] = vars_arr
    pows[:, 2] = (vars_arr * vars_arr) % P_MOD
    pows[:, 3] = (pows[:, 2] * vars_arr) % P_MOD
    res = np.ones(exps_arr.shape[0], dtype=np.int64)
    for j in range(16):
        res = (res * pows[j, exps_arr[:, j]]) % P_MOD
    return res


def rank_mod_fast(mat):
    if mat.shape[0] == 0:
        return 0
    A = mat.copy() % P_MOD
    nrows, ncols = A.shape
    r = 0
    for c in range(ncols):
        if r >= nrows:
            break
        nz = np.nonzero(A[r:, c])[0]
        if len(nz) == 0:
            continue
        piv = r + nz[0]
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = inv_mod(A[r, c])
        A[r, c:] = (A[r, c:] * inv) % P_MOD
        below = np.nonzero(A[r + 1:, c])[0] + (r + 1)
        if len(below) > 0:
            A[below, c:] = (A[below, c:] - A[below, c:c + 1] * A[r:r + 1, c:]) % P_MOD
        r += 1
    return r


def gen_dot_monoms_exact(rem_e, rem_k):
    if rem_k < 0 or any(r < 0 for r in rem_e):
        return []
    res = []
    for n12 in range(min(rem_e[0], rem_e[1]) + 1):
        for n13 in range(min(rem_e[0] - n12, rem_e[2]) + 1):
            for n14 in range(min(rem_e[0] - n12 - n13, rem_e[3]) + 1):
                m1 = rem_e[0] - n12 - n13 - n14
                for n23 in range(min(rem_e[1] - n12, rem_e[2] - n13) + 1):
                    for n24 in range(min(rem_e[1] - n12 - n23, rem_e[3] - n14) + 1):
                        m2 = rem_e[1] - n12 - n23 - n24
                        for n34 in range(min(rem_e[2] - n13 - n23, rem_e[3] - n14 - n24) + 1):
                            m3 = rem_e[2] - n13 - n23 - n34
                            m4 = rem_e[3] - n14 - n24 - n34
                            a_deg = m1 + m2 + m3 + m4
                            rem2 = rem_k - a_deg
                            if rem2 < 0 or rem2 % 2 != 0:
                                continue
                            st_deg = rem2 // 2
                            for i1 in range(m1 + 1):
                                for i2 in range(m2 + 1):
                                    for i3 in range(m3 + 1):
                                        for i4 in range(m4 + 1):
                                            for js in range(st_deg + 1):
                                                res.append((n12, n13, n14, n23, n24, n34, i1, m1 - i1, i2, m2 - i2, i3, m3 - i3, i4, m4 - i4, js, st_deg - js))
    return res


def add_exp(e1, e2):
    return tuple(a + b for a, b in zip(e1, e2))


def stage_5_and_6_contact_certification():
    print("=" * 92)
    print("STAGE 5: Zero-Probability Exact Certification Over C for All 14 Sectors (D=5,6; k<=6)")
    print("=" * 92)

    # First verify exact Q (Fraction) on-shellness of the Pythagorean rational parameterization
    def dot_q(D, a, b):
        return -(a[0] * b[1] + a[1] * b[0]) + a[2] * b[2] - a[3] * b[3] + sum(a[k] * b[k] for k in range(4, D))

    for D in [5, 6, 7]:
        m, n = 5, 2
        a_q, b_q, c_q = Fraction(m * m - n * n), Fraction(2 * m * n), Fraction(m * m + n * n)
        s_q, t_q, u_q, q_q = c_q * c_q, -a_q * a_q, -b_q * b_q, a_q * b_q / c_q
        ps_q = [[Fraction(0)] * D for _ in range(4)]
        ps_q[0][0] = Fraction(1)
        ps_q[1][1] = s_q / 2
        ps_q[2][0], ps_q[2][1], ps_q[2][2] = t_q / s_q, u_q / 2, q_q
        ps_q[3][0], ps_q[3][1], ps_q[3][2] = u_q / s_q, t_q / 2, -q_q
        for mu in range(D):
            assert sum(ps_q[i][mu] for i in range(4)) == 0
        for i in range(4):
            assert dot_q(D, ps_q[i], ps_q[i]) == 0
        vs_q = [[Fraction(0)] * D for _ in range(4)]
        vs_q[0][2] = vs_q[1][2] = vs_q[2][2] = vs_q[3][2] = Fraction(1)
        vs_q[2][0], vs_q[3][1] = 2 * t_q / (s_q * q_q), -t_q / q_q
        for i in range(4):
            assert dot_q(D, vs_q[i], ps_q[i]) == 0 and dot_q(D, vs_q[i], vs_q[i]) == 1
            rs = [Fraction(3 + i + k) for k in range(D - 4)]
            sr2 = sum(r * r for r in rs)
            ei = [(1 - sr2) * vs_q[i][mu] + Fraction(7 + i) * ps_q[i][mu] for mu in range(D)]
            ei[3] += 1 + sr2
            for idx_r, r in enumerate(rs):
                ei[4 + idx_r] += 2 * r
            assert dot_q(D, ei, ps_q[i]) == 0 and dot_q(D, ei, ei) == 0
    print("  Exact Q (Fraction) on-shell audit of Pythagorean evaluation family (D=5,6,7): PASS")

    b12, b13, b14, b23, b24, b34 = sp.symbols("b12 b13 b14 b23 b24 b34")
    a12, a13, a21, a23, a31, a32, a41, a42 = sp.symbols("a12 a13 a21 a23 a31 a32 a41 a42")
    s, t = sp.symbols("s t")
    all_vars = [b12, b13, b14, b23, b24, b34, a12, a13, a21, a23, a31, a32, a41, a42, s, t]
    G7 = sp.Matrix([
        [0, -s, s + t, 0, 2 * a21, 2 * a31, 2 * a41],
        [-s, 0, -t, 2 * a12, 0, 2 * a32, 2 * a42],
        [s + t, -t, 0, 2 * a13, 2 * a23, 0, -2 * (a41 + a42)],
        [0, 2 * a12, 2 * a13, 0, 2 * b12, 2 * b13, 2 * b14],
        [2 * a21, 0, 2 * a23, 2 * b12, 0, 2 * b23, 2 * b24],
        [2 * a31, 2 * a32, 0, 2 * b13, 2 * b23, 0, 2 * b34],
        [2 * a41, 2 * a42, -2 * (a41 + a42), 2 * b14, 2 * b24, 2 * b34, 0],
    ])
    G7_terms = {}
    for u_i in range(7):
        for w_i in range(7):
            if G7[u_i, w_i] == 0:
                G7_terms[(u_i, w_i)] = []
            else:
                poly = sp.Poly(sp.expand(G7[u_i, w_i]), *all_vars)
                G7_terms[(u_i, w_i)] = [(exp_t, int(c) % P_MOD) for exp_t, c in poly.terms() if int(c) % P_MOD != 0]

    def build_gram_B(D, k, specs):
        if D + 1 > 7:
            return np.zeros((0, len(specs)), dtype=np.int64)
        spec_to_col = {sp_t: idx for idx, sp_t in enumerate(specs)}
        ncols = len(specs)
        rows = []
        for R in combinations(range(7), D + 1):
            for C in combinations(range(7), D + 1):
                if C < R:
                    continue
                e_deg = [(1 if (3 + i) in R else 0) + (1 if (3 + i) in C else 0) for i in range(4)]
                p_deg = sum(1 for x in R if x < 3) + sum(1 for x in C if x < 3)
                rem_e = [2 - e_deg[i] for i in range(4)]
                rem_k = k - p_deg
                if rem_k < 0 or any(r < 0 for r in rem_e):
                    continue
                det_poly = sp.Poly(sp.expand(G7.extract(list(R), list(C)).det(method="berkowitz")), *all_vars)
                terms = [(exp_t, int(c) % P_MOD) for exp_t, c in det_poly.terms() if int(c) % P_MOD != 0]
                if not terms:
                    continue
                for m_exp in gen_dot_monoms_exact(rem_e, rem_k):
                    row = np.zeros(ncols, dtype=np.int64)
                    for t_exp, coeff in terms:
                        col = spec_to_col[add_exp(t_exp, m_exp)]
                        row[col] = (row[col] + coeff) % P_MOD
                    rows.append(row)
        return np.array(rows, dtype=np.int64) if rows else np.zeros((0, ncols), dtype=np.int64)

    def build_schouten_B(D, k, specs):
        spec_to_col = {sp_t: idx for idx, sp_t in enumerate(specs)}
        ncols = len(specs)
        rows = []
        for S in combinations(range(7), D + 1):
            for w_i in range(7):
                e_deg = [(1 if (3 + i) in S else 0) + (1 if (3 + i) == w_i else 0) for i in range(4)]
                p_deg = sum(1 for x in S if x < 3) + (1 if w_i < 3 else 0)
                rem_e = [2 - e_deg[i] for i in range(4)]
                rem_k = k - p_deg
                if rem_k < 0 or any(r < 0 for r in rem_e):
                    continue
                for m_exp in gen_dot_monoms_exact(rem_e, rem_k):
                    row = np.zeros(ncols, dtype=np.int64)
                    for r_idx, v_drop in enumerate(S):
                        sgn = 1 if (r_idx % 2 == 0) else (P_MOD - 1)
                        comb = tuple(x for x in S if x != v_drop)
                        for t_exp, coeff in G7_terms[(v_drop, w_i)]:
                            col = spec_to_col[(comb, add_exp(t_exp, m_exp))]
                            row[col] = (row[col] + sgn * coeff) % P_MOD
                    if np.any(row):
                        rows.append(row)
        return np.array(rows, dtype=np.int64) if rows else np.zeros((0, ncols), dtype=np.int64)

    def run_sector(D, parity, k):
        if parity == "even":
            specs = gen_dot_monoms_exact([2, 2, 2, 2], k)
            ncols = len(specs)
            B = build_gram_B(D, k, specs)
            exps_arr = np.array(specs, dtype=np.int64)
            combs = None
        else:
            specs = []
            for comb in combinations(range(7), D):
                p_in = sum(1 for x in comb if x < 3)
                rem_e = [2 - (1 if (3 + i) in comb else 0) for i in range(4)]
                for d_m in gen_dot_monoms_exact(rem_e, k - p_in):
                    specs.append((comb, d_m))
            ncols = len(specs)
            B = build_schouten_B(D, k, specs)
            combs = sorted(set(c for c, _ in specs))
            comb_to_idx = {c: idx for idx, c in enumerate(combs)}
            comb_idx_arr = np.array([comb_to_idx[c] for c, _ in specs], dtype=np.int64)
            exps_arr = np.array([d_m for _, d_m in specs], dtype=np.int64)

        rB = rank_mod_fast(B)
        rng = np.random.default_rng(2026 + 100 * D + 10 * k + (0 if parity == "even" else 1))
        N_gpts = max((ncols - rB) // 3 + 30, 30)
        G_rows = np.zeros((4 * N_gpts, ncols), dtype=np.int64)
        for i in range(N_gpts):
            ps, es = make_point_mod(D, rng)
            r0 = eval_monoms_vec(eval_vars_batch(D, ps, es), exps_arr)
            if parity == "odd":
                vecs = np.vstack([ps[:3], es])
                dets = np.array([det_mod(vecs[list(c), :]) for c in combs], dtype=np.int64)
                r0 = (r0 * dets[comb_idx_arr]) % P_MOD
            if i < 3 and B.shape[0] > 0:
                assert np.all((B @ r0) % P_MOD == 0)
            for leg in range(4):
                es_s = es.copy()
                c_sh = int(rng.integers(1, 100))
                es_s[leg] = (es[leg] + c_sh * ps[leg]) % P_MOD
                rs = eval_monoms_vec(eval_vars_batch(D, ps, es_s), exps_arr)
                if parity == "odd":
                    vecs_s = np.vstack([ps[:3], es_s])
                    dets_s = np.array([det_mod(vecs_s[list(c), :]) for c in combs], dtype=np.int64)
                    rs = (rs * dets_s[comb_idx_arr]) % P_MOD
                G_rows[4 * i + leg] = (rs - r0) % P_MOD
        rG = rank_mod_fast(G_rows)
        return ncols, rB, rG

    cases = [
        (5, "even", 0), (5, "even", 2), (5, "even", 4), (5, "even", 6),
        (5, "odd",  1), (5, "odd",  3), (5, "odd",  5),
        (6, "even", 0), (6, "even", 2), (6, "even", 4), (6, "even", 6),
        (6, "odd",  2), (6, "odd",  4), (6, "odd",  6),
    ]
    for D, parity, k in cases:
        ncols, rB, rG = run_sector(D, parity, k)
        rem = ncols - rB - rG
        print(f"  D={D}, {parity:4s}, k={k}: dim V_k={ncols:4d} | rank(B_id)={rB:4d} + rank(G_gauge)={rG:4d} = {rB+rG:4d} | dim<= {rem}", flush=True)
        assert rem == 0
    print("  STAGE 5 PASSED (14/14 sectors certified zero over C with zero probability)\n")

    print("=" * 92)
    print("STAGE 6: Positive Control at (D = 7, even, k = 6) — Recovering Lovelock Contact Term G")
    print("=" * 92)
    ncols7, rB7, rG7 = run_sector(7, "even", 6)
    dim7 = ncols7 - rB7 - rG7
    print(f"  D=7, even, k=6: dim V_6={ncols7:4d} | rank(B_id)={rB7:4d} + rank(G_gauge)={rG7:4d} = {rB7+rG7:4d} | dim = {dim7}")
    assert dim7 == 1
    print("  STAGE 6 PASSED (uniquely recovers 1D Lovelock contact term G in D=7)\n")


if __name__ == "__main__":
    stage_1_cyclic_vector()
    stage_2_three_graviton()
    stage_3_massless_residues()
    stage_4_covariant_vectors()
    stage_5_and_6_contact_certification()
    elapsed = time.time() - t_start
    print("=" * 92)
    print(f"6/6 STAGES PASSED (0 FAILURES) in {elapsed:.2f}s")
    print("=" * 92)
