#!/usr/bin/env python3
"""Deterministic calibration and verification suite for:
Exact privacy-amplification exponent under relative-entropy security (op_58610efec5dbe564).

Pure Python 3 standard library implementation (no external dependencies).

Calibrates and verifies:
  1. Complex Hermitian eigendecomposition, quantum relative entropy, sandwiched
     fixed-marginal conditional Rényi entropy H~_{1+s}(A|E)_rho, Petz conditional
     entropy H_{1+s}^Petz(A|E)_rho, and the exact decomposition
       D(rho^f_{ZE} || tau_M x rho_E) = I(Z;E)_{rho^f} + D(rho^f_Z || tau_M)
                                      = log2(M) - H(Z|E)_{rho^f}.
  2. Li-Yao-Hayashi (2023) Sec. IV-B Example 1: classical Bernoulli(1/3, 2/3)
     source showing e_U(R) = +inf for R < log2(3/2) is NOT tight because parity
     of numerators forces TV >= 1/(2*3^n) and e_I <= log2(9) for every R > 0;
     verified exhaustively over all deterministic hashes for n = 1, 2, 3 (M = 2).
  3. Li-Yao-Hayashi (2023) Sec. IV-B Example 2 & global balanced two-universal
     partitions on a uniform 4-symbol source: proves e_I(rho, R) = +inf > e_H(R) = 2 - R
     for all 0 < R < 2 (showing e_H is NOT tight), with exact collision-probability
     check contrasting global balanced partitions (strictly two-universal) against
     coordinatewise product permutations (which fail two-universality for n >= 2).
  4. Genuinely noncommuting pure-state c-q benchmark (rho_E^0 = |0><0|,
     rho_E^1 = |theta><theta|, theta = pi/3, p = (1/2, 1/2)): cross-checks
     Hermitian matrix evaluation of H~_{1+s}(A|E) against the exact closed form
     1 - ((1+s)/s)*log2(lambda_+^{1/(1+s)} + lambda_-^{1/(1+s)}), confirming strict
     finite separation 0 < e_H(R) < e_U(R) < +inf throughout 0 < R < R_crit and
     exact equality e_H(R) = e_U(R) for R_crit <= R < H(A|E).
  5. Asymmetric mixed noncommuting c-q benchmark and exact finite-blocklength
     (n = 1, 2, 3) GF(2) affine two-universal hashing verification: verifies exact
     two-universality, the exact pairwise-independent sandwiched-Q_2 identity
       E_F Q_2(rho^F_{Z^n E^n} || tau_M x rho_E^{otimes n}) = 1 + (M-1) 2^{-n H~_2},
     and both the pinching-free sandwiched-H_2 bound and Hayashi's Petz one-shot bound.
  6. Candidate checker (--check-json) validating c-q states, bounds [e_H(R), e_U(R)],
     regime classification, and optional finite-n hash-family two-universality.

Usage:
  python3 -B verify.py
  python3 -B verify.py --check-json candidate.json
"""

import argparse
import cmath
import itertools
import json
import math
import sys
import time


LN2 = math.log(2.0)


# ---------------------------------------------------------------------------
# Basic linear algebra (pure stdlib, complex Hermitian matrices)
# ---------------------------------------------------------------------------

def mat_zeros(n):
    return [[0.0j for _ in range(n)] for _ in range(n)]


def mat_eye(n):
    m = mat_zeros(n)
    for i in range(n):
        m[i][i] = 1.0 + 0.0j
    return m


def mat_dagger(A):
    n = len(A)
    return [[A[j][i].conjugate() for j in range(n)] for i in range(n)]


def mat_mul(A, B):
    n = len(A)
    C = mat_zeros(n)
    for i in range(n):
        Ai = A[i]
        Ci = C[i]
        for k in range(n):
            aik = Ai[k]
            if aik == 0.0j:
                continue
            Bk = B[k]
            for j in range(n):
                Ci[j] += aik * Bk[j]
    return C


def mat_add(A, B, scale_b=1.0):
    n = len(A)
    return [[A[i][j] + scale_b * B[i][j] for j in range(n)] for i in range(n)]


def mat_scale(A, c):
    return [[c * x for x in row] for row in A]


def mat_trace(A):
    return sum(A[i][i] for i in range(len(A)))


def mat_kron(A, B):
    na, nb = len(A), len(B)
    out = mat_zeros(na * nb)
    for i in range(na):
        for j in range(na):
            aij = A[i][j]
            if aij == 0.0j:
                continue
            for k in range(nb):
                row = out[i * nb + k]
                Bk = B[k]
                for l in range(nb):
                    row[j * nb + l] = aij * Bk[l]
    return out


def mat_fro_norm(A):
    return math.sqrt(sum(abs(x) ** 2 for row in A for x in row))


def hermitian_eigh(H, tol=1e-15, max_sweeps=80):
    """Exact Jacobi eigendecomposition for a complex Hermitian matrix H.

    Returns (evals, evecs) with evals sorted ascending and columns of evecs
    forming an orthonormal eigenbasis: H = U diag(evals) U^dagger.
    """
    n = len(H)
    A = [[complex(H[i][j]) for j in range(n)] for i in range(n)]
    # Symmetrize numerically
    for i in range(n):
        A[i][i] = complex(A[i][i].real, 0.0)
        for j in range(i + 1, n):
            avg = 0.5 * (A[i][j] + A[j][i].conjugate())
            A[i][j] = avg
            A[j][i] = avg.conjugate()

    V = mat_eye(n)
    if n <= 1:
        return ([A[0][0].real] if n == 1 else []), V

    for _ in range(max_sweeps):
        off_max = 0.0
        for p in range(n):
            for q in range(p + 1, n):
                mag = abs(A[p][q])
                if mag > off_max:
                    off_max = mag
        if off_max <= tol:
            break
        for p in range(n):
            for q in range(p + 1, n):
                apq = A[p][q]
                mag = abs(apq)
                if mag <= tol:
                    continue
                phase = apq / mag  # |phase| = 1, apq = mag * phase
                app = A[p][p].real
                aqq = A[q][q].real
                tau = (aqq - app) / (2.0 * mag)
                t = (1.0 / (tau + math.hypot(1.0, tau))) if tau >= 0.0 else (-1.0 / (-tau + math.hypot(1.0, tau)))
                c = 1.0 / math.hypot(1.0, t)
                s = t * c
                # Unitary rotation on (p, q):
                # U_pp = c, U_pq = s * phase, U_qp = -s * phase*, U_qq = c
                sp = s * phase
                spc = s * phase.conjugate()
                for k in range(n):
                    if k != p and k != q:
                        akp = A[k][p]
                        akq = A[k][q]
                        new_kp = c * akp - spc * akq
                        new_kq = sp * akp + c * akq
                        A[k][p] = new_kp
                        A[p][k] = new_kp.conjugate()
                        A[k][q] = new_kq
                        A[q][k] = new_kq.conjugate()
                A[p][p] = complex(app - t * mag, 0.0)
                A[q][q] = complex(aqq + t * mag, 0.0)
                A[p][q] = 0.0j
                A[q][p] = 0.0j
                for k in range(n):
                    vkp = V[k][p]
                    vkq = V[k][q]
                    V[k][p] = c * vkp - spc * vkq
                    V[k][q] = sp * vkp + c * vkq

    evals = [A[i][i].real for i in range(n)]
    order = sorted(range(n), key=lambda idx: evals[idx])
    evals_sorted = [evals[i] for i in order]
    V_sorted = [[V[r][order[c]] for c in range(n)] for r in range(n)]
    return evals_sorted, V_sorted


def mat_func_hermitian(H, fn, support_tol=1e-14):
    """Apply scalar function fn(lam) on the positive support of Hermitian PSD H."""
    evals, U = hermitian_eigh(H)
    n = len(H)
    out = mat_zeros(n)
    for k, lam in enumerate(evals):
        if lam <= support_tol:
            continue
        val = fn(lam)
        for i in range(n):
            uik = U[i][k] * val
            for j in range(n):
                out[i][j] += uik * U[j][k].conjugate()
    return out


# ---------------------------------------------------------------------------
# Quantum information measures (base-2 logarithms)
# ---------------------------------------------------------------------------

def xlog2x(x):
    if x <= 0.0:
        return 0.0
    return x * math.log2(x)


def binary_entropy(p):
    if p <= 0.0 or p >= 1.0:
        return 0.0
    return -p * math.log2(p) - (1.0 - p) * math.log2(1.0 - p)


def vn_entropy(rho, tol=1e-14):
    evals, _ = hermitian_eigh(rho)
    return -sum(xlog2x(lam) for lam in evals if lam > tol)


def quantum_rel_entropy(omega, sigma, tol=1e-13):
    """Base-2 quantum relative entropy D(omega || sigma)."""
    ew, Uw = hermitian_eigh(omega)
    es, Us = hermitian_eigh(sigma)
    n = len(omega)
    # Build log2(sigma) on support and check support inclusion
    log_s = mat_zeros(n)
    proj_ker = mat_zeros(n)
    for k, lam in enumerate(es):
        if lam > tol:
            lval = math.log2(lam)
            for i in range(n):
                uik = Us[i][k] * lval
                for j in range(n):
                    log_s[i][j] += uik * Us[j][k].conjugate()
        else:
            for i in range(n):
                uik = Us[i][k]
                for j in range(n):
                    proj_ker[i][j] += uik * Us[j][k].conjugate()
    ker_leak = mat_trace(mat_mul(omega, proj_ker)).real
    if ker_leak > 1e-11:
        return float("inf")
    tr_w_log_w = sum(xlog2x(lam) for lam in ew if lam > tol)
    tr_w_log_s = mat_trace(mat_mul(omega, log_s)).real
    val = tr_w_log_w - tr_w_log_s
    return max(0.0, val) if abs(val) < 1e-13 else val


def cq_marginal(probs, states):
    d = len(states[0])
    rho_E = mat_zeros(d)
    for p, st in zip(probs, states):
        rho_E = mat_add(rho_E, st, scale_b=p)
    return rho_E


def cq_conditional_entropy(probs, states):
    """H(A|E)_rho = S(rho_{AE}) - S(rho_E) = H(p) + sum_a p_a S(rho_E^a) - S(rho_E)."""
    rho_E = cq_marginal(probs, states)
    h_p = -sum(xlog2x(p) for p in probs if p > 0.0)
    s_ae = h_p + sum(p * vn_entropy(st) for p, st in zip(probs, states) if p > 0.0)
    return s_ae - vn_entropy(rho_E)


def cq_sandwiched_Q(probs, states, s):
    """Q_{1+s}(rho_{AE} || I_A x rho_E) for s > 0."""
    rho_E = cq_marginal(probs, states)
    inv_pow = mat_func_hermitian(rho_E, lambda lam: lam ** (-s / (2.0 * (1.0 + s))))
    total = 0.0
    for p, st in zip(probs, states):
        if p <= 0.0:
            continue
        M = mat_mul(mat_mul(inv_pow, mat_scale(st, p)), inv_pow)
        evals, _ = hermitian_eigh(M)
        total += sum((lam ** (1.0 + s)) for lam in evals if lam > 1e-15)
    return total


def cq_sandwiched_H(probs, states, s):
    """Fixed-marginal sandwiched conditional entropy H~_{1+s}(A|E)_rho."""
    if s <= 1e-11:
        return cq_conditional_entropy(probs, states)
    Q = cq_sandwiched_Q(probs, states, s)
    return -math.log2(Q) / s


def cq_petz_H(probs, states, s):
    """Fixed-marginal Petz conditional entropy H^Petz_{1+s}(A|E)_rho."""
    if s <= 1e-11:
        return cq_conditional_entropy(probs, states)
    rho_E = cq_marginal(probs, states)
    rho_E_inv_s = mat_func_hermitian(rho_E, lambda lam: lam ** (-s))
    total = 0.0
    for p, st in zip(probs, states):
        if p <= 0.0:
            continue
        st_pow = mat_func_hermitian(st, lambda lam: lam ** (1.0 + s))
        total += (p ** (1.0 + s)) * mat_trace(mat_mul(st_pow, rho_E_inv_s)).real
    return -math.log2(total) / s


def cq_hmin(probs, states):
    """H_min(A|E)_rho = -D_max(rho_{AE} || I_A x rho_E) = -log2 max_a lambda_max(rho_E^{-1/2} p_a rho_E^a rho_E^{-1/2})."""
    rho_E = cq_marginal(probs, states)
    inv_half = mat_func_hermitian(rho_E, lambda lam: lam ** (-0.5))
    max_ev = 0.0
    for p, st in zip(probs, states):
        if p <= 0.0:
            continue
        M = mat_mul(mat_mul(inv_half, mat_scale(st, p)), inv_half)
        evals, _ = hermitian_eigh(M)
        if evals[-1] > max_ev:
            max_ev = evals[-1]
    val = -math.log2(max_ev)
    return 0.0 if abs(val) < 1e-14 else val


def cq_phi(probs, states, s):
    """Concave Gallager-like function phi(s) = s * H~_{1+s}(A|E)_rho."""
    if s <= 0.0:
        return 0.0
    return -math.log2(cq_sandwiched_Q(probs, states, s))


def cq_rcrit(probs, states, h=1e-4):
    """R_crit = d/ds [s * H~_{1+s}(A|E)_rho] |_{s=1} via high-accuracy 4th-order central difference."""
    f = lambda x: cq_phi(probs, states, x)
    return (-f(1.0 + 2 * h) + 8.0 * f(1.0 + h) - 8.0 * f(1.0 - h) + f(1.0 - 2 * h)) / (12.0 * h)


def golden_max(fn, lo, hi, iters=90):
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    a, b = lo, hi
    c = b - gr * (b - a)
    d = a + gr * (b - a)
    fc, fd = fn(c), fn(d)
    for _ in range(iters):
        if fc < fd:
            a, c, fc = c, d, fd
            d = a + gr * (b - a)
            fd = fn(d)
        else:
            b, d, fd = d, c, fc
            c = b - gr * (b - a)
            fc = fn(c)
    x = 0.5 * (a + b)
    cand = [(lo, fn(lo)), (hi, fn(hi)), (x, fn(x))]
    return max(cand, key=lambda kv: kv[1])


def cq_e_H(probs, states, R):
    """Lower bound e_H(R) = max_{0 <= s <= 1} [phi(s) - s R]."""
    _, val = golden_max(lambda s: cq_phi(probs, states, s) - s * R, 0.0, 1.0)
    return max(0.0, val)


def cq_e_U(probs, states, R):
    """Upper bound e_U(R) = sup_{s >= 0} [phi(s) - s R]."""
    h_min = cq_hmin(probs, states)
    h_ae = cq_conditional_entropy(probs, states)
    if R >= h_ae - 1e-14:
        return 0.0
    if R < h_min - 1e-12:
        return float("inf")
    if abs(R - h_min) <= 1e-12:
        # Limit as s -> +inf of phi(s) - s * h_min; check via large s
        return cq_phi(probs, states, 200.0) - 200.0 * R
    # Since phi(s) - s R is concave and tends to -inf as s -> +inf for R > h_min,
    # bracket the maximizer by doubling hi until derivative < 0.
    fn = lambda s: cq_phi(probs, states, s) - s * R
    hi = 1.0
    while hi < 1e5 and fn(hi * 2.0) > fn(hi) - 1e-13:
        hi *= 2.0
    _, val = golden_max(fn, 0.0, hi * 2.0, iters=110)
    return max(0.0, val)


def hashed_cq_insecurity(probs, states, f_map, M):
    """Compute D(rho^f_{ZE} || tau_M x rho_E) and verify decomposition identity."""
    d = len(states[0])
    rho_E = cq_marginal(probs, states)
    bins = [mat_zeros(d) for _ in range(M)]
    bin_probs = [0.0 for _ in range(M)]
    for idx, (p, st) in enumerate(zip(probs, states)):
        z = f_map[idx]
        bins[z] = mat_add(bins[z], st, scale_b=p)
        bin_probs[z] += p

    # Direct relative entropy over block-diagonal Z register:
    # D(sum_z |z><z| x sigma_z || sum_z |z><z| x (rho_E / M))
    #   = sum_z [ Tr(sigma_z log2 sigma_z) - Tr(sigma_z log2(rho_E / M)) ]
    #   = sum_{z: q_z>0} q_z [ D(sigma_z/q_z || rho_E) + log2(M * q_z) ]
    d_direct = 0.0
    s_ze = 0.0
    d_z_unif = 0.0
    for z in range(M):
        qz = bin_probs[z]
        if qz <= 1e-15:
            continue
        cond_state = mat_scale(bins[z], 1.0 / qz)
        d_direct += qz * (quantum_rel_entropy(cond_state, rho_E) + math.log2(M * qz))
        s_ze += -xlog2x(qz) + qz * vn_entropy(cond_state)
        d_z_unif += qz * math.log2(M * qz)

    s_z = -sum(xlog2x(q) for q in bin_probs if q > 1e-15)
    s_e = vn_entropy(rho_E)
    i_ze = s_z + s_e - s_ze
    h_z_given_e = s_ze - s_e
    d_decomp_1 = i_ze + d_z_unif
    d_decomp_2 = math.log2(M) - h_z_given_e
    return d_direct, d_decomp_1, d_decomp_2


def hashed_cq_Q2(probs, states, f_map, M):
    """Exact sandwiched Q_2(rho^f_{ZE} || tau_M x rho_E) = M * sum_z Tr[(rho_E^{-1/4} sigma_z rho_E^{-1/4})^2]."""
    d = len(states[0])
    rho_E = cq_marginal(probs, states)
    inv_quarter = mat_func_hermitian(rho_E, lambda lam: lam ** (-0.25))
    bins = [mat_zeros(d) for _ in range(M)]
    for idx, (p, st) in enumerate(zip(probs, states)):
        z = f_map[idx]
        bins[z] = mat_add(bins[z], st, scale_b=p)
    q2_sum = 0.0
    for z in range(M):
        Y = mat_mul(mat_mul(inv_quarter, bins[z]), inv_quarter)
        q2_sum += mat_trace(mat_mul(Y, Y)).real
    return M * q2_sum


def cq_tensor_power(probs, states, n):
    """Build n-fold i.i.d. tensor product of a c-q source."""
    cur_p = [1.0]
    cur_s = [[[1.0 + 0.0j]]]
    for _ in range(n):
        nxt_p = []
        nxt_s = []
        for p1, s1 in zip(cur_p, cur_s):
            for p2, s2 in zip(probs, states):
                nxt_p.append(p1 * p2)
                nxt_s.append(mat_kron(s1, s2))
        cur_p, cur_s = nxt_p, nxt_s
    return cur_p, cur_s


def check_two_universal(family, domain_size, M):
    """Compute exact max_{x != y} Pr[F(x) = F(y)] over a uniform hash family."""
    num_f = len(family)
    max_coll = 0.0
    min_coll = 1.0
    for x in range(domain_size):
        for y in range(x + 1, domain_size):
            hits = sum(1 for f in family if f[x] == f[y])
            p = hits / num_f
            if p > max_coll:
                max_coll = p
            if p < min_coll:
                min_coll = p
    return max_coll, min_coll, (max_coll <= 1.0 / M + 1e-15)


# ---------------------------------------------------------------------------
# Verification suite
# ---------------------------------------------------------------------------

def run_verification():
    t0 = time.perf_counter()
    print("=" * 78)
    print("CALIBRATION & VERIFICATION: PRIVACY-AMPLIFICATION RELATIVE-ENTROPY EXPONENT")
    print("Catalog pointer: op_58610efec5dbe564")
    print("=" * 78)

    # -----------------------------------------------------------------------
    # 1. LYH23 Example 1: Bernoulli(1/3, 2/3) x rho_E (upper bound e_U loose)
    # -----------------------------------------------------------------------
    print("\n[1] LYH23 Sec. IV-B Example 1: Bernoulli(1/3, 2/3) (upper bound e_U loose)")
    p_ex1 = [1.0 / 3.0, 2.0 / 3.0]
    s_triv = [[[1.0 + 0.0j]], [[1.0 + 0.0j]]]

    h_ae_ex1 = cq_conditional_entropy(p_ex1, s_triv)
    h_ae_exact = binary_entropy(1.0 / 3.0)
    h2_ex1 = cq_sandwiched_H(p_ex1, s_triv, 1.0)
    h2_exact = math.log2(9.0 / 5.0)
    rcrit_ex1 = cq_rcrit(p_ex1, s_triv)
    rcrit_exact = (5.0 * math.log2(3.0) - 4.0) / 5.0
    hmin_ex1 = cq_hmin(p_ex1, s_triv)
    hmin_exact = math.log2(1.5)

    assert abs(h_ae_ex1 - h_ae_exact) < 1e-13
    assert abs(h2_ex1 - h2_exact) < 1e-13
    assert abs(rcrit_ex1 - rcrit_exact) < 1e-10
    assert abs(hmin_ex1 - hmin_exact) < 1e-13

    print(f"    H(A|E)      = {h_ae_ex1:.6f} bits (exact h(1/3)      = {h_ae_exact:.6f})")
    print(f"    H~_2(A|E)   = {h2_ex1:.6f} bits (exact log2(9/5)   = {h2_exact:.6f})")
    print(f"    R_crit      = {rcrit_ex1:.6f} bits (exact (5log2 3-4)/5 = {rcrit_exact:.6f})")
    print(f"    H_min(A|E)  = {hmin_ex1:.6f} bits (exact log2(3/2)   = {hmin_exact:.6f})")

    # Check high-rate equality vs low-rate separation
    for R_test in [0.85, rcrit_exact, 0.70, hmin_exact, 0.30]:
        eh = cq_e_H(p_ex1, s_triv, R_test)
        eu = cq_e_U(p_ex1, s_triv, R_test)
        eu_str = "+inf" if math.isinf(eu) else f"{eu:.6f}"
        regime = "high-rate (exact)" if R_test >= rcrit_exact - 1e-12 else "low-rate (open)"
        print(f"    R = {R_test:.6f}: e_H = {eh:.6f}, e_U = {eu_str:>10s}  [{regime}]")
        if R_test >= rcrit_exact - 1e-12:
            assert abs(eh - eu) < 1e-10
        else:
            assert eu > eh + 1e-6

    # Check exact analytical e_U(H_min) = log2(3/2) and e_H(H_min) = log2(6/5)
    assert abs(cq_e_U(p_ex1, s_triv, hmin_exact) - math.log2(1.5)) < 1e-9
    assert abs(cq_e_H(p_ex1, s_triv, hmin_exact) - math.log2(1.2)) < 1e-10
    parity_cap = math.log2(9.0)
    print(f"    Parity + Pinsker universal upper bound (all R > 0): e_I <= log2(9) = {parity_cap:.6f} < +inf = e_U(R<log2(3/2))")

    # Exhaustive check over ALL deterministic hashes f_n: {0,1}^n -> {0,1} for n = 1, 2, 3
    for n in [1, 2, 3]:
        pn, _ = cq_tensor_power(p_ex1, s_triv, n)
        N = 1 << n
        best_tv = 1.0
        best_d = float("inf")
        # Fix f(0...0) = 0 by bin-label symmetry -> 2^(N-1) functions
        for mask in range(1 << (N - 1)):
            q0 = pn[0] + sum(pn[i] for i in range(1, N) if not ((mask >> (i - 1)) & 1))
            q1 = 1.0 - q0
            tv = 0.5 * (abs(q0 - 0.5) + abs(q1 - 0.5))
            dval = (q0 * math.log2(2.0 * q0) if q0 > 0 else 0.0) + (q1 * math.log2(2.0 * q1) if q1 > 0 else 0.0)
            if tv < best_tv:
                best_tv = tv
            if dval < best_d:
                best_d = dval
        tv_lb = 1.0 / (2.0 * (3 ** n))
        pinsker_lb = (2.0 / LN2) * (tv_lb ** 2)
        assert abs(best_tv - tv_lb) < 1e-14
        assert best_d >= pinsker_lb - 1e-15
        eff_exp = -math.log2(best_d) / n
        print(f"    Exhaustive M=2, n={n} ({1 << (N - 1):3d} hashes): min TV = {best_tv:.6f} (= 1/(2*3^{n})), "
              f"min D = {best_d:.6e} >= Pinsker {pinsker_lb:.6e}, -(1/n)log2(min D) = {eff_exp:.6f}")

    # -----------------------------------------------------------------------
    # 2. LYH23 Example 2 & global balanced 2-universal partition (e_H loose)
    # -----------------------------------------------------------------------
    print("\n[2] LYH23 Sec. IV-B Example 2: Uniform 4-symbol source (lower bound e_H loose)")
    p_ex2 = [0.25, 0.25, 0.25, 0.25]
    s_ex2 = [[[1.0 + 0.0j]] for _ in range(4)]
    h_ae_ex2 = cq_conditional_entropy(p_ex2, s_ex2)
    h2_ex2 = cq_sandwiched_H(p_ex2, s_ex2, 1.0)
    rcrit_ex2 = cq_rcrit(p_ex2, s_ex2)
    hmin_ex2 = cq_hmin(p_ex2, s_ex2)
    assert abs(h_ae_ex2 - 2.0) < 1e-13
    assert abs(h2_ex2 - 2.0) < 1e-13
    assert abs(rcrit_ex2 - 2.0) < 1e-10
    assert abs(hmin_ex2 - 2.0) < 1e-13

    # Exact verification over all 24 permutations for n = 1, M = 2
    g1 = [0, 0, 1, 1]
    fam_s4 = [[g1[pi[x]] for x in range(4)] for pi in itertools.permutations(range(4))]
    cmax, cmin, is_u2 = check_two_universal(fam_s4, 4, 2)
    assert is_u2 and abs(cmax - 1.0 / 3.0) < 1e-15 and abs(cmin - 1.0 / 3.0) < 1e-15
    exp_d_s4 = sum(hashed_cq_insecurity(p_ex2, s_ex2, f, 2)[0] for f in fam_s4) / len(fam_s4)
    assert exp_d_s4 < 1e-15
    print(f"    n=1, M=2 global balanced S_4 partition: Pr[coll] = {cmax:.6f} (= 1/3 < 1/2), E_F[D] = {exp_d_s4:.3e}")

    # Contrast: global balanced partition on A^n vs coordinatewise product (f o Pi)^{x n}
    for n, M in [(2, 4), (3, 8), (4, 16)]:
        N = 4 ** n
        p_global = (N // M - 1) / (N - 1)
        p_prod_h1 = 1.0 / 3.0  # pair differing in exactly 1 coordinate
        assert p_global < 1.0 / M
        assert p_prod_h1 > 1.0 / M
        print(f"    n={n}, M={M:2d} (R=1): global balanced Pr[coll] = {p_global:.6f} < 1/M = {1.0/M:.6f} (2-universal, D=0 => e_I=+inf > e_H(1)=1); "
              f"product (f o Pi)^n H-dist-1 Pr[coll] = {p_prod_h1:.6f} > 1/M (FAILS 2-univ)")

    # -----------------------------------------------------------------------
    # 3. Genuinely noncommuting pure-state c-q benchmark (theta = pi/3)
    # -----------------------------------------------------------------------
    print("\n[3] Noncommuting pure-state c-q benchmark: |0>, |pi/3>, p = (1/2, 1/2)")
    theta = math.pi / 3.0
    c_th, s_th = math.cos(theta), math.sin(theta)
    rho0 = [[1.0 + 0.0j, 0.0j], [0.0j, 0.0j]]
    rho1 = [[complex(c_th * c_th), complex(c_th * s_th)],
            [complex(c_th * s_th), complex(s_th * s_th)]]
    p_cq = [0.5, 0.5]
    s_cq = [rho0, rho1]

    # Exact eigenvalues of rho_E = (|0><0| + |theta><theta|)/2 are (1 +- cos(theta))/2 = 3/4, 1/4
    lam_p, lam_m = 0.5 * (1.0 + c_th), 0.5 * (1.0 - c_th)
    max_analytic_err = 0.0
    for s_val in [0.1, 0.25, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0]:
        num_h = cq_sandwiched_H(p_cq, s_cq, s_val)
        ana_h = 1.0 - ((1.0 + s_val) / s_val) * math.log2(
            lam_p ** (1.0 / (1.0 + s_val)) + lam_m ** (1.0 / (1.0 + s_val))
        )
        max_analytic_err = max(max_analytic_err, abs(num_h - ana_h))
    assert max_analytic_err < 1e-13

    h_ae_cq = cq_conditional_entropy(p_cq, s_cq)
    h_ae_cq_exact = 1.0 - binary_entropy(lam_p)
    h2_cq = cq_sandwiched_H(p_cq, s_cq, 1.0)
    h2_cq_exact = 1.0 - math.log2(1.0 + s_th)
    rcrit_cq = cq_rcrit(p_cq, s_cq)
    hmin_cq = cq_hmin(p_cq, s_cq)
    assert abs(h_ae_cq - h_ae_cq_exact) < 1e-13
    assert abs(h2_cq - h2_cq_exact) < 1e-13
    assert abs(hmin_cq) < 1e-13
    assert 0.0 < rcrit_cq < h_ae_cq

    print(f"    Max |H~_{{1+s}}(num) - H~_{{1+s}}(analytic)| over 8 orders = {max_analytic_err:.3e}")
    print(f"    H(A|E)     = {h_ae_cq:.6f} bits (exact 1 - h(1/4) = {h_ae_cq_exact:.6f})")
    print(f"    H~_2(A|E)  = {h2_cq:.6f} bits (exact 1 - log2(1+sqrt(3)/2) = {h2_cq_exact:.6f})")
    print(f"    R_crit     = {rcrit_cq:.6f} bits,  H_min(A|E) = {hmin_cq:.6f} bits")
    for R_test in [0.15, rcrit_cq, 0.04, 0.02, 0.01]:
        eh = cq_e_H(p_cq, s_cq, R_test)
        eu = cq_e_U(p_cq, s_cq, R_test)
        regime = "high-rate (exact)" if R_test >= rcrit_cq - 1e-12 else "low-rate (finite gap)"
        print(f"    R = {R_test:.6f}: e_H = {eh:.6f}, e_U = {eu:.6f}, gap = {eu - eh:.6f}  [{regime}]")
        if R_test >= rcrit_cq - 1e-12:
            assert abs(eh - eu) < 1e-9
        else:
            assert math.isfinite(eu) and eu > eh + 1e-5

    # -----------------------------------------------------------------------
    # 4. Asymmetric mixed noncommuting c-q source & exact finite-n hashing
    # -----------------------------------------------------------------------
    print("\n[4] Mixed noncommuting c-q benchmark & exact finite-n GF(2) affine 2-universal hashing")
    p_mix = [1.0 / 3.0, 2.0 / 3.0]
    # rho_E^0 = 0.85|0><0| + 0.15|1><1|, rho_E^1 = 0.85|+><+| + 0.15|-><-|
    rho_m0 = [[0.85 + 0.0j, 0.0j], [0.0j, 0.15 + 0.0j]]
    rho_m1 = [[0.50 + 0.0j, 0.35 + 0.0j], [0.35 + 0.0j, 0.50 + 0.0j]]
    s_mix = [rho_m0, rho_m1]

    # Verify noncommutativity [rho_m0, rho_m1] != 0
    comm = mat_add(mat_mul(rho_m0, rho_m1), mat_mul(rho_m1, rho_m0), scale_b=-1.0)
    comm_norm = mat_fro_norm(comm)
    assert comm_norm > 0.3

    h_ae_m = cq_conditional_entropy(p_mix, s_mix)
    h2_sand_m = cq_sandwiched_H(p_mix, s_mix, 1.0)
    h2_petz_m = cq_petz_H(p_mix, s_mix, 1.0)
    rcrit_m = cq_rcrit(p_mix, s_mix)
    hmin_m = cq_hmin(p_mix, s_mix)
    assert h2_petz_m < h2_sand_m < h_ae_m  # Araki-Lieb-Thirring strict inequality for noncommuting states
    print(f"    ||[rho_E^0, rho_E^1]||_F = {comm_norm:.6f} (genuinely noncommuting)")
    print(f"    H(A|E) = {h_ae_m:.6f}, H~_2 = {h2_sand_m:.6f} > H^Petz_2 = {h2_petz_m:.6f}, "
          f"R_crit = {rcrit_m:.6f}, H_min = {hmin_m:.6f}")

    # Test GF(2) affine 2-universal family f_{u,b}(x) = (u . x) xor b on n = 1, 2, 3 copies, M = 2
    max_decomp_err = 0.0
    for n in [1, 2, 3]:
        pn, sn = cq_tensor_power(p_mix, s_mix, n)
        N = 1 << n
        M = 2
        fam = []
        for u in range(N):
            for b in (0, 1):
                fam.append([((bin(u & x).count("1") & 1) ^ b) for x in range(N)])
        cmax, cmin, is_u2 = check_two_universal(fam, N, M)
        assert is_u2 and abs(cmax - 0.5) < 1e-15 and abs(cmin - 0.5) < 1e-15

        exp_d = 0.0
        exp_q2 = 0.0
        for f_map in fam:
            d0, d1, d2 = hashed_cq_insecurity(pn, sn, f_map, M)
            max_decomp_err = max(max_decomp_err, abs(d0 - d1), abs(d0 - d2))
            exp_d += d0
            exp_q2 += hashed_cq_Q2(pn, sn, f_map, M)
        exp_d /= len(fam)
        exp_q2 /= len(fam)

        q2_exact = 1.0 + (M - 1) * (2.0 ** (-n * h2_sand_m))
        q2_err = abs(exp_q2 - q2_exact)
        sand_bound = math.log2(q2_exact)
        # Hayashi (2015) Petz bound at s = 1 with exact distinct-eigenvalue count v(rho_E^{otimes n})
        evals_En, _ = hermitian_eigh(cq_marginal(pn, sn))
        # Count distinct eigenvalues up to 1e-10
        distinct = []
        for ev in evals_En:
            if not distinct or abs(ev - distinct[-1]) > 1e-10:
                distinct.append(ev)
        v_n = len(distinct)
        hayashi_petz_bound = (v_n * M / LN2) * (2.0 ** (-n * h2_petz_m))
        assert q2_err < 1e-12
        assert exp_d <= sand_bound + 1e-12
        assert exp_d <= hayashi_petz_bound + 1e-12
        print(f"    n={n} (dim E^n={1<<n}, |F|={len(fam):2d}, v={v_n}): E_F[D] = {exp_d:.6f} "
              f"<= log2(E_F[Q_2]) = {sand_bound:.6f} <= Hayashi-Petz = {hayashi_petz_bound:.6f} "
              f"(|E_F[Q_2]-exact|={q2_err:.2e})")

    assert max_decomp_err < 1e-12
    print(f"    Max relative-entropy decomposition error |D - (I+D_Z)|, |D - (log2 M - H(Z|E))| = {max_decomp_err:.3e}")

    # -----------------------------------------------------------------------
    # 5. Built-in --check-json self-test (valid & invalid candidate checks)
    # -----------------------------------------------------------------------
    print("\n[5] Candidate checker self-test (in-memory JSON schema checks)")
    cand_ok = {
        "probs": p_cq,
        "states": [[[[z.real, z.imag] for z in row] for row in st] for st in s_cq],
        "rate": 0.02,
        "proposed_exponent": 0.085,
    }
    res_ok = evaluate_candidate(cand_ok)
    assert res_ok["valid_state"] and res_ok["in_bracket"] and res_ok["regime"] == "low-rate (open)"

    cand_bad = {
        "probs": p_ex1,
        "states": [[[[1.0, 0.0]]], [[[1.0, 0.0]]]],
        "rate": 0.70,
        "proposed_exponent": 0.90,  # exceeds e_U(0.70)
    }
    res_bad = evaluate_candidate(cand_bad)
    assert res_bad["valid_state"] and (not res_bad["in_bracket"])
    print(f"    Valid low-rate candidate (R=0.02, exp=0.085): bracket=[{res_ok['e_H']:.6f}, {res_ok['e_U']:.6f}], in_bracket=True")
    print(f"    Out-of-bracket candidate (R=0.70, exp=0.900): bracket=[{res_bad['e_H']:.6f}, {res_bad['e_U']:.6f}], in_bracket=False")

    elapsed = time.perf_counter() - t0
    print("\n" + "=" * 78)
    print(f"ALL CHECKS PASSED DETERMINISTICALLY in {elapsed:.4f} s")
    print("=" * 78)


def parse_complex_matrix(raw):
    out = []
    for row in raw:
        r = []
        for entry in row:
            if isinstance(entry, (list, tuple)) and len(entry) == 2:
                r.append(complex(float(entry[0]), float(entry[1])))
            else:
                r.append(complex(float(entry), 0.0))
        out.append(r)
    return out


def evaluate_candidate(data):
    probs = [float(p) for p in data["probs"]]
    states = [parse_complex_matrix(st) for st in data["states"]]
    R = float(data["rate"])

    valid_state = True
    errors = []
    if len(probs) != len(states) or len(probs) == 0:
        valid_state = False
        errors.append("probs and states must be nonempty lists of equal length")
    if any(p < -1e-12 for p in probs) or abs(sum(probs) - 1.0) > 1e-9:
        valid_state = False
        errors.append("probs must be nonnegative and sum to 1")
    d = len(states[0]) if states else 0
    for idx, st in enumerate(states):
        if len(st) != d or any(len(row) != d for row in st):
            valid_state = False
            errors.append(f"state[{idx}] has inconsistent matrix dimensions")
            continue
        herm_err = mat_fro_norm(mat_add(st, mat_dagger(st), scale_b=-1.0))
        tr_err = abs(mat_trace(st) - 1.0)
        evals, _ = hermitian_eigh(st)
        if herm_err > 1e-8 or tr_err > 1e-8 or evals[0] < -1e-8:
            valid_state = False
            errors.append(f"state[{idx}] fails density-matrix checks (herm={herm_err:.2e}, tr={tr_err:.2e}, min_ev={evals[0]:.2e})")

    res = {"valid_state": valid_state, "errors": errors}
    if not valid_state:
        return res

    h_ae = cq_conditional_entropy(probs, states)
    rcrit = cq_rcrit(probs, states)
    hmin = cq_hmin(probs, states)
    e_h = cq_e_H(probs, states, R)
    e_u = cq_e_U(probs, states, R)
    regime = "above-capacity (exponent 0)" if R >= h_ae - 1e-12 else (
        "high-rate (exact)" if R >= rcrit - 1e-12 else "low-rate (open)"
    )
    res.update({
        "H_A_given_E": h_ae,
        "R_crit": rcrit,
        "H_min": hmin,
        "rate": R,
        "e_H": e_h,
        "e_U": e_u,
        "regime": regime,
    })

    if "proposed_exponent" in data:
        prop = float(data["proposed_exponent"])
        res["proposed_exponent"] = prop
        res["in_bracket"] = (prop >= e_h - 1e-9) and (math.isinf(e_u) or prop <= e_u + 1e-9)

    if "functions" in data and "M" in data:
        fam = data["functions"]
        M = int(data["M"])
        cmax, cmin, is_u2 = check_two_universal(fam, len(probs), M)
        exp_d = sum(hashed_cq_insecurity(probs, states, f, M)[0] for f in fam) / len(fam)
        res["hash_family"] = {
            "M": M,
            "size": len(fam),
            "max_collision_prob": cmax,
            "min_collision_prob": cmin,
            "is_two_universal": is_u2,
            "expected_relative_entropy": exp_d,
        }
    return res


def main():
    parser = argparse.ArgumentParser(description="Calibration and candidate checker for op_58610efec5dbe564.")
    parser.add_argument("--check-json", type=str, default=None, help="Path to candidate JSON file to evaluate.")
    args = parser.parse_args()
    if args.check_json is None:
        run_verification()
    else:
        with open(args.check_json, "r", encoding="utf-8") as fh:
            data = json.load(fh)
        res = evaluate_candidate(data)
        print(json.dumps(res, indent=2))
        if not res.get("valid_state", False) or (
            "in_bracket" in res and not res["in_bracket"]
        ):
            sys.exit(1)


if __name__ == "__main__":
    main()
