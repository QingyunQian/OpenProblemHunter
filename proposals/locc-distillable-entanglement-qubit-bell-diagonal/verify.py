#!/usr/bin/env python3
"""Deterministic calibration and candidate-checking suite for:
LOCC distillable entanglement of qubit Bell-diagonal states (QIQCOP op_b93eb7197c926d9e).

Pure Python 3 standard library. Verifies:
  1. Exact 4x4 Bell-diagonal state construction, partial-transpose spectrum,
     entanglement criterion (F > 1/2), and Pauli-channel Choi equivalence.
  2. Exact Rains / relative-entropy-of-entanglement bound 1 - h_2(F) certified by
     an explicit separable comparator, rank-2 exact LOCC closure, rank-3 PPT vs.
     LOCC contrast, and Barber-Pirandola (arXiv:2611.33317v2, Theorem 1(b))
     analytic strict full-rank converse bound below 1 - h_2(F).
  3. Constructive LOCC distillation lower bounds:
       - One-way hashing rate max(0, 1 - H(p)) (BDSW96);
       - Exact multi-round DEJMPS / Greedy recurrence + hashing (DEJMPS96, AJSS26),
         certifying D_LOCC > 0 across F > 1/2 down to F = 0.52;
       - Exact Vollbrecht-Verstraete m-copy parity-check recurrence-hashing
         interpolation (VV05), verifying strict improvement over hashing even in
         the high-fidelity regime (F = 0.85, 0.90, 0.95, 0.98).
  4. Canonical benchmark table across isotropic/Werner states (including F = 3/4
     contrasted with the PC-90189 PPT enclosure [0.183805016, 0.188642396]) and
     asymmetric/rank-3 Bell-diagonal states.
  5. Positive/negative controls and --check-json candidate verification.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from typing import Dict, List, Sequence, Tuple


def h2(x: float) -> float:
    if x <= 0.0 or x >= 1.0:
        return 0.0
    return -x * math.log2(x) - (1.0 - x) * math.log2(1.0 - x)


def H_dist(probs: Sequence[float]) -> float:
    return -sum(p * math.log2(p) for p in probs if p > 1e-300)


# ---------------------------------------------------------------------------
# 1. Exact 4x4 Bell-diagonal matrices, partial transpose, and Pauli Choi state
# ---------------------------------------------------------------------------

def mat_mul(A: List[List[complex]], B: List[List[complex]]) -> List[List[complex]]:
    n = len(A)
    return [
        [sum(A[i][k] * B[k][j] for k in range(n)) for j in range(n)]
        for i in range(n)
    ]


def mat_frob_norm(A: List[List[complex]]) -> float:
    return math.sqrt(sum(abs(x) ** 2 for row in A for x in row))


def outer(v: Sequence[complex]) -> List[List[complex]]:
    return [[a * b.conjugate() for b in v] for a in v]


def kron(A: List[List[complex]], B: List[List[complex]]) -> List[List[complex]]:
    ra, ca = len(A), len(A[0])
    rb, cb = len(B), len(B[0])
    out = [[0j] * (ca * cb) for _ in range(ra * rb)]
    for i in range(ra):
        for j in range(ca):
            for k in range(rb):
                for l in range(cb):
                    out[i * rb + k][j * cb + l] = A[i][j] * B[k][l]
    return out


def partial_transpose_B_4x4(M: List[List[complex]]) -> List[List[complex]]:
    out = [[0j] * 4 for _ in range(4)]
    for a in range(2):
        for b in range(2):
            for c in range(2):
                for d in range(2):
                    out[2 * a + d][2 * c + b] = M[2 * a + b][2 * c + d]
    return out


def jacobi_eigs_real_sym(M: List[List[float]], max_iter: int = 200) -> List[float]:
    n = len(M)
    A = [row[:] for row in M]
    for _ in range(max_iter):
        p, q, mx = 0, 1, 0.0
        for i in range(n):
            for j in range(i + 1, n):
                if abs(A[i][j]) > mx:
                    mx = abs(A[i][j])
                    p, q = i, j
        if mx < 1e-15:
            break
        diff = A[q][q] - A[p][p]
        if abs(diff) < 1e-30:
            theta = math.pi / 4.0
        else:
            theta = 0.5 * math.atan2(2.0 * A[p][q], diff)
        c, s = math.cos(theta), math.sin(theta)
        app, aqq, apq = A[p][p], A[q][q], A[p][q]
        A[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq
        A[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq
        A[p][q] = A[q][p] = 0.0
        for r in range(n):
            if r != p and r != q:
                arp, arq = A[r][p], A[r][q]
                A[r][p] = A[p][r] = c * arp - s * arq
                A[r][q] = A[q][r] = s * arp + c * arq
    return sorted(A[i][i] for i in range(n))


def bell_projectors() -> Dict[str, List[List[complex]]]:
    s = 1.0 / math.sqrt(2.0)
    phi_p = [s, 0.0, 0.0, s]
    phi_m = [s, 0.0, 0.0, -s]
    psi_p = [0.0, s, s, 0.0]
    psi_m = [0.0, s, -s, 0.0]
    return {
        "I": outer(phi_p),
        "X": outer(psi_p),
        "Y": outer(psi_m),
        "Z": outer(phi_m),
    }


def bell_diagonal_state(p: Sequence[float]) -> List[List[complex]]:
    B = bell_projectors()
    keys = ("I", "X", "Y", "Z")
    out = [[0j] * 4 for _ in range(4)]
    for prob, k in zip(p, keys):
        bk = B[k]
        for i in range(4):
            for j in range(4):
                out[i][j] += prob * bk[i][j]
    return out


def pauli_choi_state(p: Sequence[float]) -> List[List[complex]]:
    I2 = [[1.0 + 0j, 0j], [0j, 1.0 + 0j]]
    paulis = [
        I2,
        [[0j, 1.0 + 0j], [1.0 + 0j, 0j]],
        [[0j, -1j], [1j, 0j]],
        [[1.0 + 0j, 0j], [0j, -1.0 + 0j]],
    ]
    Phi = bell_projectors()["I"]
    out = [[0j] * 4 for _ in range(4)]
    for prob, sig in zip(p, paulis):
        U = kron(I2, sig)
        Ud = [[U[j][i].conjugate() for j in range(4)] for i in range(4)]
        term = mat_mul(mat_mul(U, Phi), Ud)
        for i in range(4):
            for j in range(4):
                out[i][j] += prob * term[i][j]
    return out


# ---------------------------------------------------------------------------
# 2. Upper bounds: Rains/REE and Barber-Pirandola (arXiv:2611.33317v2) Thm 1(b)
# ---------------------------------------------------------------------------

def rains_bound(p: Sequence[float]) -> float:
    F = max(p)
    if F <= 0.5:
        return 0.0
    return 1.0 - h2(F)


def barber_pirandola_strict_upper(p: Sequence[float]) -> Tuple[float, float]:
    """Analytic strict strong-converse upper bound on D_PPT (hence D_LOCC)
    from Barber & Pirandola, arXiv:2611.33317v2, Theorem 1(b) / Appendix D.
    Returns (upper_bound, shortfall_below_rains).
    """
    ps = sorted(p, reverse=True)
    F = ps[0]
    if F <= 0.5:
        return 0.0, 0.0
    rb = 1.0 - h2(F)
    if ps[3] <= 0.0:
        return rb, 0.0
    e = 1.0 - F
    v = [x / e for x in ps[1:]]
    C = (sum(1.0 / vi for vi in v) - 7.0) / 16.0
    s = e / F
    L = math.log(1.0 / s)
    denom = math.log(2.0) * L * math.cosh((math.pi ** 2) / L)

    def delta_at_b(b: float) -> float:
        K = (e * b) / math.pi - (C + e / 8.0) * b * b
        if K <= 0.0:
            return 0.0
        a_opt = min(math.pi - 1e-12, math.sqrt(K / (3.0 * C)))
        gamma = K - C * a_opt * a_opt
        if gamma <= 0.0:
            return 0.0
        return (2.0 * a_opt * gamma) / denom

    b_max = min(1.0 - s, (e / math.pi) / (C + e / 8.0))
    if b_max <= 0.0:
        return rb, 0.0
    # Unimodal on (0, b_max); use golden-section search
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    lo, hi = 0.0, b_max
    c = hi - gr * (hi - lo)
    d = lo + gr * (hi - lo)
    fc, fd = delta_at_b(c), delta_at_b(d)
    for _ in range(80):
        if fc < fd:
            lo = c
            c, fc = d, fd
            d = lo + gr * (hi - lo)
            fd = delta_at_b(d)
        else:
            hi = d
            d, fd = c, fc
            c = hi - gr * (hi - lo)
            fc = delta_at_b(c)
    best_shortfall = max(fc, fd)
    return rb - best_shortfall, best_shortfall


# ---------------------------------------------------------------------------
# 3. Constructive LOCC lower bounds: Hashing, Greedy/DEJMPS recurrence, VV05
# ---------------------------------------------------------------------------

def hashing_rate(p: Sequence[float]) -> float:
    return max(0.0, 1.0 - H_dist(p))


def dejmps_step(p: Sequence[float], keep_axis: int = 3) -> Tuple[float, Tuple[float, float, float, float]]:
    """Exact 2-to-1 bilateral CNOT recurrence keeping axis `keep_axis` in {1,2,3}
    paired with I (axis 0), suppressing the other two Pauli errors (DEJMPS96 / AJSS26).
    """
    p0 = p[0]
    p_keep = p[keep_axis]
    others = [p[i] for i in (1, 2, 3) if i != keep_axis]
    pa, pb = others[0], others[1]
    p_pass = (p0 + p_keep) ** 2 + (pa + pb) ** 2
    q0 = (p0 * p0 + p_keep * p_keep) / p_pass
    q_keep = (2.0 * p0 * p_keep) / p_pass
    qa = (pa * pa + pb * pb) / p_pass
    qb = (2.0 * pa * pb) / p_pass
    # Return ordered tuple (p_I, sorted other three descending)
    rest = sorted([q_keep, qa, qb], reverse=True)
    return p_pass, (q0, rest[0], rest[1], rest[2])


def greedy_recurrence_hashing(p: Sequence[float], max_rounds: int = 12) -> Tuple[float, int]:
    """Exact Greedy recurrence (AJSS26, Sec. 3: choose minimal non-identity axis)
    followed by asymptotic hashing, optimizing the stopping round k in [0, max_rounds].
    """
    ps = sorted(p, reverse=True)
    if ps[0] <= 0.5:
        return 0.0, 0
    cur = (ps[0], ps[1], ps[2], ps[3])
    best_rate = hashing_rate(cur)
    best_k = 0
    survival_factor = 1.0
    for k in range(1, max_rounds + 1):
        # Greedy axis selection: pair I with the smallest error probability (index 3)
        p_pass, nxt = dejmps_step(cur, keep_axis=3)
        survival_factor *= 0.5 * p_pass
        rate = survival_factor * hashing_rate(nxt)
        if rate > best_rate:
            best_rate = rate
            best_k = k
        cur = nxt
    return best_rate, best_k


def vv05_aem_parity_yield(p: Sequence[float], m: int = 2) -> Tuple[float, float]:
    """Exact Vollbrecht-Verstraete / Hostens-Dehaene-De Moor appended-ebit
    parity-check measurement (AEM) yield on m copies of rho_p (VV05 Sec. III;
    HDM06 Sec. II; BP26 Eq. 43).

    Measuring parity b = x_1 ^ ... ^ x_m across m copies using an appended pure
    ebit (converted to unassisted LOCC via syndrome compression at cost h_2(P_0)
    ebits per m-copy block, with zero phase kickback) yields:
        Y_AEM(m, p) = (1/m) * [P_0 max(0, m - H_0) + P_1 max(0, m - H_1) - h_2(P_0)].
    Optimizes over all 3 Clifford choices of the unmeasured Pauli axis.
    Returns (best_yield, max_chain_rule_error).
    """
    if max(p) <= 0.5 or m < 2:
        return hashing_rate(p), 0.0
    ps = sorted(p, reverse=True)
    best = 0.0
    max_chain_err = 0.0
    H_single = H_dist(ps)
    for keep_idx in (1, 2, 3):
        p0 = ps[0]
        pz = ps[keep_idx]
        rem = [ps[i] for i in (1, 2, 3) if i != keep_idx]
        px, py = rem[0], rem[1]
        q0, q1 = p0 + pz, px + py
        h_z0 = h2(p0 / q0) if q0 > 1e-300 else 0.0
        h_z1 = h2(px / q1) if q1 > 1e-300 else 0.0
        P = [0.0, 0.0]
        HX_num = [0.0, 0.0]
        HZ_given_X = [0.0, 0.0]
        for w in range(m + 1):
            b = w & 1
            cnt = math.comb(m, w)
            pw_single = (q0 ** (m - w)) * (q1 ** w)
            pw_tot = cnt * pw_single
            P[b] += pw_tot
            if pw_single > 1e-300:
                HX_num[b] -= pw_tot * math.log2(pw_single)
            HZ_given_X[b] += pw_tot * ((m - w) * h_z0 + w * h_z1)
        # Verify exact Shannon chain rule: P0*H0 + P1*H1 + h2(P0) == m * H(p)
        H_cond = [0.0, 0.0]
        for b in (0, 1):
            if P[b] > 1e-300:
                H_X_cond = HX_num[b] / P[b] + math.log2(P[b])
                H_Z_cond = HZ_given_X[b] / P[b]
                H_cond[b] = H_X_cond + H_Z_cond
        chain_lhs = P[0] * H_cond[0] + P[1] * H_cond[1] + h2(P[0])
        max_chain_err = max(max_chain_err, abs(chain_lhs - m * H_single))
        val = (
            P[0] * max(0.0, m - H_cond[0])
            + P[1] * max(0.0, m - H_cond[1])
            - h2(P[0])
        ) / m
        if val > best:
            best = val
    return best, max_chain_err


def best_constructive_locc_bound(p: Sequence[float]) -> Tuple[float, str]:
    r_hash = hashing_rate(p)
    best_r, label = r_hash, "hashing"
    # Direct AEM(m=2..8) on input state
    for m in (2, 3, 4, 5, 6, 8):
        r_aem, _ = vv05_aem_parity_yield(p, m)
        if r_aem > best_r + 1e-15:
            best_r, label = r_aem, f"AEM(m={m})"
    # Multi-round Greedy recurrence followed by hashing or AEM(m=2)
    ps = sorted(p, reverse=True)
    if ps[0] > 0.5:
        cur = (ps[0], ps[1], ps[2], ps[3])
        surv = 1.0
        for k in range(1, 13):
            p_pass, nxt = dejmps_step(cur, keep_axis=3)
            surv *= 0.5 * p_pass
            r_h = surv * hashing_rate(nxt)
            if r_h > best_r + 1e-15:
                best_r, label = r_h, f"rec(k={k})+hash"
            r_a2, _ = vv05_aem_parity_yield(nxt, 2)
            if surv * r_a2 > best_r + 1e-15:
                best_r, label = surv * r_a2, f"rec(k={k})+AEM2"
            cur = nxt
    return best_r, label


# ---------------------------------------------------------------------------
# 4. Candidate checker (--check-json)
# ---------------------------------------------------------------------------

def check_candidate(data: dict) -> Tuple[bool, str]:
    if "p" not in data or "rate" not in data:
        return False, "Missing required keys 'p' (4-element probability vector) and 'rate'."
    p = data["p"]
    rate = float(data["rate"])
    if not isinstance(p, list) or len(p) != 4:
        return False, "Field 'p' must be a list of 4 nonnegative numbers summing to 1."
    p = [float(x) for x in p]
    if any(x < -1e-12 for x in p) or abs(sum(p) - 1.0) > 1e-9:
        return False, f"Invalid probability vector p={p} (sum={sum(p)})."
    F = max(p)
    if F <= 0.5 + 1e-12:
        if abs(rate) <= 1e-12:
            return True, f"PASS: separable state (F={F:.6f} <= 1/2) has exact D_LOCC = 0."
        return False, f"REJECT: separable state (F={F:.6f} <= 1/2) cannot have nonzero rate {rate:.6f}."
    rb = rains_bound(p)
    u_bp, shortfall = barber_pirandola_strict_upper(p)
    l_locc, method = best_constructive_locc_bound(p)
    rank = sum(1 for x in p if x > 1e-12)
    if rank <= 2:
        if abs(rate - rb) <= 1e-9:
            return True, f"PASS: rank-{rank} Bell-diagonal state matches exact D_LOCC = 1 - h_2(F) = {rb:.10f}."
        return False, f"REJECT: rank-{rank} Bell-diagonal state has exact D_LOCC = {rb:.10f}, got {rate:.10f}."
    if rate < l_locc - 1e-9:
        return False, f"REJECT: rate {rate:.10f} lies below constructive LOCC lower bound {l_locc:.10f} ({method})."
    if rank == 4 and (rate > u_bp + 1e-12 or (shortfall > 0.0 and rate >= rb - 1e-15)):
        return False, (
            f"REJECT: rate {rate:.10f} exceeds Barber-Pirandola strict full-rank converse "
            f"{u_bp:.10f} (shortfall {shortfall:.3e} below Rains {rb:.10f})."
        )
    if rate > rb + 1e-12:
        return False, f"REJECT: rate {rate:.10f} exceeds Rains bound {rb:.10f}."
    return True, (
        f"PASS: rate {rate:.10f} is consistent with [{l_locc:.10f} ({method}), "
        f"{u_bp:.10f} (BP26 upper)] (Rains={rb:.10f})."
    )


def main() -> int:
    parser = argparse.ArgumentParser(description="Calibration & checker for Bell-diagonal LOCC distillable entanglement.")
    parser.add_argument("--check-json", type=str, default=None, help="Path to JSON candidate file {'p': [...], 'rate': ...}.")
    args = parser.parse_args()

    if args.check_json is not None:
        with open(args.check_json, "r", encoding="utf-8") as fh:
            data = json.load(fh)
        ok, msg = check_candidate(data)
        print(msg)
        return 0 if ok else 1

    t0 = time.perf_counter()
    print("=== Calibration Suite: LOCC Distillable Entanglement of Qubit Bell-Diagonal States ===")

    # 1. Projector orthonormality, partial transpose spectrum, and Pauli Choi identity
    B = bell_projectors()
    keys = ("I", "X", "Y", "Z")
    max_ortho_err = 0.0
    for i, ki in enumerate(keys):
        for j, kj in enumerate(keys):
            prod = mat_mul(B[ki], B[kj])
            target = B[ki] if i == j else [[0j] * 4 for _ in range(4)]
            diff = [[prod[r][c] - target[r][c] for c in range(4)] for r in range(4)]
            max_ortho_err = max(max_ortho_err, mat_frob_norm(diff))
    assert max_ortho_err < 1e-15

    test_vectors = [
        ("Werner F=3/4", (0.75, 1.0 / 12.0, 1.0 / 12.0, 1.0 / 12.0)),
        ("Asymmetric full-rank", (0.72, 0.14, 0.09, 0.05)),
        ("Rank-3 face", (0.75, 0.15, 0.10, 0.0)),
        ("Rank-2 edge", (0.80, 0.20, 0.0, 0.0)),
        ("Separable boundary", (0.50, 0.20, 0.18, 0.12)),
    ]
    max_choi_err = 0.0
    max_pt_err = 0.0
    max_ree_err = 0.0
    for name, p in test_vectors:
        rho = bell_diagonal_state(p)
        choi = pauli_choi_state(p)
        choi_err = mat_frob_norm([[rho[r][c] - choi[r][c] for c in range(4)] for r in range(4)])
        max_choi_err = max(max_choi_err, choi_err)

        pt = partial_transpose_B_4x4(rho)
        pt_real = [[x.real for x in row] for row in pt]
        eigs = jacobi_eigs_real_sym(pt_real)
        expected = sorted(0.5 - x for x in p)
        pt_err = max(abs(a - b) for a, b in zip(eigs, expected))
        max_pt_err = max(max_pt_err, pt_err)

        # Separable comparator tau certifying E_R(rho_p) = R(rho_p) = 1 - h2(F) for F > 1/2
        F = max(p)
        if F > 0.5:
            q_tau = [0.5] + [0.5 * x / (1.0 - F) for x in p[1:]]
            tau = bell_diagonal_state(q_tau)
            tau_pt = partial_transpose_B_4x4(tau)
            tau_eigs = jacobi_eigs_real_sym([[x.real for x in row] for row in tau_pt])
            assert min(tau_eigs) >= -1e-15
            rel_ent = sum(pi * math.log2(pi / qi) for pi, qi in zip(p, q_tau) if pi > 1e-300)
            max_ree_err = max(max_ree_err, abs(rel_ent - (1.0 - h2(F))))
    assert max_choi_err < 1e-15 and max_pt_err < 1e-14 and max_ree_err < 1e-14
    print(
        f"[1] 4x4 Bell projectors, Pauli Choi identity, PT spectrum & separable comparator:\n"
        f"    max_ortho_err = {max_ortho_err:.3e}, max_choi_err = {max_choi_err:.3e}, "
        f"max_pt_err = {max_pt_err:.3e}, max_REE_err = {max_ree_err:.3e}  [PASS]"
    )

    # 2. Rank-2 exact closure vs rank-3 contrast & hashing threshold on Werner line
    # Find exact F_hash where 1 - h2(F) - (1-F)*log2(3) = 0
    lo, hi = 0.7, 0.9
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        val = 1.0 - H_dist((mid, (1.0 - mid) / 3.0, (1.0 - mid) / 3.0, (1.0 - mid) / 3.0))
        if val < 0.0:
            lo = mid
        else:
            hi = mid
    F_hash = 0.5 * (lo + hi)
    p_dep_hash = 4.0 * (1.0 - F_hash) / 3.0
    r2_err = abs(hashing_rate((0.80, 0.20, 0.0, 0.0)) - rains_bound((0.80, 0.20, 0.0, 0.0)))
    assert r2_err < 1e-15
    print(
        f"[2] Rank-2 exact closure & Werner hashing threshold:\n"
        f"    rank-2 |hash - Rains| at (0.8, 0.2, 0, 0) = {r2_err:.3e}\n"
        f"    Werner hashing zero F_hash = {F_hash:.10f} (depolarizing p_hash = {p_dep_hash:.10f})  [PASS]"
    )

    # 3. Werner / isotropic benchmark table: Hashing, Greedy Rec+Hash, VV05, Barber-Pirandola, Rains
    print("\n[3] Isotropic / Werner Benchmark Table  p = (F, (1-F)/3, (1-F)/3, (1-F)/3):")
    print(
        f"    {'F':>6s} {'p_dep':>8s} {'Hash':>10s} {'Rec+Hash':>10s} {'AEM(m=2)':>10s} "
        f"{'Best_LOCC':>10s} {'BP26_Up':>10s} {'Rains':>10s} {'LOCC_Method':>16s}"
    )
    werner_Fs = [0.52, 0.55, 0.60, 0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 0.98]
    max_chain_err = 0.0
    for F in werner_Fs:
        p = (F, (1.0 - F) / 3.0, (1.0 - F) / 3.0, (1.0 - F) / 3.0)
        p_dep = 4.0 * (1.0 - F) / 3.0
        r_h = hashing_rate(p)
        r_rh, _ = greedy_recurrence_hashing(p, max_rounds=12)
        r_aem2, cerr = vv05_aem_parity_yield(p, 2)
        max_chain_err = max(max_chain_err, cerr)
        u_bp, sf = barber_pirandola_strict_upper(p)
        rb = rains_bound(p)
        best_l, meth = best_constructive_locc_bound(p)
        assert best_l > 0.0, f"Expected positive LOCC yield at F={F}"
        assert sf > 0.0 and best_l < u_bp <= rb, f"Strict ordering failed at F={F}"
        if sf > 1e-15 * rb:
            assert u_bp < rb, f"Expected float64 separation u_bp < rb at F={F}"
        if F >= 0.80:
            assert r_aem2 > r_h, f"Expected AEM(m=2) > hashing at F={F}"
        print(
            f"    {F:6.2f} {p_dep:8.5f} {r_h:10.6f} {r_rh:10.6f} {r_aem2:10.6f} "
            f"{best_l:10.6f} {u_bp:10.6f} {rb:10.6f} {meth:>16s}"
        )
    assert max_chain_err < 1e-14
    print(f"    Exact AEM Shannon chain-rule max error = {max_chain_err:.3e}  [PASS]")

    # Highlight F = 3/4 comparison with PC-90189 PPT benchmark
    p_34 = (0.75, 1.0 / 12.0, 1.0 / 12.0, 1.0 / 12.0)
    l_34, m_34 = best_constructive_locc_bound(p_34)
    u_bp_34, sf_34 = barber_pirandola_strict_upper(p_34)
    print(
        f"\n    Canonical F = 3/4 benchmark (p = (3/4, 1/12, 1/12, 1/12), p_dep = 1/3):\n"
        f"      One-way hashing               = {hashing_rate(p_34):.6f} (1 - H = {1.0 - H_dist(p_34):+.6f})\n"
        f"      Constructive LOCC ({m_34}) = {l_34:.6f}\n"
        f"      PC-90189 certified PPT range  = [0.183805016, 0.188642396]\n"
        f"      BP26 analytic strict upper    = {u_bp_34:.10f} (shortfall = {sf_34:.3e})\n"
        f"      Rains / REE bound 1 - h_2(3/4)= {rains_bound(p_34):.10f}"
    )

    # 4. Asymmetric & rank-3 Bell-diagonal benchmarks
    print("\n[4] Asymmetric Full-Rank & Rank-3 Bell-Diagonal Benchmarks:")
    asym_cases = [
        ("Rank-3 symmetric (0.75, 0.125, 0.125, 0)", (0.75, 0.125, 0.125, 0.0)),
        ("Rank-3 biased    (0.75, 0.20, 0.05, 0)", (0.75, 0.20, 0.05, 0.0)),
        ("Near-face full   (0.75, 0.12, 0.12, 0.01)", (0.75, 0.12, 0.12, 0.01)),
        ("Asymmetric full  (0.85, 0.09, 0.04, 0.02)", (0.85, 0.09, 0.04, 0.02)),
    ]
    for label, p in asym_cases:
        r_h = hashing_rate(p)
        best_l, meth = best_constructive_locc_bound(p)
        u_bp, sf = barber_pirandola_strict_upper(p)
        rb = rains_bound(p)
        assert best_l > 0.0 and best_l < rb
        if p[3] > 0.0:
            assert u_bp < rb
        print(
            f"    {label:42s} | hash={r_h:.6f} | LOCC={best_l:.6f} ({meth}) | "
            f"BP26={u_bp:.6f} | Rains={rb:.6f}"
        )

    # 5. Built-in positive & negative controls for --check-json
    controls = [
        ("POS_werner_3_4_mid", {"p": [0.75, 1 / 12, 1 / 12, 1 / 12], "rate": 0.10}, True),
        ("POS_rank2_exact", {"p": [0.80, 0.20, 0.0, 0.0], "rate": 1.0 - h2(0.80)}, True),
        ("POS_separable_zero", {"p": [0.50, 0.20, 0.15, 0.15], "rate": 0.0}, True),
        ("NEG_separable_pos", {"p": [0.50, 0.20, 0.15, 0.15], "rate": 0.01}, False),
        ("NEG_above_BP26", {"p": [0.75, 1 / 12, 1 / 12, 1 / 12], "rate": 1.0 - h2(0.75)}, False),
        ("NEG_below_LOCC", {"p": [0.90, 1 / 30, 1 / 30, 1 / 30], "rate": 0.30}, False),
        ("NEG_rank2_wrong", {"p": [0.80, 0.20, 0.0, 0.0], "rate": 0.25}, False),
    ]
    for cname, payload, expected_ok in controls:
        ok, msg = check_candidate(payload)
        assert ok == expected_ok, f"Control {cname} failed: got {ok}, msg={msg}"
    dt = time.perf_counter() - t0
    print(f"\n[5] Candidate checker controls: {len(controls)}/{len(controls)} passed (3 positive, 4 negative)  [PASS]")
    print(f"ALL CHECKS PASSED in {dt:.4f} s.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
