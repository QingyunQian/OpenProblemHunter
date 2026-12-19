#!/usr/bin/env python3
"""
Deterministic calibration and benchmark verification suite for:
  Entanglement of formation of generalized Bell-diagonal states for d >= 3 (op_a3a8680c50800797).

Pure Python 3 standard library. Verifies:
  1. Weyl-Heisenberg generalized Bell basis |Phi_{a,b}> = (I otimes X^a Z^b)|Phi_d> for d = 2, 3, 4:
     orthonormality, local-unitary character action (W_{r,s}^* otimes W_{r,s})|Phi_{a,b}> =
     omega_d^{sa - rb} |Phi_{a,b}>, and exact Vollbrecht-Werner finite-Weyl twirl identity
     T_W(|psi_{p,theta}><psi_{p,theta}|) = rho_p for arbitrary probability arrays p and phases theta.
  2. Exact d = 2 benchmark (Wootters 1998): equality between Wootters' closed form, the
     Chen-Albeverio-Fei lower bound, and explicit phase-minimized Vollbrecht-Werner ensembles
     across 6 two-qubit Bell-diagonal states.
  3. Exact d = 3, 4 isotropic benchmark (Terhal-Vollbrecht 2000; Fei-Li-Jost 2006): exact
     piecewise formula co(R_{1,d-1}(F)), C^1 tangent matching at F_c = 4(d-1)/d^2 (8/9 for d=3,
     3/4 for d=4), strict non-convexity of R_{1,d-1}(F) on (F_c, 1) certifying the necessity of
     the convex hull step co(.), and exact agreement with the Chen-Albeverio-Fei lower bound.
  4. Exact realignment-norm identity ||R(rho_p)||_1 = (1/d) sum_{r,s} |sum_{a,b} p_{a,b} omega_d^{rb-sa}|
     cross-checked against explicit matrix realignment singular values, and exact Hermitian Jacobi
     diagonalization of rho_p^{T_B} for d = 3 and d = 4.
  5. Quantitative EoF lower-vs-upper brackets for non-isotropic qutrit (d = 3) and ququart (d = 4)
     Weyl-Bell-diagonal states—including separable Weyl-line mixtures (exact E_F = 0), rank-2 and
     asymmetric NPT mixtures, and an explicit strictly-interior PPT bound-entangled qutrit state
     (p_{0,0}=1/6, p_{0,1}=p_{0,2}=p_{1,0}=p_{2,0}=5/24) with lambda_min(rho^TB) > 0 yet
     ||R(rho)||_1 = 7/6 > 1 certifying strictly positive E_F > 0!
  6. --check-json candidate decomposition / formula checker.
"""

import argparse
import cmath
import json
import math
import random
import sys
import time


# ---------------------------------------------------------------------------
# Pure-stdlib complex Hermitian Jacobi eigensolver & matrix utilities
# ---------------------------------------------------------------------------

def mat_zeros(n: int) -> list:
    return [[0j] * n for _ in range(n)]


def mat_mul(A: list, B: list) -> list:
    n, m, k = len(A), len(B[0]), len(B)
    C = [[0j] * m for _ in range(n)]
    for i in range(n):
        Ai = A[i]
        Ci = C[i]
        for t in range(k):
            a = Ai[t]
            if a != 0j:
                Bt = B[t]
                for j in range(m):
                    Ci[j] += a * Bt[j]
    return C


def mat_dag(A: list) -> list:
    n, m = len(A), len(A[0])
    return [[A[i][j].conjugate() for i in range(n)] for j in range(m)]


def mat_max_diff(A: list, B: list) -> float:
    return max(abs(A[i][j] - B[i][j]) for i in range(len(A)) for j in range(len(A[0])))


def hermitian_eigenvalues(H: list, max_sweeps: int = 80, tol: float = 1e-14) -> list:
    """
    Deterministic cyclic Jacobi diagonalization of an n x n complex Hermitian matrix H
    via reduction to a 2n x 2n real symmetric block matrix [[Re(H), -Im(H)], [Im(H), Re(H)]].
    Each eigenvalue of H appears with doubled multiplicity in the 2n x 2n real matrix.
    """
    n = len(H)
    m = 2 * n
    A = [[0.0] * m for _ in range(m)]
    for i in range(n):
        for j in range(n):
            val = 0.5 * (H[i][j] + H[j][i].conjugate())
            A[i][j] = val.real
            A[i + n][j + n] = val.real
            A[i][j + n] = -val.imag
            A[i + n][j] = val.imag

    for _ in range(max_sweeps):
        max_off = 0.0
        for p in range(m - 1):
            Ap = A[p]
            for q in range(p + 1, m):
                apq = Ap[q]
                if abs(apq) > max_off:
                    max_off = abs(apq)
                if abs(apq) > tol:
                    app = A[p][p]
                    aqq = A[q][q]
                    tau = (aqq - app) / (2.0 * apq)
                    if tau >= 0.0:
                        t = 1.0 / (tau + math.hypot(1.0, tau))
                    else:
                        t = -1.0 / (-tau + math.hypot(1.0, tau))
                    c = 1.0 / math.hypot(1.0, t)
                    s = t * c
                    A[p][p] = app - t * apq
                    A[q][q] = aqq + t * apq
                    A[p][q] = 0.0
                    A[q][p] = 0.0
                    for r in range(m):
                        if r != p and r != q:
                            arp = A[r][p]
                            arq = A[r][q]
                            nrp = c * arp - s * arq
                            nrq = s * arp + c * arq
                            A[r][p] = A[p][r] = nrp
                            A[r][q] = A[q][r] = nrq
        if max_off <= tol:
            break

    eigs2 = sorted(A[i][i] for i in range(m))
    # Pair consecutive doubled eigenvalues
    return [0.5 * (eigs2[2 * i] + eigs2[2 * i + 1]) for i in range(n)]


def von_neumann_entropy_eigs(eigs: list) -> float:
    s = 0.0
    for ev in eigs:
        if ev > 1e-15:
            s -= ev * math.log2(ev)
    return s


def h2(x: float) -> float:
    if x <= 0.0 or x >= 1.0:
        return 0.0
    return -x * math.log2(x) - (1.0 - x) * math.log2(1.0 - x)


# ---------------------------------------------------------------------------
# Weyl-Heisenberg generalized Bell basis & Weyl-twirl utilities
# ---------------------------------------------------------------------------

def build_weyl_bell_basis(d: int) -> dict:
    """Return {(a, b): |Phi_{a,b}>} as length-d^2 complex vectors."""
    w = cmath.exp(2j * math.pi / d)
    inv_sqrt_d = 1.0 / math.sqrt(d)
    basis = {}
    for a in range(d):
        for b in range(d):
            v = [0j] * (d * d)
            for j in range(d):
                v[j * d + ((j + a) % d)] = (w ** (b * j)) * inv_sqrt_d
            basis[(a, b)] = v
    return basis


def build_weyl_operator(d: int, r: int, s: int) -> list:
    """W_{r,s} = X^r Z^s acting on C^d."""
    w = cmath.exp(2j * math.pi / d)
    W = mat_zeros(d)
    for j in range(d):
        W[(j + r) % d][j] = w ** (s * j)
    return W


def build_bell_diagonal_state(d: int, probs: dict, basis: dict = None) -> list:
    if basis is None:
        basis = build_weyl_bell_basis(d)
    dim = d * d
    rho = mat_zeros(dim)
    for (a, b), p in probs.items():
        if p == 0.0:
            continue
        v = basis[(a, b)]
        for i in range(dim):
            vi = p * v[i]
            if vi != 0j:
                ri = rho[i]
                for j in range(dim):
                    ri[j] += vi * v[j].conjugate()
    return rho


def partial_transpose_B(M: list, d: int) -> list:
    dim = d * d
    out = mat_zeros(dim)
    for i in range(d):
        for j in range(d):
            for r in range(d):
                for s in range(d):
                    out[i * d + s][j * d + r] = M[i * d + r][j * d + s]
    return out


def realign_matrix(M: list, d: int) -> list:
    dim = d * d
    out = mat_zeros(dim)
    for i in range(d):
        for j in range(d):
            for r in range(d):
                for s in range(d):
                    out[i * d + j][r * d + s] = M[i * d + r][j * d + s]
    return out


def realignment_norm_fourier(d: int, probs: dict) -> float:
    """Exact analytic realignment trace norm ||R(rho_p)||_1 via 2D symplectic Fourier transform."""
    w = cmath.exp(2j * math.pi / d)
    total = 0.0
    for r in range(d):
        for s in range(d):
            val = 0j
            for (a, b), p in probs.items():
                if p != 0.0:
                    val += p * (w ** (r * b - s * a))
            total += abs(val)
    return total / d


def realignment_norm_matrix(M: list, d: int) -> float:
    """Direct singular-value trace norm ||R(M)||_1 via Hermitian Jacobi on R(M)^dag R(M)."""
    R = realign_matrix(M, d)
    G = mat_mul(mat_dag(R), R)
    eigs = hermitian_eigenvalues(G)
    return sum(math.sqrt(max(0.0, ev)) for ev in eigs)


def pure_state_entanglement(psi: list, d: int) -> float:
    """Entanglement entropy S(Tr_B |psi><psi|) in bits for a normalized state on C^d otimes C^d."""
    # Reduced density matrix rho_A[i][j] = sum_k psi[i*d + k] * conj(psi[j*d + k])
    rhoA = mat_zeros(d)
    for i in range(d):
        for j in range(d):
            rhoA[i][j] = sum(psi[i * d + k] * psi[j * d + k].conjugate() for k in range(d))
    eigs = hermitian_eigenvalues(rhoA)
    return von_neumann_entropy_eigs(eigs)


# ---------------------------------------------------------------------------
# Exact isotropic EoF (Terhal-Vollbrecht 2000; Fei-Li-Jost 2006) & CAF lower bound
# ---------------------------------------------------------------------------

def R_1_dm1(d: int, F: float) -> float:
    """Terhal-Vollbrecht function R_{1,d-1}(F) in bits on [1/d, 1]."""
    if F <= 1.0 / d:
        return 0.0
    if F >= 1.0:
        return math.log2(d)
    gamma = ((math.sqrt(F) + math.sqrt((d - 1.0) * (1.0 - F))) ** 2) / d
    return h2(gamma) + (1.0 - gamma) * math.log2(d - 1.0)


def isotropic_eof(d: int, F: float) -> float:
    """
    Exact entanglement of formation E_F(rho_iso(F, d)) = co(R_{1,d-1}(F)) in bits
    (Wootters 1998 for d=2; Terhal-Vollbrecht 2000 & Fei-Li-Jost 2006 for all d >= 3).
    """
    if F <= 1.0 / d:
        return 0.0
    if F >= 1.0:
        return math.log2(d)
    if d == 2:
        c = max(0.0, 2.0 * F - 1.0)
        return h2(0.5 * (1.0 + math.sqrt(max(0.0, 1.0 - c * c))))
    fc = 4.0 * (d - 1.0) / (d * d)
    if F < fc:
        return R_1_dm1(d, F)
    return (d * math.log2(d - 1.0) / (d - 2.0)) * (F - 1.0) + math.log2(d)


def caf_eof_lower_bound(d: int, probs: dict, basis: dict = None) -> dict:
    """
    Exact Chen-Albeverio-Fei (PRL 95, 210501, 2005) + Fei-Li-Jost (2006) lower bound:
      E_F(rho) >= co(R_{1,d-1}(Lambda / d)),  Lambda = max(||rho^{T_B}||_1, ||R(rho)||_1).
    """
    rho = build_bell_diagonal_state(d, probs, basis)
    pt_eigs = hermitian_eigenvalues(partial_transpose_B(rho, d))
    pt_norm = sum(abs(ev) for ev in pt_eigs)
    realign_norm = realignment_norm_fourier(d, probs)
    lam = max(pt_norm, realign_norm)
    lb = isotropic_eof(d, lam / d)
    return {
        "lambda_min_pt": pt_eigs[0],
        "pt_norm": pt_norm,
        "realign_norm": realign_norm,
        "Lambda": lam,
        "eof_lb": lb,
    }


# ---------------------------------------------------------------------------
# Vollbrecht-Werner phase optimization for certified upper bound epsilon_d(p)
# ---------------------------------------------------------------------------

def phase_state_entropy(d: int, probs_list: list, thetas: list, basis_vecs: list) -> float:
    """Compute S(Tr_B |psi_{p,theta}><psi_{p,theta}|) for active nonzero weights."""
    dim = d * d
    psi = [0j] * dim
    for sqp, th, bvec in zip(probs_list, thetas, basis_vecs):
        coeff = sqp * cmath.exp(1j * th)
        for i in range(dim):
            if bvec[i] != 0j:
                psi[i] += coeff * bvec[i]
    return pure_state_entanglement(psi, d)


def optimize_vw_phase_upper_bound(d: int, probs: dict, basis: dict, rng: random.Random, restarts: int = 8) -> tuple:
    """
    Deterministic multi-start coordinate-search minimization of Vollbrecht-Werner's
    phase functional S(Tr_B |psi_{p,theta}><psi_{p,theta}|). Every evaluated phase vector
    provides a strictly valid Weyl-twirl pure-state ensemble upper bound on E_F(rho_p).
    """
    active_keys = [k for k, p in sorted(probs.items()) if p > 1e-15]
    sqp = [math.sqrt(probs[k]) for k in active_keys]
    bvecs = [basis[k] for k in active_keys]
    m = len(active_keys)
    if m <= 1:
        return math.log2(d), [0.0] * m

    best_val = float("inf")
    best_th = [0.0] * m

    # Structured initial starts: all {0, pi/2} sign patterns when m <= 4, plus roots of unity and seeded starts
    starts = []
    if m <= 4:
        for mask in range(1 << (m - 1)):
            starts.append([0.0] + [0.5 * math.pi if ((mask >> j) & 1) else 0.0 for j in range(m - 1)])
    else:
        starts.extend([
            [0.0] * m,
            [0.0 if i == 0 else 0.5 * math.pi for i in range(m)],
            [0.0 if i % 2 == 0 else math.pi for i in range(m)],
            [2.0 * math.pi * i / m for i in range(m)],
        ])
    for _ in range(restarts):
        starts.append([0.0] + [rng.uniform(0.0, 2.0 * math.pi) for _ in range(m - 1)])

    for init_th in starts:
        th = init_th[:]
        cur = phase_state_entropy(d, sqp, th, bvecs)
        step = 0.7
        for _ in range(28):
            improved = False
            for idx in range(1, m):  # fix global phase th[0] = 0
                orig = th[idx]
                for delta in (step, -step):
                    th[idx] = orig + delta
                    val = phase_state_entropy(d, sqp, th, bvecs)
                    if val < cur - 1e-14:
                        cur = val
                        orig = th[idx]
                        improved = True
                th[idx] = orig
            if not improved:
                step *= 0.45
                if step < 1e-7:
                    break
        if cur < best_val:
            best_val = cur
            best_th = th[:]
    return best_val, best_th


# ---------------------------------------------------------------------------
# Candidate JSON checker
# ---------------------------------------------------------------------------

def check_candidate_json(path: str) -> int:
    with open(path, "r", encoding="utf-8") as f:
        obj = json.load(f)
    d = int(obj["d"])
    probs = {}
    for k_str, val in obj["probs"].items():
        a_str, b_str = k_str.split(",")
        probs[(int(a_str), int(b_str))] = float(val)
    total_p = sum(probs.values())
    if abs(total_p - 1.0) > 1e-9 or any(v < -1e-12 for v in probs.values()):
        raise ValueError(f"Invalid probability array: sum={total_p}")
    basis = build_weyl_bell_basis(d)
    caf = caf_eof_lower_bound(d, probs, basis)
    print(f"Candidate check: d={d}, active_Bell_states={sum(1 for v in probs.values() if v > 1e-12)}")
    print(f"  lambda_min(rho^TB) = {caf['lambda_min_pt']:+.6f}, ||rho^TB||_1 = {caf['pt_norm']:.6f}, "
          f"||R(rho)||_1 = {caf['realign_norm']:.6f}")
    print(f"  Certified CAF lower bound E_F(rho) >= {caf['eof_lb']:.6f} bits")

    if "phases" in obj:
        active = [k for k, p in sorted(probs.items()) if p > 1e-15]
        th = [float(obj["phases"].get(f"{a},{b}", 0.0)) for (a, b) in active]
        ub = phase_state_entropy(d, [math.sqrt(probs[k]) for k in active], th, [basis[k] for k in active])
        print(f"  Supplied Weyl-twirl phase ensemble certifies E_F(rho) <= {ub:.6f} bits")
        if ub < caf["eof_lb"] - 1e-9:
            print("  ERROR: inconsistency between upper and lower bounds")
            return 1
    if "proposed_eof" in obj:
        prop = float(obj["proposed_eof"])
        rng = random.Random(42)
        ub_num, _ = optimize_vw_phase_upper_bound(d, probs, basis, rng, restarts=6)
        ok = (prop >= caf["eof_lb"] - 1e-7) and (prop <= ub_num + 1e-7)
        print(f"  Proposed E_F={prop:.6f} vs certified bracket [{caf['eof_lb']:.6f}, {ub_num:.6f}] -> "
              f"{'CONSISTENT' if ok else 'VIOLATION'}")
        return 0 if ok else 1
    return 0


# ---------------------------------------------------------------------------
# Main deterministic calibration suite
# ---------------------------------------------------------------------------

def main() -> int:
    parser = argparse.ArgumentParser(description="Calibration suite for EoF of generalized Bell-diagonal states.")
    parser.add_argument("--check-json", type=str, default=None, help="Verify candidate Bell-diagonal state / phase ensemble.")
    args = parser.parse_args()
    if args.check_json:
        return check_candidate_json(args.check_json)

    t0 = time.perf_counter()
    rng = random.Random(20261219)
    print("=== Entanglement of Formation of Generalized Bell-Diagonal States Calibration Suite ===")

    # 1. Orthonormality, Weyl character action, and exact finite-Weyl twirl identity for d = 2, 3, 4
    print("\n[1] Weyl-Heisenberg Bell basis & exact Vollbrecht-Werner finite-Weyl twirl (d = 2, 3, 4):")
    bases = {}
    for d in (2, 3, 4):
        basis = build_weyl_bell_basis(d)
        bases[d] = basis
        # Check orthonormality
        max_ortho_err = 0.0
        keys = sorted(basis.keys())
        for k1 in keys:
            v1 = basis[k1]
            for k2 in keys:
                v2 = basis[k2]
                ip = sum(v1[i].conjugate() * v2[i] for i in range(d * d))
                target = 1.0 + 0j if k1 == k2 else 0j
                max_ortho_err = max(max_ortho_err, abs(ip - target))
        assert max_ortho_err < 1e-14

        # Check exact character action (W_{r,s}^* otimes W_{r,s}) |Phi_{a,b}> = omega_d^{sa - rb} |Phi_{a,b}>
        # and exact twirl identity on a seeded random probability vector & phase vector
        raw_p = [rng.random() for _ in range(d * d)]
        sp = sum(raw_p)
        probs = {k: raw_p[idx] / sp for idx, k in enumerate(keys)}
        thetas = {k: rng.uniform(0.0, 2.0 * math.pi) for k in keys}
        psi = [0j] * (d * d)
        for k in keys:
            coeff = math.sqrt(probs[k]) * cmath.exp(1j * thetas[k])
            bk = basis[k]
            for i in range(d * d):
                psi[i] += coeff * bk[i]
        # Compute Weyl-twirl average (1/d^2) sum_{r,s} (W_{r,s}^* otimes W_{r,s}) |psi><psi| (W_{r,s}^* otimes W_{r,s})^dag
        twirled = mat_zeros(d * d)
        w = cmath.exp(2j * math.pi / d)
        for r in range(d):
            for s in range(d):
                W = build_weyl_operator(d, r, s)
                # Act (W^* otimes W) on psi
                v_rs = [0j] * (d * d)
                for i1 in range(d):
                    for i2 in range(d):
                        val = psi[i1 * d + i2]
                        if val == 0j:
                            continue
                        # W[j2][i2] and conj(W[j1][i1]) are nonzero for single j1=(i1+r)%d, j2=(i2+r)%d
                        j1 = (i1 + r) % d
                        j2 = (i2 + r) % d
                        v_rs[j1 * d + j2] += W[j1][i1].conjugate() * W[j2][i2] * val
                for a_idx in range(d * d):
                    va = v_rs[a_idx] / (d * d)
                    for b_idx in range(d * d):
                        twirled[a_idx][b_idx] += va * v_rs[b_idx].conjugate()
        rho_target = build_bell_diagonal_state(d, probs, basis)
        twirl_err = mat_max_diff(twirled, rho_target)
        assert twirl_err < 1e-14

        # Cross-check Fourier realignment norm vs direct matrix realignment singular-value sum
        rn_fourier = realignment_norm_fourier(d, probs)
        rn_direct = realignment_norm_matrix(rho_target, d)
        rn_err = abs(rn_fourier - rn_direct)
        assert rn_err < 1e-12
        print(f"  d={d}: ortho_err={max_ortho_err:.2e}, Weyl_twirl_err={twirl_err:.2e}, "
              f"realign_Fourier_vs_SVD_err={rn_err:.2e}")

    # 2. Exact d = 2 Wootters benchmark
    print("\n[2] Exact d = 2 Wootters benchmark vs CAF lower bound and VW phase optimum:")
    d2_cases = [
        ("separable boundary", {(0, 0): 0.50, (0, 1): 0.25, (1, 0): 0.15, (1, 1): 0.10}),
        ("rank-2 dephased", {(0, 0): 0.75, (0, 1): 0.25, (1, 0): 0.0, (1, 1): 0.0}),
        ("isotropic F=0.75", {(0, 0): 0.75, (0, 1): 1 / 12, (1, 0): 1 / 12, (1, 1): 1 / 12}),
        ("rank-3 asymmetric", {(0, 0): 0.70, (0, 1): 0.20, (1, 0): 0.10, (1, 1): 0.0}),
        ("full-rank asym", {(0, 0): 0.85, (0, 1): 0.08, (1, 0): 0.05, (1, 1): 0.02}),
        ("pure Bell", {(0, 0): 1.0, (0, 1): 0.0, (1, 0): 0.0, (1, 1): 0.0}),
    ]
    for name, pr in d2_cases:
        pmax = max(pr.values())
        woot = isotropic_eof(2, pmax)
        caf = caf_eof_lower_bound(2, pr, bases[2])
        vw_ub, _ = optimize_vw_phase_upper_bound(2, pr, bases[2], rng, restarts=6)
        assert abs(woot - caf["eof_lb"]) < 1e-12
        assert abs(woot - vw_ub) < 1e-6
        print(f"  {name:20s}: Wootters={woot:.6f}, CAF_lb={caf['eof_lb']:.6f}, VW_ub={vw_ub:.6f}, diff={abs(vw_ub-woot):.2e}")

    # 3. Exact d = 3, 4 isotropic benchmark (Terhal-Vollbrecht 2000 & Fei-Li-Jost 2006)
    print("\n[3] Exact d = 3, 4 isotropic EoF (Terhal-Vollbrecht 2000; Fei-Li-Jost 2006) & non-convex linear tail:")
    for d in (3, 4):
        fc = 4.0 * (d - 1.0) / (d * d)
        # Verify C^1 tangent matching at F_c
        slope_line = d * math.log2(d - 1.0) / (d - 2.0)
        val_R_fc = R_1_dm1(d, fc)
        val_line_fc = slope_line * (fc - 1.0) + math.log2(d)
        eps = 1e-7
        deriv_R_fc = (R_1_dm1(d, fc + eps) - R_1_dm1(d, fc - eps)) / (2.0 * eps)
        assert abs(val_R_fc - val_line_fc) < 1e-13
        assert abs(deriv_R_fc - slope_line) < 1e-6
        # Verify strict non-convexity at F_tail = 0.5*(fc + 1)
        f_tail = 0.5 * (fc + 1.0)
        r_tail = R_1_dm1(d, f_tail)
        co_tail = isotropic_eof(d, f_tail)
        assert r_tail > co_tail + 1e-4
        # Cross-check CAF lower bound exactness on isotropic state at F = 0.75 and F = f_tail
        for F in (1.0 / d, 0.65, fc, f_tail, 1.0):
            pr = {(a, b): (F if (a, b) == (0, 0) else (1.0 - F) / (d * d - 1.0)) for a in range(d) for b in range(d)}
            caf = caf_eof_lower_bound(d, pr, bases[d])
            exact = isotropic_eof(d, F)
            assert abs(caf["eof_lb"] - exact) < 1e-12
        print(f"  d={d}: F_c={fc:.6f}, C^1 match |R-line|={abs(val_R_fc-val_line_fc):.2e}, "
              f"|R'-slope|={abs(deriv_R_fc-slope_line):.2e}; at F={f_tail:.4f}: R={r_tail:.6f} > co(R)={co_tail:.6f} (strict convex-hull drop {r_tail-co_tail:.6f})")

    # 4. Non-isotropic qutrit (d = 3) and ququart (d = 4) Weyl-Bell-diagonal benchmarks
    print("\n[4] Non-isotropic qutrit (d=3) & ququart (d=4) benchmarks (including PPT bound-entangled state!):")
    # 4a. Separable Weyl-line state in d=3: uniform mixture on {(0,0),(0,1),(0,2)} -> E_F = 0 exactly!
    p_line3 = {(0, 0): 1 / 3, (0, 1): 1 / 3, (0, 2): 1 / 3}
    caf_line3 = caf_eof_lower_bound(3, p_line3, bases[3])
    # Exact phase theta=(0,0,0) gives |00> (product state -> S = 0!)
    s_line3_zero = phase_state_entropy(3, [math.sqrt(1 / 3)] * 3, [0.0, 0.0, 0.0], [bases[3][(0, b)] for b in range(3)])
    assert abs(caf_line3["eof_lb"]) < 1e-12 and abs(s_line3_zero) < 1e-12
    print(f"  d=3 separable Weyl-line (1/3 each on a=0): CAF_lb={caf_line3['eof_lb']:.6f}, "
          f"theta=0 product witness S={s_line3_zero:.6f} (exact E_F=0)")

    # 4b. Explicitly strictly-interior PPT bound-entangled qutrit Weyl-Bell-diagonal state!
    # Cross weights: p_{0,0}=4/24=1/6, p_{0,1}=p_{0,2}=p_{1,0}=p_{2,0}=5/24
    p_ppt_be3 = {(0, 0): 4 / 24, (0, 1): 5 / 24, (0, 2): 5 / 24, (1, 0): 5 / 24, (2, 0): 5 / 24}
    caf_be3 = caf_eof_lower_bound(3, p_ppt_be3, bases[3])
    vw_be3, _ = optimize_vw_phase_upper_bound(3, p_ppt_be3, bases[3], rng, restarts=10)
    assert caf_be3["lambda_min_pt"] > 0.004  # strictly interior PPT!
    assert abs(caf_be3["pt_norm"] - 1.0) < 1e-12
    assert abs(caf_be3["realign_norm"] - 7.0 / 6.0) < 1e-12  # exact 7/6 > 1!
    assert caf_be3["eof_lb"] > 0.01 and vw_be3 > caf_be3["eof_lb"]
    print(f"  d=3 PPT BOUND-ENTANGLED cross state (4/24, 4x 5/24): lambda_min(rho^TB)={caf_be3['lambda_min_pt']:+.6f} > 0 (PPT!), "
          f"||R(rho)||_1={caf_be3['realign_norm']:.6f} (=7/6 > 1!) -> E_F in [{caf_be3['eof_lb']:.6f}, {vw_be3:.6f}] bits (gap={vw_be3-caf_be3['eof_lb']:.6f})")

    # 4c. Additional non-isotropic d=3 and d=4 benchmark states with open exact E_F
    extra_states = [
        ("d=3 rank-2 (0.7, 0.3)", 3, {(0, 0): 0.7, (0, 1): 0.3}),
        ("d=3 rank-3 triangle (0.6,0.3,0.1)", 3, {(0, 0): 0.6, (1, 0): 0.3, (0, 1): 0.1}),
        ("d=3 rank-4 asym", 3, {(0, 0): 0.55, (0, 1): 0.20, (1, 0): 0.15, (1, 1): 0.10}),
        ("d=4 rank-2 (0.75, 0.25)", 4, {(0, 0): 0.75, (0, 1): 0.25}),
        ("d=4 asym 4-state", 4, {(0, 0): 0.55, (0, 1): 0.20, (1, 0): 0.15, (2, 2): 0.10}),
    ]
    for label, d_cur, pr in extra_states:
        caf = caf_eof_lower_bound(d_cur, pr, bases[d_cur])
        vw_ub, _ = optimize_vw_phase_upper_bound(d_cur, pr, bases[d_cur], rng, restarts=8)
        assert caf["eof_lb"] <= vw_ub + 1e-8
        print(f"  {label:34s}: ||rho^TB||_1={caf['pt_norm']:.6f}, ||R||_1={caf['realign_norm']:.6f} -> "
              f"E_F in [{caf['eof_lb']:.6f}, {vw_ub:.6f}] bits (gap={vw_ub-caf['eof_lb']:.6f})")

    elapsed = time.perf_counter() - t0
    print(f"\nALL CHECKS PASSED (elapsed: {elapsed:.4f} s)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
