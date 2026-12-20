from __future__ import annotations

import argparse
import cmath
import decimal
import json
import math
import sys
import time
from typing import Any, Dict, List, Sequence, Tuple


# ---------------------------------------------------------------------------
# Entropies & closed-form coherent information / upper bounds
# ---------------------------------------------------------------------------

def eta(x: float) -> float:
    if x <= 0.0:
        return 0.0
    return -x * math.log2(x)


def h2(x: float) -> float:
    return eta(x) + eta(1.0 - x)


def hashing_rate(d: int, p: float) -> float:
    """Single-letter coherent information of maximally mixed input I_d / d (in bits)."""
    q = p * (1.0 - 1.0 / (d * d))
    return math.log2(d) - h2(q) - q * math.log2(d * d - 1)


def rank_r_coherent_info(d: int, r: int, p: float) -> float:
    """Closed-form single-letter coherent information of sigma_r = P_r / r (1 <= r <= d).

    Output eigenvalues of N_{d, 1-p}(sigma_r):
      (1 - p)/r + p/d   with multiplicity r,
      p/d               with multiplicity d - r.
    Complementary output eigenvalues of N_{d, 1-p}^c(sigma_r):
      1 - p + p/(r d)   with multiplicity 1,
      p/(r d)           with multiplicity r*d - 1,
      0                 with multiplicity d^2 - r*d.
    (Cross-checked directly against explicit Weyl-Heisenberg Kraus Gram matrix below!)
    """
    lam_out_1 = (1.0 - p) / r + p / d
    lam_out_2 = p / d
    s_out = r * eta(lam_out_1) + (d - r) * eta(lam_out_2)

    lam_env_1 = 1.0 - p + p / (r * d)
    lam_env_2 = p / (r * d)
    s_env = eta(lam_env_1) + (r * d - 1) * eta(lam_env_2)
    return s_out - s_env


def nocloning_bound(d: int, p: float) -> float:
    val = 1.0 - 2.0 * (d + 1) * p / d
    return max(0.0, val) * math.log2(d)


def kfg22_flagged_bound(d: int, p: float) -> float:
    """Kianvash-Fanizza-Giovannetti (2022, arXiv:2008.02461 Sec. 5.4, Props. 2-3)
    one-parameter degradable flagged-extension upper bound Q_fmin(d, p).

    Applies when the identity Weyl weight 1 - q >= 1/2 (i.e. q = p(1 - 1/d^2) <= 1/2,
    which covers the ENTIRE non-antidegradable range p < d/(2(d+1))!).
    """
    if p <= 0.0:
        return math.log2(d)
    d2 = d * d
    q = p * (d2 - 1) / d2
    if q >= 0.5:
        return math.log2(d)
    s_w = eta(1.0 - q) + (d2 - 1) * eta(p / d2)

    def eval_x(x: float) -> float:
        # x = |gamma|^2 in [0, p / d^2]
        # |beta|^2 = p/d^2 - x >= 0
        # |alpha|^2 = (1 - q) - (d^2 - 1) |beta|^2 = 1 - 2q + (d^2 - 1) x >= 0
        alpha_sq = 1.0 - 2.0 * q + (d2 - 1) * x
        if alpha_sq < 0.0 or x < 0.0 or x > p / d2:
            return float("inf")
        rad_inner = x * d2 + 2.0 * math.sqrt(x * alpha_sq) + 1.0 - 2.0 * q
        # Note (sqrt(alpha_sq) + sqrt(x))^2 = alpha_sq + x + 2 sqrt(x alpha_sq) = 1 - 2q + d^2 x + 2 sqrt(x alpha_sq)!
        disc = (1.0 - 2.0 * q + (d2 - 2) * x) ** 2 + 4.0 * (d2 - 1) * (p / d2 - x) * rad_inner
        sqrt_disc = math.sqrt(max(0.0, disc))
        vp = 0.5 * (1.0 - (d2 - 2) * x + sqrt_disc)
        vm = 0.5 * (1.0 - (d2 - 2) * x - sqrt_disc)
        s_trc = (d2 - 2) * eta(x) + eta(vp) + eta(vm)
        return math.log2(d) - s_w + s_trc

    # Golden-section minimization on [0, p / d^2] (plus endpoints)
    lo = 0.0
    hi = p / d2
    best = min(eval_x(lo), eval_x(hi))
    # Coarse grid + golden-section refinement around minimum
    grid = 200
    best_idx = 0
    for i in range(grid + 1):
        x = lo + (hi - lo) * i / grid
        val = eval_x(x)
        if val < best:
            best = val
            best_idx = i
    a = lo + (hi - lo) * max(0, best_idx - 1) / grid
    b = lo + (hi - lo) * min(grid, best_idx + 1) / grid
    phi = (math.sqrt(5.0) - 1.0) / 2.0
    c = b - phi * (b - a)
    d_pt = a + phi * (b - a)
    fc, fd = eval_x(c), eval_x(d_pt)
    for _ in range(60):
        if fc < fd:
            b, d_pt, fd = d_pt, c, fc
            c = b - phi * (b - a)
            fc = eval_x(c)
        else:
            a, c, fc = c, d_pt, fd
            d_pt = a + phi * (b - a)
            fd = eval_x(d_pt)
    best = min(best, fc, fd)
    return max(0.0, best)


def bisect_root(fn, lo: float, hi: float, iters: int = 90) -> float:
    flo = fn(lo)
    fhi = fn(hi)
    assert flo * fhi <= 0.0, f"Root not bracketed: {flo}, {fhi}"
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        fmid = fn(mid)
        if flo * fmid <= 0.0:
            hi, fhi = mid, fmid
        else:
            lo, flo = mid, fmid
    return 0.5 * (lo + hi)


# ---------------------------------------------------------------------------
# Explicit Weyl-Heisenberg Kraus & Hermitian Jacobi eigensolver (pure stdlib)
# ---------------------------------------------------------------------------

def weyl_heisenberg_kraus(d: int, p: float) -> List[List[List[complex]]]:
    """Build the d^2 Kraus operators K_{a,b} = sqrt(w_{a,b}) X^a Z^b of N_{d, 1-p}."""
    omega = cmath.exp(2j * math.pi / d)
    w0 = 1.0 - p * (d * d - 1) / (d * d)
    w_err = p / (d * d)
    kraus = []
    for a in range(d):
        for b in range(d):
            scale = math.sqrt(w0 if (a == 0 and b == 0) else w_err)
            mat = [[0j] * d for _ in range(d)]
            for j in range(d):
                # X^a Z^b |j> = omega^{b j} |j + a mod d>
                mat[(j + a) % d][j] = scale * (omega ** (b * j))
            kraus.append(mat)
    return kraus


def hermitian_eigenvalues_jacobi(H: List[List[complex]], max_sweeps: int = 80) -> List[float]:
    """Real eigenvalues of a small Hermitian matrix via exact complex Jacobi rotations."""
    n = len(H)
    A = [row[:] for row in H]
    for _ in range(max_sweeps):
        max_off = 0.0
        for p in range(n):
            for q in range(p + 1, n):
                val = abs(A[p][q])
                if val > max_off:
                    max_off = val
        if max_off < 1e-14:
            break
        for p in range(n):
            for q in range(p + 1, n):
                apq = A[p][q]
                mag = abs(apq)
                if mag < 1e-15:
                    continue
                phase = apq / mag  # |phase| = 1, apq = mag * phase
                app = A[p][p].real
                aqq = A[q][q].real
                tau = (aqq - app) / (2.0 * mag)
                t = (1.0 / (tau + math.sqrt(1.0 + tau * tau))) if tau >= 0.0 else (-1.0 / (-tau + math.sqrt(1.0 + tau * tau)))
                c = 1.0 / math.sqrt(1.0 + t * t)
                s = t * c
                # Unitary rotation on (p, q) eliminating A[p][q]:
                # U = [[c, -s * phase], [s * conj(phase), c]] -> U^dagger A U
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
                A[p][q] = 0j
                A[q][p] = 0j
    return sorted([A[i][i].real for i in range(n)], reverse=True)


def verify_kraus_and_complementary_entropy(d: int, r: int, p: float) -> Tuple[float, float]:
    """Directly verify CPTP trace preservation and exact I_c(sigma_r) via Kraus matrices."""
    kraus = weyl_heisenberg_kraus(d, p)
    # 1. Check sum K^dagger K = I_d
    tp = [[0j] * d for _ in range(d)]
    for K in kraus:
        for i in range(d):
            for j in range(d):
                tp[i][j] += sum(K[m][i].conjugate() * K[m][j] for m in range(d))
    tp_err = max(abs(tp[i][j] - (1.0 if i == j else 0.0)) for i in range(d) for j in range(d))

    # 2. Construct sigma_r = diag(1/r, ..., 1/r, 0, ..., 0)
    # Output rho_out = sum K sigma_r K^dagger
    rho_out = [[0j] * d for _ in range(d)]
    for K in kraus:
        for i in range(d):
            for j in range(d):
                rho_out[i][j] += sum(K[i][m] * (1.0 / r) * K[j][m].conjugate() for m in range(r))
    eigs_out = hermitian_eigenvalues_jacobi(rho_out)
    s_out = sum(eta(max(0.0, ev)) for ev in eigs_out)

    # 3. Complementary output G_{ab} = Tr(K_a sigma_r K_b^dagger) (size d^2 x d^2)
    m_k = len(kraus)
    # Precompute K_a[:, :r] flattened
    vecs = []
    inv_sqrt_r = 1.0 / math.sqrt(r)
    for K in kraus:
        v = [K[i][m] * inv_sqrt_r for i in range(d) for m in range(r)]
        vecs.append(v)
    G = [[0j] * m_k for _ in range(m_k)]
    for a in range(m_k):
        va = vecs[a]
        for b in range(a, m_k):
            vb = vecs[b]
            val = sum(va[idx] * vb[idx].conjugate() for idx in range(d * r))
            G[a][b] = val
            G[b][a] = val.conjugate()
    eigs_env = hermitian_eigenvalues_jacobi(G)
    s_env = sum(eta(max(0.0, ev)) for ev in eigs_env)
    ic_direct = s_out - s_env
    ic_formula = rank_r_coherent_info(d, r, p)
    return tp_err, abs(ic_direct - ic_formula)


def check_candidate_json(path: str) -> Dict[str, Any]:
    """Check a candidate capacity table or threshold claim against proved lower/upper bounds."""
    with open(path, "r", encoding="utf-8") as f:
        data = json.load(f)
    tol=1e-9
    seen={}
    if not data.get('points') and not data.get('thresholds'):
        return dict(valid=False,errors=['empty'])
    errors = []
    # Optional points check: list of {d, p, Q}
    for idx, pt in enumerate(data.get("points", [])):
        d = int(pt["d"])
        p = float(pt["p"])
        q_val = float(pt["Q"])
        if type(pt["d"]) is not int or d < 3 or not math.isfinite(q_val) or not 0 <= p <= 1:
            errors.append(f"point {idx}: invalid (d={d}, p={p})")
            continue
        p_ad = d / (2.0 * (d + 1))
        lb = max(0.0, hashing_rate(d, p), rank_r_coherent_info(d, 2, p))
        ub = min(nocloning_bound(d, p), kfg22_flagged_bound(d, p))
        if p >= p_ad and abs(q_val) > tol:
            errors.append(f"point {idx} (d={d}, p={p}): must vanish in antidegradable region p >= {p_ad:.6f}")
        if q_val < lb - tol:
            errors.append(f"point {idx} (d={d}, p={p}): Q={q_val:.8f} < proved lower bound {lb:.8f}")
        if q_val > ub + tol:
            errors.append(f"point {idx} (d={d}, p={p}): Q={q_val:.8f} > proved upper bound {ub:.8f}")
        # Conservative inner checks. Full theorem boundaries still require human review.
        q=p*(1-1/d**2)
        edge={3:.05152,4:.05174,5:.04768132,8:.04123829,10:.03750534,100:.00771899}.get(d,0.)
        if q<=edge and abs(q_val-hashing_rate(d,p))>tol:
            errors.append(f"point {idx}: low-noise hashing equality")
        for x,y in seen.setdefault(d,[]):
            if (p>=x and q_val>y+tol) or (p<=x and q_val<y-tol):
                errors.append(f"point {idx}: inconsistent or nonmonotone table")
        seen[d].append((p,q_val))

    # Optional thresholds check: list of {d, p_c}
    for idx, th in enumerate(data.get("thresholds", [])):
        d = int(th["d"])
        pc = float(th["p_c"])
        if type(th['d']) is not int or d<3 or not 0<=pc<=1:
            errors.append("invalid threshold")
            continue
        p_ad = d / (2.0 * (d + 1))
        p2 = bisect_root(lambda x: rank_r_coherent_info(d, 2, x), 0.1, p_ad)
        p_pir = max(0.0, 0.5 - 3.0 / d)
        lb_th = max(p2, p_pir)
        if d == 3:
            lb_th = max(lb_th, 0.31500)  # Pirinen, reported qutrit comparison
        if pc < lb_th - tol or pc > p_ad + tol:
            errors.append(f"threshold {idx} (d={d}): p_c={pc:.8f} outside [{lb_th:.8f}, {p_ad:.8f}]")

    return {"valid": len(errors) == 0, "errors": errors}


def main() -> int:
    parser = argparse.ArgumentParser(description="Calibration & verification suite for qudit depolarizing quantum capacity.")
    parser.add_argument("--check-json", type=str, default=None, help="Verify a JSON candidate table/threshold.")
    args = parser.parse_args()

    if args.check_json:
        out = check_candidate_json(args.check_json)
        print(json.dumps(out, indent=2))
        return 0 if out.get("valid") else 1

    t0 = time.perf_counter()
    print("=== Calibration Suite: Quantum Capacity of Higher-Dimensional Depolarizing Channels (d >= 3) ===")

    # 1. Direct Kraus & complementary-channel verification for d = 3, 4, 5
    print("[1] Direct Weyl-Heisenberg Kraus CPTP & complementary-channel coherent information check:")
    max_tp_err = 0.0
    max_ic_err = 0.0
    for d, r, p in [(3, 3, 0.20), (3, 2, 0.2910672), (4, 4, 0.25), (4, 2, 0.32), (5, 2, 0.35)]:
        tp_err, ic_err = verify_kraus_and_complementary_entropy(d, r, p)
        max_tp_err = max(max_tp_err, tp_err)
        max_ic_err = max(max_ic_err, ic_err)
        assert tp_err < 1e-13 and ic_err < 1e-12, f"Mismatch at d={d}, r={r}, p={p}: {tp_err}, {ic_err}"
    print(f"    Tested (d, r, p) across d in {{3, 4, 5}}: max CPTP trace error = {max_tp_err:.3e}, max |I_c(direct) - I_c(formula)| = {max_ic_err:.3e}")

    # 2. Exact Ganesan (Oct 2026) verification for d = 3 (30-digit Decimal + float64) and across 3 <= d <= 64
    p_h3 = bisect_root(lambda x: hashing_rate(3, x), 0.1, 0.375)
    p_23 = bisect_root(lambda x: rank_r_coherent_info(3, 2, x), 0.1, 0.375)
    # High-precision 35-digit Decimal verification of Ganesan's 17-digit interval enclosure
    with decimal.localcontext() as ctx:
        ctx.prec = 35
        ln2 = decimal.Decimal(2).ln()
        def eta_dec(x: decimal.Decimal) -> decimal.Decimal:
            return decimal.Decimal(0) if x <= 0 else -x * x.ln() / ln2
        def ic2_d3_dec(p_val: decimal.Decimal) -> decimal.Decimal:
            one = decimal.Decimal(1)
            return (
                2 * eta_dec((one - p_val) / 2 + p_val / 3)
                + eta_dec(p_val / 3)
                - eta_dec(one - p_val + p_val / 6)
                - 5 * eta_dec(p_val / 6)
            )
        lo_d = decimal.Decimal("0.29106723603359969")
        hi_d = decimal.Decimal("0.29106723603359988")
        assert ic2_d3_dec(lo_d) > 0 and ic2_d3_dec(hi_d) < 0, "Decimal bracket failed for p_2(3)"
        # Bisect to 25 digits
        a_d, b_d = lo_d, hi_d
        for _ in range(40):
            m_d = (a_d + b_d) / 2
            if ic2_d3_dec(m_d) > 0:
                a_d = m_d
            else:
                b_d = m_d
        p_23_dec_str = f"{(a_d + b_d) / 2:.17f}"
    assert abs(p_23 - 0.2910672360335998) < 1e-13
    ic_sig2_at_ref = rank_r_coherent_info(3, 2, 0.2910672)
    ic_mm_at_ref = hashing_rate(3, 0.2910672)
    assert ic_sig2_at_ref > 9.24e-8 and ic_mm_at_ref < -0.016035
    print(f"[2] Ganesan (Oct 2026, doi:10.5281/zenodo.23492159) rank-2 subspace advantage (strictly d >= 3):")
    print(f"    d = 3 hashing zero: p_h(3) = {p_h3:.10f},  rank-2 zero: p_2(3) = {p_23_dec_str} (35-digit Decimal verified in [0.29106723603359969, 0.29106723603359988], gain = {p_23 - p_h3:+.10f})")
    print(f"    At p = 0.2910672: I_c(sigma_2) = {ic_sig2_at_ref:.6e} bits > 0 vs I_c(I_3/3) = {ic_mm_at_ref:.7f} bits < 0")
    min_gain = float("inf")
    for d in range(3, 65):
        p_ad = d / (2.0 * (d + 1))
        ph = bisect_root(lambda x: hashing_rate(d, x), 0.05, p_ad)
        p2 = bisect_root(lambda x: rank_r_coherent_info(d, 2, x), 0.05, p_ad)
        assert p2 > ph, f"Failed p_2(d) > p_h(d) at d={d}"
        min_gain = min(min_gain, p2 - ph)
    # Check d = 2 coincidence
    ph2 = bisect_root(lambda x: hashing_rate(2, x), 0.05, 1.0 / 3.0)
    p22 = bisect_root(lambda x: rank_r_coherent_info(2, 2, x), 0.05, 1.0 / 3.0)
    assert abs(ph2 - p22) < 1e-14
    print(f"    Verified p_2(d) > p_h(d) for ALL 3 <= d <= 64 (min gain = {min_gain:.6e}); at d = 2, p_2(2) - p_h(2) = {p22 - ph2:.1e}.")

    # 3. KFG22 flagged-extension vs no-cloning upper bounds & benchmark gap table
    print("[3] Benchmark lower/upper bounds (hashing, rank-2, KFG22 flagged extension, no-cloning):")
    for d, p in [(3, 0.10), (3, 0.20), (3, 0.28), (4, 0.15), (4, 0.25), (4, 0.30), (5, 0.20), (10, 0.25)]:
        h = max(0.0, hashing_rate(d, p))
        r2 = max(0.0, rank_r_coherent_info(d, 2, p))
        nc = nocloning_bound(d, p)
        kf = kfg22_flagged_bound(d, p)
        lb = max(h, r2)
        ub = min(nc, kf)
        assert lb <= ub + 1e-12, f"Bound inversion at d={d}, p={p}: {lb} > {ub}"
        print(
            f"    d={d:2d}, p={p:.2f} (lam={1-p:.2f}): "
            f"hash={h:.6f}, rank2={r2:.6f} | KFG22={kf:.6f}, NC={nc:.6f} | gap={ub-lb:.6f}"
        )

    # 4. EMC23 Theorem 1 & Corollary 1 large-d asymptotic analysis (normalized vs absolute gap)
    print("[4] EMC23 large-d scaling at fixed replacement noise p = 0.20 (1 - 2p = 0.60, h_2(0.20) = 0.721928):")
    p_fix = 0.20
    h2_p = h2(p_fix)
    for d in (3, 10, 100, 1000, 100000):
        h = hashing_rate(d, p_fix)
        nc = nocloning_bound(d, p_fix)
        norm_h = h / math.log2(d)
        norm_nc = nc / math.log2(d)
        abs_gap = nc - h
        print(
            f"    d={d:6d}: Q_hash/log2(d)={norm_h:.6f}, Q_nc/log2(d)={norm_nc:.6f}, "
            f"norm_gap={norm_nc - norm_h:.6f}, ABSOLUTE gap (qubits) = {abs_gap:.6f} (-> h_2(p)={h2_p:.6f})"
        )

    # 5. Unified December 2026 regime summary (replacement probability p = 1 - lambda)
    print("[5] Unified December 2026 threshold & exact-capacity summary (p = 1 - lambda):")
    p_corr_3 = 0.051524139572 * 9.0 / 8.0
    p_corr_4 = 0.051744696258 * 16.0 / 15.0
    print(f"    d = 3: approximate low-noise endpoint ~ {p_corr_3:.9f} (Correia 2026 / Mao-Fang 2026);")
    print(f"           positivity frontier: p_h={p_h3:.7f} < p_2={p_23:.7f} < BBL26(14-qutrit)~0.2914077 < Pirinen reported witness 0.31500 < p_ad={3/8:.5f}")
    p_h4 = bisect_root(lambda x: hashing_rate(4, x), 0.1, 0.4)
    p_24 = bisect_root(lambda x: rank_r_coherent_info(4, 2, x), 0.1, 0.4)
    print(f"    d = 4: approximate low-noise endpoint ~ {p_corr_4:.9f} (Correia 2026 / Mao-Fang 2026);")
    print(f"           positivity frontier: p_h={p_h4:.7f} < p_2={p_24:.7f} < p_ad={4/10:.5f}")
    for d in (10, 100):
        p_ad = d / (2.0 * (d + 1))
        p_h = bisect_root(lambda x: hashing_rate(d, x), 0.05, p_ad)
        p_2 = bisect_root(lambda x: rank_r_coherent_info(d, 2, x), 0.05, p_ad)
        p_pir = 0.5 - 3.0 / d
        print(f"    d ={d:3d}: p_h={p_h:.6f}, p_2={p_2:.6f}, Pirinen 1/2-3/d={p_pir:.6f} < p_ad={p_ad:.6f} (remaining window {p_ad - max(p_2, p_pir):.6f})")

    # 6. Negative controls
    assert hashing_rate(3, 0.10) > nocloning_bound(3, 0.375)
    # Test invalid claim Q(N_{3, 1-0.2910672}) = 0 violates Ganesan's positive witness
    assert rank_r_coherent_info(3, 2, 0.2910672) > 0.0
    print("[6] Negative controls: claiming Q = 0 at (d=3, p=0.2910672) contradicts I_c(sigma_2) = +9.24e-8 > 0 (REJECTED).")

    dt = time.perf_counter() - t0
    print(f"ALL CHECKS PASSED in {dt:.4f} s.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
