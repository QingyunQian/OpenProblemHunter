#!/usr/bin/env python3
"""Deterministic calibration & sanity-check suite for average-case #P-hardness of
approximating squared normalized gaps ngap(f)^2 of uniformly random degree-3
Boolean polynomials over F_2 (BMS16 Conjecture 3; QIQCOP op_406a00f7c5a9398c).

Pure Python 3 standard library; deterministic; supports --check-json <file>.
"""

import argparse
import json
import math
import random
import sys
import time


def fwht(vec):
    """Exact integer Fast Walsh-Hadamard Transform of a length-2^n list."""
    a = list(vec)
    n = len(a)
    h = 1
    while h < n:
        step = h << 1
        for i in range(0, n, step):
            for j in range(i, i + h):
                u = a[j]
                v = a[j + h]
                a[j] = u + v
                a[j + h] = u - v
        h = step
    return a


def eval_poly_truth_table(n: int, cubic_terms, quad_terms, lin_terms):
    """Return f(x) in {0, 1} for all x in 0..2^n-1 (bit i = x_i)."""
    size = 1 << n
    vals = [0] * size
    for x in range(size):
        acc = 0
        for i in lin_terms:
            acc ^= (x >> i) & 1
        for i, j in quad_terms:
            acc ^= ((x >> i) & 1) & ((x >> j) & 1)
        for i, j, k in cubic_terms:
            acc ^= ((x >> i) & 1) & ((x >> j) & 1) & ((x >> k) & 1)
        vals[x] = acc
    return vals


def direct_ngap(n: int, cubic_terms, quad_terms, lin_terms) -> float:
    """Compute ngap(f) = 2^{-n} sum_{x in {0,1}^n} (-1)^{f(x)} directly."""
    tt = eval_poly_truth_table(n, cubic_terms, quad_terms, lin_terms)
    gap = sum(1 if v == 0 else -1 for v in tt)
    return gap / (1 << n)


def iqp_amplitude_direct(n: int, cubic_terms, quad_terms, lin_terms):
    """Direct state-vector simulation of C_f = H^{otimes n} D_f H^{otimes n} |0^n>."""
    size = 1 << n
    inv_sqrt = 1.0 / math.sqrt(size)
    # Apply H^{otimes n} |0^n> then D_f: state[x] = (-1)^{f(x)} / sqrt(2^n)
    tt = eval_poly_truth_table(n, cubic_terms, quad_terms, lin_terms)
    state = [inv_sqrt if v == 0 else -inv_sqrt for v in tt]
    # Apply final H^{otimes n}: Walsh-Hadamard transform / sqrt(2^n)
    amps = [val * inv_sqrt for val in fwht(state)]
    return amps


def exhaustive_ensemble_stats(n: int):
    """Exhaustively enumerate ALL 2^{C(n,3)+C(n,2)+n} polynomials in P_3(n) via FWHT."""
    size = 1 << n
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    triples = [(i, j, k) for i in range(n) for j in range(i + 1, n) for k in range(j + 1, n)]
    m2 = len(pairs)
    m3 = len(triples)
    pair_masks = [[((x >> i) & 1) & ((x >> j) & 1) for x in range(size)] for (i, j) in pairs]
    triple_masks = [[((x >> i) & 1) & ((x >> j) & 1) & ((x >> k) & 1) for x in range(size)] for (i, j, k) in triples]

    total = 0
    sum2 = 0.0
    sum4 = 0.0
    ge_half = 0
    nonzero = 0
    # Also track degree-<=2 sub-ensemble (mask < 2^m2)
    quad_non_pow2 = 0
    cubic_non_pow2 = 0

    for mask in range(1 << (m2 + m3)):
        vals = [0] * size
        for idx in range(m2):
            if (mask >> idx) & 1:
                pm = pair_masks[idx]
                for x in range(size):
                    vals[x] ^= pm[x]
        has_cubic = (mask >> m2) != 0
        for idx in range(m3):
            if (mask >> (m2 + idx)) & 1:
                tm = triple_masks[idx]
                for x in range(size):
                    vals[x] ^= tm[x]
        signs = [1 if v == 0 else -1 for v in vals]
        gaps = fwht(signs)
        for g in gaps:
            ag = abs(g)
            ng2 = (g / size) ** 2
            sum2 += ng2
            sum4 += ng2 * ng2
            if ng2 >= 0.5 / size - 1e-15:
                ge_half += 1
            if g != 0:
                nonzero += 1
                is_pow2 = (ag & (ag - 1)) == 0
                if not is_pow2:
                    if has_cubic:
                        cubic_non_pow2 += 1
                    else:
                        quad_non_pow2 += 1
            total += 1

    return {
        "n": n,
        "total": total,
        "E_ngap2": sum2 / total,
        "E_ngap4": sum4 / total,
        "Pr_ge_half_2n": ge_half / total,
        "Pr_nonzero": nonzero / total,
        "quad_non_pow2": quad_non_pow2,
        "cubic_non_pow2": cubic_non_pow2,
    }


def monte_carlo_ensemble(n: int, num_cubic_quad: int, seed: int):
    """Deterministic seeded Monte Carlo over P_3(n), averaging analytically over all 2^n linear parts via FWHT."""
    rng = random.Random(seed)
    size = 1 << n
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    triples = [(i, j, k) for i in range(n) for j in range(i + 1, n) for k in range(j + 1, n)]
    total = 0
    sum2 = 0.0
    sum4 = 0.0
    ge_half = 0
    nonzero = 0
    for _ in range(num_cubic_quad):
        q_terms = [p for p in pairs if rng.getrandbits(1)]
        c_terms = [t for t in triples if rng.getrandbits(1)]
        vals = [0] * size
        for i, j in q_terms:
            bi = 1 << i
            bj = 1 << j
            for x in range(size):
                if (x & bi) and (x & bj):
                    vals[x] ^= 1
        for i, j, k in c_terms:
            bi = 1 << i
            bj = 1 << j
            bk = 1 << k
            for x in range(size):
                if (x & bi) and (x & bj) and (x & bk):
                    vals[x] ^= 1
        gaps = fwht([1 if v == 0 else -1 for v in vals])
        for g in gaps:
            ng2 = (g / size) ** 2
            sum2 += ng2
            sum4 += ng2 * ng2
            if ng2 >= 0.5 / size - 1e-15:
                ge_half += 1
            if g != 0:
                nonzero += 1
            total += 1
    return {
        "n": n,
        "samples": total,
        "E_ngap2_scaled": (sum2 / total) * size,
        "E_ngap4_scaled": (sum4 / total) * (size * size),
        "Pr_ge_half_2n": ge_half / total,
        "Pr_nonzero": nonzero / total,
    }


def bms16_prop8_check(eps: float) -> bool:
    """Verify BMS16 Appendix D Proposition 8 worst-case bisection condition:
    (1 + eps)|gamma| < (1 - eps)|2 + gamma| for all gamma in [-eps, eps].
    """
    # Worst case is gamma = -eps: LHS = (1+eps)*eps, RHS = (1-eps)*(2-eps).
    # Difference RHS - LHS = 2 - 4*eps = 2*(1 - 2*eps) > 0 iff eps < 1/2.
    return (1.0 + eps) * eps < (1.0 - eps) * (2.0 - eps)


def direct_sum_amplification_k(a: float, target_eps: float = 0.49) -> int:
    """Smallest integer k >= 1 so that relative error a on X^k yields relative error <= target_eps on X."""
    if not (0.0 < a < 1.0):
        raise ValueError("a must lie in (0, 1)")
    k = 1
    while True:
        # [(1-a)^{1/k}, (1+a)^{1/k}] around 1: worst relative error max(1-(1-a)^{1/k}, (1+a)^{1/k}-1)
        rel = max(1.0 - (1.0 - a) ** (1.0 / k), (1.0 + a) ** (1.0 / k) - 1.0)
        if rel <= target_eps:
            return k
        k += 1


def check_candidate_dict(data: dict):
    """Check candidate polynomial evaluations or (a, b) hardness-regime specifications."""
    errors = []
    mode = data.get("mode", "polynomials")
    if mode == "regime":
        a = float(data["a"])
        b = float(data["b"])
        if not (0.0 < a < 1.0):
            errors.append(f"Invalid relative error a={a}: must satisfy 0 < a < 1 (for a >= 1, Q_tilde = 0 is trivial).")
        if not (0.0 < b <= 1.0):
            errors.append(f"Invalid instance fraction b={b}: must satisfy 0 < b <= 1.")
        return len(errors) == 0, errors

    cases = data.get("cases", [])
    if not isinstance(cases, list) or not cases:
        return False, ["JSON must contain non-empty 'cases' list or mode='regime' with (a, b)."]
    a = float(data.get("a", 0.25))
    if not (0.0 < a < 1.0):
        return False, [f"Invalid relative error a={a}: must satisfy 0 < a < 1."]
    b_req = float(data.get("b", 1.0 / 24.0))
    passed = 0
    for idx, c in enumerate(cases):
        n = int(c["n"])
        if n < 1 or n > 14:
            errors.append(f"case[{idx}]: n={n} out of exact checker range [1, 14].")
            continue
        exact_ng2 = direct_ngap(n, c.get("cubic", []), c.get("quad", []), c.get("linear", [])) ** 2
        est = float(c["estimate"])
        if abs(est - exact_ng2) <= a * exact_ng2 + 1e-12:
            passed += 1
    frac = passed / len(cases)
    if frac + 1e-12 < b_req:
        errors.append(f"Pass fraction {frac:.6f} ({passed}/{len(cases)}) below required b={b_req:.6f} at a={a}.")
    return len(errors) == 0, errors


def run_suite() -> int:
    t0 = time.perf_counter()
    print("=" * 78)
    print("CALIBRATION SUITE: Average-Case Hardness of Random Cubic Polynomial Gaps")
    print("=" * 78)

    # 1. Exact IQP amplitude identity & Parseval normalization
    print("\n[1] Exact IQP circuit correspondence & Parseval identity")
    test_f = (4, [(0, 1, 2), (0, 2, 3), (1, 2, 3)], [(0, 1), (1, 3)], [0, 2])
    n_t, c_t, q_t, l_t = test_f
    amps = iqp_amplitude_direct(n_t, c_t, q_t, l_t)
    ng0 = direct_ngap(n_t, c_t, q_t, l_t)
    max_shift_err = 0.0
    for y in range(1 << n_t):
        shifted_lin = set(l_t)
        for i in range(n_t):
            if (y >> i) & 1:
                if i in shifted_lin:
                    shifted_lin.remove(i)
                else:
                    shifted_lin.add(i)
        ng_y = direct_ngap(n_t, c_t, q_t, sorted(shifted_lin))
        max_shift_err = max(max_shift_err, abs(amps[y] - ng_y))
    parseval = sum(v * v for v in amps)
    print(f"  n=4 witness: <0^4|C_f|0^4> = {amps[0]:.6f}, ngap(f) = {ng0:.6f}, |diff| = {abs(amps[0]-ng0):.3e}")
    print(f"  All 16 Walsh shifts <y|C_f|0^4> == ngap(f + y.x) max |diff| = {max_shift_err:.3e}")
    print(f"  Parseval probability sum sum_y ngap(f + y.x)^2              = {parseval:.15f}")
    assert abs(amps[0] - ng0) < 1e-15 and max_shift_err < 1e-15 and abs(parseval - 1.0) < 1e-14

    # 2. Exact exhaustive enumeration over P_3(n) for n = 2, 3, 4
    print("\n[2] Exact exhaustive moments & anticoncentration over P_3(n) (n = 2, 3, 4)")
    print(f"  {'n':>2} {'|P_3(n)|':>9} {'E[ngap^2]*2^n':>14} {'E[ngap^4]*2^(2n)':>17} {'Exact 3-2^(1-n)':>16} {'Pr[>=2^(-n-1)]':>15} {'PZ LB':>8}")
    for n in [2, 3, 4]:
        st = exhaustive_ensemble_stats(n)
        s2 = st["E_ngap2"] * (1 << n)
        s4 = st["E_ngap4"] * (1 << (2 * n))
        exact_s4 = 3.0 - 2.0 ** (1 - n)
        pz_lb = 0.25 / exact_s4  # Paley-Zygmund at alpha=1/2
        print(f"  {n:2d} {st['total']:9d} {s2:14.10f} {s4:17.10f} {exact_s4:16.10f} {st['Pr_ge_half_2n']:15.6f} {pz_lb:8.5f}")
        assert abs(s2 - 1.0) < 1e-14
        assert abs(s4 - exact_s4) < 1e-14
        assert st["Pr_ge_half_2n"] >= pz_lb - 1e-12
        assert st["quad_non_pow2"] == 0, "Degree-<=2 gaps must be 0 or powers of 2!"
        if n >= 3:
            assert st["cubic_non_pow2"] > 0, "Degree-3 must break power-of-2 quadratic structure!"
    print("  Degree-<=2 vs degree-3 structural transition verified: 0 non-power-of-2 gaps for deg<=2 vs nonzero for deg=3.")
    # Concrete n=3 non-power-of-2 example: f(x) = x_0 x_1 x_2 -> gap = 6, ngap^2 = 9/16
    ng_x123 = direct_ngap(3, [(0, 1, 2)], [], [])
    print(f"  Minimal cubic witness f(x)=x_1 x_2 x_3 (n=3): gap={int(round(ng_x123*8))}, ngap^2={ng_x123**2:.6f} (= 9/16)")
    assert abs(ng_x123 ** 2 - 9.0 / 16.0) < 1e-15

    # 3. Deterministic seeded Monte Carlo calibration for n = 6, 8, 10
    print("\n[3] Seeded Monte Carlo calibration for n = 6, 8, 10 (exact linear-part FWHT averaging)")
    for n, draws, seed in [(6, 512, 106), (8, 256, 108), (10, 64, 110)]:
        mc = monte_carlo_ensemble(n, draws, seed)
        exact_s4 = 3.0 - 2.0 ** (1 - n)
        print(
            f"  n={n:2d} ({mc['samples']:6d} polys): E[ngap^2]*2^n={mc['E_ngap2_scaled']:.6f}, "
            f"E[ngap^4]*2^(2n)={mc['E_ngap4_scaled']:.6f} (theory {exact_s4:.6f}), "
            f"Pr[>=2^(-n-1)]={mc['Pr_ge_half_2n']:.6f} (>= 1/12={1/12:.5f})"
        )
        assert abs(mc["E_ngap2_scaled"] - 1.0) < 1e-12
        assert mc["Pr_ge_half_2n"] > 1.0 / 12.0

    # 4. BMS16 Theorem 6 / Corollary 10 / Proposition 8 constants & direct-sum amplification
    print("\n[4] BMS16 Theorem 6 / Proposition 8 constants, direct-sum amplification & a>=1 triviality")
    alpha = 0.5
    p_anti = ((1.0 - alpha) ** 2) / 3.0  # 1/12
    eps_l1 = alpha * p_anti / 8.0        # 1/192
    delta = p_anti / 2.0                 # 1/24
    a_bms = eps_l1 / (alpha * delta)     # 1/4
    b_bms = p_anti - delta               # 1/24
    print(f"  BMS16 Corollary 10 -> Theorem 6: alpha={alpha}, p=1/12, eps_L1=1/{int(round(1/eps_l1))}, "
          f"delta=1/{int(round(1/delta))} => (a, b) = (1/{int(round(1/a_bms))}, 1/{int(round(1/b_bms))})")
    assert abs(eps_l1 - 1.0 / 192.0) < 1e-15 and abs(a_bms - 0.25) < 1e-15 and abs(b_bms - 1.0 / 24.0) < 1e-15

    assert bms16_prop8_check(0.4999) and not bms16_prop8_check(0.5)
    print(f"  BMS16 Proposition 8 bisection threshold: eps=0.4999 valid={bms16_prop8_check(0.4999)}, eps=0.5000 valid={bms16_prop8_check(0.5)}")

    # Verify k-fold direct sum F(x^(1),...,x^(k)) = sum_r f(x^(r)) preserves degree <= 3 and gives ngap(F)^2 = (ngap(f)^2)^k
    # Exact check for k=2 on f(x)=x_0 x_1 x_2 (n=3 -> 2n=6 variables)
    ng_k2 = direct_ngap(6, [(0, 1, 2), (3, 4, 5)], [], [])
    err_k2 = abs(ng_k2 ** 2 - (ng_x123 ** 2) ** 2)
    k_amp_09 = direct_sum_amplification_k(0.9, target_eps=0.49)
    print(f"  Direct-sum amplification (k=2 on n=3 -> n=6): |ngap(f+f)^2 - ngap(f)^4| = {err_k2:.3e}; a=0.9 -> k={k_amp_09} copies suffice for <1/2")
    assert err_k2 < 1e-15

    # Triviality control at a = 1: Q_tilde = 0 succeeds on 100% of all 16,384 n=4 polynomials
    # Whereas at a = 0.99, Q_tilde = 0 succeeds ONLY on ngap(f)=0 (fraction 1 - Pr_nonzero)
    st4 = exhaustive_ensemble_stats(4)
    zero_frac_a1 = 1.0
    zero_frac_a099 = 1.0 - st4["Pr_nonzero"]
    print(f"  Trivial estimator Q_tilde=0 on n=4: pass fraction at a=1.0 is {zero_frac_a1:.4f}, at a=0.99 is {zero_frac_a099:.4f} (fails whenever ngap!=0)")

    # 5. Positive and negative controls via --check-json logic
    print("\n[5] Positive and negative candidate controls")
    ok_reg_pos, _ = check_candidate_dict({"mode": "regime", "a": 0.25, "b": 1.0 / 24.0})
    ok_reg_neg, errs_reg = check_candidate_dict({"mode": "regime", "a": 1.0, "b": 0.5})
    ok_case_pos, _ = check_candidate_dict({
        "a": 0.25, "b": 1.0,
        "cases": [{"n": 3, "cubic": [[0, 1, 2]], "quad": [], "linear": [], "estimate": 0.5625}],
    })
    ok_case_neg, errs_case = check_candidate_dict({
        "a": 0.25, "b": 1.0,
        "cases": [{"n": 3, "cubic": [[0, 1, 2]], "quad": [], "linear": [], "estimate": 0.0}],
    })
    print(f"  Regime control (a=1/4, b=1/24) accepted: {ok_reg_pos}; (a=1.0) rejected: {not ok_reg_neg} ({errs_reg[0]})")
    print(f"  Case control exact accepted: {ok_case_pos}; trivial-zero rejected: {not ok_case_neg} ({errs_case[0]})")
    assert ok_reg_pos and not ok_reg_neg and ok_case_pos and not ok_case_neg

    dt = time.perf_counter() - t0
    print(f"\nALL CHECKS PASSED in {dt:.4f} s.")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Calibration & candidate checker for random cubic polynomial gap hardness.")
    parser.add_argument("--check-json", type=str, default=None, help="Path to JSON candidate file.")
    args = parser.parse_args()
    if args.check_json is None:
        return run_suite()
    with open(args.check_json, "r", encoding="utf-8") as fh:
        payload = json.load(fh)
    ok, errs = check_candidate_dict(payload)
    if ok:
        print("CANDIDATE CHECK PASSED.")
        return 0
    print("CANDIDATE CHECK FAILED:")
    for e in errs:
        print(f"  - {e}")
    return 1


if __name__ == "__main__":
    sys.exit(main())
