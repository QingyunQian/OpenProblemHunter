#!/usr/bin/env python3
"""Deterministic calibration & sanity-check suite for average-case #P-hardness of
approximating squared moduli |Z_R|^2 of random complex-temperature Ising partition
functions at omega = e^{i*pi/8} (BMS16 Conjecture 2; QIQCOP op_378472b2da3c533d).

Pure Python 3 standard library; deterministic; supports --check-json <file>.
"""

import argparse
import cmath
import itertools
import json
import math
import random
import sys
import time


def fwht_complex(vec):
    """Exact complex Fast Walsh-Hadamard Transform of a length-2^n list."""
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


def ising_z_direct(n: int, w_mat, v_vec, theta: float = math.pi / 8.0) -> complex:
    """Directly evaluate Z(omega) = sum_{z in {-1,+1}^n} omega^{sum_{i<j} w_{ij} z_i z_j + sum_k v_k z_k}."""
    omega = cmath.exp(1j * theta)
    total = 0j
    for mask in range(1 << n):
        z = [1 if ((mask >> k) & 1) == 0 else -1 for k in range(n)]
        exp_val = 0
        for i in range(n):
            exp_val += v_vec[i] * z[i]
            for j in range(i + 1, n):
                exp_val += w_mat[i][j] * z[i] * z[j]
        total += omega ** exp_val
    return total


def ising_z_iqp_form(n: int, w_mat, v_vec) -> complex:
    """Evaluate Z_R at omega = e^{i*pi/8} using BMS16 Appendix F IQP transformation:
    Z_R = omega^{sum w_{ij} + sum v_k} * sum_{x in {0,1}^n} i^{sum w_{ij} x_i x_j} e^{(i*pi/4) sum v'_k x_k},
    where v'_k = (-v_k - sum_{j != k} w_{jk}) mod 8.
    """
    omega = cmath.exp(1j * math.pi / 8.0)
    global_exp = sum(v_vec) + sum(w_mat[i][j] for i in range(n) for j in range(i + 1, n))
    v_prime = []
    for k in range(n):
        s_edges = sum(w_mat[min(j, k)][max(j, k)] for j in range(n) if j != k)
        v_prime.append((-v_vec[k] - s_edges) % 8)
    e4 = [1.0 + 0j, 1j, -1.0 + 0j, -1j]
    e8 = [cmath.exp(1j * math.pi * m / 4.0) for m in range(8)]
    acc = 0j
    for x in range(1 << n):
        ep = 0
        vp = 0
        for i in range(n):
            xi = (x >> i) & 1
            if xi:
                vp += v_prime[i]
                for j in range(i + 1, n):
                    if (x >> j) & 1:
                        ep += w_mat[i][j]
        acc += e4[ep & 3] * e8[vp & 7]
    return (omega ** global_exp) * acc


def exhaustive_ising_stats(n: int):
    """Exhaustively enumerate ALL 4^{C(n,2)} * 8^n reduced weight configurations (exact law of I_n)."""
    size = 1 << n
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    m2 = len(pairs)
    e4 = [1.0 + 0j, 1j, -1.0 + 0j, -1j]
    e8 = [cmath.exp(1j * math.pi * m / 4.0) for m in range(8)]

    total = 0
    sum2 = 0.0
    sum4 = 0.0
    ge_half = 0
    nonzero = 0

    for w_tuple in itertools.product(range(4), repeat=m2):
        ep = [0] * size
        for idx, (i, j) in enumerate(pairs):
            wij = w_tuple[idx]
            if wij:
                bi = 1 << i
                bj = 1 << j
                for x in range(size):
                    if (x & bi) and (x & bj):
                        ep[x] = (ep[x] + wij) & 3
        for v_mod4 in itertools.product(range(4), repeat=n):
            vec = [0j] * size
            for x in range(size):
                vp = 0
                for k in range(n):
                    if (x >> k) & 1:
                        vp += v_mod4[k]
                vec[x] = e4[ep[x]] * e8[vp & 7]
            # FWHT over all 2^n shifts v_k -> v_k + 4 y_k (mod 8) covers all 8^n vertex weights!
            zs = fwht_complex(vec)
            for Z in zs:
                z2 = Z.real * Z.real + Z.imag * Z.imag
                sum2 += z2
                sum4 += z2 * z2
                if z2 >= 0.5 * size - 1e-11:
                    ge_half += 1
                if z2 > 1e-11:
                    nonzero += 1
                total += 1

    return {
        "n": n,
        "total": total,
        "E_z2": sum2 / total,
        "E_z4": sum4 / total,
        "Pr_ge_half_2n": ge_half / total,
        "Pr_nonzero": nonzero / total,
    }


def monte_carlo_ising(n: int, num_draws: int, seed: int):
    """Deterministic seeded Monte Carlo over I_n, averaging analytically over all 2^n hiding shifts via FWHT."""
    rng = random.Random(seed)
    size = 1 << n
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    e4 = [1.0 + 0j, 1j, -1.0 + 0j, -1j]
    e8 = [cmath.exp(1j * math.pi * m / 4.0) for m in range(8)]

    total = 0
    sum2 = 0.0
    sum4 = 0.0
    ge_half = 0
    nonzero = 0
    for _ in range(num_draws):
        ep = [0] * size
        for i, j in pairs:
            wij = rng.randrange(8) & 3
            if wij:
                bi = 1 << i
                bj = 1 << j
                for x in range(size):
                    if (x & bi) and (x & bj):
                        ep[x] = (ep[x] + wij) & 3
        v_mod4 = [rng.randrange(4) for _ in range(n)]
        vec = [0j] * size
        for x in range(size):
            vp = 0
            for k in range(n):
                if (x >> k) & 1:
                    vp += v_mod4[k]
            vec[x] = e4[ep[x]] * e8[vp & 7]
        zs = fwht_complex(vec)
        for Z in zs:
            z2 = Z.real * Z.real + Z.imag * Z.imag
            sum2 += z2
            sum4 += z2 * z2
            if z2 >= 0.5 * size - 1e-11:
                ge_half += 1
            if z2 > 1e-11:
                nonzero += 1
            total += 1
    return {
        "n": n,
        "samples": total,
        "E_z2_scaled": (sum2 / total) / size,
        "E_z4_scaled": (sum4 / total) / (size * size),
        "Pr_ge_half_2n": ge_half / total,
        "Pr_nonzero": nonzero / total,
    }


def clifford_vs_nonclifford_check(n: int = 3):
    """Compare theta = pi/4 (Clifford / affine-type FP, Goldberg-Guo Theorem 3 & 5) vs theta = pi/8 (#P-hard).

    At theta = pi/4, every |Z(e^{i*pi/4})|^2 is either 0 or a power of 2.
    At theta = pi/8, |Z(e^{i*pi/8})|^2 takes irrational values in Z[sqrt(2)].
    """
    rng = random.Random(2026)
    clifford_non_pow2 = 0
    nonclifford_irrational = 0
    sample_irrational = None
    for _ in range(200):
        w = [[0] * n for _ in range(n)]
        for i in range(n):
            for j in range(i + 1, n):
                w[i][j] = rng.randrange(8)
        v = [rng.randrange(8) for _ in range(n)]
        z_cl = ising_z_direct(n, w, v, theta=math.pi / 4.0)
        z2_cl = z_cl.real * z_cl.real + z_cl.imag * z_cl.imag
        if z2_cl > 1e-9:
            k_int = int(round(z2_cl))
            if abs(z2_cl - k_int) > 1e-8 or (k_int & (k_int - 1)) != 0:
                clifford_non_pow2 += 1
        z_nc = ising_z_direct(n, w, v, theta=math.pi / 8.0)
        z2_nc = z_nc.real * z_nc.real + z_nc.imag * z_nc.imag
        if abs(z2_nc - round(z2_nc)) > 1e-6:
            nonclifford_irrational += 1
            if sample_irrational is None:
                sample_irrational = (w, v, z2_nc)
    return clifford_non_pow2, nonclifford_irrational, sample_irrational


def check_candidate_dict(data: dict):
    """Check candidate Ising |Z_R|^2 evaluations or (a, b) hardness-regime specifications."""
    errors = []
    mode = data.get("mode", "instances")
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
        if n < 1 or n > 12:
            errors.append(f"case[{idx}]: n={n} out of exact checker range [1, 12].")
            continue
        w = c["w"]
        v = c["v"]
        Z = ising_z_direct(n, w, v, theta=math.pi / 8.0)
        exact_z2 = Z.real * Z.real + Z.imag * Z.imag
        est = float(c["estimate"])
        if abs(est - exact_z2) <= a * exact_z2 + 1e-10:
            passed += 1
    frac = passed / len(cases)
    if frac + 1e-12 < b_req:
        errors.append(f"Pass fraction {frac:.6f} ({passed}/{len(cases)}) below required b={b_req:.6f} at a={a}.")
    return len(errors) == 0, errors


def run_suite() -> int:
    t0 = time.perf_counter()
    print("=" * 78)
    print("CALIBRATION SUITE: Average-Case Hardness of Random Ising Partition Functions")
    print("=" * 78)

    # 1. Exact spin-to-IQP equivalence, mod-4 edge-weight invariance & Parseval hiding identity
    print("\n[1] Exact spin-to-IQP transformation, mod-4 edge invariance & Parseval identity")
    rng = random.Random(42)
    max_iqp_err = 0.0
    max_parseval_err = 0.0
    for _ in range(25):
        n = 4
        w = [[0] * n for _ in range(n)]
        for i in range(n):
            for j in range(i + 1, n):
                w[i][j] = rng.randrange(8)
        v = [rng.randrange(8) for _ in range(n)]
        z_dir = ising_z_direct(n, w, v)
        z_iqp = ising_z_iqp_form(n, w, v)
        max_iqp_err = max(max_iqp_err, abs(z_dir - z_iqp))
        # Parseval check over all 16 hiding shifts v_k -> (v_k + 4 y_k) mod 8
        psum = 0.0
        for y in range(1 << n):
            vy = [(v[k] + 4 * ((y >> k) & 1)) % 8 for k in range(n)]
            zy = ising_z_direct(n, w, vy)
            psum += (zy.real * zy.real + zy.imag * zy.imag) / (4 ** n)
        max_parseval_err = max(max_parseval_err, abs(psum - 1.0))

    # Exact verification that w_{ij} in {0..7} vs {0..3} produces the exact same distribution at n=2
    sum2_full = 0.0
    sum4_full = 0.0
    cnt_full = 0
    for w01 in range(8):
        for v0 in range(8):
            for v1 in range(8):
                Z = ising_z_direct(2, [[0, w01], [0, 0]], [v0, v1])
                z2 = Z.real * Z.real + Z.imag * Z.imag
                sum2_full += z2
                sum4_full += z2 * z2
                cnt_full += 1
    e2_full = sum2_full / cnt_full
    e4_full = sum4_full / cnt_full
    print(f"  Spin-sum vs BMS16 IQP transform (25 random n=4 instances) max |diff| = {max_iqp_err:.3e}")
    print(f"  Parseval probability sum over 16 hiding shifts max |sum - 1|         = {max_parseval_err:.3e}")
    print(f"  Full n=2 {{0..7}}^3 check (512 inst): E[|Z|^2]={e2_full:.10f}, E[|Z|^4]={e4_full:.10f} (exact 4, 28)")
    assert max_iqp_err < 1e-12 and max_parseval_err < 1e-13
    assert abs(e2_full - 4.0) < 1e-12 and abs(e4_full - 28.0) < 1e-12

    # 2. Exhaustive enumeration over reduced weight space for n = 2, 3
    print("\n[2] Exact exhaustive moments & anticoncentration over I_n (n = 2, 3)")
    print(f"  {'n':>2} {'Reduced |I_n|':>13} {'E[|Z|^2]/2^n':>13} {'E[|Z|^4]/2^(2n)':>16} {'Exact 2-2^(-n)':>15} {'Pr[>=2^(n-1)]':>14} {'PZ LB':>8}")
    for n in [2, 3]:
        st = exhaustive_ising_stats(n)
        s2 = st["E_z2"] / (1 << n)
        s4 = st["E_z4"] / (1 << (2 * n))
        exact_s4 = 2.0 - 2.0 ** (-n)
        pz_exact = 0.25 / exact_s4  # strictly tighter than BMS16 uniform 1/12!
        print(f"  {n:2d} {st['total']:13d} {s2:13.10f} {s4:16.10f} {exact_s4:15.10f} {st['Pr_ge_half_2n']:14.6f} {pz_exact:8.5f}")
        assert abs(s2 - 1.0) < 1e-12
        assert abs(s4 - exact_s4) < 1e-12
        assert st["Pr_ge_half_2n"] >= pz_exact - 1e-12

    # 3. Deterministic seeded Monte Carlo calibration for n = 5, 7, 9
    print("\n[3] Seeded Monte Carlo calibration for n = 5, 7, 9 (exact hiding-shift FWHT averaging)")
    for n, draws, seed in [(5, 512, 205), (7, 256, 207), (9, 64, 209)]:
        mc = monte_carlo_ising(n, draws, seed)
        exact_s4 = 2.0 - 2.0 ** (-n)
        print(
            f"  n={n:2d} ({mc['samples']:6d} inst): E[|Z|^2]/2^n={mc['E_z2_scaled']:.6f}, "
            f"E[|Z|^4]/2^(2n)={mc['E_z4_scaled']:.6f} (theory {exact_s4:.6f}), "
            f"Pr[|Z|^2>=2^(n-1)]={mc['Pr_ge_half_2n']:.6f} (>= 1/8={0.125:.4f} > 1/12)"
        )
        assert abs(mc["E_z2_scaled"] - 1.0) < 1e-11
        assert mc["Pr_ge_half_2n"] > 0.125

    # 4. Clifford vs non-Clifford transition (Goldberg-Guo Theorems 3 & 5) & k-copy amplification
    print("\n[4] Clifford (theta=pi/4, FP) vs non-Clifford (theta=pi/8, #P-hard) & k-copy amplification")
    c_bad, nc_irr, sample_irr = clifford_vs_nonclifford_check(n=3)
    # Concrete n=2 irrational witness: w_01 = 1, v = (0, 0) -> Z = 2 e^{i pi/8} + 2 e^{-i pi/8} = 4 cos(pi/8) -> |Z|^2 = 8 + 4 sqrt(2)
    z_w = ising_z_direct(2, [[0, 1], [0, 0]], [0, 0], theta=math.pi / 8.0)
    z2_w = z_w.real * z_w.real + z_w.imag * z_w.imag
    exact_w = 8.0 + 4.0 * math.sqrt(2.0)
    # Disconnected k=2 union on 4 vertices: edges (0,1) and (2,3) with weight 1 -> |Z|^2 = (8 + 4 sqrt(2))^2
    w_k2 = [[0, 1, 0, 0], [0, 0, 0, 0], [0, 0, 0, 1], [0, 0, 0, 0]]
    z_k2 = ising_z_direct(4, w_k2, [0, 0, 0, 0], theta=math.pi / 8.0)
    z2_k2 = z_k2.real * z_k2.real + z_k2.imag * z_k2.imag
    print(f"  theta=pi/4 (200 random n=3): non-power-of-2 |Z|^2 count = {c_bad} (all affine-type FP)")
    print(f"  theta=pi/8 (200 random n=3): irrational |Z|^2 count     = {nc_irr}/200 (in Z[sqrt(2)])")
    print(f"  n=2 exact witness (w_01=1, v=0): |Z|^2 = {z2_w:.10f} (= 8 + 4*sqrt(2) = {exact_w:.10f}, err={abs(z2_w-exact_w):.2e})")
    print(f"  k=2 disconnected union (n=4):    |Z(G+G)|^2 = {z2_k2:.10f}, |Z(G)|^4 = {z2_w**2:.10f} (err={abs(z2_k2-z2_w**2):.2e})")
    assert c_bad == 0 and nc_irr > 100
    assert abs(z2_w - exact_w) < 1e-13 and abs(z2_k2 - z2_w ** 2) < 1e-12

    # BMS16 Theorem 7 constants (from uniform E[|Z|^4] <= 3*2^{2n} vs tighter exact E[|Z|^4] <= 2*2^{2n})
    eps_bms = (0.5 * (1.0 / 12.0)) / 8.0  # 1/192 -> (a=1/4, b=1/24)
    eps_tight = (0.5 * (1.0 / 8.0)) / 8.0  # 1/128 -> (a=1/4, b=1/16)
    print(f"  BMS16 Theorem 7 (E[|Z|^4]<=3*2^(2n)): eps_L1=1/{int(round(1/eps_bms))} => (a=1/4, b=1/24)")
    print(f"  Tighter exact moment (E[|Z|^4]<2*2^(2n)): eps_L1=1/{int(round(1/eps_tight))} => (a=1/4, b=1/16)")

    # 5. Positive and negative controls
    print("\n[5] Positive and negative candidate controls")
    ok_reg_pos, _ = check_candidate_dict({"mode": "regime", "a": 0.25, "b": 1.0 / 24.0})
    ok_reg_neg, errs_reg = check_candidate_dict({"mode": "regime", "a": 1.0, "b": 0.5})
    ok_inst_pos, _ = check_candidate_dict({
        "a": 0.25, "b": 1.0,
        "cases": [{"n": 2, "w": [[0, 1], [0, 0]], "v": [0, 0], "estimate": exact_w}],
    })
    ok_inst_neg, errs_inst = check_candidate_dict({
        "a": 0.25, "b": 1.0,
        "cases": [{"n": 2, "w": [[0, 1], [0, 0]], "v": [0, 0], "estimate": 0.0}],
    })
    print(f"  Regime control (a=1/4, b=1/24) accepted: {ok_reg_pos}; (a=1.0) rejected: {not ok_reg_neg} ({errs_reg[0]})")
    print(f"  Instance control exact accepted: {ok_inst_pos}; trivial-zero rejected: {not ok_inst_neg} ({errs_inst[0]})")
    assert ok_reg_pos and not ok_reg_neg and ok_inst_pos and not ok_inst_neg

    dt = time.perf_counter() - t0
    print(f"\nALL CHECKS PASSED in {dt:.4f} s.")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Calibration & candidate checker for random Ising partition function hardness.")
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
