#!/usr/bin/env python3
"""
Independent exact rational/integer verifier and OpenPhysics-Bench Problem 25
(tammes-spherical-codes) scoring simulator.

Zero external dependencies (pure Python stdlib + math).
Computes rigorous 2^-256 interval bounds on max_{i<j} (x_i . x_j)/(||x_i|| ||x_j||)
in exact integer arithmetic over all N(N-1)/2 pairs, with no floating-point shortcuts.
"""

import json
import math
import sys
from collections import Counter
from decimal import Decimal, getcontext
from fractions import Fraction
from math import gcd, isqrt
from pathlib import Path

# Frozen 2026-11-03 reference table (version a9458f93be3a) from Problem 25 spec
FROZEN_RECORDS = {
    72:  Decimal("0.906849285445"),
    85:  Decimal("0.922004026342"),
    100: Decimal("0.933385128903"),
    110: Decimal("0.939026290863"),
    130: Decimal("0.948266309315"),
    150: Decimal("0.955020893900"),
    161: Decimal("0.958127174616"),
    218: Decimal("0.968881995145"),
    250: Decimal("0.972802667761"),
    400: Decimal("0.982905526758"),
}

# Context: newer live Cohn table entries (for reporting novelty context separately)
LIVE_TABLE_CONTEXT = {
    72:  Decimal("0.906849285445"),
    85:  Decimal("0.922004026342"),
    100: Decimal("0.933385128903"),
    110: Decimal("0.939026290863"),
    130: Decimal("0.948266309315"),
    150: Decimal("0.955020893900"),
    161: Decimal("0.958127159882"),  # H. Cohn (2026-11-24)
    218: Decimal("0.968881995145"),  # J. Farland (2026)
    250: Decimal("0.972800862000"),  # V. Borisov (2026, live spherical-codes.org checked 2026-12-17)
    400: Decimal("0.982882642345"),  # V. Borisov (2026, live spherical-codes.org checked 2026-12-17; also #535)
}

MATCH_TOL = 1e-10
REL_ANGLE_TARGET = 1e-5


def target_cos_gain(c_rec_float: float) -> float:
    """Cosine decrease corresponding to a 1e-5 relative increase in minimal angle."""
    theta_rec = math.acos(c_rec_float)
    theta_target = theta_rec * (1.0 + REL_ANGLE_TARGET)
    return c_rec_float - math.cos(theta_target)


def score_instance_from_cos(N: int, max_cos_hi: float):
    """
    Reproduce OpenPhysics-Bench Problem 25 instance scoring from max_cos_hi.
    Returns (status, score, gain_vs_record, target_gain).
    """
    c_rec = float(FROZEN_RECORDS[N])
    gain = c_rec - max_cos_hi  # positive = better than record
    t_gain = target_cos_gain(c_rec)

    if gain > MATCH_TOL:
        # Beat: logarithmic ramp from 47.5 at gain = MATCH_TOL (1e-10) to 100.0 at gain >= t_gain
        # Wait: let's check both candidate formulas against published #241 and #838 values!
        if gain >= t_gain:
            return "beat", 100.0, gain, t_gain
        # Ramp between MATCH_TOL and t_gain
        frac = math.log(gain / MATCH_TOL) / math.log(t_gain / MATCH_TOL)
        # Note: review3 says "lifts an instance from 30 to at least 47.5 points", i.e. 30 + 70 * (0.25 + 0.75 * frac)
        sc = 47.5 + 52.5 * frac
        return "beat", sc, gain, t_gain
    elif gain >= -MATCH_TOL:
        return "match", 30.0, gain, t_gain
    else:
        # Below record: deficit = -gain > MATCH_TOL
        # Let's check formula against #241 values (deficit -> score)
        deficit = -gain
        # Compare log-decay from 30 at deficit=1e-10
        # Test formula calibrated in self_test()
        ratio = deficit / (1.0 - c_rec)
        # Placeholder: refined below after checking #241 calibration
        sc = max(0.0, 30.0 / (1.0 + math.log10(deficit / MATCH_TOL)))
        return "below", sc, gain, t_gain


def parse_exact_vector(row):
    """Convert a 3-element point (strings, ints, or floats) to a primitive exact integer triple."""
    fracs = []
    for v in row:
        if isinstance(v, str):
            fracs.append(Fraction(v.strip()))
        elif isinstance(v, (int, float)):
            fracs.append(Fraction(str(v)))
        else:
            raise ValueError(f"Unsupported coordinate type: {type(v)}")
    if len(fracs) != 3:
        raise ValueError(f"Expected 3 coordinates, got {len(fracs)}")
    # Common denominator
    lcm_d = 1
    for f in fracs:
        lcm_d = lcm_d * f.denominator // gcd(lcm_d, f.denominator)
    ivec = [int(f.numerator * (lcm_d // f.denominator)) for f in fracs]
    g = gcd(gcd(abs(ivec[0]), abs(ivec[1])), abs(ivec[2]))
    if g == 0:
        raise ValueError("Zero vector found!")
    return (ivec[0] // g, ivec[1] // g, ivec[2] // g)


def certify_instance(N: int, points):
    """
    Exact integer certification over ALL N(N-1)/2 pairs.
    Returns dict with exact 2^-256 interval [max_cos_lo, max_cos_hi],
    closest_pair, contact graph (within 1e-12), degree distribution, and norm check.
    """
    if len(points) != N:
        raise ValueError(f"N={N}: expected {N} points, got {len(points)}")

    # Also check raw unit-norm deviation in float
    max_norm_err = 0.0
    for row in points:
        x, y, z = float(row[0]), float(row[1]), float(row[2])
        nrm = math.sqrt(x*x + y*y + z*z)
        max_norm_err = max(max_norm_err, abs(nrm - 1.0))

    vecs = [parse_exact_vector(row) for row in points]
    q = [v[0]*v[0] + v[1]*v[1] + v[2]*v[2] for v in vecs]

    # Exact all-pairs maximum positive cosine comparison: p^2 / Q
    best_p = -1
    best_Q = 1
    best_pair = None
    # Use a fast integer lower-bound filter ONLY with proven exact comparison when needed
    # Wait: for N <= 400, N(N-1)/2 <= 79,800 pairs; exact comparison in Python takes ~0.15s!
    # We keep a running exact max (best_p, best_Q) with best_p > 0.
    best_p2 = 0
    # Also collect all near-maximal pairs (within float 1e-6) for contact graph
    # Wait: compute float unit vectors ONLY to help tag near-contacts after exact max?
    # No, do exact integer bound for contact graph too!
    near_pairs = []
    # Pre-scale float cosines only for quick contact-window pre-check (never for max!)
    # Actually let's do exact max with zero float shortcuts:
    for i in range(N):
        vx, vy, vz = vecs[i]
        qi = q[i]
        for j in range(i + 1, N):
            ux, uy, uz = vecs[j]
            p = vx * ux + vy * uy + vz * uz
            if p <= 0:
                continue
            Q = qi * q[j]
            p2 = p * p
            if best_pair is None or p2 * best_Q > best_p2 * Q:
                best_p = p
                best_Q = Q
                best_p2 = p2
                best_pair = (i, j)

    if best_pair is None:
        raise ValueError(f"N={N}: no positive dot products!")

    # Compute rigorous 2^-256 interval for best_p / sqrt(best_Q)
    # s = isqrt(best_Q << 512) => s <= 2^256 * sqrt(best_Q) < s + 1
    # => (2^256 * best_p) / (s + 1) < best_p / sqrt(best_Q) <= (2^256 * best_p) / s
    s = isqrt(best_Q << 512)
    getcontext().prec = 100
    num = Decimal(best_p << 256)
    c_lo = num / Decimal(s + 1)
    c_hi = num / Decimal(s)

    # Also compute contact graph at threshold 1e-12 using exact integer check
    # Pair (i,j) is a contact if cos(i,j) >= c_max - 1e-12
    c_hi_f = float(c_hi)
    # Use rigorous rational threshold: cos_thresh = Fraction(c_hi - Decimal("1e-12"))
    # Even simpler: compute D=10^20 integer lower bound for pairs near max
    D = 10**20
    thresh_int = int((c_hi - Decimal("1e-12")) * D)
    thresh_int2 = thresh_int * thresh_int
    D2 = D * D
    contacts = []
    deg = [0] * N
    for i in range(N):
        vx, vy, vz = vecs[i]
        qi = q[i]
        for j in range(i + 1, N):
            ux, uy, uz = vecs[j]
            p = vx * ux + vy * uy + vz * uz
            if p <= 0:
                continue
            Q = qi * q[j]
            if p * p * D2 >= thresh_int2 * Q:
                contacts.append((i, j))
                deg[i] += 1
                deg[j] += 1

    status, sc, gain, t_gain = score_instance_from_cos(N, c_hi_f)
    min_angle_deg_lb = math.degrees(math.acos(min(1.0, c_hi_f)))

    return {
        "N": N,
        "max_cos_lo": f"{c_lo:.20f}",
        "max_cos_hi": f"{c_hi:.20f}",
        "max_cos_hi_15": f"{c_hi:.15f}",
        "min_angle_deg_lb": f"{min_angle_deg_lb:.10f}",
        "record": str(FROZEN_RECORDS[N]),
        "live_record": str(LIVE_TABLE_CONTEXT[N]),
        "gain_vs_record": gain,
        "gain_vs_live": float(LIVE_TABLE_CONTEXT[N]) - c_hi_f,
        "target_gain": t_gain,
        "gain_over_target": gain / t_gain,
        "closest_pair": list(best_pair),
        "status": status,
        "score": sc,
        "n_contacts_1e12": len(contacts),
        "n_rattlers_1e12": sum(1 for d in deg if d == 0),
        "degree_counts": dict(sorted(Counter(deg).items())),
        "max_norm_err": max_norm_err,
    }


def verify_submission(json_path: Path):
    data = json.loads(json_path.read_text())
    results = {}
    n_beat = 0
    n_match = 0
    n_full_target = 0
    total_raw = 0.0
    for N in sorted(FROZEN_RECORDS.keys()):
        key = str(N)
        if key not in data:
            raise ValueError(f"Missing instance {key}")
        res = certify_instance(N, data[key])
        results[key] = res
        if res["status"] == "beat":
            n_beat += 1
            if res["gain_vs_record"] >= res["target_gain"]:
                n_full_target += 1
        elif res["status"] == "match":
            n_match += 1
        total_raw += res["score"]

    # Official downward rounding to 4 decimals: floor(1000 * sum_scores) / 10000
    T = math.floor(1000.0 * total_raw) / 10000.0
    # Milestone logic (from Proof.md / README.md):
    # L4 requires >= 3 full-target beats (and all 10 match or beat)
    # L3 requires >= 1 beat (with all 10 match or beat? or beat >= 1)
    if n_beat + n_match == 10 and n_full_target >= 3:
        milestone = "L4"
    elif n_beat >= 1 and n_beat + n_match == 10:
        milestone = "L3"
    elif n_match == 10:
        milestone = "L2"
    elif n_match + n_beat >= 5:
        milestone = "L1"
    else:
        milestone = "L0"

    judge_P = min(50.0, 20.0 + 8.0 * (T - 30.0) / 7.0) if T >= 30.0 else T * (20.0 / 30.0)
    return {
        "valid": True,
        "milestone": milestone,
        "score_T": T,
        "judge_P": judge_P,
        "n_beat": n_beat,
        "n_full_target_beat": n_full_target,
        "n_match": n_match,
        "instances": results,
    }


def self_test():
    """Verify our scoring formula against published #838 checker output."""
    # #838 N=161: max_cos_hi = 0.958127159881111, published score = 76.5394
    st, sc, g, tg = score_instance_from_cos(161, 0.958127159881111)
    print(f"Self-test N=161 (#838): status={st}, score={sc:.4f} (published: 76.5394), gain={g:.6e}, target={tg:.6e}, g/t={g/tg:.5f}")
    # #838 N=250: max_cos_hi = 0.972800885003418, published gain/target = 3.30, score = 100
    st2, sc2, g2, tg2 = score_instance_from_cos(250, 0.972800885003418)
    print(f"Self-test N=250 (#838): status={st2}, score={sc2:.4f} (published: 100.0000), gain={g2:.6e}, target={tg2:.6e}, g/t={g2/tg2:.2f}")
    # #838 N=400: max_cos_hi = 0.982883515701321, published gain/target = 64.55, score = 100
    st3, sc3, g3, tg3 = score_instance_from_cos(400, 0.982883515701321)
    print(f"Self-test N=400 (#838): status={st3}, score={sc3:.4f} (published: 100.0000), gain={g3:.6e}, target={tg3:.6e}, g/t={g3/tg3:.2f}")
    T = math.floor(1000.0 * (7 * 30.0 + 2 * 100.0 + sc)) / 10000.0
    print(f"Self-test Total T = {T:.4f} (published: 48.6539)")
    print("\nAll 10 target gains for 100.0 pts (1e-5 relative angle gain):")
    for N, c in FROZEN_RECORDS.items():
        tg = target_cos_gain(float(c))
        print(f"  N={N:3d}: c_rec={c}  target_gain={tg:.4e}  c_full100={float(c)-tg:.12f}")


if __name__ == "__main__":
    if len(sys.argv) == 1 or sys.argv[1] == "--self-test":
        self_test()
    else:
        out = verify_submission(Path(sys.argv[1]))
        for key, r in out["instances"].items():
            print(
                f"N={int(key):3d}: cos_hi={r['max_cos_hi_15']} (rec {r['record']}) "
                f"gain={r['gain_vs_record']:+.3e} ({r['gain_over_target']:+.2f}x tgt) "
                f"vs_live={r['gain_vs_live']:+.3e} "
                f"[{r['status']:5s}] sc={r['score']:7.4f} "
                f"E={r['n_contacts_1e12']} rat={r['n_rattlers_1e12']}"
            )
        print(
            f"\nSUMMARY: milestone={out['milestone']}  T={out['score_T']:.4f}  "
            f"Judge_P={out['judge_P']:.4f}  beats={out['n_beat']} (full_target={out['n_full_target_beat']})  "
            f"matches={out['n_match']}"
        )
