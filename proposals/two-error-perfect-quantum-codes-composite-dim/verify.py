#!/usr/bin/env python3
"""Deterministic verification and calibration suite for QIQCOP op_644f1aced78f36c9:
Two-error-correcting perfect quantum codes over composite local dimensions.

Pure Python 3 standard library implementation (zero external dependencies).
Checks:
  1. Exact Weyl error basis algebra (X, Z clock/shift) for composite q = 6 and prime q = 2, 3;
     volume V_2(n, q) = 1 + n(q^2-1) + C(n,2)(q^2-1)^2 and distance d >= 5 deduction.
  2. Rains's quantum Singleton bound K <= q^{n-8} (arXiv:quant-ph/9703048 Thm. 2) and exact
     necessary conditions V_2(n, q) >= q^8, V_2(n, q) | q^n, n >= 9 (and n > sqrt(2) q^2).
  3. Classical transfer M B_2(n, Q) = Q^n (Q = q^2, M = K q^n), exact integer verification of
     all three Cazorla Garcia (arXiv:2405.03347v2 Lemma 3.1 & Table 2) solutions, Lloyd L_2(x)
     rejection of those three, and full verification that all 10 composite q <= 24 are excluded
     while q = 26 (Q = 676) is the smallest undecided non-prime-power local dimension.
  4. Direct Diophantine sphere-packing search for V_2(n, q) | q^n over n <= 100,000 for the
     smallest undecided composite dimensions q in {26, 28, 30, 33, 34, 35, 36}.
  5. Positive control: explicit [[5,1,3]]_2 perfect quantum code Knill-Laflamme verification
     P E^dag F P = delta_{E,F} P over all 256 error pairs, plus Li-Xing prime-power e=1 family
     and Lloyd polynomial L_1(x) integer root verification.
  6. --check-json candidate checker for putative (n, q, K) parameter triples.
"""

import argparse
import cmath
import json
import math
import sys
import time


# ---------------------------------------------------------------------------
# Number-theoretic & coding-theoretic helpers (exact arbitrary-precision int)
# ---------------------------------------------------------------------------

def prime_factors(m):
    """Return dict {prime: exponent} for positive integer m."""
    assert m >= 1
    facs = {}
    d = 2
    x = m
    while d * d <= x:
        while x % d == 0:
            facs[d] = facs.get(d, 0) + 1
            x //= d
        d += 1 if d == 2 else 2
    if x > 1:
        facs[x] = facs.get(x, 0) + 1
    return facs


def is_prime_power(m):
    if m < 2:
        return False
    return len(prime_factors(m)) == 1


def V2(n, q):
    """Exact two-error quantum Hamming ball volume V_2(n, q)."""
    qm1 = q * q - 1
    return 1 + n * qm1 + (n * (n - 1) // 2) * qm1 * qm1


def B2(n, Q):
    """Exact two-error classical Hamming ball volume B_2(n, Q)."""
    Qm1 = Q - 1
    return 1 + n * Qm1 + (n * (n - 1) // 2) * Qm1 * Qm1


def lloyd_L2_twice(x, n, Q):
    """Return 2 * L_2(x; n, Q) exactly as an integer for integer x, where
    L_2(x) = (Q-1)^2 C(n-x, 2) - (Q-1)(x-1)(n-x) + C(x-1, 2).
    """
    Qm1 = Q - 1
    return (
        Qm1 * Qm1 * (n - x) * (n - x - 1)
        - 2 * Qm1 * (x - 1) * (n - x)
        + (x - 1) * (x - 2)
    )


def lloyd_L2_integer_roots(n, Q):
    """Compute exact rational/integer roots of 2 * L_2(x; n, Q) = a x^2 + b x + c = 0.
    Returns (discriminant, integer_roots_in_1_to_n).
    """
    # Expand 2*L_2(x) = Q^2 x^2 - Q(2 n (Q-1) + Q + 2) x + [2*L_2(0)]
    c = lloyd_L2_twice(0, n, Q)
    v1 = lloyd_L2_twice(1, n, Q)
    v2 = lloyd_L2_twice(2, n, Q)
    # Using finite differences: f(0)=c, f(1)=a+b+c, f(2)=4a+2b+c
    a = (v2 - 2 * v1 + c) // 2
    b = v1 - c - a
    assert a == Q * Q
    # Verify exact polynomial identity at x = 3
    assert a * 9 + b * 3 + c == lloyd_L2_twice(3, n, Q)
    disc = b * b - 4 * a * c
    roots = []
    if disc >= 0:
        s = math.isqrt(disc)
        if s * s == disc:
            for num in (-b - s, -b + s):
                if num % (2 * a) == 0:
                    r = num // (2 * a)
                    if 1 <= r <= n and lloyd_L2_twice(r, n, Q) == 0:
                        if r not in roots:
                            roots.append(r)
    return disc, sorted(roots)


def check_smooth_divisibility(val, n, q, q_primes):
    """Check whether val divides q^n without computing huge q^n directly."""
    rem = val
    for p, vp_q in q_primes.items():
        cnt = 0
        while rem % p == 0:
            rem //= p
            cnt += 1
        if cnt > n * vp_q:
            return False
    return rem == 1


# ---------------------------------------------------------------------------
# Matrix helpers for Weyl basis & [[5,1,3]]_2 exact Knill-Laflamme check
# ---------------------------------------------------------------------------

def mat_mul(A, B):
    n, k, m = len(A), len(A[0]), len(B[0])
    C = [[0j] * m for _ in range(n)]
    for i in range(n):
        for t in range(k):
            ait = A[i][t]
            if ait == 0j:
                continue
            bt = B[t]
            ci = C[i]
            for j in range(m):
                ci[j] += ait * bt[j]
    return C


def mat_dag(A):
    return [[A[j][i].conjugate() for j in range(len(A))] for i in range(len(A[0]))]


def mat_trace(A):
    return sum(A[i][i] for i in range(len(A)))


def mat_norm_frob(A):
    return math.sqrt(sum(abs(x) ** 2 for row in A for x in row))


def kron(A, B):
    na, ma, nb, mb = len(A), len(A[0]), len(B), len(B[0])
    C = [[0j] * (ma * mb) for _ in range(na * nb)]
    for i in range(na):
        for j in range(ma):
            aij = A[i][j]
            if aij == 0j:
                continue
            for p in range(nb):
                for q in range(mb):
                    C[i * nb + p][j * mb + q] = aij * B[p][q]
    return C


def kron_list(mats):
    res = mats[0]
    for m in mats[1:]:
        res = kron(res, m)
    return res


# ---------------------------------------------------------------------------
# Verification stages
# ---------------------------------------------------------------------------

def verify_weyl_basis_and_distance():
    print("[1/5] Weyl Error Basis Algebra (Composite q=6 & Prime q=2,3) & Distance d >= 5")
    for q in [2, 3, 6]:
        w = cmath.exp(2j * math.pi / q)
        X = [[1.0 + 0j if i == (j + 1) % q else 0j for j in range(q)] for i in range(q)]
        Z = [[w ** j if i == j else 0j for j in range(q)] for i in range(q)]
        # Verify Z X = w X Z
        comm_err = mat_norm_frob(
            [[mat_mul(Z, X)[i][j] - w * mat_mul(X, Z)[i][j] for j in range(q)] for i in range(q)]
        )
        assert comm_err < 1e-14
        # Build all q^2 Weyl operators X^a Z^b and check trace orthogonality
        Xp = [[[1.0 + 0j if i == j else 0j for j in range(q)] for i in range(q)]]
        Zp = [[[1.0 + 0j if i == j else 0j for j in range(q)] for i in range(q)]]
        for _ in range(1, q):
            Xp.append(mat_mul(Xp[-1], X))
            Zp.append(mat_mul(Zp[-1], Z))
        ops = [mat_mul(Xp[a], Zp[b]) for a in range(q) for b in range(q)]
        max_orth_err = 0.0
        for idx1, E in enumerate(ops):
            Ed = mat_dag(E)
            for idx2, F in enumerate(ops):
                tr = mat_trace(mat_mul(Ed, F))
                target = complex(q, 0.0) if idx1 == idx2 else 0j
                max_orth_err = max(max_orth_err, abs(tr - target))
        assert max_orth_err < 1e-13
        print(f"  q={q} ({'composite' if not is_prime_power(q) else 'prime'}): {len(ops)} Weyl ops, ||ZX - wXZ||_F={comm_err:.2e}, max |Tr(E^dag F) - q d_EF|={max_orth_err:.2e}")

    # Verify weight 1..4 coverage by E^dag F for distinct E, F in E_2 (explicitly on n=5, q=2)
    # Support sizes of E and F (<= 2 each) can realize any support of size 1, 2, 3, 4:
    # size 1 or 2: supp(E)={}, supp(F)=S; size 3: |S1|=1, |S2|=2 disjoint; size 4: |S1|=2, |S2|=2 disjoint.
    n_test = 5
    covered_weights = set()
    # Enumerate subsets of size <= 2
    subs = [frozenset()]
    for i in range(n_test):
        subs.append(frozenset([i]))
        for j in range(i + 1, n_test):
            subs.append(frozenset([i, j]))
    assert len(subs) == 1 + n_test + n_test * (n_test - 1) // 2
    for s1 in subs:
        for s2 in subs:
            if s1 != s2:
                covered_weights.add(len(s1 | s2))
    assert covered_weights == {1, 2, 3, 4}
    print("  Support union check for distinct E, F in E_2: covers all weights {1, 2, 3, 4} (forces d >= 5)")


def verify_singleton_and_cazorla_transfer():
    print("\n[2/5] Rains Singleton Deduction & Cazorla Garcia (arXiv:2405.03347v2) Transfer")
    # Check minimal n_min(q) forced by V_2(n, q) >= q^8 for composite q up to 36
    sample_nmin = []
    for q in [6, 10, 12, 24, 26, 30, 36]:
        # Solve V_2(n, q) >= q^8
        n = 9
        while V2(n, q) < q ** 8:
            n += 1
        assert n >= 9 and n > math.sqrt(2.0) * q * q
        sample_nmin.append((q, n))
    print("  Rains Singleton floor V_2(n,q) >= q^8 => minimal blocklength n_min(q):")
    print("    " + ", ".join(f"q={q}: n>={nm}" for q, nm in sample_nmin))

    # Verify all 3 solutions in Cazorla Garcia Table 2 exactly in integer arithmetic
    table2 = [
        (15, 11, (3 ** 4) * (5 ** 10)),
        (21, 52, (3 ** 40) * (7 ** 52)),
        (46, 93, (2 ** 79) * (23 ** 91)),
    ]
    for Q, n, M in table2:
        b_val = B2(n, Q)
        assert M * b_val == Q ** n
        sq = math.isqrt(Q)
        assert sq * sq != Q  # none is a perfect square Q = q^2
        disc, roots = lloyd_L2_integer_roots(n, Q)
        assert len(roots) < 2  # fails classical Lloyd's theorem
        print(f"  Table 2 check (Q={Q}, n={n}): M * B_2(n,Q) == Q^n exact; square={sq*sq==Q}; Lloyd L_2 integer roots={roots}")

    # Verify all non-prime-power q <= 24 are covered by Cazorla Garcia Lemma 3.1
    comp_le_24 = [q for q in range(2, 25) if not is_prime_power(q)]
    assert comp_le_24 == [6, 10, 12, 14, 15, 18, 20, 21, 22, 24]
    allowed_primes = {2, 3, 5, 7, 11}
    for q in comp_le_24:
        Q = q * q
        assert not is_prime_power(Q)
        cond1 = (Q <= 200 and Q not in {94, 166})
        cond2 = (Q <= 600 and set(prime_factors(Q).keys()).issubset(allowed_primes))
        assert cond1 or cond2, f"q={q} (Q={Q}) not covered!"
        assert Q not in {15, 21, 46}
    # Verify q = 26 is the smallest composite integer outside Lemma 3.1
    assert is_prime_power(25)
    assert not is_prime_power(26)
    Q26 = 26 * 26
    assert Q26 == 676 > 600 and not set(prime_factors(Q26).keys()).issubset(allowed_primes)
    print(f"  Excluded composite q <= 24 (all 10): {comp_le_24} (every Q=q^2 in Lemma 3.1, none in {{15,21,46}})")
    print(f"  Smallest undecided non-prime-power dimension: q = 26 (Q = {Q26}, primes = {sorted(prime_factors(Q26).keys())})")


def verify_diophantine_scan_undecided():
    print("\n[3/5] Direct Diophantine Sphere-Packing Scan V_2(n, q) | q^n for Undecided q >= 26")
    # Scan n in [9, 100000] for the first 7 undecided composite dimensions
    targets = [26, 28, 30, 33, 34, 35, 36]
    max_n = 100000
    total_hits = 0
    for q in targets:
        q_facs = prime_factors(q)
        qm1 = q * q - 1
        hits = []
        # V_2(n, q) = 1 + n*qm1 + (n*(n-1)//2)*qm1^2
        # Quick modular filter: V_2(n, q) mod r cannot be coprime to q!
        # More directly: check smooth divisibility over primes in q_facs.
        for n in range(9, max_n + 1):
            val = 1 + n * qm1 + (n * (n - 1) // 2) * qm1 * qm1
            if check_smooth_divisibility(val, n, q, q_facs):
                if val >= q ** 8:
                    hits.append(n)
        total_hits += len(hits)
        assert len(hits) == 0
    print(f"  Scanned q in {targets} for 9 <= n <= {max_n}: {total_hits} solutions to V_2(n,q)|q^n with V_2 >= q^8")


def verify_prime_power_controls():
    print("\n[4/5] Prime-Power Positive Control: [[5,1,3]]_2 Perfect Code & Li-Xing e=1 Family")
    # Explicitly construct [[5,1,3]]_2 code projector P = (1/16) prod_{i=1}^4 (I + g_i)
    I2 = [[1.0 + 0j, 0j], [0j, 1.0 + 0j]]
    X2 = [[0j, 1.0 + 0j], [1.0 + 0j, 0j]]
    Y2 = [[0j, -1j], [1j, 0j]]
    Z2 = [[1.0 + 0j, 0j], [0j, -1.0 + 0j]]
    pmap = {"I": I2, "X": X2, "Y": Y2, "Z": Z2}
    gens_str = ["XZZXI", "IXZZX", "XIXZZ", "ZXIXZ"]
    I32 = kron_list([I2] * 5)
    P = I32
    for gs in gens_str:
        G = kron_list([pmap[ch] for ch in gs])
        IpG = [[0.5 * (I32[r][c] + G[r][c]) for c in range(32)] for r in range(32)]
        P = mat_mul(P, IpG)
    tr_P = mat_trace(P).real
    idem_err = mat_norm_frob([[mat_mul(P, P)[r][c] - P[r][c] for c in range(32)] for r in range(32)])
    assert abs(tr_P - 2.0) < 1e-13 and idem_err < 1e-13

    # Build all 1 + 5*3 = 16 weight <= 1 Pauli errors and verify P E^dag F P = delta_{E,F} P
    E1_ops = [I32]
    for site in range(5):
        for ch in ("X", "Y", "Z"):
            E1_ops.append(kron_list([pmap[ch] if i == site else I2 for i in range(5)]))
    assert len(E1_ops) == 16
    assert 2 * len(E1_ops) == 2 ** 5  # K * V_1(5, 2) = 2^5 (Hamming-perfect!)
    max_kl_err = 0.0
    # Precompute E * P for speed
    EP = [mat_mul(E, P) for E in E1_ops]
    for i in range(16):
        EPd = mat_dag(EP[i])
        for j in range(16):
            M = mat_mul(EPd, EP[j])
            if i == j:
                err = mat_norm_frob([[M[r][c] - P[r][c] for c in range(32)] for r in range(32)])
            else:
                err = mat_norm_frob(M)
            max_kl_err = max(max_kl_err, err)
    assert max_kl_err < 1e-13
    print(f"  [[5,1,3]]_2 perfect code: Tr(P)={tr_P:.6f}, ||P^2-P||_F={idem_err:.2e}, max_{{E,F in E_1}} ||P E^dag F P - d_EF P||_F = {max_kl_err:.2e}")

    # Verify Li-Xing (arXiv:0907.0049 Thm. 9) e=1 prime-power Hamming family parameters & L_1 integer root
    checked = []
    for q in [2, 3, 4, 5]:
        for ell in [2, 3]:
            n = (q ** (2 * ell) - 1) // (q * q - 1)
            V1 = 1 + n * (q * q - 1)
            assert V1 == q ** (2 * ell)
            # L_1(x) = (q^2 - 1)(n - x) - (x - 1) = -q^2 x + (q^2-1)n + 1 = -q^2 x + q^{2 ell}
            x_root = q ** (2 * ell - 2)
            L1_val = (q * q - 1) * (n - x_root) - (x_root - 1)
            assert L1_val == 0 and 1 <= x_root <= n
            checked.append((q, ell, n, x_root))
    print(f"  Li-Xing Thm. 9 prime-power e=1 family checked ({len(checked)} cases): exact V_1=q^(2l) & integer L_1 root x=q^(2l-2)")


def check_candidate_dict(data):
    """Validate a candidate parameter triple {n, q, K} against all necessary conditions."""
    n = int(data["n"])
    q = int(data["q"])
    K = int(data["K"])
    composite_q = (q >= 2) and (not is_prime_power(q))
    v2 = V2(n, q)
    # Check K * v2 == q^n without huge allocation if huge? Python ints handle reasonable n fast.
    if n <= 5000:
        perfect = (K > 1) and (K * v2 == q ** n)
        singleton_ok = (n >= 9) and (K <= q ** (n - 8)) and (v2 >= q ** 8)
    else:
        q_facs = prime_factors(q)
        perfect = (K > 1) and check_smooth_divisibility(v2, n, q, q_facs)
        singleton_ok = (n >= 9) and (v2 >= q ** 8)
    disc, roots = lloyd_L2_integer_roots(n, q * q)
    return {
        "n": n,
        "q": q,
        "K": K,
        "is_composite_non_prime_power": composite_q,
        "V_2": v2,
        "hamming_perfect": perfect,
        "satisfies_rains_singleton": singleton_ok,
        "quantum_lloyd_L2_integer_roots": roots,
        "passes_all_arithmetic_and_lloyd_checks": bool(composite_q and perfect and singleton_ok and len(roots) == 2),
    }


def verify_candidate_checker():
    print("\n[5/5] In-Memory Candidate Checker (--check-json logic) Tests")
    # Control 1: classical Table 2 parameter lift at q=15 (non-square Q=15 fails at Q=q^2=225)
    r1 = check_candidate_dict({"n": 11, "q": 15, "K": 100})
    assert r1["is_composite_non_prime_power"] is True and r1["hamming_perfect"] is False
    print(f"  Negative JSON check (n=11, q=15, K=100): composite={r1['is_composite_non_prime_power']}, perfect={r1['hamming_perfect']}")

    # Control 2: prime-power q=2 rejected as non-composite
    r2 = check_candidate_dict({"n": 11, "q": 2, "K": 16})
    assert r2["is_composite_non_prime_power"] is False
    print(f"  Scope-guard JSON check (q=2 prime power): composite={r2['is_composite_non_prime_power']}, perfect={r2['hamming_perfect']}")


def main():
    parser = argparse.ArgumentParser(description="Verification suite for QIQCOP op_644f1aced78f36c9")
    parser.add_argument("--check-json", type=str, default=None, help="Path to JSON with n, q, K")
    args = parser.parse_args()

    if args.check_json is not None:
        with open(args.check_json, "r", encoding="utf-8") as f:
            data = json.load(f)
        print(json.dumps(check_candidate_dict(data), indent=2))
        return

    t0 = time.perf_counter()
    print("=== QIQCOP op_644f1aced78f36c9: Two-Error Perfect Quantum Codes (Composite q) Calibration Suite ===")
    verify_weyl_basis_and_distance()
    verify_singleton_and_cazorla_transfer()
    verify_diophantine_scan_undecided()
    verify_prime_power_controls()
    verify_candidate_checker()
    dt = time.perf_counter() - t0
    print(f"\nALL CHECKS PASSED in {dt:.4f} s")


if __name__ == "__main__":
    main()
