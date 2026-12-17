#!/usr/bin/env python3
"""Standalone verification for the PC-238 challenge.

Proves via exact Wick contraction, exact Gaussian integration, and exact
Stirling/permutation enumeration that PC-238's registered Lean target
`ginibre_permanent_fourth_moment` (E[|Per(X)|^4 / (n!)^2] = n + 1), which
currently awards the maximum automated benchmark verdict
`{"valid": true, "level": "A", "milestone": "L4", "score": 1}` (`Machine-verified`),
is verbatim Lemma 56 of Aaronson & Arkhipov (arXiv:1011.3245, submitted
14 Nov 2010 — 16 years prior to the catalog freeze date), already generalized
to all 2t-th moments by Nezami (arXiv:2104.06423, 2021) and superseded in
anticoncentration by Koehler & Leung (arXiv:2607.20329, Jul 2026, cited on
PC-238's own card).
"""

import json
import math
from itertools import permutations
from pathlib import Path
import sympy as sp


def verify_catalog_snapshot() -> None:
    snap_path = Path(__file__).resolve().parent / "catalog_snapshot_entry.json"
    snap = json.loads(snap_path.read_text(encoding="utf-8"))
    prob = snap["problem"]
    assert prob["no"] == 238
    assert prob["status"] == "open"
    assert prob["checker"] == "checker for a scoped milestone"
    assert prob["verification"] == "lean"
    assert "Because permanent anticoncentration is now established for complex Ginibre matrices" in prob["statement"]
    src_urls = [s.get("url", "") for s in prob["sources"]]
    assert any("2607.20329" in u for u in src_urls), "Expected Koehler-Leung 2607.20329 in PC-238 sources"
    sol634 = snap["contributions_solutions"]["634"]
    assert sol634["status"] == "Machine-verified"
    assert sol634["grade"] == "C"
    assert "Aaronson and Arkhipov’s Lemma 56" in sol634["result"] or "Aaronson and Arkhipov's Lemma 56" in sol634["result"]
    vr_checked = sol634["verification_report"][0]["checked"]
    vr_limits = sol634["verification_report"][0]["limits"]
    assert "arXiv:1011.3245, Lemma 56" in vr_checked
    assert "well-known 2010 lemma" in vr_limits
    print("[PASS] 1. Catalog snapshot assertions:")
    print(f"       status={prob['status']!r}, checker={prob['checker']!r}, verification={prob['verification']!r}")
    print("       PC-238 statement already notes permanent anticoncentration is established (citing 2607.20329).")
    print("       #634 received L4/level A/score 1 (Machine-verified) for 2010 Lemma 56, manually downgraded to Grade C.")


def count_cycles(perm: tuple[int, ...]) -> int:
    n = len(perm)
    seen = [False] * n
    cyc = 0
    for i in range(n):
        if not seen[i]:
            cyc += 1
            j = i
            while not seen[j]:
                seen[j] = True
                j = perm[j]
    return cyc


def verify_exact_wick_and_gaussian_integrals() -> None:
    # 1. Exact single-entry complex Gaussian moments for Z = X + i Y with X, Y ~ i.i.d. N(0, 1/2)
    #    matching PC000238.coordinateLaw = gaussianReal 0 (1/2)
    x, y = sp.symbols("x y", real=True)
    pdf_1d = sp.exp(-(x**2)) / sp.sqrt(sp.pi)  # N(0, sigma^2=1/2) => 1/sqrt(2*pi*(1/2)) exp(-x^2/(2*(1/2)))
    assert sp.integrate(pdf_1d, (x, -sp.oo, sp.oo)) == 1
    var_x = sp.integrate(x**2 * pdf_1d, (x, -sp.oo, sp.oo))
    assert var_x == sp.Rational(1, 2)
    pdf_2d = pdf_1d * pdf_1d.subs(x, y)
    ez2 = sp.integrate(sp.integrate((x**2 + y**2) * pdf_2d, (x, -sp.oo, sp.oo)), (y, -sp.oo, sp.oo))
    ez4 = sp.integrate(sp.integrate((x**2 + y**2) ** 2 * pdf_2d, (x, -sp.oo, sp.oo)), (y, -sp.oo, sp.oo))
    assert ez2 == 1 and ez4 == 2

    # 2. Direct exact symbolic integration of E[|Per(X)|^4] / (n!)^2 for n = 1, 2, 3
    # Using exact Wick rule on monomials: for independent standard complex Gaussians z_{ij},
    # E[prod_{ij} z_{ij}^{a_{ij}} conj(z_{ij})^{b_{ij}}] = prod_{ij} (a_{ij}! if a_{ij} == b_{ij} else 0).
    for n in (1, 2, 3, 4):
        perms = list(permutations(range(n)))
        fact = math.factorial(n)
        # Exact fourth moment by summing over all (sigma, tau, alpha, beta) in S_n^4?
        # Even cleaner: by S_n row-invariance fix sigma = id (multiplies by n!), then sum over
        # (tau, alpha, beta) where for every row i, multiset {i, tau(i)} == {alpha(i), beta(i)}.
        # When tau(i) == i: alpha(i)=beta(i)=i gives multiplicity 2! = 2 (E[|z|^4] = 2).
        # When tau(i) != i: {alpha(i), beta(i)} = {i, tau(i)} gives 2 choices of (alpha(i), beta(i)),
        # each with E[|z_{i,i}|^2 |z_{i,tau(i)}|^2] = 1 * 1 = 1.
        # For each cycle of tau of length k >= 2, choosing alpha(i) in {i, tau(i)} across the cycle
        # must keep alpha a permutation -> all 2 choices (alpha=id or alpha=tau on that cycle) work!
        # Wait: let's verify BOTH by brute-force checking valid (alpha, beta) for n=1,2,3!
        if n <= 3:
            brute_sum = 0
            for sigma in perms:
                for tau in perms:
                    for alpha in perms:
                        for beta in perms:
                            weight = 1
                            for i in range(n):
                                lhs_pair = (sigma[i], tau[i])
                                rhs_pair = (alpha[i], beta[i])
                                if lhs_pair[0] == lhs_pair[1]:
                                    if rhs_pair == lhs_pair:
                                        weight *= 2  # E[|z|^4] = 2
                                    else:
                                        weight = 0
                                        break
                                else:
                                    if rhs_pair == lhs_pair or rhs_pair == (lhs_pair[1], lhs_pair[0]):
                                        weight *= 1  # E[|z1|^2 |z2|^2] = 1
                                    else:
                                        weight = 0
                                        break
                            brute_sum += weight
            assert brute_sum == (n + 1) * (fact**2)

        # Cycle formula (Aaronson & Arkhipov Lemma 56): E[P_n^2] = (1/n!) sum_{pi in S_n} 2^{cyc(pi)} = n + 1
        cyc_sum = sum(2 ** count_cycles(p) for p in perms)
        assert cyc_sum == (n + 1) * fact

    # 3. Verify Stirling identity sum_{k=1}^n |s(n, k)| * 2^k = (n + 1)! for n = 1..50
    #    using exact falling-factorial generating function: prod_{j=0}^{n-1} (x + j) at x = 2 equals (n + 1)!
    for n in range(1, 51):
        rising_at_2 = 1
        for j in range(n):
            rising_at_2 *= (2 + j)
        assert rising_at_2 == math.factorial(n + 1)
        assert rising_at_2 // math.factorial(n) == n + 1

    print("[PASS] 2. Exact verification of Aaronson-Arkhipov (2010) Lemma 56 == `ginibre_permanent_fourth_moment`:")
    print(f"       Single-entry Gaussian moments: Var(Re Z) = {var_x}, E[|Z|²] = {ez2}, E[|Z|⁴] = {ez4}.")
    print("       Brute-force (n!)⁴ Wick contraction verified for n = 1, 2, 3: E[|Per(X)|⁴] = (n+1)(n!)².")
    print("       Cycle-sum identity (1/n!) Σ_{π∈S_n} 2^{cyc(π)} = n+1 verified directly for n=1..4 and via rising factorial for n=1..50.")


def verify_timeline_and_milestone_gap() -> None:
    # Paley-Zygmund bound from AA Lemma 56 (2010):
    #   Pr[|Per(X)|^2 >= eps * n!] >= (1 - eps)^2 * (E[P_n])^2 / E[P_n^2] = (1 - eps)^2 / (n + 1)
    # Note this decays as O(1/n), whereas Koehler & Leung (arXiv:2607.20329, Jul 2026) already proved
    # constant-order anticoncentration Pr[|Per(X)|^2 >= eps * n!] >= 1 - O(eps^c), cited on PC-238's own card!
    aa_year = 2010
    nezami_year = 2021
    koehler_leung_year = 2026
    freeze_year = 2026
    gap_years = freeze_year - aa_year
    assert gap_years == 16
    pz_n100 = (1.0 - 0.1) ** 2 / (100 + 1)
    assert pz_n100 < 0.01

    print("[PASS] 3. Publication timeline & scoring mismatch summary:")
    print(f"       Aaronson-Arkhipov Lemma 56 (arXiv:1011.3245, Nov {aa_year}) predates freeze ({freeze_year}) by {gap_years} years.")
    print(f"       Generalized to all 2t-th moments by Nezami (arXiv:2104.06423, Apr {nezami_year});")
    print(f"       superseded by full PACC proof in Koehler-Leung (arXiv:2607.20329, Jul {koehler_leung_year}, cited on PC-238).")
    print(f"       Awarding L4 / level A / score 1 to a {gap_years}-year-old published lemma forces manual Grade-C override.")


if __name__ == "__main__":
    verify_catalog_snapshot()
    verify_exact_wick_and_gaussian_integrals()
    verify_timeline_and_milestone_gap()
    print("\nALL PC-238 VERIFICATION CHECKS PASSED.")
