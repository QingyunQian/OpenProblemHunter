#!/usr/bin/env python3
"""
Independent verification for PC-1133 challenge:
1. Catalog record/status/settled/still_open contradiction with accepted
   Machine-verified L4 Lean 4 solution #900 and accepted AI-checked solution #850.
2. Symbolic verification of #900's explicit 1D witness potential
   V(t, x) = (6 + e^{-32t})(1 + x^2)^{-1} - 8(1 + x^2)^{-2}, showing both
   why it satisfies PC-1133's catalog statement and why it does NOT settle the
   stricter AIM Problem 445 formulation (V >= 0, fixed-ball compact support in R^3).
"""
import json
from pathlib import Path
import sympy as sp


def section(title: str) -> None:
    print(f"\n{'=' * 72}\n{title}\n{'=' * 72}")


def main() -> None:
    section("1. Catalog Snapshot Consistency Audit (PC-1133)")
    snap = json.loads((Path(__file__).resolve().parent / "catalog_snapshot_entry.json").read_text())
    founding = snap
    contrib = snap

    rec = next(p for p in founding["problems"] if int(p["no"]) == 1133)
    print("Problem ID        :", rec["id"])
    print("Status            :", rec["status"])
    print("Checker           :", rec.get("checker"))
    print("Checker scope     :", rec.get("checker_scope"))
    print("Still open        :", rec["still_open"])
    print("Still open source :", rec.get("still_open_source"))
    print("Settled entries   :", [s.get("url") for s in rec.get("settled", [])])

    sols = rec.get("community_solutions", [])
    print("Community sols    :", [(s["issue"], s["status"], s.get("grade"), s.get("date")) for s in sols])

    c_sols = [
        s
        for s in contrib["solutions"].values()
        if s.get("problem") in ("PC-1133", "PC-001133")
    ]
    print("Contributions DB  :", [(s["issue"], s["status"], s.get("grade")) for s in c_sols])

    settled_urls = [s.get("url", "") for s in rec.get("settled", [])]
    assert rec["status"] == "open"
    assert "Can the unitary evolution" in rec["still_open"]
    assert any(s["issue"] == 900 and s["status"] == "Machine-verified" for s in sols)
    assert any(s["issue"] == 850 and s["status"] == "AI-checked" for s in sols)
    assert not any("issues/900" in u for u in settled_urls)
    assert not any("issues/850" in u for u in settled_urls)
    print("CONFIRMED DEFECT: status is 'open', still_open asks the full existence")
    print("question, and 'settled' omits BOTH accepted solutions #900 (Machine-verified,")
    print("L4 Lean) and #850 (AI-checked, all d >= 1, nonnegative potential).")

    section("2. Symbolic Verification of #900's Explicit 1D Witness")
    x, t = sp.symbols("x t", real=True)
    R = sp.Symbol("R", positive=True)
    y = 1 / (1 + x**2)
    V_inf = 6 * y - 8 * y**2
    V = (6 + sp.exp(-32 * t)) * y - 8 * y**2

    # 2a. Exact zero-energy bound state at t = infinity: (-d_x^2 + V_inf) y = 0
    res_inf = sp.simplify(-sp.diff(y, x, 2) + V_inf * y)
    assert res_inf == 0
    print("H_inf y = (-d_x^2 + V_inf) y =", res_inf, "(exact zero-energy state!)")

    # 2b. Exact L^2 norm of y
    y_l2_sq = sp.integrate(y**2, (x, -sp.oo, sp.oo))
    assert y_l2_sq == sp.pi / 2
    print("||y||_{L^2(R)}^2 =", y_l2_sq, "< oo (normalizable L^2 eigenstate at t = oo!)")

    # 2c. Exact Darboux / supersymmetric factorization H_inf = A^* A >= 0
    # Let W_s = -y'/y = 2x / (1 + x^2), A = d_x + W_s, A^* = -d_x + W_s.
    # For any smooth test function f(x): (A^* A f) = -f'' + (W_s^2 - W_s') f.
    W_s = sp.simplify(-sp.diff(y, x) / y)
    V_fact = sp.simplify(W_s**2 - sp.diff(W_s, x))
    assert sp.simplify(V_fact - V_inf) == 0
    print("Superpotential W_s = -y'/y   =", W_s)
    print("A^* A = -d_x^2 + (W_s^2 - W_s') = -d_x^2 +", sp.factor(V_fact))
    print("Exact match with V_inf?      :", sp.simplify(V_fact - V_inf) == 0)
    print("Therefore for all t >= 0 and nonzero f in H^2(R):")
    print("  <f, H(t) f> = ||A f||_2^2 + e^{-32t} int y(x) |f(x)|^2 dx > 0,")
    print("  so H(t) has NO eigenvalues <= 0 for any finite t >= 0!")

    # 2d. Uniform spatial decay bound for t >= 0 and |x| > R:
    # Since 0 < y <= (1+R^2)^{-1} and 0 < e^{-32t} <= 1 for t >= 0:
    #   |V(t, x)| <= 7*y + 8*y^2 <= 15 / (1 + R^2) -> 0 uniformly in t >= 0.
    # Exact check of sign-changing behavior at x = 0:
    V_at_0 = sp.simplify(V.subs(x, 0))
    V_at_0_t0 = V_at_0.subs(t, 0)
    V_at_0_tinf = sp.limit(V_at_0, t, sp.oo)
    print("V(t, 0) =", V_at_0, "| at t=0:", V_at_0_t0, "| as t->oo:", V_at_0_tinf)
    assert V_at_0_t0 == -1 and V_at_0_tinf == -2
    print("Verified: V(t, x) is sign-changing (V(t, 0) <= -1 < 0) and non-compactly")
    print("supported (O(x^{-2})), so #900 resolves PC-1133's catalog statement while")
    print("leaving AIM Problem 445's stricter V >= 0, supp V(t,.) subset B_R in R^3")
    print("formulation genuinely distinct.")

    print("\nALL PC-1133 CHECKS PASSED (exit 0).")


if __name__ == "__main__":
    main()
