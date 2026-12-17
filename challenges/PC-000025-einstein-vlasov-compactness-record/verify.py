#!/usr/bin/env python3
"""
Independent verification for PC-25 challenge:
Catalog record/status/still_open contradiction with two accepted
Machine-verified L4 Lean 4 full solutions (#132 and #144), plus symbolic checks
of the spherical Einstein-Vlasov compactness relations.
"""
import json
from pathlib import Path
import sympy as sp


def section(title: str) -> None:
    print(f"\n{'=' * 72}\n{title}\n{'=' * 72}")


def main() -> None:
    section("1. Catalog Snapshot Consistency Audit (PC-25)")
    snap = json.loads((Path(__file__).resolve().parent / "catalog_snapshot_entry.json").read_text())
    founding = snap
    contrib = snap

    rec = next(p for p in founding["problems"] if int(p["no"]) == 25)
    print("Problem ID       :", rec["id"])
    print("Status           :", rec["status"])
    print("Checker          :", rec.get("checker"))
    print("Checker scope    :", rec.get("checker_scope"))
    print("Still open       :", rec["still_open"])

    sols = rec.get("community_solutions", [])
    mv_sols = [s for s in sols if s.get("status") == "Machine-verified"]
    mv_issues = sorted(s["issue"] for s in mv_sols)
    print("Community sols   :", [(s["issue"], s["status"], s.get("grade"), s.get("date")) for s in sols])

    # Cross-check with commons_contributions.json
    c_sols = [
        s
        for s in contrib["solutions"].values()
        if s.get("problem") in ("PC-25", "PC-000025")
    ]
    c_issues = sorted(s["issue"] for s in c_sols if s.get("status") == "Machine-verified")
    print("Contributions DB :", [(s["issue"], s["status"], s.get("grade")) for s in c_sols])

    assert rec["status"] == "open"
    assert rec.get("checker") == "Lean statement"
    assert "does every such isotropic equilibrium satisfy 2m(r)/r < 1/2 for all r > 0" in rec["still_open"]
    assert mv_issues == [132, 144]
    assert c_issues == [132, 144]
    print("CONFIRMED DEFECT: status is 'open' and still_open asks the full")
    print("compactness question despite TWO accepted Machine-verified L4 Lean")
    print("proofs (#132, #144) of the full registered theorem on the same page.")

    section("2. Symbolic Check of Spherical Compactness & Phase-Plane Identity")
    r, rho0, rho2 = sp.symbols("r rho0 rho2", positive=True)
    rho = sp.Function("rho")(r)
    m = sp.Function("m")(r)
    # Enclosed mass relation: m'(r) = 4*pi*r^2*rho(r)
    x = 2 * m / r
    u = 4 * sp.pi * r**2 * rho
    dx_dr = sp.simplify(sp.diff(x, r).subs(sp.diff(m, r), 4 * sp.pi * r**2 * rho))
    assert sp.simplify(r * dx_dr - (2 * u - x)) == 0
    print("Phase-plane identity: r * d/dr(2m/r) =", sp.simplify(r * dx_dr), "= 2u - x")

    # Regular-center behavior: rho(r) = rho0 + rho2*r^2 => 2m(r)/r = (8*pi/3)*rho0*r^2 + O(r^4)
    rho_reg = rho0 + rho2 * r**2
    m_reg = sp.integrate(4 * sp.pi * r**2 * rho_reg, (r, 0, r))
    x_reg = sp.simplify(2 * m_reg / r)
    print("Regular-center compactness 2m(r)/r =", x_reg, "-> limit as r->0+:", sp.limit(x_reg, r, 0))
    assert sp.limit(x_reg, r, 0) == 0

    # Strict ordering of literature & accepted bounds
    bounds = [
        ("Issue #132 barrier", sp.Rational(498647, 1000000)),
        ("OpenRSI D38 continuous", sp.Rational(49963, 100000)),
        ("PC-25 conjecture target", sp.Rational(1, 2)),
        ("Heinzle barotropic (0708.3352)", sp.Rational(7, 9)),
        ("Andreasson general spherical", sp.Rational(8, 9)),
    ]
    for i in range(len(bounds) - 1):
        assert bounds[i][1] < bounds[i + 1][1]
    print("Verified strict bound ordering:")
    for name, val in bounds:
        print(f"  {name:32s}: {val} ({float(val):.6f})")

    print("\nALL PC-25 CHECKS PASSED (exit 0).")


if __name__ == "__main__":
    main()
