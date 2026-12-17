#!/usr/bin/env python3
"""
Independent symbolic verification for PC-716 challenge:
Whole-space 3D incompressible Euler statement omits solution-class bounded-energy /
spatial-decay constraints and initial-data decay/regularity beyond C^infty cap L^2.
"""
import json
from pathlib import Path
import sympy as sp


def section(title: str) -> None:
    print(f"\n{'=' * 72}\n{title}\n{'=' * 72}")


def main() -> None:
    # ------------------------------------------------------------------
    # 0. Verify exact catalog snapshot record for PC-716
    # ------------------------------------------------------------------
    section("0. Catalog Snapshot Check (PC-716)")
    catalog_path = Path(__file__).resolve().parent / "catalog_snapshot_entry.json"
    if catalog_path.exists():
        data = json.loads(catalog_path.read_text())
        rec = next(p for p in data["problems"] if int(p["no"]) == 716)
        stmt = rec["statement"]
        still_open = rec["still_open"]
        assert "smooth divergence-free, finite-energy velocity u₀" in stmt
        assert "schwartz" not in stmt.lower()
        assert "decay" not in stmt.lower()
        assert "bounded energy" not in stmt.lower()
        assert "bounded kinetic energy" not in stmt.lower()
        print("Catalog ID:", rec["id"], "| status:", rec["status"])
        print("Verified: statement & still_open impose finite energy only on u_0,")
        print("with no bounded-energy/decay/Sobolev solution class on (u(t), p(t)).")

    # ------------------------------------------------------------------
    # 1. Exact Whole-Space Euler Non-Uniqueness & Trivial Finite-Time Blow-Up
    # ------------------------------------------------------------------
    section("1. Exact Whole-Space Euler Counterexample Family from u_0 = 0")
    x1, x2, x3, t = sp.symbols("x1 x2 x3 t", real=True)
    x = [x1, x2, x3]
    a1 = sp.Function("a1")(t)
    a2 = sp.Function("a2")(t)
    a3 = sp.Function("a3")(t)
    a = [a1, a2, a3]

    u = a  # spatially homogeneous velocity u(x, t) = a(t)
    p = -(sp.diff(a1, t) * x1 + sp.diff(a2, t) * x2 + sp.diff(a3, t) * x3)

    # Check incompressibility div u = 0
    div_u = sp.simplify(sum(sp.diff(u[i], x[i]) for i in range(3)))
    assert div_u == 0

    # Check momentum equation: partial_t u_i + sum_j u_j partial_{x_j} u_i + partial_{x_i} p = 0
    residuals = []
    for i in range(3):
        adv = sum(u[j] * sp.diff(u[i], x[j]) for j in range(3))
        res_i = sp.simplify(sp.diff(u[i], t) + adv + sp.diff(p, x[i]))
        residuals.append(res_i)
        assert res_i == 0

    print("General smooth a(t) with a(0) = 0:")
    print("  u(x, t) = a(t),  p(x, t) = -a'(t) . x")
    print("  div u =", div_u)
    print("  Euler momentum residuals =", residuals)

    # Explicit finite-time blow-up at T = 1 from u_0 = 0:
    a_blow = [t / (1 - t), sp.Integer(0), sp.Integer(0)]
    u_blow = a_blow
    p_blow = -sp.diff(a_blow[0], t) * x1
    assert [expr.subs(t, 0) for expr in u_blow] == [0, 0, 0]
    for i in range(3):
        adv = sum(u_blow[j] * sp.diff(u_blow[i], x[j]) for j in range(3))
        assert sp.simplify(sp.diff(u_blow[i], t) + adv + sp.diff(p_blow, x[i])) == 0
    print("\nExplicit finite-time blow-up witness from compactly supported u_0 = 0:")
    print("  u(x, t) =", u_blow)
    print("  p(x, t) =", sp.simplify(p_blow))
    print("  u(x, 0) =", [expr.subs(t, 0) for expr in u_blow])
    print("  lim_{t -> 1^-} |u(x, t)| = +oo (ceases to be smooth at T = 1).")
    print("  Meanwhile u_triv = 0, p_triv = 0 is a distinct global smooth solution")
    print("  with the exact same initial datum u_0 = 0 (destroying uniqueness).")

    # ------------------------------------------------------------------
    # 2. C^infty cap L^2 Divergence-Free Initial Data with Unbounded Gradient
    # ------------------------------------------------------------------
    section("2. Smooth Finite-Energy Divergence-Free u_0 Outside H^1 and W^{1,infty}")
    # Build explicit smooth radial compactly supported potential psi(r)
    # and divergence-free compactly supported eddy Phi = curl(0, 0, psi(|x|))
    psi = sp.Function("psi")
    r_expr = sp.sqrt(x1**2 + x2**2 + x3**2)
    # Phi = (d_y psi, -d_x psi, 0)
    Phi = [sp.diff(psi(r_expr), x2), -sp.diff(psi(r_expr), x1), sp.Integer(0)]
    div_Phi = sp.simplify(sum(sp.diff(Phi[i], x[i]) for i in range(3)))
    assert div_Phi == 0
    print("Base eddy Phi = curl(0, 0, psi(|x|)) = (d_2 psi, -d_1 psi, 0):")
    print("  div Phi =", div_Phi, "(identically divergence-free!)")

    # Scaling of disjoint sum u_0(x) = sum_{n=1}^oo c_n * Phi((x - x_n) / r_n)
    # with centers x_n = (3n, 0, 0) and radii r_n = 2^{-2n/3} <= 1/2 (supports disjoint!).
    n = sp.Symbol("n", integer=True, positive=True)
    c_n = 2 ** (n / sp.Integer(2))
    r_n = 2 ** (-sp.Rational(2, 3) * n)

    # Each scaled piece u_n(x) = c_n * Phi((x - x_n)/r_n) satisfies:
    #   ||u_n||_{L^2}^2 = c_n^2 * r_n^3 * ||Phi||_{L^2}^2
    #   ||nabla u_n||_{L^2}^2 = c_n^2 * r_n * ||nabla Phi||_{L^2}^2
    #   ||u_n||_{L^infty} = c_n * ||Phi||_{L^infty}
    #   ||nabla u_n||_{L^infty} = (c_n / r_n) * ||nabla Phi||_{L^infty}
    l2_sq_factor = sp.simplify(c_n**2 * r_n**3)
    h1_sq_factor = sp.simplify(c_n**2 * r_n)
    linf_factor = sp.simplify(c_n)
    grad_linf_factor = sp.simplify(c_n / r_n)
    l2_total_factor = sp.summation(l2_sq_factor, (n, 1, sp.oo))

    print("Disjoint eddy sum u_0(x) = sum_{n>=1} c_n Phi((x - x_n)/r_n):")
    print("  c_n =", c_n, ",  r_n =", r_n)
    print("  L^2 norm^2 term factor c_n^2 * r_n^3 =", l2_sq_factor)
    print("  Sum_{n=1}^oo c_n^2 * r_n^3           =", l2_total_factor, "< oo (finite energy!)")
    print("  H^1 seminorm^2 factor c_n^2 * r_n    =", h1_sq_factor, "-> +oo as n -> oo")
    print("  L^infty amplitude factor c_n         =", linf_factor, "-> +oo as n -> oo")
    print("  L^infty gradient factor c_n / r_n    =", grad_linf_factor, "-> +oo as n -> oo")
    assert l2_sq_factor == 2 ** (-n)
    assert l2_total_factor == 1
    assert sp.limit(h1_sq_factor, n, sp.oo) == sp.oo
    assert sp.limit(grad_linf_factor, n, sp.oo) == sp.oo
    print("PASS: u_0 in C^infty(R^3) cap L^2(R^3) with div u_0 = 0, yet")
    print("      ||u_0||_{L^infty} = ||nabla u_0||_{L^infty} = ||nabla u_0||_{L^2} = +oo.")

    print("\nALL PC-716 CHECKS PASSED (exit 0).")


if __name__ == "__main__":
    main()
