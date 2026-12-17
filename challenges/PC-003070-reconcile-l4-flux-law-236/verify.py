#!/usr/bin/env python3
"""Standalone verification script for the PC-3070 challenge.

Checks:
1. Verbatim catalog fields of PC-003070 at snapshot commit 742c28af8d0e150fa3a8535785bf1d32df3d883c:
   - status == 'open'
   - still_open asks the unqualified yes/no question without carving out the formally obstructed classes
   - checker_scope IS the unit-edge 3-vertex path flux-law obstruction
   - settled already cites accepted Machine-verified L4 #236 and accepted #490.
2. Independent exact rational primal-dual verification of the 3-vertex path obstruction in #236:
   - Pair A: pA = (1/2, 1/4, 1/4) -> qA = (1/4, 1/4, 1/2), exact W2^2(pA, qA) = 1/2
   - Pair B: pB = (1/2, 1/8, 3/8) -> qB = (1/4, 1/8, 5/8), exact W2^2(pB, qB) = 3/4
   - Identical increment (-1/4, 0, 1/4) and exact two-copy flux-law transfer positivity
     proving V(B) <= V(A), contradicting 3/4 <= 1/2.
"""

from fractions import Fraction
import json
from pathlib import Path


def verify_w2_sq(p, q, plan, phi, psi, expected):
    """Exact primal-dual verification of static W2^2 on the 3-vertex path {0, 1, 2}."""
    assert sum(p) == 1 and sum(q) == 1
    assert all(x > 0 for x in p) and all(y > 0 for y in q)

    # Primal feasibility & value
    for i in range(3):
        for j in range(3):
            assert plan[i][j] >= 0
    for i in range(3):
        assert sum(plan[i][j] for j in range(3)) == p[i]
    for j in range(3):
        assert sum(plan[i][j] for i in range(3)) == q[j]
    primal_val = sum(Fraction((i - j) ** 2) * plan[i][j] for i in range(3) for j in range(3))

    # Dual feasibility & value: phi[i] + psi[j] <= (i - j)^2 for all i, j
    for i in range(3):
        for j in range(3):
            assert phi[i] + psi[j] <= Fraction((i - j) ** 2)
    dual_val = sum(phi[i] * p[i] for i in range(3)) + sum(psi[j] * q[j] for j in range(3))

    assert primal_val == dual_val == expected
    return primal_val


def main() -> None:
    here = Path(__file__).resolve().parent
    entry = json.loads((here / "catalog_snapshot_entry.json").read_text(encoding="utf-8"))

    # 1. Catalog snapshot assertions
    assert entry["id"] == "PC-003070"
    assert entry["no"] == 3070
    assert entry["status"] == "open"
    assert entry["still_open"] == (
        "Can the squared distance be obtained as the optimum of a thermodynamic cost "
        "defined from dissipation and kinetic observables of these processes?"
    )
    assert "or establish an obstruction for a specified physically motivated class of costs" in entry["statement"]
    assert "unit-edge three-vertex path" in entry["checker_scope"]
    settled_urls = [s.get("url", "") for s in entry.get("settled", [])]
    assert any(u.endswith("/issues/236") for u in settled_urls)
    assert any(u.endswith("/issues/490") for u in settled_urls)

    # 2. Exact rational verification of #236's two-copy obstruction
    pA = [Fraction(1, 2), Fraction(1, 4), Fraction(1, 4)]
    qA = [Fraction(1, 4), Fraction(1, 4), Fraction(1, 2)]
    pB = [Fraction(1, 2), Fraction(1, 8), Fraction(3, 8)]
    qB = [Fraction(1, 4), Fraction(1, 8), Fraction(5, 8)]

    deltaA = [qA[i] - pA[i] for i in range(3)]
    deltaB = [qB[i] - pB[i] for i in range(3)]
    assert deltaA == deltaB == [Fraction(-1, 4), Fraction(0), Fraction(1, 4)]

    # Pair A optimal coupling: move 1/4 from 0->1 and 1/4 from 1->2 (cost 1/4*1 + 1/4*1 = 1/2)
    # Dual potentials: phi = (2, 1, 0), psi = (-2, -1, 0) -> phi_i + psi_j = j - i <= (i - j)^2
    # Wait: check dual for (0->1, 1->2): phi=(0, -1, -2), psi=(0, 1, 2)? Let's check phi_i + psi_j = j - i:
    # For j-i = 0: 0 <= 0; j-i = 1: 1 <= 1; j-i = 2: 2 <= 4; j-i < 0: negative <= positive!
    # Dual value = sum (-i) p_i + sum j q_j = (q_1 + 2 q_2) - (p_1 + 2 p_2) = (1/4 + 1) - (1/4 + 1/2) = 1/2!
    planA = [
        [Fraction(1, 4), Fraction(1, 4), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(1, 4)],
        [Fraction(0), Fraction(0), Fraction(1, 4)],
    ]
    phiA = [Fraction(0), Fraction(-1), Fraction(-2)]
    psiA = [Fraction(0), Fraction(1), Fraction(2)]
    w2A = verify_w2_sq(pA, qA, planA, phiA, psiA, Fraction(1, 2))

    # Pair B optimal coupling: move 1/8 from 0->1, 1/8 from 0->2, 1/8 from 1->2
    # Cost = 1/8*1 + 1/8*4 + 1/8*1 = 6/8 = 3/4.
    # Dual potentials: phi = (0, -2, -4)? Check: phi_0 + psi_2 = 4, phi_0 + psi_1 = 1, phi_1 + psi_2 = 1:
    # Let phi = (0, -2, -4)? No, if phi = (0, -3/2, ...): try phi = (0, -2, -4), psi = (0, 1, 4)?
    # Check i=1,j=2: -2+4 = 2 > 1 (infeasible!).
    # Solve tight dual equations for support (0,0), (0,1), (0,2), (1,2), (2,2):
    # phi0+psi0=0, phi0+psi1=1, phi0+psi2=4, phi1+psi2=1, phi2+psi2=0 =>
    # phi = (0, -3, -4), psi = (0, 1, 4)!
    # Check all pairs: (1,0):-3<=1, (1,1):-2<=0, (1,2):1<=1, (2,0):-4<=4, (2,1):-3<=1, (2,2):0<=0!
    # Dual value = (-3)(1/8) + (-4)(3/8) + 1(1/8) + 4(5/8) = (-3 - 12 + 1 + 20)/8 = 6/8 = 3/4!
    planB = [
        [Fraction(1, 4), Fraction(1, 8), Fraction(1, 8)],
        [Fraction(0), Fraction(0), Fraction(1, 8)],
        [Fraction(0), Fraction(0), Fraction(3, 8)],
    ]
    phiB = [Fraction(0), Fraction(-3), Fraction(-4)]
    psiB = [Fraction(0), Fraction(1), Fraction(4)]
    w2B = verify_w2_sq(pB, qB, planB, phiB, psiB, Fraction(3, 4))

    assert w2B > w2A

    # Two-copy flux-law transfer positivity margins:
    # For any admissible A protocol m_A(t) = pA + F(t) > 0 with F(tau) = delta:
    # First half t in [0, tau/2]: m_B(t) = pB + F(2t)/2 = m_A(2t)/2 + (pB - pA/2)
    # Second half t in [tau/2, tau]: m_B(t) = pB + delta/2 + F(2t - tau)/2 = m_A(2t - tau)/2 + (pB + delta/2 - pA/2)
    margin_half1 = [pB[i] - pA[i] / 2 for i in range(3)]
    margin_half2 = [pB[i] + deltaA[i] / 2 - pA[i] / 2 for i in range(3)]
    assert margin_half1 == [Fraction(1, 4), Fraction(0), Fraction(1, 4)]
    assert margin_half2 == [Fraction(1, 8), Fraction(0), Fraction(3, 8)]
    assert all(x >= 0 for x in margin_half1)
    assert all(x >= 0 for x in margin_half2)

    print("PC-3070 verification PASSED:")
    print(f"  Catalog entry: status={entry['status']}, still_open is unqualified yes/no question")
    print(f"  Exact primal-dual Kantorovich values: W2^2(pA, qA) = {w2A}, W2^2(pB, qB) = {w2B}")
    print(f"  Two-copy positivity margins: half1={margin_half1} >= 0, half2={margin_half2} >= 0")
    print(f"  Flux-law transfer yields V(B) <= V(A), contradicting W2^2(B) = {w2B} > {w2A} = W2^2(A).")


if __name__ == "__main__":
    main()
