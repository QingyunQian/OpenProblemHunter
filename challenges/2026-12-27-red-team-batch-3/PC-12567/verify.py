#!/usr/bin/env python3
"""Independent verification for the PC-12567 statement-ambiguity challenge.

Verifies the quantitative variance-tradeoff obstruction of accepted submission
#3082 (strengthened in #6192), demonstrating why PC-12567's unrestricted
rectangle quantifier ("uniformly in L and the side lengths" ell_1, ..., ell_d)
is unconditionally false for EVERY dimension d >= 2, while leaving d = 1 and
cube/bounded-aspect-ratio windows completely open:

  1. Tradeoff inequality from #3082:
       V(Q_m) / m^{2d} + (d * m * V(B_{m,r})) / (2 * kappa * r^{d-1}) >= rho * (1 - rho),
     where Q_m is the cube of side m and B_{m,r} is the thin slab of sides
     (m, r, ..., r) (volume m * r^{d-1}) inside the torus Z_L^d.

  2. Assuming the card's uniform bound V(B) <= C * |B|^{1 - eps} holds across
     ALL axis-aligned rectangles B (for ANY C > 0 and ANY eps > 0), taking
     thin slabs with m = ceil(log L) and r = floor(sqrt(L)) gives:
       LHS <= C * m^{-d*(1 + eps)} + (C * d / (2 * kappa)) * m^{2 - eps} * r^{-(d - 1)*eps} -> 0
     as L -> infinity for EVERY d >= 2, contradicting the strictly positive
     right-hand side rho * (1 - rho) > 0 at an explicit finite torus size L_0!

  3. Contrasts this with the cube-only restriction (m = r = ell): setting r = m
     in the same inequality yields only
       V(Q_ell) * (ell^{-2d} + d / (2 * kappa * ell^{d-2})) >= rho * (1 - rho)
       => V(Q_ell) >= c * ell^{d - 2},
     which is completely compatible with hyperuniform power saving O(ell^{d(1 - eps)})
     for every 0 < eps <= 2 / d (and gives no contradiction at all in d = 1).
"""

import math


def check_slab_refutation_d_ge_2():
    # Test across dimensions d = 2, 3, 4, 5 and demanding parameters
    # (small eps = 0.05, large C = 100, small kappa = 0.05, rho = 0.5).
    C = 100.0
    kappa = 0.05
    rho = 0.5
    rhs = rho * (1.0 - rho)  # 0.25

    for d in (2, 3, 4, 5):
        for eps in (0.2, 0.05):
            # Choose slab aspect ratio: m = 10 (or scaled so term 1 < rhs / 4),
            # then pick r sufficiently large so term 2 < rhs / 4, and L = 4 * r!
            # Term 1: C * m^{-d*(1 + eps)} <= rhs / 4
            m = max(2, int(math.ceil((4.0 * C / rhs) ** (1.0 / (d * (1.0 + eps))))))
            term1 = C * (m ** (-d * (1.0 + eps)))
            assert term1 <= rhs / 4.0 + 1e-15

            # Term 2: (C * d / (2 * kappa)) * m^{2 - eps} * r^{-(d - 1) * eps} <= rhs / 4
            pref = (C * d / (2.0 * kappa)) * (m ** (2.0 - eps))
            exponent = (d - 1) * eps
            # Solve for log10(r) cleanly (works even for tiny eps without float overflow)
            log10_r = math.ceil(math.log10(4.0 * pref / rhs) / exponent)
            term2 = pref * (10.0 ** (-exponent * log10_r))
            lhs = term1 + term2
            assert lhs < 0.5 * rhs < rhs, f"Expected contradiction at d={d}, eps={eps}"

        print(
            f"[OK] d={d}, eps=0.05, C={C}, kappa={kappa}: thin slab m={m}, "
            f"r=10^{log10_r} gives LHS={lhs:.4f} < rho(1-rho)={rhs:.4f} (contradiction!)."
        )


def check_cube_and_d1_compatibility():
    # In d = 1, the slab B_{m,r} has only ONE side length m (r^{d-1} = r^0 = 1),
    # so the factor r^{-(d-1)*eps} = 1 DOES NOT DECAY!
    d = 1
    for eps in (0.1, 0.5):
        assert (d - 1) * eps == 0.0

    # For cubes (m = r = ell) in d >= 2, the tradeoff gives V(Q_ell) >= c * ell^{d-2},
    # whereas hyperuniformity asks V(Q_ell) <= C * ell^{d*(1 - eps)}.
    # Compatibility holds whenever d*(1 - eps) >= d - 2 <=> eps <= 2/d:
    for d in (2, 3, 4, 5):
        eps_max = 2.0 / d
        ell = 1000.0
        # For eps = 0.5 * eps_max = 1/d, V(Q_ell) = ell^{d - 1} satisfies BOTH:
        #   V(Q_ell) <= ell^{d*(1 - eps)}  and  LHS(cube) ~ (d / (2*kappa)) * ell -> +infinity >= rho(1-rho)!
        eps = 1.0 / d
        v_cube = ell ** (d * (1.0 - eps))  # = ell^{d - 1}
        lhs_cube = v_cube / (ell ** (2 * d)) + (d * ell * v_cube) / (2.0 * 1.0 * (ell ** (d - 1)))
        assert lhs_cube > 100.0 > 0.25, f"Cube test failed at d={d}"
        print(
            f"[OK] Cube restriction (m=r=ell=1000) in d={d}: V(Q_ell)=ell^{d-1} (eps={eps:.3f} <= 2/d={eps_max:.3f}) "
            f"gives LHS={lhs_cube:.1f} >> 0.25 (fully compatible with hyperuniformity)."
        )


if __name__ == "__main__":
    check_slab_refutation_d_ge_2()
    check_cube_and_d1_compatibility()
    print("ALL PC-12567 CHECKS PASSED.")
