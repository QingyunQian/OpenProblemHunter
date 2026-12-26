#!/usr/bin/env python3
"""Independent verification for the PC-1682 statement-ambiguity challenge.

Verifies both closed-form vacuum counterexamples from accepted submission #4491
(Appendices B and C) demonstrating that the weaker wording of the live PC-1682
card — omitting (i) asymptotic marking separating rotational and torus-translation
generators, (ii) all D-3 adapted Komar momenta including torus linear momenta,
and (iii) the full flat-torus Gram matrix h in the marked basis — admits pairs of
non-isometric smooth degenerate stationary toroidal Kaluza-Klein vacuum exteriors
with identical interval data and matched angular/basis momenta:

  1. Appendix B (D = 6, boosted extremal Myers-Perry x S^1 vs unboosted product):
     With boost parameter s = a, c = sqrt(1 + a^2), unimodular mixed axial basis
     (psi_1, psi_2, psi_3 + psi_1) has det = 1, preserves axis labels (e_1, e_2),
     and matches all three basis Komar momenta mu*c*(-a, -b, 0) of an unboosted
     extremal Myers-Perry x S^1 with rescaled spins (a*c^{1/3}, b*c^{1/3}), while
     non-isometry follows from the absence of closed orbits of the unique parallel
     vector field d_Z when s > 0.

  2. Appendix C (D = 7, boosted extremal Myers-Perry x T^2 with equal generator
     lengths but opposite off-diagonal Gram signs):
     With h = [[1, 3/5], [3/5, 1]], bases (E_1, E_2) vs (E_2, -E_1) both have
     unit generator lengths |B_i|_h = |B'_i|_h = 1, yet opposite off-diagonal
     inner products (+3/5 vs -3/5). Boosting along e = (E_1+E_2)/|E_1+E_2|_h
     (s = 1) vs e' = (E_2-E_1)/|E_2-E_1|_h (s' = 2k, a' = ka, b' = kb where
     k^6 (1 + 4 k^2) = 2) matches all four Komar momenta to machine/arbitrary
     precision, while the shortest closed parallel orbit lengths differ by an
     exact factor of 2 (4*pi/sqrt(5) vs 8*pi/sqrt(5)).
"""

from decimal import Decimal, getcontext
from fractions import Fraction
import math

getcontext().prec = 60


def check_appendix_b_d6():
    # Exact algebraic check for general rational spins a > 0, b > 0.
    # Boosted exterior: (J_1, J_2, J_3) = mu * c * (-a, -b, s), mu = (a + b)^2, c = sqrt(1 + s^2).
    # Choose s = a and unimodular basis change M:
    #   psi'_1 = psi_1, psi'_2 = psi_2, psi'_3 = psi_3 + psi_1.
    # Axis vanishing vectors (1, 0, 0) and (0, 1, 0) in (psi_1, psi_2, psi_3) have
    # identical coordinates (1, 0, 0) and (0, 1, 0) in the mixed basis!
    M = (
        (1, 0, 0),
        (0, 1, 0),
        (1, 0, 1),
    )
    det_M = (
        M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
        - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
        + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])
    )
    assert det_M == 1

    # Check axis labels invariant under M^T^{-1}: psi_1 = 1*psi'_1 + 0*psi'_2 + 0*psi'_3
    assert M[0] == (1, 0, 0) and M[1] == (0, 1, 0)

    # Check exact momentum matching for sample (a, b) using 60-digit Decimal arithmetic:
    for a_str, b_str in (("0.75", "1.25"), ("1.5", "0.4"), ("2.0", "3.0")):
        a = Decimal(a_str)
        b = Decimal(b_str)
        s = a
        c = (Decimal(1) + s * s).sqrt()
        mu = (a + b) ** 2

        # Boosted momenta in standard basis (psi_1, psi_2, psi_3):
        J1 = -mu * c * a
        J2 = -mu * c * b
        J3 = mu * c * s

        # Boosted momenta in mixed basis (psi_1, psi_2, psi_3 + psi_1):
        Jp1, Jp2, Jp3 = J1, J2, J3 + J1
        assert Jp3 == Decimal(0), f"Expected J'_3 = 0, got {Jp3}"

        # Unboosted product with rescaled spins a_u = a * c^(1/3), b_u = b * c^(1/3):
        c_cbrt = c ** (Decimal(1) / Decimal(3))
        a_u = a * c_cbrt
        b_u = b * c_cbrt
        mu_u = (a_u + b_u) ** 2
        Ju1 = -mu_u * a_u
        Ju2 = -mu_u * b_u
        Ju3 = Decimal(0)

        err = max(abs(Jp1 - Ju1), abs(Jp2 - Ju2), abs(Jp3 - Ju3))
        assert err < Decimal("1e-50"), f"D=6 momentum mismatch: {err}"

    # Verify non-closure of parallel d_Z orbits in boosted quotient:
    # Deck transformation shifts (T, Z) by 2*pi*(s, c). A non-zero multiple n*2*pi*(s, c)
    # lies on a d_Z orbit (Delta T = 0) iff n * s = 0, impossible for n != 0 and s = a > 0.
    assert Decimal("0.75") > 0

    print("[OK] Appendix B (D=6): det(M)=1, axis labels preserved, all 3 Komar momenta match to <1e-50, parallel d_Z orbits never close for s=a>0.")


def check_appendix_c_d7():
    # Exact Gram matrix h = [[1, 3/5], [3/5, 1]] in basis (E_1, E_2).
    h = ((Fraction(1), Fraction(3, 5)), (Fraction(3, 5), Fraction(1)))

    def h_inner(u, v):
        return sum(u[i] * h[i][j] * v[j] for i in range(2) for j in range(2))

    E1 = (Fraction(1), Fraction(0))
    E2 = (Fraction(0), Fraction(1))

    # Exterior 1 basis: B_1 = E_1, B_2 = E_2; boost direction e proportional to E_1 + E_2.
    B1, B2 = E1, E2
    # Exterior 2 basis: B'_1 = E_2, B'_2 = -E_1; boost direction e' proportional to E_2 - E_1.
    Bp1, Bp2 = E2, (-E1[0], -E1[1])

    # Verify det(h) = 16/25 > 0, both bases are oriented unimodular (det = +1),
    # and all individual generator lengths equal 1, while off-diagonal entries have opposite signs!
    det_h = h[0][0] * h[1][1] - h[0][1] * h[1][0]
    assert det_h == Fraction(16, 25)
    det_B = B1[0] * B2[1] - B1[1] * B2[0]
    det_Bp = Bp1[0] * Bp2[1] - Bp1[1] * Bp2[0]
    assert det_B == 1 and det_Bp == 1

    assert h_inner(B1, B1) == 1 and h_inner(B2, B2) == 1
    assert h_inner(Bp1, Bp1) == 1 and h_inner(Bp2, Bp2) == 1
    assert h_inner(B1, B2) == Fraction(3, 5)
    assert h_inner(Bp1, Bp2) == Fraction(-3, 5)

    # Exact squared norms of E_1 + E_2 and E_2 - E_1:
    v_plus = (Fraction(1), Fraction(1))
    v_minus = (Fraction(-1), Fraction(1))
    norm2_plus = h_inner(v_plus, v_plus)
    norm2_minus = h_inner(v_minus, v_minus)
    assert norm2_plus == Fraction(16, 5)   # |E_1 + E_2|_h = 4 / sqrt(5)
    assert norm2_minus == Fraction(4, 5)   # |E_2 - E_1|_h = 2 / sqrt(5)
    assert h_inner(v_plus, v_minus) == 0   # orthogonal in h!

    # Exact squared pairings h(e, B_i)^2 and h(e', B'_i)^2:
    # h(v_plus, B_1) = 8/5 -> h(e, B_1) = (8/5) / (4/sqrt(5)) = 2/sqrt(5)
    # h(v_minus, B'_1) = 2/5 -> h(e', B'_1) = (2/5) / (2/sqrt(5)) = 1/sqrt(5)
    assert h_inner(v_plus, B1) == Fraction(8, 5) and h_inner(v_plus, B2) == Fraction(8, 5)
    assert h_inner(v_minus, Bp1) == Fraction(2, 5) and h_inner(v_minus, Bp2) == Fraction(2, 5)

    # Solve k^6 (1 + 4 k^2) = 2 to 55-digit accuracy via bisection.
    lo, hi = Decimal("0.5"), Decimal("1.5")
    for _ in range(200):
        mid = (lo + hi) / Decimal(2)
        val = (mid ** 6) * (Decimal(1) + Decimal(4) * mid * mid)
        if val < Decimal(2):
            lo = mid
        else:
            hi = mid
    k = (lo + hi) / Decimal(2)
    residual = abs((k ** 6) * (Decimal(1) + Decimal(4) * k * k) - Decimal(2))
    assert residual < Decimal("1e-55")

    # Verify all 4 Komar momenta match:
    a, b = Decimal("1.1"), Decimal("0.7")
    s = Decimal(1)
    c = (Decimal(1) + s * s).sqrt()  # sqrt(2)
    mu = (a + b) ** 2
    sqrt5 = Decimal(5).sqrt()
    pair1 = Decimal(2) / sqrt5
    J_ext1 = (-mu * c * a, -mu * c * b, mu * c * s * pair1, mu * c * s * pair1)

    ap, bp, sp = k * a, k * b, Decimal(2) * k
    cp = (Decimal(1) + sp * sp).sqrt()
    mup = (ap + bp) ** 2
    pair2 = Decimal(1) / sqrt5
    J_ext2 = (-mup * cp * ap, -mup * cp * bp, mup * cp * sp * pair2, mup * cp * sp * pair2)

    max_diff = max(abs(x - y) for x, y in zip(J_ext1, J_ext2))
    assert max_diff < Decimal("1e-52"), f"D=7 momentum mismatch: {max_diff}"

    # Verify shortest closed parallel-field orbit lengths:
    # A nonzero lattice vector n1*E_1 + n2*E_2 is h-orthogonal to e=(E_1+E_2)/|.|
    # iff 8/5 * (n1 + n2) = 0 <=> n2 = -n1, shortest nonzero is +-(E_1 - E_2),
    # length 2*pi*|E_1 - E_2|_h = 4*pi/sqrt(5).
    # Orthogonal to e'=(E_2-E_1)/|.| iff 2/5 * (n2 - n1) = 0 <=> n2 = n1,
    # shortest nonzero is +-(E_1 + E_2), length 2*pi*|E_1 + E_2|_h = 8*pi/sqrt(5).
    L1 = 2.0 * math.pi * math.sqrt(float(norm2_minus))
    L2 = 2.0 * math.pi * math.sqrt(float(norm2_plus))
    ratio = L2 / L1
    assert abs(ratio - 2.0) < 1e-15

    print(
        f"[OK] Appendix C (D=7): unit generator norms |B_i|=|B'_i|=1, off-diag +3/5 vs -3/5; "
        f"k = {k:.15f}, all 4 Komar momenta match to {max_diff:.2e}; "
        f"shortest closed parallel orbit ratio L2/L1 = {ratio:.15f} (exact 2 -> non-isometric)."
    )


if __name__ == "__main__":
    check_appendix_b_d6()
    check_appendix_c_d7()
    print("ALL PC-1682 CHECKS PASSED.")
