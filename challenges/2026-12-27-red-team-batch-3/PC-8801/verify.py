#!/usr/bin/env python3
"""Independent verification for the PC-8801 statement-ambiguity challenge.

Demonstrates rigorously with exact rational arithmetic that replacing the MS-bar
renormalization scheme (used in Collins & Rogers, PRD 109, 016006 / arXiv:2309.03346,
and Xing, arXiv:2610.25607) by an unspecified "fixed scheme" trivializes the
yes/no sum-rule question in PC-8801:

  - Construct explicit positive collinear fragmentation functions D_u^h(z, mu)
    in MS-bar satisfying the exact momentum sum rule (= 1), electric-charge sum
    rule (= Q_u = +2/3), and baryon-number sum rule (= B_u = +1/3) with zero
    Wilson-line deficit (Delta_u^Q = Delta_u^B = 0).
  - Apply an exact perturbative Mellin-convolution scheme transformation
    D'(z, mu) = (U(., mu) * D(., mu))(z) with
        U(z, mu) = delta(1 - z) + alpha_s(mu) * c * (2 - 3 z),   c != 0.
  - Verify exact Mellin moments:
      * U^{(2)}(mu) = int_0^1 z U(z, mu) dz = 1  (momentum sum rule preserved identically!)
      * U^{(1)}(mu) = int_0^1 U(z, mu) dz = 1 + (c/2) alpha_s(mu) != 1.
  - Conclude that in the transformed scheme,
      M_u^Q(mu) = U^{(1)}(mu) * Q_u = (2/3) * (1 + (c/2) alpha_s(mu)) != Q_u,
      M_u^B(mu) = U^{(1)}(mu) * B_u = (1/3) * (1 + (c/2) alpha_s(mu)) != B_u,
    and both moments acquire nonzero RG running mu d/dmu M_u^{Q,B}(mu) != 0,
    even though the physical Wilson-line deficit is strictly zero.
"""

from fractions import Fraction


def mellin_convolution_poly(coeffs_u_reg, u_delta, coeffs_d):
    """Compute exact (U * D)(z) = int_z^1 (dx/x) U(x) D(z/x) for polynomial kernels.

    Here U(x) = u_delta * delta(1 - x) + sum_k a_k x^k,
    and  D(y) = sum_m b_m y^m.
    We verify exact Mellin factorization M_N(U * D) = M_N(U) * M_N(D) by computing
    int_0^1 z^{N-1} (U * D)(z) dz directly via Fubini / term-by-term integration:
      int_0^1 z^{N-1} int_z^1 (dx/x) x^k (z/x)^m dz
      = int_0^1 dx x^{k - m - 1} int_0^x z^{N + m - 1} dz
      = int_0^1 dx x^{k + N - 1} / (N + m)
      = 1 / ((N + k) * (N + m)).
    """
    def moment_u(n):
        return u_delta + sum(Fraction(a) / (n + k) for k, a in enumerate(coeffs_u_reg))

    def moment_d(n):
        return sum(Fraction(b) / (n + m) for m, b in enumerate(coeffs_d))

    def direct_moment_conv(n):
        val = u_delta * moment_d(n)
        for k, a in enumerate(coeffs_u_reg):
            for m, b in enumerate(coeffs_d):
                # Direct double integral over 0 < z < x < 1:
                val += Fraction(a * b, (n + k) * (n + m))
        return val

    for n in (1, 2, 3, 4):
        assert direct_moment_conv(n) == moment_u(n) * moment_d(n)
    return moment_u, moment_d, direct_moment_conv


def main():
    # Toy zero-deficit MS-bar fragmentation functions for an up quark (Q_u = 2/3, B_u = 1/3)
    # into three ordinary hadron channels:
    #   h1 = pi^+   (Q = +1, B = 0)
    #   h2 = pi^-   (Q = -1, B = 0)
    #   h3 = p      (Q = +1, B = +1)
    # Choose simple positive polynomials D_u^h(z) = c_h * (1 - z) on (0, 1):
    #   int_0^1 (1 - z) dz   = 1/2
    #   int_0^1 z (1 - z) dz = 1/6
    # Requirement:
    #   Momentum sum rule: (c1 + c2 + c3) * (1/6) = 1  => c1 + c2 + c3 = 6
    #   Charge sum rule:   (c1 - c2 + c3) * (1/2) = 2/3 => c1 - c2 + c3 = 4/3
    #   Baryon sum rule:   c3 * (1/2) = 1/3             => c3 = 2/3
    # Solving exactly: c2 = (6 - 4/3)/2 = 7/3, c1 = 6 - 7/3 - 2/3 = 3.
    c1, c2, c3 = Fraction(3, 1), Fraction(7, 3), Fraction(2, 3)
    assert c1 > 0 and c2 > 0 and c3 > 0  # strictly positive FFs on (0, 1)

    channels = [
        ("pi+", Fraction(1), Fraction(0), [c1, -c1]),
        ("pi-", Fraction(-1), Fraction(0), [c2, -c2]),
        ("p",   Fraction(1), Fraction(1), [c3, -c3]),
    ]

    # Verify exact MS-bar sum rules (momentum = 1, Q = 2/3, B = 1/3):
    mom_ms = sum(sum(Fraction(b) / (2 + m) for m, b in enumerate(poly)) for _, _, _, poly in channels)
    q_ms = sum(q * sum(Fraction(b) / (1 + m) for m, b in enumerate(poly)) for _, q, _, poly in channels)
    b_ms = sum(b_num * sum(Fraction(b) / (1 + m) for m, b in enumerate(poly)) for _, _, b_num, poly in channels)
    assert mom_ms == Fraction(1, 1)
    assert q_ms == Fraction(2, 3)
    assert b_ms == Fraction(1, 3)

    # Perturbative momentum-conserving scheme change kernel:
    #   U(z, mu) = delta(1 - z) + alpha_s(mu) * c * (2 - 3 z)
    # Check at two scales mu_1, mu_2 with alpha_s(mu_1) = 1/5, alpha_s(mu_2) = 1/10, c = 1:
    c_scheme = Fraction(1, 1)
    results = {}
    for label, alpha_s in (("mu1", Fraction(1, 5)), ("mu2", Fraction(1, 10))):
        u_reg = [2 * c_scheme * alpha_s, -3 * c_scheme * alpha_s]
        mom_prime = Fraction(0)
        q_prime = Fraction(0)
        b_prime = Fraction(0)
        for _, q, b_num, poly in channels:
            mu_fn, md_fn, conv_fn = mellin_convolution_poly(u_reg, Fraction(1), poly)
            # Verify U^(2) = 1 (momentum conserving) and U^(1) = 1 + (c/2) alpha_s != 1
            assert mu_fn(2) == Fraction(1, 1)
            assert mu_fn(1) == Fraction(1, 1) + Fraction(1, 2) * c_scheme * alpha_s
            mom_prime += conv_fn(2)
            q_prime += q * conv_fn(1)
            b_prime += b_num * conv_fn(1)
        assert mom_prime == Fraction(1, 1), "Momentum sum rule must stay exactly 1!"
        assert q_prime == Fraction(2, 3) * (1 + Fraction(1, 2) * c_scheme * alpha_s)
        assert b_prime == Fraction(1, 3) * (1 + Fraction(1, 2) * c_scheme * alpha_s)
        assert q_prime != Fraction(2, 3) and b_prime != Fraction(1, 3)
        results[label] = (alpha_s, mom_prime, q_prime, b_prime)

    # Verify non-zero scale dependence between mu1 and mu2:
    assert results["mu1"][2] != results["mu2"][2]
    assert results["mu1"][3] != results["mu2"][3]

    print(
        f"[OK] Exact MS-bar sum rules: M_mom={mom_ms}, M_Q={q_ms}, M_B={b_ms} (zero deficit)."
    )
    for label, (a_s, mp, qp, bp) in results.items():
        print(
            f"[OK] Scheme-transformed ({label}, alpha_s={a_s}): "
            f"M'_mom={mp} (exact 1), M'_Q={qp} != 2/3, M'_B={bp} != 1/3."
        )
    print(
        f"[OK] Nonzero RG running in fixed non-MS-bar scheme: "
        f"Delta M'_Q = {results['mu1'][2] - results['mu2'][2]}, "
        f"Delta M'_B = {results['mu1'][3] - results['mu2'][3]}."
    )
    print("ALL PC-8801 CHECKS PASSED.")


if __name__ == "__main__":
    main()
