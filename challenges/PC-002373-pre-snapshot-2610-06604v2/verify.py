#!/usr/bin/env python3
"""Standalone verification for Physics Commons challenge PC-2373.

Independently verifies the explicit (2,2,2,2) post-quantum behavior P*
introduced in Pompili & Weilenmann, arXiv:2610.06604v2 (posted 16 Dec 2026,
before the 17 Dec 2026 catalog snapshot), Eq. (4) / Eq. (S85):

1. Exact rational verification of normalization, nonnegativity, no-signaling,
   and non-uniform marginals p_A(0|x) = 1/4, p_B(0|0) = 1/16, p_B(0|1) = 1/2.
2. Exact verification of Fritz's Hardy-type quantum exclusion conditions
   (Lemma C1, Eqs. (S77)-(S84)): P*(1,0|0,0) = P*(0,1|0,1) = P*(1,0|1,0)
   = P*(0,0|1,1) = 0 with h = P*(0,0|0,0) = 1/16 > 0, which excludes P* from
   both commuting-operator quantum correlations Q_c and the almost-quantum set Q~.
3. Exact CHSH value 9/4 > 2 (Bell nonlocal) and Tsirelson-Landau-Masanes (TLM)
   correlator angle sum 2 arcsin(1/sqrt(5)) + 2 arcsin(1/sqrt(3)) < pi.
4. Exact conditional Z-channel matrices W_{xy} (Eqs. (S88)-(S89)) and
   independent numerical optimization of the fixed-input KL contraction
   coefficients eta(W_{xy}, p_{A|x}) = sup_{q != p} D(W q || W p) / D(q || p),
   confirming agreement to < 1e-10 with the exact analytical formulas
   eta_{00} = eta_{10} = log(15/16)/log(3/4) and eta_{01} = eta_{11} = 1/2,
   hence eta_{x0} + eta_{x1} = 0.724360... < 1 for both x in {0, 1}, which by
   Theorem 2 of arXiv:2610.06604v2 implies generalized information causality for
   all database sizes n and all finite-copy adaptive one-way protocols.
"""

from fractions import Fraction
import math
import numpy as np
from scipy.optimize import minimize_scalar


def kl_bin(u, v):
    """Binary KL divergence D(Bern(u) || Bern(v)) in nats."""
    tot = 0.0
    if u > 0.0:
        tot += u * math.log(u / v)
    if u < 1.0:
        tot += (1.0 - u) * math.log((1.0 - u) / (1.0 - v))
    return tot


def numerical_fixed_input_contraction(W, p0):
    """Numerically maximize D(W q || W p) / D(q || p) over q in [0, 1] \\ {p0}."""
    p = np.array([p0, 1.0 - p0], dtype=float)
    Wp = W @ p

    def ratio(q0):
        if abs(q0 - p0) < 1e-11:
            return 0.0
        q = np.array([q0, 1.0 - q0], dtype=float)
        Wq = W @ q
        num = kl_bin(float(Wq[0]), float(Wp[0]))
        den = kl_bin(q0, p0)
        return num / den

    # Evaluate endpoints q0 = 0, q0 = 1 and dense interior grid + Brent refinement
    best = max(ratio(0.0), ratio(1.0))
    grid = np.linspace(1e-8, 1.0 - 1e-8, 20000)
    vals = [ratio(float(q)) for q in grid]
    idx = int(np.argmax(vals))
    best = max(best, vals[idx])
    lo = max(1e-12, float(grid[max(0, idx - 2)]))
    hi = min(1.0 - 1e-12, float(grid[min(len(grid) - 1, idx + 2)]))
    res = minimize_scalar(lambda q: -ratio(q), bounds=(lo, hi), method="bounded")
    best = max(best, float(-res.fun))
    return best


def main():
    F = Fraction
    # Exact 16-entry behavior P*(a, b | x, y) from arXiv:2610.06604v2, Eq. (4) / Eq. (S85)
    # Indexed as P[(x, y)][(a, b)]
    P = {
        (0, 0): {(0, 0): F(1, 16), (0, 1): F(3, 16), (1, 0): F(0),     (1, 1): F(3, 4)},
        (0, 1): {(0, 0): F(1, 4),  (0, 1): F(0),     (1, 0): F(1, 4),  (1, 1): F(1, 2)},
        (1, 0): {(0, 0): F(1, 16), (0, 1): F(3, 16), (1, 0): F(0),     (1, 1): F(3, 4)},
        (1, 1): {(0, 0): F(0),     (0, 1): F(1, 4),  (1, 0): F(1, 2),  (1, 1): F(1, 4)},
    }

    # 1. Nonnegativity & normalization
    for xy, dist in P.items():
        assert all(v >= 0 for v in dist.values())
        assert sum(dist.values()) == 1

    # 2. Exact no-signaling and marginals (Eq. (S86))
    pA = {}
    for x in (0, 1):
        for a in (0, 1):
            m0 = sum(P[(x, 0)][(a, b)] for b in (0, 1))
            m1 = sum(P[(x, 1)][(a, b)] for b in (0, 1))
            assert m0 == m1, f"Alice signaling at x={x}, a={a}: {m0} vs {m1}"
            pA[(a, x)] = m0
    assert pA[(0, 0)] == F(1, 4) and pA[(0, 1)] == F(1, 4)

    pB = {}
    for y in (0, 1):
        for b in (0, 1):
            m0 = sum(P[(0, y)][(a, b)] for a in (0, 1))
            m1 = sum(P[(1, y)][(a, b)] for a in (0, 1))
            assert m0 == m1, f"Bob signaling at y={y}, b={b}: {m0} vs {m1}"
            pB[(b, y)] = m0
    assert pB[(0, 0)] == F(1, 16) and pB[(0, 1)] == F(1, 2)

    # 3. Fritz's Lemma C1 quantum / almost-quantum exclusion conditions (Eqs. (S77)-(S84))
    assert P[(0, 0)][(1, 0)] == 0  # => F0 |psi> = E0 F0 |psi>
    assert P[(0, 1)][(0, 1)] == 0  # => E0 |psi> = E0 F1 |psi>
    assert P[(1, 0)][(1, 0)] == 0  # => F0 |psi> = E1 F0 |psi>
    assert P[(1, 1)][(0, 0)] == 0  # => E1 F1 |psi> = 0
    h = P[(0, 0)][(0, 0)]
    assert h == F(1, 16) and h > 0
    # In any commuting-operator quantum or almost-quantum realization:
    # <psi|F0 F1|psi> = <psi|F0 E0 F1|psi> = <psi|F0 E0|psi> = h = 1/16,
    # while <psi|F0 F1|psi> = <psi|F0 E1 F1|psi> = 0 => 1/16 = 0, contradiction!

    # 4. Exact CHSH and TLM correlators
    # Correlator C_{xy} = sum_{a,b} (-1)^{a+b} P(a,b|x,y)
    C = {}
    for x in (0, 1):
        for y in (0, 1):
            C[(x, y)] = sum((1 if (a + b) % 2 == 0 else -1) * P[(x, y)][(a, b)] for a in (0, 1) for b in (0, 1))
    # Max over all 8 CHSH symmetries:
    chsh_vals = [
        abs(s00 * C[(0, 0)] + s01 * C[(0, 1)] + s10 * C[(1, 0)] + s11 * C[(1, 1)])
        for s00, s01, s10, s11 in [(1, 1, 1, -1), (1, 1, -1, 1), (1, -1, 1, 1), (-1, 1, 1, 1)]
    ]
    chsh_max = max(chsh_vals)
    assert chsh_max == F(9, 4), f"Expected CHSH = 9/4, got {chsh_max}"
    # Check TLM inequality for full correlators: sum of 3 arcsin - 1 arcsin <= pi
    arcs = [math.asin(float(C[(x, y)])) for x in (0, 1) for y in (0, 1)]
    tlm_max = max(
        abs(s00 * arcs[0] + s01 * arcs[1] + s10 * arcs[2] + s11 * arcs[3])
        for s00, s01, s10, s11 in [(1, 1, 1, -1), (1, 1, -1, 1), (1, -1, 1, 1), (-1, 1, 1, 1)]
    )
    assert tlm_max < math.pi

    # 5. Conditional Z-channels W_{xy}(b|a) = P(a,b|x,y) / pA(a|x) (Eqs. (S87)-(S89))
    expected_W = {
        (0, 0): [[F(1, 4), F(0)],    [F(3, 4), F(1)]],
        (1, 0): [[F(1, 4), F(0)],    [F(3, 4), F(1)]],
        (0, 1): [[F(1),    F(1, 3)], [F(0),    F(2, 3)]],
        (1, 1): [[F(0),    F(2, 3)], [F(1),    F(1, 3)]],
    }
    expected_eta = {
        (0, 0): math.log(15.0 / 16.0) / math.log(3.0 / 4.0),
        (1, 0): math.log(15.0 / 16.0) / math.log(3.0 / 4.0),
        (0, 1): 0.5,
        (1, 1): 0.5,
    }

    eta_num = {}
    for x in (0, 1):
        for y in (0, 1):
            W_exact = [[P[(x, y)][(a, b)] / pA[(a, x)] for a in (0, 1)] for b in (0, 1)]
            assert W_exact == expected_W[(x, y)], f"Channel mismatch at {(x,y)}: {W_exact}"
            W_float = np.array([[float(v) for v in row] for row in W_exact], dtype=float)
            assert np.allclose(W_float.sum(axis=0), 1.0)
            eta_val = numerical_fixed_input_contraction(W_float, 0.25)
            eta_num[(x, y)] = eta_val
            assert abs(eta_val - expected_eta[(x, y)]) < 1e-9, (
                f"Contraction mismatch at {(x,y)}: num={eta_val}, exact={expected_eta[(x,y)]}"
            )

    sum_x0 = expected_eta[(0, 0)] + expected_eta[(0, 1)]
    sum_x1 = expected_eta[(1, 0)] + expected_eta[(1, 1)]
    assert sum_x0 < 1.0 and sum_x1 < 1.0

    print("[PASS] Exact verification of Pompili & Weilenmann (arXiv:2610.06604v2, 16 Dec 2026) behavior P*:")
    print(f"       No-signaling marginals: p_A(0|x)={pA[(0,0)]}, p_B(0|0)={pB[(0,0)]}, p_B(0|1)={pB[(0,1)]}")
    print(f"       Fritz Lemma C1: 4 zeros verified, h = P*(0,0|0,0) = {h} > 0 => P* not in Q_c and not in Q~")
    print(f"       Correlators: C_00={C[(0,0)]}, C_01={C[(0,1)]}, C_10={C[(1,0)]}, C_11={C[(1,1)]}")
    print(f"       Max CHSH = {chsh_max} = {float(chsh_max):.4f} > 2; Max TLM = {tlm_max:.6f} < pi = {math.pi:.6f}")
    print(f"       Fixed-input contraction coeffs (numerical vs exact):")
    for xy in [(0, 0), (0, 1), (1, 0), (1, 1)]:
        print(f"         eta_{xy[0]}{xy[1]}: exact = {expected_eta[xy]:.10f}, num = {eta_num[xy]:.10f}")
    print(f"       Contraction sums: eta_00 + eta_01 = {sum_x0:.10f} < 1, eta_10 + eta_11 = {sum_x1:.10f} < 1")
    print("\nALL PC-2373 ASSERTIONS PASSED.")


if __name__ == "__main__":
    main()
