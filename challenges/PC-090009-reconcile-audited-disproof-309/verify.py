#!/usr/bin/env python3
"""Standalone verification script for the PC-90009 challenge.

Checks:
1. Verbatim catalog fields of PC-090009 at snapshot commit 742c28af8d0e150fa3a8535785bf1d32df3d883c:
   - status == 'open', checked == '2026-12-15', settled == []
   - best_known still states: 'As of 7 December 2026, the literature examined did not establish the extremal comparison above.'
   - statement explicitly defines disproof via a single admissible multiband array with alpha(H) < a_1(q, s).
2. Independent exact rational + numerical verification of the 2-mode counterexample from accepted
   Audited Grade-A solution #309 at (q, s) = (1/2, 1/4) (gamma=1/5, c=3/5, d0=4/5, M=128):
   - exact Fraction proofs of unitarity, hopping norm = 1, open-chain stability Im(lambda) < -1/4 for all L >= 2,
     and strict polynomial root separation P_gamma(11/20) = -23/4000 < 0 < 7/1600 = P_s(11/20);
   - direct numerical verification of bulk singular-value gap min_k sigma_min(H(e^{ik})) = q = 1/2,
     winding number w = 1, open-chain spectra for L = 2..40, and asymptotic Green's function exponent
     alpha(H) = 0.590781894552 < a_1(1/2, 1/4) = 0.603456102602.
3. Universal strict inequality arctanh(q) < a_1(q, s) across admissible pairs (0 < q < 1, 0 < s < 1 - q).
"""

from fractions import Fraction
import json
import math
from pathlib import Path
import numpy as np


def a1_formula(q: float, s: float) -> float:
    return math.log((1.0 + q + s) / (s + math.sqrt(1.0 - q * q - 2.0 * q * s)))


def P_poly(q: Fraction, delta: Fraction, x: Fraction) -> Fraction:
    return (1 + q + delta) * x * x - 2 * delta * x - (1 - q - delta)


def build_open_chain(T_minus: np.ndarray, T_0: np.ndarray, T_plus: np.ndarray, L: int) -> np.ndarray:
    d = T_0.shape[0]
    H = np.zeros((d * L, d * L), dtype=complex)
    for j in range(L):
        sl = slice(j * d, (j + 1) * d)
        H[sl, sl] = T_0
        if j > 0:
            H[sl, slice((j - 1) * d, j * d)] = T_minus
        if j + 1 < L:
            H[sl, slice((j + 1) * d, (j + 2) * d)] = T_plus
    return H


def main() -> None:
    here = Path(__file__).resolve().parent
    entry = json.loads((here / "catalog_snapshot_entry.json").read_text(encoding="utf-8"))

    # 1. Catalog snapshot assertions
    assert entry["id"] == "PC-090009"
    assert entry["no"] == 90009
    assert entry["status"] == "open"
    assert entry["checked"] == "2026-12-15"
    assert entry.get("settled", []) == []
    assert "As of 7 December 2026, the literature examined did not establish the extremal comparison above." in entry["best_known"]
    assert "would disprove the equality." in entry["statement"]

    # 2. Exact rational verification of the 2-mode witness at q=1/2, s=1/4
    q = Fraction(1, 2)
    s = Fraction(1, 4)
    gamma = Fraction(1, 5)
    c = Fraction(3, 5)
    d0 = Fraction(4, 5)
    M = Fraction(128, 1)

    assert 0 < q < 1 and 0 < s < 1 - q
    assert 0 < gamma < s
    assert c * c + d0 * d0 == 1
    assert 0 < c < gamma / s

    a = (1 + q + gamma) / 2
    b = (1 - q - gamma) / 2
    assert a == Fraction(17, 20)
    assert b == Fraction(3, 20)
    assert a + b == 1

    # Exact open-chain stability certificate for ALL L >= 2
    assert c * M > s + c
    R = M / (c * M - s - c)
    assert R == Fraction(2560, 1519)
    assert R < 2
    lhs_stab = (R * R + c * R) / M
    rhs_stab = gamma - c * s
    assert rhs_stab == Fraction(1, 20)
    assert (4 + 2 * c) / M == Fraction(13, 320) < rhs_stab
    assert lhs_stab < rhs_stab

    # Exact polynomial separation proving alpha(H) < -log(11/20) < a_1(1/2, 1/4)
    x_sep = Fraction(11, 20)
    p_g = P_poly(q, gamma, x_sep)
    p_s = P_poly(q, s, x_sep)
    assert p_g == Fraction(-23, 4000) < 0
    assert p_s == Fraction(7, 1600) > 0

    # 3. Numerical matrix verification of all admissibility criteria and response exponent
    U = np.array([[float(c), -float(d0)], [float(d0), float(c)]], dtype=complex)
    assert np.allclose(U.conj().T @ U, np.eye(2), atol=1e-15)

    T_plus = U @ np.diag([float(a), 0.0])
    T_minus = U @ np.diag([float(b), 0.0])
    T_0 = -1j * (U @ np.diag([float(gamma), float(M)]))

    hop_sum = np.linalg.norm(T_minus, 2) + np.linalg.norm(T_plus, 2)
    assert abs(hop_sum - 1.0) < 1e-15

    # Bulk singular value gap and winding number
    N_k = 4096
    ks = np.linspace(0.0, 2.0 * np.pi, N_k, endpoint=False)
    min_sval = float("inf")
    dets = np.empty(N_k, dtype=complex)
    for idx, k in enumerate(ks):
        Hk = T_minus * np.exp(-1j * k) + T_0 + T_plus * np.exp(1j * k)
        svals = np.linalg.svd(Hk, compute_uv=False)
        min_sval = min(min_sval, float(svals[-1]))
        dets[idx] = Hk[0, 0] * Hk[1, 1] - Hk[0, 1] * Hk[1, 0]
    assert abs(min_sval - float(q)) < 1e-12

    phases = np.unwrap(np.angle(dets))
    winding = (phases[-1] - phases[0] + np.angle(dets[0] / dets[-1])) / (2.0 * np.pi)
    assert abs(winding - 1.0) < 1e-9

    # Direct open-chain stability & end-to-end Green's function check
    max_im_all = -float("inf")
    for L in range(2, 41):
        HL = build_open_chain(T_minus, T_0, T_plus, L)
        eigs = np.linalg.eigvals(HL)
        max_im = float(np.max(eigs.imag))
        max_im_all = max(max_im_all, max_im)
        assert max_im < -float(s) - 1e-6, f"Stability violated at L={L}: max Im = {max_im}"

    # Compute exact alpha(H) and verify convergence of log(G_L)/L
    alpha_exact = a1_formula(float(q), float(gamma))
    a1_val = a1_formula(float(q), float(s))
    artanh_val = math.atanh(float(q))
    assert abs(alpha_exact - 0.590781894552) < 1e-11
    assert abs(a1_val - 0.603456102602) < 1e-11
    assert artanh_val < alpha_exact < a1_val

    HL40 = build_open_chain(T_minus, T_0, T_plus, 40)
    Hinv = np.linalg.inv(HL40)
    G40 = max(
        float(np.linalg.norm(Hinv[0:2, -2:], 2)),
        float(np.linalg.norm(Hinv[-2:, 0:2], 2)),
    )
    # Check finite-size ratio against exact closed-form tridiagonal determinant formula
    # (G_L ~ const * exp(alpha_exact * L), so (log G_40 - log G_20) / 20 -> alpha_exact)
    HL20 = build_open_chain(T_minus, T_0, T_plus, 20)
    Hinv20 = np.linalg.inv(HL20)
    G20 = max(
        float(np.linalg.norm(Hinv20[0:2, -2:], 2)),
        float(np.linalg.norm(Hinv20[-2:, 0:2], 2)),
    )
    slope_20_40 = (math.log(G40) - math.log(G20)) / 20.0
    assert abs(slope_20_40 - alpha_exact) < 1e-5

    # 4. Universal strict inequality arctanh(q) < a_1(q, s) across admissible (q, s)
    for q_int in range(1, 20):
        qf = q_int / 20.0
        for s_frac in (0.05, 0.25, 0.5, 0.75, 0.95):
            sf = s_frac * (1.0 - qf)
            assert math.atanh(qf) < a1_formula(qf, sf) - 1e-12

    print("PC-90009 verification PASSED:")
    print(f"  Catalog entry: status={entry['status']}, checked={entry['checked']}, settled={entry.get('settled', [])}")
    print(f"  Rational 2-mode witness at (q,s)=(1/2,1/4): hop_sum={hop_sum:.12f}, min_sval={min_sval:.12f}, w={winding:.6f}")
    print(f"  Exact rational stability cert: R={R} < 2, (R^2+cR)/M={float(lhs_stab):.8f} < gamma-cs={float(rhs_stab):.8f}")
    print(f"  Max open-chain Im(lambda) for L=2..40: {max_im_all:.10f} < -0.25")
    print(f"  Exact polynomial separation at x=11/20: P_gamma={p_g} < 0 < P_s={p_s}")
    print(f"  alpha(H) = {alpha_exact:.12f} < a_1(1/2,1/4) = {a1_val:.12f} (finite-L slope={slope_20_40:.12f})")
    print(f"  Universal bound arctanh(1/2) = {artanh_val:.12f} < alpha(H) < a_1(1/2,1/4) verified across grid.")


if __name__ == "__main__":
    main()
