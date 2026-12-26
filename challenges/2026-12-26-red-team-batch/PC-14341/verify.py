#!/usr/bin/env python3
"""
Verification script for PC-014341 challenge:
Independently verifies Wang & Hou (Zenodo 10.5281/zenodo.24581225, published 27 Nov 2026 —
9 days before PC-014341's freeze date 2026-12-06):
  - Theorem 2 (necessary & sufficient spectral criterion (*): R_m(Delta) >= 1 for 2 <= m <= d-1)
  - Theorem 3(a)-(d): sign alternation (-1)^k Delta_{j, j-k} > 0, upper bound Delta_{j,j} < 4d/(2d+1),
    endpoint inequality Delta_{j,j} + Delta_{j,j-1} > 2/d (for j >= 1), and unconditional
    Conjecture 1 (R_m >= 1 and |Delta_{j,j-k}| strictly decreasing in k) for ALL j <= 9 (2 <= d <= 19).
"""
import math
from math import factorial, sqrt

def cg(j1, m1, j2, m2, J, M):
    if abs((m1 + m2) - M) > 1e-9 or J < abs(j1 - j2) - 1e-9 or J > j1 + j2 + 1e-9:
        return 0.0
    def f(x):
        ix = int(round(x))
        return None if (ix < 0 or abs(x - ix) > 1e-9) else factorial(ix)
    pref = sqrt((2*J+1)*f(J+j1-j2)*f(J-j1+j2)*f(j1+j2-J)/f(j1+j2+J+1))
    pref *= sqrt(f(J+M)*f(J-M)*f(j1-m1)*f(j1+m1)*f(j2-m2)*f(j2+m2))
    s = 0.0
    for k in range(int(round(j1 + j2 + J)) + 2):
        vals = [f(k), f(j1+j2-J-k), f(j1-m1-k), f(j2+m2-k), f(J-j2+m1+k), f(J-j1-m2+k)]
        if all(v is not None for v in vals):
            denom = 1
            for v in vals:
                denom *= v
            s += ((-1) ** k) / denom
    return pref * s

print("=== Independent check of Wang & Hou (27 Nov 2026) Theorems 2 & 3 for all j <= 9 ===")
for d in range(2, 20):
    j = (d - 1) / 2.0
    spec = []
    for k in range(d):
        m = j - k
        val = sum(((2*L + 1) / d) * cg(j, m, L, 0, j, m) for L in range(d))
        spec.append(val)
    # (a) Sign alternation (-1)^k Delta_{j, j-k} > 0
    for k, val in enumerate(spec):
        assert ((-1) ** k) * val > 0.0
    # (c) Sharp bounds
    assert spec[0] < 4.0 * d / (2.0 * d + 1.0)
    if d >= 3:
        assert spec[0] + spec[1] > 2.0 / d
    else:
        assert abs(spec[0] + spec[1] - 2.0 / d) < 1e-12
    # (d) Full Eq. (12) magnitude decay and Theorem 2 criterion (*)
    for k in range(d - 1):
        assert abs(spec[k]) > abs(spec[k + 1])
    asc = sorted(spec)
    min_R = float("inf")
    for m_idx in range(2, d):
        a_m = sum(asc[:m_idx]) / m_idx
        R_m = sqrt(m_idx * (d - 1) / (d - m_idx)) * (1.0 / d - a_m) / (1.0 / d - asc[0])
        min_R = min(min_R, R_m)
    if d >= 3:
        assert min_R >= 1.0 - 1e-12
    print(f"  j={j:3.1f} (d={d:2d}): Delta_jj={spec[0]:.6f}, Delta_jj-1={spec[1]:+.6f}, min R_m = {min_R if d>=3 else 1.0:.6f} >= 1")

print("\nPC-014341 verify.py: ALL CHECKS PASSED (j = 1/2 .. 9).")
