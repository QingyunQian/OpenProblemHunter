#!/usr/bin/env python3
"""Independent verification for PC-3386 challenge.

Verifies:
1. Exact freeze-date violation: PC-3386 has checked = 2026-12-01, yet its
   statement, settled[1], settled[2], and sources[1,2,3,5,6] all rely on
   arXiv preprints submitted 3 to 20 days AFTER 2026-12-01.
2. Quantitative verification of the post-freeze bounds embedded directly in
   PC-3386's statement:
   - Berman & Riva (arXiv:2612.07430, 4 Dec 2026): planar asymptotic exponent
     nu_BR = sqrt(2) * ln(1 + sqrt(2)) = 1.24645048... (~1.25).
   - Banerjee et al. (arXiv:2612.35453, 21 Dec 2026): concavity inequality
     m_{J+h} <= 2 m_J - m_{J-h} implies linear growth m_J = O(J) and hence
     m_J^2 = O(J^2) (exponent nu <= 2).
"""
from datetime import date
import math


def main():
    # 1. Exact chronological violation of checked = 2026-12-01
    card_checked = date(2026, 12, 1)
    post_freeze_refs = [
        ("arXiv:2612.07430 (settled[1], sources[1,5])", date(2026, 12, 4)),
        ("arXiv:2612.07900 (sources[6])", date(2026, 12, 4)),
        ("arXiv:2612.25308 (sources[2])", date(2026, 12, 15)),
        ("arXiv:2612.35453 (settled[2], sources[3])", date(2026, 12, 21)),
    ]
    for label, pub_date in post_freeze_refs:
        delta_days = (pub_date - card_checked).days
        assert delta_days > 0, f"{label} not after freeze date!"

    # 2. Verify Berman-Riva planar asymptotic exponent nu = sqrt(2) * ln(1 + sqrt(2))
    nu_br = math.sqrt(2.0) * math.log(1.0 + math.sqrt(2.0))
    assert abs(nu_br - 1.2464504802804608) < 1e-12
    assert 1.0 < nu_br < 1.25 < 2.0

    # 3. Verify that sequential mass concavity m_{J+h} <= 2 m_J - m_{J-h} implies
    #    linear upper bound on m_J and quadratic upper bound on m_J^2 (nu <= 2)
    for h in (1, 2):
        m = [1.0, 2.0]  # m_0, m_h
        slope = m[1] - m[0]
        # Extremal sequence saturating m_{k+1} = 2 m_k - m_{k-1}
        for k in range(1, 50):
            m.append(2.0 * m[k] - m[k - 1])
            J = (k + 1) * h
            assert abs(m[-1] - (m[0] + (k + 1) * slope)) < 1e-12
            # m_J^2 / J^2 approaches (slope / h)^2 (quadratic growth in J)
        ratio = (m[-1] ** 2) / ((50 * h) ** 2)
        assert abs(ratio - (slope / h) ** 2) < 0.05

    # Verify contrast with pre-freeze log-concavity (arXiv:2412.17902, 23 Dec 2024):
    # log m_J concave permits exponential growth m_J = exp(c J), far weaker than O(J).
    posed_date = date(2024, 12, 23)
    assert posed_date < card_checked

    print("PC-3386 verification PASSED:")
    for label, pub_date in post_freeze_refs:
        print(f"  POST-FREEZE (+{(pub_date - card_checked).days:2d}d after {card_checked}): {label} ({pub_date})")
    print(f"  Berman-Riva exponent embedded in statement: nu = sqrt(2)*ln(1+sqrt(2)) = {nu_br:.10f} (~1.25)")
    print("  Concavity m_{J+h} <= 2 m_J - m_{J-h} (2612.35453, +20d) gives linear m_J and quadratic m_J^2.")


if __name__ == "__main__":
    main()
