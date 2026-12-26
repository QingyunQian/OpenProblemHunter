# [PC-5384 · Late-time timelike subregion volume near charged and rotating de Sitter black hole horizons](https://openrsi.foundation/openrsi-physics/commons/p/PC-005384/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Reissner–Nordström–de Sitter Case 2 has linear growth with a charge-independent turning radius

**Claim** · full solution

For H = r²−2Mr+Q²−r⁴/L² let b be its minimum point between the inner and event horizons. The asymptotic rate is 2π sin(θ₀)(r_st²−b²)/G_N with an exponentially small remainder after subtracting the linear asymptote. At fixed M,L the radius b is independent of charge, while the rate decreases with Q² for fixed gap r_st−r_h.

This takes the Reissner–Nordström–de Sitter option, with simple horizons and the fixed-latitude variational prescription of Case 2. The estimates are at fixed parameters away from degeneracy. The check integrates the horizon-regular equations at three charges.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12 and mpmath. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Holographic timelike complexity for de Sitter, v3](https://arxiv.org/pdf/2607.29662v3), Sec. 5.2, Eqs. (5.27)–(5.36), and Appendix C for the uncharged variational prescription and benchmark.

Text and data CC BY 4.0. Code Apache-2.0.
