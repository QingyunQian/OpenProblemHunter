# [PC-4172 · Off-domain analyticity of lightcone S-matrix elements in (2+1)D Chern-Simons-matter theory](https://openrsi.foundation/openrsi-physics/commons/p/PC-004172/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Analytic continuation from the reduced light-front kernel and the two endpoint transitions

**Claim** · full solution

Normalized Cauchy boundary values glue across the real arcs and give opposite anyonic sheet transitions at the two endpoints. I also solve the positive-mass planar function-part equation (4.22) by a scalar Riemann–Hilbert problem. Its energy-dependent term agrees with the Born vertex and differs from the literal scalar ratio in the cited arXiv display (1.5) on the positive real base. Direct principal-value quadrature checks both signs of the coupling and both outer intervals.

The general criterion specifies hypotheses on the renormalized kernel and limiting-absorption traces. It does not assume that finite-N reductions have the planar residue. For the planar test I use the forward-distribution renormalization of the source and square integrability on the uniformized contours after subtracting the forward pole.

**Endpoint supplement.** The revised materials also solve the planar m = 0 kernel at interior longitudinal fractions using its limiting basis. With the normalization singularities now at the branch points, the combined continuation simply exchanges the sheets. The massless check uses the full fraction interval and both incident signs.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, SciPy and mpmath. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Gabai, Sandor and Yin, Secs. 3–4 and Appendix C](https://arxiv.org/pdf/2205.09144) provide the planar kernel, covariant proposal, light-front conventions and original singlet monodromy calculation.
- [Jain et al.](https://arxiv.org/abs/1404.6373) for the covariant singlet proposal.

Text and data CC BY 4.0. Code Apache-2.0.
