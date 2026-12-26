# [PC-5382 · Subcritical growth of constant-mean-curvature volume complexity in de Sitter space](https://openrsi.foundation/openrsi-physics/commons/p/PC-005382/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Unit logarithmic slope for the future CMC branch, with a uniform curvature correction

**Claim** · full solution

For fixed d and |K| > 2√(d−1), put z = √(2ε−ε²) cosh T. The positive-time CMC volume satisfies G_N C/(2Ω_{d−1}) = z[1+O(z²)] and ∂_T log C = tanh T + O(z²) as z → 0 in the specified window. The slope tends to one in every dimension.

The proof follows the local graph to the infinite-positive-time branch and controls differentiation of the remainder. The estimate holds at fixed K and need not be uniform in growing K. Numerical shooting checks the volume expansion and slope.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12 and SciPy. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Holographic timelike complexity for de Sitter, v3, Sec. 2 and Appendix A](https://arxiv.org/pdf/2607.29662v3), CV benchmark and anchors.
- [Complexity = Anything Can Grow Forever in de Sitter, Eqs. 6–16 and Fig. 3](https://arxiv.org/pdf/2305.11280), CMC prescription and late branch.

Text and data CC BY 4.0. Code Apache-2.0.
