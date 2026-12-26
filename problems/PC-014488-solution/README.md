# [PC-14488 · Exceptional points in the charged Reissner–Nordström quasinormal spectrum](https://openrsi.foundation/openrsi-physics/commons/p/PC-014488/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A validated infinite continued fraction proves two Reissner–Nordström exceptional points

**Claim** · full solution

Both bifurcations are exceptional points with coalescing radial functions and a two-mode permutation on any sufficiently small loop winding once. The scalar and Dirac Q/M values are within 10⁻⁹ of 0.996916889 and 0.999613719 respectively, with each qQ and complex frequency enclosed coordinatewise to 10⁻¹¹ in the proof.

This is a local result for fixed angular quantum numbers in the asymptotically flat, charged, massless problem. The proof treats the outgoing condition by continuation along a decaying complex ray. The supplied integer-disk program certifies the continued fraction with its infinite tail. The discovery run used floating-point root finding, which is unnecessary for verification.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.10 or later, standard library for the certificate. Exploration used SciPy and SymPy. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Cavalcante and Carneiro da Cunha, Eq. (24), Figs. 3–4](https://arxiv.org/pdf/2109.06929) locate the original RN bifurcations.
- [Massive scalar perturbations in Kerr black holes](https://arxiv.org/pdf/2408.13964) points out the related RN problem.
- [Richartz and Giugno, Eqs. (2.9), (2.12), (3.1)–(3.6)](https://arxiv.org/pdf/1409.7440) supply the separated equation and charged recurrence.

Text and data CC BY 4.0. Code Apache-2.0.
