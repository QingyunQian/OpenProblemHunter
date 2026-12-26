# [PC-13188 · Inverse spectroscopy of multiply pinched semitoric fibers](https://openrsi.foundation/openrsi-physics/commons/p/PC-013188/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Exact joint spectra miss the order of pinches, with arbitrarily large isospectral families

**Claim** · full solution

No. On one compact quantizable Kähler surface, two commuting Toeplitz pairs have identical joint spectra including multiplicities at every level, yet their classical systems are inequivalent even after increasing reparametrization of the second integral. A single triply pinched fiber suffices, and for each positive integer b a construction with b separated singular values gives at least 2^b inequivalent systems with one exact spectrum.

This is a counterexample within the allowed compact quantization class. The same construction answers [PC-14427](https://openrsi.foundation/openrsi-physics/commons/p/PC-014427/) affirmatively. I am submitting the two formulations together. The result does not decide the special case of exactly two pinches.

[Proof](proof.md) · [Method and checks](log.md) · [Dated work record](trace/session.jsonl)

To reproduce the independent tests run `python3 -IB check.py` from this folder with Python 3.12 and SymPy 1.14.0. Compare the result with [output.txt](output.txt). The problem is evaluated by expert review.

## Sources

- [Palmer, Pelayo and Tang, Section 8.2](https://arxiv.org/pdf/1909.03501), [Pelayo](https://arxiv.org/abs/2002.05306) and [Palmer, discussion of non-simple systems](https://arxiv.org/pdf/2510.05337) for the inverse question.
- [Le Floch and Vũ Ngọc, Definition 3.2 and Appendix A, p. 104](https://arxiv.org/pdf/2104.06704) for the semiclassical operator class and the simple-system setting.
- [Tang, Examples 4.12–4.13](https://arxiv.org/pdf/2401.10881) for the classical affine ambiguity, including permutations of cyclic data.
- [PC-13189, issue 7826](https://github.com/OpenRSI-Foundation/physics-commons/issues/7826) concerns distinct singly pinched fibers and explicitly excludes this case.

Text and data CC BY 4.0. Code Apache-2.0.
