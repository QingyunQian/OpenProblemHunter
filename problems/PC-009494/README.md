# PC-9494 · Trihedral proportionality test using open-boundary widths only, sensitive to finite-size methodology

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9494) · [Derivation](proof.md) · [Work log](log.md) · [Selected research record](trace/README.md)

**Partial result.** With open-boundary widths alone, the constrained proportionality test requires a width factor 1.842 and the unconstrained test 0.563. Widening just the cube input to 0.0056 gives a constrained factor near one. The three points do not establish a robust departure from proportionality.

The method-inclusive uncertainty remains unquantified. The example widening is a sensitivity calculation.

## Reproduction

Run `python3 verify.py` from this directory. See [output](trace/check.txt) and [verification notes](checks.md).

Python 3 standard library.

## References

[Dirac data, Eq. (7) and Table I](https://arxiv.org/abs/1810.02831), [charge corner function](https://arxiv.org/abs/2605.13971).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10433#issuecomment-8120819829) · [Revised argument](proof.md)
