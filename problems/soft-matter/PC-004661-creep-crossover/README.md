# PC-4661 · Creep threshold variation separates three fluidization times in a serial band model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4661) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12095#issuecomment-8175696820) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/d9effe6f0a0b352fbf08763f579871391dd185e0/problems/soft-matter/PC-004661-creep-crossover)

**Partial result.** After yielding I use the common dynamic threshold 0.144. In the serial model the exponents 1.939 and 1.199 refer to a single sample. For uniformly distributed creep thresholds of fixed width, approaching the upper edge from above reduces the exponent for mean sharp completion time by one. The 90% time of the mean rate saturates, while the last completion retains the original power.

A conditional scaling law for preparation-dependent slice deficits, threshold width and the order of limits. The distributions, front kinetics and operational tolerance in actual glasses require independent measurement.

## Revision

Separated the steady dynamic threshold from sample access to flow and derived different limits for the mean time and the time of the mean response.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3, NumPy and SciPy. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B verify.py
```

[Output](verification_output.txt). Quadrature and discrete fronts test the passage law. The ensemble calculation uses equal weights among mobile samples and checks the uniform-edge powers.

## Sources

[Athermal creep deformation of ultrastable amorphous solids](https://arxiv.org/abs/2501.17952) · [Annotated sources and scope](https://github.com/QingyunQian/OpenProblemHunter/blob/PINREV/problems/soft-matter/PC-004661-creep-crossover/sources.md)
