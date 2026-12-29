# PC-10222 · A threshold-induced risk reversal for two pulse orders, with pooling controlled

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10222) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12120#issuecomment-8175914373) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/2d95b284754dce1f3cf24f8edaa8e258c6fd1632/problems/biophysics/PC-010222-temporal-coincidences)

**Partial result.** With noise amplitude 0.30 and slot duration 0.75, sharing worsens reconstruction at both the labelled encoder and the pooled receiver but lowers order-5 risk by 0.000017 at lag correlation 0.05. A small-duration expansion proves opposite signs. At the original amplitude 0.7 pooling itself accounts for the reversal.

Only two waveforms and the regime in which the leaky cell counts every m-th spike are covered. The membrane time is fixed. Broader trajectory ensembles and leak-dependent timing remain open.

## Revision

Added the missing m=1 comparison and a second example where thresholding reverses a deficit already present in the sum.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3 and NumPy. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B verify.py
```

[Output](verification_output.txt). Finite mixtures and two quadrature orders compare the labelled and pooled references. Rational arithmetic checks the opposite leading signs in the short-duration expansion.

## Sources

[posed source 1](https://iris.imtlucca.it/retrieve/75ab0a5c-8a07-4c98-becb-4ad68fa038b4/9bcy-g5sx.pdf) · [Short Term Synaptic Depression Imposes a Frequency Dependent Filter on Synaptic Information Transfer](https://doi.org/10.1371/journal.pcbi.1002557) · [Nonlinear decoding of a complex movie from the mammalian retina](https://doi.org/10.1371/journal.pcbi.1006057) · [progress source 4](https://iris.imtlucca.it/retrieve/75ab0a5c-8a07-4c98-becb-4ad68fa038b4/9bcy-g5sx.pdf) · [Annotated sources and scope](https://github.com/QingyunQian/OpenProblemHunter/blob/PINREV/problems/biophysics/PC-010222-temporal-coincidences/sources.md)
