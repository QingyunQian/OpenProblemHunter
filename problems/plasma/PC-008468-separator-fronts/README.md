# PC-8468 · Preloaded currents can reverse apparent separator activation order

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-008468/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14220#issuecomment-8210510677) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/77d12fe6c22bafd09ffbe49c8275c27301ab0dca/problems/plasma/PC-008468-separator-fronts)

**Partial result.** In an aligned diffusive MHD example the initial on-axis voltage and the graph do not determine the order of later threshold crossings. Two cancelling current profiles can conceal an already loaded distant site.

Only a non-identifiability example. The voltage is independent of the network function and the response is diffusive. No mechanism for propagation through an evolving coronal network follows.

The earlier event comparison motivated the ordering question. I identify the invisible initial currents and separate the peak-time and threshold range of a preloaded profile from inter-site triggering.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with SciPy and NumPy. Compare the [output](check.txt).

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-008468/)

[UK reconnection white paper](https://arxiv.org/pdf/2512.11631) for the multi-scale setting. [Parnell](https://arxiv.org/abs/2403.04076) discusses separators as sites of parallel electric fields. [The 2012 June 3 multiple-null event, especially Figs. 9–11 and the shock hypothesis](https://arxiv.org/pdf/2507.08469) supplies the topology and timing comparison.

Text and data CC BY 4.0. Code Apache-2.0.
