# PC-8619 · Equal-time sweeping amplitudes and signed triad transfer in two active-flow boxes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-008619/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13963#issuecomment-8207974562) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5f25bfe7b018c65eda48ba6b901113773d9ed814/problems/fluid-dynamics/PC-008619-active-flow-transfer)

**Partial result.** The large-advector RMS has the fast scale in the two archived runs, whereas approximately 69 percent of the mean flux summed across the tested cuts is internal to the factor-four band. Signed work alone does not measure decorrelation.

Partial result. Whether a time of order 1/(k v0) acts on transfer remains open. No two-time or controlled-removal test was performed.

The revision limits the signed partition to direct transfer and shows that equal-time observables alone cannot identify the time scale.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py using NumPy and the archived c.npz and d.npz arrays. See [recomputed output](check.txt). This is reanalysis of the stored transfers.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-008619/)

- [Mukherjee et al., Intermittency, fluctuations and maximal chaos in an emergent universal state of active turbulence](https://arxiv.org/pdf/2207.12227), especially Fig. 2 and the spectral-analysis appendix. The tested parameters and geometric-mean proposal come from this work.

Text and data CC BY 4.0. Code Apache-2.0.
