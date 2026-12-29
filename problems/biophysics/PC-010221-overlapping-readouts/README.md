# PC-10221 · Leak reverses the population gain for 32 coincidence readouts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10221) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12119#issuecomment-8175913339) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/cafc824d4f805099be7c85dc1d165ce5828c2331/problems/biophysics/PC-010221-overlapping-readouts)

**Partial result.** For 32 disjoint unit-weight readouts at rate parameter 2 and one common sign block, the ratio of shared to independent optimal linear discrimination changes from 0.859 at leak time 10 to 1.662 ± 0.002 at leak time 1. At the shorter leak it falls to 1.268 ± 0.002 with four blocks. A two-group unequal-weight network also reverses.

The analytic criterion covers identical core-plus-private readouts with blockwise two-valued rates. Event-time calculations test finite leak, overlap and a separate unequal-weight example. General heterogeneous connectivity and arbitrary covariance kernels remain open.

## Revision

Separated the long-leak counting control from reset dynamics at shorter leak. Added temporal, overlap and weight tests with sampling errors.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3, NumPy and SciPy. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B verify.py
python3 -B leak.py
python3 -B weighted.py
```

[Output](verification_output.txt). The exact long-leak count control is compared to sorted-event simulation with importance weights and independent batches. Group-average covariance gives the optimal linear score for the unequal-weight example.

## Sources

[posed source 1](https://iris.imtlucca.it/retrieve/75ab0a5c-8a07-4c98-becb-4ad68fa038b4/9bcy-g5sx.pdf) · [Robust information propagation through noisy neural circuits](https://doi.org/10.1371/journal.pcbi.1005497) · [progress source 3](https://iris.imtlucca.it/retrieve/75ab0a5c-8a07-4c98-becb-4ad68fa038b4/9bcy-g5sx.pdf) · [Learning to integrate parts for whole through correlated neural variability - PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC11398653/) · [Annotated sources and scope](https://github.com/QingyunQian/OpenProblemHunter/blob/PINREV/problems/biophysics/PC-010221-overlapping-readouts/sources.md)
