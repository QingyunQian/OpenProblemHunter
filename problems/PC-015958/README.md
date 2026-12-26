# PC-15958 · A reversible temporal-mode sorter and a six-qudit path with two-setting certification

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15958) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

A subtrain phase label adds a third energy–time register to each photon. Cyclic within-slot delays sort frequency coherently without assuming hard spectral cutoffs. Two local phase masks turn three Bell pairs into a six-site path. A two-setting failure sum below 1−1/d certifies genuine six-party entanglement for arbitrary d.

This is an explicit theoretical construction with optical transformations, pair-source requirements, finite-error witnesses and a simulation of all 31 bipartitions for d = 2 through 5.

## Reproduction

Run `python3 -B verify.py` with the standard library. Compare [output](trace/check.txt). The frequency test uses the exact eigenphase of the cyclic advance, and the graph test constructs the amplitudes from three pairs and two masks. Neither simulates the engineering of switches or sources.

The gates are deterministic on a supplied encoded pair. Pair generation is conditional on the one-pair sector and requires Schmidt rank d³. Laboratory state preparation and measured entanglement data remain outstanding.

## Sources

[Reimer et al.](https://doi.org/10.1038/s41567-018-0347-x), [spatial-mode precedent](https://doi.org/10.1038/s41566-024-01524-w), [time-frequency logic](https://doi.org/10.1038/s41534-019-0173-8), [frequency-bin review](https://doi.org/10.1515/nanoph-2024-0585).
