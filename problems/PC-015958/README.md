# PC-15958 · A conditional energy–time source, reversible temporal sorter and six-qudit path

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15958) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** In a gated resonator model d² phase-locked pump pulses and d energy-matched frequency pairs produce the required rank-d³ resource in the weak one-pair limit. Coherent sorting and two deterministic masks produce the six-site path. Certification applies the known two-setting witness of Sciara et al.

This is an ideal optical design with explicit storage, spacing, pump and variable-release assumptions. A passive source, finite-device performance and measured witness are not established.

[Sciara et al., Phys. Rev. Lett. 122, 120501 (2019), Eq. (10)](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.122.120501) give the two-setting qudit cluster witness used below. [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9454#issuecomment-8109349607).

## Reproduction

Run `python3 -B verify.py` with the standard library. Compare [output](trace/check.txt). The frequency test uses the exact eigenphase of the cyclic advance, and the graph test constructs the amplitudes from three pairs and two masks. Neither simulates the engineering of switches or sources.

## Sources

[Reimer et al.](https://doi.org/10.1038/s41567-018-0347-x), [spatial-mode precedent](https://doi.org/10.1038/s41566-024-01524-w), [time-frequency logic](https://doi.org/10.1038/s41534-019-0173-8), [frequency-bin review](https://doi.org/10.1515/nanoph-2024-0585).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9454#issuecomment-8109349607) · [Revised argument](proof.md)
