# PC-1945 · A two-pulse metal model with a causal depletion signal and a distinct exchange anticorrelation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Nonlocal spatial correlations in two-photon plasmonic absorption](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1945)

**Full solution**. Spatially dispersive loss in a metallic ring with two addressed plasmonic gap modes, spin-selected Fermi sea and separate upper-band charge detectors. Exact within the specified impulsive packet model.

Linearity alone leaves the second distinguishable packet's marginal unchanged. In the fermionic model the marginal change involves a retarded propagation amplitude times a filled-band correlator. The connected coincidence is a negative squared modulus. At zero delay distinct sites can have nonzero coincidence suppression with exactly zero marginal change. At a one-cell separation and delay $`\hbar/J`$ the second probability falls from 0.25 to about 0.188 in the example.

This is a mode-resolved effective nanostructure with negligible relaxation during the delays, not a material-specific prediction for a homogeneous metallic half-space. Distinguishability and the definition of a recorded loss matter.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
