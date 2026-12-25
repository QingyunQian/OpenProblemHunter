# PC-5971 · A third-harmonic threshold for one matched pair fails as an inversion diagnostic

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Distinctive signatures of bulk band inversion in bulk-dominated high-harmonic generation from 3D topological insulators](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5971)

**Partial result**. Partial result for a constructed pair of four-band trigonal models with prescribed uniform internal field. I test the bulk third Fourier amplitude of the axial current, including what happens when the area of the orbital texture is varied.

For one pair with identical dispersion, gap, masses and axial edge oscillator strength, the bulk third amplitude exceeds $`0.06a`$ on the inverted side and is below $`0.01a`$ on the trivial side. Here $`a`$ is a momentum area fraction. This threshold **does not diagnose inversion**. Expanding the trivial texture reverses the inequality, and a continuous gapped deformation gives exact equality of third amplitudes. The sufficient fast-drive condition requires photon energy at least $`20000\pi M/a`$ times the gap for $`M`$ cycles (about $`6.28\times10^4/a`$ even for one cycle). With $`B_1=2`$ the first term of the boundary estimate alone requires more than $`5.12\times10^6/a^2`$ layers. These bounds give no usable thin-film control. The Bi₂Se₃-family infrared regime and its surface contribution remain open.

The comparison assumes a prescribed field and excludes other bands, propagation, absorption and relaxation. The threshold distinguishes the two calibrated textures only. The counterexamples keep the field and dispersion fixed.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
